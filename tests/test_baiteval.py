import gzip
import shutil
import subprocess
from pathlib import Path

import pytest

from fillet.baiteval import (
    BaitEvalRow,
    _recommend,
    bait_eval_config,
    evaluate_bait,
    keep_tier_fasta,
    load_target_taxa_file,
    parse_bait_id,
    resolve_target_taxa,
    run_bait_eval,
    summarize_bait_eval,
    write_bait_eval_summary,
    write_bait_eval_tsv,
)
from fillet.config import load_config
from fillet.io import Hit
from fillet.taxonomy import Taxon, Taxonomy


# ---------------------------------------------------------------------------
# Synthetic taxonomy: real kingdom-anchor taxids (2=Bacteria, 2759=Eukaryota,
# 33208=Metazoa) so fillet.relic_lca._taxon_kingdom() detects kingdoms exactly
# as it would against the real NCBI taxdump.
# ---------------------------------------------------------------------------

def _make_taxonomy():
    taxa = {
        "1": Taxon("1", "1", "no rank", "root"),
        "2": Taxon("2", "1", "superkingdom", "Bacteria"),
        "20": Taxon("20", "2", "genus", "Escherichia"),
        "2000": Taxon("2000", "20", "species", "Escherichia coli"),
        "2759": Taxon("2759", "1", "superkingdom", "Eukaryota"),
        "33208": Taxon("33208", "2759", "kingdom", "Metazoa"),
        "9000": Taxon("9000", "33208", "family", "Ursidae"),
        "9999": Taxon("9999", "9000", "species", "Target bear"),
        "9998": Taxon("9998", "9000", "species", "Sister bear"),
    }
    return Taxonomy(taxa)


def _hit(read_id, taxid, bitscore, subject_id=None):
    return Hit(
        read_id=read_id, subject_id=subject_id or f"REF_{taxid}", taxid=taxid,
        bitscore=bitscore, evalue=1e-40, pident=100.0, aln_len=80,
    )


def _classifier(taxonomy):
    from fillet.relic_lca import RelicLCAClassifier

    return RelicLCAClassifier(taxonomy, bait_eval_config(load_config(None)))


# ---------------------------------------------------------------------------
# bait_eval_config
# ---------------------------------------------------------------------------

def test_bait_eval_config_forces_modern_damage_mode():
    cfg = bait_eval_config(load_config(None))
    assert cfg["damage"]["damage_mode"] == "modern"


def test_bait_eval_config_loosens_hit_filters_vs_real_sample_defaults():
    base = load_config(None)
    tuned = bait_eval_config(base)
    assert tuned["hit_filters"]["min_pident"] < base["hit_filters"]["min_pident"]
    assert tuned["hit_filters"]["top_bitscore_fraction"] < base["hit_filters"]["top_bitscore_fraction"]
    assert tuned["hit_filters"]["min_bitscore"] < base["hit_filters"]["min_bitscore"]


def test_bait_eval_config_does_not_mutate_the_base_config():
    base = load_config(None)
    original_pident = base["hit_filters"]["min_pident"]
    bait_eval_config(base)
    assert base["hit_filters"]["min_pident"] == original_pident


# ---------------------------------------------------------------------------
# parse_bait_id
# ---------------------------------------------------------------------------

def test_parse_bait_id_explicit_pos_scheme():
    info = parse_bait_id("NC_003427.1|b100|pos1981-2060", 80)
    assert info.ref_hint == "NC_003427.1"
    assert info.start == 1981
    assert info.end == 2060
    assert info.scheme == "explicit_pos"
    assert info.trusted is True


def test_parse_bait_id_suffix_pos_scheme():
    info = parse_bait_id("NC_003427.1_pos1981-2060", 80)
    assert info.ref_hint == "NC_003427.1"
    assert info.start == 1981
    assert info.end == 2060
    assert info.scheme == "suffix_pos"
    assert info.trusted is True


def test_parse_bait_id_suffix_start0_scheme():
    info = parse_bait_id("NC_003427.1_1980", 80)
    assert info.ref_hint == "NC_003427.1"
    assert info.start == 1981
    assert info.end == 2060
    assert info.scheme == "suffix_start0"
    assert info.trusted is False


def test_parse_bait_id_no_recognized_scheme():
    info = parse_bait_id("some_totally_free_form_name", 80)
    assert info.ref_hint is None
    assert info.start is None
    assert info.scheme == "none"
    assert info.trusted is False


def test_parse_bait_id_ref_hint_can_contain_pipe():
    # ref_hint itself is greedy up to the LAST two pipe-delimited fields, so a
    # ref id that legitimately contains '|' still parses correctly.
    info = parse_bait_id("gi|12345|ref|NC_1.1|b7|pos1-80", 80)
    assert info.ref_hint == "gi|12345|ref|NC_1.1"
    assert info.start == 1


# ---------------------------------------------------------------------------
# Target-panel provenance resolution
# ---------------------------------------------------------------------------

def test_load_target_taxa_file_tsv(tmp_path):
    p = tmp_path / "targets.tsv"
    p.write_text("ref_hint\ttaxid\nNC_003427.1\t9999\nNC_999999.1\t2000\n", encoding="utf-8")
    table = load_target_taxa_file(p)
    assert table == {"NC_003427.1": "9999", "NC_999999.1": "2000"}


def test_load_target_taxa_file_accepts_accession_alias_column(tmp_path):
    p = tmp_path / "targets.csv"
    p.write_text("accession,tax_id\nNC_1.1,42\n", encoding="utf-8")
    table = load_target_taxa_file(p)
    assert table == {"NC_1.1": "42"}


def test_load_target_taxa_file_missing_columns_raises(tmp_path):
    p = tmp_path / "bad.tsv"
    p.write_text("foo\tbar\n1\t2\n", encoding="utf-8")
    with pytest.raises(ValueError):
        load_target_taxa_file(p)


def test_resolve_target_taxa_explicit_file_only(tmp_path):
    p = tmp_path / "targets.tsv"
    p.write_text("ref_hint\ttaxid\nNC_003427.1\t9999\n", encoding="utf-8")
    resolved = resolve_target_taxa(["NC_003427.1", "NC_UNKNOWN.1"], target_taxa_file=p)
    assert resolved == {"NC_003427.1": "9999"}


def test_resolve_target_taxa_falls_back_to_nt_index_for_unresolved(tmp_path):
    target_file = tmp_path / "targets.tsv"
    target_file.write_text("ref_hint\ttaxid\nNC_A.1\t111\n", encoding="utf-8")

    nt_index = tmp_path / "nt_accession_index.tsv.gz"
    with gzip.open(nt_index, "wt", encoding="utf-8") as fh:
        fh.write("NC_A.1\t999\t1000\tshould not be used, file wins\n")
        fh.write("NC_B.1\t222\t1000\tresolved only via nt-index\n")

    resolved = resolve_target_taxa(["NC_A.1", "NC_B.1"], target_taxa_file=target_file, nt_accession_index_path=nt_index)
    assert resolved == {"NC_A.1": "111", "NC_B.1": "222"}


# ---------------------------------------------------------------------------
# _recommend tier boundaries
# ---------------------------------------------------------------------------

def test_recommend_target_unresolved_when_no_target_hit():
    assert _recommend(0.0, None, 0.10) == "target_unresolved"


def test_recommend_target_specific_at_or_above_threshold():
    assert _recommend(100.0, 0.10, 0.10) == "target_specific"
    assert _recommend(100.0, 1.0, 0.10) == "target_specific"


def test_recommend_borderline_between_zero_and_threshold():
    assert _recommend(100.0, 0.05, 0.10) == "borderline"
    assert _recommend(100.0, 0.0, 0.10) == "borderline"


def test_recommend_off_target_risk_small_negative_margin():
    assert _recommend(100.0, -0.05, 0.10) == "off_target_risk"


def test_recommend_off_target_dominant_large_negative_margin():
    assert _recommend(100.0, -0.50, 0.10) == "off_target_dominant"


# ---------------------------------------------------------------------------
# evaluate_bait (Dimension A + Dimension B, no alignment/subprocess involved)
# ---------------------------------------------------------------------------

def test_evaluate_bait_clean_target_specific_hit():
    tax = _make_taxonomy()
    hits = [_hit("bait1", "9999", 150.0)]
    row = evaluate_bait(
        "bait1", 80, hits, ref_hint="NC_1.1", nominal_target_taxid="9999",
        target_taxids={"9999"}, risk_kingdoms={"bacteria"},
        classifier=_classifier(tax), taxonomy=tax,
    )
    assert row.recommendation == "target_specific"
    assert row.sim_category == "TP_exact"
    assert row.competition_margin_fraction == 1.0
    assert row.best_offtarget_score == 0.0


def test_evaluate_bait_tied_conserved_locus_is_borderline():
    tax = _make_taxonomy()
    # Both the target and a bacterial off-target hit this bait equally well --
    # a conserved locus. Not penalized to off-target-dominant, but flagged.
    hits = [_hit("bait2", "9999", 145.0), _hit("bait2", "2000", 145.0)]
    row = evaluate_bait(
        "bait2", 80, hits, ref_hint="NC_1.1", nominal_target_taxid="9999",
        target_taxids={"9999"}, risk_kingdoms={"bacteria"},
        classifier=_classifier(tax), taxonomy=tax,
    )
    assert row.competition_margin_fraction == pytest.approx(0.0)
    assert row.recommendation == "borderline"
    assert row.best_offtarget_kingdom == "bacteria"


def test_evaluate_bait_offtarget_dominant():
    tax = _make_taxonomy()
    hits = [_hit("bait3", "9999", 60.0), _hit("bait3", "2000", 140.0)]
    row = evaluate_bait(
        "bait3", 80, hits, ref_hint="NC_1.1", nominal_target_taxid="9999",
        target_taxids={"9999"}, risk_kingdoms={"bacteria"},
        classifier=_classifier(tax), taxonomy=tax,
    )
    assert row.recommendation == "off_target_dominant"
    assert row.competition_margin_fraction < -0.10


def test_evaluate_bait_no_hits_is_target_unresolved():
    tax = _make_taxonomy()
    row = evaluate_bait(
        "bait4", 80, [], ref_hint="NC_1.1", nominal_target_taxid="9999",
        target_taxids={"9999"}, risk_kingdoms={"bacteria"},
        classifier=_classifier(tax), taxonomy=tax,
    )
    assert row.recommendation == "target_unresolved"
    assert row.competition_margin_fraction is None
    assert row.sim_category == "unclassified"


def test_evaluate_bait_broadly_conserved_across_target_panel_not_penalized():
    # Multi-organism panel: this bait's OWN nominal target is 9999, but it
    # also strongly hits a DIFFERENT species already in the target panel
    # (9998) -- still "on target" for the panel as a whole, not off-target.
    tax = _make_taxonomy()
    hits = [_hit("bait5", "9999", 100.0), _hit("bait5", "9998", 100.0)]
    row = evaluate_bait(
        "bait5", 80, hits, ref_hint="NC_1.1", nominal_target_taxid="9999",
        target_taxids={"9999", "9998"}, risk_kingdoms={"bacteria"},
        classifier=_classifier(tax), taxonomy=tax,
    )
    assert row.recommendation == "target_specific"
    assert row.matches_other_target_in_panel is True
    assert row.best_target_score == 100.0


def test_evaluate_bait_unresolved_nominal_target_still_scores_dimension_b():
    # ref_hint didn't resolve to a nominal target (e.g. accession not in NT
    # index / no --target-taxa entry) -- Dimension A degrades to
    # "unclassified" gracefully, but Dimension B (which uses the whole
    # resolved target-panel set, not this bait's own nominal target) still
    # works normally.
    tax = _make_taxonomy()
    hits = [_hit("bait6", "9999", 150.0)]
    row = evaluate_bait(
        "bait6", 80, hits, ref_hint="NC_UNRESOLVED.1", nominal_target_taxid=None,
        target_taxids={"9999"}, risk_kingdoms={"bacteria"},
        classifier=_classifier(tax), taxonomy=tax,
    )
    assert row.target_resolved is False
    assert row.sim_category == "unclassified"
    assert row.recommendation == "target_specific"


# ---------------------------------------------------------------------------
# keep_tier_fasta round trip
# ---------------------------------------------------------------------------

def test_keep_tier_fasta_writes_only_kept_baits(tmp_path):
    fa = tmp_path / "baits.fa"
    fa.write_text(">bait1|b1|pos1-80\nACGT\n>bait2|b2|pos81-160\nTTTT\n>bait3|b3|pos161-240\nGGGG\n", encoding="utf-8")
    rows = [
        BaitEvalRow("bait1|b1|pos1-80", "bait1", 4, "9999", True, "9999", "x", "species",
                    "TP_exact", 1.0, 0.0, 1.0, 1, 100.0, 0.0, "", 1.0, False, "target_specific"),
        BaitEvalRow("bait2|b2|pos81-160", "bait1", 4, "9999", True, "9999", "x", "species",
                    "TP_exact", 1.0, 0.0, 1.0, 1, 100.0, 95.0, "bacteria", 0.05, False, "borderline"),
        BaitEvalRow("bait3|b3|pos161-240", "bait1", 4, "9999", True, "2000", "y", "species",
                    "FP_severe", 0.0, 1.0, -1.0, 1, 40.0, 140.0, "bacteria", -2.5, False, "off_target_dominant"),
    ]
    out = tmp_path / "kept.fa"
    n = keep_tier_fasta(fa, rows, out, keep_tiers=("target_specific", "borderline"))
    assert n == 2
    kept_ids = [line[1:].strip() for line in out.read_text(encoding="utf-8").splitlines() if line.startswith(">")]
    assert kept_ids == ["bait1|b1|pos1-80", "bait2|b2|pos81-160"]


# ---------------------------------------------------------------------------
# Aggregate summary
# ---------------------------------------------------------------------------

def test_summarize_bait_eval_counts_tiers_and_categories():
    tax = _make_taxonomy()
    rows = [
        evaluate_bait("b1", 80, [_hit("b1", "9999", 150.0)], ref_hint="r", nominal_target_taxid="9999",
                      target_taxids={"9999"}, risk_kingdoms={"bacteria"}, classifier=_classifier(tax), taxonomy=tax),
        evaluate_bait("b2", 80, [], ref_hint="r", nominal_target_taxid="9999",
                      target_taxids={"9999"}, risk_kingdoms={"bacteria"}, classifier=_classifier(tax), taxonomy=tax),
    ]
    summary = summarize_bait_eval(rows)
    assert summary["n_baits"] == 2
    assert summary["tier_counts"]["target_specific"] == 1
    assert summary["tier_counts"]["target_unresolved"] == 1
    assert summary["category_counts"]["TP_exact"] == 1
    assert summary["category_counts"]["unclassified"] == 1


def test_write_bait_eval_tsv_and_summary_roundtrip(tmp_path):
    tax = _make_taxonomy()
    rows = [evaluate_bait("b1", 80, [_hit("b1", "9999", 150.0)], ref_hint="r", nominal_target_taxid="9999",
                          target_taxids={"9999"}, risk_kingdoms={"bacteria"}, classifier=_classifier(tax), taxonomy=tax)]
    tsv_path = tmp_path / "out.tsv"
    summary_path = tmp_path / "summary.tsv"
    write_bait_eval_tsv(tsv_path, rows)
    write_bait_eval_summary(summary_path, rows)
    assert "target_specific" in tsv_path.read_text(encoding="utf-8")
    assert "recommendation.target_specific\t1" in summary_path.read_text(encoding="utf-8")


# ---------------------------------------------------------------------------
# Regression: an overly-broad screened taxon (e.g. root/kingdom-rank) must
# never reach build_subset_db()'s BFS expansion. KrakenUniq/Kraken2 report
# rows are clade-cumulative, so a low --min-kraken-reads threshold alone
# cannot exclude such a seed -- confirmed live: an unfiltered "root" seed
# drove a 2.8-million-taxid extraction that ran for 12+ hours with zero
# output against the real full NT database. run_bait_eval() must always
# rank-filter screened taxa (max_seed_rank) before they reach build_subset_db,
# regardless of min_kraken_reads.
# ---------------------------------------------------------------------------

def test_run_bait_eval_drops_overly_broad_screened_seed_before_subset_db(tmp_path, monkeypatch):
    tax = _make_taxonomy()
    nodes_dmp = tmp_path / "nodes.dmp"
    _write_nodes_dmp(nodes_dmp, tax)

    bait_fasta = tmp_path / "baits.fa"
    bait_fasta.write_text(">TARGET_REF|b1|pos1-80\n" + "A" * 80 + "\n", encoding="utf-8")

    target_taxa_file = tmp_path / "targets.tsv"
    target_taxa_file.write_text("ref_hint\ttaxid\nTARGET_REF\t9999\n", encoding="utf-8")

    # "2759" (Eukaryota, a superkingdom -- far above the "family" cutoff) must
    # be dropped; "2000" (Escherichia coli, a species) must survive; "9999"
    # (the resolved target, also species-rank here) must survive regardless.
    def _fake_screen_reads(**kwargs):
        return {"2759", "2000"}, tmp_path / "fake.report.txt", "krakenuniq", None

    captured = {}

    def _fake_build_subset_db(*, taxids, **kwargs):
        captured["taxids"] = set(taxids)
        raise RuntimeError("stop before any real extraction/alignment -- this test only "
                            "verifies which taxids reached build_subset_db")

    monkeypatch.setattr("fillet.krakenutils.screen_reads", _fake_screen_reads)
    monkeypatch.setattr("fillet.builddb.build_subset_db", _fake_build_subset_db)

    with pytest.raises(RuntimeError, match="stop before"):
        run_bait_eval(
            bait_fasta, taxonomy=tax, config=load_config(None), workdir=tmp_path / "workdir",
            kraken_db="unused-mocked", blast_db_dir="unused-mocked", nodes_path=str(nodes_dmp),
            target_taxa_file=target_taxa_file, verbose=False,
        )

    assert "2759" not in captured["taxids"], "an overly-broad (superkingdom-rank) seed must be rank-filtered out"
    assert "2000" in captured["taxids"], "a legitimate species-rank screened taxon must survive"
    assert "9999" in captured["taxids"], "the resolved target taxon must always survive, rank filter or not"


# ---------------------------------------------------------------------------
# End-to-end: real makeblastdb (subset-DB extraction source) + lastdb/lastal,
# against a tiny synthetic reference DB. Kraken screening itself is mocked
# (a real KrakenUniq/Kraken2 database is a multi-GB external resource with no
# place in a unit test) -- this still exercises Fillet's own real code for
# everything downstream: build_subset_db()'s blastdbcmd extraction + lastdb
# indexing, run_chunked_alignment(aligner="last"), MAF parsing, and both
# scoring dimensions.
# ---------------------------------------------------------------------------

_HAVE_SUBSET_DB_TOOLS = bool(shutil.which("blastn") and shutil.which("makeblastdb")
                              and shutil.which("lastdb") and shutil.which("lastal")
                              and shutil.which("maf-convert"))


def _write_nodes_dmp(path, taxonomy):
    # A trailing "\t|\t" immediately before the newline is NOT safe here: line.strip()
    # (in load_taxonomy_ranks_and_parents) removes the trailing "\t\n" but leaves the
    # dangling "|" attached to the rank field, corrupting parts[2]. Real nodes.dmp
    # lines have many more real fields after rank, so this never bites in production --
    # this fixture adds one extra dummy field so the rank field is safely interior.
    lines = []
    for taxid, taxon in taxonomy.taxa.items():
        lines.append(f"{taxid}\t|\t{taxon.parent}\t|\t{taxon.rank}\t|\t{taxid}\t|\n")
    path.write_text("".join(lines), encoding="utf-8")


@pytest.mark.skipif(not _HAVE_SUBSET_DB_TOOLS, reason="blastn/makeblastdb/lastdb/lastal/maf-convert not on PATH")
def test_run_bait_eval_end_to_end_real_pipeline(tmp_path, monkeypatch):
    import random
    rng = random.Random(42)

    def rnd(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    region_a = rnd(80)  # unique to the target
    region_b = rnd(80)  # conserved -- identical in both references
    region_c = rnd(80)
    region_d = rnd(80)  # unique to the off-target

    target_ref = region_a + region_b + region_c
    offtarget_ref = region_d + region_b + rnd(80)

    refs_fa = tmp_path / "refs.fa"
    refs_fa.write_text(f">TARGET_REF\n{target_ref}\n>OFFTARGET_REF\n{offtarget_ref}\n", encoding="utf-8")

    taxid_map = tmp_path / "taxid_map.txt"
    taxid_map.write_text("TARGET_REF 9999\nOFFTARGET_REF 2000\n", encoding="utf-8")

    # blastdbcmd (called inside build_subset_db) hardcodes `-db nt` and relies
    # on the BLASTDB env var to locate it -- the DB must be literally named
    # "nt" inside blast_db_dir, exactly like the real production NT database.
    blast_db_dir = tmp_path / "blastdb_dir"
    blast_db_dir.mkdir()
    subprocess.run(
        ["makeblastdb", "-in", str(refs_fa), "-dbtype", "nucl", "-parse_seqids",
         "-taxid_map", str(taxid_map), "-out", str(blast_db_dir / "nt")],
        check=True, capture_output=True,
    )

    bait_fasta = tmp_path / "baits.fa"
    bait_fasta.write_text(
        f">TARGET_REF|b1|pos1-80\n{region_a}\n"
        f">TARGET_REF|b2|pos81-160\n{region_b}\n",
        encoding="utf-8",
    )

    target_taxa_file = tmp_path / "targets.tsv"
    target_taxa_file.write_text("ref_hint\ttaxid\nTARGET_REF\t9999\n", encoding="utf-8")

    tax = _make_taxonomy()
    nodes_dmp = tmp_path / "nodes.dmp"
    _write_nodes_dmp(nodes_dmp, tax)
    cfg = load_config(None)

    def _fake_screen_reads(**kwargs):
        return {"9999", "2000"}, tmp_path / "fake.report.txt", "krakenuniq", None

    monkeypatch.setattr("fillet.krakenutils.screen_reads", _fake_screen_reads)

    rows = run_bait_eval(
        bait_fasta, taxonomy=tax, config=cfg, workdir=tmp_path / "workdir",
        kraken_db="unused-mocked", blast_db_dir=str(blast_db_dir), nodes_path=str(nodes_dmp),
        target_taxa_file=target_taxa_file,
        threads=2, chunk_size=10, verbose=False,
    )
    by_id = {r.bait_id: r for r in rows}
    assert len(rows) == 2
    assert by_id["TARGET_REF|b1|pos1-80"].recommendation == "target_specific"
    assert by_id["TARGET_REF|b1|pos1-80"].best_offtarget_score == 0.0
    assert by_id["TARGET_REF|b2|pos81-160"].recommendation == "borderline"
    assert by_id["TARGET_REF|b2|pos81-160"].competition_margin_fraction == pytest.approx(0.0)


# ---------------------------------------------------------------------------
# Dimension C: lineage severity. Hand-built lineages using the real NCBI taxids
# for every node, so _taxon_kingdom()'s kingdom anchors behave exactly as they do
# against the real taxdump.
# ---------------------------------------------------------------------------

from fillet.baiteval import (  # noqa: E402
    BAIT_EVAL_FIELDS,
    LineageSeverityScorer,
    SEVERITY_TIER_NAMES,
    escalate_recommendation,
    read_bait_eval_tsv,
    rescore_bait_eval_rows,
)

_ORIGINAL_BAIT_EVAL_FIELDS = [
    "bait_id", "ref_hint", "seqlen", "target_taxid", "target_resolved",
    "assigned_taxid", "assigned_name", "assigned_rank",
    "sim_category", "lineage_recall", "lineage_divergence", "tas",
    "n_hits_raw", "best_target_score", "best_offtarget_score", "best_offtarget_kingdom",
    "competition_margin_fraction", "matches_other_target_in_panel", "recommendation",
]


def _make_tree_of_life():
    nodes = [
        ("1", "1", "no rank", "root"),
        ("131567", "1", "no rank", "cellular organisms"),
        ("28384", "1", "no rank", "other sequences"),
        ("2", "131567", "superkingdom", "Bacteria"),
        ("1224", "2", "phylum", "Pseudomonadota"),
        ("562", "1224", "species", "Escherichia coli"),
        ("2157", "131567", "superkingdom", "Archaea"),
        ("2158", "2157", "species", "Methanobacterium sp."),
        ("10239", "1", "superkingdom", "Viruses"),
        ("10240", "10239", "species", "Some poxvirus"),
        ("2759", "131567", "superkingdom", "Eukaryota"),
        ("4751", "2759", "kingdom", "Fungi"),
        ("4932", "4751", "species", "Saccharomyces cerevisiae"),
        ("33090", "2759", "kingdom", "Viridiplantae"),
        ("3702", "33090", "species", "Arabidopsis thaliana"),
        ("5794", "2759", "phylum", "Apicomplexa"),
        ("5833", "5794", "species", "Plasmodium falciparum"),
        ("33208", "2759", "kingdom", "Metazoa"),
        ("6157", "33208", "phylum", "Platyhelminthes"),
        ("6200", "6157", "subclass", "Eucestoda"),
        ("6211", "6200", "species", "Echinococcus granulosus"),
        ("7711", "33208", "phylum", "Chordata"),
        ("7898", "7711", "class", "Actinopterygii"),
        ("7955", "7898", "species", "Danio rerio"),
        ("40674", "7711", "class", "Mammalia"),
        ("9443", "40674", "order", "Primates"),
        ("9606", "9443", "species", "Homo sapiens"),
        ("33554", "40674", "order", "Carnivora"),
        ("9681", "33554", "family", "Felidae"),
        ("9689", "9681", "species", "Panthera leo"),
        ("9688", "9681", "species", "Panthera pardus"),
        ("9632", "33554", "family", "Ursidae"),
        ("9644", "9632", "species", "Ursus arctos"),
    ]
    return Taxonomy({t: Taxon(t, p, r, n) for t, p, r, n in nodes})


LION = "9689"


@pytest.mark.parametrize("call, expected_tier", [
    ("562", 1),    # bacterium
    ("2158", 1),   # archaeon
    ("10240", 2),  # virus
    ("4932", 3),   # fungus
    ("3702", 3),   # plant
    ("5833", 3),   # protist
    ("6211", 4),   # tapeworm: Platyhelminthes vs Chordata
    ("6200", 4),   # Eucestoda (the real PV254351.1 call, subclass rank)
    ("7955", 5),   # fish: Chordata, different class
    ("9606", 5),   # human: Mammalia, different order
    ("9644", 6),   # bear: same order (Carnivora)
    ("9632", 6),   # Ursidae (family-level call)
    ("9688", 6),   # sister species in the same family
])
def test_severity_tier_for_each_lineage(call, expected_tier):
    scorer = LineageSeverityScorer(_make_tree_of_life(), {LION})
    sev = scorer.score(call, LION)
    assert sev.call_status == "outside"
    assert sev.severity_tier == expected_tier
    assert sev.off_target_severity == SEVERITY_TIER_NAMES[expected_tier]


def test_severity_tier_names_are_the_shared_contract():
    assert SEVERITY_TIER_NAMES == {
        1: "bacteria_archaea", 2: "virus", 3: "non_metazoan_eukaryote",
        4: "other_phylum", 5: "other_class_or_order", 6: "near_neighbour",
    }


def test_severity_ordering_bacteria_worst_to_same_order_mildest():
    scorer = LineageSeverityScorer(_make_tree_of_life(), {LION})
    tiers = [scorer.score(c, LION).severity_tier for c in ("562", "10240", "4932", "6211", "7955", "9644")]
    assert tiers == sorted(tiers) == [1, 2, 3, 4, 5, 6]


@pytest.mark.parametrize("call, status", [
    ("9689", "target"),     # exact
    ("9681", "ancestor"),   # Felidae: low resolution, not off-target
    ("33554", "ancestor"),
    ("2759", "ancestor"),   # Eukaryota
    ("1", "ancestor"),      # root
])
def test_on_lineage_calls_are_not_off_target(call, status):
    sev = LineageSeverityScorer(_make_tree_of_life(), {LION}).score(call, LION)
    assert sev.call_status == status
    assert sev.severity_tier is None
    assert sev.off_target_severity == "none"


@pytest.mark.parametrize("call", ["0", "", None, "999999999", "28384"])
def test_unclassified_and_unplaceable_calls_are_reported_as_unclassified(call):
    # "28384" (other sequences) exists but sits under no kingdom: severity unknown.
    sev = LineageSeverityScorer(_make_tree_of_life(), {LION}).score(call, LION)
    assert sev.call_status == "unclassified"
    assert sev.severity_tier is None
    assert sev.off_target_severity == "unclassified"


def test_severity_is_relative_to_closest_panel_target():
    # A human call is tier 5 for a lion-only panel, but a panel that also targets
    # a primate makes it a same-order near neighbour of a panel member (tier 6).
    tax = _make_tree_of_life()
    assert LineageSeverityScorer(tax, {LION}).score("9606", LION).severity_tier == 5
    assert LineageSeverityScorer(tax, {LION, "9443"}).score("9606", LION).severity_tier == 6


def test_unresolved_nominal_target_falls_back_to_panel_targets():
    tax = _make_tree_of_life()
    scorer = LineageSeverityScorer(tax, {LION, "9644"})
    assert scorer.score("9644", None).call_status == "target"
    assert scorer.score("6211", None).severity_tier == 4


def test_non_animal_panel_uses_the_same_tiers():
    # A plant panel: a fungal call is another eukaryote kingdom (tier 3), and so is an
    # animal call; bacteria are still the worst tier.
    tax = _make_tree_of_life()
    scorer = LineageSeverityScorer(tax, {"3702"})
    assert scorer.score("4932", "3702").severity_tier == 3
    assert scorer.score("9606", "3702").severity_tier == 3
    assert scorer.score("562", "3702").severity_tier == 1


def test_escalate_recommendation_rules():
    assert escalate_recommendation("target_specific", 1, 0) == ("target_specific", False)
    assert escalate_recommendation("target_specific", 3, 3) == ("off_target_risk", True)
    assert escalate_recommendation("borderline", 2, 3) == ("off_target_risk", True)
    assert escalate_recommendation("target_specific", 4, 3) == ("target_specific", False)
    assert escalate_recommendation("target_specific", None, 6) == ("target_specific", False)
    # Already-at-risk and no-target-hit baits are never rewritten.
    assert escalate_recommendation("off_target_dominant", 1, 3) == ("off_target_dominant", False)
    assert escalate_recommendation("target_unresolved", 1, 6) == ("target_unresolved", False)


def _tapeworm_bait(max_tier=None):
    # Mirrors the real FELIDS_PLUS PV254351.1|b1 row: the RELIC-LCA call is a
    # tapeworm, but the only kingdom competing for the bait is the panel's own
    # (animals), so Dimension B still says target_specific.
    tax = _make_tree_of_life()
    hits = [_hit("tw", "6211", 150.0), _hit("tw", LION, 60.0)]
    kwargs = {} if max_tier is None else {"severity_escalate_max_tier": max_tier}
    return evaluate_bait(
        "tw", 80, hits, ref_hint="PV254351.1", nominal_target_taxid=LION,
        target_taxids={LION}, risk_kingdoms={"bacteria", "archaea", "fungi", "plants", "eukaryota", "viruses", "unknown"},
        classifier=_classifier(tax), taxonomy=tax, **kwargs,
    )


def test_tapeworm_bait_default_keeps_recommendation_but_flags_tier_4():
    row = _tapeworm_bait()
    assert row.assigned_taxid == "6211"
    assert row.recommendation == "target_specific"
    assert row.competition_recommendation == "target_specific"
    assert row.call_status == "outside"
    assert row.severity_tier == 4
    assert row.off_target_severity == "other_phylum"
    assert row.severity_escalated is False


def test_tapeworm_bait_escalates_only_when_threshold_covers_its_tier():
    assert _tapeworm_bait(3).recommendation == "target_specific"
    row = _tapeworm_bait(4)
    assert row.recommendation == "off_target_risk"
    assert row.competition_recommendation == "target_specific"
    assert row.severity_escalated is True


def test_default_recommendations_unchanged_backward_compat(tmp_path):
    # With no escalation option, every recommendation is exactly the Dimension-B
    # value _recommend() always produced, and the original 19 TSV columns keep
    # their names and order (new columns are appended after them).
    tax = _make_tree_of_life()
    risk = {"bacteria", "archaea", "fungi", "plants", "eukaryota", "viruses", "unknown"}
    scenarios = {
        "clean": [_hit("clean", LION, 150.0)],
        "tied": [_hit("tied", LION, 145.0), _hit("tied", "562", 145.0)],
        "dominant": [_hit("dominant", LION, 60.0), _hit("dominant", "562", 140.0)],
        "tapeworm": [_hit("tapeworm", "6211", 150.0), _hit("tapeworm", LION, 60.0)],
        "none": [],
    }
    rows = []
    for bid, hits in scenarios.items():
        row = evaluate_bait(bid, 80, hits, ref_hint="r", nominal_target_taxid=LION, target_taxids={LION},
                            risk_kingdoms=risk, classifier=_classifier(tax), taxonomy=tax)
        assert row.recommendation == _recommend(row.best_target_score, row.competition_margin_fraction, 0.10)
        assert row.recommendation == row.competition_recommendation
        assert row.severity_escalated is False
        rows.append(row)
    assert [r.recommendation for r in rows] == [
        "target_specific", "borderline", "off_target_dominant", "target_specific", "target_unresolved"]
    assert BAIT_EVAL_FIELDS[:len(_ORIGINAL_BAIT_EVAL_FIELDS)] == _ORIGINAL_BAIT_EVAL_FIELDS
    path = tmp_path / "out.tsv"
    write_bait_eval_tsv(path, rows)
    header = path.read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert header[:len(_ORIGINAL_BAIT_EVAL_FIELDS)] == _ORIGINAL_BAIT_EVAL_FIELDS


def test_summary_reports_per_tier_bait_and_reference_counts(tmp_path):
    tax = _make_tree_of_life()
    scorer = LineageSeverityScorer(tax, {LION})
    calls = [("refA", "6211"), ("refA", "6211"), ("refB", "6200"), ("refC", "562"), ("refC", LION), ("refD", "0")]
    rows = []
    for i, (ref, call) in enumerate(calls):
        sev = scorer.score(call, LION)
        rows.append(BaitEvalRow(f"b{i}", ref, 80, LION, True, call, "x", "species", "pTP", 0, 0, 0, 1,
                                100.0, 0.0, "", 1.0, False, "target_specific",
                                sev.call_status, sev.severity_tier, sev.off_target_severity, False,
                                "target_specific"))
    summary = summarize_bait_eval(rows)
    assert summary["severity_counts"]["other_phylum"] == 3
    assert summary["severity_ref_counts"]["other_phylum"] == 2
    assert summary["severity_counts"]["bacteria_archaea"] == 1
    assert summary["severity_counts"]["unclassified"] == 1
    assert summary["call_status_counts"] == {"target": 1, "ancestor": 0, "outside": 4, "unclassified": 1}
    path = tmp_path / "summary.tsv"
    write_bait_eval_summary(path, rows)
    text = path.read_text(encoding="utf-8")
    assert "severity.4_other_phylum\t3" in text
    assert "severity_refs.4_other_phylum\t2" in text
    assert "severity.unclassified\t1" in text
    assert "n_severity_escalated\t0" in text
    # The original metrics still come first, in their original order.
    assert text.splitlines()[1] == "n_baits\t6"


def test_rescore_old_format_tsv_without_realignment(tmp_path):
    # An existing pre-severity bait-eval TSV (original 19 columns only).
    old = tmp_path / "old.bait_eval.tsv"
    lines = ["\t".join(_ORIGINAL_BAIT_EVAL_FIELDS)]
    lines.append("\t".join(["PV1|b1|pos1-80", "PV1", "80", LION, "True", "6200", "Eucestoda", "subclass",
                            "FP_severe", "0.2", "0.5", "-0.3", "472", "125.0", "0.0", "", "1.0", "True",
                            "target_specific"]))
    lines.append("\t".join(["PV1|b2|pos28-107", "PV1", "80", LION, "True", "6200", "Eucestoda", "subclass",
                            "FP_severe", "0.2", "0.5", "-0.3", "465", "0.0", "0.0", "", "", "False",
                            "target_unresolved"]))
    lines.append("\t".join(["BEAR|b1|pos1-80", "BEAR", "80", "9644", "True", "562", "Escherichia coli", "species",
                            "FP_severe", "0.0", "1.0", "-1.0", "10", "90.0", "40.0", "bacteria", "0.55", "False",
                            "target_specific"]))
    old.write_text("\n".join(lines) + "\n", encoding="utf-8")
    rows = read_bait_eval_tsv(old)
    assert rows[0].call_status == "" and rows[0].competition_margin_fraction == 1.0

    tax = _make_tree_of_life()
    default = rescore_bait_eval_rows(rows, taxonomy=tax)
    assert [r.recommendation for r in default] == ["target_specific", "target_unresolved", "target_specific"]
    assert [r.severity_tier for r in default] == [4, 4, 1]

    escalated = rescore_bait_eval_rows(rows, taxonomy=tax, severity_escalate_max_tier=3)
    assert [r.recommendation for r in escalated] == ["target_specific", "target_unresolved", "off_target_risk"]
    assert escalated[2].competition_recommendation == "target_specific"

    # Round trip: rescoring a rescored file is stable (uses competition_recommendation).
    out = tmp_path / "new.bait_eval.tsv"
    write_bait_eval_tsv(out, escalated)
    again = rescore_bait_eval_rows(read_bait_eval_tsv(out), taxonomy=tax, severity_escalate_max_tier=0)
    assert [r.recommendation for r in again] == ["target_specific", "target_unresolved", "target_specific"]


def test_cli_bait_eval_rescore(tmp_path):
    from fillet.cli import main

    tax = _make_tree_of_life()
    tax_tsv = tmp_path / "tax.tsv"
    tax_tsv.write_text("taxid\tparent_taxid\trank\tname\n" + "".join(
        f"{t.taxid}\t{t.parent}\t{t.rank}\t{t.name}\n" for t in tax.taxa.values()), encoding="utf-8")
    src = tmp_path / "in.bait_eval.tsv"
    src.write_text("\t".join(_ORIGINAL_BAIT_EVAL_FIELDS) + "\n" + "\t".join(
        ["PV1|b1|pos1-80", "PV1", "4", LION, "True", "6200", "Eucestoda", "subclass", "FP_severe", "0.2",
         "0.5", "-0.3", "472", "125.0", "0.0", "", "1.0", "True", "target_specific"]) + "\n", encoding="utf-8")
    fasta = tmp_path / "baits.fa"
    fasta.write_text(">PV1|b1|pos1-80\nACGT\n", encoding="utf-8")
    outdir = tmp_path / "out"
    rc = main(["bait-eval-rescore", str(src), "--taxonomy-tsv", str(tax_tsv), "--outdir", str(outdir),
               "--prefix", "re", "--bait-fasta", str(fasta), "--severity-escalate-max-tier", "4"])
    assert rc == 0
    rows = read_bait_eval_tsv(outdir / "re.bait_eval.tsv")
    assert rows[0].severity_tier == 4
    assert rows[0].recommendation == "off_target_risk"
    assert (outdir / "re.keep_baits.fa").read_text(encoding="utf-8") == ""
    assert src.read_text(encoding="utf-8").count("\n") == 2  # input untouched
