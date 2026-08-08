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
