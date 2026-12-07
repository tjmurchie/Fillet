"""Tests for the opt-in RefKing locus fix (plastid spacer keywords, per-locus cap,
locus completeness report).  The fix is OFF by default in 1.1.x: with it off,
reference selection must be exactly the v1.1.0 algorithm."""

from __future__ import annotations

import dataclasses
import json
import random

import pytest

from fillet import builddb
from fillet.builddb import (
    PLASTID_LOCUS_NAMES,
    REFKING_LOCUS_CAP_DEFAULT,
    LocusCompletenessReport,
    RefModeConfig,
    SequenceMetadata,
    classify_plastid_locus,
    classify_sequence_tier,
    extract_sequences_tier_sorted,
    get_kingdom_ref_config,
    select_accessions_by_tier,
    write_locus_completeness_report,
)


def _rec(acc, title, length=450, taxid="1"):
    tier, sub = classify_sequence_tier(acc, length, title)
    return SequenceMetadata(accession=acc, taxid=taxid, length=length, title=title,
                            tier=tier, subtype=sub)


def _cfg(**kw):
    base = dict(name="t", organelle_cap=2, nuclear_chrom_cap=0, refseq_transcript_cap=0,
                barcode_cap=5, genbank_long_cap=0, predicted_cap=0)
    base.update(kw)
    return RefModeConfig(**base)


PSBA = "Allocasuarina thalassoscopica trnH-psbA intergenic spacer, partial sequence; chloroplast"


# ---------------------------------------------------------------------------
# Keyword matching
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("title,locus", [
    ("Allocasuarina trnH-psbA intergenic spacer, partial sequence; chloroplast", "psbA-trnH"),
    ("Acacia psbA-trnH intergenic spacer", "psbA-trnH"),
    ("Acacia PSBA-TRNH spacer", "psbA-trnH"),
    ("Acacia trnH(GUG)-psbA spacer", "psbA-trnH"),
    ("Acacia trnH-GUG-psbA spacer", "psbA-trnH"),
    ("Acacia psbA/trnH IGS", "psbA-trnH"),
    ("Acacia psbA_trnH region", "psbA-trnH"),
    ("Acacia psbA–trnH spacer", "psbA-trnH"),          # en dash
    ("Acacia psbA‐trnH spacer", "psbA-trnH"),          # unicode hyphen
    ("Acacia psbA to trnH spacer", "psbA-trnH"),
    ("Poa trnS-trnG intergenic spacer", "trnS-trnG"),
    ("Poa trnS(GCU)-trnG(UCC) spacer", "trnS-trnG"),
    ("Poa trnG-trnS spacer", "trnS-trnG"),
    ("Carex rpl32-trnL(UAG) spacer", "rpl32-trnL"),
    ("Carex trnL-rpl32 spacer", "rpl32-trnL"),
    ("Poa atpF-atpH intergenic spacer", "atpF-atpH"),
    ("Poa atpH-atpF spacer", "atpF-atpH"),
    ("Empetrum trnS-psbZ intergenic spacer", "trnS-psbZ"),
    ("Berberis ycf6-psbM intergenic spacer", "ycf6-psbM"),
    ("Berberis psbM-ycf6 intergenic spacer", "ycf6-psbM"),
    ("Banksia ndhF gene, partial cds; chloroplast", "ndhF"),
    ("Banksia rps16 intron, partial sequence; plastid", "rps16"),
    ("Carex rpl16 intron; chloroplast", "rpl16"),
    ("Drimys rpoB gene, partial cds; chloroplast", "rpoB"),
    ("Drimys rpoC1 gene, partial cds; chloroplast", "rpoC1"),
    ("Drimys rpoC2 gene, partial cds; chloroplast", "rpoC2"),
    ("Poa ycf1 gene, partial cds; chloroplast", "ycf1"),
    ("Poa accD gene, partial cds; chloroplast", "accD"),
])
def test_locus_keywords_match(title, locus):
    assert classify_plastid_locus(title) == locus


@pytest.mark.parametrize("title", [
    "Bacillus subtilis rpoB gene, partial cds",              # bacterial rpoB: no plastid context
    "Homo sapiens RPL16 mRNA",                                # nuclear ribosomal protein
    "Mus musculus accD-like mRNA",
    "Pinus sylvestris rbcL gene, complete cds",               # already a v1.1.0 barcode
    "Quercus matK gene; chloroplast",
    "Arabidopsis psbA gene, complete cds; chloroplast",       # bare gene, not a spacer
    "Homo sapiens trnH tRNA",                                 # bare tRNA, no spacer partner
    "unrelated title",
    "",
])
def test_locus_keywords_do_not_overmatch(title):
    assert classify_plastid_locus(title) == ""


def test_alias_pairs_resolve_to_same_locus():
    assert (classify_plastid_locus("x trnH-psbA y")
            == classify_plastid_locus("x psbA-trnH y") == "psbA-trnH")


def test_locus_names_cover_requested_set():
    assert {"psbA-trnH", "trnS-trnG", "rpl32-trnL", "atpF-atpH", "trnS-psbZ",
            "ycf6-psbM", "ndhF", "rps16", "rpl16", "rpoB", "rpoC1", "rpoC2",
            "ycf1", "accD"} == set(PLASTID_LOCUS_NAMES)


def test_v110_tier_classifier_unchanged_for_spacer():
    """classify_sequence_tier() itself is not touched by the fix: a short plastid
    spacer is still tier 7 'gbs' there (the fix acts in selection, opt-in)."""
    assert classify_sequence_tier("ON594415.1", 444, PSBA) == (7, "gbs")


# ---------------------------------------------------------------------------
# Selection: option off == v1.1.0
# ---------------------------------------------------------------------------

def _fixture_records():
    return [
        _rec("NC_000001.1", "Allocasuarina thalassoscopica chloroplast, complete genome", 150000),
        _rec("AY191642.1", "Allocasuarina thalassoscopica matK gene, partial cds; chloroplast", 1400),
        _rec("ON594127.1", "Allocasuarina thalassoscopica rbcL gene, partial cds; chloroplast", 392),
        _rec("ON594415.1", PSBA, 444),
        _rec("KM191701.1", "Allocasuarina thalassoscopica psbA-trnH intergenic spacer", 418),
        _rec("JF420160.1", "Allocasuarina thalassoscopica psbA-trnH intergenic spacer", 430),
        _rec("EU000001.1", "Allocasuarina thalassoscopica ndhF gene, partial cds; chloroplast", 900),
        _rec("XM_000001.1", "PREDICTED: Allocasuarina psbA-trnH like", 1500),
    ]


def test_option_off_matches_v110_selection_and_ignores_new_fields():
    recs = _fixture_records()
    default_sel = select_accessions_by_tier(recs, _cfg())
    explicit_off = select_accessions_by_tier(recs, _cfg(refking_locus_fix=False, refking_locus_cap=1))
    assert default_sel == explicit_off
    # v1.1.0 behaviour: spacers are NOT selected (tier 7 'gbs', cap 0).
    for acc in ("ON594415.1", "KM191701.1", "JF420160.1"):
        assert acc not in default_sel
    # ndhF with plastid context was ALREADY excluded by v1.1.0 here (gbs).
    assert "EU000001.1" not in default_sel


def test_option_off_ignores_report_object():
    rep = LocusCompletenessReport()
    select_accessions_by_tier(_fixture_records(), _cfg(), locus_report=rep)
    assert rep.n_taxa_evaluated == 0


def test_option_off_sort_order_is_input_order_dependent_like_before():
    """Off keeps the stable-sort semantics (no accession tie-break), i.e. unchanged."""
    a = _rec("AB000001.1", "Poa rbcL gene, partial cds", 600)
    b = _rec("AB000002.1", "Poa rbcL gene, partial cds", 600)
    cfg = _cfg(barcode_cap=1)
    assert select_accessions_by_tier([a, b], cfg) == ["AB000001.1"]
    assert select_accessions_by_tier([b, a], cfg) == ["AB000002.1"]


# ---------------------------------------------------------------------------
# Selection: option on
# ---------------------------------------------------------------------------

def test_option_on_recovers_spacers_and_records_barcode_subtype():
    sub = {}
    sel = select_accessions_by_tier(_fixture_records(), _cfg(refking_locus_fix=True), subtype_out=sub)
    assert "ON594415.1" in sel or "KM191701.1" in sel
    assert "EU000001.1" in sel                                   # ndhF with plastid context
    assert sub["ON594415.1" if "ON594415.1" in sel else "KM191701.1"] == "barcode"
    assert "XM_000001.1" not in sel                               # predicted never promoted
    assert "NC_000001.1" in sel                                   # organelle genome untouched
    assert sub["NC_000001.1"] == "plastid"
    # existing barcodes still selected
    assert "AY191642.1" in sel and "ON594127.1" in sel


def test_cap_per_locus_with_default_cap():
    assert REFKING_LOCUS_CAP_DEFAULT == 2
    assert _cfg().refking_locus_cap == REFKING_LOCUS_CAP_DEFAULT
    assert _cfg().refking_locus_fix is False
    recs = [_rec(f"AB00000{i}.1", "Poa psbA-trnH intergenic spacer", 400 + i) for i in range(5)]
    sel = select_accessions_by_tier(recs, _cfg(refking_locus_fix=True))
    assert len(sel) == 2
    assert sel == ["AB000004.1", "AB000003.1"]                     # longest first


def test_cap_one_and_per_locus_independence():
    recs = (
        [_rec(f"AB00000{i}.1", "Poa psbA-trnH intergenic spacer", 400 + i) for i in range(3)]
        + [_rec(f"CD00000{i}.1", "Poa trnS-trnG intergenic spacer", 500 + i) for i in range(3)]
    )
    sel = select_accessions_by_tier(recs, _cfg(refking_locus_fix=True, refking_locus_cap=1))
    assert sorted(sel) == ["AB000002.1", "CD000002.1"]
    sel2 = select_accessions_by_tier(recs, _cfg(refking_locus_fix=True, refking_locus_cap=2))
    assert len(sel2) == 4


def test_locus_budget_does_not_consume_flat_barcode_budget():
    flat = [_rec(f"EF00000{i}.1", "Poa rbcL gene, partial cds", 700 + i) for i in range(5)]
    spacers = [_rec(f"AB00000{i}.1", "Poa psbA-trnH intergenic spacer", 400 + i) for i in range(3)]
    sel = select_accessions_by_tier(flat + spacers, _cfg(refking_locus_fix=True, barcode_cap=5))
    assert sum(a.startswith("EF") for a in sel) == 5
    assert sum(a.startswith("AB") for a in sel) == 2


def test_ties_are_broken_deterministically_by_accession():
    """Equal tier, priority and length: accession order decides, regardless of input order."""
    recs = [_rec(f"GH00000{i}.1", "Poa psbA-trnH intergenic spacer", 420) for i in range(6)]
    cfg = _cfg(refking_locus_fix=True, refking_locus_cap=2)
    expected = ["GH000000.1", "GH000001.1"]
    rng = random.Random(7)
    for _ in range(20):
        shuffled = recs[:]
        rng.shuffle(shuffled)
        assert select_accessions_by_tier(shuffled, cfg) == expected


def test_refseq_priority_still_beats_length_then_accession():
    refseq = _rec("NC_000009.1", "Poa psbA-trnH intergenic spacer", 300)
    genbank = [_rec(f"IJ00000{i}.1", "Poa psbA-trnH intergenic spacer", 450) for i in range(3)]
    sel = select_accessions_by_tier(genbank + [refseq], _cfg(refking_locus_fix=True, refking_locus_cap=2))
    assert sel[0] == "NC_000009.1"
    assert sel[1] == "IJ000000.1"


def test_fix_requires_barcode_cap_positive():
    recs = [_rec("AB000001.1", "Poa psbA-trnH intergenic spacer", 420)]
    assert select_accessions_by_tier(recs, _cfg(refking_locus_fix=True, barcode_cap=0)) == []


def test_min_length_barcode_floor_still_applies():
    short = _rec("AB000001.1", "Poa psbA-trnH intergenic spacer", 350)
    cfg = _cfg(refking_locus_fix=True, min_length_barcode=400)
    assert select_accessions_by_tier([short], cfg) == []


def test_scaffold_and_skip_never_promoted():
    r = _rec("AB000001.1", "Poa psbA-trnH intergenic spacer unplaced genomic scaffold", 5000)
    assert r.subtype == "skip"
    assert select_accessions_by_tier([r], _cfg(refking_locus_fix=True)) == []


@pytest.mark.parametrize("title", [
    "Pyrus accD-rbcL intergenic spacer, partial sequence; chloroplast",
    "Urochloa rbcL-accD intergenic spacer; chloroplast",
    "Poa accD gene and matK gene, partial cds; chloroplast",
    "Erica accD gene; chloroplast; internal transcribed spacer 1",
    "Poa accD gene; chloroplast; ITS2",
    "Poa accD gene; chloroplast; COI",
])
def test_core_gene_title_not_relabelled_as_locus(title):
    assert builddb._names_core_barcode_gene(title)
    # a core-gene record keeps its ordinary barcode budget: 5 such records all survive
    # even though the per-locus cap is 2 (identical to the option-off selection)
    recs = [_rec(f"AB00000{i}.1", title, 450 + i) for i in range(5)]
    assert all(r.subtype == "barcode" for r in recs)
    sel = select_accessions_by_tier(recs, _cfg(refking_locus_fix=True, refking_locus_cap=2))
    assert sorted(sel) == sorted(select_accessions_by_tier(recs, _cfg()))
    assert len(sel) == 5


def test_accd_rbcl_uses_barcode_budget_not_locus_cap():
    recs = [_rec(f"AB00000{i}.1", "Pyrus accD-rbcL intergenic spacer; chloroplast", 450 + i)
            for i in range(4)]
    assert all(r.subtype == "barcode" for r in recs)
    rep = LocusCompletenessReport()
    sel = select_accessions_by_tier(recs, _cfg(refking_locus_fix=True, refking_locus_cap=2),
                                    locus_report=rep)
    assert len(sel) == 4                      # barcode_cap=5, not the locus cap of 2
    assert not any(s["n_candidates"] for s in rep._stats.values())


def test_core_gene_does_not_displace_flat_budget_via_locus_keys():
    core = [_rec(f"EF00000{i}.1", "Pyrus accD-rbcL intergenic spacer; chloroplast", 700 + i) for i in range(5)]
    sel = select_accessions_by_tier(core, _cfg(refking_locus_fix=True, barcode_cap=5))
    assert len(sel) == 5


@pytest.mark.parametrize("title,expected", [
    ("Poa trnL-trnF intergenic spacer; chloroplast", False),
    ("Poa psbA-trnH intergenic spacer; chloroplast", False),
    ("Poa accD gene, partial cds; chloroplast", False),
    ("Platanthera isolate CO1.1 psbA-trnH intergenic spacer", False),   # isolate name, not COI
    ("Platanthera clone CO1-3 psbA-trnH intergenic spacer", False),
    ("Platanthera COI gene, partial cds", True),
    ("Platanthera CO1 gene, partial cds", True),
    ("Pyrus rbcL gene", True),
    ("Pyrus accD-rbcL spacer", True),
    ("Poa maturase K gene", True),
    ("Erica internal transcribed spacer 2", True),
    ("Erica ITS1 region", True),
    ("Poa trnL-trnF spacer; rbcL", True),
    ("", False),
])
def test_names_core_barcode_gene(title, expected):
    assert builddb._names_core_barcode_gene(title) is expected


def test_spacer_without_core_gene_still_locus_record():
    # psbA-trnH without a core gene is still relabelled and capped per locus
    recs = [_rec(f"AB00000{i}.1", "Poa psbA-trnH intergenic spacer", 400 + i) for i in range(5)]
    assert len(select_accessions_by_tier(recs, _cfg(refking_locus_fix=True))) == 2
    # isolate name CO1.1 does not exempt a real spacer
    iso = [_rec(f"AB00000{i}.1", "Poa isolate CO1.1 psbA-trnH intergenic spacer", 400 + i) for i in range(5)]
    assert len(select_accessions_by_tier(iso, _cfg(refking_locus_fix=True))) == 2


def test_plastid_spacer_with_trnl_trnf_pattern_unchanged():
    # trnL-trnF is not in PLASTID_LOCUS_PATTERNS: classifier result unchanged by the tweak
    assert classify_plastid_locus("Poa trnL-trnF intergenic spacer; chloroplast") == ""
    assert classify_plastid_locus("Poa rpl32-trnL intergenic spacer") == "rpl32-trnL"


def test_default_off_unchanged_with_core_gene_titles():
    recs = _fixture_records() + [
        _rec("ZZ000001.1", "Pyrus accD-rbcL intergenic spacer; chloroplast", 450),
        _rec("ZZ000002.1", "Erica accD gene; chloroplast; ITS", 450),
    ]
    assert (select_accessions_by_tier(recs, _cfg())
            == select_accessions_by_tier(recs, _cfg(refking_locus_fix=False, refking_locus_cap=1)))


def test_total_cap_respected():
    recs = [_rec(f"AB00000{i}.1", "Poa psbA-trnH intergenic spacer", 400 + i) for i in range(3)]
    sel = select_accessions_by_tier(recs, _cfg(refking_locus_fix=True), total_cap=1)
    assert len(sel) == 1


# ---------------------------------------------------------------------------
# Completeness report
# ---------------------------------------------------------------------------

def test_report_counts_kept_dropped_and_zero_loci():
    recs = (
        [_rec(f"AB00000{i}.1", "Poa psbA-trnH intergenic spacer", 400 + i) for i in range(4)]
        + [_rec("CD000001.1", "Poa ndhF gene; chloroplast", 800)]
    )
    rep = LocusCompletenessReport(2)
    select_accessions_by_tier(recs, _cfg(refking_locus_fix=True, refking_locus_cap=2), locus_report=rep)
    d = rep.to_dict()
    assert d["locus_cap"] == 2 and d["n_taxa_evaluated"] == 1
    assert d["loci_requested"] == list(PLASTID_LOCUS_NAMES)
    p = d["loci"]["psbA-trnH"]
    assert (p["n_candidates"], p["n_kept"], p["n_dropped_by_cap"], p["n_dropped_other"]) == (4, 2, 2, 0)
    assert p["n_taxa_with_candidates"] == 1 and p["n_taxa_zero_kept"] == 0
    assert d["loci"]["ndhF"]["n_kept"] == 1
    assert "rps16" in d["loci_with_zero_records"]
    assert "psbA-trnH" not in d["loci_with_zero_records"]
    assert d["loci_with_zero_kept"] == []


def test_report_zero_kept_when_dropped_by_other_filter():
    short = _rec("AB000001.1", "Poa psbA-trnH intergenic spacer", 350)
    rep = LocusCompletenessReport(2)
    select_accessions_by_tier([short], _cfg(refking_locus_fix=True, min_length_barcode=400), locus_report=rep)
    d = rep.to_dict()
    assert d["loci"]["psbA-trnH"]["n_dropped_other"] == 1
    assert d["loci"]["psbA-trnH"]["n_taxa_zero_kept"] == 1
    assert d["loci_with_zero_kept"] == ["psbA-trnH"]


def test_report_accumulates_across_taxa_and_tsv():
    rep = LocusCompletenessReport(2)
    cfg = _cfg(refking_locus_fix=True)
    select_accessions_by_tier([_rec("AB000001.1", "Poa psbA-trnH intergenic spacer", 400)], cfg, locus_report=rep)
    select_accessions_by_tier([_rec("AB000002.1", "Poa rbcL gene", 400)], cfg, locus_report=rep)
    d = rep.to_dict()
    assert d["n_taxa_evaluated"] == 2
    assert d["loci"]["psbA-trnH"]["n_taxa_with_candidates"] == 1
    tsv = rep.to_tsv().splitlines()
    assert tsv[0].split("\t")[0] == "locus"
    assert {line.split("\t")[0] for line in tsv[1:]} == set(PLASTID_LOCUS_NAMES)


def test_write_report_manifest_fields(tmp_path):
    rep = LocusCompletenessReport(1)
    select_accessions_by_tier(
        [_rec("AB000001.1", "Poa psbA-trnH intergenic spacer", 400)],
        _cfg(refking_locus_fix=True, refking_locus_cap=1), locus_report=rep,
    )
    paths = write_locus_completeness_report(rep, tmp_path / "batch_shared", n_sequences=123)
    m = json.loads(paths["json"].read_text())
    assert m["artifact_type"] == "last_db_locus_report"
    assert m["n_sequences"] == 123
    assert m["build_parameters"]["refking_locus_fix"] is True
    assert m["build_parameters"]["refking_locus_cap"] == 1
    lc = m["source"]["locus_completeness"]
    assert lc["loci"]["psbA-trnH"]["n_kept"] == 1
    assert "rps16" in lc["loci_with_zero_records"]
    assert paths["tsv"].read_text().startswith("locus\t")


# ---------------------------------------------------------------------------
# extract_sequences_tier_sorted wiring (per-kingdom config + report)
# ---------------------------------------------------------------------------

@pytest.fixture
def fake_fetch(monkeypatch):
    fetched = {}

    def _fake(accessions, blast_db_dir, output_fasta, env=None, verbose=False):
        fetched["acc"] = list(accessions)
        return len(accessions)

    monkeypatch.setattr(builddb, "_fetch_sequences_by_accession", _fake)
    return fetched


def _extract(tmp_path, ref_mode_override, fetched, kingdoms=None):
    recs = {"1": _fixture_records()}
    rep = LocusCompletenessReport(ref_mode_override.refking_locus_cap)
    extract_sequences_tier_sorted(
        {"1"}, tmp_path, tmp_path / "o.fa", ref_mode_override=ref_mode_override,
        preloaded_per_taxid=recs, taxon_kingdoms=kingdoms, verbose=False, locus_report=rep,
    )
    return rep


def test_extract_with_plants_kingdom_carries_fix_through(tmp_path, fake_fetch):
    base = dataclasses.replace(builddb._REF_MODES["organelles-prokaryotes"],
                               refking_locus_fix=True, refking_locus_cap=2)
    rep = _extract(tmp_path, base, fake_fetch, kingdoms={"1": "plants"})
    assert "ON594415.1" in fake_fetch["acc"] or "KM191701.1" in fake_fetch["acc"]
    assert rep.n_taxa_evaluated == 1
    assert rep.to_dict()["loci"]["psbA-trnH"]["n_kept"] == 2


def test_extract_default_config_unchanged(tmp_path, fake_fetch):
    base = builddb._REF_MODES["organelles-prokaryotes"]
    assert base.refking_locus_fix is False
    rep = LocusCompletenessReport()
    extract_sequences_tier_sorted(
        {"1"}, tmp_path, tmp_path / "o.fa", ref_mode_override=base,
        preloaded_per_taxid={"1": _fixture_records()}, taxon_kingdoms={"1": "plants"},
        verbose=False, locus_report=rep,
    )
    for acc in ("ON594415.1", "KM191701.1", "JF420160.1"):
        assert acc not in fake_fetch["acc"]
    assert rep.n_taxa_evaluated == 0


def test_kingdom_config_not_mutated_when_off():
    base = builddb._REF_MODES["organelles-prokaryotes"]
    k = get_kingdom_ref_config("plants", base)
    assert builddb._apply_locus_fix_to_taxon_config(k, base) is k


def test_plants_spacers_recovered_in_real_plants_config():
    """Under the real per-kingdom plants config (gbs/gbl cap 0) the spacers are lost
    in v1.1.0 and recovered with the fix."""
    base = builddb._REF_MODES["organelles-prokaryotes"]
    plants = get_kingdom_ref_config("plants", base)
    recs = _fixture_records()
    off = select_accessions_by_tier(recs, plants)
    assert not any(a in off for a in ("ON594415.1", "KM191701.1", "JF420160.1"))
    on_cfg = builddb._apply_locus_fix_to_taxon_config(
        plants, dataclasses.replace(base, refking_locus_fix=True))
    on = select_accessions_by_tier(recs, on_cfg)
    assert sum(a in on for a in ("ON594415.1", "KM191701.1", "JF420160.1")) == 2


# ---------------------------------------------------------------------------
# CLI / guards
# ---------------------------------------------------------------------------

def _parse(argv):
    from fillet.cli import build_parser
    return build_parser().parse_args(argv)


_BATCH = ["batch", "--metadata", "m.xlsx", "--outdir", "/out", "--nodes", "n.dmp"]


def test_cli_defaults_off():
    ns = _parse(_BATCH)
    assert ns.refking_locus_fix is False
    assert ns.refking_locus_cap is None


def test_cli_flags_parse():
    ns = _parse(_BATCH + ["--refking-locus-fix", "--refking-locus-cap", "1"])
    assert ns.refking_locus_fix is True and ns.refking_locus_cap == 1


def test_cli_flag_not_on_metagenome_or_batch_metagenome():
    from fillet.cli import build_parser
    subs = build_parser()._subparsers._group_actions[0].choices
    for cmd in ("metagenome", "batch-metagenome"):
        assert "refking_locus_fix" not in {a.dest for a in subs[cmd]._actions}


def test_guard_cap_without_fix_is_error():
    from fillet.preflight_guards import batch_guard_errors
    errors, _w = batch_guard_errors(_parse(_BATCH + ["--refking-locus-cap", "2"]))
    assert any("--refking-locus-cap requires --refking-locus-fix" in e for e in errors)


def test_guard_cap_must_be_positive():
    from fillet.preflight_guards import batch_guard_errors
    errors, _w = batch_guard_errors(_parse(_BATCH + ["--refking-locus-fix", "--refking-locus-cap", "0"]))
    assert any(">= 1" in e for e in errors)


def test_guard_no_shared_db_refuses_fix():
    from fillet.preflight_guards import batch_guard_errors
    errors, _w = batch_guard_errors(_parse(_BATCH + ["--no-shared-db", "--refking-locus-fix"]))
    assert any("--refking-locus-fix" in e for e in errors)


def test_guard_fix_alone_ok():
    from fillet.preflight_guards import batch_guard_errors
    errors, _w = batch_guard_errors(_parse(_BATCH + ["--refking-locus-fix"]))
    assert not any("refking" in e for e in errors)


def test_cmd_batch_passes_options_to_pipeline():
    from unittest.mock import patch
    from fillet import cli as cli_module
    args = _parse(_BATCH + ["--yes", "--refking-locus-fix", "--refking-locus-cap", "1"])
    with patch("fillet.batch.run_batch_pipeline") as mock_run:
        cli_module.cmd_batch(args)
    assert mock_run.call_count == 1
    kw = mock_run.call_args.kwargs
    assert kw["refking_locus_fix"] is True and kw["refking_locus_cap"] == 1


def test_cmd_batch_default_passes_off():
    from unittest.mock import patch
    from fillet import cli as cli_module
    args = _parse(_BATCH + ["--yes"])
    with patch("fillet.batch.run_batch_pipeline") as mock_run:
        cli_module.cmd_batch(args)
    kw = mock_run.call_args.kwargs
    assert kw["refking_locus_fix"] is False and kw["refking_locus_cap"] is None
