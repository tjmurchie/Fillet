"""Captive/cultivated-prone cap (palaeo_geo / plausibility) and the researcher plausibility
review sheet (relic_lca flags, plausibility_review writer, palaeo_geo.load_plausible_taxa)."""
from __future__ import annotations

import argparse
import dataclasses
import importlib.util
from collections import Counter
from pathlib import Path

import pytest

from fillet import palaeo_geo as pg
from fillet import plausibility_review as pr
from fillet import relic_lca
from fillet.plausibility import (
    EVIDENCE_SETTING_KEYS, PlausibilityConfig, plausibility_fingerprint,
)
from fillet.relic_lca import (
    PLAUS_REVIEW_VALUES, ReadAssignment, TaxonSummary, _regional_deciding_row,
    plausibility_review_flag, summarize_assignments,
)
from fillet.taxonomy import Taxon, Taxonomy

P = pg.GeoParams()
HAVE_OPENPYXL = importlib.util.find_spec("openpyxl") is not None


@pytest.fixture(scope="module")
def tax():
    rows = [
        ("1", "1", "no rank", "root"),
        ("10", "1", "kingdom", "Metazoa"),
        ("13", "10", "class", "Mammalia"),
        ("140", "13", "family", "Suidae"),
        ("141", "140", "genus", "Sus"),
        ("142", "141", "species", "Sus scrofa"),
        ("30", "10", "class", "Aves"),
        ("300", "30", "family", "Phasianidae"),
        ("301", "300", "genus", "Pavo"),
        ("302", "301", "species", "Pavo cristatus"),
        ("303", "301", "species", "Pavo muticus"),
        ("304", "302", "subspecies", "Pavo cristatus sub_a"),
        ("305", "300", "genus", "Gallus"),
        ("306", "305", "species", "Gallus sonneratii"),
        ("20", "1", "kingdom", "Viridiplantae"),
        ("200", "20", "genus", "Ginkgo"),
        ("201", "200", "species", "Ginkgo biloba"),
    ]
    return Taxonomy({r[0]: Taxon(r[0], r[1], r[2], r[3]) for r in rows})


@pytest.fixture(scope="module")
def index(tax):
    return pg.NameIndex(tax, {})


def _g(key, name, tier=0, occ=500):
    return pg.GbifEntry(key=key, name=name, tier=tier, occurrences=occ, taxid=key,
                        genus_key=name.split()[0])


def _palaeo(rows=None):
    return pg.PalaeoResult(rows=rows or {}, coverage={}, radii=(300.0, 750.0, 2100.0),
                           window_hi=40000.0, far_envelope=120000.0, site_landmass="x",
                           verdicts_enabled=True, blocked_verdicts=Counter())


def _prow(key, name, cat, w, basis=""):
    return pg.PalaeoRow(key=key, name=name, rank="species", category=cat, weight=w,
                        region="r", taxid=key, genus_key=name.split()[0], evidence_basis=basis)


CAPTIVE = ("Pavo cristatus", "Ginkgo")


def _merge(index, gbif, palaeo=None, captive=CAPTIVE, plausible=None, never=()):
    ctx = pg.TaxonContext(index=index, captive_prone=list(captive), never_implausible=list(never),
                          plausible_taxa=plausible or {})
    diag = {}
    out = pg.merge_tables(palaeo or _palaeo(), gbif, P, gbif_basis_observation_only=True,
                          diagnostics=diag, taxon_class=ctx.merge_classifier(9000.0))
    return out, diag


# ---------------------------------------------------------------------------
# Part B: captive / cultivated-prone cap
# ---------------------------------------------------------------------------

def test_bundled_captive_list_is_small_and_every_entry_has_a_reason():
    names = pg.load_captive_prone(pg.default_captive_prone_path())
    assert 10 <= len(names) <= 80
    assert all(names.values())
    for must in ("Pavo cristatus", "Ginkgo", "Wollemia", "Phoenicopterus ruber"):
        assert must in names
    # wild-range taxa must not be listed
    for never in ("Phoenicopterus roseus", "Phoenicopterus chilensis", "Phoenicopterus", "Pavo",
                  "Spheniscus", "Cotoneaster", "Cacatua", "Buddleja"):
        assert never not in names


def test_captive_list_entry_without_reason_is_rejected(tmp_path):
    f = tmp_path / "c.tsv"
    f.write_text("taxon\trank\treason\nGinkgo\tgenus\t\n")
    with pytest.raises(ValueError, match="no reason"):
        pg.load_captive_prone(f)


def test_gbif_only_support_of_captive_taxon_is_neutral(index):
    gbif = {"302": _g("302", "Pavo cristatus"), "304": _g("304", "Pavo cristatus sub_a"),
            "201": _g("201", "Ginkgo biloba"), "303": _g("303", "Pavo muticus"),
            "306": _g("306", "Gallus sonneratii")}
    out, diag = _merge(index, gbif)
    for n in ("Pavo cristatus", "Pavo cristatus sub_a", "Ginkgo biloba"):
        r = out[n]
        assert r["plausibility_category"] == pg.CAT_NEUTRAL_CAPTIVE, n
        assert r["weight"] == "1.0" and r["eco_support"] == "0"
        assert r["gbif_occurrences"] == "500"
    assert diag["captive_prone_capped"] == 3
    # sibling species and relatives of a listed species are untouched (list is not an ancestor rule)
    assert out["Pavo muticus"]["eco_support"] == "1" and out["Gallus sonneratii"]["eco_support"] == "1"


def test_cap_is_off_without_list_and_bypassed_by_plausible_taxa(index):
    gbif = {"302": _g("302", "Pavo cristatus")}
    out, _ = _merge(index, gbif, captive=())
    assert out["Pavo cristatus"]["plausibility_category"] == "extant_in_region"
    out, diag = _merge(index, gbif, plausible={"Pavo cristatus": None})
    assert out["Pavo cristatus"]["eco_support"] == "1" and diag["captive_prone_capped"] == 0


def test_real_fossil_record_of_captive_taxon_is_not_capped(index):
    p = _palaeo({"201": _prow("201", "Ginkgo biloba", pg.CAT_FOSSIL_NEARBY, 0.875, basis="local")})
    out, _ = _merge(index, {"201": _g("201", "Ginkgo biloba", tier=0)}, palaeo=p)
    r = out["Ginkgo biloba"]
    assert r["plausibility_category"] == pg.CAT_FOSSIL_NEARBY and r["eco_support"] == "1"
    assert r["weight"] == "0.875"  # fossil row stands; GBIF cannot upgrade it
    p = _palaeo({"201": _prow("201", "Ginkgo biloba", pg.CAT_FOSSIL_NATIVE, 1.25)})
    out, _ = _merge(index, {}, palaeo=p)
    assert out["Ginkgo biloba"]["eco_support"] == "1"


def test_broad_fossil_row_outranked_by_gbif_becomes_neutral_not_doubt(index):
    p = _palaeo({"201": _prow("201", "Ginkgo biloba", pg.CAT_FOSSIL_BROAD, 0.55, basis="local")})
    out, diag = _merge(index, {"201": _g("201", "Ginkgo biloba", tier=1)}, palaeo=p)
    r = out["Ginkgo biloba"]
    assert r["plausibility_category"] == pg.CAT_NEUTRAL_CAPTIVE and r["weight"] == "1.0"
    assert r["eco_support"] == "0" and diag["captive_prone_capped"] == 1
    # without a qualifying GBIF row the broad fossil row stands
    out, _ = _merge(index, {}, palaeo=p)
    assert out["Ginkgo biloba"]["plausibility_category"] == pg.CAT_FOSSIL_BROAD
    # without the list the (earlier) GBIF row wins
    out, _ = _merge(index, {"201": _g("201", "Ginkgo biloba", tier=1)}, palaeo=p, captive=())
    assert out["Ginkgo biloba"]["plausibility_category"] == "extant_nearby_region"


def test_pollen_only_support_of_captive_taxon_is_capped(index):
    p = _palaeo({"201": _prow("201", "Ginkgo biloba", pg.CAT_FOSSIL_NEARBY, 0.875, basis="pollen")})
    out, _ = _merge(index, {}, palaeo=p)
    r = out["Ginkgo biloba"]
    assert r["plausibility_category"] == pg.CAT_NEUTRAL_CAPTIVE and r["weight"] == "1.0"
    assert r["eco_support"] == "0" and r["evidence_basis"] == "pollen"


def test_implausible_verdict_of_captive_taxon_is_unchanged(index):
    p = _palaeo({"302": _prow("302", "Pavo cristatus", pg.CAT_IMPLAUSIBLE, 0.5)})
    with_cap, _ = _merge(index, {}, palaeo=p)
    without, _ = _merge(index, {}, palaeo=p, captive=())
    assert with_cap == without


def test_never_implausible_listing_wins_over_captive_listing(index):
    out, _ = _merge(index, {"302": _g("302", "Pavo cristatus")}, never=("Pavo cristatus",))
    assert out["Pavo cristatus"]["plausibility_category"] == pg.CAT_NEUTRAL_NEVER_LISTED


def test_captive_prone_in_fingerprint_and_switches():
    base = plausibility_fingerprint(PlausibilityConfig())
    off = plausibility_fingerprint(PlausibilityConfig(captive_prone=False))
    assert base["captive_prone"] is True and base["captive_prone_file"]
    assert off["captive_prone"] is False and off["captive_prone_file"] == ""
    assert base != off
    assert PlausibilityConfig(captive_prone=False).captive_prone_names() == []
    assert "Ginkgo" in PlausibilityConfig().captive_prone_names()


def test_captive_prone_custom_file_changes_fingerprint(tmp_path):
    f = tmp_path / "c.tsv"
    f.write_text("taxon\trank\treason\nGinkgo\tgenus\tornamental\n")
    cfg = PlausibilityConfig(captive_prone_path=str(f))
    assert cfg.captive_prone_names() == ["Ginkgo"]
    assert plausibility_fingerprint(cfg) != plausibility_fingerprint(PlausibilityConfig())


def test_cli_flags_parse_and_reach_evidence_settings():
    from fillet import cli

    assert "captive_prone" in EVIDENCE_SETTING_KEYS and "captive_prone_path" in EVIDENCE_SETTING_KEYS
    p = argparse.ArgumentParser()
    cli._add_never_implausible_args(p)
    ns = p.parse_args([])
    assert ns.captive_prone is True and ns.captive_prone_path is None
    ns = p.parse_args(["--no-captive-prone"])
    assert cli._evidence_settings_from_args(ns)["captive_prone"] is False
    ns = p.parse_args(["--captive-prone", "x.tsv"])
    assert cli._evidence_settings_from_args(ns)["captive_prone_path"] == "x.tsv"
    # the shared evidence default (no flag given) is "on"
    assert cli._evidence_settings_from_args(argparse.Namespace())["captive_prone"] is True


# ---------------------------------------------------------------------------
# Part A: flag derivation
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("row,flag", [
    ({"plausibility_category": "neutral_never_implausible"}, "domesticate_neutral"),
    ({"plausibility_category": "neutral_capped_fossil_native"}, "domesticate_neutral"),
    ({"plausibility_category": "neutral_capped_fossil_broad"}, "domesticate_neutral"),
    ({"plausibility_category": "neutral_gbif_palaeo_conflict"}, "gbif_palaeo_conflict"),
    ({"plausibility_category": "extant_broad_region",
      "plausibility_source": "gbif+palaeo_conflict"}, "gbif_palaeo_conflict"),
    ({"plausibility_category": "neutral_gbif_few_observations"}, "few_observations"),
    ({"plausibility_category": "fossil_nearby", "evidence_basis": "pollen"}, "pollen_capped"),
    ({"plausibility_category": "neutral_captive_prone"}, "captive_prone_neutral"),
    ({"plausibility_category": "implausible_fossil_range"}, "implausible"),
    ({"plausibility_category": "implausible_fossil_range_genus"}, "implausible"),
    ({"plausibility_category": "extant_in_region"}, ""),
    ({"plausibility_category": "fossil_native", "evidence_basis": "local"}, ""),
    ({"plausibility_category": "genus_only_neutral"}, ""),
    ({}, ""),
    (None, ""),
])
def test_flag_derivation(row, flag):
    assert plausibility_review_flag(row) == flag
    assert flag in PLAUS_REVIEW_VALUES + ("",)


def test_deciding_row_follows_eco_lookup_order(tax):
    reg = {"Sus": {"plausibility_category": "extant_in_region"},
           "Sus scrofa": {"plausibility_category": "neutral_never_implausible"}}
    assert _regional_deciding_row("142", tax, reg)["plausibility_category"] == "neutral_never_implausible"
    reg = {"Pavo": {"plausibility_category": "neutral_captive_prone"}}
    assert _regional_deciding_row("302", tax, reg)["plausibility_category"] == "neutral_captive_prone"
    assert _regional_deciding_row("302", tax, {}) is None


# ---------------------------------------------------------------------------
# Part A: classifier annotation, regression and sheet
# ---------------------------------------------------------------------------

def _assignments(taxid, n=4, sample="S1"):
    return [
        ReadAssignment(
            read_id=f"{sample}r{i}", sample_id=sample, assigned_taxid=taxid, assigned_name="",
            assigned_rank="", posterior=0.9, entropy=0.1, status="assigned", reason="",
            n_hits_raw=3, n_hits_used=3, best_hit_taxid=taxid, best_hit_name="",
            best_bitscore=300.0, best_pident=95.0, best_qcov=0.9, best_aln_len=50,
            best_subject_id="acc1", lca_taxid=taxid, lca_name="", damage_ct_5p=0.0,
            damage_ga_3p=0.0, damage_score=0.0, damage_computable=False,
        )
        for i in range(n)
    ]


REGIONAL = {
    "Sus scrofa": {"plausibility_category": "neutral_capped_fossil_native",
                   "plausibility_source": "palaeo_geo", "region": "W Europe",
                   "palaeo_min_km": "12", "palaeo_far_cells": "0", "taxid": "142"},
    "Pavo cristatus": {"plausibility_category": "neutral_captive_prone",
                       "plausibility_source": "gbif", "region": "W Europe",
                       "gbif_occurrences": "5465", "taxid": "302"},
    "Gallus sonneratii": {"plausibility_category": "extant_in_region",
                          "plausibility_source": "gbif", "taxid": "306", "weight": "1.25"},
}


def _summ(regional):
    asg = _assignments("142") + _assignments("302") + _assignments("306") + _assignments("201")
    cfg = {"summary": {"min_direct_reads_for_output": 1}}
    return summarize_assignments(tax_obj(), asg, config=cfg, regional_taxa=regional)


_TAX_CACHE = {}


def tax_obj():
    if "t" not in _TAX_CACHE:
        rows = [
            ("1", "1", "no rank", "root"), ("10", "1", "kingdom", "Metazoa"),
            ("13", "10", "class", "Mammalia"), ("140", "13", "family", "Suidae"),
            ("141", "140", "genus", "Sus"), ("142", "141", "species", "Sus scrofa"),
            ("30", "10", "class", "Aves"), ("300", "30", "family", "Phasianidae"),
            ("301", "300", "genus", "Pavo"), ("302", "301", "species", "Pavo cristatus"),
            ("305", "300", "genus", "Gallus"), ("306", "305", "species", "Gallus sonneratii"),
            ("20", "1", "kingdom", "Viridiplantae"), ("200", "20", "genus", "Ginkgo"),
            ("201", "200", "species", "Ginkgo biloba"),
        ]
        _TAX_CACHE["t"] = Taxonomy({r[0]: Taxon(r[0], r[1], r[2], r[3]) for r in rows})
    return _TAX_CACHE["t"]


def test_taxon_summary_fields_appended_last_and_filled():
    names = [f.name for f in dataclasses.fields(TaxonSummary)]
    # W24: later work (coarse coverage, evidence-tier fields) appended more columns AFTER these two, so they are no longer last;
    # what must hold is that the two stay adjacent, right after eco_implausibility_flag.
    i = names.index("plausibility_category")
    assert names[i - 1] == "eco_implausibility_flag" and names[i + 1] == "plausibility_review"
    by = {s.taxid: s for s in _summ(REGIONAL)}
    assert by["142"].plausibility_review == "domesticate_neutral"
    assert by["142"].plausibility_category == "neutral_capped_fossil_native"
    assert "plaus_review:domesticate_neutral" in by["142"].flags.split(";")
    assert by["302"].plausibility_review == "captive_prone_neutral"
    assert by["306"].plausibility_review == "" and by["306"].plausibility_category == "extant_in_region"
    assert not any(t.startswith("plaus_review") for t in by["306"].flags.split(";"))
    assert by["201"].plausibility_category == "" and by["201"].plausibility_review == ""


def test_annotation_changes_nothing_but_the_new_columns(monkeypatch):
    """Regression: with the review annotation switched off, every other TaxonSummary field is
    byte-identical (apart from the plaus_review flag token)."""
    on = {s.taxid: s for s in _summ(REGIONAL)}
    monkeypatch.setattr(relic_lca, "_regional_deciding_row", lambda *a, **k: None)
    off = {s.taxid: s for s in _summ(REGIONAL)}
    assert on.keys() == off.keys()
    for tid in on:
        a, b = dataclasses.asdict(on[tid]), dataclasses.asdict(off[tid])
        for d in (a, b):
            d.pop("plausibility_category"), d.pop("plausibility_review")
            d["flags"] = ";".join(t for t in d["flags"].split(";") if not t.startswith("plaus_review:"))
        assert repr(a) == repr(b), tid


def test_taxon_summary_header_golden():
    cols = [f.name for f in dataclasses.fields(TaxonSummary)]
    # existing leading columns untouched, new ones appended after the last pre-existing column
    assert cols[:5] == ["taxid", "name", "rank", "sample_id", "direct_hard_reads"]
    i = cols.index("eco_implausibility_flag")   # W24: appended-after-the-pre-existing-columns block; newer fields follow it
    assert cols[i:i + 3] == ["eco_implausibility_flag", "plausibility_category", "plausibility_review"]
    assert cols.index("plausibility_review") < cols.index("tier_scheme")


def test_review_sheet_rows_and_golden_header(tmp_path):
    rows = pr.build_review_rows(_summ(REGIONAL), REGIONAL, tax_obj(), 9000.0)
    assert pr.REVIEW_COLUMNS == [
        "taxon", "taxid", "category", "why_flagged", "evidence", "sample_age_years", "reads", "tier",
        "researcher_decision", "plausible_from_ka_BP", "note"]
    assert [r["taxon"] for r in rows] == ["Pavo cristatus", "Sus scrofa"]  # only flagged, sorted
    sus = rows[1]
    assert sus["why_flagged"] == "domesticate_neutral;age_dependent"
    assert "palaeo_min_km=12" in sus["evidence"] and "region=W Europe" in sus["evidence"]
    assert sus["sample_age_years"] == "9000" and sus["reads"] == "4"
    assert rows[0]["why_flagged"] == "captive_prone_neutral" and "gbif=" not in rows[0]["evidence"]
    assert all(r["researcher_decision"] == "" and r["note"] == "" for r in rows)
    out = pr.write_review_sheet(tmp_path / "x.plausibility_review.tsv", rows)
    lines = out[0].read_text().splitlines()
    assert lines[0].split("\t") == pr.REVIEW_COLUMNS and len(lines) == 3
    if HAVE_OPENPYXL:
        assert out[1].suffix == ".xlsx" and out[1].is_file()


def test_review_sheet_not_written_without_flagged_taxa(tmp_path):
    assert pr.write_review_sheet(tmp_path / "none.tsv", []) == []
    assert not (tmp_path / "none.tsv").exists()


def test_xlsx_twin_skipped_without_openpyxl(tmp_path, monkeypatch):
    import builtins
    real = builtins.__import__

    def fake(name, *a, **k):
        if name.startswith("openpyxl"):
            raise ImportError("no openpyxl")
        return real(name, *a, **k)

    monkeypatch.setattr(builtins, "__import__", fake)
    rows = [{c: "" for c in pr.REVIEW_COLUMNS} | {"taxon": "Sus scrofa", "taxid": "142"}]
    out = pr.write_review_sheet(tmp_path / "s.plausibility_review.tsv", rows)
    assert [p.suffix for p in out] == [".tsv"]


def test_site_age_from_provenance(tmp_path):
    t = tmp_path / "regional_taxa.tsv"
    t.write_text("name\n")
    (tmp_path / "regional_taxa.provenance.json").write_text('{"site": {"age_years": 13000.0}}')
    assert pr.site_age_years(t) == 13000.0
    assert pr.site_age_years(tmp_path / "other.tsv") is None


# ---------------------------------------------------------------------------
# Part A: loader (sheet layout, xlsx, penalise)
# ---------------------------------------------------------------------------

def _sheet(tmp_path, rows, name="sheet.tsv"):
    f = tmp_path / name
    cols = ["taxon", "taxid", "category", "why_flagged", "researcher_decision",
            "plausible_from_ka_BP", "note"]
    f.write_text("\t".join(cols) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
    return f


def test_loader_support_rows_taxid_then_name(tmp_path):
    f = _sheet(tmp_path, [
        ["Sus scrofa", "9823", "neutral_capped_fossil_native", "x", "support", "7", ""],
        ["Pavo cristatus", "", "neutral_captive_prone", "x", "Support", "", "wild here"],
        ["Ginkgo biloba", "201", "", "x", "neutral", "", ""],
        ["Zea mays", "4577", "", "x", "", "", ""],
    ])
    assert pg.load_plausible_taxa(f) == {"taxid:9823": 7.0, "Pavo cristatus": None}


def test_loader_rejects_penalise_and_bad_values(tmp_path):
    f = _sheet(tmp_path, [["Sus scrofa", "9823", "", "", "penalise", "", ""]])
    with pytest.raises(ValueError, match="penalise.*not supported"):
        pg.load_plausible_taxa(f)
    f = _sheet(tmp_path, [["Sus scrofa", "9823", "", "", "maybe", "", ""]], "b.tsv")
    with pytest.raises(ValueError, match="bad researcher_decision"):
        pg.load_plausible_taxa(f)
    f = _sheet(tmp_path, [["Sus scrofa", "9823", "", "", "support", "abc", ""]], "c.tsv")
    with pytest.raises(ValueError, match="plausible_from_ka_BP"):
        pg.load_plausible_taxa(f)


def test_loader_legacy_layout_unchanged(tmp_path):
    f = tmp_path / "plausible_taxa.tsv"
    f.write_text("# c\nname\tplausible_from_ka_BP\tnotes\nZea mays\t7\tmaize\nBos taurus\t\t\n")
    assert pg.load_plausible_taxa(f) == {"Zea mays": 7.0, "Bos taurus": None}
    assert pg.load_plausible_taxa(pg.default_plausible_taxa_path()) == {}
    assert pg.load_plausible_taxa(None) == {}


@pytest.mark.skipif(not HAVE_OPENPYXL, reason="openpyxl not installed")
def test_loader_xlsx_roundtrip(tmp_path):
    rows = [{c: "" for c in pr.REVIEW_COLUMNS} | d for d in (
        {"taxon": "Sus scrofa", "taxid": "9823", "researcher_decision": "support",
         "plausible_from_ka_BP": "7"},
        {"taxon": "Pavo cristatus", "taxid": "9049", "researcher_decision": "neutral"},
        {"taxon": "Gallus gallus", "taxid": "9031", "researcher_decision": "support"})]
    out = pr.write_review_sheet(tmp_path / "r.plausibility_review.tsv", rows)
    xlsx = out[1]
    assert pg.load_plausible_taxa(xlsx) == {"taxid:9823": 7.0, "taxid:9031": None}
    # the TSV twin gives the same answer
    assert pg.load_plausible_taxa(out[0]) == pg.load_plausible_taxa(xlsx)


@pytest.mark.skipif(not HAVE_OPENPYXL, reason="openpyxl not installed")
def test_loader_xlsx_penalise_rejected(tmp_path):
    rows = [{c: "" for c in pr.REVIEW_COLUMNS} | {"taxon": "Sus scrofa", "taxid": "9823",
                                                   "researcher_decision": "penalise"}]
    out = pr.write_review_sheet(tmp_path / "r.plausibility_review.tsv", rows)
    with pytest.raises(ValueError, match="penalise"):
        pg.load_plausible_taxa(out[1])


def test_end_to_end_sus_scrofa_sheet_decision_changes_table_and_key(tax, index, tmp_path):
    """Flagged Sus scrofa -> researcher sets support -> loaded -> eco_support on rebuild."""
    p = _palaeo({"142": _prow("142", "Sus scrofa", pg.CAT_FOSSIL_NATIVE, 1.25)})
    classes = {"Sus scrofa": "domesticate"}

    def build(plausible):
        ctx = pg.TaxonContext(index=index, never_implausible=["Sus scrofa"], never_classes=classes,
                              plausible_taxa=plausible)
        return pg.merge_tables(p, {"142": _g("142", "Sus scrofa")}, P, gbif_basis_observation_only=True,
                               taxon_class=ctx.merge_classifier(9000.0))

    before = build({})
    row = before["Sus scrofa"]
    assert row["plausibility_category"] == "neutral_capped_fossil_native" and row["eco_support"] == "0"
    assert plausibility_review_flag(row) == "domesticate_neutral"
    f = _sheet(tmp_path, [["Sus scrofa", "142", row["plausibility_category"], "domesticate_neutral",
                           "support", "", ""]])
    decl = pg.load_plausible_taxa(f)
    after = build(decl)
    assert after["Sus scrofa"]["plausibility_category"] == pg.CAT_FOSSIL_NATIVE
    assert after["Sus scrofa"]["eco_support"] == "1" and after["Sus scrofa"]["weight"] == "1.25"
    # the declaration is part of the cache key
    fa = plausibility_fingerprint(PlausibilityConfig(plausible_taxa_path=str(f)))
    fb = plausibility_fingerprint(PlausibilityConfig())
    assert fa != fb
