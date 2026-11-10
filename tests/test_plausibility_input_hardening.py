"""Loader / declaration validation, nearest-listed-taxon precedence, declared-plausible
neutral rows, review-sheet annotation fixes and tools/apply_tier_weight_variant.py."""
from __future__ import annotations

import importlib.util
import logging
from collections import Counter
from pathlib import Path

import pytest

from fillet import palaeo_geo as pg
from fillet.plausibility_review import _evidence
from fillet.relic_lca import plausibility_review_flag
from fillet.taxonomy import Taxon, Taxonomy

P = pg.GeoParams()
TOOL = Path(__file__).resolve().parents[1] / "tools" / "apply_tier_weight_variant.py"


def _write(path, text, encoding="utf-8"):
    path.write_bytes(text.encode(encoding))
    return path


# ---------------------------------------------------------------------------
# Loaders: BOM, CSV, taxid forms, whitespace, decisions
# ---------------------------------------------------------------------------

def test_bom_legacy_plausible_file_is_read(tmp_path):
    f = _write(tmp_path / "p.tsv", "﻿name\tplausible_from_ka_BP\tnotes\nZea mays\t1.5\t\nBos taurus\t\t\n")
    assert pg.load_plausible_taxa(f) == {"Zea mays": 1.5, "Bos taurus": None}


def test_bom_never_and_captive_lists_are_read(tmp_path):
    n = _write(tmp_path / "n.tsv", "﻿name\treason\tclass\nBos taurus\tdomesticate\tdomesticate\n")
    assert pg.load_name_list(n) == ["Bos taurus"]
    assert pg.load_never_classes(n) == {"Bos taurus": "domesticate"}
    c = _write(tmp_path / "c.tsv", "﻿taxon\trank\treason\nPavo cristatus\tspecies\tzoo\n")
    assert pg.load_captive_prone(c) == {"Pavo cristatus": "zoo"}


@pytest.mark.parametrize("text", ["name,plausible_from_ka_BP\nZea mays,1.5\n",
                                  "taxon;taxid;researcher_decision\nZea mays;4577;support\n"])
def test_comma_or_semicolon_file_raises(tmp_path, text):
    f = _write(tmp_path / "p.csv", text)
    with pytest.raises(ValueError, match="no tab"):
        pg.load_plausible_taxa(f)
    with pytest.raises(ValueError, match="no tab"):
        pg.load_name_list(f)
    with pytest.raises(ValueError, match="no tab"):
        pg.load_captive_prone(f)


def test_header_without_expected_column_raises(tmp_path):
    f = _write(tmp_path / "p.tsv", "species\tka\nZea mays\t1\n")
    with pytest.raises(ValueError, match="expected columns"):
        pg.load_plausible_taxa(f)


_SHEET = "taxon\ttaxid\tresearcher_decision\tplausible_from_ka_BP\n"


def test_sheet_quirks_float_taxid_spaces_blank_rows_and_case(tmp_path):
    f = _write(tmp_path / "s.tsv", _SHEET
               + "Zea mays\t4577.0\tSupport \t1.5\n"
               + "\t\t\t\n"
               + "Bos taurus\t9913\t SUPPORT\t\n"
               + "Ovis aries\t9940\tNeutral\t\n"
               + "Sus scrofa\t9823\t\t\n")
    assert pg.load_plausible_taxa(f) == {"taxid:4577": 1.5, "taxid:9913": None}


def test_sheet_bad_decisions_still_rejected(tmp_path):
    f = _write(tmp_path / "s.tsv", _SHEET + "Zea mays\t4577\tpenalise\t\n")
    with pytest.raises(ValueError, match="penalise"):
        pg.load_plausible_taxa(f)
    f = _write(tmp_path / "s2.tsv", _SHEET + "Zea mays\t4577\tmaybe\t\n")
    with pytest.raises(ValueError, match="bad researcher_decision"):
        pg.load_plausible_taxa(f)


@pytest.mark.parametrize("cell", ["abc", "nan", "-3", "inf", "7,5"])
def test_sheet_bad_ka_raises(tmp_path, cell):
    f = _write(tmp_path / "s.tsv", _SHEET + f"Zea mays\t4577\tsupport\t{cell}\n")
    with pytest.raises(ValueError, match="plausible-from age"):
        pg.load_plausible_taxa(f)


@pytest.mark.parametrize("spec", ["Zea mays:", "Zea mays:nan", "Zea mays:-1", "taxid:4577:abc"])
def test_plausible_taxon_spec_validation(spec):
    with pytest.raises(ValueError, match="plausible-from age"):
        pg.parse_plausible_spec(spec)


def test_plausible_taxon_spec_valid_forms():
    assert pg.parse_plausible_spec("Zea mays") == ("Zea mays", None)
    assert pg.parse_plausible_spec(" Zea mays:1.5 ") == ("Zea mays", 1.5)
    assert pg.parse_plausible_spec("Zea mays:0") == ("Zea mays", 0.0)
    assert pg.parse_plausible_spec("taxid:4577") == ("taxid:4577", None)
    assert pg.parse_plausible_spec("taxid:4577:7") == ("taxid:4577", 7.0)


def test_sheet_conflicting_and_duplicate_rows(tmp_path):
    conflict = _write(tmp_path / "a.tsv", _SHEET + "Zea mays\t4577\tsupport\t\nZea mays\t4577\tneutral\t\n")
    with pytest.raises(ValueError, match="conflicting rows"):
        pg.load_plausible_taxa(conflict)
    ages = _write(tmp_path / "b.tsv", _SHEET + "Zea mays\t4577\tsupport\t1\nZea mays\t4577\tsupport\t5\n")
    with pytest.raises(ValueError, match="conflicting rows"):
        pg.load_plausible_taxa(ages)
    same = _write(tmp_path / "c.tsv", _SHEET + "Zea mays\t4577\tsupport\t1\nZea mays\t4577\tsupport\t1.0\n")
    assert pg.load_plausible_taxa(same) == {"taxid:4577": 1.0}


# ---------------------------------------------------------------------------
# Taxonomy-backed behaviour
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def tax():
    rows = [
        ("1", "1", "no rank", "root"),
        ("10", "1", "kingdom", "Metazoa"),
        ("13", "10", "class", "Mammalia"),
        ("130", "13", "family", "Canidae"),
        ("131", "130", "genus", "Canis"),
        ("132", "131", "species", "Canis lupus"),
        ("133", "132", "subspecies", "Canis lupus familiaris"),
        ("134", "131", "species", "Canis latrans"),
    ]
    return Taxonomy({r[0]: Taxon(r[0], r[1], r[2], r[3]) for r in rows})


@pytest.fixture(scope="module")
def index(tax):
    return pg.NameIndex(tax, {})


def test_unmatched_declarations_warn_and_are_recorded(index, caplog):
    with caplog.at_level(logging.WARNING, logger=pg.log.name):
        ctx = pg.TaxonContext(index=index, plausible_taxa={"Nonexistent species": None,
                                                           "taxid:99999": 2.0,
                                                           "Canis lupus": None})
    assert sorted(ctx.unmatched_plausible) == ["Nonexistent species", "taxid:99999"]
    text = caplog.text
    assert "Nonexistent species" in text and "taxid:99999" in text and "Canis lupus" not in text


def _cls(index, listed, classes, plausible=None, age=20000.0):
    ctx = pg.TaxonContext(index=index, never_implausible=listed, never_classes=classes,
                          plausible_taxa=plausible or {})
    return ctx.merge_classifier(age)


def test_nearest_listed_taxon_wins_for_nested_never_list(index):
    # genus Canis wild_or_human, subspecies listed as a domesticate inside it
    f = _cls(index, ["Canis", "Canis lupus familiaris"],
             {"Canis": "wild_or_human", "Canis lupus familiaris": "domesticate"})
    assert f("133", "Canis lupus familiaris") == "neutral"      # the subspecies overrides the genus
    assert f("132", "Canis lupus") == "neutral_wild"            # genus entry reaches the species
    assert f("134", "Canis latrans") == "neutral_wild"
    # reverse nesting: genus a domesticate, species inside it wild
    g = _cls(index, ["Canis", "Canis lupus"], {"Canis": "domesticate", "Canis lupus": "wild_or_human"})
    assert g("133", "Canis lupus familiaris") == "neutral_wild"
    assert g("134", "Canis latrans") == "neutral"


def test_nearest_listed_taxon_wins_in_name_only_mode():
    ctx = pg.TaxonContext(index=None, never_implausible=["Canis", "Canis lupus familiaris"],
                          never_classes={"Canis": "wild_or_human", "Canis lupus familiaris": "domesticate"})
    f = ctx.merge_classifier(1000.0)
    assert f("x", "Canis lupus familiaris") == "neutral"
    assert f("y", "Canis latrans") == "neutral_wild"


def test_nearest_declaration_wins_for_nested_plausible(index):
    # genus declared only for samples <= 1 ka, the subspecies for <= 30 ka; sample is 20 ka old
    f = _cls(index, [], {}, plausible={"Canis": 1.0, "Canis lupus familiaris": 30.0}, age=20000.0)
    assert f("133", "Canis lupus familiaris") == "plausible"
    assert f("134", "Canis latrans") == ""                      # only the genus entry, too young


def _palaeo(rows):
    return pg.PalaeoResult(rows=rows, coverage={}, radii=(300.0, 750.0, 2100.0), window_hi=40000.0,
                           far_envelope=120000.0, site_landmass="x", verdicts_enabled=True,
                           blocked_verdicts=Counter())


def _prow(key, name, cat, w):
    return pg.PalaeoRow(key=key, name=name, rank="species", category=cat, weight=w,
                        region="r", taxid=key, genus_key=name.split()[0])


def test_declared_taxon_with_only_a_verdict_gets_an_explicit_neutral_row(index):
    rows = {"134": _prow("134", "Canis latrans", pg.CAT_IMPLAUSIBLE, 0.5),
            "131": _prow("131", "Canis", pg.CAT_IMPLAUSIBLE_GENUS, 0.5)}
    declared = pg.TaxonContext(index=index, plausible_taxa={"Canis latrans": None}).merge_classifier(5000.0)
    diag = {}
    out = pg.merge_tables(_palaeo(rows), {}, P, gbif_basis_observation_only=True, diagnostics=diag,
                          taxon_class=declared)
    r = out["Canis latrans"]
    assert r["plausibility_category"] == pg.CAT_NEUTRAL_DECLARED
    assert r["weight"] == "1.0" and r["eco_support"] == "0"
    assert out["Canis"]["plausibility_category"] == pg.CAT_IMPLAUSIBLE_GENUS   # the genus verdict stays
    # an undeclared run keeps the verdict row
    plain = pg.merge_tables(_palaeo(rows), {}, P, gbif_basis_observation_only=True, diagnostics={},
                            taxon_class=pg.TaxonContext(index=index).merge_classifier(5000.0))
    assert plain["Canis latrans"]["plausibility_category"] == pg.CAT_IMPLAUSIBLE


# ---------------------------------------------------------------------------
# Review annotation fixes
# ---------------------------------------------------------------------------

def test_pollen_capped_only_for_genuine_pollen_fossil_rows():
    assert plausibility_review_flag({"plausibility_category": "genus_only_neutral",
                                     "evidence_basis": "pollen"}) == ""
    assert plausibility_review_flag({"plausibility_category": "fossil_nearby",
                                     "evidence_basis": "pollen"}) == "pollen_capped"
    assert plausibility_review_flag({"plausibility_category": "fossil_nearby",
                                     "evidence_basis": "local"}) == ""


def test_evidence_text_of_neutral_rows_has_no_native_tier_gbif_counts():
    never = {"plausibility_category": "neutral_never_implausible", "plausibility_source": "gbif",
             "region": "Marine", "gbif_occurrences": "1"}
    text = _evidence(never)
    assert "gbif=" not in text and "region=" not in text and "modern GBIF" in text
    capped = {"plausibility_category": "neutral_capped_fossil_native", "plausibility_source": "palaeo_geo",
              "region": "Yukon", "gbif_occurrences": "3", "palaeo_min_km": "12", "evidence_basis": "local"}
    text = _evidence(capped)
    assert "gbif=" not in text and "region=Yukon" in text and "palaeo_min_km=12" in text
    captive = {"plausibility_category": "neutral_captive_prone", "plausibility_source": "gbif",
               "region": "Patagonia", "gbif_occurrences": "40"}
    assert "gbif=" not in _evidence(captive)
    # a normal supported row still shows its counts
    ok = {"plausibility_category": "extant_in_region", "plausibility_source": "gbif",
          "region": "Patagonia", "gbif_occurrences": "40"}
    assert "gbif=40" in _evidence(ok) and "region=Patagonia" in _evidence(ok)


def test_bundled_equus_classes():
    classes = pg.load_never_classes(pg.default_never_implausible_path())
    assert classes["Equus caballus"] == "wild_or_human"   # Pleistocene caballine fossil rows stand
    assert classes["Equus ferus"] == "wild_or_human"
    assert classes["Equus asinus"] == "domesticate"


# ---------------------------------------------------------------------------
# tools/apply_tier_weight_variant.py
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def variant():
    spec = importlib.util.spec_from_file_location("apply_tier_weight_variant", TOOL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_HDR = "name\tweight\tplausibility_source\tplausibility_category\ttaxid\n"
_ROWS = ("A\t1.25\tgbif\textant_in_region\t1\n"
         "B\t0.875\tgbif\textant_nearby_region\t2\n"
         "C\t0.55\tpalaeo_geo\tfossil_broad\t3\n"
         "D\t0.55\tgbif+palaeo_conflict\textant_broad_region\t4\n"
         "E\t0.50\tpalaeo_geo\timplausible_fossil_range\t5\n"
         "F\t0.55\tpalaeo_geo\timplausible_fossil_range_genus\t6\n"
         "G\t1.0\tgbif\tneutral_never_implausible\t7\n")


def test_variant_transform_changes_only_weights(variant, tmp_path):
    src = tmp_path / "src"
    (src / "B1").mkdir(parents=True)
    (src / "B1" / "regional_taxa.tsv").write_text(_HDR + _ROWS)
    (src / "B1" / "regional_taxa.provenance.json").write_text('{"nearby": 0.875}')
    dst = tmp_path / "dst"
    assert variant.main([str(src), str(dst)]) == 0
    got = {r.split("\t")[0]: r.split("\t")[1] for r in (dst / "B1" / "regional_taxa.tsv").read_text().splitlines()[1:]}
    assert got == {"A": "1.25", "B": "1.0", "C": "1.0", "D": "0.55", "E": "0.50", "F": "0.55", "G": "1.0"}
    assert (dst / "B1" / "regional_taxa.provenance.json").read_bytes() == \
        (src / "B1" / "regional_taxa.provenance.json").read_bytes()
    manifest = (dst / "MANIFEST.md").read_text()
    assert "sha256" in manifest and "B1: rows=7 changed=2" in manifest and "conflict_rows_kept=1" in manifest
    assert variant._sha256(dst / "B1" / "regional_taxa.tsv") in manifest
    assert variant._sha256(src / "B1" / "regional_taxa.tsv") in manifest


def test_variant_refuses_to_overwrite(variant, tmp_path):
    src = tmp_path / "src"
    (src / "B1").mkdir(parents=True)
    (src / "B1" / "regional_taxa.tsv").write_text(_HDR + _ROWS)
    dst = tmp_path / "dst"
    dst.mkdir()
    assert variant.main([str(src), str(dst)]) == 2
    assert list(dst.iterdir()) == []
