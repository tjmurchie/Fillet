"""Up-front validation of plausibility inputs, --plausible-taxon colon / taxid forms,
taxid-vs-name sheet conflicts, declared-plausible rows' evidence columns and the tier-weight
variant tool's manifest / numeric weight matching."""
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

import pytest

from fillet import cli
from fillet import palaeo_geo as pg
from fillet.taxonomy import Taxon, Taxonomy

TOOL = Path(__file__).resolve().parents[1] / "tools" / "apply_tier_weight_variant.py"
P = pg.GeoParams()
_SHEET = "taxon\ttaxid\tresearcher_decision\tplausible_from_ka_BP\n"


def _write(path, text):
    path.write_text(text, encoding="utf-8")
    return path


# ---------------------------------------------------------------------------
# N2: --plausible-taxon spec forms
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("spec,expected", [
    ("TAXID:4577", ("taxid:4577", None)),
    ("Taxid:4577:7", ("taxid:4577", 7.0)),
    ("taxid: 4577", ("taxid:4577", None)),
    ("Escherichia coli O157:H7", ("Escherichia coli O157:H7", None)),
    ("Escherichia coli O157:H7:2.5", ("Escherichia coli O157:H7", 2.5)),
    ("Zea mays:1.5", ("Zea mays", 1.5)),
])
def test_spec_forms(spec, expected):
    assert pg.parse_plausible_spec(spec) == expected


@pytest.mark.parametrize("spec", ["Zea mays:", "Zea mays:-2", "Zea mays:inf", "E. coli O157:H7:nan"])
def test_spec_bad_numeric_tail_still_errors(spec):
    with pytest.raises(ValueError, match="plausible-from age"):
        pg.parse_plausible_spec(spec)


# ---------------------------------------------------------------------------
# N3: taxid-keyed vs name-keyed sheet rows
# ---------------------------------------------------------------------------

def test_sheet_taxid_row_vs_name_row_conflict(tmp_path):
    f = _write(tmp_path / "s.tsv", _SHEET + "Zea mays\t4577\tsupport\t1\nZea mays\t\tsupport\t5\n")
    with pytest.raises(ValueError, match="conflicting rows"):
        pg.load_plausible_taxa(f)
    f = _write(tmp_path / "s2.tsv", _SHEET + "Zea mays\t\tneutral\t\nZea mays\t4577\tsupport\t\n")
    with pytest.raises(ValueError, match="conflicting rows"):
        pg.load_plausible_taxa(f)


def test_sheet_taxid_row_and_agreeing_name_row_are_fine(tmp_path):
    f = _write(tmp_path / "s.tsv", _SHEET + "Zea mays\t4577\tsupport\t1\nzea mays\t\tsupport\t1.0\n")
    assert pg.load_plausible_taxa(f) == {"taxid:4577": 1.0, "zea mays": 1.0}


def test_sheet_homonyms_with_two_taxids_are_not_a_conflict(tmp_path):
    f = _write(tmp_path / "s.tsv", _SHEET + "Morus\t3497\tsupport\t\nMorus\t37577\tneutral\t\n")
    assert pg.load_plausible_taxa(f) == {"taxid:3497": None}


def test_sheet_duplicate_support_then_neutral_is_an_error(tmp_path):
    f = _write(tmp_path / "s.tsv", _SHEET + "Zea mays\t4577\tsupport\t\nZea mays\t4577\tneutral\t\n")
    with pytest.raises(ValueError, match="conflicting rows"):
        pg.load_plausible_taxa(f)


# ---------------------------------------------------------------------------
# N1: validated once up front, clean errors
# ---------------------------------------------------------------------------

def _ns(**kw):
    base = dict(plausible_taxa_path=None, plausible_taxon=None, captive_prone_path=None,
                captive_prone=True, never_implausible_path=None, never_implausible=True,
                verbose=False, generate_template=None, metadata="m.tsv", outdir="out",
                nodes="nodes.dmp")
    base.update(kw)
    return argparse.Namespace(**base)


def test_validate_ok_with_nothing_given():
    assert cli._validate_plausibility_inputs(_ns()) is None


@pytest.mark.parametrize("kw", [
    dict(plausible_taxon=["Zea mays:-1"]),
    dict(plausible_taxa_path="/nonexistent/plausible.tsv"),
    dict(captive_prone_path="/nonexistent/captive.tsv"),
    dict(never_implausible_path="/nonexistent/never.tsv"),
])
def test_validate_reports_bad_inputs(kw):
    err = cli._validate_plausibility_inputs(_ns(**kw))
    assert isinstance(err, str) and err


def test_validate_bad_file_contents(tmp_path):
    csv_file = _write(tmp_path / "p.csv", "name,plausible_from_ka_BP\nZea mays,1\n")
    assert "no tab" in cli._validate_plausibility_inputs(_ns(plausible_taxa_path=str(csv_file)))
    noreason = _write(tmp_path / "c.tsv", "taxon\trank\treason\nPavo cristatus\tspecies\t\n")
    assert "no reason" in cli._validate_plausibility_inputs(_ns(captive_prone_path=str(noreason)))
    badclass = _write(tmp_path / "n.tsv", "name\tclass\nBos taurus\tpet\n")
    assert "bad class" in cli._validate_plausibility_inputs(_ns(never_implausible_path=str(badclass)))
    latin1 = tmp_path / "l.tsv"
    latin1.write_bytes("name\nCaf\xe9\n".encode("latin-1"))
    assert "UTF-8" in cli._validate_plausibility_inputs(_ns(plausible_taxa_path=str(latin1)))


def test_switched_off_lists_are_not_validated():
    assert cli._validate_plausibility_inputs(
        _ns(captive_prone_path="/nonexistent", captive_prone=False,
            never_implausible_path="/nonexistent", never_implausible=False)) is None


def test_batch_and_plausibility_stop_with_error_message(capsys):
    assert cli.cmd_batch(_ns(plausible_taxon=["Zea mays:-1"])) == 1
    err = capsys.readouterr().err
    assert err.startswith("Error:") and "Traceback" not in err
    assert cli.cmd_plausibility(_ns(plausible_taxa_path="/nonexistent/p.tsv")) == 1
    err = capsys.readouterr().err
    assert err.startswith("Error:") and "Traceback" not in err


# ---------------------------------------------------------------------------
# N4: declared-plausible neutral rows keep the verdict evidence columns
# ---------------------------------------------------------------------------

def test_declared_neutral_row_carries_palaeo_columns():
    rows = {"134": pg.PalaeoRow(key="134", name="Canis latrans", rank="species",
                                category=pg.CAT_IMPLAUSIBLE, weight=0.5, region="r", taxid="134",
                                genus_key="Canis", min_km=1234.0, sources=("pbdb", "neotoma"),
                                evidence_basis="local", pollen_downgraded=True, pollen_capped=True)}
    taxonomy = Taxonomy({r[0]: Taxon(*r) for r in [
        ("1", "1", "no rank", "root"), ("131", "1", "genus", "Canis"),
        ("134", "131", "species", "Canis latrans")]})
    ctx = pg.TaxonContext(index=pg.NameIndex(taxonomy, {}), plausible_taxa={"Canis latrans": None})
    from collections import Counter
    palaeo = pg.PalaeoResult(rows=rows, coverage={}, radii=(300.0, 750.0, 2100.0), window_hi=40000.0,
                             far_envelope=120000.0, site_landmass="x", verdicts_enabled=True,
                             blocked_verdicts=Counter())
    diag = {}
    out = pg.merge_tables(palaeo, {}, P, gbif_basis_observation_only=True, diagnostics=diag,
                          taxon_class=ctx.merge_classifier(5000.0))
    assert diag["pollen_downgraded_rows"] == 0 and diag["pollen_capped_rows"] == 0
    r = out["Canis latrans"]
    assert r["plausibility_category"] == pg.CAT_NEUTRAL_DECLARED
    assert r["palaeo_min_km"] and r["palaeo_sources"] == "pbdb;neotoma"
    assert r["evidence_basis"] == "local"


# ---------------------------------------------------------------------------
# N5: variant tool - numeric weights, full manifest
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def variant():
    spec = importlib.util.spec_from_file_location("apply_tier_weight_variant", TOOL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_HDR = "name\tweight\tplausibility_source\tplausibility_category\ttaxid\n"


def test_variant_matches_weights_numerically_and_hashes_all_files(variant, tmp_path):
    src = tmp_path / "src"
    (src / "B1").mkdir(parents=True)
    rows = ("A\t0.875\tgbif\textant_nearby_region\t1\n"
            "B\t.875\tgbif\textant_nearby_region\t2\n"
            "C\t0.8750\tgbif\textant_nearby_region\t3\n"
            "D\t0.550\tpalaeo_geo\tfossil_broad\t4\n"
            "E\t.55\tpalaeo_geo\tfossil_broad\t5\n"
            "F\t1.250\tgbif\textant_in_region\t6\n")
    (src / "B1" / "regional_taxa.tsv").write_text(_HDR + rows)
    (src / "B1" / "regional_taxa.coverage_density.tsv").write_text("a\tb\n1\t2\n")
    (src / "B1" / "regional_taxa.provenance.json").write_text('{"x": 1}')
    dst = tmp_path / "dst"
    assert variant.main([str(src), str(dst)]) == 0
    got = {r.split("\t")[0]: r.split("\t")[1]
           for r in (dst / "B1" / "regional_taxa.tsv").read_text().splitlines()[1:]}
    assert got == {"A": "1.0", "B": "1.0", "C": "1.0", "D": "1.0", "E": "1.0", "F": "1.250"}
    manifest = (dst / "MANIFEST.md").read_text()
    assert "changed=5" in manifest
    for name in ("regional_taxa.tsv", "regional_taxa.coverage_density.tsv",
                 "regional_taxa.provenance.json"):
        assert variant._sha256(src / "B1" / name) in manifest
        assert variant._sha256(dst / "B1" / name) in manifest
        assert name in manifest


# ---------------------------------------------------------------------------
# F13: the deciding row honours the configured eco_support min tier
# ---------------------------------------------------------------------------

def test_regional_deciding_row_uses_configured_min_tier():
    from fillet import relic_lca as rl
    tax = Taxonomy({r[0]: Taxon(*r) for r in [
        ("1", "1", "no rank", "root"), ("10", "1", "genus", "Gen"),
        ("100", "10", "species", "Gen sp"),
        ("101", "100", "subspecies", "Gen sp a"), ("102", "100", "subspecies", "Gen sp b")]})
    first = next(str(d) for d in tax.descendants("100") if str(d) != "100")
    other = "102" if first == "101" else "101"
    rows = {first: {"plausibility_category": "extant_broad_region", "weight": "0.55"},
            other: {"plausibility_category": "extant_nearby_region", "weight": "0.875"}}
    # default floor 'nearby': only the nearby row confirms, so it decides
    assert rl._regional_deciding_row("100", tax, rows) is rows[other]
    # floor 'broad': the first descendant's broad row confirms and decides
    assert rl._regional_deciding_row("100", tax, rows, "broad") is rows[first]
    assert rl._eco_support_from_regional("100", tax, rows, "broad")


def test_review_rows_honour_configured_min_tier():
    from types import SimpleNamespace
    from fillet.plausibility_review import build_review_rows
    tax = Taxonomy({r[0]: Taxon(*r) for r in [
        ("1", "1", "no rank", "root"), ("10", "1", "genus", "Gen"),
        ("100", "10", "species", "Gen sp"),
        ("101", "100", "subspecies", "Gen sp a"), ("102", "100", "subspecies", "Gen sp b")]})
    first = next(str(d) for d in tax.descendants("100") if str(d) != "100")
    other = "102" if first == "101" else "101"
    rows = {first: {"plausibility_category": "extant_broad_region", "weight": "0.55"},
            other: {"plausibility_category": "extant_nearby_region", "weight": "0.875"}}
    s = SimpleNamespace(taxid="100", name="Gen sp", plausibility_review="domesticate_neutral",
                        cumulative_hard_reads=5, authenticity_tier=1)
    assert build_review_rows([s], rows, tax)[0]["category"] == "extant_nearby_region"
    assert build_review_rows([s], rows, tax, min_tier="nearby")[0]["category"] == "extant_nearby_region"
    assert build_review_rows([s], rows, tax, min_tier="broad")[0]["category"] == "extant_broad_region"


def test_corrupt_or_misnamed_xlsx_is_a_clean_error(tmp_path):
    bad = _write(tmp_path / "notxlsx.xlsx", "name\nZea mays\n")
    with pytest.raises(ValueError, match="notxlsx.xlsx.*could not be read as .xlsx"):
        pg.validate_researcher_inputs(plausible_taxa_path=str(bad))
    err = cli._validate_plausibility_inputs(_ns(plausible_taxa_path=str(bad)))
    assert isinstance(err, str) and "notxlsx.xlsx" in err and "Traceback" not in err
    zipped = tmp_path / "empty.xlsx"
    import zipfile
    with zipfile.ZipFile(zipped, "w") as z:
        z.writestr("junk.txt", "x")
    with pytest.raises(ValueError, match="could not be read as .xlsx"):
        pg.validate_researcher_inputs(plausible_taxa_path=str(zipped))


def test_non_numeric_colon_tail_logs_notice(caplog):
    with caplog.at_level("WARNING", logger=pg.log.name):
        assert pg.parse_plausible_spec("Zea mays:1,5") == ("Zea mays:1,5", None)
    assert "treated as a taxon name" in caplog.text
    caplog.clear()
    with caplog.at_level("WARNING", logger=pg.log.name):
        assert pg.parse_plausible_spec("Zea mays:1.5") == ("Zea mays", 1.5)
    assert caplog.text == ""
