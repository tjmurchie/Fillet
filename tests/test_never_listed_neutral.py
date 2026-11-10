"""Never-implausible taxa (domesticates, crops, humans) take no support from modern GBIF
records unless the researcher declares them plausible (optionally time-aware)."""
from __future__ import annotations

from collections import Counter

import pytest

from fillet import palaeo_geo as pg
from fillet.plausibility import PlausibilityConfig, plausibility_fingerprint
from fillet.taxonomy import Taxon, Taxonomy

P = pg.GeoParams()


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
        ("140", "13", "family", "Bovidae"),
        ("141", "140", "genus", "Bos"),
        ("142", "141", "species", "Bos taurus"),
        ("143", "141", "species", "Bos primigenius"),
        ("160", "13", "family", "Felidae"),
        ("161", "160", "genus", "Vulpes"),
        ("162", "161", "species", "Vulpes vulpes"),
        ("20", "1", "kingdom", "Viridiplantae"),
        ("200", "20", "genus", "Zea"),
        ("201", "200", "species", "Zea mays"),
    ]
    taxa = {r[0]: Taxon(r[0], r[1], r[2], r[3]) for r in rows}
    return Taxonomy(taxa)


@pytest.fixture(scope="module")
def index(tax):
    return pg.NameIndex(tax, {})


def _ctx(index, plausible=None, never=("Bos taurus", "Canis lupus familiaris", "Zea mays"),
         classes=None):
    return pg.TaxonContext(index=index, never_implausible=list(never),
                           plausible_taxa=plausible or {}, never_classes=classes or {})


def _g(key, name, tier=0, occ=500):
    return pg.GbifEntry(key=key, name=name, tier=tier, occurrences=occ, taxid=key,
                        genus_key=name.split()[0])


def _palaeo(rows=None):
    return pg.PalaeoResult(rows=rows or {}, coverage={}, radii=(300.0, 750.0, 2100.0),
                           window_hi=40000.0, far_envelope=120000.0, site_landmass="x",
                           verdicts_enabled=True, blocked_verdicts=Counter())


def _row(key, name, cat, w):
    return pg.PalaeoRow(key=key, name=name, rank="species", category=cat, weight=w,
                        region="r", taxid=key, genus_key=name.split()[0])


def _merge(index, gbif, palaeo=None, age=20000.0, **kw):
    diag = {}
    out = pg.merge_tables(palaeo or _palaeo(), gbif, P, gbif_basis_observation_only=True,
                          diagnostics=diag, taxon_class=_ctx(index, **kw).merge_classifier(age))
    return out, diag


def test_gbif_only_never_listed_taxa_are_neutral_not_supported(index):
    gbif = {"142": _g("142", "Bos taurus"), "201": _g("201", "Zea mays"),
            "133": _g("133", "Canis lupus familiaris"), "132": _g("132", "Canis lupus"),
            "162": _g("162", "Vulpes vulpes")}
    out, diag = _merge(index, gbif)
    for n in ("Bos taurus", "Zea mays", "Canis lupus familiaris"):
        assert out[n]["plausibility_category"] == pg.CAT_NEUTRAL_NEVER_LISTED, n
        assert out[n]["weight"] == "1.0" and out[n]["eco_support"] == "0"
    assert diag["never_listed_neutral"] == 3
    # ancestors of a listed subspecies and unlisted species keep ordinary GBIF support
    assert out["Canis lupus"]["plausibility_category"] == "extant_in_region"
    assert out["Vulpes vulpes"]["eco_support"] == "1"
    # unlisted close relative of a listed taxon is untouched
    out2, _ = _merge(index, {"143": _g("143", "Bos primigenius")})
    assert out2["Bos primigenius"]["eco_support"] == "1"


def test_fossil_support_of_never_listed_taxon_stands_and_gbif_cannot_upgrade(index):
    p = _palaeo({"142": _row("142", "Bos taurus", pg.CAT_FOSSIL_NEARBY, 0.875)})
    out, _ = _merge(index, {"142": _g("142", "Bos taurus", tier=0)}, palaeo=p)
    assert out["Bos taurus"]["plausibility_category"] == pg.CAT_FOSSIL_NEARBY
    assert out["Bos taurus"]["plausibility_source"] == "palaeo_geo"
    out, _ = _merge(index, {}, palaeo=_palaeo({"142": _row("142", "Bos taurus", pg.CAT_FOSSIL_NATIVE, 1.25)}))
    assert out["Bos taurus"]["eco_support"] == "1"


_CAP = {"Bos taurus": "domesticate", "Canis lupus familiaris": "domesticate", "Zea mays": "crop"}


def test_fossil_support_of_classed_domesticate_is_capped_to_neutral(index):
    for cat, w in ((pg.CAT_FOSSIL_NATIVE, 1.25), (pg.CAT_FOSSIL_NEARBY, 0.875),
                   (pg.CAT_FOSSIL_BROAD, 0.55)):
        p = _palaeo({"142": _row("142", "Bos taurus", cat, w)})
        out, diag = _merge(index, {"142": _g("142", "Bos taurus", tier=0)}, palaeo=p, classes=_CAP)
        r = out["Bos taurus"]
        assert r["weight"] == "1.0" and r["eco_support"] == "0"
        assert r["plausibility_category"] == pg.CAT_CAPPED_PREFIX + cat
        assert r["plausibility_category"].startswith("neutral")
        assert diag["never_listed_fossil_capped"] == 1
        assert r["plausibility_source"] == "palaeo_geo" and "palaeo_window_ka" in r  # evidence kept
    out, _ = _merge(index, {}, palaeo=_palaeo({"201": _row("201", "Zea mays", pg.CAT_FOSSIL_NATIVE, 1.25)}),
                    classes=_CAP)
    assert out["Zea mays"]["weight"] == "1.0" and out["Zea mays"]["eco_support"] == "0"


def test_wild_or_human_class_keeps_fossil_support(index):
    classes = dict(_CAP, **{"Bos taurus": "wild_or_human"})
    p = _palaeo({"142": _row("142", "Bos taurus", pg.CAT_FOSSIL_NATIVE, 1.25)})
    out, _ = _merge(index, {}, palaeo=p, classes=classes)
    assert out["Bos taurus"]["plausibility_category"] == pg.CAT_FOSSIL_NATIVE
    assert out["Bos taurus"]["eco_support"] == "1"
    # ...but its GBIF-only rows are still neutral
    out, _ = _merge(index, {"142": _g("142", "Bos taurus")}, classes=classes)
    assert out["Bos taurus"]["plausibility_category"] == pg.CAT_NEUTRAL_NEVER_LISTED


def test_declared_plausible_bypasses_fossil_cap(index):
    p = _palaeo({"142": _row("142", "Bos taurus", pg.CAT_FOSSIL_NATIVE, 1.25)})
    out, _ = _merge(index, {}, palaeo=p, classes=_CAP, plausible={"Bos taurus": None})
    assert out["Bos taurus"]["plausibility_category"] == pg.CAT_FOSSIL_NATIVE
    assert out["Bos taurus"]["eco_support"] == "1"


def test_cap_does_not_reach_ancestors_of_listed_taxa(index):
    p = _palaeo({"132": _row("132", "Canis lupus", pg.CAT_FOSSIL_NATIVE, 1.25)})
    out, _ = _merge(index, {}, palaeo=p, classes=_CAP)
    assert out["Canis lupus"]["plausibility_category"] == pg.CAT_FOSSIL_NATIVE


def test_load_never_classes_explicit_derived_and_invalid(tmp_path):
    f = tmp_path / "n.tsv"
    f.write_text("name\treason\tclass\tnotes\nA a\tdomesticate\t\tx\nB b\tcommensal\t\ty\n"
                 "C c\thuman\t\tz\nD d\tweird\t\tw\nE e\tdomesticate\twild_or_human\tv\n")
    assert pg.load_never_classes(f) == {"A a": "domesticate", "B b": "introduced", "C c": "wild_or_human",
                                        "D d": "wild_or_human", "E e": "wild_or_human"}
    f.write_text("name\treason\tclass\nA a\tdomesticate\tpet\n")
    with pytest.raises(ValueError):
        pg.load_never_classes(f)
    # old two/three column files without a class column still load
    f.write_text("name\treason\nA a\tcrop\n")
    assert pg.load_never_classes(f) == {"A a": "crop"}


def test_bundled_classes_equus_ferus_and_homo_uncapped_others_capped():
    c = pg.load_never_classes(pg.default_never_implausible_path())
    assert c["Equus ferus"] == "wild_or_human" and c["Homo sapiens"] == "wild_or_human"
    assert c["Bos taurus"] == "domesticate" and c["Zea mays"] == "crop"
    assert c["Rattus rattus"] == "introduced" and c["Sus scrofa"] == "domesticate"
    assert set(pg.load_name_list(pg.default_never_implausible_path())) == set(c)


def test_fossil_cap_state_is_in_cache_key(tmp_path):
    base = plausibility_fingerprint(PlausibilityConfig())
    assert base["never_listed_fossil_cap"]
    f = tmp_path / "n.tsv"
    f.write_text("name\treason\tclass\nBos taurus\tdomesticate\twild_or_human\n")
    other = plausibility_fingerprint(PlausibilityConfig(never_implausible_path=str(f)))
    assert other != base


def test_pollen_only_support_of_never_listed_taxon_gives_no_support(index):
    row = _row("201", "Zea mays", pg.CAT_FOSSIL_NEARBY, 0.875)
    row.evidence_basis = "pollen"
    out, _ = _merge(index, {"201": _g("201", "Zea mays")}, palaeo=_palaeo({"201": row}))
    assert out["Zea mays"]["plausibility_category"] == pg.CAT_NEUTRAL_NEVER_LISTED
    assert out["Zea mays"]["eco_support"] == "0"
    out, _ = _merge(index, {}, palaeo=_palaeo({"201": row}))
    assert "Zea mays" not in out
    # declared plausible: the pollen row is kept like any other taxon's
    out, _ = _merge(index, {}, palaeo=_palaeo({"201": row}), plausible={"Zea mays": None})
    assert out["Zea mays"]["plausibility_category"] == pg.CAT_FOSSIL_NEARBY
    # mixed / local evidence still stands
    row.evidence_basis = "mixed"
    out, _ = _merge(index, {}, palaeo=_palaeo({"201": row}))
    assert out["Zea mays"]["plausibility_category"] == pg.CAT_FOSSIL_NEARBY


def test_declared_plausible_taxon_gets_full_gbif_support(index):
    out, diag = _merge(index, {"201": _g("201", "Zea mays")}, plausible={"Zea mays": None})
    assert out["Zea mays"]["plausibility_category"] == "extant_in_region"
    assert out["Zea mays"]["eco_support"] == "1" and diag["declared_plausible"] == 1


def test_plausible_from_ka_is_time_aware(index):
    plaus = {"Zea mays": 7.0}
    gbif = {"201": _g("201", "Zea mays")}
    old, _ = _merge(index, gbif, age=20000.0, plausible=plaus)
    young, _ = _merge(index, gbif, age=500.0, plausible=plaus)
    assert old["Zea mays"]["plausibility_category"] == pg.CAT_NEUTRAL_NEVER_LISTED
    assert young["Zea mays"]["plausibility_category"] == "extant_in_region"


def test_descendants_of_declared_taxon_are_plausible(index):
    out, _ = _merge(index, {"133": _g("133", "Canis lupus familiaris")}, plausible={"Canis lupus": None})
    assert out["Canis lupus familiaris"]["eco_support"] == "1"


def test_declared_plausible_overrides_palaeo_verdict_for_introduced_species(index):
    p = _palaeo({"162": pg.PalaeoRow(key="162", name="Vulpes vulpes", rank="species",
                                     category=pg.CAT_IMPLAUSIBLE, weight=0.5, region="b", taxid="162")})
    g = {"162": _g("162", "Vulpes vulpes", occ=5)}
    base, _ = _merge(index, g, palaeo=p, plausible=None)
    assert base["Vulpes vulpes"]["plausibility_category"] == pg.CAT_NEUTRAL_CONFLICT
    out, _ = _merge(index, g, palaeo=p, plausible={"Vulpes vulpes": None})
    assert out["Vulpes vulpes"]["plausibility_category"] == "extant_in_region"
    # no GBIF row at all: the verdict is replaced by an explicit neutral row, so the
    # genus verdict cannot penalise the declared taxon through the regional prior
    out, _ = _merge(index, {}, palaeo=p, plausible={"Vulpes vulpes": None})
    assert out["Vulpes vulpes"]["plausibility_category"] == pg.CAT_NEUTRAL_DECLARED
    assert out["Vulpes vulpes"]["weight"] == "1.0" and out["Vulpes vulpes"]["eco_support"] == "0"


def test_name_mode_without_taxonomy():
    ctx = pg.TaxonContext(index=None, never_implausible=["Bos taurus"],
                          plausible_taxa={"Zea mays": 7.0},
                          never_classes={"Bos taurus": "domesticate"})
    cls = ctx.merge_classifier(500.0)
    assert cls("Bos taurus", "Bos taurus") == "neutral"
    assert cls("Bos taurus taurus", "Bos taurus taurus") == "neutral"
    unclassed = pg.TaxonContext(index=None, never_implausible=["Bos taurus"])
    assert unclassed.merge_classifier(500.0)("Bos taurus", "Bos taurus") == "neutral_wild"
    assert cls("Zea mays", "Zea mays") == "plausible"
    assert cls("Ovis aries", "Ovis aries") == ""
    assert ctx.merge_classifier(20000.0)("Zea mays", "Zea mays") == ""


def test_loader_and_spec_parsing(tmp_path):
    f = tmp_path / "p.tsv"
    f.write_text("# c\nname\tplausible_from_ka_BP\tnotes\nZea mays\t7\tx\nBos taurus\t\ty\n")
    assert pg.load_plausible_taxa(f) == {"Zea mays": 7.0, "Bos taurus": None}
    assert pg.load_plausible_taxa(pg.default_plausible_taxa_path()) == {}
    assert pg.parse_plausible_spec("Zea mays:0.5") == ("Zea mays", 0.5)
    assert pg.parse_plausible_spec("Zea mays") == ("Zea mays", None)
    f.write_text("name\tplausible_from_ka_BP\nZea mays\tabc\n")
    with pytest.raises(ValueError):
        pg.load_plausible_taxa(f)


def test_toggle_state_is_in_cache_key_and_defaults_are_neutral_baseline():
    base = plausibility_fingerprint(PlausibilityConfig())
    assert base["plausible_taxa"] == []
    with_extra = plausibility_fingerprint(PlausibilityConfig(plausible_taxa_extra=["Zea mays:7"]))
    assert with_extra != base and with_extra["plausible_taxa"] == [("Zea mays", 7.0)]
    other = plausibility_fingerprint(PlausibilityConfig(plausible_taxa_extra=["Zea mays:1"]))
    assert other != with_extra


def test_cli_flags_reach_evidence_settings():
    from fillet import cli
    import argparse
    p = argparse.ArgumentParser()
    cli._add_evidence_args(p)
    a = p.parse_args(["--plausible-taxon", "Zea mays:7", "--plausible-taxon", "Bos taurus",
                      "--plausible-taxa", "/x.tsv"])
    s = cli._evidence_settings_from_args(a)
    assert s["plausible_taxa_extra"] == ["Zea mays:7", "Bos taurus"]
    assert s["plausible_taxa_path"] == "/x.tsv"
    d = cli._evidence_settings_from_args(p.parse_args([]))
    assert d["plausible_taxa_extra"] == [] and d["plausible_taxa_path"] is None
