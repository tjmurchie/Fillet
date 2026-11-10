"""regional_taxa lookups are homonym-safe: a row found under a NAME is only applied to a
hit whose taxon it can describe (same taxid, or consistent kingdom/phylum).

Uses real NCBI homonym genera (taxids from the 2026-06-11 dump): Morus (mulberry 3497 /
gannet 37577), Setaria (grass 4554 / nematode 48796), Hystrix (porcupine 10136 / grass
365595), Gordonia (actinobacterium 2053 / tea-family plant 79255) and Rana (genus 8399
with its own subgenus Rana 121175).
"""
from __future__ import annotations

import pytest

from fillet.config import load_config
from fillet.io import Hit, read_regional_taxa
from fillet.palaeo_geo import TSV_COLUMNS
from fillet.relic_lca import (
    RelicLCAClassifier,
    _eco_support_from_regional,
    _regional_lookup,
    _regional_row_matches_taxon,
)
from fillet.taxonomy import Taxon, Taxonomy


def _tax() -> Taxonomy:
    rows = [
        ("1", "1", "no rank", "root"),
        ("2", "1", "superkingdom", "Eukaryota"),
        ("2157", "1", "domain", "Archaea"),
        ("3", "1", "domain", "Bacteria"),
        ("201174", "3", "phylum", "Actinomycetota"),
        ("2053", "201174", "genus", "Gordonia"),
        ("2054", "2053", "species", "Gordonia bronchialis"),
        ("33208", "2", "kingdom", "Metazoa"),
        ("7711", "33208", "phylum", "Chordata"),
        ("8782", "7711", "class", "Aves"),
        ("37577", "8782", "genus", "Morus"),
        ("37578", "37577", "species", "Morus bassanus"),
        ("40674", "7711", "class", "Mammalia"),
        ("10136", "40674", "genus", "Hystrix"),
        ("10137", "10136", "species", "Hystrix cristata"),
        ("8292", "7711", "class", "Amphibia"),
        ("8399", "8292", "genus", "Rana"),
        ("121175", "8399", "subgenus", "Rana"),
        ("8400", "121175", "species", "Rana temporaria"),
        ("6231", "33208", "phylum", "Nematoda"),
        ("48796", "6231", "genus", "Setaria"),
        ("48797", "48796", "species", "Setaria equina"),
        ("33090", "2", "kingdom", "Viridiplantae"),
        ("35493", "33090", "phylum", "Streptophyta"),
        ("3497", "35493", "genus", "Morus"),
        ("3498", "3497", "species", "Morus alba"),
        ("4554", "35493", "genus", "Setaria"),
        ("4555", "4554", "species", "Setaria italica"),
        ("365595", "35493", "genus", "Hystrix"),
        ("365596", "365595", "species", "Hystrix patula"),
        ("79255", "35493", "genus", "Gordonia"),
        ("79256", "79255", "species", "Gordonia lasianthus"),
    ]
    return Taxonomy({t: Taxon(t, p, r, n) for t, p, r, n in rows})


TAX = _tax()


def _row(name, taxid, category, weight, kingdom="", phylum=""):
    return {"name": name, "taxid": taxid, "plausibility_category": category, "weight": weight,
            "kingdom": kingdom, "phylum": phylum}


def _table(*rows):
    """Keyed like io.read_regional_taxa: by taxid and by name."""
    out = {}
    for r in rows:
        if r.get("taxid"):
            out[r["taxid"]] = r
        out[r["name"]] = r
    return out


def _prior(table, taxid):
    clf = RelicLCAClassifier(TAX, load_config(None), regional_taxa=table)
    h = Hit(read_id="r1", subject_id="ref1", taxid=taxid, bitscore=100.0, evalue=1e-5,
            pident=95.0, aln_len=10)
    return clf._regional_prior(h)


PLANT_MORUS_IMPL = _row("Morus", "3497", "implausible_fossil_range_genus", "0.5", "Plantae", "Streptophyta")
PLANT_MORUS_NATIVE = _row("Morus", "3497", "fossil_native", "1.25", "Plantae", "Streptophyta")


class TestMorus:
    def test_plant_genus_verdict_does_not_reach_gannet(self):
        assert _prior(_table(PLANT_MORUS_IMPL), "37578") == 1.0
        assert _prior(_table(PLANT_MORUS_IMPL), "3498") == pytest.approx(0.5)

    def test_plant_genus_support_does_not_confirm_gannet(self):
        table = _table(PLANT_MORUS_NATIVE)
        assert _eco_support_from_regional("37578", TAX, table) is False
        assert _eco_support_from_regional("3498", TAX, table) is True
        assert _prior(table, "37578") == 1.0

    def test_row_without_taxid_uses_kingdom(self):
        row = _row("Morus", "", "fossil_native", "1.25", "Plantae", "")
        table = _table(row)
        assert _eco_support_from_regional("37578", TAX, table) is False
        assert _eco_support_from_regional("3498", TAX, table) is True

    def test_row_with_unknown_taxid_falls_back_to_kingdom(self):
        row = _row("Morus", "999999999", "fossil_native", "1.25", "Animalia", "Chordata")
        table = _table(row)
        assert _eco_support_from_regional("37578", TAX, table) is True
        assert _eco_support_from_regional("3498", TAX, table) is False

    def test_bare_name_row_still_matches(self):
        # Hand-curated tables with only name and weight keep their old behaviour.
        assert _prior({"Morus": {"weight": "1.25"}}, "3498") == pytest.approx(1.25)
        assert _prior({"Morus": {"weight": "1.25"}}, "37578") == pytest.approx(1.25)


@pytest.mark.parametrize("name,row_taxid,kingdom,good,bad", [
    ("Setaria", "4554", "Plantae", "4555", "48797"),
    ("Setaria", "48796", "Animalia", "48797", "4555"),
    ("Hystrix", "10136", "Animalia", "10137", "365596"),
    ("Hystrix", "365595", "Plantae", "365596", "10137"),
    ("Gordonia", "79255", "Plantae", "79256", "2054"),
    ("Gordonia", "2053", "Bacteria", "2054", "79256"),
])
def test_homonym_genus_rows(name, row_taxid, kingdom, good, bad):
    impl = _table(_row(name, row_taxid, "implausible_fossil_range_genus", "0.5", kingdom))
    assert _prior(impl, good) == pytest.approx(0.5)
    assert _prior(impl, bad) == 1.0
    sup = _table(_row(name, row_taxid, "extant_in_region", "1.25", kingdom))
    assert _eco_support_from_regional(good, TAX, sup) is True
    assert _eco_support_from_regional(bad, TAX, sup) is False
    # Without a taxid the kingdom alone separates them.
    sup_nt = _table(_row(name, "", "extant_in_region", "1.25", kingdom))
    assert _eco_support_from_regional(bad, TAX, sup_nt) is False


def test_rana_subgenus_does_not_take_the_genus_row_by_name():
    row = _row("Rana", "8399", "extant_in_region", "1.25", "Animalia", "Chordata")
    table = _table(row)
    # The subgenus Rana (121175) is a different taxon: the named row is not its row ...
    assert _regional_lookup(table, "121175", TAX) is None
    # ... but the species still reaches the genus row through its lineage.
    assert _eco_support_from_regional("8400", TAX, table) is True
    assert _prior(table, "8400") == pytest.approx(1.25)


def test_matches_helper_phylum_only_rows():
    row = {"name": "Setaria", "phylum": "Nematoda"}
    assert _regional_row_matches_taxon(row, "48797", TAX) is True
    assert _regional_row_matches_taxon(row, "4555", TAX) is False


def test_written_tables_carry_taxid_and_reader_keeps_it(tmp_path):
    assert "taxid" in TSV_COLUMNS
    p = tmp_path / "t.tsv"
    p.write_text("\t".join(TSV_COLUMNS) + "\n"
                 + "\t".join(["Morus", "0.5", "palaeo_geo", "implausible_fossil_range_genus", "Plantae",
                              "Streptophyta", "beyond_2500km", "Holocene", "3497"]
                             + [""] * (len(TSV_COLUMNS) - 9)) + "\n")
    table = read_regional_taxa(p)
    assert table["3497"]["taxid"] == "3497" and table["Morus"]["taxid"] == "3497"
    assert _prior(table, "37578") == 1.0
    assert _prior(table, "3498") == pytest.approx(0.5)
