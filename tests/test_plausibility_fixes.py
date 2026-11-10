"""Per-sample ecological plausibility must never confirm or boost a taxon on
weak evidence: wide rectangle ranges, genus-only synthetic rows, ungated
built-in palaeo data, non-merged palaeo files and genus-less lineages."""

import csv

import pytest

from fillet.palaeo_db import PalaeoRecord, write_builtin_palaeo_db
from fillet.plausibility import (
    PlausibilityConfig,
    _load_gbif_csv,
    generate_plausibility,
)


def _select_palaeo_merged_csv(prefix):
    from fillet.plausibility import _select_palaeo_merged_csv as sel
    return sel(prefix)


def _rec(name, lat_min, lat_max, lon_min, lon_max):
    return PalaeoRecord(
        taxon_name=name, record_type="occurrence_point",
        lat=(lat_min + lat_max) / 2, lon=(lon_min + lon_max) / 2,
        lat_min=lat_min, lat_max=lat_max, lon_min=lon_min, lon_max=lon_max,
        source="PHYLACINE 1.2", source_license="x", source_citation="x",
    )


def _make_db(tmp_path, records):
    db = tmp_path / "db.sqlite"
    write_builtin_palaeo_db(records, db)
    return db


def _cfg(tmp_path, db, **kw):
    # Ontario-like site
    return PlausibilityConfig(
        bbox=(-82.0, 44.0, -78.0, 47.0),
        age_years=kw.pop("age_years", 20000),
        taxa_groups=["mammals"],
        flyguide_dir=None,
        include_gbif=False,
        include_builtin_db=True,
        builtin_db_path=str(db),
        **kw,
    )


@pytest.fixture(autouse=True)
def _no_flyguide(monkeypatch):
    monkeypatch.setattr("fillet.plausibility._find_flyguide_dir", lambda cfg: None)


class TestWideExtentRejected:
    def test_wide_box_does_not_confirm_but_small_box_does(self, tmp_path):
        db = _make_db(tmp_path, [
            _rec("Panthera wide", 43.0, 78.0, -179.0, 179.0),
            _rec("Mammuthus wide", 40.0, 70.0, -20.0, 120.0),
            _rec("Local small", 40.0, 50.0, -90.0, -70.0),
        ])
        weights = generate_plausibility(_cfg(tmp_path, db), tmp_path / "p.tsv")
        assert "Panthera wide" not in weights
        assert "Mammuthus wide" not in weights
        assert "Local small" in weights


class TestBuiltinGating:
    def _db(self, tmp_path):
        return _make_db(tmp_path, [_rec("Local small", 40.0, 50.0, -90.0, -70.0)])

    def test_no_palaeo_disables_builtin(self, tmp_path):
        weights = generate_plausibility(
            _cfg(tmp_path, self._db(tmp_path), include_palaeo=False), tmp_path / "p.tsv")
        assert weights == {}

    def test_modern_sample_disables_builtin(self, tmp_path):
        weights = generate_plausibility(
            _cfg(tmp_path, self._db(tmp_path), age_years=0.0), tmp_path / "p.tsv")
        assert weights == {}

    def test_old_sample_with_palaeo_uses_builtin(self, tmp_path):
        weights = generate_plausibility(_cfg(tmp_path, self._db(tmp_path)), tmp_path / "p.tsv")
        assert "Local small" in weights

    def test_build_sample_plausibility_threads_no_palaeo(self, tmp_path, monkeypatch):
        from fillet import plausibility as pl

        seen = {}

        def fake(cfg, output_path, verbose=False):
            seen["include_palaeo"] = cfg.include_palaeo
            output_path.write_text("")
            return {}

        monkeypatch.setattr(pl, "generate_plausibility", fake)
        pl.build_sample_plausibility(45.0, -80.0, age_years=20000, cache_dir=tmp_path,
                                     include_palaeo=False)
        assert seen["include_palaeo"] is False


class TestGenusRowsNeutral:
    def _csv(self, tmp_path):
        p = tmp_path / "g.csv"
        with open(p, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["species", "genus"])
            w.writerow(["Bos gaurus", "Bos"])
        return p

    def test_loader_marks_genus_row(self, tmp_path):
        rows = _load_gbif_csv(self._csv(tmp_path))
        assert rows["Bos"].get("_genus_only") == "1"
        assert not rows["Bos gaurus"].get("_genus_only")

    def test_loader_is_independent_of_row_order_and_merges_duplicate_names(self, tmp_path):
        # gbif_query.py can list one name under several GBIF keys, in any order.
        body = [["Hedwigia striata", "Hedwigia", "1"], ["Hedwigia striata", "Hedwigia", "81"],
                ["Bos gaurus", "Bos", "5"], ["Bos taurus", "Bos", "40"]]
        loaded = []
        for order in (body, body[::-1]):
            p = tmp_path / f"o{len(loaded)}.csv"
            with open(p, "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["species", "genus", "gbif_occurrence_count"])
                w.writerows(order)
            loaded.append(_load_gbif_csv(p))
        assert loaded[0] == loaded[1]
        assert loaded[0]["Hedwigia striata"]["gbif_occurrence_count"] == "82"
        assert loaded[0]["Bos"]["gbif_occurrence_count"] == "40"  # highest-count species

    def test_genus_row_is_neutral_and_species_row_boosted(self, tmp_path, monkeypatch):
        csv_path = self._csv(tmp_path)

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            out_csv.write_text(csv_path.read_text())
            return True

        monkeypatch.setattr("fillet.plausibility._find_flyguide_dir", lambda cfg: tmp_path)
        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        cfg = PlausibilityConfig(
            bbox=(-82.0, 44.0, -78.0, 47.0), taxa_groups=["mammals"],
            include_palaeo=False, include_builtin_db=False,
        )
        out = tmp_path / "p.tsv"
        weights = generate_plausibility(cfg, out)
        assert weights["Bos gaurus"] == cfg.plausible_weight
        assert "Bos" not in weights
        text = out.read_text()
        assert "genus_only_neutral" in text

    def test_genus_only_row_never_gives_eco_support(self):
        from fillet.relic_lca import _eco_support_from_regional

        from fillet.taxonomy import Taxon, Taxonomy

        tax = Taxonomy({
            "1": Taxon("1", "1", "no rank", "root"),
            "2": Taxon("2", "1", "genus", "Bos"),
            "3": Taxon("3", "2", "species", "Bos taurus"),
            "4": Taxon("4", "2", "species", "Bos gaurus"),
        })
        reg = {"Bos": {"weight": "1.0", "plausibility_category": "genus_only_neutral"}}
        assert _eco_support_from_regional("3", tax, reg) is False
        reg = {"Bos gaurus": {"weight": "1.25", "plausibility_category": "extant_in_region"}}
        assert _eco_support_from_regional("4", tax, reg) is True


class TestMergedFileSelection:
    def test_prefers_merged_gbif_over_single_source(self, tmp_path):
        prefix = tmp_path / "palaeo_mammals_pleistocene_t0"
        (tmp_path / "palaeo_mammals_pleistocene_t0_pbdb_gbif.csv").write_text("species\nA a\n")
        merged = tmp_path / "palaeo_mammals_pleistocene_t0_merged_gbif.csv"
        merged.write_text("species\nA a\nB b\n")
        (tmp_path / "palaeo_mammals_pleistocene_t0_neotoma_gbif.csv").write_text("species\nC c\n")
        assert _select_palaeo_merged_csv(prefix) == merged

    def test_never_picks_single_source_file(self, tmp_path):
        prefix = tmp_path / "palaeo_mammals_pleistocene_t0"
        (tmp_path / "palaeo_mammals_pleistocene_t0_pbdb_gbif.csv").write_text("species\nA a\n")
        assert not _select_palaeo_merged_csv(prefix).exists()


class TestRegionalPriorGenusLess:
    def _clf(self, regional):
        from fillet.config import load_config
        from fillet.relic_lca import RelicLCAClassifier
        from fillet.taxonomy import Taxon, Taxonomy

        tax = Taxonomy({
            "1": Taxon("1", "1", "no rank", "root"),
            "2": Taxon("2", "1", "family", "Famidae"),
            "3": Taxon("3", "2", "species", "Famidae lonely"),
            "4": Taxon("4", "2", "genus", "Gen"),
            "5": Taxon("5", "4", "species", "Gen one"),
        })
        return RelicLCAClassifier(tax, load_config(None), regional_taxa=regional)

    def _hit(self, taxid):
        from fillet.io import Hit
        return Hit(read_id="r", subject_id="s", taxid=taxid, bitscore=100.0,
                   evalue=1e-5, pident=95.0, aln_len=10)

    def test_family_row_does_not_leak_to_genusless_species(self):
        clf = self._clf({"2": {"weight": "1.25"}})
        assert clf._regional_prior(self._hit("3")) == 1.0

    def test_own_row_still_matches_for_genusless_species(self):
        clf = self._clf({"3": {"weight": "1.25"}})
        assert clf._regional_prior(self._hit("3")) == pytest.approx(1.25)

    def test_genus_row_still_applies_to_species_in_genus(self):
        clf = self._clf({"4": {"weight": "1.25"}})
        assert clf._regional_prior(self._hit("5")) == pytest.approx(1.25)

    def test_family_hit_matches_own_family_row(self):
        clf = self._clf({"2": {"weight": "1.25"}})
        assert clf._regional_prior(self._hit("2")) == pytest.approx(1.25)
