"""Tests for fillet.plausibility -- geographic region-matching correctness.

2026-07 audit finding: _bbox_to_region_name's named-region lookup table
includes "beringia": (150, 55, -140, 75) -- a bbox that straddles the
antimeridian (min_lon=150 > max_lon=-140, since Beringia spans the Bering
Strait between eastern Siberia and western Alaska). The plain
(min_lon + max_lon) / 2 midpoint formula gives +5 degrees (near Nigeria,
in the Gulf of Guinea) instead of the real center near +-175 degrees (the
dateline, where Beringia actually sits) -- making that entry unreachable
for ANY real query, including this project's own flagship Yukon/Beringian
palaeo-fauna dataset (Yukon archaeological sites during the last glacial
period are textbook eastern-Beringian mammoth-steppe fauna). Confirmed via
direct repro before fixing: a coastal bbox straddling the dateline near
Chukotka/western Alaska never matched "beringia", always some other
region, because the miscalculated center was thousands of km away.
"""
from __future__ import annotations

import csv
from pathlib import Path

import pytest

from fillet.plausibility import (
    POINT_PRECISION_RADIUS_KM,
    PlausibilityConfig,
    _bbox_to_region_name,
    _broaden_region,
    _ECO_DENSITY_BREAKDOWN_GROUPS,
    _lon_center,
    _run_palaeo_query,
    expand_bbox,
    generate_plausibility,
    point_to_bbox,
)


class TestLonCenter:
    def test_normal_bbox_uses_plain_midpoint(self):
        assert _lon_center(-141.0, -123.0) == -132.0

    def test_antimeridian_crossing_bbox_centers_near_dateline(self):
        # Beringia's own declared bbox: (150, 55, -140, 75)
        center = _lon_center(150.0, -140.0)
        assert center == -175.0

    def test_antimeridian_result_stays_in_valid_longitude_range(self):
        center = _lon_center(170.0, -170.0)
        assert -180.0 <= center <= 180.0


class TestBboxToRegionName:
    def test_beringian_coastal_site_resolves_to_beringia(self):
        """A site near the dateline on the Alaska side (both endpoints
        negative -- does NOT itself straddle the antimeridian, unlike the
        "beringia" table entry) must resolve to "beringia", not some other
        named region.

        NOTE: an earlier version of this test used (170, 63, -165, 70) --
        a query bbox that ALSO straddles the antimeridian, in the same
        min>max convention as the "beringia" table entry itself. An
        independent verification pass caught that this doesn't actually
        discriminate old vs. new behavior: under the pre-fix naive-midpoint
        code, that query's own distorted center (~2.5 deg) coincidentally
        lands close to the table entry's own distorted center (~5 deg), so
        it resolves to "beringia" even WITHOUT the fix -- a false-negative
        regression guard. This bbox (both endpoints negative, no crossing)
        genuinely resolves to "north_america" under the old naive-midpoint
        code and only resolves to "beringia" once _lon_center is applied to
        the table entries.
        """
        region = _bbox_to_region_name((-179.0, 60.0, -170.0, 65.0))
        assert region == "beringia"

    def test_mainland_yukon_bbox_still_resolves_to_north_america(self):
        """Regression guard: the fix must not change results for the
        common (non-antimeridian-crossing) case this project actually uses."""
        region = _bbox_to_region_name((-141.0, 60.0, -123.0, 69.0))
        assert region == "north_america"

    def test_australia_bbox_resolves_to_australia(self):
        region = _bbox_to_region_name((130.0, -30.0, 140.0, -20.0))
        assert region == "australia"


class TestBroadenRegion:
    """Phase 2 graduated plausibility: the palaeo-side tier hierarchy.

    _bbox_to_region_name() picks the closest named region by its CENTER,
    which growing a bbox around that same center never moves -- so without
    this hierarchy, Tier 2/3 palaeo queries would always resolve to the
    identical region as Tier 1 and give zero gradation.
    """

    def test_beringia_broadens_to_holarctic(self):
        assert _broaden_region("beringia") == "holarctic"

    def test_broadening_chain_reaches_global(self):
        region = "beringia"
        for _ in range(10):
            region = _broaden_region(region)
        assert region == "global"

    def test_global_broadens_to_itself(self):
        assert _broaden_region("global") == "global"

    def test_unknown_region_falls_back_to_global(self):
        assert _broaden_region("atlantis") == "global"


class TestRunPalaeoQueryPartialFailure:
    """Phase 2 real-data validation finding (2026-07-30): flyguide_palaeo_sources.py
    queries multiple independent sources (Neotoma, PBDB) and merges whichever
    succeed -- confirmed live that a Tier 3 "global"-region query had Neotoma's
    own API return HTTP 500 (a Neotoma-side scale limitation on a huge bbox
    polygon), while PBDB alone still produced a real, usable merged CSV
    (2,799 taxa). The exit code alone must not be trusted to mean total failure.
    """

    def test_nonzero_exit_with_real_merged_file_is_treated_as_success(self, tmp_path, monkeypatch):
        import subprocess as subprocess_mod
        from unittest.mock import MagicMock

        prefix = tmp_path / "palaeo_mammals_pleistocene_t2"
        merged = tmp_path / "palaeo_mammals_pleistocene_t2_merged_gbif.csv"
        merged.write_text("species,genus\nMammuthus primigenius,Mammuthus\n")
        fake_result = MagicMock(returncode=1, stderr="Neotoma exited with code 1")
        monkeypatch.setattr(subprocess_mod, "run", lambda *a, **k: fake_result)

        ok = _run_palaeo_query(tmp_path, "global", "pleistocene", "animals", prefix, None)
        assert ok is True

    def test_nonzero_exit_with_no_merged_file_is_a_real_failure(self, tmp_path, monkeypatch):
        import subprocess as subprocess_mod
        from unittest.mock import MagicMock

        prefix = tmp_path / "palaeo_mammals_pleistocene_t2"
        fake_result = MagicMock(returncode=1, stderr="total failure, nothing produced")
        monkeypatch.setattr(subprocess_mod, "run", lambda *a, **k: fake_result)

        ok = _run_palaeo_query(tmp_path, "global", "pleistocene", "animals", prefix, None)
        assert ok is False

    def test_nonzero_exit_with_empty_merged_file_is_a_real_failure(self, tmp_path, monkeypatch):
        import subprocess as subprocess_mod
        from unittest.mock import MagicMock

        prefix = tmp_path / "palaeo_mammals_pleistocene_t2"
        merged = tmp_path / "palaeo_mammals_pleistocene_t2_merged_gbif.csv"
        merged.write_text("")  # exists but empty -- must not count as usable
        fake_result = MagicMock(returncode=1, stderr="nothing usable")
        monkeypatch.setattr(subprocess_mod, "run", lambda *a, **k: fake_result)

        ok = _run_palaeo_query(tmp_path, "global", "pleistocene", "animals", prefix, None)
        assert ok is False

    def test_zero_exit_is_success_regardless_of_merged_file(self, tmp_path, monkeypatch):
        import subprocess as subprocess_mod
        from unittest.mock import MagicMock

        prefix = tmp_path / "palaeo_mammals_pleistocene_t2"
        fake_result = MagicMock(returncode=0, stderr="")
        monkeypatch.setattr(subprocess_mod, "run", lambda *a, **k: fake_result)

        ok = _run_palaeo_query(tmp_path, "global", "pleistocene", "animals", prefix, None)
        assert ok is True

    def test_cache_dir_is_forwarded_only_when_given(self, tmp_path, monkeypatch):
        import subprocess as subprocess_mod
        from unittest.mock import MagicMock

        calls = []
        monkeypatch.setattr(subprocess_mod, "run",
                            lambda cmd, **k: calls.append(cmd) or MagicMock(returncode=0, stderr=""))
        prefix = tmp_path / "p"
        assert _run_palaeo_query(tmp_path, "europe", "holocene", "plants", prefix, None)
        assert "--cache-dir" not in calls[-1]
        assert _run_palaeo_query(tmp_path, "europe", "holocene", "plants", prefix, str(tmp_path / "c"))
        assert calls[-1][-2:] == ["--cache-dir", str(tmp_path / "c")]

    def test_old_wrapper_without_cache_dir_is_called_again_without_it(self, tmp_path, monkeypatch):
        import subprocess as subprocess_mod
        from unittest.mock import MagicMock

        calls = []

        def fake_run(cmd, **k):
            calls.append(cmd)
            if "--cache-dir" in cmd:
                return MagicMock(returncode=2, stderr="error: unrecognized arguments: --cache-dir c")
            return MagicMock(returncode=0, stderr="")

        monkeypatch.setattr(subprocess_mod, "run", fake_run)
        assert _run_palaeo_query(tmp_path, "europe", "holocene", "plants", tmp_path / "p", "c") is True
        assert len(calls) == 2 and "--cache-dir" not in calls[1]


def _fake_fg_dir(tmp_path):
    """Minimal FlyGuide stand-in -- _find_flyguide_dir only checks for this file."""
    fg = tmp_path / "FlyGuide"
    fg.mkdir()
    (fg / "gbif_query.py").write_text("# stub\n")
    (fg / "flyguide_palaeo_sources.py").write_text("# stub\n")
    return fg


def _write_fake_gbif_csv(out_csv, species_names):
    with open(out_csv, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["species", "genus", "kingdom", "phylum"])
        for sp in species_names:
            genus = sp.split()[0]
            writer.writerow([sp, genus, "Animalia", "Chordata"])


class TestRunGbifQueryAntimeridian:
    """Adversarial-review finding (2026-08-02): _run_gbif_query passed a
    wraparound bbox (min_lon > max_lon, the convention point_to_bbox/
    expand_bbox use for a dateline-adjacent site) straight through to GBIF's
    decimalLongitude API parameter as a plain "min,max" range -- silently
    matching ZERO records (not an error) since min > max is an empty/inverted
    range, not "wrap around the dateline." Confirmed live against the real
    gbif_query.py code before fixing. Fixed by splitting a wraparound bbox
    into two ordinary queries and merging their results."""

    def test_wraparound_bbox_is_split_into_two_ordinary_queries_and_merged(self, tmp_path, monkeypatch):
        import subprocess as subprocess_mod
        from unittest.mock import MagicMock
        from fillet.plausibility import _run_gbif_query

        # A real Beringia-style wraparound bbox: min_lon > max_lon.
        bbox = (173.12, 62.31, -174.12, 67.69)

        def fake_run(cmd, **kwargs):
            bbox_arg = next(a for a in cmd if a.startswith("--bbox="))
            bbox_str = bbox_arg.split("=", 1)[1]
            out_path = Path(cmd[cmd.index("--out") + 1])
            min_lon = float(bbox_str.split(",")[0])
            # Neither half query should itself be a wraparound bbox.
            assert float(bbox_str.split(",")[0]) <= float(bbox_str.split(",")[2])
            if min_lon > 0:
                _write_fake_gbif_csv_with_counts(out_path, {"Siberian species": 100})
            else:
                _write_fake_gbif_csv_with_counts(out_path, {"Alaskan species": 200})
            return MagicMock(returncode=0, stderr="")

        monkeypatch.setattr(subprocess_mod, "run", fake_run)
        out_csv = tmp_path / "merged.csv"
        ok = _run_gbif_query(tmp_path, "mammals", bbox, out_csv, None)

        assert ok is True
        with open(out_csv, newline="", encoding="utf-8") as fh:
            rows = {r["species"]: r for r in csv.DictReader(fh)}
        assert set(rows) == {"Siberian species", "Alaskan species"}
        assert rows["Siberian species"]["gbif_occurrence_count"] == "100"
        assert rows["Alaskan species"]["gbif_occurrence_count"] == "200"

    def test_wraparound_bbox_partial_success_still_returns_the_working_half(self, tmp_path, monkeypatch):
        import subprocess as subprocess_mod
        from unittest.mock import MagicMock
        from fillet.plausibility import _run_gbif_query

        bbox = (173.12, 62.31, -174.12, 67.69)

        def fake_run(cmd, **kwargs):
            bbox_arg = next(a for a in cmd if a.startswith("--bbox="))
            min_lon = float(bbox_arg.split("=", 1)[1].split(",")[0])
            if min_lon > 0:
                return MagicMock(returncode=1, stderr="simulated failure")
            out_path = Path(cmd[cmd.index("--out") + 1])
            _write_fake_gbif_csv_with_counts(out_path, {"Alaskan species": 200})
            return MagicMock(returncode=0, stderr="")

        monkeypatch.setattr(subprocess_mod, "run", fake_run)
        out_csv = tmp_path / "merged.csv"
        ok = _run_gbif_query(tmp_path, "mammals", bbox, out_csv, None)

        assert ok is True
        with open(out_csv, newline="", encoding="utf-8") as fh:
            rows = {r["species"] for r in csv.DictReader(fh)}
        assert rows == {"Alaskan species"}

    def test_non_wraparound_bbox_is_a_single_ordinary_query(self, tmp_path, monkeypatch):
        import subprocess as subprocess_mod
        from unittest.mock import MagicMock
        from fillet.plausibility import _run_gbif_query

        call_count = {"n": 0}

        def fake_run(cmd, **kwargs):
            call_count["n"] += 1
            out_path = Path(cmd[cmd.index("--out") + 1])
            _write_fake_gbif_csv_with_counts(out_path, {"Ordinary species": 50})
            return MagicMock(returncode=0, stderr="")

        monkeypatch.setattr(subprocess_mod, "run", fake_run)
        out_csv = tmp_path / "out.csv"
        ok = _run_gbif_query(tmp_path, "mammals", (-130.0, 48.0, -120.0, 55.0), out_csv, None)

        assert ok is True
        assert call_count["n"] == 1


class TestGeneratePlausibilityTiers:
    """Phase 2: three concentric geographic tiers instead of one flat query.

    A taxon found only in a wider tier gets a lower, but non-zero, weight
    instead of being indistinguishable from "not found anywhere" -- and a
    taxon found in multiple tiers always keeps its best (native) weight.
    """

    def test_taxon_found_only_at_tier1_gets_native_weight_and_category(self, tmp_path, monkeypatch):
        cfg = PlausibilityConfig(
            bbox=(-130.0, 48.0, -120.0, 55.0),
            taxa_groups=["animals"],
            flyguide_dir=str(_fake_fg_dir(tmp_path)),
            include_palaeo=False,
        )
        tier1_bbox = expand_bbox(cfg.bbox, 1.0)
        rows_written = {}

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            species = ["Ursus americanus"] if bbox == tier1_bbox else []
            _write_fake_gbif_csv(out_csv, species)
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")

        assert weights["Ursus americanus"] == cfg.plausible_weight
        content = (tmp_path / "plaus.tsv").read_text()
        assert "extant_in_region" in content

    def test_taxon_found_only_at_tier2_gets_nearby_weight(self, tmp_path, monkeypatch):
        cfg = PlausibilityConfig(
            bbox=(-130.0, 48.0, -120.0, 55.0),
            taxa_groups=["animals"],
            flyguide_dir=str(_fake_fg_dir(tmp_path)),
            include_palaeo=False,
        )
        tier2_bbox = expand_bbox(cfg.bbox, cfg.tier2_scale_multiplier)
        tier1_bbox = expand_bbox(cfg.bbox, 1.0)

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            species = ["Puma concolor"] if (bbox == tier2_bbox and bbox != tier1_bbox) else []
            _write_fake_gbif_csv(out_csv, species)
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")

        assert weights["Puma concolor"] == cfg.tier2_weight
        content = (tmp_path / "plaus.tsv").read_text()
        assert "extant_nearby_region" in content

    def test_taxon_found_only_at_tier3_gets_broad_weight(self, tmp_path, monkeypatch):
        cfg = PlausibilityConfig(
            bbox=(-130.0, 48.0, -120.0, 55.0),
            taxa_groups=["animals"],
            flyguide_dir=str(_fake_fg_dir(tmp_path)),
            include_palaeo=False,
        )
        tier3_bbox = expand_bbox(cfg.bbox, cfg.tier3_scale_multiplier)
        tier1_bbox = expand_bbox(cfg.bbox, 1.0)
        tier2_bbox = expand_bbox(cfg.bbox, cfg.tier2_scale_multiplier)

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            species = (
                ["Vulpes lagopus"]
                if bbox == tier3_bbox and bbox not in (tier1_bbox, tier2_bbox)
                else []
            )
            _write_fake_gbif_csv(out_csv, species)
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")

        assert weights["Vulpes lagopus"] == cfg.tier3_weight
        content = (tmp_path / "plaus.tsv").read_text()
        assert "extant_broad_region" in content

    def test_taxon_found_at_both_tier1_and_tier3_keeps_native_weight(self, tmp_path, monkeypatch):
        """A taxon confirmed at native scale must never be downgraded just
        because it also (trivially) shows up in a wider query."""
        cfg = PlausibilityConfig(
            bbox=(-130.0, 48.0, -120.0, 55.0),
            taxa_groups=["animals"],
            flyguide_dir=str(_fake_fg_dir(tmp_path)),
            include_palaeo=False,
        )

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            # Present at every tier (as a real widespread species would be).
            _write_fake_gbif_csv(out_csv, ["Canis latrans"])
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")

        assert weights["Canis latrans"] == cfg.plausible_weight

    def test_custom_tier_weights_are_respected(self, tmp_path, monkeypatch):
        cfg = PlausibilityConfig(
            bbox=(-130.0, 48.0, -120.0, 55.0),
            taxa_groups=["animals"],
            flyguide_dir=str(_fake_fg_dir(tmp_path)),
            include_palaeo=False,
            tier2_weight=0.7,
            tier3_weight=0.3,
        )
        tier1_bbox = expand_bbox(cfg.bbox, 1.0)
        tier2_bbox = expand_bbox(cfg.bbox, cfg.tier2_scale_multiplier)

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            species = ["Lynx rufus"] if (bbox == tier2_bbox and bbox != tier1_bbox) else []
            _write_fake_gbif_csv(out_csv, species)
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")

        assert weights["Lynx rufus"] == 0.7

    def test_gbif_query_skipped_when_wider_tier_bbox_clamps_identical(self, tmp_path, monkeypatch):
        """A world-extent bbox clamps at ±180/±90 for every tier -- all three
        tiers resolve to the identical bbox, so only one TIERED query should
        fire (plus the fixed set of Phase-5 density-only breakdown queries,
        which run once regardless of tier count when "animals" is requested --
        see _ECO_DENSITY_BREAKDOWN_GROUPS). If tier-dedup broke, this would
        instead see 3 tiered calls (9 total), not 1 (7 total)."""
        cfg = PlausibilityConfig(
            bbox=(-180.0, -90.0, 180.0, 90.0),
            taxa_groups=["animals"],
            flyguide_dir=str(_fake_fg_dir(tmp_path)),
            include_palaeo=False,
        )
        call_count = {"n": 0}

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            call_count["n"] += 1
            _write_fake_gbif_csv(out_csv, [])
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        generate_plausibility(cfg, tmp_path / "plaus.tsv")

        assert call_count["n"] == 1 + len(_ECO_DENSITY_BREAKDOWN_GROUPS)

    @pytest.mark.parametrize("site", [
        (64.06, -139.43),  # Yukon (north_america)
        (-45.0, 169.0),  # New Zealand: unknown to FlyGuide's named regions
        (20.9, 107.1),  # northern Vietnam (southeast_asia)
        (71.5, -70.0),  # Baffin Bay (greenland)
    ])
    def test_palaeo_layer_is_distance_based_for_every_region(self, tmp_path, monkeypatch, site):
        """The palaeo layer never issues a named-region query (whose unknown region
        names used to fail silently, leaving the native tier empty): a bundled record
        500 km from ANY site on the same landmass is nearby support."""
        from fillet.palaeo_db import PalaeoRecord, write_builtin_palaeo_db
        from fillet.palaeo_geo import landmass_of

        lat, lon = site
        rec_lat = lat + (500.0 / 111.2) * (1 if lat < 60 else -1)
        assert landmass_of(rec_lat, lon) == landmass_of(lat, lon)
        db = tmp_path / "db.sqlite"
        write_builtin_palaeo_db([PalaeoRecord(
            taxon_name="Mammuthus primigenius", record_type="occurrence_point", source="PBDB",
            source_license="x", source_citation="x", lat=rec_lat, lon=lon, age_min_ybp=20000.0)], db)
        cfg = PlausibilityConfig(
            bbox=point_to_bbox(lat, lon, 200.0), age_years=20_000, taxa_groups=["mammals"],
            flyguide_dir=str(_fake_fg_dir(tmp_path)), include_gbif=False, builtin_db_path=str(db),
        )

        def no_named_region_queries(*a, **k):
            raise AssertionError("named-region palaeo query issued")

        monkeypatch.setattr("fillet.plausibility._run_palaeo_query", no_named_region_queries)
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")
        assert weights["Mammuthus primigenius"] == cfg.tier2_weight
        assert "fossil_nearby" in (tmp_path / "plaus.tsv").read_text()

    def test_no_taxa_found_anywhere_returns_empty(self, tmp_path, monkeypatch):
        """The bundled palaeo DB is gated on include_palaeo and a palaeo-aged
        sample just like the live queries; this case disables it explicitly as
        well so "nothing found anywhere" does not depend on that gating."""
        cfg = PlausibilityConfig(
            bbox=(-130.0, 48.0, -120.0, 55.0),
            taxa_groups=["animals"],
            flyguide_dir=str(_fake_fg_dir(tmp_path)),
            include_palaeo=False,
            include_builtin_db=False,
        )

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            _write_fake_gbif_csv(out_csv, [])
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")

        assert weights == {}


def _write_fake_gbif_csv_with_counts(out_csv, species_counts):
    """Like _write_fake_gbif_csv, but with a real gbif_occurrence_count column
    -- Phase 5's group_density computation reads this field."""
    with open(out_csv, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["species", "genus", "kingdom", "phylum", "gbif_occurrence_count"])
        for sp, count in species_counts.items():
            genus = sp.split()[0]
            writer.writerow([sp, genus, "Animalia", "Chordata", count])


class TestCoverageDensityCompanionFile:
    """Phase 5 of the graduated-plausibility plan: _coverage_density_path /
    _write_coverage_density / read_coverage_density round-trip, plus
    generate_plausibility()'s native-tier-only group_density computation."""

    def test_coverage_density_path_is_a_sibling_of_the_tsv(self):
        from fillet.plausibility import _coverage_density_path
        p = _coverage_density_path("/tmp/foo/plaus.tsv")
        assert p == Path("/tmp/foo/plaus.coverage_density.tsv")

    def test_write_then_read_round_trips(self, tmp_path):
        from fillet.plausibility import _write_coverage_density, read_coverage_density
        path = tmp_path / "plaus.coverage_density.tsv"
        density = {
            "mammals": {"n_species": 99.0, "total_occurrence_count": 4482.0},
            "birds": {"n_species": 328.0, "total_occurrence_count": 68828.0},
        }
        _write_coverage_density(path, density)
        result = read_coverage_density(path)
        assert result == density

    def test_write_empty_dict_writes_nothing(self, tmp_path):
        from fillet.plausibility import _write_coverage_density
        path = tmp_path / "plaus.coverage_density.tsv"
        _write_coverage_density(path, {})
        assert not path.exists()

    def test_read_missing_file_returns_empty_dict(self, tmp_path):
        from fillet.plausibility import read_coverage_density
        assert read_coverage_density(tmp_path / "does_not_exist.tsv") == {}

    def test_generate_plausibility_writes_native_tier_group_density(self, tmp_path, monkeypatch):
        """group_density must reflect tier-1 (native) counts only -- a
        species/occurrence count inflated by wider tiers would defeat the
        whole point of a per-region density signal."""
        from fillet.plausibility import _coverage_density_path, read_coverage_density

        cfg = PlausibilityConfig(
            bbox=(-130.0, 48.0, -120.0, 55.0),
            taxa_groups=["mammals", "birds"],
            flyguide_dir=str(_fake_fg_dir(tmp_path)),
            include_palaeo=False,
        )
        tier1_bbox = expand_bbox(cfg.bbox, 1.0)

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            if bbox == tier1_bbox and taxon == "mammals":
                _write_fake_gbif_csv_with_counts(
                    out_csv, {"Ursus americanus": 500, "Puma concolor": 200},
                )
            elif bbox == tier1_bbox and taxon == "birds":
                _write_fake_gbif_csv_with_counts(out_csv, {"Corvus corax": 10000})
            else:
                # Wider tiers: extra species that must NOT leak into tier-1 density.
                _write_fake_gbif_csv_with_counts(out_csv, {"Vulpes lagopus": 999999})
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        out_path = tmp_path / "plaus.tsv"
        generate_plausibility(cfg, out_path)

        density = read_coverage_density(_coverage_density_path(out_path))
        assert density["mammals"] == {"n_species": 2.0, "total_occurrence_count": 700.0}
        assert density["birds"] == {"n_species": 1.0, "total_occurrence_count": 10000.0}

    def test_animals_default_also_populates_finer_group_density(self, tmp_path, monkeypatch):
        """Adversarial-review finding (2026-08-02): under the CLI's own default
        (--taxa animals plants), group_density used to only ever get an
        "animals" entry -- every finer group's _eco_coverage_sufficient()
        lookup fell back to that single kingdom-wide bucket via
        _ECO_GROUP_FALLBACK_CHAIN, which trivially clears the calibrated bar
        in virtually any region, silently defeating the safeguard for exactly
        the default/documented usage. Fixed: querying "animals" now also
        issues density-only queries for each finer group."""
        from fillet.plausibility import _coverage_density_path, read_coverage_density

        cfg = PlausibilityConfig(
            bbox=(-130.0, 48.0, -120.0, 55.0),
            taxa_groups=["animals", "plants"],
            flyguide_dir=str(_fake_fg_dir(tmp_path)),
            include_palaeo=False,
        )
        tier1_bbox = expand_bbox(cfg.bbox, 1.0)
        seen_taxa = []

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            seen_taxa.append(taxon)
            if taxon == "fish":
                _write_fake_gbif_csv_with_counts(out_csv, {})  # genuinely thin group
            else:
                _write_fake_gbif_csv_with_counts(out_csv, {"Example species": 5000})
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        out_path = tmp_path / "plaus.tsv"
        generate_plausibility(cfg, out_path)

        density = read_coverage_density(_coverage_density_path(out_path))
        for group in _ECO_DENSITY_BREAKDOWN_GROUPS:
            assert group in density, f"{group} density entry missing"
        assert density["fish"] == {"n_species": 0.0, "total_occurrence_count": 0.0}
        assert density["mammals"]["n_species"] == 1.0
        # Only "animals" (not "plants") should trigger the finer-group breakdown.
        assert set(seen_taxa) & set(_ECO_DENSITY_BREAKDOWN_GROUPS) == set(_ECO_DENSITY_BREAKDOWN_GROUPS)

    def test_explicitly_requested_fine_group_is_not_queried_twice(self, tmp_path, monkeypatch):
        """If the caller already explicitly asked for e.g. "mammals" alongside
        "animals", the density breakdown must not issue a redundant EXTRA
        query for it at tier 1 (the tier loop itself still queries "mammals"
        once per real tier -- that's pre-existing, unrelated behavior)."""
        cfg = PlausibilityConfig(
            bbox=(-130.0, 48.0, -120.0, 55.0),
            taxa_groups=["animals", "mammals"],
            flyguide_dir=str(_fake_fg_dir(tmp_path)),
            include_palaeo=False,
        )
        tier1_bbox = expand_bbox(cfg.bbox, 1.0)
        calls_at_tier1 = []

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            if bbox == tier1_bbox:
                calls_at_tier1.append(taxon)
            _write_fake_gbif_csv_with_counts(out_csv, {})
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        generate_plausibility(cfg, tmp_path / "plaus.tsv")

        assert calls_at_tier1.count("mammals") == 1


class TestBuildSamplePlausibility:
    """build_sample_plausibility() -- per-sample ecological plausibility for
    fillet batch (2026-08-03): builds (and caches) a plausibility table from
    one sample's own lat/lon/age/precision/taxa, rather than requiring one
    global --regional-taxa file for a whole batch that may span regions."""

    def test_generates_and_writes_a_real_table(self, tmp_path, monkeypatch):
        from fillet.plausibility import build_sample_plausibility

        fg = _fake_fg_dir(tmp_path)

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            _write_fake_gbif_csv(out_csv, ["Bison priscus"])
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        out_path = build_sample_plausibility(
            64.06, -139.43, age_years=14000, precision="site",
            cache_dir=tmp_path / "cache", flyguide_dir=str(fg),
            include_builtin_db=False,
        )
        assert out_path.exists()
        assert "Bison priscus" in out_path.read_text()

    def test_second_call_with_same_rounded_inputs_reuses_the_cached_file(self, tmp_path, monkeypatch):
        """The actual point of this function: two samples from the same
        site/age must not re-trigger a second live GBIF/palaeo query."""
        from fillet.plausibility import build_sample_plausibility

        fg = _fake_fg_dir(tmp_path)
        call_count = {"n": 0}

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            call_count["n"] += 1
            _write_fake_gbif_csv(out_csv, ["Bison priscus"])
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        p1 = build_sample_plausibility(
            64.06, -139.43, age_years=14000, cache_dir=tmp_path / "cache",
            flyguide_dir=str(fg), include_builtin_db=False,
        )
        n_after_first = call_count["n"]
        assert n_after_first > 0
        p2 = build_sample_plausibility(
            64.06, -139.43, age_years=14000, cache_dir=tmp_path / "cache",
            flyguide_dir=str(fg), include_builtin_db=False,
        )
        assert p1 == p2
        assert call_count["n"] == n_after_first  # no new queries on the second call

    def test_rounding_tolerance_still_counts_as_the_same_site(self, tmp_path, monkeypatch):
        """Real-world GPS logging jitter (e.g. 64.060001 vs 64.06) must not
        cause a spurious cache miss / redundant query."""
        from fillet.plausibility import build_sample_plausibility

        fg = _fake_fg_dir(tmp_path)
        monkeypatch.setattr(
            "fillet.plausibility._run_gbif_query",
            lambda fg_dir, taxon, bbox, out_csv, cache_dir, basis=None: (
                _write_fake_gbif_csv(out_csv, []) or True
            ),
        )
        p1 = build_sample_plausibility(
            64.06, -139.43, cache_dir=tmp_path / "cache", flyguide_dir=str(fg),
            include_builtin_db=False,
        )
        p2 = build_sample_plausibility(
            64.060001, -139.430002, cache_dir=tmp_path / "cache", flyguide_dir=str(fg),
            include_builtin_db=False,
        )
        assert p1 == p2

    def test_different_site_gets_a_different_cache_file(self, tmp_path, monkeypatch):
        from fillet.plausibility import build_sample_plausibility

        fg = _fake_fg_dir(tmp_path)
        monkeypatch.setattr(
            "fillet.plausibility._run_gbif_query",
            lambda fg_dir, taxon, bbox, out_csv, cache_dir, basis=None: (
                _write_fake_gbif_csv(out_csv, []) or True
            ),
        )
        p1 = build_sample_plausibility(
            64.06, -139.43, cache_dir=tmp_path / "cache", flyguide_dir=str(fg),
            include_builtin_db=False,
        )
        p2 = build_sample_plausibility(
            -41.5, -72.3, cache_dir=tmp_path / "cache", flyguide_dir=str(fg),
            include_builtin_db=False,
        )
        assert p1 != p2

    def test_radius_km_overrides_precision_in_the_cache_key(self, tmp_path, monkeypatch):
        """Two calls at the same point with the same --precision-equivalent
        radius (60km == the "site" preset) must produce the SAME cache file
        -- radius_km is resolved to a concrete number before hashing, not
        kept as a separate never-matching dimension."""
        from fillet.plausibility import build_sample_plausibility, POINT_PRECISION_RADIUS_KM

        fg = _fake_fg_dir(tmp_path)
        monkeypatch.setattr(
            "fillet.plausibility._run_gbif_query",
            lambda fg_dir, taxon, bbox, out_csv, cache_dir, basis=None: (
                _write_fake_gbif_csv(out_csv, []) or True
            ),
        )
        p1 = build_sample_plausibility(
            64.06, -139.43, precision="site", cache_dir=tmp_path / "cache",
            flyguide_dir=str(fg), include_builtin_db=False,
        )
        p2 = build_sample_plausibility(
            64.06, -139.43, radius_km=POINT_PRECISION_RADIUS_KM["site"],
            cache_dir=tmp_path / "cache", flyguide_dir=str(fg), include_builtin_db=False,
        )
        assert p1 == p2

    def test_unrecognised_precision_string_falls_back_to_site_not_a_crash(self, tmp_path, monkeypatch):
        """A batch metadata sheet's eco_precision column is optional/free-text
        -- a typo shouldn't abort an otherwise-valid batch row."""
        from fillet.plausibility import build_sample_plausibility

        fg = _fake_fg_dir(tmp_path)
        monkeypatch.setattr(
            "fillet.plausibility._run_gbif_query",
            lambda fg_dir, taxon, bbox, out_csv, cache_dir, basis=None: (
                _write_fake_gbif_csv(out_csv, []) or True
            ),
        )
        out_path = build_sample_plausibility(
            64.06, -139.43, precision="not-a-real-precision",
            cache_dir=tmp_path / "cache", flyguide_dir=str(fg), include_builtin_db=False,
        )
        assert out_path.exists()


class TestBuiltinDbFallback:
    """The bundled offline palaeo database is the palaeo layer's evidence pool: used
    whether or not FlyGuide/live GBIF queries can run, and merged with the GBIF
    rows by best supportive tier across sources (neither source shadows the other).
    """

    def _write_builtin_db(self, tmp_path, records):
        from fillet.palaeo_db import write_builtin_palaeo_db
        db_path = tmp_path / "builtin_palaeo.sqlite"
        write_builtin_palaeo_db(records, db_path)
        return db_path

    def test_used_as_fallback_when_flyguide_unavailable(self, tmp_path):
        from fillet.palaeo_db import PalaeoRecord
        db_path = self._write_builtin_db(tmp_path, [
            PalaeoRecord(
                taxon_name="Ovis dalli", record_type="occurrence_point",
                source="PHYLACINE 1.2", source_license="CC0", source_citation="Faurby et al. 2018",
                lat=64.0, lon=-139.0, country="Canada", continent="North America",
            ),
        ])
        cfg = PlausibilityConfig(
            bbox=(-140.5, 63.0, -138.5, 65.0),
            flyguide_dir=str(tmp_path / "does_not_exist"),
            builtin_db_path=str(db_path),
            age_years=20_000,  # built-in DB is gated on a palaeo-aged sample
        )
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")
        assert weights["Ovis dalli"] == cfg.plausible_weight

    def test_disabled_restores_old_empty_tsv_behavior(self, tmp_path):
        from fillet.palaeo_db import PalaeoRecord
        db_path = self._write_builtin_db(tmp_path, [
            PalaeoRecord(
                taxon_name="Ovis dalli", record_type="occurrence_point",
                source="PHYLACINE 1.2", source_license="CC0", source_citation="Faurby et al. 2018",
                lat=64.0, lon=-139.0,
            ),
        ])
        cfg = PlausibilityConfig(
            bbox=(-140.5, 63.0, -138.5, 65.0),
            flyguide_dir=str(tmp_path / "does_not_exist"),
            builtin_db_path=str(db_path),
            include_builtin_db=False,
        )
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")
        assert weights == {}

    def test_live_result_is_not_overridden_by_builtin_db(self, tmp_path, monkeypatch):
        """A taxon confirmed natively by a live GBIF query keeps that tier when the
        palaeo layer is off (and a far-away palaeo record never weakens it)."""
        from fillet.palaeo_db import PalaeoRecord
        db_path = self._write_builtin_db(tmp_path, [
            PalaeoRecord(
                taxon_name="Ursus americanus", record_type="occurrence_point",
                source="PHYLACINE 1.2", source_license="CC0", source_citation="Faurby et al. 2018",
                lat=0.0, lon=0.0,  # nowhere near this test's bbox -- would be unmatched anyway
            ),
        ])
        cfg = PlausibilityConfig(
            bbox=(-130.0, 48.0, -120.0, 55.0),
            taxa_groups=["animals"],
            flyguide_dir=str(_fake_fg_dir(tmp_path)),
            include_palaeo=False,
            builtin_db_path=str(db_path),
        )
        tier1_bbox = expand_bbox(cfg.bbox, 1.0)

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            species = ["Ursus americanus"] if bbox == tier1_bbox else []
            _write_fake_gbif_csv(out_csv, species)
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")
        assert weights["Ursus americanus"] == cfg.plausible_weight  # native tier, from the live query

    def test_bbox_extent_containing_site_is_capped_at_nearby(self, tmp_path):
        """A record's presence extent is matched against the site itself, not just its
        single representative centroid -- a species whose centroid sits far from the
        site but whose range rectangle contains it is found. A coarse range rectangle
        is never native-grade evidence, so containment gives nearby support."""
        from fillet.palaeo_db import PalaeoRecord
        db_path = self._write_builtin_db(tmp_path, [
            PalaeoRecord(
                taxon_name="Rangifer tarandus", record_type="occurrence_point",
                source="PHYLACINE 1.2", source_license="CC0", source_citation="Faurby et al. 2018",
                lat=55.0, lon=-100.0,  # centroid far outside the Yukon test bbox below
                lat_min=50.0, lat_max=70.0, lon_min=-145.0, lon_max=-90.0,  # extent overlaps it
            ),
        ])
        cfg = PlausibilityConfig(
            bbox=(-140.5, 63.0, -138.5, 65.0),
            flyguide_dir=str(tmp_path / "does_not_exist"),
            builtin_db_path=str(db_path),
            age_years=20_000,
        )
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")
        assert weights["Rangifer tarandus"] == cfg.tier2_weight

    def test_best_tier_wins_across_multiple_builtin_records_regardless_of_order(self, tmp_path):
        """Real bug found via adversarial review (2026-08-02): the built-in DB merges 6
        independent sources, so the SAME taxon commonly has multiple records (e.g. one
        from PHYLACINE, one from PBDB) -- a naive per-record setdefault() let whichever
        record happened to come first in SQLite row order win, even if a LATER record
        was actually the better (native-tier) match. Must be order-independent: the
        taxon's own best tier across ALL its built-in-DB records must win, regardless
        of which record is processed first."""
        from fillet.palaeo_db import PalaeoRecord
        native_record = PalaeoRecord(
            taxon_name="Mammuthus primigenius", record_type="occurrence_point",
            source="PBDB", source_license="CC BY 4.0", source_citation="paleobiodb.org",
            lat=64.0, lon=-139.5,  # dead center of the native-tier bbox below
        )
        broad_record = PalaeoRecord(
            taxon_name="Mammuthus primigenius", record_type="occurrence_point",
            source="MEGA14C", source_license="CC BY 4.0", source_citation="Herrando-Perez et al.",
            lat=51.0, lon=0.0,  # only within the broad/continental tier, nowhere near native
        )
        cfg = PlausibilityConfig(
            bbox=(-140.5, 63.0, -138.5, 65.0),
            flyguide_dir=str(tmp_path / "does_not_exist"),
            age_years=20_000,
        )

        # Order 1: broad-tier record inserted first.
        db_path_1 = self._write_builtin_db(tmp_path, [broad_record, native_record])
        cfg1 = PlausibilityConfig(**{**cfg.__dict__, "builtin_db_path": str(db_path_1)})
        weights_1 = generate_plausibility(cfg1, tmp_path / "plaus1.tsv")

        # Order 2: native-tier record inserted first.
        db_path_2 = self._write_builtin_db(tmp_path, [native_record, broad_record])
        cfg2 = PlausibilityConfig(**{**cfg.__dict__, "builtin_db_path": str(db_path_2)})
        weights_2 = generate_plausibility(cfg2, tmp_path / "plaus2.tsv")

        # Both orderings must agree, and both must find the NATIVE tier (the real best
        # match), not whichever record happened to be inserted/read first.
        assert weights_1["Mammuthus primigenius"] == cfg.plausible_weight
        assert weights_2["Mammuthus primigenius"] == cfg.plausible_weight

    def test_point_only_record_falls_back_to_point_containment(self, tmp_path):
        from fillet.palaeo_db import PalaeoRecord
        db_path = self._write_builtin_db(tmp_path, [
            PalaeoRecord(
                taxon_name="Ovis dalli", record_type="occurrence_point",
                source="PHYLACINE 1.2", source_license="CC0", source_citation="Faurby et al. 2018",
                lat=200.0, lon=200.0,  # well outside every tier -- no extent to rescue it
            ),
        ])
        cfg = PlausibilityConfig(
            bbox=(-140.5, 63.0, -138.5, 65.0),
            flyguide_dir=str(tmp_path / "does_not_exist"),
            builtin_db_path=str(db_path),
            include_palaeo=False,
        )
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")
        assert "Ovis dalli" not in weights

    def test_missing_builtin_db_is_a_silent_noop(self, tmp_path):
        cfg = PlausibilityConfig(
            bbox=(-140.5, 63.0, -138.5, 65.0),
            flyguide_dir=str(tmp_path / "does_not_exist"),
            builtin_db_path=str(tmp_path / "no_such_db.sqlite"),
            include_palaeo=False,
        )
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")
        assert weights == {}

    def test_builtin_db_matches_records_across_an_antimeridian_wraparound_bbox(self, tmp_path):
        """A real dateline-adjacent site (e.g. --point near western Alaska/eastern
        Siberia with --precision region) produces a wraparound bbox (min_lon > max_lon)
        -- a record just across the dateline from the query point must still be found,
        not silently missed by a naive point-in-range check."""
        from fillet.palaeo_db import PalaeoRecord
        db_path = self._write_builtin_db(tmp_path, [
            PalaeoRecord(
                taxon_name="Rangifer tarandus", record_type="occurrence_point",
                source="PBDB", source_license="CC BY 4.0", source_citation="paleobiodb.org",
                lat=65.0, lon=-179.7,  # just across the dateline from the query point below
            ),
        ])
        from fillet.plausibility import point_to_bbox
        wraparound_bbox = point_to_bbox(65.0, 179.5, 300.0)
        assert wraparound_bbox[0] > wraparound_bbox[2]  # confirm this really is a wraparound box
        cfg = PlausibilityConfig(
            bbox=wraparound_bbox,
            flyguide_dir=str(tmp_path / "does_not_exist"),
            builtin_db_path=str(db_path),
            age_years=20_000,
        )
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")
        assert weights.get("Rangifer tarandus") == cfg.plausible_weight


class TestPointToBbox:
    """--point/--precision CLI convenience (2026-08-01): converts a single lat/lon +
    radius into the same (min_lon, min_lat, max_lon, max_lat) bbox --bbox always
    expected, so every downstream age-scaling/3-tier behavior is completely unchanged --
    this only replaces having to hand-compute a bounding box."""

    def test_point_at_equator_is_a_square_in_degrees(self):
        # At the equator, a degree of longitude and latitude cover the same ground
        # distance, so the resulting box should be (nearly) square in degree terms.
        min_lon, min_lat, max_lon, max_lat = point_to_bbox(0.0, 0.0, 111.32)
        assert min_lat == pytest.approx(-1.0, abs=1e-6)
        assert max_lat == pytest.approx(1.0, abs=1e-6)
        assert min_lon == pytest.approx(-1.0, abs=1e-6)
        assert max_lon == pytest.approx(1.0, abs=1e-6)

    def test_point_is_centered(self):
        min_lon, min_lat, max_lon, max_lat = point_to_bbox(64.06, -139.43, 50.0)
        assert (min_lon + max_lon) / 2.0 == pytest.approx(-139.43)
        assert (min_lat + max_lat) / 2.0 == pytest.approx(64.06)

    def test_longitude_span_widens_at_high_latitude(self):
        """A degree of longitude covers less ground near the poles -- the same
        radius_km must produce a WIDER longitude span at 70N than at the equator,
        or a fixed-degree box would be needlessly tight at high latitude."""
        _, _, max_lon_eq, _ = point_to_bbox(0.0, 0.0, 100.0)
        lon_span_eq = max_lon_eq - 0.0
        _, _, max_lon_hi, _ = point_to_bbox(70.0, 0.0, 100.0)
        lon_span_hi = max_lon_hi - 0.0
        assert lon_span_hi > lon_span_eq

    def test_clamped_at_poles(self):
        min_lon, min_lat, max_lon, max_lat = point_to_bbox(89.9, 0.0, 500.0)
        assert max_lat <= 90.0

    def test_invalid_lat_raises(self):
        with pytest.raises(ValueError):
            point_to_bbox(95.0, 0.0, 10.0)

    def test_invalid_radius_raises(self):
        with pytest.raises(ValueError):
            point_to_bbox(0.0, 0.0, 0.0)

    def test_precision_presets_are_ordered_smallest_to_largest(self):
        order = ["precise", "site", "local", "region"]
        radii = [POINT_PRECISION_RADIUS_KM[p] for p in order]
        assert radii == sorted(radii)

    def test_antimeridian_crossing_wraps_instead_of_clamping(self):
        """Real bug found via adversarial review (2026-08-02): a naive clamp to +-180
        silently discarded the wrapped-around half of the box -- a real Beringia-
        adjacent site (--precision region, 300km) near the dateline lost real coverage
        just across it. Must wrap into the min_lon > max_lon convention (see
        _lon_center()'s docstring) instead of clamping."""
        min_lon, min_lat, max_lon, max_lat = point_to_bbox(65.0, 179.5, 300.0)
        assert min_lon > max_lon  # the wraparound convention, not a clamped/collapsed box
        # A point just across the dateline (~30km away in real distance) must be covered.
        lon_test = -179.7
        covered = lon_test >= min_lon or lon_test <= max_lon
        assert covered

    def test_antimeridian_crossing_from_negative_side_also_wraps(self):
        min_lon, min_lat, max_lon, max_lat = point_to_bbox(65.0, -179.5, 300.0)
        assert min_lon > max_lon
        lon_test = 179.7
        covered = lon_test >= min_lon or lon_test <= max_lon
        assert covered

    def test_near_pole_huge_lon_delta_covers_full_globe(self):
        """cos(lat) shrinks toward 0 near the poles, so lon_delta can balloon past a
        full circle of longitude -- must return the full -180..180 range, not a
        nonsensical or inverted wraparound box."""
        min_lon, min_lat, max_lon, max_lat = point_to_bbox(89.9, 179.9, 500.0)
        assert min_lon == pytest.approx(-180.0)
        assert max_lon == pytest.approx(180.0)

    def test_no_wraparound_for_ordinary_point(self):
        """Regression guard: an ordinary (non-dateline-adjacent) point must NOT
        trigger the wraparound convention."""
        min_lon, min_lat, max_lon, max_lat = point_to_bbox(64.06, -139.43, 25.0)
        assert min_lon < max_lon


class TestExpandBboxAntimeridian:
    """expand_bbox()'s antimeridian handling (fixed 2026-08-02 alongside point_to_bbox --
    a wraparound box from point_to_bbox() would otherwise be silently corrupted by
    expand_bbox()'s own age/tier scaling, which used a naive midpoint+clamp before this
    fix)."""

    def test_yukon_bbox_unaffected_by_the_fix(self):
        """Regression guard: an ordinary bbox's expansion must be identical to the
        pre-fix behavior."""
        assert expand_bbox((-140.5, 63.0, -138.5, 65.0), 1.5) == pytest.approx(
            (-141.0, 62.5, -138.0, 65.5)
        )

    def test_expanding_a_wraparound_bbox_stays_wraparound_and_correct(self):
        wraparound = point_to_bbox(65.0, 179.5, 300.0)  # real dateline-crossing box
        min_lon, min_lat, max_lon, max_lat = expand_bbox(wraparound, 2.5)
        assert min_lon > max_lon  # still wraparound, not silently collapsed
        # The real dateline-adjacent point must still be covered after expansion.
        lon_test = -179.7
        covered = lon_test >= min_lon or lon_test <= max_lon
        assert covered

    def test_expanding_beringia_named_region_bbox_does_not_collapse(self):
        """The project's own real "beringia" named-region bbox (150, 55, -140, 75) --
        confirmed via _lon_center()'s docstring this is a real, already-used wraparound
        box elsewhere in this module, not a synthetic test case."""
        min_lon, min_lat, max_lon, max_lat = expand_bbox((150.0, 55.0, -140.0, 75.0), 1.0)
        assert min_lon > max_lon
        # scale=1.0 must reproduce the same box (a no-op expansion).
        assert min_lon == pytest.approx(150.0)
        assert max_lon == pytest.approx(-140.0)


class TestPlausibilityCliPointInput:
    """cmd_plausibility's --point/--precision/--radius-km wiring."""

    def test_point_and_bbox_are_mutually_exclusive(self):
        from fillet.cli import build_parser
        parser = build_parser()
        with pytest.raises(SystemExit):
            parser.parse_args([
                "plausibility", "--point", "64.06,-139.43", "--bbox", "-1,-1,1,1", "--out", "x.tsv",
            ])

    def test_point_alone_is_accepted(self):
        from fillet.cli import build_parser
        parser = build_parser()
        args = parser.parse_args([
            "plausibility", "--point", "64.06,-139.43", "--out", "x.tsv",
        ])
        assert args.point == "64.06,-139.43"
        assert args.bbox is None
        assert args.precision == "site"

    def test_cmd_plausibility_converts_point_to_bbox(self, tmp_path, monkeypatch):
        from fillet.cli import build_parser, cmd_plausibility
        captured = {}

        def fake_generate_plausibility(cfg, output_path, verbose=False):
            captured["bbox"] = cfg.bbox
            return {}

        monkeypatch.setattr("fillet.plausibility.generate_plausibility", fake_generate_plausibility)
        parser = build_parser()
        args = parser.parse_args([
            "plausibility", "--point", "64.06,-139.43", "--precision", "precise",
            "--out", str(tmp_path / "out.tsv"),
        ])
        cmd_plausibility(args)
        min_lon, min_lat, max_lon, max_lat = captured["bbox"]
        assert (min_lon + max_lon) / 2.0 == pytest.approx(-139.43)
        assert (min_lat + max_lat) / 2.0 == pytest.approx(64.06)

    def test_never_implausible_and_taxonomy_flags_threaded_into_config(self, tmp_path, monkeypatch):
        from fillet.cli import build_parser, cmd_plausibility
        captured = {}

        def fake_generate_plausibility(cfg, output_path, verbose=False):
            captured["cfg"] = cfg
            return {}

        monkeypatch.setattr("fillet.plausibility.generate_plausibility", fake_generate_plausibility)
        parser = build_parser()
        args = parser.parse_args([
            "plausibility", "--point", "64.06,-139.43", "--out", str(tmp_path / "out.tsv"),
        ])
        cmd_plausibility(args)
        cfg = captured["cfg"]
        assert cfg.never_implausible is True and cfg.never_implausible_path is None
        assert cfg.implausible_fossil_weight == 0.5
        args = parser.parse_args([
            "plausibility", "--point", "64.06,-139.43", "--out", str(tmp_path / "out.tsv"),
            "--no-never-implausible", "--never-implausible", "mine.tsv",
            "--nodes", "n.dmp", "--names", "m.dmp", "--implausible-weight", "0.4",
        ])
        cmd_plausibility(args)
        cfg = captured["cfg"]
        assert cfg.never_implausible is False and cfg.never_implausible_path == "mine.tsv"
        assert (cfg.taxonomy_nodes, cfg.taxonomy_names) == ("n.dmp", "m.dmp")
        assert cfg.implausible_fossil_weight == 0.4

    def test_nodes_without_names_is_an_error(self, tmp_path, capsys):
        from fillet.cli import build_parser, cmd_plausibility
        args = build_parser().parse_args([
            "plausibility", "--point", "64.06,-139.43", "--out", str(tmp_path / "out.tsv"),
            "--nodes", "n.dmp",
        ])
        assert cmd_plausibility(args) == 1
        assert "--names" in capsys.readouterr().err

    def test_batch_parser_exposes_never_implausible_switch(self):
        from fillet.cli import build_parser
        parser = build_parser()
        sub = next(a for a in parser._actions if isinstance(a, __import__("argparse")._SubParsersAction))
        batch_parsers = [p for name, p in sub.choices.items()
                         if any(a.dest == "per_sample_plausibility" for a in p._actions)]
        assert batch_parsers
        for p in batch_parsers:
            dests = {a.dest: a for a in p._actions}
            assert dests["never_implausible"].default is True
            assert dests["never_implausible_path"].default is None
            assert "Homo sapiens" in dests["never_implausible_path"].help

    def test_invalid_point_format_errors_cleanly(self, tmp_path, capsys):
        from fillet.cli import build_parser, cmd_plausibility
        parser = build_parser()
        args = parser.parse_args([
            "plausibility", "--point", "not-a-point", "--out", str(tmp_path / "out.tsv"),
        ])
        rc = cmd_plausibility(args)
        assert rc == 1
        assert "Error" in capsys.readouterr().err


class TestNegativeValuedArgNormalization:
    """Adversarial-review finding (2026-08-02): a southern/western-hemisphere
    --point or --bbox value (e.g. "-41.5,-72.3", or FILLET_MANUAL.md's own
    literal --bbox example "-130,48,-120,55") fails at the argparse level in
    the natural space-separated form -- argparse's negative-number heuristic
    only recognizes a BARE negative number, not a comma-separated compound, so
    the leading "-" gets treated as a new (unrecognized) option. Confirmed the
    plain parser reproduces this; main()'s _normalize_negative_valued_args
    preprocessing step fixes it without requiring users to discover the
    undocumented "--point=..." equals-form workaround."""

    def test_plain_parser_rejects_the_natural_space_separated_form(self):
        """Demonstrates the underlying argparse bug directly (not the fix)."""
        from fillet.cli import build_parser
        parser = build_parser()
        with pytest.raises(SystemExit):
            parser.parse_args([
                "plausibility", "--point", "-41.5,-72.3", "--out", "x.tsv",
            ])

    def test_normalize_rewrites_point_to_equals_form(self):
        from fillet.cli import _normalize_negative_valued_args
        argv = ["plausibility", "--point", "-41.5,-72.3", "--out", "x.tsv"]
        assert _normalize_negative_valued_args(argv) == [
            "plausibility", "--point=-41.5,-72.3", "--out", "x.tsv",
        ]

    def test_normalize_rewrites_bbox_to_equals_form(self):
        """The exact literal example from FILLET_MANUAL.md's --bbox section."""
        from fillet.cli import _normalize_negative_valued_args
        argv = ["plausibility", "--bbox", "-130,48,-120,55", "--age-years", "14000"]
        assert _normalize_negative_valued_args(argv) == [
            "plausibility", "--bbox=-130,48,-120,55", "--age-years", "14000",
        ]

    def test_normalize_is_a_noop_for_already_working_forms(self):
        from fillet.cli import _normalize_negative_valued_args
        argv = ["plausibility", "--point", "64.06,-139.43", "--out", "x.tsv"]
        assert _normalize_negative_valued_args(argv) == argv

    def test_normalize_is_a_noop_for_unrelated_flags(self):
        from fillet.cli import _normalize_negative_valued_args
        argv = ["classify", "--threads", "-1"]
        assert _normalize_negative_valued_args(argv) == argv

    def test_main_accepts_the_natural_form_end_to_end(self, tmp_path, monkeypatch):
        """The full main() entry point (not just the parser) must accept the
        natural space-separated negative-coordinate form."""
        from fillet import cli as cli_mod
        captured = {}

        def fake_cmd_plausibility(args):
            captured["point"] = args.point
            return 0

        monkeypatch.setattr(cli_mod, "cmd_plausibility", fake_cmd_plausibility)
        rc = cli_mod.main([
            "plausibility", "--point", "-41.5,-72.3", "--out", str(tmp_path / "x.tsv"),
        ])
        assert rc == 0
        assert captured["point"] == "-41.5,-72.3"


# ---------------------------------------------------------------------------
# Point-level palaeo layer integration (fillet.palaeo_geo)
# ---------------------------------------------------------------------------

YUKON = (64.06, -139.43)


def _tiny_index():
    from fillet.palaeo_geo import NameIndex
    from fillet.taxonomy import Taxon, Taxonomy

    rows = [
        ("1", "1", "no rank", "root"), ("10", "1", "kingdom", "Metazoa"),
        ("11", "10", "phylum", "Chordata"), ("13", "11", "class", "Mammalia"),
        ("40", "13", "family", "Camelidae"), ("41", "40", "genus", "Camelops"),
        ("42", "41", "species", "Camelops hesternus"),
        ("50", "13", "family", "Hominidae"), ("51", "50", "genus", "Homo"),
        ("52", "51", "species", "Homo sapiens"),
        ("60", "13", "family", "Cervidae"), ("61", "60", "genus", "Rangifer"),
        ("62", "61", "species", "Rangifer tarandus"),
        ("70", "13", "family", "Rhinocerotidae"), ("71", "70", "genus", "Coelodonta"),
        ("72", "71", "species", "Coelodonta antiquitatis"),
        ("80", "13", "family", "Bovidae"), ("81", "80", "genus", "Bos"),
        ("82", "81", "species", "Bos gaurus"),
    ]
    return NameIndex(Taxonomy({t: Taxon(t, p, r, n) for t, p, r, n in rows}))


def _palaeo_db(tmp_path, records, name="db.sqlite"):
    """records: (taxon_name, lat, lon[, age_min])."""
    from fillet.palaeo_db import PalaeoRecord, write_builtin_palaeo_db

    db = tmp_path / name
    write_builtin_palaeo_db([
        PalaeoRecord(taxon_name=r[0], record_type="occurrence_point", source="PBDB",
                     source_license="x", source_citation="x", lat=r[1], lon=r[2],
                     age_min_ybp=r[3] if len(r) > 3 else 20000.0)
        for r in records], db)
    return db


def _coverage_filler(name="Rangifer tarandus", n=30):
    """n distinct-cell records within ~1,000 km of the Yukon site (americas)."""
    return [(name, 60.25 + 0.5 * (i % 10), -150.25 + 2.0 * (i // 10)) for i in range(n)]


def _far_east_us(name, n):
    return [(name, 30.25 + 0.5 * (i % 12), -90.25 + 0.5 * (i // 12)) for i in range(n)]


def _palaeo_cfg(tmp_path, db, **kw):
    if "flyguide_dir" not in kw:
        fg = tmp_path / "FlyGuide"
        kw["flyguide_dir"] = str(fg if fg.exists() else _fake_fg_dir(tmp_path))
    kw.setdefault("include_gbif", False)
    return PlausibilityConfig(
        bbox=point_to_bbox(YUKON[0], YUKON[1], 200.0), age_years=20_000,
        taxa_groups=["mammals"], builtin_db_path=str(db), **kw,
    )


def _read_rows(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return {r["name"]: r for r in csv.DictReader(fh, delimiter="\t")}


class TestCrossSourceBestTier:
    """The best supportive tier across GBIF and palaeo wins, whichever source has it
    (previously a weaker GBIF tier shadowed a native palaeo record)."""

    def _run(self, tmp_path, monkeypatch, gbif_tier, palaeo_km):
        lat = YUKON[0] - palaeo_km / 111.2
        db = _palaeo_db(tmp_path, [("Camelops hesternus", lat, YUKON[1])])
        cfg = _palaeo_cfg(tmp_path, db, include_gbif=True)
        tiers = [expand_bbox(cfg.bbox, s) for s in (1.5, 1.5 * 2.5, 1.5 * 7.0)]

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            hit = tiers.index(bbox) >= gbif_tier if bbox in tiers else False
            _write_fake_gbif_csv_with_counts(out_csv, {"Camelops hesternus": 10} if hit else {})
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")
        return weights, _read_rows(tmp_path / "plaus.tsv")

    def test_gbif_broad_and_palaeo_native_gives_native(self, tmp_path, monkeypatch):
        weights, rows = self._run(tmp_path, monkeypatch, gbif_tier=2, palaeo_km=50)
        assert weights["Camelops hesternus"] == 1.25
        assert rows["Camelops hesternus"]["plausibility_category"] == "fossil_native"

    def test_gbif_native_and_palaeo_broad_gives_native(self, tmp_path, monkeypatch):
        weights, rows = self._run(tmp_path, monkeypatch, gbif_tier=0, palaeo_km=1800)
        assert weights["Camelops hesternus"] == 1.25
        assert rows["Camelops hesternus"]["plausibility_category"] == "extant_in_region"

    def test_gbif_nearby_and_palaeo_native_gives_native(self, tmp_path, monkeypatch):
        weights, _ = self._run(tmp_path, monkeypatch, gbif_tier=1, palaeo_km=50)
        assert weights["Camelops hesternus"] == 1.25


class TestAboveGenusAndCategories:
    def test_above_genus_names_never_written(self, tmp_path, monkeypatch):
        db = _palaeo_db(tmp_path, [("Mammalia", 64.0, -139.0), ("Bovidae", 64.0, -139.0),
                                   ("Bos gaurus", 64.0, -139.0), ("Bos sp.", 64.1, -139.0)])
        cfg = _palaeo_cfg(tmp_path, db, include_gbif=True)

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            with open(out_csv, "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["species", "genus", "kingdom", "phylum", "gbif_occurrence_count"])
                w.writerow(["Aves", "", "Animalia", "Chordata", "5"])
                w.writerow(["Rangifer tarandus", "Rangifer", "Animalia", "Chordata", "5"])
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        generate_plausibility(cfg, tmp_path / "plaus.tsv")
        names = set(_read_rows(tmp_path / "plaus.tsv"))
        assert {"Mammalia", "Bovidae", "Aves"}.isdisjoint(names)
        assert {"Bos gaurus", "Bos", "Rangifer tarandus"} <= names

    def test_above_genus_dropped_by_rank_with_taxonomy(self, tmp_path):
        db = _palaeo_db(tmp_path, [("Mammalia", 64.0, -139.0), ("Cervidae", 64.0, -139.0),
                                   ("Rangifer tarandus", 64.0, -139.0)])
        cfg = _palaeo_cfg(tmp_path, db, name_index=_tiny_index())
        generate_plausibility(cfg, tmp_path / "plaus.tsv")
        rows = _read_rows(tmp_path / "plaus.tsv")
        assert set(rows) == {"Rangifer tarandus", "Rangifer"}
        assert rows["Rangifer tarandus"]["taxid"] == "62"
        assert rows["Rangifer"]["plausibility_category"] == "genus_only_neutral"

    def test_bundled_rows_get_fossil_categories(self, tmp_path):
        db = _palaeo_db(tmp_path, [("Rangifer tarandus", 64.0, -139.0)])
        generate_plausibility(_palaeo_cfg(tmp_path, db), tmp_path / "plaus.tsv")
        row = _read_rows(tmp_path / "plaus.tsv")["Rangifer tarandus"]
        assert row["plausibility_category"].startswith("fossil_")
        assert row["plausibility_source"] == "palaeo_geo"
        assert row["eco_support"] == "1"

    def test_companion_files_written(self, tmp_path):
        import json

        db = _palaeo_db(tmp_path, [("Rangifer tarandus", 64.0, -139.0), ("Gen indet.", 64.0, -139.0)])
        generate_plausibility(_palaeo_cfg(tmp_path, db), tmp_path / "plaus.tsv")
        prov = json.loads((tmp_path / "plaus.provenance.json").read_text())
        assert prov["algorithm"] == "palaeo_geo/v3"
        assert prov["radii_km"] == [300.0, 750.0, 2100.0]
        assert prov["fingerprint"]["gbif_basis"] == ["HUMAN_OBSERVATION", "MACHINE_OBSERVATION"]
        assert "unparseable" in (tmp_path / "plaus.unresolved_names.tsv").read_text()

    def test_two_runs_are_byte_identical(self, tmp_path):
        recs = _coverage_filler() + _far_east_us("Coelodonta antiquitatis", 10) + [
            ("Camelops hesternus", 63.0, -140.0)]
        db = _palaeo_db(tmp_path, recs)
        cfg = _palaeo_cfg(tmp_path, db, name_index=_tiny_index())
        outs = []
        for i in range(2):
            out = tmp_path / f"run{i}" / "plaus.tsv"
            generate_plausibility(cfg, out)
            outs.append((out.read_bytes(), out.with_name("plaus.provenance.json").read_bytes()))
        assert outs[0] == outs[1]


class TestVerdictsAndExemptions:
    def _db(self, tmp_path, extra=()):
        recs = _coverage_filler() + _far_east_us("Coelodonta antiquitatis", 10)
        recs += _far_east_us("Homo sapiens", 10) + list(extra)
        return _palaeo_db(tmp_path, recs)

    @staticmethod
    def _empty_gbif_layer(monkeypatch):
        """A GBIF layer that loads (every query succeeds) but lists nothing."""
        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            _write_fake_gbif_csv_with_counts(out_csv, {})
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)

    def test_implausible_rows_with_taxonomy_only(self, tmp_path, monkeypatch):
        db = self._db(tmp_path)
        self._empty_gbif_layer(monkeypatch)
        weights = generate_plausibility(_palaeo_cfg(tmp_path, db, name_index=_tiny_index(), include_gbif=True),
                                        tmp_path / "a.tsv")
        assert weights["Coelodonta antiquitatis"] == 0.5
        assert _read_rows(tmp_path / "a.tsv")["Coelodonta antiquitatis"]["plausibility_category"] \
            == "implausible_fossil_range"
        weights = generate_plausibility(_palaeo_cfg(tmp_path, db, include_gbif=True), tmp_path / "b.tsv")
        assert "Coelodonta antiquitatis" not in weights

    def test_no_gbif_layer_means_no_verdicts(self, tmp_path):
        import json

        db = self._db(tmp_path)
        weights = generate_plausibility(_palaeo_cfg(tmp_path, db, name_index=_tiny_index()),
                                        tmp_path / "a.tsv")
        assert "Coelodonta antiquitatis" not in weights
        prov = json.loads((tmp_path / "a.provenance.json").read_text())
        assert prov["gbif_layer_loaded"] is False
        assert prov["blocked_verdicts"]["no_gbif_layer"] >= 1

    def test_implausible_weight_is_configurable(self, tmp_path, monkeypatch):
        db = self._db(tmp_path)
        self._empty_gbif_layer(monkeypatch)
        weights = generate_plausibility(
            _palaeo_cfg(tmp_path, db, name_index=_tiny_index(), implausible_fossil_weight=0.4,
                        include_gbif=True),
            tmp_path / "a.tsv")
        assert weights["Coelodonta antiquitatis"] == 0.4

    def test_never_implausible_default_on(self, tmp_path):
        db = self._db(tmp_path)
        weights = generate_plausibility(_palaeo_cfg(tmp_path, db, name_index=_tiny_index()),
                                        tmp_path / "a.tsv")
        assert "Homo sapiens" not in weights

    def test_never_implausible_switched_off(self, tmp_path, monkeypatch):
        db = self._db(tmp_path)
        self._empty_gbif_layer(monkeypatch)
        weights = generate_plausibility(
            _palaeo_cfg(tmp_path, db, name_index=_tiny_index(), never_implausible=False, include_gbif=True),
            tmp_path / "a.tsv")
        assert weights["Homo sapiens"] == 0.5

    def test_never_implausible_user_file_replaces_bundled_list(self, tmp_path, monkeypatch):
        db = self._db(tmp_path)
        self._empty_gbif_layer(monkeypatch)
        user = tmp_path / "mine.tsv"
        user.write_text("name\treason\nCoelodonta antiquitatis\ttest\n")
        weights = generate_plausibility(
            _palaeo_cfg(tmp_path, db, name_index=_tiny_index(), never_implausible_path=str(user),
                        include_gbif=True),
            tmp_path / "a.tsv")
        assert "Coelodonta antiquitatis" not in weights
        assert weights["Homo sapiens"] == 0.5  # bundled list replaced, not extended

    def test_never_implausible_extra_names(self, tmp_path):
        db = self._db(tmp_path)
        weights = generate_plausibility(
            _palaeo_cfg(tmp_path, db, name_index=_tiny_index(),
                        never_implausible_extra=["Coelodonta antiquitatis"]),
            tmp_path / "a.tsv")
        assert "Coelodonta antiquitatis" not in weights and "Homo sapiens" not in weights

    def test_observation_gbif_overrides_verdict_only_under_support_policy(self, tmp_path, monkeypatch):
        db = self._db(tmp_path)
        cfg = _palaeo_cfg(tmp_path, db, name_index=_tiny_index(), include_gbif=True,
                          gbif_palaeo_conflict="support")
        tier1 = expand_bbox(cfg.bbox, 1.5)

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            counts = {"Coelodonta antiquitatis": 3} if bbox == tier1 else {}
            _write_fake_gbif_csv_with_counts(out_csv, counts)
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        weights = generate_plausibility(cfg, tmp_path / "a.tsv")
        assert weights["Coelodonta antiquitatis"] == 1.25
        # Default policy: neutral row, conflict recorded in the provenance.
        import json

        cfg_n = _palaeo_cfg(tmp_path, db, name_index=_tiny_index(), include_gbif=True)
        weights = generate_plausibility(cfg_n, tmp_path / "b.tsv")
        assert weights["Coelodonta antiquitatis"] == 1.0
        prov = json.loads((tmp_path / "b.provenance.json").read_text())
        assert prov["gbif_merge"]["conflict_neutral_names"] == ["Coelodonta antiquitatis"]

    def test_conflict_policy_and_min_observations_change_the_cache_key(self):
        from fillet.plausibility import plausibility_fingerprint

        base = plausibility_fingerprint(PlausibilityConfig())
        assert plausibility_fingerprint(PlausibilityConfig(gbif_palaeo_conflict="support")) != base
        assert plausibility_fingerprint(PlausibilityConfig(gbif_support_min_occurrences=1)) != base
        assert plausibility_fingerprint(PlausibilityConfig(gbif_support_min_occurrences_groups=())) != base
        assert plausibility_fingerprint(PlausibilityConfig(pollen_distance_factor=1.0)) != base
        assert plausibility_fingerprint(PlausibilityConfig(pollen_max_tier="native")) != base

    def test_specimen_basis_gbif_cannot_override_verdict(self, tmp_path, monkeypatch):
        db = self._db(tmp_path)
        cfg = _palaeo_cfg(tmp_path, db, name_index=_tiny_index(), include_gbif=True,
                          gbif_basis_of_record=("HUMAN_OBSERVATION", "PRESERVED_SPECIMEN"))
        seen = []

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir, basis=None):
            seen.append(tuple(basis))
            _write_fake_gbif_csv_with_counts(out_csv, {"Coelodonta antiquitatis": 50})
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        weights = generate_plausibility(cfg, tmp_path / "a.tsv")
        assert "Coelodonta antiquitatis" not in weights  # conflict -> neutral
        assert seen and all(b == ("HUMAN_OBSERVATION", "PRESERVED_SPECIMEN") for b in seen)


class TestGbifBasisArgument:
    def _fake_run(self, calls, known=("human_machine", "observed", "machine")):
        from unittest.mock import MagicMock

        def fake_run(cmd, **kwargs):
            preset = cmd[cmd.index("--basis") + 1]
            calls.append(preset)
            if preset not in known:
                return MagicMock(returncode=2, stderr=f"error: Unknown --basis: {preset!r}")
            out_path = Path(cmd[cmd.index("--out") + 1])
            _write_fake_gbif_csv_with_counts(out_path, {"Ovis dalli": 2 if preset == "machine" else 5})
            return MagicMock(returncode=0, stderr="")
        return fake_run

    def test_observation_basis_uses_human_machine_preset(self, tmp_path, monkeypatch):
        import subprocess as subprocess_mod
        from fillet.plausibility import _run_gbif_query

        calls = []
        monkeypatch.setattr(subprocess_mod, "run", self._fake_run(calls))
        assert _run_gbif_query(tmp_path / "fgA", "mammals", (-130.0, 48.0, -120.0, 55.0),
                               tmp_path / "o.csv", None)
        assert calls == ["human_machine"]

    def test_old_flyguide_falls_back_to_disjoint_presets_with_summed_counts(self, tmp_path, monkeypatch):
        import subprocess as subprocess_mod
        from fillet.plausibility import _run_gbif_query

        calls = []
        monkeypatch.setattr(subprocess_mod, "run", self._fake_run(calls, known=("observed", "machine")))
        out = tmp_path / "o.csv"
        assert _run_gbif_query(tmp_path / "fgB", "mammals", (-130.0, 48.0, -120.0, 55.0), out, None)
        assert calls == ["human_machine", "machine", "observed"]
        with open(out, newline="") as fh:
            row = next(csv.DictReader(fh))
        assert row["gbif_occurrence_count"] == "7"
        calls.clear()
        _run_gbif_query(tmp_path / "fgB", "mammals", (-130.0, 48.0, -120.0, 55.0), out, None)
        assert calls == ["machine", "observed"]  # remembered per FlyGuide dir


class TestV3CacheKey:
    def test_every_parameter_changes_the_fingerprint(self):
        import dataclasses

        from fillet.plausibility import plausibility_fingerprint

        base = PlausibilityConfig()
        ref = plausibility_fingerprint(base)
        changes = {
            "palaeo_r1_floor_km": 301.0, "palaeo_r2_floor_km": 751.0, "palaeo_r3_floor_km": 1501.0,
            "palaeo_r3_cap_km": 2501.0, "palaeo_window_min_ka": 16.0,
            "palaeo_far_envelope_min_ka": 101.0, "palaeo_cell_deg": 0.25,
            "palaeo_min_far_cells": 9.0, "palaeo_min_far_cells_plants": 11.0,
            "palaeo_min_far_cells_birds": 16.0, "palaeo_bird_distance_factor": 3.0,
            "palaeo_coverage_min_cells": 26, "palaeo_coverage_retry_factor": 3.0,
            "gbif_override_min_occurrences": 4, "implausible_fossil_weight": 0.4,
            "gbif_basis_of_record": ("HUMAN_OBSERVATION",), "never_implausible": False,
            "never_implausible_extra": ["Bos gaurus"], "plausible_weight": 1.3,
            "tier2_weight": 0.9, "tier3_weight": 0.5, "tier2_scale_multiplier": 3.0,
            "tier3_scale_multiplier": 6.0, "include_builtin_db": False,
            "palaeo_gated_sources": ("Neotoma-raw",), "taxonomy_nodes": "/no/such/nodes.dmp",
        }
        for name, value in changes.items():
            assert plausibility_fingerprint(dataclasses.replace(base, **{name: value})) != ref, name

    def test_never_implausible_file_content_changes_the_fingerprint(self, tmp_path):
        from fillet.plausibility import plausibility_fingerprint

        f = tmp_path / "n.tsv"
        f.write_text("name\treason\nHomo sapiens\thuman\n")
        a = plausibility_fingerprint(PlausibilityConfig(never_implausible_path=str(f)))
        f.write_text("name\treason\nHomo sapiens\thuman\nBos gaurus\tx\n")
        b = plausibility_fingerprint(PlausibilityConfig(never_implausible_path=str(f)))
        assert a != b

    def test_basis_and_exemption_switch_give_new_cache_files(self, tmp_path, monkeypatch):
        from fillet.plausibility import build_sample_plausibility

        fg = _fake_fg_dir(tmp_path)
        monkeypatch.setattr(
            "fillet.plausibility._run_gbif_query",
            lambda fg_dir, taxon, bbox, out_csv, cache_dir, basis=None: (
                _write_fake_gbif_csv(out_csv, []) or True),
        )
        common = dict(cache_dir=tmp_path / "cache", flyguide_dir=str(fg), include_builtin_db=False)
        p_default = build_sample_plausibility(64.06, -139.43, **common)
        p_basis = build_sample_plausibility(64.06, -139.43, gbif_basis_of_record=["HUMAN_OBSERVATION"], **common)
        p_off = build_sample_plausibility(64.06, -139.43, never_implausible=False, **common)
        assert len({p_default, p_basis, p_off}) == 3

    def test_v2_cached_table_is_not_reused(self, tmp_path, monkeypatch):
        import hashlib

        from fillet.plausibility import build_sample_plausibility

        fg = _fake_fg_dir(tmp_path)
        cache = tmp_path / "cache"
        cache.mkdir()
        v2_key = "|".join(["64.06", "-139.43", "14000.0", "60.0", "animals,plants", "v2"])
        v2_path = cache / f"plaus_{hashlib.sha1(v2_key.encode()).hexdigest()[:16]}.tsv"
        v2_path.write_text("name\tweight\nStale species\t1.25\n")
        monkeypatch.setattr(
            "fillet.plausibility._run_gbif_query",
            lambda fg_dir, taxon, bbox, out_csv, cache_dir, basis=None: (
                _write_fake_gbif_csv(out_csv, ["Bison priscus"]) or True),
        )
        out = build_sample_plausibility(64.06, -139.43, age_years=14000, cache_dir=cache,
                                        flyguide_dir=str(fg), include_builtin_db=False)
        assert out != v2_path
        assert "Stale species" not in out.read_text()
