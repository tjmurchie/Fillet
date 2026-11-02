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

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir):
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

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir):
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

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir):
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

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir):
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

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir):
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

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir):
            call_count["n"] += 1
            _write_fake_gbif_csv(out_csv, [])
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        generate_plausibility(cfg, tmp_path / "plaus.tsv")

        assert call_count["n"] == 1 + len(_ECO_DENSITY_BREAKDOWN_GROUPS)

    def test_palaeo_tier_broadens_region_and_applies_graduated_weight(self, tmp_path, monkeypatch):
        cfg = PlausibilityConfig(
            bbox=(-141.0, 60.0, -123.0, 69.0),  # resolves to "north_america" per existing test
            age_years=20_000,  # Pleistocene, triggers palaeo queries
            taxa_groups=["mammals"],
            flyguide_dir=str(_fake_fg_dir(tmp_path)),
            include_gbif=False,
        )
        regions_queried = []

        def fake_palaeo(fg_dir, region, period, organisms, out_prefix, cache_dir):
            regions_queried.append(region)
            merged = f"{out_prefix}_merged.csv"
            species = ["Mammuthus primigenius"] if region == "holarctic" else []
            _write_fake_gbif_csv(merged, species)
            return True

        monkeypatch.setattr("fillet.plausibility._run_palaeo_query", fake_palaeo)
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")

        # Tier 1 = "north_america", Tier 2 = _broaden_region("north_america") = "holarctic".
        assert "north_america" in regions_queried
        assert "holarctic" in regions_queried
        assert weights["Mammuthus primigenius"] == cfg.tier2_weight
        content = (tmp_path / "plaus.tsv").read_text()
        assert "_nearby" in content

    def test_no_taxa_found_anywhere_returns_empty(self, tmp_path, monkeypatch):
        cfg = PlausibilityConfig(
            bbox=(-130.0, 48.0, -120.0, 55.0),
            taxa_groups=["animals"],
            flyguide_dir=str(_fake_fg_dir(tmp_path)),
            include_palaeo=False,
        )

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir):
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

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir):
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

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir):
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

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir):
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

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir):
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

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir):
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
            lambda fg_dir, taxon, bbox, out_csv, cache_dir: (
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
            lambda fg_dir, taxon, bbox, out_csv, cache_dir: (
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
            lambda fg_dir, taxon, bbox, out_csv, cache_dir: (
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
            lambda fg_dir, taxon, bbox, out_csv, cache_dir: (
                _write_fake_gbif_csv(out_csv, []) or True
            ),
        )
        out_path = build_sample_plausibility(
            64.06, -139.43, precision="not-a-real-precision",
            cache_dir=tmp_path / "cache", flyguide_dir=str(fg), include_builtin_db=False,
        )
        assert out_path.exists()


class TestBuiltinDbFallback:
    """Part 1/Phase C of the built-in-palaeo-database plan: the bundled offline
    palaeo database is queried (a) automatically whenever FlyGuide/live network
    queries can't run at all, and (b) as an always-on supplement to live results
    that never overrides them -- never a replacement for the live-query pipeline.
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
        """A taxon confirmed by a live GBIF query keeps that result even if the
        built-in DB would place it at a weaker tier -- setdefault means live
        queries, run first, always win."""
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

        def fake_gbif(fg_dir, taxon, bbox, out_csv, cache_dir):
            species = ["Ursus americanus"] if bbox == tier1_bbox else []
            _write_fake_gbif_csv(out_csv, species)
            return True

        monkeypatch.setattr("fillet.plausibility._run_gbif_query", fake_gbif)
        weights = generate_plausibility(cfg, tmp_path / "plaus.tsv")
        assert weights["Ursus americanus"] == cfg.plausible_weight  # native tier, from the live query

    def test_bbox_extent_overlap_used_when_present(self, tmp_path):
        """A record's presence-extent bbox is matched by OVERLAP, not just whether
        its single representative point falls inside a tier -- a species whose
        centroid sits well outside a small site bbox, but whose real range extent
        overlaps it, must still be found."""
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
        assert weights["Rangifer tarandus"] == cfg.plausible_weight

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
