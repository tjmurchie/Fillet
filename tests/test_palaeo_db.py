"""Tests for fillet.palaeo_db -- the built-in offline Quaternary palaeo-database module
(Part 1 of the built-in-palaeo-database plan, ~/.claude/plans/built-in-palaeo-database.md).

Covers the ICS-ratified chronostratigraphy epoch-bucket classifier and the SQLite
reader/writer for the bundled database file. The Phase C wiring into
generate_plausibility() itself is tested in test_plausibility.py; real source ETL scripts
(Phase B) live in tools/build_palaeo_db.py, untested here -- this module is deliberately
dependency-free and self-contained.
"""
from __future__ import annotations

import pytest

from fillet.palaeo_db import (
    EARLY_PLEISTOCENE_START_YBP,
    HOLOCENE_START_YBP,
    LATE_HOLOCENE_START_YBP,
    LATE_PLEISTOCENE_START_YBP,
    MIDDLE_HOLOCENE_START_YBP,
    MIDDLE_PLEISTOCENE_START_YBP,
    PalaeoRecord,
    epoch_bucket,
    epoch_bucket_range,
    read_builtin_palaeo_db,
    write_builtin_palaeo_db,
)


class TestEpochBucketBoundaries:
    """Every ICS-ratified boundary, both sides -- these are the exact numbers a future
    maintainer would get wrong first if the boundary convention (inclusive at the OLDER
    edge) isn't obvious from the code alone."""

    def test_start_of_quaternary_is_early_pleistocene(self):
        assert epoch_bucket(EARLY_PLEISTOCENE_START_YBP) == "early_pleistocene"

    def test_just_older_than_quaternary_is_none(self):
        assert epoch_bucket(EARLY_PLEISTOCENE_START_YBP + 1) is None

    def test_early_middle_pleistocene_boundary(self):
        assert epoch_bucket(MIDDLE_PLEISTOCENE_START_YBP + 1) == "early_pleistocene"
        assert epoch_bucket(MIDDLE_PLEISTOCENE_START_YBP) == "middle_pleistocene"

    def test_middle_late_pleistocene_boundary(self):
        assert epoch_bucket(LATE_PLEISTOCENE_START_YBP + 1) == "middle_pleistocene"
        assert epoch_bucket(LATE_PLEISTOCENE_START_YBP) == "late_pleistocene"

    def test_pleistocene_holocene_boundary(self):
        assert epoch_bucket(HOLOCENE_START_YBP + 1) == "late_pleistocene"
        assert epoch_bucket(HOLOCENE_START_YBP) == "early_holocene"

    def test_early_middle_holocene_boundary(self):
        assert epoch_bucket(MIDDLE_HOLOCENE_START_YBP + 1) == "early_holocene"
        assert epoch_bucket(MIDDLE_HOLOCENE_START_YBP) == "middle_holocene"

    def test_middle_late_holocene_boundary(self):
        assert epoch_bucket(LATE_HOLOCENE_START_YBP + 1) == "middle_holocene"
        assert epoch_bucket(LATE_HOLOCENE_START_YBP) == "late_holocene"

    def test_present_day_is_late_holocene(self):
        assert epoch_bucket(0) == "late_holocene"

    def test_negative_age_is_none(self):
        assert epoch_bucket(-1) is None

    def test_none_input_is_none(self):
        assert epoch_bucket(None) is None


class TestEpochBucketRange:
    def test_both_none_is_none(self):
        assert epoch_bucket_range(None, None) is None

    def test_only_min_given_uses_min(self):
        assert epoch_bucket_range(0, None) == "late_holocene"

    def test_only_max_given_uses_max(self):
        assert epoch_bucket_range(None, EARLY_PLEISTOCENE_START_YBP) == "early_pleistocene"

    def test_uses_midpoint_of_range(self):
        # Midpoint of (0, 8400) = 4200 = the late/middle Holocene boundary itself.
        assert epoch_bucket_range(0, 8400) == "late_holocene"

    def test_range_straddling_pleistocene_holocene_boundary(self):
        # Midpoint of (5000, 20000) = 12500, which is > HOLOCENE_START_YBP (11700).
        assert epoch_bucket_range(5000, 20000) == "late_pleistocene"


class TestPalaeoRecordEpochProperty:
    def test_epoch_property_matches_epoch_bucket_range(self):
        r = PalaeoRecord(
            taxon_name="Mammuthus primigenius", record_type="occurrence_point",
            source="PBDB", source_license="CC BY 4.0", source_citation="paleobiodb.org",
            age_min_ybp=15000, age_max_ybp=25000,
        )
        assert r.epoch == epoch_bucket_range(15000, 25000)

    def test_no_age_data_gives_none_epoch(self):
        r = PalaeoRecord(
            taxon_name="Bos gaurus", record_type="species_region_list",
            source="PHYLACINE", source_license="CC0", source_citation="Faurby et al. 2018",
        )
        assert r.epoch is None


def _sample_records():
    return [
        PalaeoRecord(
            taxon_name="Bison priscus", record_type="occurrence_point",
            source="PBDB", source_license="CC BY 4.0",
            source_citation="Paleobiology Database, paleobiodb.org",
            lat=64.06, lon=-139.43,
            lat_min=63.0, lat_max=65.0, lon_min=-141.0, lon_max=-138.0,
            country="Canada", continent="North America",
            age_min_ybp=15000, age_max_ybp=25000, age_resolution="point_dated",
        ),
        PalaeoRecord(
            taxon_name="Megaloceros giganteus", record_type="species_region_list",
            source="Sandom et al. 2014", source_license="CC BY",
            source_citation="Sandom et al. 2014, Proc R Soc B",
            country="Ireland", continent="Europe",
            age_min_ybp=1000, age_max_ybp=132000, age_resolution="extinction_status_only",
        ),
    ]


class TestWriteReadRoundTrip:
    def test_round_trips_all_fields(self, tmp_path):
        db_path = tmp_path / "builtin_palaeo.sqlite"
        n = write_builtin_palaeo_db(_sample_records(), db_path)
        assert n == 2
        back = {r.taxon_name: r for r in read_builtin_palaeo_db(db_path)}
        bison = back["Bison priscus"]
        assert bison.record_type == "occurrence_point"
        assert bison.lat == pytest.approx(64.06)
        assert bison.lon == pytest.approx(-139.43)
        assert bison.lat_min == pytest.approx(63.0)
        assert bison.lat_max == pytest.approx(65.0)
        assert bison.lon_min == pytest.approx(-141.0)
        assert bison.lon_max == pytest.approx(-138.0)
        assert bison.country == "Canada"
        assert bison.age_resolution == "point_dated"
        assert bison.epoch == "late_pleistocene"
        elk = back["Megaloceros giganteus"]
        assert elk.record_type == "species_region_list"
        assert elk.lat is None
        assert elk.age_resolution == "extinction_status_only"

    def test_filter_by_taxon_names(self, tmp_path):
        db_path = tmp_path / "builtin_palaeo.sqlite"
        write_builtin_palaeo_db(_sample_records(), db_path)
        result = read_builtin_palaeo_db(db_path, taxon_names=["Bison priscus"])
        assert [r.taxon_name for r in result] == ["Bison priscus"]

    def test_filter_by_empty_taxon_list_returns_empty(self, tmp_path):
        db_path = tmp_path / "builtin_palaeo.sqlite"
        write_builtin_palaeo_db(_sample_records(), db_path)
        assert read_builtin_palaeo_db(db_path, taxon_names=[]) == []

    def test_missing_db_file_returns_empty_list_not_error(self, tmp_path):
        assert read_builtin_palaeo_db(tmp_path / "does_not_exist.sqlite") == []

    def test_write_overwrites_existing_file(self, tmp_path):
        db_path = tmp_path / "builtin_palaeo.sqlite"
        write_builtin_palaeo_db(_sample_records(), db_path)
        write_builtin_palaeo_db(_sample_records()[:1], db_path)
        result = read_builtin_palaeo_db(db_path)
        assert len(result) == 1

    def test_empty_records_writes_empty_db(self, tmp_path):
        db_path = tmp_path / "builtin_palaeo.sqlite"
        n = write_builtin_palaeo_db([], db_path)
        assert n == 0
        assert read_builtin_palaeo_db(db_path) == []
