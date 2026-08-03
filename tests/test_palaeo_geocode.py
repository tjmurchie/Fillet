"""Tests for fillet.palaeo_geocode -- offline lat/lon -> country/continent tagging used
only by the built-in-palaeo-database ETL tooling (Phase B of
~/.claude/plans/built-in-palaeo-database.md), never at Fillet runtime.

Uses tiny synthetic country polygons (not the real ~7 MB geoBoundaries extract) so this
test stays fast and self-contained -- geoBoundaries' own JSON schema is mirrored exactly
(properties.iso3/name for the boundary file, boundaryISO/Continent for the metadata file)
so a real extract round-trips through the same code path untested here only in scale, not
in shape.
"""
from __future__ import annotations

import json

import pytest

shapely = pytest.importorskip("shapely")

from fillet.palaeo_geocode import CountryGeocoder  # noqa: E402


def _write_fixture(tmp_path):
    boundaries = {
        "type": "FeatureCollection",
        "features": [
            {
                "type": "Feature",
                "properties": {"iso3": "CAN", "name": "Canada"},
                "geometry": {
                    "type": "Polygon",
                    "coordinates": [[[-141, 60], [-141, 70], [-120, 70], [-120, 60], [-141, 60]]],
                },
            },
            {
                "type": "Feature",
                "properties": {"iso3": "MEX", "name": "Mexico"},
                "geometry": {
                    "type": "Polygon",
                    "coordinates": [[[-105, 15], [-105, 25], [-95, 25], [-95, 15], [-105, 15]]],
                },
            },
        ],
    }
    metadata = [
        {"boundaryISO": "CAN", "Continent": "Northern America"},
        {"boundaryISO": "MEX", "Continent": "Latin America and the Caribbean"},
    ]
    boundaries_path = tmp_path / "boundaries.geojson"
    metadata_path = tmp_path / "metadata.json"
    boundaries_path.write_text(json.dumps(boundaries))
    metadata_path.write_text(json.dumps(metadata))
    return boundaries_path, metadata_path


class TestCountryGeocoder:
    def test_point_inside_canada(self, tmp_path):
        b, m = _write_fixture(tmp_path)
        geo = CountryGeocoder(b, m)
        iso3, name, continent = geo.lookup(64.06, -139.43)
        assert iso3 == "CAN"
        assert name == "Canada"
        assert continent == "Northern America"

    def test_point_inside_mexico(self, tmp_path):
        b, m = _write_fixture(tmp_path)
        geo = CountryGeocoder(b, m)
        iso3, name, continent = geo.lookup(19.4, -99.1)
        assert iso3 == "MEX"
        assert continent == "Latin America and the Caribbean"

    def test_point_outside_any_country_returns_all_none(self, tmp_path):
        b, m = _write_fixture(tmp_path)
        geo = CountryGeocoder(b, m)
        iso3, name, continent = geo.lookup(0.0, -140.0)
        assert (iso3, name, continent) == (None, None, None)

    def test_missing_continent_metadata_is_none_not_error(self, tmp_path):
        boundaries = {
            "type": "FeatureCollection",
            "features": [
                {
                    "type": "Feature",
                    "properties": {"iso3": "XXX", "name": "Testland"},
                    "geometry": {
                        "type": "Polygon",
                        "coordinates": [[[0, 0], [0, 1], [1, 1], [1, 0], [0, 0]]],
                    },
                }
            ],
        }
        b = tmp_path / "b.geojson"
        m = tmp_path / "m.json"
        b.write_text(json.dumps(boundaries))
        m.write_text(json.dumps([]))  # no metadata entry for XXX at all
        geo = CountryGeocoder(b, m)
        iso3, name, continent = geo.lookup(0.5, 0.5)
        assert iso3 == "XXX"
        assert continent is None
