"""Basemap data tests (Qt-free, offline): the bundled land file, the fallback outlines, graticule and view extents."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from fillet.wizard import sitemap_data as sm

ROOT = Path(__file__).resolve().parents[1]


def test_bundled_land_file_ships_with_its_licence_note():
    assert sm.LAND_GEOJSON.is_file() and sm.LAND_GEOJSON.stat().st_size > 50_000
    readme = (sm.LAND_GEOJSON.parent / "README.md").read_text(encoding="utf-8")
    assert "Natural Earth" in readme and "public domain" in readme


def test_land_rings_load_and_stay_in_the_world():
    rings = sm.load_land_rings()
    assert len(rings) > 100 and not sm.is_placeholder(rings)
    lons = [p[0] for r in rings for p in r]
    lats = [p[1] for r in rings for p in r]
    assert -180.0 <= min(lons) and max(lons) <= 180.0 and -90.0 <= min(lats) and max(lats) <= 90.0
    assert all(len(r) >= 3 for r in rings)


def test_land_covers_known_places_and_not_the_open_ocean():
    rings = sm.load_land_rings()

    def inside(lon, lat):
        for ring in rings:
            hit = False
            for (x1, y1), (x2, y2) in zip(ring, ring[1:] + ring[:1]):
                if (y1 > lat) != (y2 > lat) and lon < (x2 - x1) * (lat - y1) / (y2 - y1) + x1:
                    hit = not hit
            if hit:
                return True
        return False
    assert inside(-139.43, 64.06)          # the Yukon
    assert inside(10.0, 50.0)              # central Europe
    assert not inside(-150.0, 0.0)         # the equatorial Pacific
    assert not inside(-30.0, 30.0)         # the mid Atlantic


def test_geometry_rings_keep_only_exterior_rings():
    poly = {"type": "Polygon", "coordinates": [[[0, 0], [4, 0], [4, 4], [0, 0]], [[1, 1], [2, 1], [2, 2], [1, 1]]]}
    assert sm.rings_from_geometry(poly) == [[(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 0.0)]]
    multi = {"type": "MultiPolygon", "coordinates": [poly["coordinates"], [[[5, 5, 9], [6, 5, 9], [6, 6, 9]]]]}
    assert len(sm.rings_from_geometry(multi)) == 2 and sm.rings_from_geometry(multi)[1][0] == (5.0, 5.0)
    assert sm.rings_from_geometry({"type": "Point", "coordinates": [0, 0]}) == []


def test_a_missing_or_broken_file_falls_back_to_crude_outlines(tmp_path):
    missing = sm.load_land_rings(tmp_path / "nope.geojson")
    assert sm.is_placeholder(missing) and len(missing) == len(sm.PLACEHOLDER_LAND_RINGS)
    broken = tmp_path / "bad.geojson"
    broken.write_text("{not json", encoding="utf-8")
    assert sm.is_placeholder(sm.load_land_rings(broken))
    empty = tmp_path / "empty.geojson"
    empty.write_text(json.dumps({"type": "FeatureCollection", "features": []}), encoding="utf-8")
    assert sm.is_placeholder(sm.load_land_rings(empty))


def test_loaded_rings_are_copies():
    first = sm.load_land_rings()
    first[0].append((0.0, 0.0))
    assert sm.load_land_rings()[0] != first[0]


def test_projection_round_trip_and_orientation():
    x, y = sm.project(-139.43, 64.06)
    assert x < 0 and y < 0                       # west is left, north is up
    lon, lat = sm.unproject(x, y)
    assert lon == pytest.approx(-139.43) and lat == pytest.approx(64.06)
    assert sm.project(10, 20, px_per_deg=2.0) == (20.0, -40.0)


@pytest.mark.parametrize("px,step", [(60.0, 1), (40.0, 5), (11.2, 5), (5.6, 10), (3.8, 15), (1.9, 30), (0.1, 30), (100.0, 1)])
def test_graticule_step_is_the_finest_that_is_not_cramped(px, step):
    assert sm.graticule_step(px) == step


def test_graticule_values_and_labels():
    assert sm.graticule_values(30, -180, 180) == [-180, -150, -120, -90, -60, -30, 0, 30, 60, 90, 120, 150, 180]
    assert sm.graticule_values(10, 5, 25) == [10, 20] and sm.graticule_values(10, 25, 5) == [10, 20]
    assert (sm.format_lat(64), sm.format_lat(-30), sm.format_lat(0)) == ("64°N", "30°S", "0°")
    assert (sm.format_lon(-139), sm.format_lon(10), sm.format_lon(0)) == ("139°W", "10°E", "0°")


def test_antimeridian_box_splits_in_two_and_clamps():
    assert sm.split_antimeridian((-130, 48, -120, 55)) == [(-130.0, 48.0, -120.0, 55.0)]
    assert sm.split_antimeridian((170, 60, -170, 70)) == [(170.0, 60.0, 180.0, 70.0), (-180.0, 60.0, -170.0, 70.0)]
    assert sm.split_antimeridian((-200, 95, 200, -95)) == [(-180.0, -90.0, 180.0, 90.0)]
    with pytest.raises(ValueError):
        sm.split_antimeridian((0, 0, math.nan, 1))


def test_fit_extent_pads_clamps_and_keeps_a_minimum_span():
    assert sm.fit_extent([]) is None and sm.fit_extent([(0, 0, math.inf, 1)]) is None
    box = sm.fit_extent([(-130, 48, -120, 55)])
    assert box[0] < -130 and box[2] > -120 and box[1] < 48 and box[3] > 55
    tiny = sm.fit_extent([(10.0, 10.0, 10.001, 10.001)])
    assert tiny[2] - tiny[0] == pytest.approx(4.0) and tiny[3] - tiny[1] == pytest.approx(4.0)
    world = sm.fit_extent([(-180, -90, 180, 90)])
    assert world == sm.WORLD_EXTENT
    wrapped = sm.fit_extent([(170, 60, -170, 70)])
    assert wrapped[0] == -180.0 and wrapped[2] == 180.0           # both parts of the dateline box are inside
    both = sm.fit_extent([(-130, 48, -120, 55), (10, 40, 20, 50)])
    assert both[0] < -130 and both[2] > 20


def test_fit_scale_makes_the_extent_just_fit():
    scale = sm.fit_scale((-10, -5, 10, 5), 400, 400)
    assert scale == pytest.approx(400 / (20 * sm.PX_PER_DEG))
    gutter = sm.fit_scale((-10, -5, 10, 5), 400, 400, gutter_px=(50, 0, 50, 0))
    assert gutter == pytest.approx(300 / (20 * sm.PX_PER_DEG))


def test_radius_ellipse_matches_the_table_builders_box():
    from fillet import plausibility
    lat, lon, radius = 64.06, -139.43, 60.0
    dlon, dlat = sm.radius_degrees(lat, radius)
    box = plausibility.point_to_bbox(lat, lon, radius)
    assert box[2] - lon == pytest.approx(dlon) and lat - box[1] == pytest.approx(dlat)
    assert dlon > dlat                      # a degree of longitude is shorter at high latitude


def test_data_folder_is_listed_in_the_package_data():
    text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert '"data/map/*"' in text
