"""Qt-free tests of the site map layer data: countries, ecoregions, places and the relief grid."""
from __future__ import annotations

import pytest

from fillet.wizard import sitemap_data as md


def test_layer_defaults_and_info():
    d = md.default_layers()
    assert set(d) == set(md.LAYER_KEYS)
    assert d == {"land": True, "countries": True, "states": False, "ecoregions": False, "elevation": False, "roads": False, "places": False}
    for key, label, tip, _on in md.LAYER_INFO:
        assert label and len(tip) > 20


def test_ecoregion_tooltip_states_the_coverage():
    tip = {k: t for k, _l, t, _o in md.LAYER_INFO}[md.LAYER_ECOREGIONS]
    assert "30 degrees N" in tip


def test_countries_load_and_hit_test():
    countries = md.load_countries()
    assert len(countries) > 150
    assert md.region_at(countries, 2.35, 48.85).name == "France"
    assert md.region_at(countries, -100.0, 40.0).name == "United States of America"
    assert md.region_at(countries, -30.0, 0.0) is None          # open Atlantic


def test_polygon_holes_are_excluded():
    outer = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0), (0.0, 0.0)]
    hole = [(4.0, 4.0), (6.0, 4.0), (6.0, 6.0), (4.0, 6.0), (4.0, 4.0)]
    assert md.point_in_polygon(2.0, 2.0, [outer, hole])
    assert not md.point_in_polygon(5.0, 5.0, [outer, hole])
    assert not md.point_in_polygon(11.0, 5.0, [outer, hole])


def test_ecoregions_load_and_cover_north_only():
    eco = md.load_ecoregions()
    assert len(eco) > 250
    hit = md.region_at(eco, 10.0, 52.0)                          # central Europe
    assert hit is not None and hit.props.get("biome") and hit.props.get("realm")
    assert md.region_at(eco, 25.0, 0.0) is None                  # equatorial Africa lies south of the file
    assert md.region_at(eco, 0.0, -80.0) is not None             # Antarctic ice region is included


def test_biome_hue_is_stable_and_spread():
    assert md.biome_hue("Tundra") == md.biome_hue("Tundra")
    hues = {md.biome_hue(b) for b in ("Tundra", "Taiga", "Boreal Forests/Taiga", "Mangroves", "Deserts & Xeric Shrublands")}
    assert len(hues) >= 4
    assert all(0 <= h < 360 for h in hues)


def test_places_file_shape():
    places = md.load_places()
    assert len(places) >= 300
    assert sum(1 for p in places if p.kind == "capital") >= 180
    assert sum(1 for p in places if p.kind == "city") >= 140
    for p in places:
        assert -90 <= p.lat <= 90 and -180 <= p.lon <= 180 and p.tier in (1, 2, 3) and p.name and p.country
    names = {p.name: p for p in places}
    assert abs(names["Paris"].lat - 48.9) < 0.3 and abs(names["Paris"].lon - 2.4) < 0.3
    assert "Washington, D.C." in names                           # a quoted field with a comma survives


def test_visible_places_grow_with_zoom_and_order_by_tier():
    places = md.load_places()
    far, mid, near = (md.visible_places(places, s) for s in (1.5, 5.0, 20.0))
    assert 0 < len(far) < len(mid) < len(near) == len(places)
    assert all(p.tier == 1 for p in far)
    tiers = [p.tier for p in near]
    assert tiers == sorted(tiers)
    labelled_far = md.visible_places(places, 2.0, labels=True)
    assert labelled_far == []                                    # no labels below the first zoom threshold
    assert len(md.visible_places(places, 3.0, labels=True)) < len(md.visible_places(places, 3.0))


def test_missing_files_give_empty_layers(tmp_path):
    assert md.load_countries(tmp_path / "nope.geojson") == []
    assert md.load_ecoregions(tmp_path / "nope.geojson") == []
    assert md.load_places(tmp_path / "nope.csv") == []


def test_bad_places_rows_are_skipped(tmp_path):
    f = tmp_path / "p.csv"
    f.write_text("# note\nname,country,lat,lon,kind,tier\nA,X,1,2,city,3\nB,X,notanumber,2,city,3\n", encoding="utf-8")
    assert [p.name for p in md.load_places(f)] == ["A"]


def test_elevation_grid_and_render():
    pytest.importorskip("numpy")
    assert md.elevation_available()
    assert md.elevation_at(86.9, 28.0) > 3000                    # Himalaya
    assert md.elevation_at(-30.0, 0.0) < -2000                   # mid-Atlantic
    assert md.elevation_at(200.0, 0.0) is None
    rgb = md.render_elevation_rgb()
    assert rgb.shape == (721, 1441, 3) and rgb.dtype.name == "uint8"
    ext = md.elevation_extent()
    assert ext[0] < -180 < ext[2] - 360 + 1 and ext[3] > 90
