"""W203: map privacy. Online tiles are never requested finer than the "Finest online detail" limit; the client string carries
no identity; the site marker is a true-ground-size disc. The HTTP layer is mocked: no network."""
from __future__ import annotations

import math
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QPointF, QSettings  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.widgets import map_detail  # noqa: E402
from fillet.gui.launch_wizard.widgets.site_map import SiteMap  # noqa: E402
from fillet.wizard import maplod, maptiles  # noqa: E402
from fillet.wizard import sitemap_data as md  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _png(size: int = 16) -> bytes:
    from qtpy.QtCore import QBuffer, QByteArray, QIODevice
    from qtpy.QtGui import QColor, QImage
    img = QImage(size, size, QImage.Format.Format_RGB888)
    img.fill(QColor(128, 100, 0))
    ba = QByteArray()
    buf = QBuffer(ba)
    buf.open(QIODevice.OpenModeFlag.WriteOnly)
    img.save(buf, "PNG")
    return bytes(ba)


class Net:
    def __init__(self):
        self.urls = []

    def __call__(self, url, timeout, max_bytes):
        self.urls.append(url)
        return _png()


def _zs(urls):
    return {int(u.split("/terrarium/")[1].split("/")[0]) for u in urls}


# ------------------------------------------------------------------------------------------------ zoom limit

@pytest.mark.parametrize("limit,lat,expected", [
    (20, 0.0, 11), (10, 0.0, 12), (50, 0.0, 9),
    (20, 50.0, 10), (10, 50.0, 11), (50, 50.0, 9),
    (20, 80.0, 8), (20, 89.0, 7)])
def test_max_online_zoom_by_latitude(limit, lat, expected):
    z = maptiles.max_online_zoom(lat, limit)
    assert z == expected
    assert maptiles.tile_width_km(z, lat) >= limit * maptiles.ONLINE_LIMIT_TOLERANCE      # the allowed tile is big enough
    if z < maptiles.MAX_ONLINE_ZOOM:
        assert maptiles.tile_width_km(z + 1, lat) < limit * maptiles.ONLINE_LIMIT_TOLERANCE   # and the next one is not
    assert math.isclose(maptiles.tile_width_km(11, 0.0), 19.57, abs_tol=0.01)


def test_max_online_zoom_is_clamped():
    assert maptiles.max_online_zoom(0.0, 10) == maptiles.MAX_ONLINE_ZOOM
    assert maptiles.ONLINE_LIMIT_DEFAULT_KM == 20 and maptiles.ONLINE_LIMIT_CHOICES_KM == (10, 20, 50)
    assert maptiles.normalise_online_limit("garbage") == 20 and maptiles.normalise_online_limit(17) == 20


def test_provider_allows_only_tiles_at_least_the_limit(tmp_path):
    prov = maptiles.TerrariumProvider(limit_km=20)
    x, y = maptiles.lonlat_to_tile(11.0, 47.0, 10)
    assert prov.allowed((10, x, y))
    x, y = maptiles.lonlat_to_tile(11.0, 47.0, 11)
    assert not prov.allowed((11, x, y))                  # 13.4 km wide at 47 degrees
    x, y = maptiles.lonlat_to_tile(11.0, 0.05, 11)
    assert prov.allowed((11, x, y))                      # 19.6 km at the equator


def test_fetcher_makes_no_request_above_the_limit_and_serves_the_cache(tmp_path):
    net = Net()
    cache = maptiles.DiskCache(tmp_path / "c", 10 ** 8)
    f = maptiles.Fetcher(cache=cache, opener=net)
    prov = maptiles.TerrariumProvider(limit_km=20)
    x, y = maptiles.lonlat_to_tile(11.0, 47.0, 12)
    assert f.get(prov, (12, x, y)) is None and net.urls == [] and f.blocked == 1       # refused, nothing sent
    cache.put(prov.cache_key((12, x, y)), b"cached")
    assert f.get(prov, (12, x, y)) == b"cached" and net.urls == []                      # the cache still serves it
    x, y = maptiles.lonlat_to_tile(11.0, 47.0, 10)
    assert f.get(prov, (10, x, y)) and len(net.urls) == 1                               # an allowed tile is requested


def test_request_url_carries_only_zxy_and_user_agent_is_generic():
    prov = maptiles.TerrariumProvider()
    url = prov.url((10, 539, 358))
    assert url == "https://s3.amazonaws.com/elevation-tiles-prod/terrarium/10/539/358.png"
    assert "?" not in url and "@" not in url
    ua = maptiles.USER_AGENT
    assert "@" not in ua and ua == "Fillet-map/1.1"
    import getpass
    import socket
    assert getpass.getuser() not in ua and socket.gethostname() not in ua
    for name in maptiles.NE_PACKS:                                            # packs are whole-world files, no coordinates
        pu = maptiles.VectorPackProvider().url(name)
        assert pu.startswith("https://raw.githubusercontent.com/nvkelso/natural-earth-vector/") and "?" not in pu


def test_pack_choice_does_not_depend_on_the_visible_location(tmp_path):
    cache = maptiles.DiskCache(tmp_path / "c", 10 ** 8)
    assert [maplod.wanted_pack(layer, 80.0, cache) for layer in ("countries", "roads")] == \
        [maplod.wanted_pack(layer, 80.0, cache) for layer in ("countries", "roads")]
    import inspect
    assert "lat" not in inspect.signature(maplod.wanted_pack).parameters and "bbox" not in inspect.signature(maplod.wanted_pack).parameters


def test_choose_tiles_respects_the_limit_for_the_view():
    view = (10.0, 46.9, 10.2, 47.05)
    free = maplod.choose_tiles(view, 800.0)
    limited = maplod.choose_tiles(view, 800.0, limit_km=50)
    assert free and max(t[0] for t in free) > max(t[0] for t in limited)
    assert max(t[0] for t in limited) <= maptiles.max_online_zoom(47.05, 50)
    hi = (10.0, 69.9, 10.2, 70.05)                                   # the 20 km limit bites at high latitude
    assert max(t[0] for t in maplod.choose_tiles(hi, 800.0, limit_km=20)) <= maptiles.max_online_zoom(70.05, 20)
    assert max(t[0] for t in maplod.choose_tiles(hi, 800.0, limit_km=20)) < max(t[0] for t in maplod.choose_tiles(hi, 800.0))


# ------------------------------------------------------------------------------------------------ the widget

@pytest.fixture
def sm(tmp_path):
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope, str(tmp_path / "qs"))
    previous = QSettings.defaultFormat()
    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    m = SiteMap(theme="Dark Navy")
    m.resize(700, 460)
    m.set_layers({k: False for k in md.LAYER_KEYS})
    m.set_fetch_detail(True)                                                # opt-in (default off): these tests exercise fetching
    net = Net()
    loader = m.detail_loader()
    loader.fetcher.cache = maptiles.DiskCache(tmp_path / "cache", 10 ** 8)
    loader.fetcher.opener = net
    loader.synchronous = True
    m._test_net = net
    m.show()
    yield m
    m.close()
    QSettings.setDefaultFormat(previous)


def test_deep_zoom_makes_no_request_finer_than_the_limit_and_says_so(sm):
    sm.set_layer("elevation", True)
    sm.set_online_limit_km(50)
    sm.set_view(11.0, 47.0, 800.0)                                         # far deeper than 50 km tiles
    sm._request_detail()
    urls = sm._test_net.urls
    limit_z = maptiles.max_online_zoom(max(abs(sm._view_bbox()[1]), abs(sm._view_bbox()[3])), 50)
    assert urls and max(_zs(urls)) <= limit_z
    for u in urls:
        z, x, y = (int(v) for v in u.split("/terrarium/")[1][:-4].split("/"))
        assert maptiles.tile_width_km(z, maptiles.tile_poleward_lat(z, y)) >= 50 * maptiles.ONLINE_LIMIT_TOLERANCE
    assert sm.detail_status() == "Online detail limited to ~50 km tiles to protect site locations"
    n = len(urls)
    sm._request_detail()
    assert len(sm._test_net.urls) == n
    assert sm.grab().toImage().width() == 700                              # still paints (upscaled coarse tiles)


def test_finer_cached_tiles_are_used_but_not_requested(sm):
    sm.set_layer("elevation", True)
    sm.set_online_limit_km(50)
    sm.set_view(11.0, 47.0, 800.0)
    view = sm._view_bbox()
    want = maplod.choose_tiles(view, 800.0)
    assert max(t[0] for t in want) > maptiles.max_online_zoom(47.1, 50)
    prov = maptiles.TerrariumProvider()
    for t in want:
        sm.detail_loader().cache.put(prov.cache_key(t), _png())
    sm._request_detail()
    assert any(k[0] == want[0][0] for k in sm.detail_loader().tiles)
    assert not any(_zs([u]) & {want[0][0]} for u in sm._test_net.urls)


def test_changing_the_limit_changes_what_is_requested(sm):
    sm.set_layer("elevation", True)
    sm.set_view(11.0, 47.0, 800.0)
    sm.set_online_limit_km(50)
    sm._request_detail()
    z50 = max(_zs(sm._test_net.urls))
    assert sm.detail_status().startswith("Online detail limited to ~50 km")
    sm.set_online_limit_km(20)
    sm._request_detail()
    assert max(_zs(sm._test_net.urls)) > z50 and not sm.detail_status().startswith("Online detail limited")


def test_online_limit_setting_persists(sm):
    assert sm.online_limit_km() == 20 and sm.limit_combo.currentData() == 20
    sm.set_persistence(True)
    sm.set_online_limit_km(50)
    other = SiteMap()
    other.set_persistence(True)
    assert other.online_limit_km() == 50 and other.limit_combo.currentData() == 50
    other.close()


def test_site_marker_persists_and_defaults_to_20km(sm):
    assert sm.site_marker_km() == 20
    sm.set_persistence(True)
    sm.set_site_marker_km(5)
    other = SiteMap()
    other.set_persistence(True)
    assert other.site_marker_km() == 5 and other.marker_combo.currentData() == 5
    other.close()


# ------------------------------------------------------------------------------------------------ site disc

def test_disc_radius_scales_with_zoom_and_has_a_minimum(sm):
    sm.set_site_marker_km(20)
    sm.set_view(11.0, 0.0, 400.0)
    rx, ry = sm.site_disc_radii_px(0.0)
    assert math.isclose(ry, 20.0 / md.KM_PER_DEGREE_LAT * 400.0, rel_tol=1e-6)         # true ground distance
    sm.set_view(11.0, 0.0, 800.0)
    assert math.isclose(sm.site_disc_radii_px(0.0)[1], 2 * ry, rel_tol=1e-6)
    sm.set_view(11.0, 0.0, 1.0)
    assert sm.site_disc_radii_px(0.0) == (6.0, 6.0)                                     # the minimum when zoomed out
    sm.set_site_marker_km(0)
    assert sm.site_disc_radii_px(0.0) == (0.0, 0.0)                                     # exact point: the small dot


def test_disc_is_wider_in_degrees_at_high_latitude(sm):
    sm.set_site_marker_km(50)
    sm.set_view(11.0, 60.0, 300.0)
    rx, ry = sm.site_disc_radii_px(60.0)
    assert rx > 1.9 * ry                                                                # equirectangular: 1/cos(60) = 2


def test_disc_covers_the_ground_distance_on_screen(sm):
    sm.set_dots([("a", "A", 47.0, 11.0)])
    sm.set_site_marker_km(20)
    sm.set_view(11.0, 47.0, 500.0)
    img = sm.grab().toImage()
    c = sm.lonlat_to_widget(11.0, 47.0)
    rx, ry = sm.site_disc_radii_px(47.0)
    inside = img.pixelColor(int(c.x() + rx * 0.5), int(c.y()))
    sm.set_site_marker_km(0)
    exact = sm.grab().toImage().pixelColor(int(c.x() + rx * 0.5), int(c.y()))
    assert inside != exact                                                              # the disc is drawn out there


def test_marker_choices_and_labels(sm):
    assert [sm.marker_combo.itemData(i) for i in range(sm.marker_combo.count())] == [0, 5, 10, 20, 50]
    assert sm.marker_combo.itemText(0) == "Exact point (small dot)"
    assert [sm.limit_combo.itemData(i) for i in range(sm.limit_combo.count())] == [10, 20, 50]
    assert sm.limit_label.text() == "Finest online detail (tile size on the ground)"
    for w in (sm.limit_combo, sm.marker_combo):
        assert 0 < len(w.toolTip()) <= 200


def test_map_help_states_exactly_what_is_sent():
    from fillet.gui.launch_wizard.page_map import MAP_HELP_MD
    for needle in ("z/x/y", "IP address", "Fillet-map/1.1", "Finest online detail", "Site marker size", "screenshots"):
        assert needle in MAP_HELP_MD
    assert "@" not in maptiles.USER_AGENT
    assert map_detail.maptiles is maptiles
    assert QPointF(0, 0) is not None
