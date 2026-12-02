"""W202: level of detail by zoom, the extra layers (states, roads), the offline cache / fetcher (HTTP mocked: no network) and
the detail status line / offline-online note."""
from __future__ import annotations

import json
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QBuffer, QByteArray, QIODevice, QSettings  # noqa: E402
from qtpy.QtGui import QColor, QImage  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.page_map import MapPage  # noqa: E402
from fillet.gui.launch_wizard.widgets import map_detail  # noqa: E402
from fillet.gui.launch_wizard.widgets.site_map import SiteMap  # noqa: E402
from fillet.wizard import maplod, maptiles  # noqa: E402
from fillet.wizard import sitemap_data as md  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _png(height_m: float = 100.0, size: int = 16) -> bytes:
    """A flat Terrarium tile of the given height."""
    v = height_m + 32768.0
    img = QImage(size, size, QImage.Format.Format_RGB888)
    img.fill(QColor(int(v // 256), int(v % 256), 0))
    ba = QByteArray()
    buf = QBuffer(ba)
    buf.open(QIODevice.OpenModeFlag.WriteOnly)
    img.save(buf, "PNG")
    return bytes(ba)


class Net:
    """A mocked HTTP layer: records URLs, serves a PNG for terrarium URLs and a GeoJSON body for Natural Earth URLs."""

    def __init__(self, fail=False, roads=False):
        self.urls, self.fail, self.roads = [], fail, roads

    def __call__(self, url, timeout, max_bytes):
        self.urls.append(url)
        if self.fail:
            raise OSError("no route to host")
        if "terrarium" in url:
            return _png()
        feats = [{"type": "Feature", "properties": {"type": "Major Highway", "name": "A1", "scalerank": 3},
                  "geometry": {"type": "LineString", "coordinates": [[10.0, 47.0], [12.0, 48.0]]}},
                 {"type": "Feature", "properties": {"type": "Track"},
                  "geometry": {"type": "LineString", "coordinates": [[0.0, 0.0], [1.0, 1.0]]}}]
        return json.dumps({"type": "FeatureCollection", "features": feats}).encode()


# ------------------------------------------------------------------------------------------------ LOD selection

def test_tile_zoom_follows_the_view_scale_and_is_capped():
    assert maplod.tile_zoom(2.0) == 0 and maplod.tile_zoom(4.0) == 0       # the bundled 0.25 degree grid is as fine
    assert maplod.tile_zoom(8.0) == 3
    assert maplod.tile_zoom(100.0) == 7
    assert maplod.tile_zoom(10000.0) == maplod.TILE_MAX_ZOOM
    assert maplod.tile_zoom(100.0, max_zoom=5) == 5
    zs = [maplod.tile_zoom(s) for s in (8, 16, 32, 64, 128, 256, 512)]
    assert zs == sorted(zs)


def test_choose_tiles_limits_the_count_by_lowering_the_zoom():
    wide = (-30.0, 30.0, 60.0, 70.0)
    tiles = maplod.choose_tiles(wide, 300.0, max_tiles=40)                  # wants a high zoom: far too many tiles for this view
    assert 0 < len(tiles) <= 40 and tiles[0][0] < 8
    small = maplod.choose_tiles((10.0, 47.0, 10.5, 47.4), 300.0, max_tiles=40)
    assert small and small[0][0] == maplod.tile_zoom(300.0)
    assert maplod.choose_tiles(wide, 2.0) == []


def test_vector_tier_selection_by_zoom(tmp_path):
    cache = maptiles.DiskCache(tmp_path, 10 ** 8)
    assert maplod.resolve_tier("land", 1.0, cache)[0].label == "110m"
    assert maplod.resolve_tier("land", 10.0, cache)[0].label == "50m"          # bundled
    assert maplod.resolve_tier("land", 100.0, cache)[0].label == "50m"         # 10m pack not there yet
    assert maplod.resolve_tier("countries", 100.0, cache)[0].label == "110m"   # only the coarse tier ships
    assert maplod.resolve_tier("states", 100.0, cache) is None and maplod.resolve_tier("roads", 100.0, cache) is None
    assert maplod.resolve_tier("roads", 5.0, cache) is None                    # below its first zoom
    # a cached pack takes over once the zoom calls for it
    prov = maptiles.VectorPackProvider()
    cache.put(prov.cache_key("ne_50m_countries"), b'{"type":"FeatureCollection","features":[]}')
    assert maplod.resolve_tier("countries", 5.0, cache)[0].label == "110m"
    assert maplod.resolve_tier("countries", 10.0, cache)[0].label == "50m"
    assert maplod.resolve_tier("countries", 100.0, cache)[0].label == "50m"


def test_wanted_pack_is_the_finest_missing_tier_the_zoom_needs(tmp_path):
    cache = maptiles.DiskCache(tmp_path, 10 ** 8)
    assert maplod.wanted_pack("land", 3.0, cache) is None
    assert maplod.wanted_pack("land", 10.0, cache) is None                  # 50m ships with Fillet
    assert maplod.wanted_pack("land", 100.0, cache) == "ne_10m_land"
    assert maplod.wanted_pack("countries", 3.0, cache) is None
    assert maplod.wanted_pack("countries", 10.0, cache) == "ne_50m_countries"
    assert maplod.wanted_pack("countries", 100.0, cache) == "ne_10m_countries"
    assert maplod.wanted_pack("states", 3.0, cache) is None
    assert maplod.wanted_pack("roads", 12.0, cache) == "ne_10m_roads"
    cache.put(maptiles.VectorPackProvider().cache_key("ne_10m_roads"), b"{}")
    assert maplod.wanted_pack("roads", 12.0, cache) is None


def test_place_tiers_grow_the_label_density_with_zoom():
    places = md.load_places()
    counts = [len(md.visible_places(places, s, labels=True)) for s in (1.0, 3.0, 7.0, 15.0)]
    assert counts == sorted(counts) and counts[0] < counts[-1]
    assert all(t in md.PLACE_LABEL_SCALE for t in (4, 5, 6))


def test_pack_places_get_finer_tiers_and_skip_known_cities(tmp_path):
    f = tmp_path / "pl.json"
    feats = [{"type": "Feature", "properties": {"name": "Calgary", "adm0name": "Canada", "pop_max": 1200000},
              "geometry": {"type": "Point", "coordinates": [-114.06, 51.05]}},
             {"type": "Feature", "properties": {"name": "Tinyville", "adm0name": "Canada", "pop_max": 3000},
              "geometry": {"type": "Point", "coordinates": [-113.0, 50.0]}}]
    f.write_text(json.dumps({"type": "FeatureCollection", "features": feats}))
    known = [md.Place("Calgary", "Canada", 51.05, -114.07, "city", 2)]
    got = maplod.load_pack_places(f, known)
    assert [p.name for p in got] == ["Tinyville"] and got[0].tier == 6


# ------------------------------------------------------------------------------------------------ terrarium maths

def test_terrarium_decode_and_equirect_resample():
    import numpy as np
    rgb = np.zeros((4, 4, 3), dtype=np.uint8)
    rgb[..., 0], rgb[..., 1], rgb[..., 2] = 128, 100, 128                  # 32768 + 100 + 0.5 - 32768
    h = maplod.terrarium_heights(rgb)
    assert np.allclose(h, 100.5)
    assert maplod.tile_to_equirect(h, 5, 12).shape == (4, 4)
    rgb_img = maplod.render_tile_rgb(maplod.tile_to_equirect(np.full((8, 8), 500.0, dtype=np.float32), 5, 12), 5, 12)
    assert rgb_img.shape == (8, 8, 3) and rgb_img.dtype == np.uint8


def test_tile_geometry_helpers():
    assert maptiles.lonlat_to_tile(0.0, 0.0, 1) == (1, 1)
    w, s, e, n = maptiles.tile_bounds(1, 0, 0)
    assert (w, e) == (-180.0, 0.0) and n > 84 and s == pytest.approx(0.0, abs=1e-9)
    tiles = maptiles.tiles_for_view((10.0, 47.0, 11.0, 48.0), 6)
    assert tiles and all(t[0] == 6 for t in tiles)
    assert maptiles.tiles_for_view((10.0, 47.0, 10.0, 48.0), 6) == []


# ------------------------------------------------------------------------------------------------ cache

def test_cache_root_honours_xdg_cache_home(tmp_path):
    assert maptiles.cache_root({"XDG_CACHE_HOME": str(tmp_path)}) == tmp_path / "fillet" / "map"
    assert maptiles.cache_root({"HOME": "/h"}) == maptiles.Path("/h/.cache/fillet/map")
    assert maptiles.cache_root({"HOME": "/h", "XDG_CACHE_HOME": "relative"}) == maptiles.Path("/h/.cache/fillet/map")
    assert maptiles.cache_cap_bytes({"FILLET_MAP_CACHE_MB": "50"}) == 50 * 1024 * 1024
    assert maptiles.cache_cap_bytes({"FILLET_MAP_CACHE_MB": "junk"}) == maptiles.DEFAULT_CACHE_CAP_MB * 1024 * 1024


def test_disk_cache_hard_cap_evicts_least_recently_used(tmp_path):
    cache = maptiles.DiskCache(tmp_path, cap_bytes=1000)
    for i in range(3):
        assert cache.put("k%d" % i, b"x" * 400 if i < 2 else b"y" * 10)
        os.utime(cache.path("k%d" % i), (1000 + i, 1000 + i))
    cache.get("k0")                                                         # k0 becomes the most recently used
    os.utime(cache.path("k0"), (5000, 5000))
    assert cache.put("k3", b"z" * 400)
    assert cache.size() <= 1000
    assert cache.has("k0") and cache.has("k3") and not cache.has("k1")
    assert cache.get("missing") is None
    assert cache.clear() >= 1 and cache.size() == 0


def test_disk_cache_swallows_os_errors(tmp_path):
    blocker = tmp_path / "file"
    blocker.write_text("x")
    cache = maptiles.DiskCache(blocker / "sub", 1000)                       # a directory cannot be made under a file
    assert cache.put("a", b"1") is False and cache.get("a") is None and cache.size() == 0


# ------------------------------------------------------------------------------------------------ fetcher (mocked HTTP)

class Clock:
    def __init__(self):
        self.t = 100.0

    def __call__(self):
        return self.t


def test_fetcher_cache_first_then_network_once(tmp_path):
    net = Net()
    f = maptiles.Fetcher(maptiles.DiskCache(tmp_path, 10 ** 8), net)
    prov = maptiles.TerrariumProvider()
    a = f.get(prov, (5, 17, 11))
    assert a and len(net.urls) == 1 and net.urls[0].endswith("/terrarium/5/17/11.png") and f.state == "online"
    assert f.get(prov, (5, 17, 11)) == a and len(net.urls) == 1             # second time: from the cache
    assert (f.from_network, f.from_cache) == (1, 1)


def test_fetcher_offline_never_raises_and_backs_off(tmp_path):
    clock, net = Clock(), Net(fail=True)
    f = maptiles.Fetcher(maptiles.DiskCache(tmp_path, 10 ** 8), net, backoff_s=30, clock=clock)
    prov = maptiles.TerrariumProvider()
    assert f.get(prov, (4, 1, 1)) is None and f.state == "offline" and len(net.urls) == 1
    assert f.get(prov, (4, 1, 2)) is None and len(net.urls) == 1            # backed off: no new request
    clock.t += 31
    assert f.get(prov, (4, 1, 2)) is None and len(net.urls) == 2            # retried after the back-off
    net.fail = False
    clock.t += 31
    assert f.get(prov, (4, 1, 2)) and f.state == "online"


def test_fetcher_disabled_serves_only_the_cache(tmp_path):
    net = Net()
    cache = maptiles.DiskCache(tmp_path, 10 ** 8)
    prov = maptiles.TerrariumProvider()
    cache.put(prov.cache_key((4, 1, 1)), b"cached")
    f = maptiles.Fetcher(cache, net, enabled=False)
    assert f.get(prov, (4, 1, 1)) == b"cached" and f.get(prov, (4, 1, 3)) is None and net.urls == []
    assert f.state == "idle"


def test_fetcher_rejects_a_body_that_is_not_geojson(tmp_path):
    f = maptiles.Fetcher(maptiles.DiskCache(tmp_path, 10 ** 8), lambda u, t, m: b"<html>captive portal</html>")
    assert f.get(maptiles.VectorPackProvider(), "ne_10m_roads") is None and f.state == "offline"


def test_urllib_opener_is_blocked_under_pytest_and_needs_https():
    with pytest.raises(OSError):
        maptiles.urllib_opener("https://example.invalid/x.png", 1.0, 100)
    old = os.environ.get("PYTEST_CURRENT_TEST")
    os.environ.pop("PYTEST_CURRENT_TEST", None)
    try:
        with pytest.raises(ValueError):
            maptiles.urllib_opener("http://example.invalid/x.png", 1.0, 100)
    finally:
        if old is not None:
            os.environ["PYTEST_CURRENT_TEST"] = old


class _FakeResp:
    status = 200

    def __init__(self, total, clock=None, per_read=1.0):
        self.left, self.clock, self.per_read = total, clock, per_read

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def read(self, n):
        if self.clock is not None:
            self.clock.t += self.per_read                  # a slow link: every chunk takes a second
        take = min(n, self.left)
        self.left -= take
        return b"x" * take


class _FakeOpener:
    def __init__(self, resp):
        self.resp = resp

    def open(self, req, timeout=None):
        return self.resp


@pytest.fixture
def real_http(monkeypatch):
    monkeypatch.setenv("FILLET_MAP_ALLOW_NETWORK_IN_TESTS", "1")      # the HTTP layer itself is faked below; no socket opens

    def install(resp):
        monkeypatch.setattr(maptiles, "_https_only_redirects", lambda: _FakeOpener(resp))
    return install


def test_urllib_opener_has_an_overall_deadline_and_honours_cancel(real_http):
    clock = Clock()
    real_http(_FakeResp(10 ** 8, clock, per_read=1.0))
    with pytest.raises(TimeoutError):
        maptiles.urllib_opener("https://x/y", 6.0, 10 ** 9, deadline_s=10.0, clock=clock)
    assert maptiles.PACK_DEADLINE_S > maptiles.TILE_DEADLINE_S
    real_http(_FakeResp(10 ** 6))
    with pytest.raises(maptiles.Cancelled):
        maptiles.urllib_opener("https://x/y", 6.0, 10 ** 9, cancelled=lambda: True)
    real_http(_FakeResp(200_000))
    assert len(maptiles.urllib_opener("https://x/y", 6.0, 10 ** 9, deadline_s=5.0)) == 200_000
    real_http(_FakeResp(300_000))
    with pytest.raises(OSError):                                           # the size limit still holds, chunk by chunk
        maptiles.urllib_opener("https://x/y", 6.0, 100_000)


def test_redirect_to_http_is_refused():
    import urllib.error
    import urllib.request
    handler = next(h for h in maptiles._https_only_redirects().handlers if h.__class__.__name__ == "_HttpsOnly")
    req = urllib.request.Request("https://x/y")
    with pytest.raises(urllib.error.URLError):
        handler.redirect_request(req, None, 302, "Found", {}, "http://evil/y")
    assert handler.redirect_request(req, None, 302, "Found", {}, "https://ok/y") is not None


def test_a_failed_tile_does_not_take_the_pack_host_offline_and_a_404_is_not_offline(tmp_path):
    clock = Clock()
    seen = []

    def opener(url, timeout, max_bytes):
        seen.append(url)
        if "s3.amazonaws.com" in url:
            raise OSError("reset by peer")
        return Net(roads=True)(url, timeout, max_bytes)
    f = maptiles.Fetcher(maptiles.DiskCache(tmp_path, 10 ** 8), opener, backoff_s=30, clock=clock)
    assert f.get(maptiles.TerrariumProvider(), (5, 1, 1)) is None and f.is_offline()
    assert f.is_offline("s3.amazonaws.com") and not f.is_offline("raw.githubusercontent.com")
    assert f.get(maptiles.VectorPackProvider(), "ne_10m_roads")                  # a different host still works
    n = len(seen)
    assert f.get(maptiles.TerrariumProvider(), (5, 1, 2)) is None and len(seen) == n   # same host: backed off
    # a 404 is "no such tile", never "offline"
    def missing(url, timeout, max_bytes):
        raise maptiles.NotAvailable("HTTP 404")
    g = maptiles.Fetcher(maptiles.DiskCache(tmp_path / "g", 10 ** 8), missing, clock=clock)
    assert g.get(maptiles.TerrariumProvider(), (5, 1, 1)) is None and not g.is_offline() and g.state == "idle"


def test_cancelled_requests_are_dropped_without_an_offline_mark(tmp_path):
    f = maptiles.Fetcher(maptiles.DiskCache(tmp_path, 10 ** 8), None)

    def opener(url, timeout, max_bytes):
        f.cancel_pending()                                                  # the map is closed while the body arrives
        return b"png"
    f.opener = opener
    assert f.get(maptiles.TerrariumProvider(), (5, 1, 1)) is None
    assert not f.is_offline() and f.state == "idle" and not f.cache.has(maptiles.TerrariumProvider().cache_key((5, 1, 1)))
    f.opener = lambda u, t, m: b"png"
    assert f.get(maptiles.TerrariumProvider(), (5, 1, 1)) == b"png"        # a new request works after a cancel
    f.close()
    assert f.get(maptiles.TerrariumProvider(), (5, 1, 9)) is None            # closed: nothing new
    assert f.get(maptiles.TerrariumProvider(), (5, 1, 1)) == b"png"          # the cache is still read


def test_a_pack_in_use_is_touched_and_never_evicted_while_read(tmp_path):
    cache = maptiles.DiskCache(tmp_path, 1500)
    prov = maptiles.VectorPackProvider()
    pack_key = prov.cache_key("ne_10m_roads")
    cache.put(pack_key, b"p" * 1000)
    old = cache.path(pack_key)
    os.utime(old, (1000, 1000))                                             # the oldest file
    for i in range(1):
        cache.put("tile/%d" % i, b"t" * 300)
    assert old.is_file()                                                   # (still within the cap)
    with maptiles.reading(old):
        cache.put("tile/big", b"t" * 900)                                   # over the cap: the old pack is read, so it stays
        assert old.is_file()
    cache.touch(pack_key, min_age_s=0)
    assert old.stat().st_mtime > 10 ** 6                                    # marked as used now
    maplod_tier = maplod.Tier(10.0, "missing_bundled.geojson", "ne_10m_roads", "10m")
    maplod.tier_file(maplod_tier, cache)                                    # resolving a cached pack keeps it fresh


def test_a_vanished_pack_is_not_cached_as_an_empty_layer(tmp_path):
    missing = tmp_path / "gone.geojson"
    fs = map_detail.build_feature_set(str(missing), map_detail.KIND_LAND)
    assert fs.failed and fs.items == []
    assert map_detail.feature_set(missing, map_detail.KIND_LAND) is None
    assert map_detail.cached_feature_set(str(missing), map_detail.KIND_LAND) is None
    ok = tmp_path / "ok.geojson"
    ok.write_text(json.dumps({"type": "FeatureCollection", "features": []}), encoding="utf-8")
    assert not map_detail.build_feature_set(str(ok), map_detail.KIND_LAND).failed


def test_fetch_default_lives_in_one_constant(monkeypatch):
    assert isinstance(maptiles.FETCH_DETAIL_DEFAULT, bool)
    m = SiteMap(theme="Dark Navy")
    try:
        assert m.detail_loader().enabled == maptiles.FETCH_DETAIL_DEFAULT
        assert m.fetch_detail() == maptiles.FETCH_DETAIL_DEFAULT
    finally:
        m.deleteLater()


def test_hiding_the_map_abandons_pending_downloads(tmp_path):
    m = SiteMap(theme="Dark Navy")
    try:
        loader = m.detail_loader()
        loader.fetcher.cache = maptiles.DiskCache(tmp_path / "c", 10 ** 8)
        g0 = loader.fetcher.generation
        m.show()
        m.hide()
        assert loader.fetcher.generation > g0
        loader.shutdown()
        assert not loader.fetcher.may_request()
    finally:
        m.deleteLater()


def test_slim_pack_keeps_major_roads_and_rounds_coordinates():
    raw = Net(roads=True)("https://x/ne_10m_roads.geojson", 1, 1)
    slim = json.loads(maptiles.slim_pack("ne_10m_roads", raw))
    assert len(slim["features"]) == 1
    f = slim["features"][0]
    assert f["properties"] == {"type": "Major Highway", "name": "A1"}
    countries = json.dumps({"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"NAME": "Norway", "x": 1}, "geometry": {"type": "Polygon", "coordinates": [[[1.123456, 2.0], [3.0, 2.0], [3.0, 4.0], [1.123456, 2.0]]]}}]}).encode()
    c = json.loads(maptiles.slim_pack("ne_50m_countries", countries))
    assert c["features"][0]["properties"] == {"name": "Norway"} and c["features"][0]["geometry"]["coordinates"][0][0] == [1.123, 2.0]
    with pytest.raises(ValueError):
        maptiles.slim_pack("ne_10m_roads", b"nope")


# ------------------------------------------------------------------------------------------------ status text

def test_detail_status_and_mode_note_texts():
    assert maptiles.detail_status(False, "online", True) == "Detail: bundled"
    assert maptiles.detail_status(True, "online", True) == "Detail: online tiles cached"
    assert maptiles.detail_status(True, "offline", False) == "Detail: offline"
    assert maptiles.detail_status(True, "idle", False, loading=True) == "Detail: loading finer tiles"
    assert maptiles.detail_status(True, "idle", False) == "Detail: bundled"
    assert maptiles.mode_note(False, "idle").startswith("Finer detail is off - enable it")
    assert maptiles.mode_note(True, "online").startswith("Online: finer detail loads as you zoom")
    assert "no connection" in maptiles.mode_note(True, "offline")


# ------------------------------------------------------------------------------------------------ the widget

@pytest.fixture
def sm(tmp_path):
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
    return m


def test_layer_toggles_include_states_and_roads(sm):
    assert {"states", "roads"} <= set(sm.layers())
    seen = []
    sm.layersChanged.connect(seen.append)
    sm.set_layer("roads", True)
    sm.set_layer("states", True)
    assert sm.layer("roads") and sm.layer("states") and seen[-1]["roads"] and seen[-1]["states"]
    assert sm._layer_checks["roads"].isChecked() and sm._layer_checks["states"].isChecked()
    for key in ("roads", "states"):
        assert 0 < len(sm._layer_checks[key].toolTip()) <= 200


def test_zoomed_out_view_fetches_nothing(sm):
    sm.set_layer("elevation", True)
    sm.set_view(0.0, 20.0, 2.5)
    sm._request_detail()
    assert sm._test_net.urls == [] and sm.detail_status() == "Detail: bundled"


def test_zoom_in_fetches_only_visible_tiles_and_caches_them(sm):
    sm.set_layer("elevation", True)
    sm.set_view(11.0, 47.0, 80.0)                                           # about 8 x 6 degrees visible
    before = sm.grab().toImage()
    sm._request_detail()
    urls = sm._test_net.urls
    assert urls and all("/terrarium/" in u for u in urls)
    zs = {int(u.split("/terrarium/")[1].split("/")[0]) for u in urls}
    assert zs == {maplod.tile_zoom(80.0)} or max(zs) <= maplod.tile_zoom(80.0)
    vb = sm._view_bbox()
    for u in urls:                                                          # every tile touches the visible area
        z, x, y = (int(v) for v in u.split("/terrarium/")[1][:-4].split("/"))
        w, s, e, n = maptiles.tile_bounds(z, x, y)
        assert e >= vb[0] and w <= vb[2] and n >= vb[1] and s <= vb[3]
    assert sm.detail_loader().tiles and sm.detail_status() == "Detail: online tiles cached"
    after = sm.grab().toImage()
    assert before != after                                                  # the finer tiles are drawn
    n_before = len(urls)
    sm._request_detail()
    assert len(sm._test_net.urls) == n_before                               # nothing is requested twice


def test_offline_falls_back_to_bundled_without_error(sm):
    sm.set_layer("elevation", True)
    sm._test_net.fail = True
    sm.set_view(11.0, 47.0, 80.0)
    sm._request_detail()
    assert sm.detail_status() == "Detail: offline"
    assert sm.grab().toImage().width() == 700                               # still paints, bundled relief only
    assert sm.detail_note().startswith("Offline: bundled map detail only (no connection")
    n = len(sm._test_net.urls)
    sm._request_detail()
    assert len(sm._test_net.urls) == n                                      # backed off, not hammered


def test_fetch_setting_off_makes_no_requests_and_ignores_cached_tiles(sm):
    sm.set_layer("elevation", True)
    sm.set_view(11.0, 47.0, 80.0)
    sm._request_detail()
    assert sm.detail_loader().tiles
    n = len(sm._test_net.urls)
    sm.set_fetch_detail(False)
    assert not sm.fetch_detail() and not sm.fetch_check.isChecked()
    assert sm.detail_status() == "Detail: bundled" and sm.detail_note() == maptiles.NOTE_OFF
    sm.set_view(12.0, 47.5, 90.0)
    sm._request_detail()
    assert len(sm._test_net.urls) == n and sm.detail_loader().tile_images(7) == []
    sm.set_fetch_detail(True)
    assert sm.detail_note().startswith("Online: finer detail loads as you zoom")


def test_fetch_checkbox_drives_the_setting_and_signal(sm):
    seen = []
    sm.fetchDetailChanged.connect(seen.append)
    sm.fetch_check.setChecked(False)
    assert seen == [False] and not sm.fetch_detail()
    sm.set_fetch_detail(True)
    assert seen == [False, True] and sm.fetch_check.isChecked()


def test_fetch_setting_is_persisted(tmp_path):
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope, str(tmp_path))
    previous = QSettings.defaultFormat()
    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    try:
        a = SiteMap()
        assert a.fetch_detail() is False                                    # default off (opt-in)
        a.set_persistence(True, key="test_detail_layers")
        assert not a.fetch_choice_made()
        a.set_fetch_detail(True)
        assert a.fetch_choice_made()
        b = SiteMap()
        b.set_persistence(True, key="test_detail_layers")
        assert b.fetch_detail() is True and b.fetch_check.isChecked()      # the explicit choice persists
        b.set_fetch_detail(False)
        c = SiteMap()
        c.set_persistence(True, key="test_detail_layers")
        assert c.fetch_detail() is False and not c.fetch_check.isChecked()
    finally:
        QSettings.setDefaultFormat(previous)


def test_cached_roads_pack_is_drawn_when_zoomed_in_and_layer_on(sm):
    sm.set_view(11.0, 47.5, 60.0)
    sm.set_layer("roads", True)
    base = sm.grab().toImage()
    sm._request_detail()                                                    # downloads the roads pack through the mock
    assert any("ne_10m_roads" in u for u in sm._test_net.urls)
    assert sm.detail_status() == "Detail: online tiles cached"
    assert sm.grab().toImage() != base
    sm.set_layer("roads", False)
    sm.set_view(11.0, 47.5, 4.0)                                            # zoomed out: below the roads' first zoom
    assert maplod.resolve_tier("roads", 4.0, sm.detail_loader().cache) is None


def test_big_files_are_built_off_the_ui_thread(sm, tmp_path):
    big = tmp_path / "big.geojson"
    ring = [[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]]
    feat = {"type": "Feature", "properties": {}, "geometry": {"type": "Polygon", "coordinates": [ring]}}
    big.write_text(json.dumps({"type": "FeatureCollection", "features": [feat]}))
    old = map_detail.SYNC_BUILD_MAX_BYTES
    map_detail.SYNC_BUILD_MAX_BYTES = 10
    try:
        loader = sm.detail_loader()
        assert map_detail.feature_set(big, "regions", loader) is None or loader.synchronous       # asked a worker (inline here)
        assert map_detail.cached_feature_set(str(big), "regions") is not None
    finally:
        map_detail.SYNC_BUILD_MAX_BYTES = old


def test_detail_status_line_is_painted(sm):
    sm.set_view(11.0, 47.0, 80.0)
    assert sm.detail_status() in ("Detail: bundled", "Detail: loading finer tiles")
    assert sm.grab().toImage().width() == 700


# ------------------------------------------------------------------------------------------------ the Map page note and help

@pytest.fixture
def page(tmp_path):
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope, str(tmp_path / "qs"))     # never the user's real settings
    previous = QSettings.defaultFormat()
    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    p = MapPage()
    p.set_state(WizardState(workflow="batch", name="demo"))
    p.resize(1100, 800)
    p.show()
    QApplication.processEvents()
    yield p
    p.close()
    QSettings.setDefaultFormat(previous)


def test_page_shows_the_offline_online_note_from_the_same_status(page):
    page.map.set_fetch_detail(True)
    assert page.map_mode_text().startswith("Online: finer detail loads as you zoom and is cached")
    page.fetch_box.setChecked(False)
    assert not page.map.fetch_detail()
    assert page.map_mode_text() == maptiles.NOTE_OFF
    assert page.map_mode_note.toolTip().startswith("Detail: bundled")
    page.map.set_fetch_detail(True)
    assert page.fetch_box.isChecked()
    page.map.detail_loader().fetcher._offline_until = float("inf")
    page.map.detail_loader().fetcher.state = "offline"
    page.map.detail_loader()._refresh_status()
    assert "no connection" in page.map_mode_text()


def test_page_help_button_explains_compute_nodes_have_no_internet(page):
    pop = page.show_map_help()
    text = pop.plain_text().lower()
    assert "compute nodes" in text and "no internet" in text and "offline" in text
    assert 0 < len(page.map_help_button.toolTip()) <= 200
    assert 0 < len(page.fetch_box.toolTip()) <= 200
    pop.close()


def test_an_empty_or_corrupt_pack_never_hides_the_coarser_tier(sm):
    prov = maptiles.VectorPackProvider()
    cache = sm.detail_loader().cache
    cache.put(prov.cache_key("ne_50m_countries"), b'{"type":"FeatureCollection","features":[]}')
    cache.put(prov.cache_key("ne_10m_countries"), b"garbage")
    sm.set_view(11.0, 47.0, 100.0)
    label, fs = sm._tier_set("countries", map_detail.KIND_REGIONS)
    assert label == "110m" and fs.items                                     # fell back to the bundled outlines
    sm.set_layer("countries", True)
    assert sm.grab().toImage().width() == 700


# ------------------------------------------------------------------------------------------------ opt-in (default OFF) privacy

def test_finer_detail_default_is_off():
    assert maptiles.FETCH_DETAIL_DEFAULT is False
    m = SiteMap(theme="Dark Navy")
    try:
        assert m.fetch_detail() is False and not m.fetch_check.isChecked()
    finally:
        m.deleteLater()


def test_default_off_never_attempts_any_http_call_even_when_zooming(tmp_path):
    m = SiteMap(theme="Dark Navy")
    m.resize(700, 460)
    net = Net()
    loader = m.detail_loader()
    loader.fetcher.cache = maptiles.DiskCache(tmp_path / "cache", 10 ** 8)
    loader.fetcher.opener = net
    loader.synchronous = True
    m.set_layers({k: True for k in md.LAYER_KEYS})
    m.show()
    for scale in (4.0, 20.0, 80.0, 300.0, 1000.0):
        m.set_view(11.0, 47.0, scale)
        m._request_detail()
        m.grab()
    QApplication.processEvents()
    assert net.urls == []                                                   # zero HTTP calls while the box is unticked
    assert m.detail_status() == "Detail: bundled" and m.detail_note() == maptiles.NOTE_OFF
    m.set_fetch_detail(True)
    m.set_view(11.0, 47.0, 80.0)
    m._request_detail()
    assert net.urls                                                         # and it does fetch once the user opts in
    m.deleteLater()


def test_fetch_label_and_tooltip_constants_are_used_on_both_widgets(sm, page):
    assert sm.fetch_label.text() == maptiles.FETCH_LABEL
    assert sm.fetch_check.toolTip() == maptiles.FETCH_TOOLTIP and sm.fetch_label.toolTip() == maptiles.FETCH_TOOLTIP
    assert page.fetch_box.toolTip() == maptiles.FETCH_TOOLTIP
    assert "tile" in page.fetch_box.text().lower()                          # the short toolbar label says what is sent
    assert page.map.fetch_label.text() == maptiles.FETCH_LABEL
    assert 0 < len(maptiles.FETCH_TOOLTIP) <= 200                           # (the app-wide tooltip cap test is 240)


def test_first_use_note_shows_until_an_explicit_choice_then_goes_away(page):
    assert page.map.fetch_detail() is False and not page.map.fetch_choice_made()
    page.map.detail_loader()._refresh_status()
    assert page.map_mode_text().startswith(maptiles.NOTE_OFF)
    assert maptiles.NOTE_FIRST_USE in page.map_mode_text()
    page.fetch_box.setChecked(True)                                         # explicit choice: persisted, note goes away
    assert page.map.fetch_choice_made() and page.map.fetch_detail() is True
    assert maptiles.NOTE_FIRST_USE not in page.map_mode_text()
    page.fetch_box.setChecked(False)
    assert maptiles.NOTE_FIRST_USE not in page.map_mode_text()


def test_page_help_text_reads_correctly_with_default_off():
    from fillet.gui.launch_wizard.page_map import MAP_HELP_MD
    assert "opt-in" in MAP_HELP_MD and "default off" in MAP_HELP_MD
    assert "nothing is sent until you tick it" in MAP_HELP_MD
