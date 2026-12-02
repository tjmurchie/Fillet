"""Offscreen tests of the site map's toggleable layers."""
from __future__ import annotations

import os
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QPointF, QSettings, Qt, qInstallMessageHandler  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.widgets import site_map as sm  # noqa: E402
from fillet.gui.launch_wizard.widgets.site_map import SiteMap  # noqa: E402
from fillet.wizard import sitemap_data as md  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture
def qt_messages():
    seen = []
    previous = qInstallMessageHandler(lambda mode, ctx, msg: seen.append(msg))
    yield seen
    qInstallMessageHandler(previous)


def _map(layers=None, view=(10.0, 48.0, 14.0), theme="Dark Navy"):
    m = SiteMap(theme=theme)
    m.resize(800, 500)
    m.set_view(*view)
    m.set_layers({k: False for k in md.LAYER_KEYS})
    m.set_layers(layers or {})
    m.show()
    return m


def _pix(m):
    return m.grab().toImage()


def _same(a, b) -> bool:
    return a == b


def test_defaults_land_and_countries_on():
    m = SiteMap()
    assert m.layers() == {"land": True, "countries": True, "states": False, "ecoregions": False, "elevation": False, "roads": False, "places": False}
    assert m.layer("countries") is True


def test_set_layer_api_and_signal():
    m = SiteMap()
    seen = []
    m.layersChanged.connect(seen.append)
    m.set_layer("places", True)
    assert m.layers()["places"] is True and seen[-1]["places"] is True
    m.set_layer("places", True)                                  # no change, no signal
    assert len(seen) == 1
    with pytest.raises(ValueError):
        m.set_layer("rivers", True)
    with pytest.raises(ValueError):
        m.layer("rivers")
    snapshot = m.layers()
    snapshot["land"] = False                                     # the returned dict is a copy
    assert m.layers()["land"] is True


def test_checkboxes_follow_api_and_drive_it():
    m = SiteMap()
    box = m.findChild(type(m._layer_checks["places"]), "mapLayer_places")
    assert box is m._layer_checks["places"] and not box.isChecked()
    m.set_layer("places", True)
    assert box.isChecked()
    box.setChecked(False)                                        # a user click
    assert m.layers()["places"] is False
    for key, check in m._layer_checks.items():
        assert check.toolTip()
        assert check.accessibleName()
    assert "30 degrees N" in m._layer_checks["ecoregions"].toolTip()


def test_layers_panel_toggles_with_button():
    m = _map()
    assert not m.layers_panel_visible() and m._layer_panel.isHidden()
    m._layer_button.click()
    assert m.layers_panel_visible() and not m._layer_panel.isHidden()
    panel = m._layer_panel.geometry()
    assert panel.right() <= m.width() and panel.left() >= 0
    assert not panel.intersects(m._buttons[0].geometry())        # clear of the zoom buttons
    m._layer_button.click()
    assert m._layer_panel.isHidden()


@pytest.mark.parametrize("layer", ["countries", "ecoregions", "elevation", "places"])
def test_each_layer_changes_the_picture(layer):
    base = _pix(_map({"land": True}))
    with_layer = _pix(_map({"land": True, layer: True}))
    assert base != with_layer


def test_places_labels_need_zoom():
    far = _map({"places": True}, view=(10.0, 48.0, 1.5))
    near = _map({"places": True}, view=(10.0, 48.0, 16.0))
    assert md.visible_places(md.load_places(), far.view_scale(), labels=True) == []
    assert len(md.visible_places(md.load_places(), near.view_scale(), labels=True)) > 100
    assert _pix(far) != _pix(_map({}, view=(10.0, 48.0, 1.5)))   # dots only, but present


def test_hover_names_follow_layers():
    m = _map({"countries": True, "ecoregions": True}, view=(10.0, 51.0, 14.0))
    centre = QPointF(m.width() / 2.0, m.height() / 2.0)
    lines = m.hover_text(centre).split("\n")
    assert lines[0] == "Germany"
    assert len(lines) == 2 and "(" in lines[1]                   # ecoregion with its biome
    m.set_layer("ecoregions", False)
    assert m.hover_text(centre) == "Germany"
    m.set_layer("countries", False)
    assert m.hover_text(centre) == ""


def test_hover_city_name():
    m = _map({"places": True}, view=(2.35, 48.85, 14.0))
    centre = QPointF(m.width() / 2.0, m.height() / 2.0)
    assert m.hover_text(centre).startswith("Paris, France")


def test_hover_readout_paints_names():
    m = _map({"countries": True}, view=(10.0, 51.0, 14.0))
    before = _pix(m)
    m.mouseMoveEvent(_move_event(m, QPointF(m.width() / 2.0, m.height() / 2.0)))
    assert m._hover_text == "Germany"
    assert _pix(m) != before


def _move_event(widget, pos):
    from qtpy.QtGui import QMouseEvent
    return QMouseEvent(QMouseEvent.Type.MouseMove, pos, pos, Qt.MouseButton.NoButton, Qt.MouseButton.NoButton,
                       Qt.KeyboardModifier.NoModifier)


def test_elevation_image_is_cached_and_replaces_land_fill():
    m = _map({"elevation": True})
    a = sm._elevation_image()
    assert a is not None and a.width() == 1441 and a.height() == 721
    assert sm._elevation_image() is a
    assert _pix(m) != _pix(_map({}))


def test_existing_features_still_work_with_all_layers_on():
    m = _map({k: True for k in md.LAYER_KEYS})
    m.set_bbox((8.0, 46.0, 12.0, 50.0))
    m.set_point(48.0, 10.0)
    m.set_radius_km(50)
    assert m.bbox() == (8.0, 46.0, 12.0, 50.0)
    m.zoom_in()
    m.set_mode(sm.MODE_BBOX)
    assert not _pix(m).isNull()


@pytest.mark.parametrize("theme", ["Dark Navy", "Light Classic"])
def test_all_layers_render_without_qt_warnings(theme, qt_messages):
    m = _map({k: True for k in md.LAYER_KEYS}, theme=theme)
    m.show_layers_panel(True)
    for view in ((0.0, 20.0, 2.0), (10.0, 48.0, 12.0), (170.0, -20.0, 6.0)):     # the last crosses the dateline
        m.set_view(*view)
        assert not _pix(m).isNull()
    assert qt_messages == []


def test_painting_stays_fast_with_every_layer_on():
    m = _map({k: True for k in md.LAYER_KEYS}, view=(0.0, 20.0, 2.5))
    _pix(m)                                                      # warm the caches
    start = time.perf_counter()
    for _ in range(5):
        _pix(m)
    assert (time.perf_counter() - start) / 5 < 1.0


def test_persistence_round_trip(tmp_path):
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope, str(tmp_path))
    previous = QSettings.defaultFormat()
    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    try:
        a = SiteMap()
        a.set_persistence(True, key="test_map_layers")
        a.set_layer("places", True)
        a.set_layer("countries", False)
        b = SiteMap()
        b.set_persistence(True, key="test_map_layers")
        assert b.layer("places") is True and b.layer("countries") is False
        c = SiteMap()                                                # persistence is opt-in
        assert c.layer("places") is False
    finally:
        QSettings.setDefaultFormat(previous)
