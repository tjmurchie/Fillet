"""W204: the Map step overlays - legend with settable colours, dynamic scale bar, north arrow and the never-elided,
word-wrapped search-area note. Offscreen; QSettings isolated in a temporary directory; no network."""
from __future__ import annotations

import math
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QPointF, QSettings, Qt  # noqa: E402
from qtpy.QtGui import QColor, QMouseEvent  # noqa: E402
from qtpy.QtWidgets import QApplication, QLabel  # noqa: E402

from fillet.gui.launch_wizard.page_map import MapPage  # noqa: E402
from fillet.gui.launch_wizard.widgets import map_overlay as mo  # noqa: E402
from fillet.gui.launch_wizard.widgets.sample_table import SheetModel  # noqa: E402
from fillet.gui.launch_wizard.widgets.site_map import SiteMap  # noqa: E402
from fillet.wizard import regionshapes as rs  # noqa: E402
from fillet.wizard.emit import Sheet  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

DARK, LIGHT = "Dark Navy", "Light Classic"


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _isolated_settings(tmp_path):
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope, str(tmp_path / "qs"))
    previous = QSettings.defaultFormat()
    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    QSettings("TackleBox", "Fillet").clear()
    yield
    QSettings.setDefaultFormat(previous)


def _map(theme=DARK, w=760, h=480):
    m = SiteMap(theme=theme)
    m.resize(w, h)
    m.show()
    QApplication.processEvents()
    return m


def _click(m, pos, button=Qt.MouseButton.LeftButton):
    p = QPointF(pos)
    m.mousePressEvent(QMouseEvent(QMouseEvent.Type.MouseButtonPress, p, QPointF(m.mapToGlobal(p.toPoint())), button, button,
                                  Qt.KeyboardModifier.NoModifier))
    m.mouseReleaseEvent(QMouseEvent(QMouseEvent.Type.MouseButtonRelease, p, QPointF(m.mapToGlobal(p.toPoint())), button,
                                    Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier))


# ------------------------------------------------------------------------------------------------ scale bar

def test_ground_distance_per_pixel_follows_latitude_and_zoom():
    eq = mo.km_per_pixel(0.0, 10.0)
    assert eq == pytest.approx(11.1195)
    assert mo.km_per_pixel(60.0, 10.0) == pytest.approx(eq * 0.5, rel=1e-3)
    assert mo.km_per_pixel(0.0, 20.0) == pytest.approx(eq / 2)
    assert mo.km_per_pixel(90.0, 10.0) > 0                              # never zero at the pole


@pytest.mark.parametrize("lat", [0.0, 30.0, 56.5, 75.0])
@pytest.mark.parametrize("miles", [False, True])
def test_scale_bar_is_a_nice_length_of_sensible_width_at_every_zoom(lat, miles):
    scale = 0.8
    while scale <= 900.0:
        value, unit, px = mo.nice_scale(mo.km_per_pixel(lat, scale), miles)
        mantissa = value / 10 ** math.floor(math.log10(value))
        assert round(mantissa, 6) in (1.0, 2.0, 5.0), (scale, value, unit)
        assert 60 <= px <= 210, (lat, scale, value, unit, px)
        assert unit in (("mi", "ft") if miles else ("km", "m"))
        scale *= 1.07


def test_scale_label_uses_metres_under_a_kilometre_and_km_above():
    assert mo.format_scale(500, "m") == "500 m" and mo.format_scale(50, "km") == "50 km"
    assert mo.format_scale(5000, "km") == "5,000 km"
    m = _map()
    assert mo.nice_scale(0.002)[1] == "m" and mo.nice_scale(0.002, True)[1] == "ft"       # beyond the map's deepest zoom
    m.set_view(0.0, 0.0, 900.0)                                         # about 0.12 km per pixel
    assert m.scale_bar()[1] == "km" and m.scale_bar_text() == "10 km"
    m.set_view(0.0, 0.0, 3.0)
    assert m.scale_bar()[1] == "km"
    m.close()


def test_scale_bar_updates_with_zoom_and_latitude():
    m = _map()
    m.set_view(10.0, 0.0, 10.0)
    near = m.km_per_pixel()
    m.zoom_in()
    assert m.km_per_pixel() < near
    t_eq = (m.scale_bar_text(), m.scale_bar()[2])
    m.set_view(10.0, 70.0, m.view_scale())
    assert m.km_per_pixel() == pytest.approx(mo.km_per_pixel(70.0, m.view_scale()))
    assert m.km_per_pixel() < mo.km_per_pixel(0.0, m.view_scale())
    m.close()


def test_scale_units_toggle_persists_and_click_on_the_bar_switches_them():
    m = _map()
    assert m.scale_units() == "km"
    r = m.overlay_rects()["scale"]
    assert m.overlay_hit(r.center()) == "scale"
    _click(m, r.center())
    assert m.scale_units() == "mi" and m.scale_bar()[1] in ("mi", "ft")
    assert _map().scale_units() == "mi"                                 # a new map reads the saved choice
    m.set_scale_units("km")
    assert m.scale_units() == "km"
    m.close()


# ------------------------------------------------------------------------------------------------ search-area note

def _view(m, box=(-127.4, 56.4, -126.8, 56.8), scale=120.0, mode="region"):
    m.set_region(rs.make_region("rectangle", box))
    m.set_mode(mode)
    m.set_view((box[0] + box[2]) / 2, (box[1] + box[3]) / 2, scale)
    QApplication.processEvents()


@pytest.mark.parametrize("theme", [DARK, LIGHT])
@pytest.mark.parametrize("box,scale", [((-127.4, 56.4, -126.8, 56.8), 120.0), ((-127.01, 56.49, -126.99, 56.51), 100.0),
                                       ((-140.0, 40.0, -100.0, 65.0), 11.0), ((-170.0, -50.0, 170.0, 70.0), 2.0)])
def test_region_label_is_never_elided_and_stays_inside_the_view(theme, box, scale):
    m = _map(theme)
    _view(m, box, scale)
    rect = m.region_label_rect()
    assert rect is not None
    lines = m.region_label_lines(int(rect.width()))
    assert " ".join(lines) == rs.REGION_LABEL                           # every word, in order
    assert not any("..." in ln or "…" in ln for ln in lines)
    assert rect.width() >= mo.LABEL_MIN_WIDTH - 1
    assert 0 <= rect.left() and rect.right() <= m.width() and 0 <= rect.top() and rect.bottom() <= m.height()
    for r in m.reserved_rects():
        assert not rect.intersects(r), (rect, r)
    assert m.grab().toImage() != _blank_like(m)
    m.close()


def _blank_like(m):
    m.set_region(None)
    img = m.grab().toImage()
    return img


def test_region_label_wraps_to_several_lines_for_a_small_region_and_sits_beside_or_above():
    m = _map()
    _view(m, (-127.01, 56.49, -126.99, 56.51), 100.0)
    rect = m.region_label_rect()
    assert len(m.region_label_lines(int(rect.width()))) >= 2 and rect.width() == pytest.approx(mo.LABEL_MIN_WIDTH, abs=1)
    full = m._region_pixel_rect()
    assert not rect.intersects(full.adjusted(1, 1, -1, -1))              # tiny region: the plate is outside it
    m.close()


def test_region_label_inside_a_roomy_region_and_reflows_on_resize_and_zoom():
    m = _map()
    _view(m, (-140.0, 40.0, -100.0, 65.0), 11.0)
    full = m._region_pixel_rect()
    r1 = m.region_label_rect()
    assert full.contains(r1)
    m.resize(1100, 700)
    QApplication.processEvents()
    _view(m, (-140.0, 40.0, -100.0, 65.0), 11.0)
    r2 = m.region_label_rect()
    assert 0 <= r2.left() and r2.right() <= m.width() and r2.bottom() <= m.height()
    m.zoom_by(8.0)                                                      # deep inside a big region: still on screen
    r3 = m.region_label_rect()
    assert r3 is not None and 0 <= r3.left() and r3.right() <= m.width()
    m.close()


def test_region_label_is_none_when_the_region_is_off_screen():
    m = _map()
    _view(m, (-127.4, 56.4, -126.8, 56.8), 200.0)
    m.set_view(100.0, -30.0, 200.0)
    assert m.region_label_rect() is None
    m.close()


def test_region_tab_title_wraps_instead_of_eliding():
    cols = ["library_id", "sample_id", "platform", "r1_path", "latitude", "longitude", "age_BP"]
    rows = [["L1", "S1", "NovaSeqX", "/x/a_R1.fastq.gz", "56.5", "-127.0", "9000"]]
    page = MapPage()
    page.set_model(SheetModel(Sheet(columns=cols, rows=rows, edited=False, source=None)))
    page.set_state(WizardState(workflow="batch", name="demo"))
    page.resize(1200, 800)
    page.show()
    QApplication.processEvents()
    lab = next(label for label in page.findChildren(QLabel) if label.text() == rs.REGION_LABEL)
    assert lab.wordWrap()
    page.close()


# ------------------------------------------------------------------------------------------------ legend colours

def _dist(a: QColor, b: QColor) -> float:
    return math.sqrt((a.red() - b.red()) ** 2 + (a.green() - b.green()) ** 2 + (a.blue() - b.blue()) ** 2)


@pytest.mark.parametrize("theme", [DARK, LIGHT])
def test_default_legend_colours_are_distinct_from_each_other_and_from_the_basemap(theme):
    m = _map(theme)
    c = m._colours()
    cols = {k: m.overlay_colour(k) for k in mo.LEGEND_KEYS}
    keys = list(cols)
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            assert _dist(cols[a], cols[b]) > 100, (a, b)
        for base in ("ocean", "land", "coast", "grid"):
            assert _dist(cols[a], c[base]) > 90, (a, base)
    assert c["region"] == cols["region"] and c["site"] == cols["site"] and c["selected"] == cols["selected"]
    m.close()


def test_set_colour_is_live_persistent_and_reset_restores_defaults():
    m = _map()
    seen = []
    m.overlayColoursChanged.connect(lambda: seen.append(1))
    default = m.overlay_colour("site")
    assert m.set_overlay_colour("site", QColor("#00ff00"))
    assert m.overlay_colour("site").name() == "#00ff00" and m._colours()["site"].name() == "#00ff00" and seen
    assert m.overlay_colour_is_custom("site") and not m.overlay_colour_is_custom("region")
    assert _map(LIGHT).overlay_colour("site").name() == "#00ff00"        # saved: a new map (any theme) reads it
    assert not m.set_overlay_colour("site", QColor())                    # invalid: ignored
    with pytest.raises(ValueError):
        m.set_overlay_colour("nope", QColor("#fff"))
    m.reset_overlay_colours()
    assert m.overlay_colour("site") == default and not m.overlay_colour_is_custom("site")
    assert _map().overlay_colour("site") == default
    m.close()


def test_clicking_a_swatch_opens_the_colour_dialog_and_applies_the_choice(monkeypatch):
    m = _map()
    calls = []

    def fake(initial, parent, title):
        calls.append((initial.name(), title))
        return QColor("#12ab34")

    monkeypatch.setattr(mo.QColorDialog, "getColor", staticmethod(fake))
    g = m._legend_geometry()
    pos = g["swatch"]["region"].center()
    assert m.overlay_hit(pos) == "legend-swatch:region"
    _click(m, pos)
    assert calls and "search area" in calls[0][1] and m.overlay_colour("region").name() == "#12ab34"
    monkeypatch.setattr(mo.QColorDialog, "getColor", staticmethod(lambda *a: QColor()))       # cancelled
    _click(m, g["swatch"]["site"].center())
    assert not m.overlay_colour_is_custom("site")
    m.close()


def test_reset_row_and_collapse_header_work_by_click(monkeypatch):
    m = _map()
    m.set_overlay_colour("selected", QColor("#00ffff"))
    g = m._legend_geometry()
    _click(m, g["reset"].center())
    assert not m.overlay_colour_is_custom("selected")
    assert m.legend_open()
    full_h = m._legend_geometry()["plate"].height()
    _click(m, m._legend_geometry()["header"].center())
    assert not m.legend_open() and m._legend_geometry()["plate"].height() < full_h
    assert m._legend_geometry()["swatch"] == {}
    _click(m, m._legend_geometry()["header"].center())
    assert m.legend_open()
    m.close()


def test_colours_are_used_for_the_region_the_dots_and_the_selection():
    m = _map()
    m.set_overlay_colour("site", QColor("#00ff00"))
    m.set_overlay_colour("selected", QColor("#ff00ff"))
    m.set_site_marker_km(0)
    m.set_view(-127.0, 56.5, 60.0)
    m.set_mode("samples")
    m.set_dots([("a", "S1", 56.7, -127.4), ("b", "S2", 56.3, -126.6)])
    m.set_selected_dot("a")
    QApplication.processEvents()
    img = m.grab().toImage()
    for key, want in (("a", "#ff00ff"), ("b", "#00ff00")):
        pt = m.dot_widget_pos(key)
        assert QColor(img.pixel(int(round(pt.x())), int(round(pt.y())))).name() == want, key
    m.set_overlay_colour("region", QColor("#ff0000"))
    _view(m, (-127.5, 56.0, -126.5, 57.0), 60.0)
    img = m.grab().toImage()
    edge = m.lonlat_to_widget(-126.5, 56.25)
    near = [QColor(img.pixel(int(edge.x()) + dx, int(edge.y()))) for dx in (-2, -1, 0, 1)]
    assert any(c.red() > 200 and c.green() < 80 and c.blue() < 80 for c in near)
    m.close()


def test_overlay_tooltips_are_short_and_the_overlays_are_painted_in_a_grab():
    for text in (mo.LEGEND_TIP, mo.SCALE_TIP, mo.NORTH_TIP) + tuple(t for _k, _l, t in mo.LEGEND_ITEMS):
        assert 0 < len(text) <= 200, text
    m = _map()
    for name, rect in m.overlay_rects().items():
        assert m.overlay_tooltip_at(rect.center()), name
    open_img = m.grab().toImage()
    m.set_legend_open(False)
    assert m.grab().toImage() != open_img
    m.close()


def test_legend_and_north_arrow_do_not_overlap_the_scale_bar_or_the_buttons_at_the_minimum_size():
    m = _map(w=320, h=200)
    r = m.overlay_rects()
    assert not r["legend"].intersects(r["scale"]) and not r["legend"].intersects(r["north"]) and not r["scale"].intersects(r["north"])
    m.close()


# ------------------------------------------------------------------------------------------------ mouse pass-through

def test_overlays_do_not_take_the_mouse_from_panning_or_placing_dots():
    m = _map()
    m.set_view(10.0, 20.0, 5.0)
    north = m.overlay_rects()["north"].center()
    assert m.overlay_hit(north) == "north" and not m._overlay_press(north, _FakeLeft())      # the arrow is not clickable
    placed = []
    m.dotPlaced.connect(lambda k, la, lo: placed.append(k))
    m.set_mode("samples")
    m.set_dots([])
    m.set_selected_dot("x")
    _click(m, m.overlay_rects()["legend"].center())                     # on the legend: no dot is placed
    assert not placed
    _click(m, QPointF(300, 150))                                        # elsewhere: placed as before
    assert placed == ["x"]
    # an ordinary drag on the map still pans
    m.set_mode("pan")
    before = m.view_center()
    for typ, pos in ((QMouseEvent.Type.MouseButtonPress, QPointF(300, 200)), (QMouseEvent.Type.MouseMove, QPointF(340, 200)),
                     (QMouseEvent.Type.MouseButtonRelease, QPointF(340, 200))):
        btn = Qt.MouseButton.LeftButton if typ != QMouseEvent.Type.MouseMove else Qt.MouseButton.NoButton
        ev = QMouseEvent(typ, pos, QPointF(m.mapToGlobal(pos.toPoint())), Qt.MouseButton.LeftButton, btn, Qt.KeyboardModifier.NoModifier)
        {QMouseEvent.Type.MouseButtonPress: m.mousePressEvent, QMouseEvent.Type.MouseMove: m.mouseMoveEvent,
         QMouseEvent.Type.MouseButtonRelease: m.mouseReleaseEvent}[typ](ev)
    assert m.view_center()[0] < before[0]
    m.close()


class _FakeLeft:
    @staticmethod
    def button():
        return Qt.MouseButton.LeftButton


def test_colour_change_skips_a_deleted_sibling_map():
    """A SiteMap whose C++ widget was deleted (wrapper still alive) must not break colour changes on another map."""
    try:
        import sip
    except ImportError:
        from PyQt5 import sip
    dead = _map()
    live = _map()
    sip.delete(dead)
    assert live.set_overlay_colour("site", QColor("#00ff00"))
    assert live.overlay_colour("site").name() == "#00ff00"
    live.reset_overlay_colours()
