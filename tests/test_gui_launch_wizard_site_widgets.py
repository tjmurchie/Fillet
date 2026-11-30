"""Offscreen tests of the site map and age picker widgets."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QPoint, QPointF, Qt, qInstallMessageHandler  # noqa: E402
from qtpy.QtGui import QImage, QMouseEvent  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.widgets import site_map as sm  # noqa: E402
from fillet.gui.launch_wizard.widgets.age_picker import (  # noqa: E402
    AgePicker, age_to_fraction, format_years, fraction_to_age, round_age)
from fillet.gui.launch_wizard.widgets.site_map import SiteMap  # noqa: E402
from fillet.wizard import sitegeo  # noqa: E402

THEMES = ("Dark Navy", "Light Classic")


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture
def qt_messages():
    seen = []
    previous = qInstallMessageHandler(lambda mode, ctx, msg: seen.append(msg))
    yield seen
    qInstallMessageHandler(previous)


def _map(mode=sm.MODE_PAN, size=(640, 400), theme="Dark Navy"):
    m = SiteMap(theme=theme)
    m.resize(*size)
    m.set_view(-139.0, 64.0, 20.0)
    m.set_mode(mode)
    m.show()
    return m


def _px(m, lon, lat):
    p = m.lonlat_to_widget(lon, lat)
    return QPoint(int(round(p.x())), int(round(p.y())))


def _move(widget, pos, button=Qt.MouseButton.LeftButton):
    """Deliver a mouse move with *button* held (QTest.mouseMove does not carry the held button)."""
    event = QMouseEvent(QMouseEvent.Type.MouseMove, QPointF(pos), QPointF(pos), Qt.MouseButton.NoButton, button,
                        Qt.KeyboardModifier.NoModifier)
    QApplication.sendEvent(widget, event)


def _blank(image: QImage) -> bool:
    first = image.pixel(0, 0)
    return all(image.pixel(x, y) == first for x in range(0, image.width(), 7) for y in range(0, image.height(), 7))


# ----------------------------------------------------------------------------------------------- map

def test_draw_rectangle_emits_bbox_close_to_expected():
    m = _map(sm.MODE_BBOX)
    got = []
    m.bboxChanged.connect(lambda *v: got.append(v))
    a, b = _px(m, -141.0, 62.0), _px(m, -137.0, 66.0)           # lon/lat of the two corners
    QTest.mousePress(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, a)
    _move(m, QPoint((a.x() + b.x()) // 2, (a.y() + b.y()) // 2))
    _move(m, b)
    QTest.mouseRelease(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, b)
    assert len(got) == 1
    min_lon, min_lat, max_lon, max_lat = got[0]
    for value, expected in zip(got[0], (-141.0, 62.0, -137.0, 66.0)):
        assert abs(value - expected) < 0.5
    assert min_lon < max_lon and min_lat < max_lat
    assert m.bbox() == got[0]


def test_draw_rectangle_any_direction_is_normalised():
    m = _map(sm.MODE_BBOX)
    got = []
    m.bboxChanged.connect(lambda *v: got.append(v))
    a, b = _px(m, -137.0, 66.0), _px(m, -141.0, 62.0)
    QTest.mousePress(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, a)
    _move(m, b)
    QTest.mouseRelease(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, b)
    assert got and got[0][0] < got[0][2] and got[0][1] < got[0][3]


def test_tiny_drag_does_not_emit_bbox():
    m = _map(sm.MODE_BBOX)
    got = []
    m.bboxChanged.connect(lambda *v: got.append(v))
    a = _px(m, -139.0, 64.0)
    QTest.mousePress(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, a)
    QTest.mouseRelease(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, a + QPoint(1, 1))
    assert got == []


def test_click_emits_point():
    m = _map(sm.MODE_POINT)
    got = []
    m.pointChanged.connect(lambda lat, lon: got.append((lat, lon)))
    pos = _px(m, -139.43, 64.06)
    QTest.mouseClick(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, pos)
    assert len(got) == 1
    assert abs(got[0][0] - 64.06) < 0.5 and abs(got[0][1] - (-139.43)) < 0.5
    assert m.point() == got[0]


def test_pan_mode_drag_pans_and_emits_nothing():
    m = _map(sm.MODE_PAN)
    got = []
    m.pointChanged.connect(lambda *v: got.append(v))
    m.bboxChanged.connect(lambda *v: got.append(v))
    before = m.view_center()
    a = QPoint(300, 200)
    QTest.mousePress(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, a)
    _move(m, a + QPoint(100, 0))
    QTest.mouseRelease(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, a + QPoint(100, 0))
    after = m.view_center()
    assert got == []
    assert after[0] < before[0] - 4.0                       # dragging right moves the view west


def test_right_drag_pans_in_draw_mode():
    m = _map(sm.MODE_BBOX)
    got = []
    m.bboxChanged.connect(lambda *v: got.append(v))
    before = m.view_center()
    a = QPoint(300, 200)
    QTest.mousePress(m, Qt.MouseButton.RightButton, Qt.KeyboardModifier.NoModifier, a)
    _move(m, a + QPoint(0, 80), Qt.MouseButton.RightButton)
    QTest.mouseRelease(m, Qt.MouseButton.RightButton, Qt.KeyboardModifier.NoModifier, a + QPoint(0, 80))
    assert got == []
    assert m.view_center()[1] != before[1]


def test_setters_do_not_emit_and_keep_values():
    m = _map()
    got = []
    m.bboxChanged.connect(lambda *v: got.append(v))
    m.pointChanged.connect(lambda *v: got.append(v))
    m.set_bbox((-141, 62, -137, 66))
    m.set_point(64.0, -139.0)
    m.set_radius_km(25)
    m.set_tier_boxes([(-142, 61, -136, 67)])
    assert got == []
    assert m.bbox() == (-141.0, 62.0, -137.0, 66.0) and m.point() == (64.0, -139.0)
    m.set_bbox(None)
    m.set_point(None)
    assert m.bbox() is None and m.point() is None and m.bbox_parts() == []


def test_zoom_clamps_both_ways():
    m = _map()
    for _ in range(80):
        m.zoom_in()
    assert m.view_scale() == sm.MAX_SCALE
    for _ in range(120):
        m.zoom_out()
    assert m.view_scale() == sm.MIN_SCALE
    m.zoom_by(1e9)
    assert m.view_scale() == sm.MAX_SCALE


def test_wheel_zoom_keeps_point_under_pointer():
    m = _map()
    anchor = QPointF(200, 120)
    before = m.widget_to_lonlat(anchor)
    m.zoom_by(2.0, anchor)
    after = m.widget_to_lonlat(anchor)
    assert after[0] == pytest.approx(before[0], abs=1e-6) and after[1] == pytest.approx(before[1], abs=1e-6)


def test_center_is_clamped_to_world():
    m = _map()
    m.set_view(500.0, -400.0)
    assert m.view_center() == (180.0, -90.0)


def test_projection_roundtrip():
    m = _map()
    p = m.lonlat_to_widget(-120.5, 45.25)
    lon, lat = m.widget_to_lonlat(p)
    assert lon == pytest.approx(-120.5) and lat == pytest.approx(45.25)


def test_antimeridian_box_is_two_parts_and_draws():
    m = _map()
    m.set_view(180.0, 65.0, 8.0)
    m.set_bbox((170.0, 60.0, -170.0, 70.0))
    parts = m.bbox_parts()
    assert len(parts) == 2
    assert parts[0][2] == 180.0 and parts[1][0] == -180.0
    image = m.grab().toImage()
    assert not _blank(image)


def test_drawing_across_the_dateline_emits_a_wrapped_box():
    m = _map(sm.MODE_BBOX)
    m.set_view(180.0, 65.0, 8.0)
    got = []
    m.bboxChanged.connect(lambda *v: got.append(v))
    a, b = _px(m, 175.0, 60.0), _px(m, 185.0, 70.0)             # 185 east is 175 west
    QTest.mousePress(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, a)
    _move(m, b)
    QTest.mouseRelease(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, b)
    assert len(got) == 1
    min_lon, min_lat, max_lon, max_lat = got[0]
    assert abs(min_lon - 175.0) < 0.5 and abs(max_lon - (-175.0)) < 0.5 and min_lon > max_lon
    assert len(m.bbox_parts()) == 2


def test_click_beyond_the_dateline_wraps_longitude():
    m = _map(sm.MODE_POINT)
    m.set_view(180.0, 65.0, 8.0)
    got = []
    m.pointChanged.connect(lambda lat, lon: got.append((lat, lon)))
    QTest.mouseClick(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, _px(m, 190.0, 65.0))
    assert abs(got[0][1] - (-170.0)) < 0.5


def test_invalid_box_is_ignored_not_raised():
    m = _map()
    m.set_bbox((float("nan"), 0, 1, 1))
    assert m.bbox_parts() == []
    m.grab()


def test_set_site_point_and_bbox():
    m = _map()
    m.set_site(sitegeo.SiteSpec(name="s", mode="point", lat=64.06, lon=-139.43, precision="site", age_years=14000))
    assert m.point() == (64.06, -139.43) and m.bbox() is None
    m.fit_to_site()
    assert m.view_scale() > 5
    m.set_site(sitegeo.SiteSpec(name="s", mode="bbox", bbox=(-141, 62, -137, 66), age_years=0), show_tiers=False)
    assert m.bbox() == (-141.0, 62.0, -137.0, 66.0) and m.point() is None


def test_keyboard_pan_and_zoom():
    m = _map()
    start, scale = m.view_center(), m.view_scale()
    QTest.keyClick(m, Qt.Key.Key_Right)
    assert m.view_center()[0] > start[0]
    QTest.keyClick(m, Qt.Key.Key_Plus)
    assert m.view_scale() > scale
    QTest.keyClick(m, Qt.Key.Key_Home)
    assert m.view_center() == pytest.approx((0.0, 0.0))


def test_unknown_mode_rejected():
    with pytest.raises(ValueError):
        SiteMap().set_mode("lasso")


@pytest.mark.parametrize("theme", THEMES)
def test_map_renders_in_theme_without_qt_warnings(theme, qt_messages):
    m = _map(theme=theme)
    m.set_site(sitegeo.SiteSpec(name="s", mode="point", lat=64.06, lon=-139.43, age_years=14000))
    m.fit_to_site()
    image = m.grab().toImage()
    assert not image.isNull() and not _blank(image)
    m.show_world()
    assert not _blank(m.grab().toImage())
    assert [x for x in qt_messages if "QPainter" in x or "QFont" in x] == []


def test_map_background_differs_between_themes():
    dark, light = _map(theme="Dark Navy"), _map(theme="Light Classic")
    assert dark.grab().toImage().pixel(2, 2) != light.grab().toImage().pixel(2, 2)


# ----------------------------------------------------------------------------------------- age picker

def test_age_picker_unit_switch_keeps_years():
    p = AgePicker(theme="Dark Navy")
    got = []
    p.age_changed.connect(got.append)
    p.set_age_years(14_000)
    assert p.age_years() == 14_000 and p.spin.value() == 14_000
    for unit, shown in (("ka", 14.0), ("Ma", 0.014), ("yr", 14_000)):
        p.set_unit(unit)
        assert p.unit_name() == unit
        assert p.age_years() == 14_000
        assert p.spin.value() == pytest.approx(shown)
    assert got == []                                           # setters and unit switches never emit


def test_age_picker_unit_combo_user_switch_keeps_years():
    p = AgePicker()
    p.set_age_years(2_600_000)
    p.unit.setCurrentIndex(2)
    p.unit.activated.emit(2)
    assert p.unit_name() == "Ma" and p.age_years() == 2_600_000 and p.spin.value() == pytest.approx(2.6)


def test_age_picker_numeric_entry_in_ka_emits_years():
    p = AgePicker()
    p.set_unit("ka")
    got = []
    p.age_changed.connect(got.append)
    p.spin.setValue(12.5)
    assert got == [12_500] and p.age_years() == 12_500
    assert p.era_name() == "late Pleistocene"


def test_age_picker_preset_jumps_and_is_selected():
    p = AgePicker()
    got = []
    p.age_changed.connect(got.append)
    idx = next(i for i in range(p.preset.count()) if p.preset.itemText(i).startswith("Pleistocene"))
    p.preset.activated.emit(idx)
    assert got == [1_000_000] and p.age_years() == 1_000_000
    assert p.preset.currentIndex() == idx
    p.set_age_years(1_234)
    assert p.preset.currentText() == "Custom value"


def test_age_picker_era_text_matches_tool():
    p = AgePicker()
    for years in (0, 5_000, 50_000, 3_000_000, 100_000_000):
        p.set_age_years(years)
        assert sitegeo.age_label(years) in p.era_label.text()
        assert "factor of %g" % sitegeo.age_scale(years) in p.era_label.text()


def test_age_picker_clamps_and_rounds():
    p = AgePicker()
    p.set_age_years(-50)
    assert p.age_years() == 0
    p.set_age_years(10 ** 12)
    assert p.age_years() == 600_000_000


def test_strip_click_sets_age_and_emits():
    p = AgePicker()
    p.resize(520, 140)
    p.show()
    got = []
    p.age_changed.connect(got.append)
    strip = p.strip
    pos = QPoint(int(strip._x_of(5_000)), strip.height() // 2)
    QTest.mouseClick(strip, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, pos)
    assert got and abs(got[-1] - 5_000) < 400
    assert p.age_years() == got[-1]


def test_scale_is_monotonic_and_invertible():
    ages = [0, 1_000, 11_700, 12_000, 126_000, 2_600_000, 66_000_000, 600_000_000]
    fractions = [age_to_fraction(a) for a in ages]
    assert fractions == sorted(fractions) and fractions[0] == 0.0 and fractions[-1] == pytest.approx(1.0)
    for a in ages:
        assert fraction_to_age(age_to_fraction(a)) == pytest.approx(a, rel=1e-6, abs=1e-6)


def test_round_and_format_helpers():
    assert round_age(12_345) == 12_300 and round_age(7) == 7 and round_age(2_634_567) == 2_630_000
    assert format_years(850) == "850 yr" and format_years(14_000) == "14 ka" and format_years(2_600_000) == "2.6 Ma"


@pytest.mark.parametrize("theme", THEMES)
def test_age_picker_renders_in_theme_without_qt_warnings(theme, qt_messages):
    p = AgePicker(theme=theme)
    p.resize(520, 150)
    p.set_age_years(14_000)
    p.show()
    image = p.grab().toImage()
    assert not image.isNull() and not _blank(image)
    assert not _blank(p.strip.grab().toImage())
    assert [x for x in qt_messages if "QPainter" in x or "QFont" in x] == []
