"""2026-12-07: the right (Taxon details) dock opened ~720 px wide on a real display because the Assembly tab's sizeHint
was 720 px and the v3 layout had already been stamped with a wide saved state.  v4 resets it once; no page may drive
the dock's preferred width."""
from __future__ import annotations

import time

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtCore import Qt  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    yield QApplication.instance() or QApplication([])


def _spin(sec=0.8):
    t = time.time()
    while time.time() - t < sec:
        QApplication.processEvents()


def _win(width=1914, height=1028):
    from fillet.gui.main_window import FilletMainWindow
    w = FilletMainWindow()
    w.resize(width, height)
    w.show()
    _spin()
    return w


def test_layout_version_is_4():
    from fillet.gui.main_window import FilletMainWindow as F
    assert F.DOCK_LAYOUT_VERSION == 4


def test_no_detail_tab_forces_a_wide_dock():
    w = _win()
    tabs = w._detail_tabs
    default_right = w.default_dock_widths(1914)[1]
    assert tabs.sizeHint().width() <= 360
    assert tabs.minimumSizeHint().width() <= default_right
    assert w._detail_dock.minimumSizeHint().width() <= default_right
    for i in range(tabs.count()):
        assert tabs.widget(i).minimumSizeHint().width() <= default_right, tabs.tabText(i)
    w.close()


def test_saved_v3_wide_right_dock_is_reset_once_by_v4():
    w = _win()
    w.resizeDocks([w._detail_dock], [720], Qt.Horizontal)
    _spin(0.3)
    assert w._detail_dock.width() > 500
    w._settings.setValue("mainWindow/geometry", w.saveGeometry())
    w._settings.setValue("mainWindow/state", w.saveState(3))
    w._settings.setValue(type(w).DOCK_LAYOUT_KEY, 3)          # stamped by the wide-dock build
    w.close()
    w2 = _win()
    assert 300 <= w2._detail_dock.width() <= 420, w2._detail_dock.width()
    assert int(w2._settings.value(type(w2).DOCK_LAYOUT_KEY)) == 4
    w2.close()


def test_fresh_dock_width_in_range_at_1914():
    w = _win()
    assert 300 <= w._detail_dock.width() <= 420, w._detail_dock.width()
    w.close()
