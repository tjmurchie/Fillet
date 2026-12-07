"""2026-12-03: both side docks default to the same width (~19.5% of the window, 300-420 px; 370 px at 1910 px wide) so the
tree dominates; the layout version bump re-applies it once over a saved layout; View > Reset side-dock widths restores it."""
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


def _win(width=1910, height=1026):
    from fillet.gui.main_window import FilletMainWindow
    w = FilletMainWindow()
    w.resize(width, height)
    w.show()
    _spin()
    return w


def test_default_widths_are_equal_and_scale_with_the_window():
    from fillet.gui.main_window import FilletMainWindow as F
    w = F()
    assert w.default_dock_widths(1910) == (372, 372)                 # ~19.5%: Tyler's 370/370 screenshot
    for width in (1280, 1600, 1910, 2560, 3840):
        left, right = w.default_dock_widths(width)
        assert left == right and 300 <= left <= 420
    assert w.default_dock_widths(600) == (300, 300) and w.default_dock_widths(5000) == (420, 420)
    assert (F.LEFT_DOCK_MIN, F.LEFT_DOCK_MAX, F.RIGHT_DOCK_MIN, F.RIGHT_DOCK_MAX) == (300, 420, 300, 420)
    w.close()


def test_real_window_docks_equal_and_tree_dominates():
    w = _win()
    left, right, total = w._sample_dock.width(), w._detail_dock.width(), w.width()
    assert abs(left - right) <= 6 and 340 <= right <= 420, (left, right)
    assert w._stack.width() >= 0.55 * total
    w.close()


def test_version_bump_overrides_a_saved_wide_right_dock_once_then_user_resizes_win():
    w = _win()
    w.resizeDocks([w._detail_dock], [640], Qt.Horizontal)
    _spin(0.3)
    assert w._detail_dock.width() > 500
    w._settings.setValue("mainWindow/geometry", w.saveGeometry())
    w._settings.setValue("mainWindow/state", w.saveState(3))
    w._settings.setValue(type(w).DOCK_LAYOUT_KEY, 3)                  # what the wide-dock 1.1.1 build recorded
    w.close()
    w2 = _win()
    assert w2._detail_dock.width() <= 420, w2._detail_dock.width()    # the old wide layout no longer wins
    assert int(w2._settings.value(type(w2).DOCK_LAYOUT_KEY)) == type(w2).DOCK_LAYOUT_VERSION == 4
    # now at the current version: the user's own wide right dock is honoured
    w2.resizeDocks([w2._detail_dock], [640], Qt.Horizontal)
    _spin(0.3)
    w2._settings.setValue("mainWindow/geometry", w2.saveGeometry())
    w2._settings.setValue("mainWindow/state", w2.saveState(3))
    w2.close()
    w3 = _win()
    assert w3._detail_dock.width() > 500, w3._detail_dock.width()
    w3.close()


def test_reset_action_restores_the_defaults():
    w = _win()
    assert w._act_reset_docks.text().replace("&", "") == "Reset side-dock widths"
    w.resizeDocks([w._detail_dock], [640], Qt.Horizontal)
    _spin(0.3)
    w._act_reset_docks.trigger()
    _spin(0.5)
    assert abs(w._detail_dock.width() - w.default_dock_widths()[1]) <= 6
    w.close()


def test_details_panel_does_not_clip_at_the_new_width():
    w = _win()
    node = {"taxid": "9", "name": "Taxon", "rank": "species", "children": [], "metrics": {
        "hard_reads": 800, "direct_hard_reads": 700, "weighted_reads": 790.0, "mean_posterior": 0.97, "tier_scheme": "c6",
        "authenticity_tier": 2, "authenticity_badge": "*", "median_frag_len": 48.0, "coverage_gini": 0.4, "mean_pident": 98.0,
        "interior_ct_rate": 0.01, "plausibility_category": "extant_in_region", "eco_checked": True,
        "tier_guard_reason": "median fragment is modern-length and the reads pile on one locus of a short reference"}}
    w._detail_panel.show_node(node)
    _spin(0.4)
    sa = w._detail_panel._scroll
    assert sa.horizontalScrollBar().maximum() == 0                    # nothing needs horizontal scrolling
    assert w._detail_panel._inner.width() <= sa.viewport().width()
    w.close()
