"""1.1.1 GUI fixes found while taking the Fig 9 screenshots: one posterior scale (the RELIC Posterior spoke) in every
display, a shrinkable Node size block, combo popups that fit their items, flat option-bar dividers / chart scroll bars,
monitor-aware tooltips, and the wrapped Analysis option bar."""
from __future__ import annotations

import os
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

pytest.importorskip("qtpy")
sys.path.insert(0, str(Path(__file__).resolve().parent))

_APP = None


def _app():
    global _APP
    from qtpy.QtWidgets import QApplication
    if _APP is None:
        _APP = QApplication.instance() or QApplication([])
    return _APP


# ── 1. posterior: one scale ─────────────────────────────────────────────────────────────────────────────────────

def test_spoke_helpers_agree_with_the_private_posterior_value():
    from fillet import authenticity_spokes as S
    for p in (0.0, 0.5, 0.8, 0.84, 0.9, 0.916, 0.96, 1.0):
        assert S.posterior_spoke_value(p) == S._posterior_value({"mean_posterior": p})
        assert abs(S.posterior_from_spoke_value(S.posterior_spoke_value(p)) - max(0.8, min(1.0, p))) < 1e-12
    assert S.posterior_spoke_value(float("nan")) != S.posterior_spoke_value(float("nan"))     # NaN stays NaN
    # the zone table matches zone_for exactly on both sides of every edge
    for zone, lo in S.ZONE_LOWER_BOUNDS:
        assert S.zone_for(lo) == zone
        if lo > 0:
            assert S.zone_for(lo - 1e-9) != zone


def test_palette_is_shared_with_the_wedge_and_damage_plots():
    from fillet import damage_plots as DP, posterior_zones as pz, auth_plots as AP
    from fillet.gui import spider_widget as sw, spoke_popup as sp
    _app()
    assert pz.ZONE_HEX == DP.COL_ZONE == AP.COL_ZONE
    for z, col in pz.ZONE_HEX.items():
        assert sw._ZONE_SOLID[z].name().lower() == col.lower()
    for lo, col in sp._ZONES:
        assert sp.zone_colour(lo + 1e-6).name().lower() == pz.ZONE_HEX[
            next(z for z, b in __import__("fillet.authenticity_spokes", fromlist=["x"]).ZONE_LOWER_BOUNDS if lo + 1e-6 >= b)].lower()


def test_tree_posterior_mode_colour_equals_the_wedge_colour():
    from fillet import authenticity_spokes as S
    from fillet.gui import spider_widget as sw, tree_graphics as tg
    _app()
    for p in (0.99, 0.916, 0.87, 0.83, 0.4):
        node = SimpleNamespace(reads=5, data={"metrics": {"mean_posterior": p}})
        assert tg._metric_color(node, "posterior").name().lower() == sw._zone_solid(S.posterior_spoke_value(p)).name().lower()


def test_posterior_plot_dot_is_the_wedge_colour_in_the_authentication_panel():
    """Panthera-like: mean posterior 0.916.  The dot drawn on the posterior plot has the colour of the Posterior wedge."""
    from fillet import authenticity_spokes as S
    from fillet.gui import auth_panel as ap, spider_widget as sw
    _app()
    panel = ap.AuthenticationPanel()
    node = {"taxid": "9688", "name": "Panthera", "metrics": {
        "authenticity_tier": 2, "mean_posterior": 0.916, "hard_reads": 1678,
        "by_sample": {"s1": {"hard_reads": 1678, "mean_posterior": 0.916, "best_reference_breadth": 0.53,
                             "mean_damage_score": 0.12, "terminus_ct_5p": 0.19}}}}
    panel.load_node(node)
    ax = panel._fig.axes[0]
    want = sw._zone_solid(S.posterior_spoke_value(0.916)).name().lower()
    from matplotlib.colors import to_hex
    dots = [to_hex(c).lower() for coll in ax.collections for c in coll.get_facecolors()]
    assert want in dots and "#2ecc71" not in dots        # not green
    # other spoke touched: the damage-vs-coverage SPOKE plot colours by the Damage wedge zone
    from fillet import auth_plots as AP
    for v in (0.1, 0.5, 0.9):
        assert AP.zone_color_spoke(v).lower() == sw._zone_solid(v).name().lower()


def test_tree_posterior_legend_rows_use_the_same_bands():
    from fillet import posterior_zones as pz
    from fillet.gui.main_window import ColorLegendPanel
    rows = ColorLegendPanel._posterior_legend_rows()
    assert [r[0] for r in rows] == [b[2] for b in pz.POSTERIOR_BANDS]
    assert rows[0][1] == "Mean posterior > 0.96 (green)" and rows[-1][1] == "Mean posterior ≤ 0.84 (red)"


# ── 2. left panel splitter ──────────────────────────────────────────────────────────────────────────────────────

def test_legend_node_size_splitter_is_shrinkable_and_remembered():
    from qtpy.QtCore import QSettings, Qt
    from qtpy.QtWidgets import QScrollArea, QSplitter
    from fillet.gui.main_window import ColorLegendPanel
    app = _app()
    w = ColorLegendPanel()
    w.resize(380, 640)
    w.show()
    app.processEvents()
    sp = w._legend_split
    assert isinstance(sp, QSplitter) and sp.orientation() == Qt.Vertical and sp.count() == 2
    assert isinstance(sp.widget(1), QScrollArea) and sp.widget(1).widget() is w._size_key
    default_bottom = sp.sizes()[1]
    assert default_bottom >= w._size_key.sizeHint().height() - 4        # default: the whole Node size block is visible
    s = QSettings("TackleBox", "Fillet")
    w.set_settings(s)
    tot = sum(sp.sizes())
    sp.setSizes([tot - 70, 70])
    app.processEvents()
    assert sp.sizes()[1] < default_bottom - 40                            # it can be shrunk well below the content height
    assert sp.widget(1).verticalScrollBar().maximum() > 0                 # ...and then has its own scroll bar
    sp.splitterMoved.emit(0, 1)
    assert s.value("legend/sizeSplitter") is not None
    w2 = ColorLegendPanel()
    w2.resize(380, 640)
    w2.show()
    w2.set_settings(s)
    app.processEvents()
    assert abs(w2._legend_split.sizes()[1] - sp.sizes()[1]) <= 12


# ── 3. combo popups ─────────────────────────────────────────────────────────────────────────────────────────────

def test_popup_width_pure_helpers():
    from fillet.gui.combo_popup import popup_width, slide_into
    assert popup_width(300, 14, 80, 5760) == 300 + 14 + 14
    assert popup_width(30, 14, 200, 5760) == 200                    # never narrower than the combo
    assert popup_width(9000, 14, 80, 1920) == 1920                  # capped at the monitor width
    assert slide_into(1800, 400, 0, 1919) == 1920 - 400
    assert slide_into(-30, 400, 0, 1919) == 0


def test_combo_popup_expands_to_the_widest_item_without_changing_the_closed_combo():
    from qtpy.QtWidgets import QComboBox, QWidget, QHBoxLayout
    from fillet.gui.combo_popup import install_combo_popup_fit
    app = _app()
    app.setStyleSheet("QComboBox { combobox-popup: 0; }")
    try:
        install_combo_popup_fit(app)
        host = QWidget()
        lay = QHBoxLayout(host)
        c = QComboBox()
        c.setFixedWidth(80)
        long_item = "Tier (evidence) = 1 gold: damage, coverage, posterior, reads"
        c.addItems([long_item, "Tier 2"])
        lay.addWidget(c)
        host.show()
        app.processEvents()
        c.showPopup()
        app.processEvents()
        cont = [t for t in app.topLevelWidgets() if t.metaObject().className() == "QComboBoxPrivateContainer" and t.isVisible()]
        assert cont, "popup not shown"
        need = c.fontMetrics().horizontalAdvance(long_item)
        assert cont[0].width() >= need
        assert c.width() == 80
        c.hidePopup()
    finally:
        app.setStyleSheet("")


# ── 5. tooltips on a multi-monitor single screen ───────────────────────────────────────────────────────────────

def test_tooltip_is_clamped_inside_the_monitor_under_the_cursor():
    from qtpy.QtCore import QPoint, QRect, QSize
    from fillet.gui.tooltip_manager import EDGE, monitor_rect_for_point, place_tooltip_on_monitors
    left, right = QRect(0, 0, 1920, 1080), QRect(1920, 0, 1920, 1080)
    mons = [left, right]
    # cursor near the right edge of the LEFT monitor, tooltip wider than the room that is left
    cur = QPoint(1900, 500)
    r = place_tooltip_on_monitors(QSize(420, 120), cur, mons)
    assert left.contains(r) and not r.intersects(right)
    assert r.right() <= left.right() - EDGE + 1 and r.width() == 420
    # cursor on the right monitor stays on the right monitor
    r2 = place_tooltip_on_monitors(QSize(420, 120), QPoint(2000, 400), mons)
    assert right.contains(r2)
    # near the bottom: flipped above, still inside; wider than the monitor: shrunk to it
    r3 = place_tooltip_on_monitors(QSize(300, 200), QPoint(3000, 1075), mons)
    assert right.contains(r3)
    r4 = place_tooltip_on_monitors(QSize(5000, 100), QPoint(100, 100), mons)
    assert left.contains(r4)
    # a cursor in the unused gap / outside maps to the nearest monitor
    assert monitor_rect_for_point(QPoint(-50, 10), mons) == left
    assert monitor_rect_for_point(QPoint(4000, 10), mons) == right
    assert monitor_rect_for_point(QPoint(5, 5), []) is None


def test_short_tips_use_the_monitor_aware_popup_only_with_several_monitors():
    src = (Path(__file__).resolve().parents[1] / "src" / "fillet" / "gui" / "tooltip_manager.py").read_text(encoding="utf-8")
    assert "len(_monitor_rects()) > 1" in src and "place_tooltip_on_monitors" in src


# ── 4 + 6. Analysis option bar and chart area ──────────────────────────────────────────────────────────────────

def _settled_panel(width):
    import heatmap_layout_helpers as H
    from qtpy.QtCore import QEventLoop, QTimer
    app = _app()
    p = H.analysis_panel("Stacked Bar")
    p.resize(width, 900)
    p.show()
    loop = QEventLoop()
    QTimer.singleShot(300, loop.quit)
    loop.exec_() if hasattr(loop, "exec_") else loop.exec()
    return p


@pytest.mark.parametrize("width", [1900, 1000])
def test_option_bar_has_no_truncated_buttons_and_dividers_never_touch_widgets(width):
    from qtpy.QtCore import QRect
    from qtpy.QtWidgets import QAbstractSpinBox, QComboBox, QPushButton, QFrame
    p = _settled_panel(width)
    bar = p._opts_bar
    seps = [f for f in bar.findChildren(QFrame) if f.property("flowSeparator") and f.isVisible() and f.width() > 0]
    assert seps and all(f.width() == 1 for f in seps)                                 # thin, themed
    others = [w for w in bar.findChildren(QComboBox) + bar.findChildren(QAbstractSpinBox) + bar.findChildren(QPushButton)
              if w.isVisible()]
    for s in seps:
        rs = QRect(s.mapTo(bar, s.rect().topLeft()), s.size())
        for o in others:
            ro = QRect(o.mapTo(bar, o.rect().topLeft()), o.size())
            assert not rs.intersects(ro), (type(o).__name__, rs, ro)
    for b in p.findChildren(QPushButton):
        if b.isVisible() and b.text() in ("Redraw", "↺ Redraw", "Chart Colours...", "Pub Export..."):
            assert b.width() >= b.fontMetrics().horizontalAdvance(b.text().replace("&", "")), b.text()
    for w in bar.findChildren(QComboBox):
        if w.isVisible():
            assert w.width() >= w.sizeHint().width() - 2, (w.currentText(), w.width(), w.sizeHint().width())
    p.close()


def test_a_separator_that_would_start_a_row_is_parked():
    from qtpy.QtCore import QRect
    from qtpy.QtWidgets import QFrame, QLabel, QWidget
    from fillet.gui.analysis_panel import _vsep
    from fillet.gui.launch_wizard.widgets.flow_layout import FlowLayout
    _app()
    host = QWidget()
    lay = FlowLayout(host, h_spacing=6, v_spacing=2)
    a, b = QLabel("A" * 20), QLabel("B" * 20)
    s = _vsep()
    for w in (a, s, b):
        lay.addWidget(w)
    lay.setGeometry(QRect(0, 0, a.sizeHint().width() + 2, 100))        # only room for the first label
    assert s.geometry().x() > a.sizeHint().width() + 1000                # the divider is parked outside the parent (clipped)
    host.deleteLater()


def test_a_separator_that_would_end_a_wrapped_row_is_parked():
    from qtpy.QtCore import QRect
    from qtpy.QtWidgets import QLabel, QWidget
    from fillet.gui.analysis_panel import _vsep
    from fillet.gui.launch_wizard.widgets.flow_layout import FlowLayout
    _app()
    host = QWidget()
    lay = FlowLayout(host, h_spacing=6, v_spacing=2)
    a, b, c = QLabel("A" * 20), QLabel("B" * 20), QLabel("C" * 20)
    s1, s2 = _vsep(), _vsep()
    for w in (a, s1, b, s2, c):
        lay.addWidget(w)
    aw, sw = a.sizeHint().width(), s1.sizeHint().width()
    # room for A + divider but not for B after it: the divider would END row 1 -> parked
    lay.setGeometry(QRect(0, 0, aw + 6 + sw + 6 + 5, 200))
    assert b.geometry().y() > a.geometry().y()
    assert s1.geometry().x() > 1000
    # room for A | B on one row: the divider between them is shown
    lay.setGeometry(QRect(0, 0, aw + 6 + sw + 6 + b.sizeHint().width() + 2, 200))
    assert s1.geometry().x() < 1000 and a.geometry().y() == b.geometry().y()
    # a trailing divider is parked, and two dividers in a row do not both show
    host2 = QWidget()
    lay2 = FlowLayout(host2, h_spacing=6)
    x1, x2, d1, d2, d3 = QLabel("X"), QLabel("Y"), _vsep(), _vsep(), _vsep()
    for w in (x1, d1, d2, x2, d3):
        lay2.addWidget(w)
    lay2.setGeometry(QRect(0, 0, 1000, 50))
    assert d3.geometry().x() > 1000 and d2.geometry().x() > 1000 and d1.geometry().x() < 1000
    host.deleteLater()


def test_posterior_label_wording_agrees_with_the_colour_at_the_exact_edges():
    from fillet import posterior_zones as Z
    for i in range(len(Z.POSTERIOR_BANDS) - 1):
        edge, word, col = Z.POSTERIOR_BANDS[i]
        lab = Z.band_label(i)
        inclusive = "≥" in lab
        at = Z.posterior_hex(edge)
        assert (at == col) == inclusive, (lab, edge, at)           # the sign says what the colour does at the edge itself
        assert Z.posterior_hex(edge + 1e-6) == col                 # just above the edge is always this band
        assert Z.posterior_hex(edge - 1e-6) != col                 # just below never is
    assert Z.band_label(0) == "Green > 0.96" and Z.band_label(1) == "Yellow-green ≥ 0.92"
    assert Z.band_label(2) == "Yellow > 0.88" and Z.band_label(3) == "Orange > 0.84" and Z.band_label(4) == "Red ≤ 0.84"
    assert Z.posterior_hex(0.84) == Z.ZONE_HEX["red"] and Z.posterior_hex(0.96) == Z.ZONE_HEX["yellow_green"]


def test_posterior_helpers_treat_nan_none_and_float32_nan_alike():
    import numpy as np
    from fillet import posterior_zones as Z
    for v in (float("nan"), None, np.float32("nan"), np.float64("nan")):
        assert Z.posterior_hex(v) == Z.NA_HEX
        assert Z.posterior_zone(v) == "unknown" and Z.posterior_word(v) == "Unknown"
        assert Z.posterior_band_index(v) == len(Z.POSTERIOR_BANDS) - 1


def test_combo_refit_after_the_combo_is_deleted_does_not_raise():
    from qtpy.QtWidgets import QComboBox
    from fillet.gui import combo_popup
    _app()
    combo = QComboBox()
    combo.addItems(["a", "b"])
    combo.show()
    combo.showPopup()
    container = combo.findChild(__import__("qtpy.QtWidgets", fromlist=["QFrame"]).QFrame, "")
    try:
        from qtpy import sip
    except Exception:
        import sip
    sip.delete(combo)
    combo_popup._refit(combo, combo)          # deleted objects: must swallow the RuntimeError
    combo_popup._refit(container, combo) if container is not None else None


def test_pass_mark_line_is_labelled_default():
    from fillet import posterior_zones as Z
    assert Z.TIER_PASS_MARK_LABEL == "tier pass mark (default 0.90)"


def test_chart_scroll_area_is_flat_slim_and_centres_a_fixed_size_chart():
    from qtpy.QtCore import Qt
    p = _settled_panel(1400)
    sa = p._scroll_area
    ss = sa.styleSheet()
    assert "QScrollBar:vertical" in ss and "palette(mid)" in ss
    assert sa.alignment() & Qt.AlignHCenter
    p.close()
