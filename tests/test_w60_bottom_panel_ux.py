"""W60: one-row bottom-inspector header, lazy auto-load on tab click, status-bar progress, multi-node damage + style.
Run this file in its own process (Qt)."""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).resolve().parent))

from qtpy.QtCore import QSettings  # noqa: E402
from qtpy.QtWidgets import QApplication, QPushButton, QTextEdit  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp(tmp_path_factory):
    QSettings.setPath(QSettings.NativeFormat, QSettings.UserScope, str(tmp_path_factory.mktemp("cfg")))
    return QApplication.instance() or QApplication([])


def _pump(secs=0.2):
    t = time.time()
    while time.time() - t < secs:
        QApplication.processEvents()
        time.sleep(0.01)


def _wait(cond, timeout=30.0):
    t = time.time()
    while time.time() - t < timeout:
        QApplication.processEvents()
        if cond():
            return True
        time.sleep(0.02)
    return False


@pytest.fixture(scope="module")
def win(tmp_path_factory):
    from w41a_fixture import build_fixture
    from fillet.gui.main_window import FilletMainWindow
    f = build_fixture(tmp_path_factory.mktemp("w60") / "w60.fillet", 120)
    w = FilletMainWindow()
    w.resize(1500, 950)
    w.show()
    _pump(0.3)
    w.open_db(str(f))
    assert _wait(lambda: getattr(w, "_db", None) is not None)
    _pump(0.8)
    w._inspect_dock.setVisible(True)
    yield w
    w.hide()
    w.deleteLater()
    _pump(0.3)


def _select(win, tid, name, reads=900):
    win._on_node_selected({"taxid": tid, "name": name, "rank": "species", "metrics": {"hard_reads": reads}})
    _pump(0.1)


def _click_tab(win, i):
    win._bottom_bar._tabbar.tabBarClicked.emit(i)


def test_header_is_one_row_tabs_left_no_load_buttons(win):
    bar = win._bottom_bar
    texts = {b.text() for b in bar.findChildren(QPushButton)}
    assert not ({"Aln", "Cov", "Dmg"} & texts) and not any(t.startswith("All") for t in texts)
    assert "Large view alignment" in texts and "Large view" not in texts
    assert [bar._tabbar.tabText(i) for i in range(bar._tabbar.count())] == ["Alignment", "Coverage", "Damage",
                                                                         "Authentication"]
    hdr = bar._hdr
    assert bar._tabbar.parent() is hdr and bar._name_lbl.parent() is hdr and bar._toggle_btn.parent() is hdr
    ys = {w.mapTo(bar, w.rect().center()).y() // 25 for w in (bar._tabbar, bar._large_aln_btn, bar._name_lbl,
                                                              bar._more_btn, bar._toggle_btn)}
    assert len(ys) == 1, "tabs, large view, node info and the collapse arrow share one row"
    x = lambda w: w.mapTo(bar, w.rect().topLeft()).x()   # noqa: E731
    assert x(bar._tabbar) < x(bar._large_aln_btn) < x(bar._name_lbl) < x(bar._toggle_btn)
    arrows = [b for b in bar.findChildren(QPushButton) if b.text() in ("▲", "▼")]
    assert arrows == [bar._toggle_btn]
    assert bar._act_reload_tab and bar._act_reload_all and bar._act_load_entire and bar._more_btn.menu() is not None


def test_tab_click_auto_loads_small_default_and_shows_status_bar_progress(win):
    _select(win, "12", "Ursus arctos")
    win._on_inspector_collapse()
    _pump(0.2)
    assert not win._bottom_bar.is_expanded()
    win._tab_keys.clear()
    _click_tab(win, 1)                                    # collapsed + clicked: opens and loads, no Load button
    assert win._bottom_bar.is_expanded() and win._bottom_bar.current_tab() == 1
    assert 1 in win._tab_keys
    assert win._loading_lbl.text().startswith("Loading coverage for Ursus arctos")
    assert not win._load_cancel_btn.isHidden()            # the small cancel button next to the status-bar progress bar
    assert _wait(lambda: win._loading_lbl.text() == "Done")
    # the in-panel busy animation / Cancel are gone
    assert not win._cov_panel._limit_bar.busy.isVisible() and not win._cov_panel._limit_bar.cancel_btn.isVisible()
    # a second click on the same tab for the same node does not reload
    before = dict(win._tab_keys)
    _click_tab(win, 1)
    assert win._tab_keys == before and win._loading_lbl.text() == "Done"
    # the other tabs load when first shown
    assert 2 not in win._tab_keys
    _click_tab(win, 2)
    assert win._loading_lbl.text().startswith("Loading damage for Ursus arctos")
    assert _wait(lambda: win._loading_lbl.text() == "Done")
    _click_tab(win, 0)
    assert win._loading_lbl.text().startswith("Loading alignment for Ursus arctos")
    assert _wait(lambda: win._loading_lbl.text() == "Done")


def test_selecting_another_node_refreshes_only_the_visible_tab_debounced(win):
    _click_tab(win, 2)
    _wait(lambda: win._loading_lbl.text() == "Done")
    k_cov = win._tab_keys.get(1)
    # W66: the 250 ms debounce is wall-clock; on a loaded host the two selections below can themselves take longer
    # than that, which made the "still pending" precondition flaky.  Stretch the interval for the burst (the code under
    # test is the same single-shot timer), count the real refreshes, then restore it.
    timer = win._bottom_refresh_timer
    interval = timer.interval()
    timer.setInterval(5000)
    calls = []
    orig = win._load_bottom_tab
    win._load_bottom_tab = lambda idx, force=False: (calls.append(idx), orig(idx, force))[1]
    try:
        _select(win, "13", "Ursus americanus", 900)
        _select(win, "14", "Ursus maritimus", 120)      # two quick selections: one refresh (debounce)
        assert timer.isActive() and calls == []           # nothing refreshed yet: the burst is debounced
        assert win._tab_keys[2][0] == ("12",)
        timer.setInterval(interval)
        timer.start()                                     # re-arm with the real interval: it must fire ONCE
        assert _wait(lambda: win._tab_keys[2][0] == ("14",))
        _pump(0.6)
    finally:
        win._load_bottom_tab = orig
        timer.setInterval(interval)
    assert calls == [2], "exactly one refresh, and only of the visible (Damage) tab"
    assert win._tab_keys.get(1) == k_cov                  # coverage was NOT refreshed (it is not the visible tab)
    _click_tab(win, 1)                                    # ... it loads when first shown for the new node
    assert win._tab_keys[1][0] == ("14",)
    _wait(lambda: win._loading_lbl.text() == "Done")


def test_cancel_via_status_bar_button_and_escape_semantics(win):
    _select(win, "12", "Ursus arctos")
    win._tab_keys.clear()
    _click_tab(win, 2)
    assert win._bottom_load_active()
    win._load_cancel_btn.click()
    assert not win._bottom_load_active() and win._loading_lbl.text() == "Cancelled"
    _wait(lambda: not win._load_cancel_btn.isVisible())


def test_multi_node_damage_overlay_one_curve_set_per_node_no_crash(win):
    tw = win._tree_widget
    _click_tab(win, 2)
    for ids in (["12", "13"], ["12", "13", "14"], ["12", "13", "14", "15", "11", "10", "2"]):
        tw.set_multi_selection(ids)
        assert _wait(lambda: len(win._overlay_groups) == len(ids), 5)
        win._bottom_refresh_now()
        assert _wait(lambda: win._loading_lbl.text() == "Done", 30)
        plot = win._dmg_panel._plot
        assert plot._overlay_mode and len(plot._overlay_groups) >= 2
        win._dmg_panel._plot.grab()                       # paint it
    tw.set_multi_selection(["12", "13", "14"])
    win._bottom_refresh_now()
    for _ in range(3):                                    # hammer it while loads are in flight
        win._reload_bottom_tab(2)
        _pump(0.05)
    assert _wait(lambda: win._loading_lbl.text() == "Done", 30)


def test_alignment_detail_wraps_long_lines_and_is_selectable(win):
    from fillet.gui.alignment_panel import AlignmentViewerPanel, _render_alignment_html
    p = win._aln_panel
    assert isinstance(p, AlignmentViewerPanel)
    assert p._aln_view.lineWrapMode() == QTextEdit.WidgetWidth
    html = _render_alignment_html({"read_id": "r", "reason": "x " * 400, "hits": []})
    assert "Reason:" in html
    p._show_read_in_view({"read_id": "r", "reason": "word " * 300, "hits": []})
    assert "white-space:pre-wrap" in p._aln_view.toHtml() or p._aln_view.toPlainText().count("word") == 300
    assert p._copy_details_btn is not None


# ── damage style ───────────────────────────────────────────────────────────────

def test_damage_style_presets_persist_and_apply_to_export():
    from fillet.gui.damage_panel import DamagePanel
    from fillet.gui.damage_style import make_preset
    d = DamagePanel()
    assert d._style.preset == "GUI dark"
    d.set_style(make_preset("PDF style"))
    d2 = DamagePanel()                                    # remembered in QSettings
    assert d2._style.preset == "PDF style" and d2._style.line_width == 1.0 and not d2._style.use_app_theme
    d2.resize(800, 300)
    pm = d2._plot.render_to_pixmap(theme="dark")          # a white-page style ignores the dark app theme
    img = pm.toImage()
    assert img.pixelColor(2, 2).name() == "#ffffff"
    d2.set_style(make_preset("Publication white"))
    assert d2._style.show_interior and d2._style.palette_override and not d2._style.grid_on
    d2.set_style(make_preset("GUI dark"))
    assert DamagePanel()._style.preset == "GUI dark"


def test_damage_style_dialog_edits_live_and_roundtrips_json():
    from fillet.gui.damage_style import DamageStyle, make_preset
    from fillet.gui.damage_style_dialog import DamageStyleDialog
    s = make_preset("PDF style")
    assert DamageStyle.from_json(s.to_json()) == s
    assert DamageStyle.from_json("not json") == DamageStyle()
    dlg = DamageStyleDialog(make_preset("GUI dark"))
    got = []
    dlg.styleChanged.connect(got.append)
    dlg.line_width.setValue(2.5)
    assert got and got[-1].line_width == 2.5 and got[-1].preset == "Custom"
    dlg.preset.setCurrentText("Publication white")
    assert got[-1].preset == "Publication white" and got[-1].legend_pos == "top-right"
    dlg.legend.setCurrentText("below")
    assert got[-1].legend_pos == "below"
    dlg.palette.setCurrentText("Okabe-Ito")
    assert got[-1].palette[0] == "#0072B2"


def test_overlay_paints_with_every_legend_position(win):
    from fillet.gui.damage_style import LEGEND_POSITIONS, make_preset
    d = win._dmg_panel
    saved = d._style
    try:
        for pos in LEGEND_POSITIONS:
            s = make_preset("Publication white")
            s.legend_pos = pos
            d.set_style(s, persist=False)
            d._plot.grab()
    finally:
        d.set_style(saved, persist=False)
