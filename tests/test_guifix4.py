"""GUI fix round 4 (2026-12-01): unified tier colours (A), spider tier chip upper right (B), tree Damage colour = the
Damage spoke (C), self-explanatory simulation-truth labels (E), path fields that never select-all / copy (F).
Offscreen; QSettings are redirected to a temp dir (the real ~/.config is never touched)."""
from __future__ import annotations

import math
import os
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).resolve().parent))

from qtpy.QtCore import QEvent, QPoint, QPointF, QSettings, QSize, Qt  # noqa: E402
from qtpy.QtGui import QColor, QGuiApplication, QKeyEvent  # noqa: E402
from qtpy.QtWidgets import QApplication, QLineEdit  # noqa: E402

SRC = Path(__file__).resolve().parent.parent / "src" / "fillet"


@pytest.fixture(scope="module", autouse=True)
def _qapp(tmp_path_factory):
    cfg = tmp_path_factory.mktemp("cfg_guifix4")
    os.environ["XDG_CONFIG_HOME"] = str(cfg)
    QSettings.setPath(QSettings.NativeFormat, QSettings.UserScope, str(cfg))
    QSettings.setPath(QSettings.IniFormat, QSettings.UserScope, str(cfg))
    return QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _settle_qt():
    """Collect this test's widgets at a controlled point (not at a random GC moment inside a later test)."""
    import gc
    yield
    QApplication.processEvents()
    gc.collect()
    QApplication.processEvents()


# ── A: one tier palette ───────────────────────────────────────────────────────────────────────────────────────────

def test_every_tier_consumer_uses_the_symbol_colour():
    from fillet import tier_symbols as ts, auth_plots
    from fillet.gui import tree_graphics as tg, spider_widget as sw, auth_panel, analysis_panel, top_taxa_panel
    from fillet.gui.main_window import ColorLegendPanel
    legend = {t: c for t, _s, c, _l in ColorLegendPanel._AUTH_TIERS}
    for t in range(1, 7):
        want = (ts.FLAG_RED if t == 6 else ts.fill_colour(t)).lower()
        assert QColor(tg._AUTH_TIER_COLORS[t]).name().lower() == QColor(want).name().lower(), t       # tree node fill
        node = SimpleNamespace(authenticity_tier=t, reads=5, data={"metrics": {}})
        assert tg._metric_color(node, "tier").name().lower() == QColor(want).name().lower(), t
        assert QColor(legend[t]).name().lower() == QColor(want).name().lower(), t                         # legend swatch
        assert sw._TIER_PALETTE[t].name().lower() == QColor(want).name().lower(), t                       # spider chip / tint
        assert auth_panel._TIER_COLORS[t].lower() == want, t                                              # Authentication tab
        assert analysis_panel._TIER_COLORS[t].lower() == want, t                                          # Analysis charts + R export
        assert auth_plots.TIER_COLORS[t].lower() == want, t                                               # exported auth plots
        assert QColor(top_taxa_panel._TIER_COLORS[t]).name().lower() == QColor(want).name().lower(), t    # top-taxa table


def test_no_legacy_tier_palette_literals_remain():
    legacy = ('1: "#50b840"', '2: "#3498e0"', '3: "#c8a010"', '4: "#e08028"', '"tier_2": "#3498e0"')
    for p in SRC.rglob("*.py"):
        if p.name == "colours_dialog.py":
            continue                                   # holds the legacy values only to migrate them away
        txt = p.read_text(encoding="utf-8")
        for lit in legacy:
            assert lit not in txt, (p.name, lit)
        assert not re.search(r"TIER_COLORS\s*(:[^=]+)?=\s*\{\s*1:\s*\"#", txt), p.name   # no hand-written tier table


def test_r_export_template_receives_the_unified_palette():
    from fillet.gui import analysis_panel
    from fillet import tier_symbols as ts
    vec = analysis_panel._r_named_color_vec(analysis_panel._TIER_COLORS)
    assert f'`1`="{ts.fill_colour(1).lower()}"' in vec and f'`2`="{ts.fill_colour(2).lower()}"' in vec
    assert "#3498e0" not in vec and "#50b840" not in vec


def test_legacy_saved_tier_colours_are_migrated_away():
    """Root cause of 'blue node, grey T2 symbol': an old Colours > OK persisted the pre-1.1 tier colours."""
    from fillet.gui import colours_dialog as cd, tree_graphics as tg
    from fillet import tier_symbols as ts
    s = QSettings("TackleBox", "Fillet")
    s.beginGroup("colours")
    s.setValue("tier_2", "#3498e0")      # legacy T2 blue
    s.setValue("tier_3", "#c8a010")      # legacy T3 amber
    s.setValue("tier_5", "#123456")      # a deliberate custom colour: kept
    s.endGroup()
    saved = cd._load_saved()
    assert "tier_2" not in saved and "tier_3" not in saved
    assert saved["tier_5"] == "#123456"
    s.sync()
    assert s.value("colours/tier_2") is None                              # removed, so it cannot come back
    for t in (1, 2, 3, 4, 5):                                             # reset the shared singletons for later tests
        tg._AUTH_TIER_COLORS[t].setNamedColor(ts.fill_colour(t))
    cd.load_and_apply_saved_colours()
    assert tg._AUTH_TIER_COLORS[2].name().lower() == QColor(ts.fill_colour(2)).name().lower()
    assert tg._AUTH_TIER_COLORS[3].name().lower() == QColor(ts.fill_colour(3)).name().lower()
    s.remove("colours")
    tg._AUTH_TIER_COLORS[5].setNamedColor(ts.fill_colour(5))


# ── B: spider tier chip upper right ───────────────────────────────────────────────────────────────────────────────

def _spider(W=340, H=260, tier=2):
    import test_spider_interactive as T
    from fillet.gui.spider_widget import SpiderGraphWidget
    w = SpiderGraphWidget()
    w.setMinimumHeight(0)
    w.setMaximumHeight(16777215)
    w.resize(QSize(W, H))
    m = T.base(blank_rate_ratio=0.5, negative_weighted_reads=12.0)
    m["authenticity_tier"] = tier
    w.set_node(m, "taxon", T.make_context(has_negative_control=True))
    return w


@pytest.mark.parametrize("W,H", [(340, 260), (260, 220), (200, 200), (180, 180)])
def test_tier_chip_geometry_upper_right_clear_of_header_and_spokes(W, H):
    w = _spider(W, H)
    chip = w._tier_chip_rect(float(W))
    if chip is None:                       # too narrow for a chip beside RELIC C A: nothing is drawn at all
        assert W < 200
        return
    assert 0 <= chip.left() and chip.right() <= W and 0 <= chip.top() and chip.bottom() <= H
    assert chip.center().x() > W / 2 and chip.top() < 10                      # upper right
    hl = w._header_layout(float(W))
    assert chip.left() > hl["rect_a"].right()                                 # right of the C/A numbers (upper left)
    assert chip.left() > hl["rect_c"].right()
    if hl["eco"] is not None:
        assert hl["eco"][2].right() <= chip.left() + 0.5
    cx, cy, R = w._geometry(W, H)
    # the chip lies above every spoke/label: the chart's top label starts below the header band
    assert chip.bottom() <= 44 + 0.5
    assert w.hit_test(chip.center()) == "tier"


def test_tier_chip_paints_the_tier_colour_not_in_the_centre():
    from fillet import tier_symbols as ts
    for tier in (1, 2, 3, 5):
        w = _spider(340, 260, tier)
        img = w.grab().toImage()
        chip = w._tier_chip_rect(340.0)
        want = QColor(ts.fill_colour(tier))
        # find the symbol fill somewhere in the chip row 1: sample a small window left part of the chip
        found = False
        for dx in range(-6, 7):
            for dy in range(-5, 6):
                px = QColor(img.pixel(int(chip.left() + 14 + dx), int(chip.top() + 9 + dy)))
                if abs(px.red() - want.red()) < 6 and abs(px.green() - want.green()) < 6 and abs(px.blue() - want.blue()) < 6:
                    found = True
        assert found, tier
        # the exact centre of the chart no longer carries the tier symbol colour (it is spokes only)
        cx, cy, _R = w._geometry(340, 260)
        c = QColor(img.pixel(int(cx), int(cy)))
        assert not (abs(c.red() - want.red()) < 6 and abs(c.green() - want.green()) < 6 and abs(c.blue() - want.blue()) < 6 and tier in (1, 2))


def test_multi_selection_has_no_chip():
    import test_spider_interactive as T
    from fillet.gui.spider_widget import SpiderGraphWidget
    from fillet.authenticity_spokes import SpokeContext
    w = SpiderGraphWidget()
    w.setMinimumHeight(0)
    w.resize(340, 240)
    w.set_nodes([T.base(), T.base(hard_reads=300)], SpokeContext())
    assert w._tier_chip_rect(340.0) is None


# ── C: tree Damage colour == Damage spoke ─────────────────────────────────────────────────────────────────────────

def _dmg_metrics(ct, n, interior=0.01):
    return {"terminus_ct_5p": ct, "terminus_ga_3p": ct, "terminus_ct_n": n, "terminus_ga_n": n,
            "interior_ct_rate": interior, "interior_ga_rate": interior, "hard_reads": 500, "direct_hard_reads": 500,
            "cumulative_hard_reads": 500}


def test_tree_damage_colour_is_the_spoke_zone_colour():
    from fillet.gui import tree_graphics as tg
    from fillet.gui.spider_widget import _zone_solid, _C_NA
    from fillet.authenticity_spokes import SpokeContext, metrics_to_values, is_na
    ctx = SpokeContext()
    tg.set_spoke_context(ctx)
    try:
        for ct, n in ((0.20, 4000), (0.08, 4000), (0.04, 4000), (0.025, 4000), (0.012, 4000), (0.0, 4000)):
            m = _dmg_metrics(ct, n)
            node = SimpleNamespace(reads=500, data={"metrics": m})
            v = metrics_to_values(m, ctx)[0]
            assert not is_na(v)
            assert tg._metric_color(node, "damage").name() == _zone_solid(v).name(), (ct, v)
        # not assessable (< 20 terminal observations): neutral grey, NEVER the red of an assessed zero excess
        m_na = _dmg_metrics(0.0, 5)
        assert is_na(metrics_to_values(m_na, ctx)[0])
        node_na = SimpleNamespace(reads=500, data={"metrics": m_na})
        assert tg._metric_color(node_na, "damage").name() == _C_NA.name()
        node_red = SimpleNamespace(reads=500, data={"metrics": _dmg_metrics(0.0, 4000)})
        assert tg._metric_color(node_red, "damage").name() == _zone_solid(0.0).name()
        assert _C_NA.name() != _zone_solid(0.0).name()
        # file without stored counts and no damage reads at all (e.g. the old Leopardus pardalis row): N/A, grey
        node_old = SimpleNamespace(reads=50, data={"metrics": {"terminus_ct_5p": 0.0, "mean_damage_score": 0.0,
                                                               "direct_hard_reads": 50}})
        assert tg._metric_color(node_old, "damage").name() == _C_NA.name()
        # UDG-treated library: not assessable
        tg.set_spoke_context(SpokeContext(udg_treatment="full"))
        assert tg._metric_color(SimpleNamespace(reads=500, data={"metrics": _dmg_metrics(0.2, 4000)}), "damage").name() == _C_NA.name()
    finally:
        tg.set_spoke_context(None)


def test_damage_legend_quotes_the_spoke_thresholds_and_has_a_grey_row():
    from fillet.gui.main_window import ColorLegendPanel
    from fillet.authenticity_spokes import damage_zone_excess_cuts, damage_legend_rows
    panel = ColorLegendPanel()
    panel.set_color_mode("damage")
    txt = panel._text.toPlainText()
    assert "Damage not assessable" in txt and "UDG" in txt
    assert "Strong damage: excess >= 5%" in txt and "Very low or no excess: < 1%" in txt
    assert "Damage spoke" in txt
    cuts = dict(damage_zone_excess_cuts("whole_read"))
    assert math.isclose(cuts[0.8], 0.05) and math.isclose(cuts[0.2], 0.01) and math.isclose(cuts[0.4], 0.02)
    loc = dict(damage_zone_excess_cuts("local"))
    assert math.isclose(loc[0.8], 0.015) and math.isclose(loc[0.2], 0.0025)
    assert any("1.5%" in lbl for _k, lbl in damage_legend_rows("local"))
    assert "pooled C->T 5' >= 10%" not in txt                     # the old absolute-rate scale is gone


def test_damage_label_is_the_excess_not_the_raw_rate():
    from fillet.authenticity_spokes import SPOKE_DOCS
    assert "that excess" in SPOKE_DOCS["Damage"] and "not the raw C->T rate" in SPOKE_DOCS["Damage"]


# ── E: simulation-truth labels ────────────────────────────────────────────────────────────────────────────────────

def test_simulation_labels_are_self_explanatory_and_keys_unchanged():
    from fillet.gui.main_window import FilletMainWindow, SIM_LABEL_PIE, SIM_LABEL_FLAT
    w = FilletMainWindow()
    try:
        w._settings = QSettings(str(Path(os.environ["XDG_CONFIG_HOME"]) / "e.ini"), QSettings.IniFormat)
        combo = w._color_by_combo
        i, j = combo.findData("simulation"), combo.findData("simulation_flat")
        assert i >= 0 and j >= 0
        assert combo.itemText(i) == SIM_LABEL_PIE == "Simulation truth (pie per node)"
        assert combo.itemText(j) == SIM_LABEL_FLAT == "Simulation truth (dominant outcome)"
        assert "pie" in (combo.itemData(i, Qt.ToolTipRole) or "") or "No simulation" in (combo.itemData(i, Qt.ToolTipRole) or "")
        assert (combo.itemData(j, Qt.ToolTipRole) or "")
        w._legend_panel.set_color_mode("simulation_flat")
        assert "Simulation truth (dominant outcome)" in w._legend_panel._text.toPlainText()
        w._legend_panel.set_color_mode("simulation")
        assert "Simulation truth (pie per node)" in w._legend_panel._text.toPlainText()
    finally:
        w.close()
        w.deleteLater()


# ── F: path fields never select-all / copy ────────────────────────────────────────────────────────────────────────

def _guarded_edit(text="/old/path/from/before"):
    from fillet.gui.path_edit_guard import guard_path_edit
    e = QLineEdit()
    e.resize(300, 24)
    e.show()
    e.setText(text)
    guard_path_edit(e)
    QApplication.processEvents()
    return e


def _pump():
    for _ in range(5):
        QApplication.processEvents()


def test_focus_click_right_click_do_not_select_or_copy():
    from qtpy.QtTest import QTest
    cb = QGuiApplication.clipboard()
    cb.setText("FROM_TERMINAL")
    e = _guarded_edit()
    e.clearFocus()
    # keyboard focus (Qt selects everything for Tab focus): the guard undoes it
    e.setFocus(Qt.TabFocusReason)
    _pump()
    assert not e.hasSelectedText()
    e.setFocus(Qt.ShortcutFocusReason)
    _pump()
    assert not e.hasSelectedText()
    QTest.mouseClick(e, Qt.LeftButton, Qt.NoModifier, QPoint(20, 12))
    _pump()
    assert not e.hasSelectedText()
    assert cb.text() == "FROM_TERMINAL"
    QTest.mousePress(e, Qt.RightButton, Qt.NoModifier, QPoint(20, 12))
    QTest.mouseRelease(e, Qt.RightButton, Qt.NoModifier, QPoint(20, 12))
    _pump()
    for w in QApplication.topLevelWidgets():
        if w.metaObject().className() == "QMenu" and w.isVisible():
            w.close()
    assert not e.hasSelectedText()
    assert cb.text() == "FROM_TERMINAL"
    e.close()


def test_ctrl_v_pastes_clipboard_at_cursor_and_replaces_only_a_user_selection():
    cb = QGuiApplication.clipboard()
    cb.setText("NEW")
    e = _guarded_edit("abcdef")
    e.setCursorPosition(3)
    QApplication.sendEvent(e, QKeyEvent(QEvent.KeyPress, Qt.Key_V, Qt.ControlModifier, "v"))
    assert e.text() == "abcNEWdef"
    e.setSelection(0, 3)                                   # a selection the user made
    QApplication.sendEvent(e, QKeyEvent(QEvent.KeyPress, Qt.Key_V, Qt.ControlModifier, "v"))
    assert e.text() == "NEWNEWdef"
    assert cb.text() == "NEW"
    e.selectAll()                                          # Ctrl+A / explicit select-all still works
    assert e.selectedText() == e.text()
    e.close()


def test_open_dialog_path_lines_are_guarded_and_paste_the_clipboard():
    from qtpy.QtCore import QTimer
    from qtpy.QtWidgets import QComboBox, QFileDialog
    from fillet.gui.main_window import _open_file_with_path_bar
    cb = QGuiApplication.clipboard()
    cb.setText("/fresh/from/terminal")
    out = {}

    def probe():
        dlg = next(w for w in QApplication.topLevelWidgets() if isinstance(w, QFileDialog))
        edits = dlg.findChildren(QLineEdit)
        out["guarded"] = [bool(le.property("fillet_path_guard")) for le in edits]
        le = dlg.findChildren(QComboBox)[0].lineEdit()
        le.setText("/old/path")
        le.setFocus(Qt.TabFocusReason)
        _pump()
        out["sel"] = le.hasSelectedText()
        le.setCursorPosition(len(le.text()))
        QApplication.sendEvent(le, QKeyEvent(QEvent.KeyPress, Qt.Key_V, Qt.ControlModifier, "v"))
        out["text"] = le.text()
        out["clip"] = cb.text()
        dlg.reject()

    QTimer.singleShot(300, probe)
    _open_file_with_path_bar(None, "Open", "/tmp", "All (*)")
    assert out["guarded"] and all(out["guarded"])
    assert out["sel"] is False
    assert out["text"] == "/old/path/fresh/from/terminal"
    assert out["clip"] == "/fresh/from/terminal"


def test_no_programmatic_select_all_in_path_fields():
    """Path-field sources never call selectAll() (search boxes may, on an explicit Ctrl+F)."""
    for rel in ("gui/path_edit_guard.py", "gui/launch_wizard/widgets/path_field.py"):
        assert ".selectAll()" not in (SRC / rel).read_text(encoding="utf-8"), rel
    txt = (SRC / "gui/path_edit_guard.py").read_text(encoding="utf-8")
    assert "clipboard().setText" not in txt
