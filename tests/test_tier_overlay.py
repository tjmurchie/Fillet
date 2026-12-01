"""Tier-symbol overlay on the Analyze charts: option parsing and QSettings round trip, overlay geometry, and the
AnalysisPanel toggle (default OFF), size / intensity / outline / tier-filter controls, and the Quick chart entry."""
from __future__ import annotations

import pytest

from fillet import tier_overlay as to

qtpy = pytest.importorskip("qtpy")
from qtpy.QtCore import QSettings  # noqa: E402
from qtpy.QtGui import QColor  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    yield QApplication.instance() or QApplication([])


def _node(taxid, name, tier, reads, by=None):
    by = by if by is not None else {}
    return {"taxid": taxid, "name": name, "rank": "species",
            "metrics": {"hard_reads": reads, "direct_hard_reads": reads, "authenticity_tier": tier,
                        "mean_damage_score": 0.1, "best_reference_breadth": 0.3, "by_sample": by}, "children": []}


def _nodes():
    return [
        _node("10", "Alpha", 1, 500, {"S1": {"hard_reads": 300, "authenticity_tier": 1},
                                     "S2": {"hard_reads": 200, "authenticity_tier": 3}}),
        _node("11", "Beta", 3, 40, {"S1": {"hard_reads": 40}, "S2": {"hard_reads": 0}}),   # S1 has no per-sample tier
        _node("12", "Gamma", 0, 9, {"S1": {"hard_reads": 0}, "S2": {"hard_reads": 9, "authenticity_tier": 0}}),
        _node("13", "Delta", None, 5, {"S1": {"hard_reads": 5}, "S2": {"hard_reads": 0}}),
    ]


def _mat():
    return [[300, 200], [40, 0], [0, 9], [5, 0]]


# ------------------------------------------------------------------------------------------ options / settings
def test_defaults_are_off_and_unchanged_for_old_settings(tmp_path):
    s = QSettings(str(tmp_path / "a.ini"), QSettings.IniFormat)
    o = to.OverlayOptions.from_settings(s)                      # nothing stored: backwards-compatible defaults
    assert o == to.OverlayOptions()
    assert (o.enabled, o.size, o.intensity, o.outline, o.tiers) == (False, 9, 100, True, frozenset(range(1, 7)))


def test_settings_round_trip_and_keys(tmp_path):
    s = QSettings(str(tmp_path / "b.ini"), QSettings.IniFormat)
    o = to.OverlayOptions(True, 14, 60, False, frozenset({1, 2, 6}))
    o.to_settings(s)
    s.sync()
    s2 = QSettings(str(tmp_path / "b.ini"), QSettings.IniFormat)
    assert to.OverlayOptions.from_settings(s2) == o
    keys = set(s2.allKeys())
    assert {"analysis/tier_overlay/enabled", "analysis/tier_overlay/size", "analysis/tier_overlay/intensity",
            "analysis/tier_overlay/outline", "analysis/tier_overlay/tiers"} <= keys
    assert s2.value("analysis/tier_overlay/tiers") == "1,2,6"


def test_garbled_settings_fall_back(tmp_path):
    s = QSettings(str(tmp_path / "c.ini"), QSettings.IniFormat)
    for k, v in (("enabled", "banana"), ("size", "huge"), ("intensity", "loud"), ("outline", "maybe"), ("tiers", "x,y")):
        s.setValue("analysis/tier_overlay/" + k, v)
    o = to.OverlayOptions.from_settings(s)
    assert o == to.OverlayOptions()
    s.setValue("analysis/tier_overlay/size", 999)
    s.setValue("analysis/tier_overlay/intensity", 1)
    o = to.OverlayOptions.from_settings(s)
    assert (o.size, o.intensity) == (to.SIZE_MAX, to.INTENSITY_MIN)
    s.setValue("analysis/tier_overlay/tiers", "")               # explicitly empty = no tier shown
    assert to.OverlayOptions.from_settings(s).tiers == frozenset()


def test_tiers_parsing():
    assert to.tiers_from_setting("0,1") == frozenset({1, 6})
    assert to.tiers_from_setting([2, "3"]) == frozenset({2, 3})
    assert to.tiers_to_setting({6, 1, 3}) == "1,3,6"


# ------------------------------------------------------------------------------------------ geometry
def test_cell_marks_heatmap_upper_right_and_per_sample_tier():
    o = to.OverlayOptions(True)
    marks = to.cell_marks(_nodes(), ["S1", "S2"], _mat(), o, y_down=True)
    got = {(round(m.x - to.CELL_OFFSET), round(m.y + to.CELL_OFFSET)): m.tier for m in marks}
    # (col, row): Alpha S1 T1, Alpha S2 T3 (per-sample), Beta S1 falls back to the taxon tier 3, Gamma S2 T0 -> T6;
    # cells with no reads and Delta (no tier at all) get nothing
    assert got == {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 2): 6}
    for m in marks:                                   # inside the cell, towards the top-right corner on screen
        col, row = round(m.x - to.CELL_OFFSET), round(m.y + to.CELL_OFFSET)
        assert col < m.x < col + 0.5 and row - 0.5 < m.y < row          # y axis inverted: smaller y = higher
        assert m.frame == "data"


def test_cell_marks_bubble_not_inverted():
    marks = to.cell_marks(_nodes(), ["S1", "S2"], _mat(), to.OverlayOptions(True), y_down=False)
    m = next(m for m in marks if m.tier == 6)
    assert (m.x, m.y) == (1 + to.CELL_OFFSET, 2 + to.CELL_OFFSET)


def test_tier_filter_applies_to_marks():
    o = to.OverlayOptions(True, tiers=frozenset({1}))
    marks = to.cell_marks(_nodes(), ["S1", "S2"], _mat(), o, y_down=True)
    assert [m.tier for m in marks] == [1]
    assert to.row_marks(_nodes(), o) and [m.tier for m in to.row_marks(_nodes(), o)] == [1]
    assert to.cell_marks(_nodes(), ["S1", "S2"], _mat(), to.OverlayOptions(True, tiers=frozenset()), y_down=True) == []


def test_row_and_point_marks():
    o = to.OverlayOptions(True, size=10)
    rows = to.row_marks(_nodes(), o)
    assert [(m.y, m.tier, m.frame) for m in rows] == [(0, 1, "axes_x"), (1, 3, "axes_x"), (2, 6, "axes_x")]
    assert all(m.dx_pt < 0 for m in rows)                       # just inside the right edge
    pts = to.point_marks(_nodes(), [1, 2, 3, 4], [0.1, 0.2, 0.3, 0.4], o)
    assert [(m.x, m.y, m.tier) for m in pts] == [(1.0, 0.1, 1), (2.0, 0.2, 3), (3.0, 0.3, 6)]
    assert all(m.dx_pt < 0 < m.dy_pt for m in pts)              # up and to the left of the point
    big = to.point_marks(_nodes(), [1, 2, 3, 4], [0, 0, 0, 0], to.OverlayOptions(True, size=24))
    assert abs(big[0].dx_pt) > abs(pts[0].dx_pt)                # offset grows with the symbol size


def test_draw_marks_size_alpha_and_outline():
    from matplotlib.figure import Figure
    fig = Figure()
    ax = fig.add_subplot(111)
    ax.set_xlim(-1, 3)
    ax.set_ylim(3, -1)
    o = to.OverlayOptions(True, size=12, intensity=50, outline=False)
    n = to.draw_marks(ax, to.cell_marks(_nodes(), ["S1", "S2"], _mat(), o, y_down=True), o)
    assert n == 4
    cols = [c for c in ax.collections if c.get_gid() == "tier_overlay"]
    assert len(cols) == 4
    filled = [c for c in cols if len(c.get_facecolor())]
    assert all(abs(c.get_alpha() - 0.5) < 1e-9 for c in cols)
    poly = [c for c in cols if c.get_edgecolor().shape[0] == 0 or c.get_edgecolor()[0][3] == 0]
    assert len(poly) >= 3                                       # outline off: the three polygons have no edge
    o2 = o.with_(outline=True, size=20)
    ax2 = Figure().add_subplot(111)
    to.draw_marks(ax2, [to.Mark(0, 0, 1)], o2)
    c = ax2.collections[0]
    assert tuple(c.get_edgecolor()[0][:3]) == (0.0, 0.0, 0.0)
    assert c.get_sizes()[0] == pytest.approx(20 ** 2)


# ------------------------------------------------------------------------------------------ the panel
@pytest.fixture
def panel(tmp_path):
    from fillet.gui.analysis_panel import AnalysisPanel
    p = AnalysisPanel()
    p._overlay_settings = QSettings(str(tmp_path / "panel.ini"), QSettings.IniFormat)   # never touch the user's settings
    p._overlay_opts = to.OverlayOptions()
    p._sync_overlay_controls()
    root = {"taxid": "1", "name": "root", "rank": "no rank", "metrics": {"hard_reads": 554, "by_sample": {}},
            "children": _nodes()}
    cols = {"S1": QColor("#3498e0"), "S2": QColor("#50b840")}
    p.resize(1200, 760)
    p.show()
    p.set_data(root, ["S1", "S2"], cols)
    p.set_selection(["10", "11", "12", "13"])
    QApplication.processEvents()
    yield p
    p.close()


def _overlay_artists(p):
    n = 0
    for ax in p._fig.get_axes():
        n += len([c for c in ax.collections if c.get_gid() == "tier_overlay"])
    return n


def test_panel_default_off_and_no_overlay_artists(panel):
    assert panel.overlay_options().enabled is False
    assert panel._ov_on.isChecked() is False
    assert not panel._ov_size.isEnabled() and not panel._ov_int.isEnabled()
    panel.select_chart("Heatmap")
    assert _overlay_artists(panel) == 0


@pytest.mark.parametrize("chart,expected", [("Heatmap", 4), ("Bubble Plot", 4), ("Bar Chart", 3),
                                            ("Damage vs Reads", 3), ("Damage vs Breadth", 3), ("Pie Chart", 0)])
def test_toggle_draws_symbols_on_each_supported_chart(panel, chart, expected):
    panel.select_chart(chart)
    panel._ov_on.setChecked(True)
    QApplication.processEvents()
    assert panel.overlay_options().enabled is True
    assert panel._ov_size.isEnabled()
    assert _overlay_artists(panel) == expected
    panel._ov_on.setChecked(False)
    assert _overlay_artists(panel) == 0


def test_controls_drive_options_and_persist(panel, tmp_path):
    panel.select_chart("Heatmap")
    panel._ov_on.setChecked(True)
    panel._ov_size.setValue(15)
    panel._ov_int.setValue(55)
    panel._ov_outline.setChecked(False)
    panel._ov_tier_boxes[1].setChecked(False)
    o = panel.overlay_options()
    assert (o.enabled, o.size, o.intensity, o.outline) == (True, 15, 55, False)
    assert 1 not in o.tiers and 3 in o.tiers
    assert _overlay_artists(panel) == 3                         # the T1 cell is filtered out
    s = QSettings(str(tmp_path / "panel.ini"), QSettings.IniFormat)
    assert to.OverlayOptions.from_settings(s) == o              # persisted
    from fillet.gui.analysis_panel import AnalysisPanel
    p2 = AnalysisPanel()
    p2._overlay_settings = s
    assert p2._load_overlay_options() == o                      # and restored


def test_export_figure_carries_the_overlay(panel):
    panel.select_chart("Heatmap")
    panel._ov_on.setChecked(True)
    fig = panel._render_export_figure("light")
    assert any(c.get_gid() == "tier_overlay" for ax in fig.get_axes() for c in ax.collections)


def test_evidence_heatmap_quick_chart_turns_everything_on(panel):
    panel.select_chart("Bar Chart")
    saved_before = QSettings(panel._overlay_settings.fileName(), QSettings.IniFormat).value("analysis/tier_overlay/enabled")
    panel.show_evidence_heatmap()
    assert panel._current_chart == "Heatmap"
    assert panel.overlay_options().enabled and panel._hm_annot.isChecked() and panel._hm_tier.isChecked()
    assert _overlay_artists(panel) == 4
    assert QSettings(panel._overlay_settings.fileName(), QSettings.IniFormat).value("analysis/tier_overlay/enabled") == saved_before


def test_evidence_heatmap_export_runs_off_the_gui_thread(panel, monkeypatch):
    import threading
    from fillet import evidence_heatmap as eh
    from fillet.gui.launch_wizard.workers import wait_for_tasks
    seen = {}

    def fake(paths, prefix, **kw):
        seen["thread"] = threading.current_thread()
        seen["args"] = (list(paths), prefix)
        return {"pdf": prefix + ".pdf"}

    monkeypatch.setattr(eh, "make_evidence_heatmap", fake)
    panel._export_db_path = "/some/x.fillet"
    got = []
    panel.export_evidence_heatmap_async("/tmp/out_prefix", lambda paths, err: got.append((paths, err, threading.current_thread())))
    assert got == []                                           # returns at once: the work is not done on the caller
    assert wait_for_tasks(10.0)
    assert seen["thread"] is not threading.main_thread()       # the scan and drawing run on a worker
    assert seen["args"] == (["/some/x.fillet"], "/tmp/out_prefix")
    assert len(got) == 1 and got[0][0] == {"pdf": "/tmp/out_prefix.pdf"} and got[0][1] is None
    assert got[0][2] is threading.main_thread()                # the result is delivered on the GUI thread


def test_evidence_heatmap_export_errors_come_back_as_a_message(panel, monkeypatch):
    from fillet import evidence_heatmap as eh
    from fillet.gui.launch_wizard.workers import wait_for_tasks

    def boom(*a, **k):
        raise RuntimeError("disk full")

    monkeypatch.setattr(eh, "make_evidence_heatmap", boom)
    panel._export_db_path = "/some/x.fillet"
    got = []
    panel.export_evidence_heatmap_async("/tmp/p", lambda paths, err: got.append((paths, err)))
    assert wait_for_tasks(10.0)
    assert len(got) == 1 and got[0][0] is None and "disk full" in str(got[0][1])
    panel._export_db_path = None
    with pytest.raises(ValueError):
        panel.export_evidence_heatmap_async("/tmp/p", lambda *a: None)


def test_main_window_export_uses_the_async_path():
    import inspect
    from fillet.gui import main_window
    src = inspect.getsource(main_window.FilletMainWindow._export_evidence_heatmap_files)
    assert "export_evidence_heatmap_async" in src and "export_evidence_heatmap(path)" not in src


def test_main_window_has_quick_chart_entry():
    import inspect
    from fillet.gui import main_window
    src = inspect.getsource(main_window)
    assert '"Evidence heatmap"' in src and "_goto_evidence_heatmap" in src
