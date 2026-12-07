"""1.1.1 Coverage tab redesign (offscreen): rows use the full height, a legend for every drawn element, hover tooltips,
a dedicated right-hand depth-chart column aligned with the rows, the read count in the left column, three draggable /
scrollable columns, and zero / one / many references."""
import random
import subprocess

import pytest

pytest.importorskip("qtpy")
from qtpy.QtCore import QPointF, QSettings  # noqa: E402
from qtpy.QtWidgets import QApplication, QGraphicsRectItem, QGraphicsTextItem  # noqa: E402

from fillet.gui import coverage_panel as cp  # noqa: E402

_app = QApplication.instance() or QApplication([])


def _subjects(n, seed=5, first_len=16460):
    rnd = random.Random(seed)
    out = []
    for i in range(n):
        slen = first_len if i == 0 else rnd.choice([1140, 2800, 8200, 5200])
        ivs = []
        for k in range(rnd.randint(30, 120) if i else 400):
            a = rnd.randint(1, slen - 100)
            ivs.append({"a": a, "b": a + rnd.randint(35, 75), "posterior": rnd.choice([0.97, 0.8, 0.6, 0.3]),
                        "read_id": f"r{i}_{k}"})
        out.append({"subject_id": f"NC_{i:06d}.1", "name": f"Urocitellus parryii reference {i}", "slen": slen,
                    "intervals": ivs})
    return out


METRICS = {"stack_concentration": 0.01, "coverage_gini": 0.91, "max_stack_depth": 643, "top_locus_fraction": 1.0,
           "best_reference_breadth": 0.95, "stacking_status": "", "flags": []}


def _panel(n, w=1500, h=520, metrics=None):
    p = cp.CoveragePanel()
    p.resize(w, h)
    p.show()
    for _ in range(3):
        _app.processEvents()
    subs = _subjects(n)
    p._taxon_name = "Urocitellus parryii"
    p._node_metrics = dict(metrics if metrics is not None else METRICS)
    p._on_loaded({"subjects": subs, "all_subjects": subs, "total_reads": sum(len(s["intervals"]) for s in subs)})
    for _ in range(4):
        _app.processEvents()
    return p


def _texts(scene):
    return [i for i in scene.items() if isinstance(i, QGraphicsTextItem)]


# ── (a) rows / bars use the full row height ────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("row_h", [96, 120, 190, 240])
def test_row_layout_fills_the_row(row_h):
    lay = cp.row_layout(row_h)
    assert lay["plot_fraction"] >= 0.78           # depth graph + read track take (nearly) the whole row
    assert lay["track_h"] >= 12                   # (2026-12-04: slim read track; the depth graph is the emphasis)
    assert lay["scale_y"] + lay["scale_h"] <= row_h + 0.01      # nothing falls out of the row
    assert lay["dens_y"] + lay["dens_h"] <= lay["track_y"]


def test_old_layout_left_most_of_the_row_empty():
    """Documents what the redesign fixes: in 14de461 the read track was 16 px of a 90 px row (18%)."""
    try:
        src = subprocess.check_output(["git", "-C", str(__import__("pathlib").Path(cp.__file__).parents[3]), "show",
                                       "14de461:src/fillet/gui/coverage_panel.py"], stderr=subprocess.DEVNULL).decode()
    except Exception:
        pytest.skip("git history not available")
    import re
    old_track = int(re.search(r"^_TRACK_H\s*=\s*(\d+)", src, re.M).group(1))
    old_row = int(re.search(r"^_ROW_H\s*=\s*(\d+)", src, re.M).group(1))
    assert old_track / old_row < 0.2                                       # the old read track: 18% of the row
    assert "def row_layout" not in src
    assert cp.row_layout(cp._ROW_H)["track_fraction"] > 0.12              # the new layout (a function the old code lacks)


def test_drawn_read_bars_and_rows_fill_the_height():
    v = cp.CoverageGraphicsView()
    v.load_coverage(_subjects(3), "T")
    row_h = v._row_h
    lay = cp.row_layout(row_h)
    bars = [i for i in v._scene.items() if isinstance(i, QGraphicsRectItem) and i.toolTip().startswith("Read ")]
    assert bars
    for b in bars[:50]:
        assert b.rect().height() == pytest.approx(lay["track_h"], abs=0.01)
    assert lay["track_h"] / row_h >= 0.1 and lay["track_h"] < lay["dens_h"]
    # the depth graph bars scale up to the depth-graph height
    dens = [i for i in v._scene.items() if isinstance(i, QGraphicsRectItem) and i.toolTip().startswith("Depth ")]
    assert dens and max(d.rect().height() for d in dens) <= lay["dens_h"] + 0.01
    assert max(d.rect().height() for d in dens) >= 0.5 * lay["dens_h"]


def test_auto_row_height_uses_the_dock_and_user_choice_overrides():
    v = cp.CoverageGraphicsView()
    v.resize(1200, 700)
    v.show()
    _app.processEvents()
    assert v.row_height(1) > v.row_height(6)                # few rows grow into the dock
    assert v.row_height(1) <= cp._ROW_H_MAX
    assert v.row_height(60) == v.min_row_height()           # many rows: minimum height, they scroll
    v.set_row_height(190)
    assert v.row_height(6) == 190
    v.set_row_height(10)                                    # never smaller than the text needs
    assert v.row_height(6) == v.min_row_height()


# ── (b) legend: every drawn element, tooltips ──────────────────────────────────────────────────────────────────────

_DRAWN_TO_LEGEND_KEY = {
    "Read ": "post_high",              # read bars (and their four colour classes below)
    "Depth ": "depth_bar",
    "Grey band": "band",
    "Dashed line": "mean_line",
    "Dotted line": "one_x",
    "Gap:": "gap",
    "Reference sequence": "lane",
    "Scale bar": "scale",
    "Summary track": "summary_area",
    "Read stripe": "summary_stripe",
    "Alignment window": "window",
}


def test_legend_has_an_entry_for_every_drawn_element():
    keys = {e["key"] for e in cp.legend_entries()}
    for k in ("post_high", "post_moderate", "post_low", "post_vlow", "depth_bar", "band", "mean_line", "one_x", "gap",
              "lane", "scale", "summary_area", "summary_stripe", "depth_chart", "window", "damage_note"):
        assert k in keys, k
    v = cp.CoverageGraphicsView()
    v.load_coverage(_subjects(2), "T")
    v.highlight_window("NC_000000.1", 10, 400, scroll=False)
    tips = [i.toolTip() for sc in (v._scene, v._right_scene) for i in sc.items() if i.toolTip()]
    for prefix, key in _DRAWN_TO_LEGEND_KEY.items():
        assert any(t.startswith(prefix) for t in tips), f"nothing drawn for {prefix!r}"
        assert key in keys
    assert any("covered at depth" in t for t in tips)          # the right-hand bars -> 'depth_chart'
    for e in cp.legend_entries():
        assert e.get("tip") and e["text"]


def test_legend_widget_wraps_never_overlaps_and_has_hover_tips():
    lg = cp.CoverageLegend()
    for width in (1800, 900, 420):
        items, h = lg.layout_items(width)
        assert h > 0
        rects = [(r, e) for r, e in items]
        assert len(rects) == len(cp.legend_entries())
        for r, _e in rects:
            assert r.left() >= 0 and r.right() <= width + 1
        for i, (a, _) in enumerate(rects):
            for b, _ in rects[i + 1:]:
                assert not a.intersects(b) or a.intersected(b).width() < 1 or a.intersected(b).height() < 1
        for r, e in rects:
            lg.resize(width, int(h))
            assert lg.tooltip_at(r.center()) == (e.get("tip") or e["text"])
    assert lg.needed_height(420) > lg.needed_height(1800)
    # every colour class and the depth-chart / summary / gap entries are present with a swatch kind
    kinds = {e["key"]: e["kind"] for e in lg.entries()}
    assert kinds["post_vlow"] == "swatch" and kinds["gap"] == "gap" and kinds["depth_chart"] == "depthbar"


def test_hover_tooltips_for_bars_depth_summary_and_right_column():
    p = _panel(3)
    v, rv = p._view, p._right_view
    row_y = v._row_ys[0]
    row_h = v._row_h
    lay = cp.row_layout(row_h)
    # a read bar
    bar = next(i for i in v._scene.items() if isinstance(i, QGraphicsRectItem) and i.toolTip().startswith("Read "))
    pos = v.mapFromScene(bar.rect().center() + bar.pos())
    assert v.tooltip_at(pos).startswith("Read ")
    # a depth bar
    d = next(i for i in v._scene.items() if isinstance(i, QGraphicsRectItem) and i.toolTip().startswith("Depth "))
    r = d.rect()
    assert "×" in d.toolTip()
    assert v.tooltip_at(v.mapFromScene(QPointF(r.center().x(), r.bottom() - 0.5))).startswith(("Depth", "Grey", "Dashed", "Dotted"))
    # the summary track (above the first row)
    sp = v.mapFromScene(QPointF(cp._MID_PAD + 200, cp._AXIS_H + 2 + cp._SUMM_H / 2.0))
    assert v.tooltip_at(sp)
    # a right-column bar
    rb = next(i for i in v._right_scene.items() if isinstance(i, QGraphicsRectItem) and "covered at depth" in i.toolTip())
    t = rv.tooltip_at(rv.mapFromScene(rb.rect().center()))
    assert "covered at depth" in t and "≥" in t
    # left column row background
    lb = rv  # noqa: F841
    assert row_y > 0 and lay["track_h"] > 0
    p.close()


def test_view_tooltips_go_through_the_tooltip_manager(monkeypatch):
    from qtpy.QtCore import QEvent, QPoint
    from qtpy.QtGui import QHelpEvent
    shown = []
    from fillet.gui import tooltip_manager as tm
    monkeypatch.setattr(tm, "show_text", lambda pos, text, widget=None: shown.append(text))
    v = cp.CoverageGraphicsView()
    v.resize(900, 400)
    v.show()
    v.load_coverage(_subjects(1), "T")
    bar = next(i for i in v._scene.items() if isinstance(i, QGraphicsRectItem) and i.toolTip().startswith("Read "))
    pos = v.mapFromScene(bar.rect().center())
    ev = QHelpEvent(QEvent.ToolTip, pos, v.viewport().mapToGlobal(pos))
    assert v.viewportEvent(ev) is True
    assert shown and shown[0].startswith("Read ")
    v.close()


# ── (c) right column: fixed width, aligned with rows ───────────────────────────────────────────────────────────────

def test_right_column_has_fixed_readable_width_and_aligns_with_rows():
    widths = []
    for w in (1900, 1300):
        p = _panel(5, w=w, h=620)
        widths.append(p._right_view.viewport().width() + p._right_view.verticalScrollBar().width())
        v = p._view
        assert len(v._row_ys) == 5
        for y in v._row_ys:
            # right-column bars of this row lie inside the row's band; there is one chart per row (3 bars + 3 labels)
            bars = [i for i in v._right_scene.items() if isinstance(i, QGraphicsRectItem) and "covered at depth" in i.toolTip()
                    and y - 0.5 <= i.rect().top() and i.rect().bottom() <= y + v._row_h + 0.5]
            assert len(bars) >= 6                         # background + foreground bar for each of >=1x, >=3x, >=10x
            labels = [i for i in _texts(v._right_scene) if y <= i.pos().y() <= y + v._row_h and i.toPlainText().startswith("≥")]
            assert len(labels) == 3
            left_txt = [i for i in _texts(v._left_scene) if y <= i.pos().y() <= y + v._row_h]
            assert left_txt                                # the row's details sit at the same y
        p.close()
    assert abs(widths[0] - widths[1]) <= 4, widths          # the same width at 1900 and 1300: the middle absorbs the change
    assert cp._MIN_RIGHT_W <= widths[0] <= cp._RIGHT_COL_W + 30
    # charts are real size: bar width >= 100 px, bar height >= 6 px
    p = _panel(2, w=1500)
    bars = [i for i in p._view._right_scene.items() if isinstance(i, QGraphicsRectItem) and "covered at depth" in i.toolTip()]
    assert max(b.rect().width() for b in bars) >= 100 and min(b.rect().height() for b in bars) >= 6
    p.close()


def test_read_count_moved_to_the_left_column():
    p = _panel(2)
    v = p._view
    left = [t.toPlainText() for t in _texts(v._left_scene)]
    assert any(t.endswith(" reads") and t[0].isdigit() for t in left), left
    for scene in (v._scene, v._right_scene):
        assert not [t for t in _texts(scene) if t.toPlainText().strip().endswith(("reads", "read"))]
    # all the per-reference details are in the left column
    joined = "\n".join(left)
    for needle in ("mean depth", "bases ≥1×", "longest gap", "cov=", "bp"):
        assert needle in joined
    p.close()


# ── (d) three columns, splitters, scroll bars, QSettings ───────────────────────────────────────────────────────────

def test_three_column_splitter_scrollbars_and_remembered_sizes():
    st = QSettings("TackleBox", "Fillet")
    st.remove("coverage/col_widths")
    p = _panel(4, w=1500)
    sp = p._splitter
    assert sp.count() == 3 and not sp.childrenCollapsible()
    assert sp.handle(1) is not None and sp.handle(2) is not None
    sizes = sp.sizes()
    assert sizes[0] >= cp._MIN_LEFT_W and sizes[2] >= cp._MIN_RIGHT_W and sizes[1] > sizes[0]
    sp.setSizes([420, sizes[1] - 100, sizes[2] - 100 + 100 - 0])
    p._on_splitter_moved()
    saved = str(QSettings("TackleBox", "Fillet").value("coverage/col_widths"))
    assert "," in saved and int(saved.split(",")[0]) >= 400
    p.close()
    p2 = cp.CoveragePanel()
    assert p2._saved_cols is not None and p2._saved_cols[0] >= 400
    st.remove("coverage/col_widths")
    # each column scrolls: the right view always has the shared vertical bar; a narrow column gets a horizontal bar
    from qtpy.QtCore import Qt
    assert p._right_view.verticalScrollBarPolicy() == Qt.ScrollBarAlwaysOn           # the one shared vertical bar
    assert p._left_view.verticalScrollBarPolicy() == Qt.ScrollBarAlwaysOff
    assert p._view.verticalScrollBarPolicy() == Qt.ScrollBarAlwaysOff
    for v in (p._left_view, p._view, p._right_view):
        assert v.horizontalScrollBarPolicy() == Qt.ScrollBarAsNeeded                  # a narrow column scrolls sideways


def test_vertical_scroll_is_shared_between_the_columns_and_many_references_scroll():
    p = _panel(55, w=1500, h=520)
    v = p._view
    assert len(v._row_ys) == 55
    assert v._row_h == v.min_row_height()                    # many references: minimum height, scrolling
    assert p._right_view.verticalScrollBar().maximum() > 0
    p._right_view.verticalScrollBar().setValue(500)
    assert v.verticalScrollBar().value() == 500 == p._left_view.verticalScrollBar().value()
    v.verticalScrollBar().setValue(120)
    assert p._left_view.verticalScrollBar().value() == 120 == p._right_view.verticalScrollBar().value()
    p.close()


def test_summary_box_help_and_interpretation_texts():
    p = _panel(2)
    assert not p._score_help.isHidden() and not p._stack_help.isHidden()
    assert "different quantities" in p._score_help.toolTip()
    assert "concentration" in p._stack_help.toolTip() and "gini" in p._stack_help.toolTip()
    txt = p._interp_label.text()
    assert "Stacking not flagged" in txt and "spoke" in txt
    assert "Project metrics" in p._canon_metrics_label.text()
    p.close()
    p = _panel(2, metrics=dict(METRICS, stacking_status="stacking_present_but_supported"))
    assert "Stacking present" in p._interp_label.text()
    p.close()
    assert cp.stacking_interpretation({}) == ""


def test_summary_toggle_row_choice_and_font_buttons_still_work():
    st = QSettings("TackleBox", "Fillet")
    p = _panel(3)
    p._btn_top.setChecked(False)
    assert p._legend_scroll.isHidden() and p._stats_scroll.isHidden()
    p._btn_top.setChecked(True)
    assert not p._legend_scroll.isHidden()
    p._row_combo.setCurrentIndex(3)                           # "tall" = 190
    p._row_combo_activated()
    assert p._view._row_h == 190
    p._font_bigger()
    assert p._view._font_scale > 1.0 and p._view._row_ys
    p._font_smaller()
    assert p._limit_bar.all_btn is not None and p._limit_bar.combo.count() >= 3
    st.remove("coverage/row_height")
    st.remove("coverage/show_top")
    p.close()


def test_horizontal_zoom_still_scales_only_the_middle_column():
    from qtpy.QtCore import QPoint, QPointF, Qt
    from qtpy.QtGui import QWheelEvent
    p = _panel(2)
    v = p._view
    ev = QWheelEvent(QPointF(100, 50), QPointF(100, 50), QPoint(0, 0), QPoint(0, 120), Qt.NoButton, Qt.ControlModifier,
                     Qt.NoScrollPhase, False)
    v.wheelEvent(ev)
    assert v.transform().m11() > 1.0
    assert p._left_view.transform().m11() == pytest.approx(1.0)
    p.close()


# ── zero / one / many references; export ───────────────────────────────────────────────────────────────────────────

def test_no_coverage_data_and_clear():
    p = _panel(0)
    assert p._view._row_ys == []
    assert any("No coverage data" in t.toPlainText() for t in _texts(p._view._scene))
    assert p._score_badge.isHidden() and p._score_help.isHidden()
    p.clear()
    assert p._interp_label.isHidden() and p._stack_help.isHidden()
    assert p._view._last_subjects is None and not p._view._scene.items()
    p.close()


def test_single_reference_row():
    p = _panel(1)
    v = p._view
    assert len(v._row_ys) == 1
    assert v._row_h >= v.min_row_height()
    assert len(v._scene.items()) > 50
    p.close()


def test_export_png_and_svg_include_legend_and_all_three_columns(tmp_path):
    p = _panel(3)
    sc = p._view.build_export_scene()
    assert sc is not p._view._scene
    lw, tw, rw = p._view._col_widths()
    assert sc.sceneRect().width() >= lw + tw + rw
    assert any(isinstance(i, cp._LegendItem) for i in sc.items())
    names = [t.toPlainText() for t in _texts(sc)]
    assert any(n.startswith("mean depth") for n in names)             # left column
    assert any(n.startswith("≥10×") for n in names)                   # right column
    assert any(n.startswith("Project metrics") for n in names)        # summary lines under the legend
    png, svg = tmp_path / "c.png", tmp_path / "c.svg"
    p.export_png(str(png))
    p.export_png(str(svg), theme="dark")
    assert png.stat().st_size > 2000
    s = svg.read_text(encoding="utf-8")
    assert "depth per bin" in s and "posterior" in s and "bases covered" in s
    p.close()


def test_overlay_view_still_renders_in_three_columns():
    from qtpy.QtGui import QColor
    v = cp.CoverageGraphicsView()
    v.load_coverage_multi([("Node A", QColor("#ff8800"), _subjects(2)), ("Node B", QColor("#00aaff"), [])])
    assert len(v._row_ys) == 2
    assert any("No coverage data for this node" in t.toPlainText() for t in _texts(v._left_scene))
    assert any(t.toPlainText().startswith("≥10×") for t in _texts(v._right_scene))
    v.refresh_theme()
    assert len(v._row_ys) == 2
