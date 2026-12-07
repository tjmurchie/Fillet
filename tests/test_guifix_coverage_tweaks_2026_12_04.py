"""2026-12-04 Coverage tab tweaks (offscreen): the 'Cov. score' badge must agree with the per-reference rows (it was 0.00 in
red while the rows showed cov=0.45: 14 near-empty same-length references diluted the length-weighted average), the
top-left summary band is compact (no blank gap under the legend), and the per-reference rows emphasise the depth graph
over a slim read track (like the Summary chart)."""
import random

import pytest

pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication, QGraphicsRectItem  # noqa: E402

from fillet.gui import coverage_panel as cp  # noqa: E402

_app = QApplication.instance() or QApplication([])

METRICS = {"stack_concentration": 0.01, "coverage_gini": 0.96, "max_stack_depth": 23, "top_locus_fraction": 1.0,
           "best_reference_breadth": 0.76, "stacking_status": "", "flags": []}


def _dicrostonyx_like(seed=3):
    """One 16 kb mitogenome holding almost every read (spread, breadth ~0.8) plus 14 same-length references that
    each hold 1-12 stray reads: the shape of the node that showed 'Cov. score 0.00'."""
    rnd = random.Random(seed)
    slen = 16341
    subs = []
    main = []
    for k in range(1679):
        a = rnd.randint(1, slen - 120)
        if rnd.random() < 0.12:          # a few gaps: avoid a start in the first/last stretches
            a = rnd.randint(1, 3000)
        main.append({"a": a, "b": a + rnd.randint(40, 90), "posterior": 0.95, "read_id": f"m{k}"})
    subs.append({"subject_id": "NC_000001.1", "name": "main", "slen": slen, "intervals": main})
    for i in range(14):
        n = rnd.randint(1, 12)
        ivs = []
        for k in range(n):
            a = rnd.randint(1, slen - 120)
            ivs.append({"a": a, "b": a + 60, "posterior": 0.9, "read_id": f"s{i}_{k}"})
        subs.append({"subject_id": f"MN{i:06d}.1", "name": f"stray {i}", "slen": slen + rnd.randint(-2, 300),
                     "intervals": ivs})
    return subs


def _panel(subs, w=1910, h=380, metrics=METRICS):
    p = cp.CoveragePanel()
    p.resize(w, h)
    p.show()
    for _ in range(3):
        _app.processEvents()
    p._taxon_name = "Dicrostonyx groenlandicus"
    p._node_metrics = dict(metrics)
    all_subs = sorted(subs, key=lambda s: len(s["intervals"]), reverse=True)
    p._on_loaded({"subjects": all_subs[:10], "all_subjects": all_subs,
                  "total_reads": sum(len(s["intervals"]) for s in subs)})
    for _ in range(5):
        _app.processEvents()
    return p


# ── 1. badge consistency ───────────────────────────────────────────────────────────────────────────────────────────

def test_aggregate_score_agrees_with_the_dominant_reference_row():
    subs = _dicrostonyx_like()
    main_score = cp._coverage_score([subs[0]])[0]
    agg, breadth, evenness = cp._coverage_score(subs)
    assert main_score > 0.2                                   # the row shows a real coverage value
    # old code (length-weighted over 15 references): ~0.003; reads-weighted: within a few hundredths of the main row
    assert agg == pytest.approx(main_score, abs=0.08)
    assert breadth > 0.5 and evenness > 0.3


def test_single_reference_score_is_unchanged_and_empty_is_zero():
    subs = _dicrostonyx_like()
    s0 = cp._coverage_score([subs[0]])
    assert s0[0] == pytest.approx(s0[1] * s0[2])
    assert cp._coverage_score([]) == (0.0, 0.0, 0.0)
    assert cp._coverage_score([{"subject_id": "x", "slen": 100, "intervals": []}]) == (0.0, 0.0, 0.0)


def test_references_with_no_reads_do_not_dilute_the_score():
    subs = _dicrostonyx_like()
    empty = [{"subject_id": f"E{i}", "name": "e", "slen": 16341, "intervals": []} for i in range(20)]
    assert cp._coverage_score(subs + empty) == cp._coverage_score(subs)


def test_badge_text_matches_row_values_not_red_zero():
    subs = _dicrostonyx_like()
    p = _panel(subs)
    txt = p._score_badge.text()
    assert txt.startswith("Cov. score ") and "(loaded reads)" in txt
    val = float(txt.split(" ")[2])
    main_score = cp._coverage_score([subs[0]])[0]
    assert val > 0.2 and abs(val - main_score) < 0.08
    assert "e03838" not in p._score_badge.styleSheet()          # not the red 'failure' colour
    p.close()


def test_badge_is_na_not_red_zero_when_no_reference_has_a_read():
    subs = [{"subject_id": "x", "name": "x", "slen": 5000, "intervals": []}]
    p = cp.CoveragePanel()
    p.resize(1500, 380)
    p.show()
    p._taxon_name = "T"
    p._on_loaded({"subjects": subs, "all_subjects": subs, "total_reads": 0})
    assert "n/a" in p._score_badge.text() and "0.00" not in p._score_badge.text()
    assert "e03838" not in p._score_badge.styleSheet()
    p.close()


# ── 2. compact top band ────────────────────────────────────────────────────────────────────────────────────────────

def test_top_band_is_compact_and_shared_by_the_three_columns():
    p = _panel(_dicrostonyx_like())
    h = p._stats_scroll.height()
    assert h == p._legend_scroll.height() == p._right_top.height()
    legend_need = p._legend.needed_height(max(100, p._legend_scroll.viewport().width() - 2))
    assert h <= legend_need + 20, (h, legend_need)             # was 114 px vs a 38 px legend at this size
    assert h <= 75
    # the stats content fits its box without a scroll bar
    assert p._stats_scroll.verticalScrollBar().maximum() == 0
    p.close()


def test_interpretation_line_moved_to_tooltips_and_exports_but_nothing_lost():
    p = _panel(_dicrostonyx_like())
    assert p._interp_label.isHidden()
    txt = p._interp_label.text()
    assert "Stacking not flagged" in txt
    assert txt in p._canon_metrics_label.toolTip()
    assert txt in p._score_help.toolTip()
    assert any("Stacking not flagged" in ln for ln in p._export_note_lines())
    # badge keeps score + spoke text; metrics keep every number
    assert p._score_badge.text().startswith("Cov. score ")
    m = p._canon_metrics_label.text()
    for needle in ("concentration=0.01", "gini=0.96", "max depth=23", "top-locus=1.00", "best breadth=76%"):
        assert needle in m
    p.close()


def test_summary_button_and_rows_selector_still_work():
    p = _panel(_dicrostonyx_like())
    p._btn_top.setChecked(False)
    assert p._stats_scroll.isHidden() and p._legend_scroll.isHidden() and p._right_top.isHidden()
    p._btn_top.setChecked(True)
    assert not p._stats_scroll.isHidden()
    p._row_combo.setCurrentIndex(2)
    p._row_combo_activated()
    assert p._view._row_h == 140
    p._row_combo.setCurrentIndex(0)
    p._row_combo_activated()
    p.close()


# ── 3. proportions: depth graph emphasised, read track slim ──────────────────────────────────────────────────────────

@pytest.mark.parametrize("row_h", [96, 110, 140, 190, 250])
def test_row_layout_emphasises_depth_over_read_track(row_h):
    lay = cp.row_layout(row_h)
    assert lay["dens_h"] >= 2.5 * lay["track_h"], lay          # old layout: dens 41 vs track 35 at the minimum row
    assert lay["track_h"] >= 12                                # still readable / hoverable
    assert lay["track_h"] <= 30
    assert lay["plot_fraction"] >= 0.78
    assert lay["scale_y"] + lay["scale_h"] <= row_h + 0.01
    assert lay["dens_y"] + lay["dens_h"] <= lay["track_y"]


def test_drawn_row_matches_the_layout_and_right_column_stays_aligned():
    v = cp.CoverageGraphicsView()
    v.resize(1500, 600)
    v.show()
    subs = _dicrostonyx_like()[:3]
    v.load_coverage(subs, "T")
    _app.processEvents()
    lay = cp.row_layout(v._row_h)
    bars = [i for i in v._scene.items() if isinstance(i, QGraphicsRectItem) and i.toolTip().startswith("Read ")]
    assert bars and all(abs(b.rect().height() - lay["track_h"]) < 0.01 for b in bars[:40])
    dens = [i for i in v._scene.items() if isinstance(i, QGraphicsRectItem) and i.toolTip().startswith("Depth ")]
    assert dens and max(d.rect().height() for d in dens) > 2 * lay["track_h"]
    # the right column draws one chart set per row at the same y as the rows
    assert len(v._row_ys) == 3
    ys = sorted(i.rect().y() for i in v._right_scene.items()
                if isinstance(i, QGraphicsRectItem) and i.toolTip().startswith("") and i.rect().width() > 100
                and i.rect().height() == pytest.approx(v._row_h))
    assert len(ys) >= 3
    for y0, ry in zip(sorted(v._row_ys), ys):
        assert ry == pytest.approx(y0)


# ── 4. export still works with the new geometry ────────────────────────────────────────────────────────────────────

def test_export_png_and_svg_with_new_geometry(tmp_path):
    p = _panel(_dicrostonyx_like())
    png, svg = tmp_path / "c.png", tmp_path / "c.svg"
    p.export_png(str(png))
    p.export_png(str(svg), theme="dark")
    assert png.stat().st_size > 5000
    s = svg.read_text(encoding="utf-8")
    assert "depth per bin" in s and "bases covered" in s and "Cov. score" in s
    sc = p._view.build_export_scene()
    lw, tw, rw = p._view._col_widths()
    assert sc.sceneRect().width() >= lw + tw + rw
    p.close()
