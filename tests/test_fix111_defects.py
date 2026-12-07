"""1.1.1 defect fixes found in the review / R-template / GUI smoke runs (2026-12-01). Each logic test fails on the
previous code."""
from __future__ import annotations

import csv
import io
import os
import shutil
import subprocess
import tempfile
from unittest import mock

import numpy as np
import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtGui import QColor  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

import fillet.gui.analysis_panel as ap  # noqa: E402
from fillet.gui.analysis_panel import AnalysisPanel  # noqa: E402

SAMPLES = ["A", "B", "NC"]


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _sm(n, blank=False):
    d = {"hard_reads": n, "direct_hard_reads": n, "mean_damage_score": 0.1, "mean_posterior": 0.9,
         "best_reference_breadth": 0.3}
    if blank:
        d["is_negative_control"] = True
    return d


def _leaf(i, a, b, nc=0):
    return {"taxid": str(100 + i), "name": f"Sp{i:02d}", "rank": "species", "children": [],
            "metrics": {"hard_reads": a + b + nc, "direct_hard_reads": a + b + nc, "authenticity_tier": 2,
                        "mean_damage_score": 0.1, "mean_posterior": 0.9, "best_reference_breadth": 0.3,
                        "by_sample": {"A": _sm(a), "B": _sm(b), "NC": _sm(nc, True)}}}


def _root(leaves):
    return {"taxid": "1", "name": "root", "rank": "no rank", "children": leaves,
            "metrics": {"hard_reads": 0, "direct_hard_reads": 0, "by_sample": {}}}


def _panel(leaves):
    p = AnalysisPanel()
    p.set_data(_root(leaves), SAMPLES, {s: QColor("#3498e0") for s in SAMPLES})
    p.set_selection([l["taxid"] for l in leaves])
    return p


# ---- F2: stacked-bar export colour = the colour the viewer draws --------------------------------------------------

def test_stacked_bar_export_colour_follows_display_rank():
    # list order != abundance order: the biggest taxon is LAST in the list
    leaves = [_leaf(0, 5, 5), _leaf(1, 50, 50), _leaf(2, 900, 900)]
    p = _panel(leaves)
    p.select_chart("Stacked Bar")
    nodes, samples, colors = p._get_active()
    bundle = p._build_reproducible_bundle("Stacked Bar", nodes, samples, colors)
    rows = list(csv.DictReader(io.StringIO(bundle["data.csv"].decode())))
    by_name = {r["taxon"].split(" (")[0]: r["taxon_color"] for r in rows}
    # viewer: rank 0 = Sp02 (most reads), rank 1 = Sp01, rank 2 = Sp00
    palette = ap._CATEGORICAL_DEFAULT if p._active_palette == "Tier (evidence)" else ap._TAXA_PALETTES[p._active_palette]
    assert by_name["Sp02"] == palette[0]
    assert by_name["Sp01"] == palette[1]
    assert by_name["Sp00"] == palette[2]
    # and these are the colours of the bars actually drawn (legend order = display order)
    p._prepare_render("Stacked Bar", nodes, samples)
    fig = p._render_export_figure("light")
    drawn = [c.patches[0].get_facecolor()[:3] for c in fig.axes[0].containers]
    from matplotlib.colors import to_rgb
    assert drawn[0] == pytest.approx(to_rgb(by_name["Sp02"]))
    assert drawn[2] == pytest.approx(to_rgb(by_name["Sp00"]))


def test_bar_chart_export_colour_follows_display_order_when_sorted_with_palette():
    # biggest taxon LAST in the list; Bar Chart sorted "By reads" with a palette active
    leaves = [_leaf(0, 5, 5), _leaf(1, 50, 50), _leaf(2, 900, 900)]
    p = _panel(leaves)
    p._active_palette = "Tableau 10"
    p.select_chart("Bar Chart")
    p._bar_sort.setCurrentText("By reads")
    nodes, samples, colors = p._get_active()
    rows = list(csv.DictReader(io.StringIO(p._build_reproducible_bundle("Bar Chart", nodes, samples, colors)["data.csv"].decode())))
    by_name = {r["taxon"].split(" (")[0]: r["taxon_color"] for r in rows}
    pal = ap._TAXA_PALETTES["Tableau 10"]
    assert by_name["Sp02"] == pal[0] and by_name["Sp01"] == pal[1] and by_name["Sp00"] == pal[2]
    # the colours the viewer actually draws (bar 0 = most reads)
    p._prepare_render("Bar Chart", nodes, samples)
    fig = p._render_export_figure("light")
    from matplotlib.colors import to_rgb
    drawn = [pa.get_facecolor()[:3] for pa in fig.axes[0].patches]
    assert drawn[0] == pytest.approx(to_rgb(by_name["Sp02"]))
    assert drawn[2] == pytest.approx(to_rgb(by_name["Sp00"]))
    # list order keeps the list-position colours
    p._bar_sort.setCurrentText("List order")
    rows = list(csv.DictReader(io.StringIO(p._build_reproducible_bundle("Bar Chart", nodes, samples, colors)["data.csv"].decode())))
    assert [r["taxon_color"] for r in rows] == [pal[0], pal[1], pal[2]]


def test_pie_export_colour_unchanged_by_the_stacked_bar_fix():
    leaves = [_leaf(0, 5, 5), _leaf(1, 50, 50), _leaf(2, 900, 900)]
    p = _panel(leaves)
    p.select_chart("Pie Chart")
    nodes, samples, colors = p._get_active()
    rows = list(csv.DictReader(io.StringIO(p._build_reproducible_bundle("Pie Chart", nodes, samples, colors)["data.csv"].decode())))
    pal = ap._CATEGORICAL_DEFAULT if p._active_palette == "Tier (evidence)" else ap._TAXA_PALETTES[p._active_palette]
    assert [r["taxon_color"] for r in rows] == [pal[i] for i in range(3)]       # list position, as the pie draws


# ---- F3: PCA convention -------------------------------------------------------------------------------------------

def test_pca_viewer_uses_sample_sd_like_r_and_keeps_variance_shares():
    leaves = [_leaf(i, 3 + 7 * i, 40 - 3 * i, 2 * i) for i in range(8)]
    p = _panel(leaves)
    p.select_chart("PCA")
    p._sample_sel._select_all()
    nodes, samples, _ = p._get_active()
    p._prepare_render("PCA", nodes, samples)
    fig = p._render_export_figure("light")
    sc = fig.axes[0].collections[0] if fig.axes[0].collections else None
    pts = np.array([c.get_offsets()[0] for c in fig.axes[0].collections if len(c.get_offsets())])
    # reference: R's recipe (centre, divide by sd with n-1, svd, scores U*S)
    _, mat = ap._build_matrix(ap._drop_virtual_nodes(nodes), samples, p._reads_mode)
    X = mat.T.astype(float)
    Xc = X - X.mean(axis=0)
    sd = Xc.std(axis=0, ddof=1)
    sd[sd == 0] = 1
    U, S, _ = np.linalg.svd(Xc / sd, full_matrices=False)
    ref = (U * S)[:, :2]
    assert pts.shape[0] == len(samples)
    for k in range(2):      # SVD sign is arbitrary
        assert np.allclose(np.abs(pts[:, k]), np.abs(ref[:, k]), atol=1e-8)
    assert "PC1 (" in fig.axes[0].get_xlabel()


def test_pca_readme_states_the_convention_and_r_template_uses_sd():
    p = _panel([_leaf(i, 3 + i, 9, 1) for i in range(4)])
    p.select_chart("PCA")
    nodes, samples, colors = p._get_active()
    b = p._build_reproducible_bundle("PCA", nodes, samples, colors)
    assert "PCA convention" in b["README.txt"].decode() and "n-1" in b["README.txt"].decode()
    assert "apply(X, 2, sd)" in b["plot.R"].decode()


# ---- negative zero / NA ------------------------------------------------------------------------------------------

def test_fmt2_never_prints_negative_zero():
    assert ap._fmt2(-0.0) == "0.00"
    assert ap._fmt2(-1e-9) == "0.00"
    assert ap._fmt2(-0.06) == "-0.06"
    assert ap._fmt2(1.456) == "1.46"


def test_alpha_diversity_of_a_single_taxon_sample_is_labelled_zero_not_minus_zero():
    p = _panel([_leaf(0, 10, 0)])      # sample B has no reads; sample A one taxon -> Shannon = -0.0
    p.select_chart("Alpha Diversity")
    nodes, samples, _ = p._get_active()
    p._prepare_render("Alpha Diversity", nodes, samples)
    fig = p._render_export_figure("light")
    texts = [t.get_text() for t in fig.axes[0].texts]
    assert "-0.00" not in texts and "0.00" in texts


def _r_labels_for(tmp_path, chart):
    """Run the exported plot.R for *chart* on data that yields a negative zero (Alpha: sample A has one taxon, so
    Shannon = -0) and an NA (Correlation: sample B is constant), then read the labels ggplot actually built (layer 2
    = the text layer) and the caption, written to files by a few lines appended to the script."""
    # A = [10, 0] (single taxon), B = [5, 5] (constant across taxa -> NA correlation)
    p = _panel([_leaf(0, 10, 5, 0), _leaf(1, 0, 5, 0)])
    p.select_chart(chart)
    nodes, samples, colors = p._get_active()
    b = p._build_reproducible_bundle(chart, nodes, samples, colors)
    d = tmp_path / chart.replace(" ", "_")
    d.mkdir()
    for name, data in b.items():
        (d / name).write_bytes(data)
    script = (d / "plot.R").read_text()
    script += (
        '\nwriteLines(as.character(layer_data(p, 2)$label), "labels_out.txt")\n'
        'cap <- tryCatch(ggplot2::get_labs(p)$caption, error = function(e) p$labels$caption)\n'
        'writeLines(strsplit(cap, "\\n", fixed = TRUE)[[1]], "caption_out.txt")\n'
    )
    (d / "plot.R").write_text(script)
    r = subprocess.run(["Rscript", "plot.R"], cwd=d, capture_output=True, text=True, timeout=180)
    if "there is no package" in r.stderr:
        pytest.skip("ggplot2 not installed")
    assert r.returncode == 0, r.stderr[-800:]
    labels = (d / "labels_out.txt").read_text().split("\n")
    caption_lines = [ln for ln in (d / "caption_out.txt").read_text().split("\n") if ln]
    return labels, caption_lines


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not installed")
def test_wrapped_caption_and_labels_run_in_r(tmp_path):
    labels, caption = _r_labels_for(tmp_path, "Alpha Diversity")
    assert "-0.00" not in labels and "0.00" in labels and "0.69" in labels       # Shannon: -0 -> 0.00; ln 2
    assert len(caption) >= 2 and max(len(ln) for ln in caption) <= 95            # wrapped, not one clipped line
    labels, caption = _r_labels_for(tmp_path, "Sample Correlation")
    assert "NA" not in labels and "n/a" in labels and "1.00" in labels
    assert len(caption) >= 2 and max(len(ln) for ln in caption) <= 95


# ---- item 5: user T6 keeps the ticked samples -----------------------------------------------------------------------

def _tick_blank(p):
    sel = p._sample_sel
    for i in range(sel._list.count()):
        it = sel._list.item(i)
        from qtpy.QtCore import Qt
        it.setCheckState(Qt.Checked if it.data(Qt.UserRole) in ("A", "NC") else Qt.Unchecked)
    return sel._checked_set()


def test_set_data_keep_ticks_preserves_a_ticked_blank_and_default_does_not():
    leaves = [_leaf(0, 10, 5, 3), _leaf(1, 4, 8, 1)]
    p = _panel(leaves)
    assert "NC" not in p._sample_sel._checked_set()          # blanks start unticked
    assert _tick_blank(p) == {"A", "NC"}
    cols = {s: QColor("#3498e0") for s in SAMPLES}
    p.set_data(_root(leaves), SAMPLES, cols, active_samples=["A", "B"], keep_ticks=True)
    assert p._sample_sel._checked_set() == {"A", "NC"}
    p.set_data(_root(leaves), SAMPLES, cols, active_samples=["A", "B"])        # no flag: old behaviour (toolbar wins)
    assert p._sample_sel._checked_set() == {"A", "B"}


def test_main_window_t6_refresh_keeps_analysis_ticks():
    from fillet.gui.main_window import FilletMainWindow
    leaves = [_leaf(0, 10, 5, 3), _leaf(1, 4, 8, 1)]
    p = _panel(leaves)
    _tick_blank(p)
    fake = mock.MagicMock()
    fake._analysis_panel = p
    fake._tree_data = _root(leaves)
    fake._samples = SAMPLES
    fake._sample_colors = {s: QColor("#3498e0") for s in SAMPLES}
    fake._sample_filter.selected_samples.return_value = ["A", "B"]
    fake._dirty_views = {"analyze"}
    fake._db_path = ""
    fake._stack.currentIndex.return_value = 6
    fake._keep_analysis_ticks = False
    fake._load_view = lambda mode: FilletMainWindow._load_view(fake, mode)
    FilletMainWindow._after_user_tier_change(fake)
    assert p._sample_sel._checked_set() == {"A", "NC"}
    assert fake._keep_analysis_ticks is False                    # consumed by the load


def test_refresh_views_clears_the_keep_flag():
    from fillet.gui.main_window import FilletMainWindow
    fake = mock.MagicMock()
    fake._tree_data = _root([_leaf(0, 1, 1)])
    fake._samples = []
    fake._keep_analysis_ticks = True
    fake._dirty_views = set()
    FilletMainWindow._refresh_views(fake)
    assert fake._keep_analysis_ticks is False
    fake._keep_analysis_ticks = True
    fake._tree_data = None                       # nothing loaded: refresh is a no-op and must not raise
    FilletMainWindow._refresh_views(fake)


# ---- Simulation Explorer cosmetics / wording --------------------------------------------------------------------------

def test_scorecard_figures_use_constrained_layout_and_legend_text_is_light():
    from fillet.gui.simulation_explorer import ScorecardPanel
    panel = ScorecardPanel()
    for fig in panel._figs.values():
        assert fig.get_layout_engine() is not None and "Constrained" in type(fig.get_layout_engine()).__name__
    summary = {
        "1": {"taxid": "1", "name": "A", "n_simulated": 100, "n_TN": 0, "recall": 0.9, "divergence": 0.1,
              "mean_tas": 0.8, "n_never_aligned": 5, "n_input_reads": 100},
    }
    fake_db = mock.MagicMock()
    fake_db.simulation_summary.return_value = summary
    fake_db.simulation_sample_ids.return_value = []
    panel._db = fake_db
    with mock.patch("fillet.gui.simulation_explorer._find_classifier_tas_summary", return_value=None):
        panel._render_recall_divergence(summary, None)
        panel._render_tas_category_counts(summary)
    ax = panel._figs["recall_divergence"].axes[0]
    leg = ax.get_legend()
    assert leg is not None
    from matplotlib.colors import to_rgb
    assert all(to_rgb(t.get_color()) != (0.0, 0.0, 0.0) for t in leg.get_texts())
    assert all(h.get_markersize() <= 6 for h in leg.legend_handles)       # small proxy marker, not data-point size
    ax2 = panel._figs["tas_category_counts"].axes[0]
    if ax2.get_legend() is not None:
        assert all(to_rgb(t.get_color()) != (0.0, 0.0, 0.0) for t in ax2.get_legend().get_texts())


def test_header_and_button_helpers_never_clip_text():
    from qtpy.QtWidgets import QPushButton, QTableWidget
    from fillet.gui.simulation_panel import fit_button_width, fit_header_widths
    b = QPushButton("Open Explorer")
    fit_button_width(b)
    assert b.minimumWidth() >= b.fontMetrics().horizontalAdvance("Open Explorer")
    t = QTableWidget(0, 2)
    t.setHorizontalHeaderLabels(["Simulated reads (count)", "x"])
    t.setColumnWidth(0, 20)
    fit_header_widths(t)
    assert t.columnWidth(0) >= t.horizontalHeader().fontMetrics().horizontalAdvance("Simulated reads (count)")


def test_breakdown_panel_buttons_and_headers_are_not_fixed_too_narrow():
    from fillet.gui.simulation_panel import SimulationBreakdownPanel
    p = SimulationBreakdownPanel()
    for btn in (p._refresh_btn, p._export_btn, p._explorer_btn):
        assert btn.minimumWidth() >= btn.fontMetrics().horizontalAdvance(btn.text())
    hdr = p._table.horizontalHeader()
    for c in range(p._table.columnCount()):
        assert p._table.columnWidth(c) >= hdr.fontMetrics().horizontalAdvance(p._table.horizontalHeaderItem(c).text())


def test_analysis_option_bars_wrap_instead_of_squeezing():
    from fillet.gui.launch_wizard.widgets.flow_layout import FlowLayout
    p = AnalysisPanel()
    assert isinstance(p._opts_layout, FlowLayout)
    from qtpy.QtWidgets import QCheckBox
    # global bar is a wrapping row too
    bars = [w for w in p.findChildren(QCheckBox) if w is p._gl_labels]
    assert bars and isinstance(bars[0].parentWidget().layout(), FlowLayout)


def test_coverage_title_elides_with_dots_and_keeps_full_text():
    from fillet.gui.coverage_panel import _ElidedLabel
    lab = _ElidedLabel()
    lab.show()
    lab.resize(120, 20)
    QApplication.processEvents()
    full = "Anomalopteryx didiformis  ·  2067 reads  ·  9 reference sequences  (all shown)"
    lab.setText(full)
    assert lab.text() == full
    from qtpy.QtWidgets import QLabel
    assert QLabel.text(lab).endswith("…") and lab.is_elided()
    lab.resize(900, 20)
    QApplication.processEvents()
    assert QLabel.text(lab) == full and not lab.is_elided()


def test_scorecard_and_dock_use_the_same_input_wording():
    from fillet.gui.simulation_explorer import scorecard_summary_text
    agg = {"n_taxa": 1, "total_sim": 20, "overall_recall": 0.9, "mean_div": 0.1, "mean_tas": 0.4, "mean_recall": 0.5,
           "n_eligible": 10, "has_input": True, "n_input": 20, "n_never_aligned": 10,
           "recall_of_input": 0.5, "mean_tas_of_input": 0.2}
    t = scorecard_summary_text(agg)
    assert "Classification rate of input 0.500" in t and "TAS of input 0.200" in t
    assert "Recall of input" not in t and "mean TAS of input" not in t


def test_dock_widget_shows_the_same_input_wording():
    from fillet.gui.simulation_panel import SimulationSummaryPanel
    p = SimulationSummaryPanel()
    summary = {"1": {"taxid": "1", "name": "A", "n_simulated": 100, "n_TN": 0, "recall": 0.9, "divergence": 0.1,
                     "mean_tas": 0.8, "n_never_aligned": 5, "n_input_reads": 100}}
    p._render(summary, {})
    text = p._text.toPlainText()
    assert "Never aligned" in text and "Classification rate of input" in text and "TAS of input" in text
    assert "Recall of input" not in text and "Overall recall" not in text


def test_coverage_title_full_text_reaches_the_app_wide_tooltip_manager():
    from qtpy.QtCore import QEvent, QPoint
    from qtpy.QtGui import QHelpEvent
    from fillet.gui.coverage_panel import CoveragePanel
    from fillet.gui.tooltip_manager import TooltipManager, install_tooltip_manager
    app = QApplication.instance()
    mgr = install_tooltip_manager(app)
    panel = CoveragePanel()
    panel.resize(380, 300)
    panel.show()
    QApplication.processEvents()
    lab = panel._title_label
    full = "Anomalopteryx didiformis  ·  2067 reads  ·  9 reference sequences  (all shown)  ·  all reads (precomputed)"
    lab.setText(full)
    QApplication.processEvents()
    assert lab.is_elided()
    ev = QHelpEvent(QEvent.ToolTip, QPoint(5, 5), lab.mapToGlobal(QPoint(5, 5)))
    assert full in TooltipManager.text_for(lab, ev)                  # what the manager would display
    assert "How aligned reads spread" in TooltipManager.text_for(lab, ev)     # panel help tip kept
    QApplication.sendEvent(lab, ev)                                   # the real path: application event filter
    QApplication.processEvents()
    assert mgr.is_showing() and mgr._source is lab
    assert " ".join(full.split()) in " ".join(mgr._tip._view.toPlainText().split())     # HTML collapses spaces
    mgr.hide()
    panel.close()
    from fillet.gui.coverage_panel import _ElidedLabel
    wide = _ElidedLabel()
    wide.setToolTip("help tip")
    wide.show()
    wide.resize(1200, 20)
    wide.setText(full)
    QApplication.processEvents()
    assert not wide.is_elided()
    assert TooltipManager.text_for(wide, ev) == "help tip"            # not elided: help tip only, no title repeat
    wide.close()


def test_user_tier_change_updates_an_open_simulation_explorer():
    from fillet.gui.main_window import FilletMainWindow
    fake = mock.MagicMock()
    fake._current_user_t6.return_value = {"123"}
    fake._dirty_views = set()
    fake._stack.currentIndex.return_value = 0
    fake._sim_explorer_window = mock.MagicMock()
    fake._tree_widget._selected_taxid = None
    FilletMainWindow._after_user_tier_change(fake)
    fake._sim_explorer_window.set_user_t6.assert_called_once_with({"123"})
    fake2 = mock.MagicMock()                                  # no explorer ever opened: must not fail
    fake2._dirty_views = set()
    fake2._stack.currentIndex.return_value = 0
    fake2._sim_explorer_window = None
    fake2._tree_widget._selected_taxid = None
    FilletMainWindow._after_user_tier_change(fake2)


def test_opening_a_file_points_the_heatmap_export_at_that_file():
    from fillet.gui.main_window import FilletMainWindow
    p = AnalysisPanel()
    p._export_db_path = "/old/A.db"
    fake = mock.MagicMock()
    fake._analysis_panel = p
    fake._tree_data = None
    try:
        FilletMainWindow._finish_open_db(fake, mock.MagicMock(), {"samples": "[]"}, {"tree": None}, "/new/B.db")
    except Exception:
        pass            # the rest of the open path is mocked; only the path hand-off is under test
    assert p._export_db_path == "/new/B.db"
