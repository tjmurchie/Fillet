"""W172: fixes for the opus Analysis-mode review (W171): internal-rank taxa, selected-sample reads, blank controls,
mean_posterior, virtual rows, empty exports, empty-sample statistics, rarefaction, damage labels, community hiding."""
from __future__ import annotations

import math
import os
import subprocess

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtGui import QColor  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

import fillet.gui.analysis_panel as ap  # noqa: E402
from fillet.gui.analysis_panel import AnalysisPanel  # noqa: E402

NZSUB = ("/path/to/data/Intermediary/username.demo/FinalV1_T1_Rerun_2026-11/smoke_test_v110/run_out/"
         "Libraries/NZsub.fillet")


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


# ── a small synthetic tree:  root > family F > genus G > species S1, S2 ;  plus a virtual read-fate row ─────────────

def _m(tier=None, cum=0, direct=0, by=None, dmg=0.0, post=0.0, brd=0.0):
    m = {"hard_reads": cum, "direct_hard_reads": direct, "mean_damage_score": dmg, "mean_posterior": post,
         "best_reference_breadth": brd, "by_sample": by or {}}
    if tier is not None:
        m["authenticity_tier"] = tier
    return m


def _sm(cum, direct=None, dmg=0.0, post=0.0, brd=0.0, blank=False):
    d = {"hard_reads": cum, "direct_hard_reads": cum if direct is None else direct, "mean_damage_score": dmg,
         "mean_posterior": post, "best_reference_breadth": brd}
    if blank:
        d["is_negative_control"] = True
    return d


def _tree():
    s1 = {"taxid": "30", "name": "Speciesone", "rank": "species", "children": [], "metrics": _m(
        1, 60, 60, {"A": _sm(40, dmg=0.10, post=0.9, brd=0.5), "B": _sm(20, dmg=0.30, post=0.8, brd=0.2),
                    "NC": _sm(0, blank=True)}, dmg=0.3, post=0.9, brd=0.5)}
    s2 = {"taxid": "31", "name": "Speciestwo", "rank": "species", "children": [], "metrics": _m(
        3, 600, 600, {"A": _sm(10, dmg=0.05, post=0.7), "B": _sm(0), "NC": _sm(590, dmg=0.0, blank=True)},
        dmg=0.05, post=0.7)}
    g = {"taxid": "20", "name": "Genusx", "rank": "genus", "children": [s1, s2], "metrics": _m(
        2, 800, 100, {"A": _sm(60, direct=10, dmg=0.08, post=0.85), "B": _sm(20, direct=0, dmg=0.3),
                      "NC": _sm(720, direct=130, blank=True)}, dmg=0.3, post=0.85)}
    f = {"taxid": "10", "name": "Famy", "rank": "family", "children": [g], "metrics": _m(
        2, 900, 100, {"A": _sm(70, direct=10, dmg=0.08, post=0.8), "B": _sm(20, direct=0, dmg=0.3),
                      "NC": _sm(810, direct=90, blank=True)}, dmg=0.3, post=0.8)}
    virt = {"taxid": "__unclassified__", "name": "Unclassified & Excluded", "rank": "virtual", "is_virtual_node": True,
            "children": [{"taxid": "__no_alignments__", "name": "No alignments", "rank": "virtual",
                          "is_virtual_node": True, "children": [],
                          "metrics": {"hard_reads": 22, "direct_hard_reads": 22}}],
            "metrics": {"hard_reads": 22, "direct_hard_reads": 22}}
    return {"taxid": "1", "name": "root", "rank": "no rank", "children": [f, virt],
            "metrics": _m(None, 922, 0, {"A": _sm(70, 0), "B": _sm(20, 0), "NC": _sm(810, 0, blank=True)})}


SAMPLES = ["A", "B", "NC"]


def _panel(visible=False):
    p = AnalysisPanel()
    p.set_data(_tree(), SAMPLES, {s: QColor("#3498e0") for s in SAMPLES})
    return p


def _by_tid(p):
    return {str(n["taxid"]): n for n in p._all_nodes}


# ── P0-1: internal ranks ────────────────────────────────────────────────────────────────────────────────────────────

class TestInternalRanks:
    def test_taxa_list_holds_internal_nodes(self):
        p = _panel()
        tids = {str(n["taxid"]) for n in p._taxa_sel._original_order}
        assert {"10", "20", "30", "31"} <= tids          # family, genus AND species

    def test_selecting_a_family_gives_active_nodes_and_a_chart(self):
        p = _panel()
        p.set_selection(["10"])
        nodes = p._taxa_sel.get_active_nodes()
        assert [n["name"] for n in nodes] == ["Famy"]        # was: [] (leaves only) -> blank chart
        p._current_chart = "Bar Chart"
        fig = p._render_export_figure("light")
        assert fig.get_axes()

    def test_clade_selection_aggregates_the_subtree(self):
        p = _panel()
        p.set_selection(["10"])
        p._sample_sel._select_all()
        nodes, samples, _ = p._get_active()
        p._prepare_render("Heatmap", nodes, samples)
        _, mat = p._mat(nodes, ["A", "B"])
        assert list(mat[0]) == [70, 20]                      # clade: genus + species below it

    def test_direct_mode_counts_only_reads_assigned_at_the_node(self):
        p = _panel()
        p._gl_reads.setCurrentIndex(1)
        p._on_global_changed()
        p.set_selection(["10"])
        nodes, samples, _ = p._get_active()
        p._prepare_render("Heatmap", nodes, samples)
        _, mat = p._mat(nodes, ["A", "B"])
        assert list(mat[0]) == [10, 0]

    def test_ancestor_plus_descendant_makes_partition_charts_use_direct_reads(self):
        p = _panel()
        p.set_selection(["10", "30"])
        nodes, samples, _ = p._get_active()
        p._prepare_render("Pie Chart", nodes, samples)
        assert p._reads_mode == ap.READS_DIRECT
        assert any("twice" in n for n in p._chart_notes)
        p._prepare_render("Heatmap", nodes, samples)          # not a partition chart: clade stays
        assert p._reads_mode == ap.READS_CLADE

    def test_walk_tree_tags_ancestors(self):
        t = _tree()
        out = []
        ap._walk_tree(t, out, include_internal=True)
        s1 = [n for n in out if n["taxid"] == "30"][0]
        assert s1["_ancestors"] == ("1", "10", "20")
        assert ap._has_ancestor_overlap([s1, [n for n in out if n["taxid"] == "10"][0]])


class TestExportNeverBlank:
    def test_export_all_with_nothing_selected_writes_nothing_and_reports(self, tmp_path):
        p = _panel()
        p.set_selection([])
        failures = p.export_all_charts(str(tmp_path))
        assert os.listdir(str(tmp_path)) == []               # was: 17 blank PNGs
        assert failures and "nothing to plot" in failures[0][1]

    def test_save_export_raises_not_blank(self, tmp_path):
        p = _panel()
        p.set_selection([])
        with pytest.raises(ap.NothingToPlotError):
            p._save_export(str(tmp_path / "x.png"), "light")
        assert not (tmp_path / "x.png").exists()

    def test_export_all_with_selection_writes_every_chart(self, tmp_path):
        p = _panel()
        p.set_selection(["30", "31"])
        p._sample_sel._select_all()
        failures = p.export_all_charts(str(tmp_path))
        written = sorted(os.listdir(str(tmp_path)))
        assert len(written) + len(failures) == len(ap._CHART_NAMES)
        for f in written:
            assert os.path.getsize(os.path.join(str(tmp_path), f)) > 1500

    def test_chart_with_no_reads_in_ticked_samples_is_reported_not_blank(self, tmp_path):
        p = _panel()
        p.set_selection(["31"])                               # Speciestwo: no reads in A? it has 10 in A, 0 in B
        p._sample_sel._select_none()
        for i in range(p._sample_sel._list.count()):
            if p._sample_sel._list.item(i).data(256) == "B":
                p._sample_sel._list.item(i).setCheckState(ap.Qt.Checked)
        p._current_chart = "Pie Chart"
        with pytest.raises(ap.NothingToPlotError):
            p._save_export(str(tmp_path / "pie.png"), "light")


# ── P0-2: mean_posterior ────────────────────────────────────────────────────────────────────────────────────────────

class TestPosterior:
    def test_node_posterior_reads_mean_posterior(self):
        assert ap._node_posterior({"metrics": {"mean_posterior": 0.75}}) == pytest.approx(0.75)
        assert ap._node_posterior({"metrics": {"posterior_probability": 0.5}}) == pytest.approx(0.5)   # legacy

    def test_csv_posterior_column_is_not_all_zero(self):
        nodes = [_by_tid(_panel())[t] for t in ("30", "31")]
        header, rows = ap._build_export_rows(nodes, ["A", "B"])
        assert "mean_posterior" in header and "posterior" not in header
        vals = {r[header.index("mean_posterior")] for r in rows}
        assert vals != {0.0} and all(v > 0 for v in vals)

    def test_scatter_posterior_axis_is_plotted(self):
        p = _panel()
        p.set_selection(["30", "31"])
        p._current_chart = "Scatter Plot"
        p._build_opts_scatter()
        p._sc_x.setCurrentText("posterior")
        p._sc_y.setCurrentText("reads")
        p._sample_sel._select_none()
        for i in range(p._sample_sel._list.count()):
            if p._sample_sel._list.item(i).data(256) == "A":
                p._sample_sel._list.item(i).setCheckState(ap.Qt.Checked)
        fig = p._render_export_figure("light")
        xs = sorted(fig.axes[0].collections[0].get_offsets()[:, 0])
        assert xs == pytest.approx([0.7, 0.9])

    def test_taxa_list_label_shows_posterior(self):
        p = _panel()
        items = [p._taxa_sel._list.item(i).text() for i in range(p._taxa_sel._list.count())]
        assert any("Speciesone" in t and "p=0.90" in t for t in items)


# ── P0-3: ticked samples, blanks ────────────────────────────────────────────────────────────────────────────────────

class TestSelectedSamples:
    def _tick(self, p, ticked):
        for i in range(p._sample_sel._list.count()):
            it = p._sample_sel._list.item(i)
            it.setCheckState(ap.Qt.Checked if it.data(256) in ticked else ap.Qt.Unchecked)

    def test_blank_is_badged_and_unticked_by_default(self):
        p = _panel()
        assert p._blank_samples == {"NC"}
        assert p._sample_sel.get_active_samples() == ["A", "B"]
        texts = [p._sample_sel._list.item(i).text() for i in range(3)]
        assert texts[2].endswith("[blank]")

    def test_all_blank_samples_stay_ticked(self):
        p = AnalysisPanel()
        t = _tree()
        out = []
        ap._walk_tree(t, out, include_internal=True)
        for n in out:
            for sm in (n["metrics"].get("by_sample") or {}).values():
                sm["is_negative_control"] = True
        p.set_data(t, SAMPLES, {s: QColor("#3498e0") for s in SAMPLES})
        assert p._sample_sel.get_active_samples() == SAMPLES

    @pytest.mark.parametrize("chart", ["Bar Chart", "Pie Chart", "Rank Abundance", "Scatter Plot",
                                       "Damage vs Reads", "Damage vs Breadth"])
    def test_chart_numbers_follow_the_ticked_samples(self, chart):
        p = _panel()
        p.set_selection(["30", "31"])
        self._tick(p, {"A", "B"})
        p._current_chart = chart
        nodes, samples, _ = p._get_active()
        p._prepare_render(chart, nodes, samples)
        s2 = _by_tid(p)["31"]
        assert p._reads(s2, ["A", "B"]) == 10                 # NOT 600 (the all-sample total, blank included)
        self._tick(p, {"A", "B", "NC"})
        assert p._reads(s2, ["A", "B", "NC"]) == 600

    def test_bar_chart_bar_lengths_equal_the_csv(self):
        p = _panel()
        p.set_selection(["30", "31"])
        self._tick(p, {"A", "B"})
        p._current_chart = "Bar Chart"
        nodes, samples, _ = p._get_active()
        p._prepare_render("Bar Chart", nodes, samples)
        header, rows = ap._build_export_rows(nodes, samples, mode=p._reads_mode)
        csv_reads = {r[0]: r[header.index("reads_total")] for r in rows}
        fig = p._render_export_figure("light")
        widths = sorted(int(b.get_width()) for b in fig.axes[0].patches)
        assert widths == sorted(csv_reads.values()) == [10, 60]

    def test_csv_reads_total_is_the_sum_of_ticked_sample_columns(self):
        p = _panel()
        nodes = [_by_tid(p)["31"]]
        header, rows = ap._build_export_rows(nodes, ["A", "B"])
        assert rows[0][header.index("reads_total")] == 10     # was the all-sample total (600)

    def test_damage_is_reads_weighted_over_ticked_samples(self):
        n = _by_tid(_panel())["30"]
        assert ap._node_damage_selected(n, ["A"]) == pytest.approx(0.10)
        assert ap._node_damage_selected(n, ["A", "B"]) == pytest.approx((0.10 * 40 + 0.30 * 20) / 60)

    def test_pie_export_option_ignores_an_unticked_sample(self):
        p = _panel()
        p.set_selection(["30"])
        self._tick(p, {"A"})
        p.select_chart("Pie Chart")
        p._pie_sample.setCurrentIndex(p._pie_sample.findData("B"))
        assert p._gather_chart_options()["pie_col"] == "reads_total_calc"


# ── P0-4: virtual rows ──────────────────────────────────────────────────────────────────────────────────────────────

class TestVirtualRows:
    def test_virtual_rows_not_listed(self):
        p = _panel()
        tids = {str(p._taxa_sel._list.item(i).data(256)) for i in range(p._taxa_sel._list.count())}
        assert not any(t.startswith("__") for t in tids)

    def test_all_button_does_not_tick_virtual_rows(self):
        p = _panel()
        p._taxa_sel._mode_combo.setCurrentIndex(1)
        p._taxa_sel._select_all()
        assert not any(n.get("is_virtual_node") for n in p._taxa_sel.get_active_nodes())

    @pytest.mark.parametrize("renderer", ["_render_bar", "_render_pie", "_render_rank_abundance",
                                          "_render_scatter", "_render_dmg_reads", "_render_dmg_breadth"])
    def test_renderers_ignore_virtual_nodes(self, renderer):
        from matplotlib.figure import Figure
        p = _panel()
        p._fig = Figure(figsize=(6, 4))
        nodes = [_by_tid(p)["30"], _tree()["children"][1]]
        getattr(p, renderer)(nodes, ["A"], {"A": "#111"})
        texts = [t.get_text() for ax in p._fig.axes for t in ax.texts + ax.get_yticklabels()]
        assert not any("Unclassified" in t for t in texts)


# ── P1s ─────────────────────────────────────────────────────────────────────────────────────────────────────────────

class TestEmptySampleStatistics:
    def test_simpson_and_shannon_of_empty_sample_are_nan(self):
        import numpy as np
        assert math.isnan(ap._simpson(np.zeros(5)))           # was 1.0, the maximum diversity
        assert math.isnan(ap._shannon(np.zeros(5)))
        assert ap._simpson(np.array([5, 5])) == pytest.approx(0.5)

    def test_alpha_chart_marks_empty_sample(self):
        from matplotlib.figure import Figure
        p = _panel()
        p._fig = Figure(figsize=(6, 4))
        p._build_opts_alpha()
        p._alpha_metric.setCurrentText("Simpson 1-D")
        p._render_alpha([_by_tid(p)["31"]], ["A", "B"], {"A": "#111", "B": "#222"})
        assert "no reads" in [t.get_text() for t in p._fig.axes[0].texts]

    def test_chao1_not_offered(self):
        p = _panel()
        p._build_opts_alpha()
        items = [p._alpha_metric.itemText(i) for i in range(p._alpha_metric.count())]
        assert not any("Chao" in i for i in items)


class TestRarefaction:
    def test_expected_richness_is_exact_deterministic_and_monotone(self):
        import itertools
        import numpy as np
        col = np.array([5, 3, 1, 1])
        depths, rich = ap._rarefaction_expected(col, steps=10)
        assert rich == sorted(rich) and rich[0] == 0
        assert rich[-1] == pytest.approx(4.0)                 # full depth: every taxon seen
        assert depths == list(range(11))                      # 10 reads, 10 steps
        # brute force over all equally likely d-subsets of the 10 reads
        reads = [0] * 5 + [1] * 3 + [2] + [3]
        for d in (1, 4, 7):
            subs = list(itertools.combinations(range(10), d))
            brute = sum(len({reads[i] for i in s}) for s in subs) / len(subs)
            assert rich[depths.index(d)] == pytest.approx(brute)
        assert ap._rarefaction_expected(col, steps=10) == (depths, rich)   # no seed dependence

    def test_large_counts_are_instant_and_finite(self):
        import time
        import numpy as np
        col = np.array([20_000_000, 3_000_000, 40, 5, 1])
        t = time.time()
        depths, rich = ap._rarefaction_expected(col, steps=50)
        assert time.time() - t < 1.0
        assert all(math.isfinite(r) for r in rich) and rich[-1] == pytest.approx(5.0)

    def test_empty_column(self):
        import numpy as np
        assert ap._rarefaction_expected(np.zeros(3)) == ([0], [0.0])


class TestBoxViolinDamage:
    def test_each_sample_has_its_own_distribution(self):
        from matplotlib.figure import Figure
        p = _panel()
        p._fig = Figure(figsize=(6, 4))
        p._build_opts_box()
        p._box_metric.setCurrentText("damage")
        p._box_type.setCurrentText("Box")
        nodes = [_by_tid(p)["30"], _by_tid(p)["31"], _by_tid(p)["20"]]
        p._prepare_render("Box / Violin", nodes, ["A", "B"])
        p._render_box_violin(nodes, ["A", "B"], {"A": "#111", "B": "#222"})
        medians = [ln.get_ydata()[0] for ln in p._fig.axes[0].lines if len(ln.get_ydata()) == 2
                   and ln.get_ydata()[0] == ln.get_ydata()[1] and ln.get_color() == "#e6edf3"]
        assert len(medians) == 2 and medians[0] != medians[1]      # was: identical boxes in every sample


class TestPalette:
    def test_default_pie_slices_are_all_distinct_colours(self):
        from matplotlib.figure import Figure
        p = _panel()
        p._fig = Figure(figsize=(6, 4))
        nodes = [_by_tid(p)[t] for t in ("30", "31", "20")]
        for n in nodes:
            n["metrics"]["authenticity_tier"] = 1                  # every taxon the same tier
        p._prepare_render("Pie Chart", nodes, ["A", "NC"])
        p._render_pie(nodes, ["A", "NC"], {})
        cols = {tuple(w.get_facecolor()) for w in p._fig.axes[0].patches}
        assert len(cols) == len(p._fig.axes[0].patches) >= 3     # was: one green for all


class TestDamageLabels:
    def test_no_ct_damage_label_and_no_fixed_reference_lines(self):
        from matplotlib.figure import Figure
        p = _panel()
        nodes = [_by_tid(p)[t] for t in ("30", "31")]
        for chart, renderer in (("Damage vs Reads", p._render_dmg_reads), ("Damage vs Breadth", p._render_dmg_breadth),
                                ("Sample Damage", p._render_sample_damage)):
            p._fig = Figure(figsize=(6, 4))
            p._prepare_render(chart, nodes, ["A", "B"])
            renderer(nodes, ["A", "B"], {"A": "#111", "B": "#222"})
            ax = p._fig.axes[0]
            assert "CT-damage" not in ax.get_ylabel() and "diluted" in ax.get_ylabel()
            ys = [ln.get_ydata()[0] for ln in ax.lines if len(set(ln.get_ydata())) == 1 and len(ln.get_ydata()) == 2
                  and ln.get_linestyle() == "--"]
            assert 0.15 not in ys and 0.05 not in ys

    def test_genuine_low_damage_taxon_is_not_under_a_threshold_line(self):
        from matplotlib.figure import Figure
        p = _panel()
        n = _by_tid(p)["30"]
        n["metrics"]["by_sample"]["A"]["mean_damage_score"] = 0.085     # a genuine T1 moa at 0.085
        p._fig = Figure(figsize=(6, 4))
        p._prepare_render("Damage vs Reads", [n], ["A"])
        p._render_dmg_reads([n], ["A"], {"A": "#111"})
        ax = p._fig.axes[0]
        legend_texts = [t.get_text() for t in ax.get_legend().get_texts()] if ax.get_legend() else []
        assert not any("0.05" in t or "0.15" in t or "threshold" in t for t in legend_texts)

    def test_chart_registry_wording(self):
        txt = " ".join(d for _, _, d in ap._CHARTS)
        assert "CT-damage" not in txt


class TestExploratoryNotes:
    @pytest.mark.parametrize("chart", ["PCoA", "PCA", "Alpha Diversity", "Rarefaction Curves", "Sample Correlation"])
    def test_diversity_charts_carry_the_honest_note(self, chart):
        p = _panel()
        nodes = [_by_tid(p)["30"], _by_tid(p)["31"]]
        p._prepare_render(chart, nodes, ["A", "B"])
        assert any("not for statistical inference" in n for n in p._chart_notes)

    def test_composition_charts_have_no_exploratory_note(self):
        p = _panel()
        p._prepare_render("Bar Chart", [_by_tid(p)["30"]], ["A"])
        assert not any("inference" in n for n in p._chart_notes)

    def test_note_is_drawn_on_the_exported_figure(self):
        p = _panel()
        p.set_selection(["30", "31"])
        p._sample_sel._select_all()
        p._current_chart = "Alpha Diversity"
        fig = p._render_export_figure("light")
        assert any("not for statistical inference" in t.get_text() for t in fig.texts)

    def test_r_script_carries_the_note(self):
        s = ap._build_r_script("Alpha Diversity", {}, ["A", "B"], dict(ap._TIER_COLORS))
        assert "not for statistical inference" in s
        for chart in ("PCoA", "PCA", "Rarefaction Curves", "Sample Correlation"):
            assert "not for statistical inference" in ap._build_r_script(chart, {}, ["A", "B"], dict(ap._TIER_COLORS))


class TestRExportParity:
    def test_box_damage_r_uses_per_sample_columns(self):
        s = ap._build_r_script("Box / Violin", {"box_metric": "damage"}, ["A", "B"], dict(ap._TIER_COLORS))
        assert 'src <- if (metric == "damage") dmg_mat else brd_mat' in s
        assert "vals_all" not in s                           # the old one-vector-for-every-sample code is gone

    def test_csv_has_per_sample_breadth(self):
        header, rows = ap._build_export_rows([_by_tid(_panel())["30"]], ["A", "B"])
        assert "brd_A" in header and rows[0][header.index("brd_A")] == pytest.approx(0.5)
        assert rows[0][header.index("brd_B")] == pytest.approx(0.2)

    def test_alpha_metric_is_ascii_for_r(self):
        p = _panel()
        p._build_opts_alpha()
        p._alpha_metric.setCurrentText("Shannon H′")
        assert p._gather_chart_options()["alpha_metric"] == "Shannon H'"

    def test_bundle_matches_screen_numbers(self):
        p = _panel()
        p.set_selection(["30", "31"])
        p._current_chart = "Bar Chart"
        nodes, samples, colors = p._get_active()
        files = p._build_reproducible_bundle("Bar Chart", nodes, samples, colors)
        import csv
        import io
        rows = list(csv.DictReader(io.StringIO(files["data.csv"].decode())))
        assert "mean_posterior" in rows[0] and "posterior" not in rows[0]
        # blank control NC and the all-sample total are NOT in reads_total (ticked samples A,B only)
        assert sorted(int(r["reads_total"]) for r in rows) == [10, 60]
        assert "Reads were counted: clade" in files["README.txt"].decode()


import shutil  # noqa: E402


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not available")
class TestRScriptsRunOnTheNewBundle:
    @pytest.mark.parametrize("chart,extra", [
        ("Box / Violin", {"box_metric": "damage"}), ("Box / Violin", {"box_metric": "breadth", "box_type": "Violin"}),
        ("Alpha Diversity", {"alpha_metric": "Simpson 1-D"}), ("Rarefaction Curves", {}),
        ("Sample Damage", {}), ("Damage vs Reads", {}), ("Damage vs Breadth", {}), ("Scatter Plot", {"x_col": "mean_posterior"}),
        ("Tier Summary", {}), ("Pie Chart", {}), ("Stacked Bar", {}),
    ])
    def test_script_runs(self, tmp_path, chart, extra):
        p = _panel()
        p.set_selection(["30", "31"])                         # ticked: A, B (blank NC unticked); S2 has no reads in B
        nodes, samples, colors = p._get_active()
        files = p._build_reproducible_bundle(chart, nodes, samples, colors)
        (tmp_path / "data.csv").write_bytes(files["data.csv"])
        script = ap._build_r_script(chart, extra, samples, dict(ap._TIER_COLORS), sample_colors=colors)
        (tmp_path / "plot.R").write_text(script, encoding="utf-8")
        r = subprocess.run(["Rscript", str(tmp_path / "plot.R")], cwd=str(tmp_path), capture_output=True, text=True,
                           timeout=120)
        assert r.returncode == 0, r.stderr
        assert (tmp_path / "plot.png").exists()

    def test_r_rarefaction_equals_python(self, tmp_path):
        import numpy as np
        col = [5, 3, 1, 1]
        py_d, py_r = ap._rarefaction_expected(np.array(col), steps=10)
        script = ("cnt <- c(5,3,1,1); total <- sum(cnt); steps <- 10\n"
                  "depths <- unique(((0:steps) * total) %/% steps)\n"
                  "r <- sapply(depths, function(d) { if (d <= 0) return(0); ok <- (total - cnt) >= d; v <- rep(1, length(cnt));"
                  " v[ok] <- 1 - exp(lgamma(total - cnt[ok] + 1) + lgamma(total - d + 1) - lgamma(total - cnt[ok] - d + 1)"
                  " - lgamma(total + 1)); sum(v) })\n"
                  "cat(sprintf('%.6f', r), sep=' ')\n")
        (tmp_path / "t.R").write_text(script)
        out = subprocess.run(["Rscript", str(tmp_path / "t.R")], capture_output=True, text=True, timeout=60).stdout.split()
        assert [float(x) for x in out] == pytest.approx(py_r, abs=1e-5)
        # and the production template contains this same formula
        tmpl = ap._R_CHART_BODIES["Rarefaction Curves"]
        assert "lgamma(total - cnt[ok] + 1) + lgamma(total - d + 1) - lgamma(total - cnt[ok] - d + 1) - lgamma(total + 1)" in tmpl


# ── community mode is hidden ────────────────────────────────────────────────────────────────────────────────────────

class TestCommunityHidden:
    def test_no_community_tab_or_workspace_by_default(self, monkeypatch):
        monkeypatch.delenv("FILLET_ENABLE_COMMUNITY", raising=False)
        p = AnalysisPanel()
        titles = [p._main_tabs.tabText(i) for i in range(p._main_tabs.count())]
        assert not any("ommunity" in t for t in titles)
        assert p._community_panel is None

    def test_gui_cli_help_does_not_mention_community(self):
        from fillet import cli
        parser = cli.build_parser() if hasattr(cli, "build_parser") else None
        if parser is None:
            pytest.skip("no build_parser")
        import argparse
        sub = [a for a in parser._actions if isinstance(a, argparse._SubParsersAction)][0]
        gui = sub.choices["gui"]
        assert "ommunity" not in gui.format_help()
        assert "ommunity" not in (sub.choices["gui"].description or "")

    def test_main_window_menu_has_no_community_action(self):
        src = open(ap.__file__.replace("analysis_panel.py", "main_window.py"), encoding="utf-8").read()
        assert "Community Analysis" not in src and "community workspace" not in src.lower()

    def test_exploratory_chart_registry_is_labelled(self):
        cats = {c for _, c, _ in ap._CHARTS}
        assert {"Ordination (exploratory)", "Diversity (exploratory)"} <= cats


# ── NZsub (real data), skipped when the file is absent ──────────────────────────────────────────────────────────────

@pytest.mark.skipif(not os.path.exists(NZSUB), reason="NZsub.fillet not present")
class TestNZsub:
    @pytest.fixture(scope="class")
    def loaded(self):
        from fillet.viewer_sqlite import ViewerDB
        db = ViewerDB(NZSUB)
        pl = db.payload()
        db.close()
        p = AnalysisPanel()
        p.set_data(pl["tree"], pl["samples"], {s: QColor("#3498e0") for s in pl["samples"]})
        return p, pl

    def test_internal_reads_are_reachable(self, loaded):
        p, pl = loaded
        direct_internal = sum(
            int((n["metrics"].get("direct_hard_reads") or 0)) for n in p._all_nodes if n.get("children"))
        assert direct_internal > 20000                           # 22,328 of 55,039 (review P0-1)

    def test_selecting_an_internal_node_plots_its_clade_reads(self, loaded, tmp_path):
        p, pl = loaded
        fam = max((n for n in p._all_nodes if n.get("rank") == "family" and n.get("children")),
                  key=lambda n: ap._node_reads(n))
        p.set_selection([str(fam["taxid"])])
        nodes, samples, _ = p._get_active()
        assert [n["taxid"] for n in nodes] == [fam["taxid"]]     # was: 0 active nodes
        p._prepare_render("Bar Chart", nodes, samples)
        assert p._reads(fam, samples) == ap._node_reads(fam) > 1000
        p._current_chart = "Bar Chart"
        p._save_export(str(tmp_path / "fam.png"), "light")
        assert (tmp_path / "fam.png").stat().st_size > 3000

    def test_posterior_is_not_zero(self, loaded):
        p, pl = loaded
        leaves = [n for n in p._all_nodes if not n.get("children") and ap._node_reads(n) > 100]
        header, rows = ap._build_export_rows(leaves, pl["samples"])
        assert {r[header.index("mean_posterior")] for r in rows} != {0.0}

    def test_virtual_rows_not_ticked_by_all(self, loaded):
        p, pl = loaded
        p._taxa_sel._mode_combo.setCurrentIndex(1)
        p._taxa_sel._select_all()
        assert not any(n.get("is_virtual_node") for n in p._taxa_sel.get_active_nodes())

    def test_export_all_with_nothing_selected_writes_no_png(self, loaded, tmp_path):
        p, pl = loaded
        p._taxa_sel._mode_combo.setCurrentIndex(0)
        p.set_selection([])
        fails = p.export_all_charts(str(tmp_path))
        assert os.listdir(str(tmp_path)) == [] and fails
