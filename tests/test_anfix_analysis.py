"""1.1.1 audit tickets AN1-AN5 (Analysis mode): Stacked Bar top-N, PCA scores / PCoA percentage convention, export
provenance, evidence-heatmap blank handling, small fixes. Each test fails on the 1.1.0 code."""
from __future__ import annotations

import csv
import json
import os
import sqlite3

import numpy as np
import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtGui import QColor  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

import fillet.gui.analysis_panel as ap  # noqa: E402
from fillet import evidence_heatmap as eh  # noqa: E402
from fillet import user_tier as ut  # noqa: E402
from fillet.gui.analysis_panel import AnalysisPanel  # noqa: E402

SAMPLES = ["A", "B", "NC"]


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _sm(n, blank=False, dmg=0.1):
    d = {"hard_reads": n, "direct_hard_reads": n, "mean_damage_score": dmg, "mean_posterior": 0.9,
         "best_reference_breadth": 0.3}
    if blank:
        d["is_negative_control"] = True
    return d


def _leaf(i, a, b, nc=0, tier=2):
    return {"taxid": str(100 + i), "name": f"Sp{i:02d}", "rank": "species", "children": [],
            "metrics": {"hard_reads": a + b + nc, "direct_hard_reads": a + b + nc, "authenticity_tier": tier,
                        "mean_damage_score": 0.1, "mean_posterior": 0.9, "best_reference_breadth": 0.3,
                        "by_sample": {"A": _sm(a), "B": _sm(b), "NC": _sm(nc, True)}}}


def _root(leaves):
    return {"taxid": "1", "name": "root", "rank": "no rank", "children": leaves,
            "metrics": {"hard_reads": 0, "direct_hard_reads": 0, "by_sample": {}}}


def _panel(leaves, select=None):
    p = AnalysisPanel()
    p.set_data(_root(leaves), SAMPLES, {s: QColor("#3498e0") for s in SAMPLES})
    p.set_selection(select if select is not None else [l["taxid"] for l in leaves])
    return p


def _twenty():
    # 15 small taxa first in list order, the 5 dominant ones LAST (list order != abundance order)
    return [_leaf(i, 5, 5) for i in range(15)] + [_leaf(15 + i, 500, 500) for i in range(5)]


# ---- AN1 ----------------------------------------------------------------------------------------------------------

def _bar_columns(fig):
    ax = fig.axes[0]
    tops = {}
    for patch in ax.patches:
        x = round(patch.get_x() + patch.get_width() / 2)
        tops[x] = tops.get(x, 0) + patch.get_height()
    return ax, tops


class TestAN1StackedBar:
    def test_keeps_top_n_by_reads_not_first_n_in_list_order(self):
        p = _panel(_twenty())
        p.select_chart("Stacked Bar")
        nodes, samples, _ = p._get_active()
        p._prepare_render("Stacked Bar", nodes, samples)
        ax, tops = _bar_columns(p._render_export_figure("light"))
        labels = [c.get_label() for c in ax.containers]
        assert all(any(l.startswith(f"Sp{15 + k}") for l in labels) for k in range(5))   # the dominant 5 are drawn
        assert not any(l.startswith("Sp14") for l in labels)       # 15 shown: 5 dominant + the first 10 of the ties
        assert "Other (5 taxa)" in labels
        # the stack still adds up to ALL selected reads of sample A (500*5 + 5*15 = 2575)
        assert tops[0] == pytest.approx(2575)

    def test_proportional_normalises_over_all_selected_taxa(self):
        p = _panel(_twenty())
        p.select_chart("Stacked Bar")
        p._sb_norm.setChecked(True)
        nodes, samples, _ = p._get_active()
        p._prepare_render("Stacked Bar", nodes, samples)
        _, tops = _bar_columns(p._render_export_figure("light"))
        assert tops[0] == pytest.approx(100.0)
        # shares of the dominant taxa are their TRUE share (500/2575), not 100% / 5
        fig = p._render_export_figure("light")
        ax = fig.axes[0]
        first = [c for c in ax.containers if c.get_label().startswith("Sp15")][0]
        assert first.patches[0].get_height() == pytest.approx(500 / 2575 * 100, rel=1e-6)

    def test_no_other_band_when_everything_fits(self):
        p = _panel(_twenty()[:5])
        p.select_chart("Stacked Bar")
        nodes, samples, _ = p._get_active()
        p._prepare_render("Stacked Bar", nodes, samples)
        ax, _ = _bar_columns(p._render_export_figure("light"))
        assert not any(c.get_label().startswith("Other") for c in ax.containers)

    def test_r_template_keeps_top_n_and_other(self):
        script = ap._build_r_script("Stacked Bar", {"sb_max": 5, "sb_prop": True}, SAMPLES, dict(ap._TIER_COLORS))
        assert "order(-tot" in script
        assert "Other (" in script
        assert "cs <- colSums(mat)" in script          # proportional over ALL taxa, not just the kept ones


# ---- AN2 ----------------------------------------------------------------------------------------------------------

class TestAN2Pca:
    def test_pca_plots_scores_u_times_s(self):
        leaves = [_leaf(i, 3 + 7 * i % 11, 40 - 3 * i % 17, 1 + i % 4) for i in range(8)]
        p = _panel(leaves)
        p._sample_sel._select_all()
        p.select_chart("PCA")
        nodes, samples, _ = p._get_active()
        p._prepare_render("PCA", nodes, samples)
        _, mat = p._mat(nodes, samples)
        X = mat.T.astype(float)
        X -= X.mean(axis=0)
        sd = X.std(axis=0, ddof=1)        # sample sd (n-1), the same as sd() in the R export
        sd[sd == 0] = 1
        U, S, _ = np.linalg.svd(X / sd, full_matrices=False)
        want = (U * S)[:, :2]
        ax = p._render_export_figure("light").axes[0]
        got = np.array([c.get_offsets()[0] for c in ax.collections if len(c.get_offsets()) == 1][:len(samples)])
        assert got.shape == want.shape
        np.testing.assert_allclose(got, want, atol=1e-9)

    def test_r_template_uses_scores_and_positive_eigenvalue_denominator(self):
        script = ap._build_r_script("PCA", {}, SAMPLES, dict(ap._TIER_COLORS))
        assert 'sweep(sv$u, 2, sv$d, "*")' in script
        pcoa = ap._build_r_script("PCoA", {"dist_method": "bray"}, SAMPLES, dict(ap._TIER_COLORS))
        assert "abs(mds$eig)" not in pcoa
        assert "mds$eig[mds$eig > 0]" in pcoa

    def test_viewer_pcoa_percent_is_over_positive_eigenvalues(self):
        # Bray-Curtis on this matrix is not Euclidean -> a negative eigenvalue exists; the viewer convention sums to 1
        mat = np.array([[10, 0, 3, 7], [0, 8, 1, 2], [5, 5, 0, 9], [1, 0, 12, 0]])
        D = ap._bray_curtis(mat)
        _, var = ap._pcoa(D)
        assert var.sum() == pytest.approx(1.0)


# ---- AN3 ----------------------------------------------------------------------------------------------------------

class TestAN3Provenance:
    def _marked_panel(self):
        leaves = [_leaf(i, 10, 10, 5) for i in range(3)]
        p = _panel(leaves)
        ut.apply_overrides(p._tree_data, {"101"})
        return p

    def test_user_t6_column_in_rows(self):
        p = self._marked_panel()
        nodes, samples, _ = p._get_active()
        hdr, rows = ap._build_export_rows(nodes, samples)
        assert "user_t6" in hdr
        by = {r[1]: r[hdr.index("user_t6")] for r in rows}
        assert by == {"100": 0, "101": 1, "102": 0}
        assert [r[hdr.index("tier")] for r in rows if r[1] == "101"] == [6]    # effective tier, flagged as user-set

    def test_readme_records_filter_marks_and_blanks(self):
        p = self._marked_panel()
        p.set_evidence_state_provider(lambda: (2, 5, "direct"))
        nodes, samples, colors = p._get_active()
        assert "NC" not in samples                                             # blank unticked by default
        readme = p._build_reproducible_bundle("Bar Chart", nodes, samples, colors)["README.txt"].decode()
        assert "Toolbar evidence filter: tier T1 to T2 only" in readme
        assert "NOT applied" in readme
        assert "Sp01 [101]" in readme                                          # the user-T6 taxon is named
        assert "Blank / negative-control samples: NC; excluded (unticked)" in readme
        assert "Samples included (ticked): A, B" in readme

    def test_readme_flags_a_ticked_blank(self):
        p = self._marked_panel()
        nodes, _, colors = p._get_active()
        readme = p._build_reproducible_bundle("Bar Chart", nodes, ["A", "NC"], colors)["README.txt"].decode()
        assert "INCLUDED in the exported numbers: NC" in readme

    def test_csv_export_writes_a_provenance_sidecar(self, tmp_path, monkeypatch):
        p = self._marked_panel()
        p.set_evidence_state_provider(lambda: (6, 0, "direct"))
        target = str(tmp_path / "out.csv")
        monkeypatch.setattr(ap.QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: (target, "")))
        p._export_csv()
        assert os.path.exists(target)
        side = (tmp_path / "out.provenance.txt").read_text()
        assert "Toolbar evidence filter: none" in side and "Sp01 [101]" in side


# ---- AN4 ----------------------------------------------------------------------------------------------------------

TAXA = [(1, 1, "root", "no rank"), (131567, 1, "cellular organisms", "no rank"), (2759, 131567, "Eukaryota", "domain"),
        (33208, 2759, "Metazoa", "kingdom"), (9606, 33208, "Homo sapiens", "species"),
        (9913, 33208, "Bos taurus", "species"), (9615, 33208, "Canis lupus", "species")]


def _fillet(path):
    con = sqlite3.connect(str(path))
    con.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT)")
    con.execute("CREATE TABLE taxon(taxid TEXT PRIMARY KEY, parent_taxid TEXT, name TEXT, rank TEXT)")
    con.execute("CREATE TABLE summary(taxid TEXT, sample_id TEXT, metrics_json TEXT, flags TEXT)")
    con.execute("INSERT INTO meta VALUES('samples', ?)", (json.dumps(["S1", "S2", "BLANK"]),))
    con.execute("INSERT INTO meta VALUES('schema_version', '8')")
    con.executemany("INSERT INTO taxon VALUES(?,?,?,?)", [(str(a), str(b), c, d) for a, b, c, d in TAXA])
    rows = [(9606, "S1", 50), (9913, "S2", 40), (9615, "BLANK", 900), (9606, "BLANK", 10)]
    for tid, sid, n in rows:
        m = {"hard_reads": n, "direct_hard_reads": n, "authenticity_tier": 2}
        if sid == "BLANK":
            m["is_negative_control"] = True
        con.execute("INSERT INTO summary VALUES(?,?,?,?)", (str(tid), sid, json.dumps(m), ""))
    con.commit()
    con.close()
    return str(path)


class TestAN4HeatmapBlanks:
    def test_blank_column_excluded_by_default(self, tmp_path):
        f = _fillet(tmp_path / "lib.fillet")
        cols, _ = eh.load_columns([f])
        assert [c.label for c in cols] == ["S1", "S2"]

    def test_blank_reads_do_not_feed_the_top_n(self, tmp_path):
        f = _fillet(tmp_path / "lib.fillet")
        cols, tax = eh.load_columns([f])
        table = eh.build_table(cols, tax, top_n=1, summary_rows=False)
        assert [r.name for r in table.rows if r.kind == "taxon"] == ["Homo sapiens"]     # not the blank's Canis lupus

    def test_include_controls_keeps_and_labels_the_blank(self, tmp_path):
        f = _fillet(tmp_path / "lib.fillet")
        cols, _ = eh.load_columns([f], include_controls=True)
        assert [c.label for c in cols] == ["S1", "S2", "BLANK [blank]"]

    def test_explicitly_named_blank_is_kept(self, tmp_path):
        f = _fillet(tmp_path / "lib.fillet")
        cols, _ = eh.load_columns([f], samples=["S1", "BLANK"])
        assert [c.sample_id for c in cols] == ["S1", "BLANK"]

    def test_make_heatmap_tsv_has_no_blank_unless_asked(self, tmp_path):
        f = _fillet(tmp_path / "lib.fillet")
        eh.make_evidence_heatmap([f], str(tmp_path / "h1"), formats=("tsv",))
        eh.make_evidence_heatmap([f], str(tmp_path / "h2"), formats=("tsv",), include_controls=True)
        s1 = {r["sample"] for r in csv.DictReader(open(tmp_path / "h1.tsv"), delimiter="\t")}
        s2 = {r["sample"] for r in csv.DictReader(open(tmp_path / "h2.tsv"), delimiter="\t")}
        assert s1 == {"S1", "S2"} and "BLANK [blank]" in s2

    def test_cli_flag(self, tmp_path):
        from fillet.cli import build_parser
        f = _fillet(tmp_path / "lib.fillet")
        parser = build_parser()
        a = parser.parse_args(["plot", "--type", "evidence-heatmap", "-i", f, "-o", str(tmp_path / "x")])
        assert a.include_controls is False
        a = parser.parse_args(["plot", "--type", "evidence-heatmap", "-i", f, "-o", str(tmp_path / "x"),
                               "--include-controls"])
        assert a.include_controls is True

    def test_panel_export_passes_the_ticked_samples(self):
        p = _panel([_leaf(0, 10, 10, 5)])
        kw = p._heatmap_export_kwargs({"user_t6": ["1"]})
        assert kw["samples"] == ["A", "B"] and kw["user_t6"] == ["1"]
        assert p._heatmap_export_kwargs({"samples": ["B"]})["samples"] == ["B"]


# ---- AN5 ----------------------------------------------------------------------------------------------------------

class TestAN5SmallFixes:
    def test_bar_colour_by_reads_with_max_one_read_does_not_crash(self):
        p = _panel([_leaf(200 + i, 1, 0) for i in range(3)])
        p.select_chart("Bar Chart")
        p._bar_color.setCurrentIndex(p._bar_color.count() - 1)
        p._active_palette = "Tier (evidence)"
        p._taxa_colors.clear()
        nodes, samples, _ = p._get_active()
        p._prepare_render("Bar Chart", nodes, samples)
        from matplotlib.figure import Figure
        p._fig = Figure()
        p._render_bar(nodes, samples, {})          # raised ZeroDivisionError on 1.1.0
        assert p._fig.axes

    def test_undefined_correlation_is_blank_not_zero(self):
        # the blank sample NC has no reads in any taxon: constant column -> r undefined
        leaves = [{"taxid": str(i), "name": f"T{i}", "rank": "species", "children": [],
                   "metrics": {"hard_reads": 10, "direct_hard_reads": 10, "authenticity_tier": 2,
                               "by_sample": {"A": _sm(7), "B": _sm(i + 1), "NC": _sm(0, True)}}} for i in range(1, 5)]
        p = _panel(leaves)
        p._sample_sel._select_all()
        p.select_chart("Sample Correlation")
        nodes, samples, _ = p._get_active()
        p._prepare_render("Sample Correlation", nodes, samples)
        ax = p._render_export_figure("light").axes[0]
        arr = ax.collections[0].get_array()
        arr = np.ma.masked_invalid(np.ma.asarray(arr)).reshape(len(samples), len(samples))
        ia = samples.index("NC")                                          # all-zero column: constant, r undefined
        assert arr.mask[ia, ia] and arr.mask[ia, samples.index("B")]       # blank, not 0
        ib = samples.index("B")
        assert not arr.mask[ib, ib] and arr[ib, ib] == pytest.approx(1.0)

    @pytest.mark.parametrize("chart", sorted(ap._DIVERSITY_CHARTS))
    def test_diversity_charts_say_they_cover_the_selected_taxa_only(self, chart):
        p = _panel(_twenty())
        nodes, samples, _ = p._get_active()
        p._prepare_render(chart, nodes, samples)
        assert any("selected taxa only" in n for n in p._chart_notes)

    def test_other_charts_do_not_carry_the_note(self):
        p = _panel(_twenty())
        nodes, samples, _ = p._get_active()
        p._prepare_render("Bar Chart", nodes, samples)
        assert not any("selected taxa only" in n for n in p._chart_notes)
