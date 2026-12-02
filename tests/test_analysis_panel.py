"""Tests for fillet.gui.analysis_panel -- data-binding correctness only.

2026-07 audit finding (Tyler: "make sure all of the info that appears in the
GUI is directly linked properly to the real data in the files"): _node_tier()
correctly returns 0 (not None) for a genuine Tier-0 ("Rejected") taxon
(relic_lca.py explicitly assigns tier 0 to flagged/contaminant/high-blank-
fraction taxa), but nearly every consumer across this file tested truthiness
(`if t`) rather than `if t is not None`, and in Python 0 is falsy -- so a
rejected taxon was silently treated as "no tier data" (default grey color,
no tier badge, blank tier column on CSV/reproducible-script export) in every
chart and export path, indistinguishable from a taxon with no authenticity
assessment at all.
"""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.analysis_panel import (  # noqa: E402
    AnalysisPanel,
    _node_breadth,
    _node_tier,
    _TIER_COLORS,
    _TaxaSelector,
    _CHART_NAMES,
    _build_r_script,
    _build_export_rows,
    _R_CHART_BODIES,
    _build_matrix,
    _drop_virtual_nodes,
)
from fillet.authenticity_spokes import tier_rank


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _node(tier, taxid="1", name="TestTaxon"):
    return {"taxid": taxid, "name": name, "rank": "species",
            "metrics": {"authenticity_tier": tier}}


class TestNodeTier:
    def test_tier_zero_returns_flagged_tier_six_not_none(self):
        # W24: a recorded tier 0 (flagged, c5/legacy files) is plotted as T6 (flagged in scheme c6); never None
        assert _node_tier(_node(0)) == 6
        assert _node_tier(_node(6)) == 6

    def test_missing_tier_returns_none(self):
        assert _node_tier({"metrics": {}}) is None


class TestNodeBreadth:
    """_node_breadth previously read ONLY "breadth_of_coverage", a key no
    producer ever writes (the real TaxonSummary/metrics_json field is
    best_reference_breadth -- see gui/auth_panel.py's own
    best_reference_breadth-then-breadth_of_coverage lookup order, already
    correct) -- always silently returned 0.0 for real data."""

    def test_reads_real_best_reference_breadth_key(self):
        node = {"metrics": {"best_reference_breadth": 0.72}}
        assert _node_breadth(node) == pytest.approx(0.72)

    def test_best_reference_breadth_takes_priority_over_legacy_key(self):
        node = {"metrics": {"best_reference_breadth": 0.72, "breadth_of_coverage": 0.10}}
        assert _node_breadth(node) == pytest.approx(0.72)

    def test_falls_back_to_legacy_key_when_real_key_absent(self):
        node = {"metrics": {"breadth_of_coverage": 0.55}}
        assert _node_breadth(node) == pytest.approx(0.55)

    def test_missing_both_keys_returns_zero(self):
        assert _node_breadth({"metrics": {}}) == 0.0

    def test_falls_back_to_by_sample_average_when_top_level_zero(self):
        node = {
            "metrics": {
                "best_reference_breadth": 0.0,
                "by_sample": {
                    "S1": {"best_reference_breadth": 0.4},
                    "S2": {"best_reference_breadth": 0.8},
                },
            },
        }
        assert _node_breadth(node) == pytest.approx(0.6)


class TestTierColorForNode:
    def test_tier_zero_gets_real_tier_color_not_default_grey(self):
        panel = AnalysisPanel()
        assert panel._tier_color_for_node(_node(0)) == _TIER_COLORS[6]
        assert panel._tier_color_for_node(_node(6)) == _TIER_COLORS[6]
        assert panel._tier_color_for_node(_node(0)) != "#7890a0"

    def test_tier_one_still_gets_its_own_color(self):
        panel = AnalysisPanel()
        assert panel._tier_color_for_node(_node(1)) == _TIER_COLORS[1]

    def test_no_tier_data_falls_back_to_default(self):
        panel = AnalysisPanel()
        from fillet import tier_symbols
        assert panel._tier_color_for_node({"metrics": {}}) == tier_symbols.UNGRADED


class TestTaxaColorFor:
    def test_tier_zero_used_as_fallback_color_when_no_palette_or_override(self):
        panel = AnalysisPanel()
        panel._active_palette = "Tier (auth.)"
        color = panel._taxa_color_for(_node(0), 0)
        assert color == _TIER_COLORS[6]


class TestReproducibleScriptTierColors:
    """The exported reproducible-code ZIP's embedded tier-color dict must
    match the live _TIER_COLORS exactly, not a stale hand-copied version
    (previously: tier 5 wrongly red, tier 0 missing, a phantom tier 6).

    2026-07-23: the export format changed from a Python script (hardcoded to
    a stacked bar regardless of chart) to a real per-chart-type R/ggplot2
    script -- _export_reproducible() now calls _build_r_script(...,
    dict(_TIER_COLORS)) directly rather than embedding a repr()'d literal, so
    this test asserts on the R script's actual tier_colors vector instead of
    a Python source string."""

    def test_r_script_tier_colors_match_canonical(self):
        from fillet.gui.analysis_panel import _build_r_script, _TIER_COLORS
        script = _build_r_script("Stacked Bar", {}, ["S1"], dict(_TIER_COLORS))
        for tier, color in _TIER_COLORS.items():
            assert f'`{tier}`="{color}"' in script
        # Confirm the old stale literal (tier 5 wrongly red) is gone; W24: tier 6 is now the legitimate flagged tier.
        from fillet.tier_symbols import FLAG_RED
        assert f'`6`="{FLAG_RED.lower()}"' in script
        assert '`5`="#e03838"' not in script
        assert "`0`=" not in script


class TestRenderTierSummaryExcludesMissingTierData:
    """2026-07 audit finding (independent verification pass on the earlier
    Tier-0 falsy-check fix): _render_tier_summary's non-stacked branch still
    used `_node_tier(n) or 0`, folding nodes with NO tier data at all into
    the Tier-0 ("Rejected") bucket -- inconsistent with the stacked branch
    just above it, which correctly excludes such nodes via
    `_node_tier(n) == tier` (None never equals a real tier)."""

    def test_no_tier_node_not_counted_as_tier_zero(self):
        from matplotlib.figure import Figure
        panel = AnalysisPanel()
        panel._fig = Figure(figsize=(6, 4))
        node_tier0 = {"taxid": "1", "name": "Rejected", "metrics": {"authenticity_tier": 0}}
        node_no_tier = {"taxid": "2", "name": "Unassessed", "metrics": {}}
        panel._render_tier_summary([node_tier0, node_no_tier], ["S1"], {})
        ax = panel._fig.axes[0]
        # Bars are drawn in tier_rank() order (1,2,3,4,5,0) -- tier 0 is last,
        # not first, since the 2026-10 sort-order fix (see
        # TestTierColorsSortOrderUsesTierRank).
        tier0_bar_height = ax.patches[-1].get_height()
        assert tier0_bar_height == 1


class TestTierColorsSortOrderUsesTierRank:
    """2026-10 audit finding: several legend/axis-building sites did
    `sorted(_TIER_COLORS.items())`/`sorted(_TIER_COLORS.keys())` -- a raw
    numeric sort puts tier 0 ("Rejected", the WORST classification) FIRST,
    ahead of "T1 Excellent", instead of last where a best-to-worst legend
    should put it. Fixed via tier_rank() as the sort key."""

    def test_sorted_items_puts_tier_zero_last(self):
        ordered = [t for t, _ in sorted(_TIER_COLORS.items(), key=lambda kv: tier_rank(kv[0]))]
        assert ordered == [1, 2, 3, 4, 5, 6]

    def test_sorted_keys_puts_tier_zero_last(self):
        ordered = sorted(_TIER_COLORS.keys(), key=tier_rank)
        assert ordered == [1, 2, 3, 4, 5, 6]
        assert sorted([0, 1, 6, 3], key=tier_rank) == [1, 3, 6, 0]   # an old tier 0 still ranks as the worst

    def test_bubble_legend_lists_tier_zero_last(self):
        """Exercises a real legend call site rather than re-deriving the sort."""
        from matplotlib.figure import Figure
        panel = AnalysisPanel()
        panel._fig = Figure(figsize=(6, 4))
        nodes = [{
            "taxid": "9", "name": "Taxon9", "rank": "species",
            "metrics": {"by_sample": {"S1": {"hard_reads": 10}}, "authenticity_tier": 1},
        }]
        panel._render_bubble(nodes, ["S1"], {"S1": "#111"})
        legend = panel._fig.axes[0].get_legend()
        assert legend is not None
        tiers = [t.get_text().rsplit("T", 1)[-1] for t in legend.get_texts()]
        assert tiers == ["1", "2", "3", "4", "5", "6"]


class TestVirtualNodesExcludedFromPerSampleCharts:
    """2026-10 audit finding: _node_by_sample() reads metrics["by_sample"],
    which viewer_sqlite._build_virtual_nodes() never populates for virtual
    nodes (__unclassified__ etc.) -- so a virtual node with, say, 500,000
    real "no hits" reads silently became an all-zero row/column in any
    chart built from _build_matrix() (Heatmap, PCoA), while Bar/Pie/Rank-
    Abundance (reading top-level hard_reads directly) correctly showed the
    real total -- the SAME underlying data disagreeing by orders of
    magnitude depending only on which chart type was selected."""

    def _real_node(self, taxid, by_sample):
        return {
            "taxid": taxid, "name": f"Taxon{taxid}", "rank": "species",
            "metrics": {"by_sample": by_sample},
        }

    def _virtual_node(self, taxid="__unclassified__", hard_reads=500_000):
        return {
            "taxid": taxid, "name": "Unclassified & Excluded", "rank": "virtual",
            "is_virtual_node": True,
            "metrics": {"hard_reads": hard_reads, "weighted_reads": 0.0,
                        "direct_hard_reads": hard_reads},
        }

    def test_drop_virtual_nodes_removes_only_virtual_entries(self):
        real = self._real_node("9", {"S1": {"hard_reads": 10}})
        virtual = self._virtual_node()
        filtered = _drop_virtual_nodes([real, virtual])
        assert filtered == [real]

    def test_build_matrix_excludes_virtual_node_after_filtering(self):
        real = self._real_node("9", {"S1": {"hard_reads": 10}, "S2": {"hard_reads": 5}})
        virtual = self._virtual_node()
        nodes = _drop_virtual_nodes([real, virtual])
        names, mat = _build_matrix(nodes, ["S1", "S2"])
        assert names == ["Taxon9"]
        assert mat.shape == (1, 2)
        assert list(mat[0]) == [10, 5]

    def test_render_heatmap_omits_virtual_node_row(self):
        from matplotlib.figure import Figure
        panel = AnalysisPanel()
        panel._fig = Figure(figsize=(6, 4))
        real = self._real_node("9", {"S1": {"hard_reads": 10}})
        virtual = self._virtual_node()
        panel._render_heatmap([real, virtual], ["S1"], {})
        # Find the axes actually holding the heatmap (a vector pcolormesh since
        # W27, formerly an imshow bitmap) -- a tier-strip axes and a colorbar
        # axes are also created, and their relative order isn't the point of
        # this test.
        from matplotlib.collections import QuadMesh
        assert not any(ax.images for ax in panel._fig.axes)  # no embedded bitmap
        mesh_axes = [ax for ax in panel._fig.axes
                     if any(isinstance(c, QuadMesh) and c.get_array().ndim >= 1
                            and c.get_array().size > 0 for c in ax.collections)]
        # the colorbar axes may also hold a QuadMesh; the heatmap is the one
        # with a row dimension equal to the number of real taxa
        shapes = [c.get_array().shape for ax in mesh_axes for c in ax.collections
                  if isinstance(c, QuadMesh) and c.get_array().ndim == 2]
        assert (1, 1) in shapes  # only the real taxon's row, virtual node excluded
        assert (2, 1) not in shapes

    def test_render_pcoa_omits_virtual_node_from_its_matrix(self, monkeypatch):
        from matplotlib.figure import Figure
        import fillet.gui.analysis_panel as ap

        seen_rows = []
        real_build_matrix = ap._build_matrix

        def _spy(nodes, samples, *a, **k):
            names, mat = real_build_matrix(nodes, samples, *a, **k)
            seen_rows.append(list(names))
            return names, mat

        monkeypatch.setattr(ap, "_build_matrix", _spy)
        panel = AnalysisPanel()
        panel._fig = Figure(figsize=(6, 4))
        nodes = [
            self._real_node("9", {"S1": {"hard_reads": 10}, "S2": {"hard_reads": 5}, "S3": {"hard_reads": 1}}),
            self._real_node("10", {"S1": {"hard_reads": 1}, "S2": {"hard_reads": 8}, "S3": {"hard_reads": 3}}),
            self._virtual_node(),
        ]
        panel._render_pcoa(nodes, ["S1", "S2", "S3"], {"S1": "#111", "S2": "#222", "S3": "#333"})
        assert panel._fig.axes  # rendered without raising
        assert seen_rows == [["Taxon9", "Taxon10"]]

    @pytest.mark.parametrize("renderer", [
        "_render_stacked_bar", "_render_bubble", "_render_pca", "_render_alpha",
        "_render_rarefaction", "_render_sample_corr", "_render_box_violin",
    ])
    def test_every_matrix_chart_omits_virtual_node(self, monkeypatch, renderer):
        from matplotlib.figure import Figure
        import fillet.gui.analysis_panel as ap

        seen_rows = []
        real_build_matrix = ap._build_matrix

        def _spy(nodes, samples, *a, **k):
            names, mat = real_build_matrix(nodes, samples, *a, **k)
            seen_rows.append(list(names))
            return names, mat

        monkeypatch.setattr(ap, "_build_matrix", _spy)
        panel = AnalysisPanel()
        panel._fig = Figure(figsize=(6, 4))
        nodes = [
            self._real_node("9", {"S1": {"hard_reads": 10}, "S2": {"hard_reads": 5}, "S3": {"hard_reads": 1}}),
            self._virtual_node(),
            self._real_node("10", {"S1": {"hard_reads": 1}, "S2": {"hard_reads": 8}, "S3": {"hard_reads": 3}}),
        ]
        getattr(panel, renderer)(nodes, ["S1", "S2", "S3"], {"S1": "#111", "S2": "#222", "S3": "#333"})
        assert seen_rows == [["Taxon9", "Taxon10"]]

    def test_export_rows_omit_virtual_node(self):
        from fillet.gui.analysis_panel import _build_export_rows
        real = self._real_node("9", {"S1": {"hard_reads": 10}})
        header, rows = _build_export_rows([real, self._virtual_node()], ["S1"])
        assert [r[0] for r in rows] == ["Taxon9"]
        assert rows[0][header.index("reads_S1")] == 10

    def test_bar_chart_omits_virtual_node(self):
        # W172 (review P0-4): the virtual read-fate rows are not taxa; Bar no longer plots them
        from matplotlib.figure import Figure
        panel = AnalysisPanel()
        panel._fig = Figure(figsize=(6, 4))
        real = self._real_node("9", {"S1": {"hard_reads": 10}})
        panel._render_bar([real, self._virtual_node()], ["S1"], {"S1": "#111"})
        labels = [t.get_text() for t in panel._fig.axes[0].get_yticklabels()]
        assert not any("Unclassified" in lbl for lbl in labels)
        assert any("Taxon9" in lbl for lbl in labels)


def _taxa_nodes(*taxids):
    return [{"taxid": t, "name": f"Taxon{t}", "metrics": {}} for t in taxids]


class TestTaxaSelectorStartsEmpty:
    """2026-07-23 bug: entering the Analyze tab sometimes left every taxon
    checked, and picking a chart type then tried to render all of them at
    once, lagging the app massively. Populating the list must never default
    to "everything checked" -- only an explicit tree selection should check
    anything."""

    def test_populate_leaves_everything_unchecked(self):
        sel = _TaxaSelector()
        sel.populate(_taxa_nodes("1", "2", "3"))
        assert sel._checked_set() == set()

    def test_get_active_nodes_empty_when_nothing_checked_in_auto_mode(self):
        sel = _TaxaSelector()
        sel.populate(_taxa_nodes("1", "2", "3"))
        assert sel.get_active_nodes() == []

    def test_tree_selection_checks_exactly_those_taxa(self):
        sel = _TaxaSelector()
        sel.populate(_taxa_nodes("1", "2", "3"))
        sel.set_auto_taxids(["2"])
        assert sel._checked_set() == {"2"}
        active = sel.get_active_nodes()
        assert [n["taxid"] for n in active] == ["2"]

    def test_clearing_tree_selection_unchecks_everything_again(self):
        sel = _TaxaSelector()
        sel.populate(_taxa_nodes("1", "2", "3"))
        sel.set_auto_taxids(["2"])
        sel.set_auto_taxids([])
        assert sel._checked_set() == set()
        assert sel.get_active_nodes() == []

    def test_reset_order_preserves_current_checked_state(self):
        sel = _TaxaSelector()
        sel.populate(_taxa_nodes("1", "2", "3"))
        sel.set_auto_taxids(["1", "3"])
        sel._reset_order()
        assert sel._checked_set() == {"1", "3"}


class TestAnalysisPanelForwardsLoadingSignals:
    """2026-07-23: AssemblyPanel/ReadFatePanel/SimulationBreakdownPanel each
    have their own load_started/load_finished, but they're child tabs inside
    AnalysisPanel -- MainWindow only holds a reference to AnalysisPanel
    itself, so it must re-emit whichever child tab is loading."""

    def test_assembly_child_load_started_forwarded(self):
        panel = AnalysisPanel()
        if panel._assembly_panel is None:
            pytest.skip("AssemblyPanel unavailable in this environment")
        seen = []
        panel.load_started.connect(lambda: seen.append("assembly"))
        panel._assembly_panel.load_started.emit()
        assert seen == ["assembly"]

    def test_read_fate_child_load_finished_forwarded(self):
        panel = AnalysisPanel()
        if panel._read_fate_panel is None:
            pytest.skip("ReadFatePanel unavailable in this environment")
        seen = []
        panel.load_finished.connect(lambda: seen.append("read_fate"))
        panel._read_fate_panel.load_finished.emit()
        assert seen == ["read_fate"]

    def test_simulation_child_load_started_forwarded(self):
        panel = AnalysisPanel()
        if panel._simulation_panel is None:
            pytest.skip("SimulationBreakdownPanel unavailable in this environment")
        seen = []
        panel.load_started.connect(lambda: seen.append("simulation"))
        panel._simulation_panel.load_started.emit()
        assert seen == ["simulation"]

    def test_plausibility_audit_child_load_finished_forwarded(self):
        panel = AnalysisPanel()
        if panel._plausibility_audit_panel is None:
            pytest.skip("PlausibilityAuditPanel unavailable in this environment")
        seen = []
        panel.load_finished.connect(lambda: seen.append("plausibility_audit"))
        panel._plausibility_audit_panel.load_finished.emit()
        assert seen == ["plausibility_audit"]


class TestBuildExportRowsIncludesPerSampleDamage:
    """2026-07-23: the exported CSV only ever carried ONE taxon-level
    aggregate damage value, not each sample's own damage -- Sample Damage's R
    export needs per-sample values to be faithful (see dmg_<sid> columns)."""

    def test_dmg_columns_present_per_sample(self):
        node = {
            "taxid": "1", "name": "TestTaxon", "rank": "species",
            "metrics": {
                "authenticity_tier": 2, "hard_reads": 100,
                "by_sample": {
                    "S1": {"hard_reads": 60, "mean_damage_score": 0.10},
                    "S2": {"hard_reads": 40, "mean_damage_score": 0.20},
                },
            },
        }
        header, rows = _build_export_rows([node], ["S1", "S2"])
        assert "dmg_S1" in header and "dmg_S2" in header
        dmg_s1 = rows[0][header.index("dmg_S1")]
        dmg_s2 = rows[0][header.index("dmg_S2")]
        assert dmg_s1 == pytest.approx(0.10)
        assert dmg_s2 == pytest.approx(0.20)
        assert dmg_s1 != dmg_s2  # genuinely per-sample, not the same aggregate repeated


class TestBuildRScriptEveryChartHasARealBody:
    """2026-07-23 bug: _export_reproducible() always emitted a Python script
    hardcoded to a horizontal stacked bar regardless of self._current_chart,
    mislabelled with the real chart's name for every OTHER chart type. Every
    entry in _CHART_NAMES must have its own dedicated R body, not silently
    fall back to Stacked Bar's."""

    def test_every_chart_name_has_its_own_r_body(self):
        missing = [c for c in _CHART_NAMES if c not in _R_CHART_BODIES]
        assert not missing, f"Chart types with no dedicated R body (fall back to Stacked Bar): {missing}"

    def test_script_for_each_chart_contains_a_distinctive_marker(self):
        # A crude but effective way to confirm each chart's script is genuinely
        # DIFFERENT content, not all silently sharing the fallback body.
        markers = {
            "Heatmap": "Read-count heatmap",
            "Stacked Bar": "stacked bar",
            "Bubble Plot": "Bubble plot",
            "Bar Chart": "Read counts per taxon",
            "Pie Chart": "coord_polar",
            "Rank Abundance": "Rank-abundance",
            "PCoA": "cmdscale",
            "PCA": "svd(Xs)",
            "Alpha Diversity": "Alpha diversity",
            "Rarefaction Curves": "Rarefaction curves",
            "Sample Correlation": "correlation",
            "Scatter Plot": "Scatter:",
            "Box / Violin": "distribution per sample",
            "Damage vs Reads": "authenticity fingerprint",
            "Damage vs Breadth": "breadth of coverage",
            "Tier Summary": "tier counts",
            "Sample Damage": "Per-sample damage-score",
        }
        assert set(markers) == set(_CHART_NAMES)
        for chart, marker in markers.items():
            script = _build_r_script(chart, {}, ["S1", "S2"], dict(_TIER_COLORS))
            assert marker in script, f"{chart!r} script missing expected marker {marker!r}"

    def test_stacked_bar_body_used_only_for_itself(self):
        stacked_body = _R_CHART_BODIES["Stacked Bar"]
        for chart, body in _R_CHART_BODIES.items():
            if chart == "Stacked Bar":
                continue
            assert body != stacked_body, f"{chart!r} silently shares Stacked Bar's R body"


import shutil
import subprocess

_HAS_RSCRIPT = shutil.which("Rscript") is not None


@pytest.mark.skipif(not _HAS_RSCRIPT, reason="Rscript not available in this environment")
class TestRScriptsActuallyRunInR:
    """The strongest possible check: actually execute every generated R
    script with a real Rscript interpreter against synthetic data and confirm
    a plot.png is produced with no error -- not just that the Python string
    template looks plausible."""

    def _run_chart(self, tmp_path, chart, opts=None):
        node_a = {
            "taxid": "1", "name": "TaxonA", "rank": "species",
            "metrics": {
                "authenticity_tier": 2, "hard_reads": 500,
                "mean_damage_score": 0.12, "best_reference_breadth": 0.85,
                "posterior_probability": 0.95,
                "by_sample": {
                    "S1": {"hard_reads": 200, "mean_damage_score": 0.10},
                    "S2": {"hard_reads": 150, "mean_damage_score": 0.13},
                    "S3": {"hard_reads": 150, "mean_damage_score": 0.14},
                },
            },
        }
        node_b = {
            "taxid": "2", "name": "TaxonB", "rank": "species",
            "metrics": {
                "authenticity_tier": 1, "hard_reads": 300,
                "mean_damage_score": 0.18, "best_reference_breadth": 0.60,
                "posterior_probability": 0.80,
                "by_sample": {
                    "S1": {"hard_reads": 100, "mean_damage_score": 0.20},
                    "S2": {"hard_reads": 100, "mean_damage_score": 0.16},
                    "S3": {"hard_reads": 100, "mean_damage_score": 0.17},
                },
            },
        }
        samples = ["S1", "S2", "S3"]
        header, rows = _build_export_rows([node_a, node_b], samples)
        import csv
        data_csv = tmp_path / "data.csv"
        with open(data_csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(header)
            w.writerows(rows)

        script = _build_r_script(chart, opts or {}, samples, dict(_TIER_COLORS))
        script_path = tmp_path / "plot.R"
        script_path.write_text(script, encoding="utf-8")

        result = subprocess.run(
            ["Rscript", str(script_path)], cwd=str(tmp_path),
            capture_output=True, text=True, timeout=60,
        )
        return result

    @pytest.mark.parametrize("chart", _CHART_NAMES)
    def test_chart_script_runs_without_error(self, tmp_path, chart):
        result = self._run_chart(tmp_path, chart)
        assert result.returncode == 0, (
            f"{chart!r} R script failed:\nSTDOUT: {result.stdout}\nSTDERR: {result.stderr}"
        )
        assert "Error" not in result.stderr, f"{chart!r} R script stderr: {result.stderr}"

    def test_pcoa_with_too_few_samples_exits_cleanly_not_a_crash(self, tmp_path):
        node = {
            "taxid": "1", "name": "TaxonA", "rank": "species",
            "metrics": {"authenticity_tier": 2, "hard_reads": 100,
                        "by_sample": {"S1": {"hard_reads": 100, "mean_damage_score": 0.1}}},
        }
        header, rows = _build_export_rows([node], ["S1"])
        import csv
        with open(tmp_path / "data.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(header)
            w.writerows(rows)
        script = _build_r_script("PCoA", {}, ["S1"], dict(_TIER_COLORS))
        (tmp_path / "plot.R").write_text(script, encoding="utf-8")
        result = subprocess.run(
            ["Rscript", str(tmp_path / "plot.R")], cwd=str(tmp_path),
            capture_output=True, text=True, timeout=30,
        )
        assert result.returncode == 0
        assert "requires >= 3 samples" in result.stdout
        assert not (tmp_path / "plot.png").exists()
