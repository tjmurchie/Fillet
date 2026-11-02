"""Tests for plot.py data-loading and data-transformation helpers.

Plot-rendering functions (bar_chart, stacked_bar_chart, etc.) require
matplotlib; all tests here use the Agg backend so no display is needed.
"""
from __future__ import annotations

import csv
import os
import pytest

os.environ.setdefault("MPLBACKEND", "Agg")

# ---------------------------------------------------------------------------
# load_taxon_summary_tsv
# ---------------------------------------------------------------------------

class TestLoadTaxonSummaryTsv:
    def test_reads_tsv_file(self, tmp_path):
        from fillet.plot import load_taxon_summary_tsv
        f = tmp_path / "taxon_summary.tsv"
        f.write_text(
            "sample_id\ttaxid\tname\trank\tcumulative_hard_reads\n"
            "s1\t9\tBison bison\tspecies\t10\n",
            encoding="utf-8",
        )
        rows = load_taxon_summary_tsv(f)
        assert len(rows) == 1
        assert rows[0]["name"] == "Bison bison"
        assert rows[0]["cumulative_hard_reads"] == "10"

    def test_returns_list_of_dicts(self, tmp_path):
        from fillet.plot import load_taxon_summary_tsv
        f = tmp_path / "taxon_summary.tsv"
        f.write_text("taxid\tname\n9\tBison bison\n", encoding="utf-8")
        rows = load_taxon_summary_tsv(f)
        assert isinstance(rows, list)
        assert isinstance(rows[0], dict)

    def test_multiple_rows(self, tmp_path):
        from fillet.plot import load_taxon_summary_tsv
        f = tmp_path / "taxon_summary.tsv"
        f.write_text(
            "sample_id\ttaxid\tname\trank\tcumulative_hard_reads\n"
            "s1\t9\tBison bison\tspecies\t10\n"
            "s1\t10\tBos taurus\tspecies\t5\n",
            encoding="utf-8",
        )
        rows = load_taxon_summary_tsv(f)
        assert len(rows) == 2
        names = {r["name"] for r in rows}
        assert names == {"Bison bison", "Bos taurus"}


# ---------------------------------------------------------------------------
# pivot_for_plot
# ---------------------------------------------------------------------------

def _make_plot_rows():
    return [
        {"sample_id": "s1", "name": "Bison bison", "rank": "species", "cumulative_hard_reads": "10"},
        {"sample_id": "s1", "name": "Bos taurus",  "rank": "species", "cumulative_hard_reads": "5"},
        {"sample_id": "s2", "name": "Bison bison", "rank": "species", "cumulative_hard_reads": "8"},
    ]


class TestPivotForPlot:
    def test_returns_three_tuple(self):
        from fillet.plot import pivot_for_plot
        rows = _make_plot_rows()
        result = pivot_for_plot(rows)
        assert len(result) == 3

    def test_taxa_list_contains_expected_names(self):
        from fillet.plot import pivot_for_plot
        rows = _make_plot_rows()
        _, taxa, _ = pivot_for_plot(rows)
        assert "Bison bison" in taxa
        assert "Bos taurus" in taxa

    def test_sample_list_correct(self):
        from fillet.plot import pivot_for_plot
        rows = _make_plot_rows()
        _, _, samples = pivot_for_plot(rows)
        assert set(samples) == {"s1", "s2"}

    def test_rank_filter_excludes_other_ranks(self):
        from fillet.plot import pivot_for_plot
        rows = _make_plot_rows() + [
            {"sample_id": "s1", "name": "Bovidae", "rank": "family", "cumulative_hard_reads": "20"},
        ]
        _, taxa, _ = pivot_for_plot(rows, rank_filter="species")
        assert "Bovidae" not in taxa

    def test_min_reads_filter(self):
        from fillet.plot import pivot_for_plot
        rows = _make_plot_rows()
        # Bos taurus has 5 total reads; filter at 8 should exclude it
        _, taxa, _ = pivot_for_plot(rows, min_reads=8)
        assert "Bos taurus" not in taxa
        assert "Bison bison" in taxa

    def test_min_reads_computed_only_over_selected_samples(self):
        """2026-07 audit finding: min_reads used to be computed on the FULL
        (all-samples) totals before the `samples=` filter was applied, so a
        taxon could pass the min_reads threshold using reads from a sample
        the caller explicitly excluded, then appear with a misleadingly
        tiny count for the samples actually being plotted. Here 'Rare Taxon'
        has only 3 reads in s1 (the selected sample) but 100 more in s2
        (excluded) -- with samples=['s1'] and min_reads=10, it must NOT
        pass, since its selected-samples total (3) is below the threshold."""
        from fillet.plot import pivot_for_plot
        rows = [
            {"sample_id": "s1", "name": "Rare Taxon", "rank": "species", "cumulative_hard_reads": "3"},
            {"sample_id": "s2", "name": "Rare Taxon", "rank": "species", "cumulative_hard_reads": "100"},
        ]
        _, taxa, _ = pivot_for_plot(rows, samples=["s1"], min_reads=10)
        assert "Rare Taxon" not in taxa

    def test_empty_rows_returns_empty(self):
        from fillet.plot import pivot_for_plot
        df, taxa, samples = pivot_for_plot([])
        assert taxa == []
        assert samples == []

    def test_explicit_taxa_override(self):
        from fillet.plot import pivot_for_plot
        rows = _make_plot_rows()
        _, taxa, _ = pivot_for_plot(rows, taxa=["Bison bison"])
        assert taxa == ["Bison bison"]
        assert "Bos taurus" not in taxa

    def test_top_n_limits_taxa(self):
        from fillet.plot import pivot_for_plot
        rows = _make_plot_rows()
        _, taxa, _ = pivot_for_plot(rows, top_n=1)
        assert len(taxa) == 1
        assert taxa[0] == "Bison bison"  # highest total across samples


# ---------------------------------------------------------------------------
# bar_chart / stacked_bar_chart (smoke tests — returns a Figure object)
# ---------------------------------------------------------------------------

class TestBarChartSmoke:
    def test_bar_chart_returns_figure(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import bar_chart
        rows = _make_plot_rows()
        fig = bar_chart(rows)
        assert fig is not None
        plt.close("all")

    def test_bar_chart_empty_rows_returns_figure(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import bar_chart
        fig = bar_chart([])
        assert fig is not None
        plt.close("all")

    def test_stacked_bar_returns_figure(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stacked_bar_chart
        rows = _make_plot_rows()
        fig = stacked_bar_chart(rows)
        assert fig is not None
        plt.close("all")

    def test_bubble_plot_returns_figure(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import bubble_plot
        rows = _make_plot_rows()
        fig = bubble_plot(rows)
        assert fig is not None
        plt.close("all")

    def test_heatmap_returns_figure(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import heatmap
        rows = _make_plot_rows()
        fig = heatmap(rows)
        assert fig is not None
        plt.close("all")

    def test_save_figure_writes_file(self, tmp_path):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import bar_chart, save_figure
        rows = _make_plot_rows()
        fig = bar_chart(rows)
        out = tmp_path / "test_plot.png"
        save_figure(fig, out)
        assert out.exists()
        assert out.stat().st_size > 0
        plt.close("all")

    def test_damage_distribution_returns_figure(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import damage_distribution
        rows = [
            {"name": "Bison bison", "sample_id": "s1", "mean_damage_score": "0.25"},
            {"name": "Bos taurus",  "sample_id": "s1", "mean_damage_score": "0.10"},
        ]
        fig = damage_distribution(rows)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_plot_returns_figure(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_plot
        rows = [
            {"sample_id": "s1", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "10", "depth_cm": "10"},
            {"sample_id": "s2", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "8",  "depth_cm": "20"},
            {"sample_id": "s2", "name": "Bos taurus",  "rank": "species",
             "cumulative_hard_reads": "5",  "depth_cm": "20"},
        ]
        fig = stratigraphic_plot(rows)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_plot_empty_returns_figure(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_plot
        fig = stratigraphic_plot([])
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_plot_normalize_returns_figure(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_plot
        rows = [
            {"sample_id": "s1", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "10", "depth_cm": "5"},
        ]
        fig = stratigraphic_plot(rows, normalize=True)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_plot_accepts_samples_kwarg_and_filters(self):
        """Audit finding (2026-07-15): stratigraphic_plot() had no `samples`
        parameter at all, while cmd_plot's CLI wiring unconditionally passes
        samples=args.samples for every plot type -- fillet plot --type strat
        crashed with TypeError on every real invocation. Confirms the param
        now exists AND actually restricts which samples are plotted (not
        just accepted-and-ignored)."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_plot
        rows = [
            {"sample_id": "s1", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "10", "depth_cm": "10"},
            {"sample_id": "s2", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "8",  "depth_cm": "20"},
        ]
        fig = stratigraphic_plot(rows, samples=["s1"])
        assert fig is not None
        ax_taxa = fig.axes[0]
        # y-tick labels embed the (filtered) sample IDs, e.g. "s1\n(10 cm)"
        ytick_labels = [t.get_text() for t in ax_taxa.get_yticklabels()]
        assert any("s1" in lbl for lbl in ytick_labels)
        assert not any("s2" in lbl for lbl in ytick_labels)
        plt.close("all")

    def test_bar_chart_normalize_returns_figure(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import bar_chart
        rows = _make_plot_rows()
        fig = bar_chart(rows, normalize=True)
        assert fig is not None
        plt.close("all")

    def test_stacked_bar_empty_returns_figure(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stacked_bar_chart
        fig = stacked_bar_chart([])
        assert fig is not None
        plt.close("all")

    def test_stacked_bar_normalize_returns_figure(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stacked_bar_chart
        rows = _make_plot_rows()
        fig = stacked_bar_chart(rows, normalize=True)
        assert fig is not None
        plt.close("all")

    def test_bubble_plot_empty_returns_figure(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import bubble_plot
        fig = bubble_plot([])
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_paleoclimate_with_radiocarbon(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        from fillet.paleoclimate import RadiocarbonDate
        rows = [
            {"sample_id": "s1", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "10", "depth_cm": "10", "age_BP": "500"},
            {"sample_id": "s2", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "8", "depth_cm": "20", "age_BP": "1000"},
        ]
        dates = [RadiocarbonDate(name="s1", depth_cm=10.0, median_BP=750.0,
                                 lo68=700.0, hi68=800.0, lo95=650.0, hi95=850.0)]
        fig = stratigraphic_with_paleoclimate(rows, radiocarbon_dates=dates)
        assert fig is not None
        plt.close("all")


# ---------------------------------------------------------------------------
# load_climate_series
# ---------------------------------------------------------------------------

class TestLoadClimateSeries:
    def test_loads_tsv_file(self, tmp_path):
        from fillet.plot import load_climate_series
        f = tmp_path / "climate.tsv"
        f.write_text("age_BP\tvalue\n1000\t-2.5\n2000\t-3.1\n", encoding="utf-8")
        rows = load_climate_series(f)
        assert len(rows) == 2
        assert rows[0]["age_BP"] == "1000"
        assert rows[0]["value"] == "-2.5"

    def test_loads_csv_file(self, tmp_path):
        from fillet.plot import load_climate_series
        f = tmp_path / "climate.csv"
        f.write_text("age_BP,value\n500,1.0\n1500,2.0\n", encoding="utf-8")
        rows = load_climate_series(f)
        assert len(rows) == 2
        assert rows[1]["age_BP"] == "1500"

    def test_returns_list_of_dicts(self, tmp_path):
        from fillet.plot import load_climate_series
        f = tmp_path / "data.csv"
        f.write_text("col1,col2\na,b\n")
        rows = load_climate_series(f)
        assert isinstance(rows, list)
        assert isinstance(rows[0], dict)


# ---------------------------------------------------------------------------
# _palette
# ---------------------------------------------------------------------------

class TestPalette:
    def test_returns_n_colors(self):
        import matplotlib
        matplotlib.use("Agg")
        from fillet.plot import _palette
        colors = _palette(5)
        assert len(colors) == 5

    def test_tab20_for_more_than_10(self):
        import matplotlib
        matplotlib.use("Agg")
        from fillet.plot import _palette
        colors = _palette(15)
        assert len(colors) == 15

    def test_single_color(self):
        import matplotlib
        matplotlib.use("Agg")
        from fillet.plot import _palette
        colors = _palette(1)
        assert len(colors) == 1


# ---------------------------------------------------------------------------
# stratigraphic_with_climate
# ---------------------------------------------------------------------------

class TestStratigraphicWithClimate:
    def _rows(self):
        return [
            {"sample_id": "s1", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "10", "depth_cm": "10"},
            {"sample_id": "s2", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "8", "depth_cm": "20"},
        ]

    def test_returns_figure_no_climate(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_climate
        fig = stratigraphic_with_climate(self._rows(), climate_series=None)
        assert fig is not None
        plt.close("all")

    def test_returns_figure_with_climate(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_climate
        climate = [{"age_BP": "10", "value": "-2.5"}, {"age_BP": "20", "value": "-3.0"}]
        fig = stratigraphic_with_climate(self._rows(), climate_series=climate)
        assert fig is not None
        plt.close("all")

    def test_accepts_samples_kwarg(self):
        """Audit finding (2026-07-15): no `samples` parameter existed at all,
        while cmd_plot's CLI wiring unconditionally passes samples=args.samples
        for every plot type -- fillet plot --type strat-climate crashed with
        TypeError on every real invocation, regardless of --climate-file."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_climate
        fig = stratigraphic_with_climate(self._rows(), samples=["s1"])
        assert fig is not None
        plt.close("all")


# ---------------------------------------------------------------------------
# stratigraphic_with_paleoclimate
# ---------------------------------------------------------------------------

class TestStratigraphicWithPaleoclimate:
    def _rows(self):
        return [
            {"sample_id": "s1", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "10", "depth_cm": "10", "age_BP": "500"},
            {"sample_id": "s2", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "8", "depth_cm": "20", "age_BP": "1000"},
        ]

    def test_returns_figure_minimal(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        fig = stratigraphic_with_paleoclimate(self._rows())
        assert fig is not None
        plt.close("all")

    def test_accepts_samples_kwarg(self):
        """Same audit finding as stratigraphic_with_climate's own test above --
        this is the code path fillet plot --type strat-climate --show-lr04
        (or any other bundled-overlay flag) actually takes."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        fig = stratigraphic_with_paleoclimate(self._rows(), samples=["s1"], show_lr04=True)
        assert fig is not None
        plt.close("all")

    def test_returns_figure_with_lr04(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        fig = stratigraphic_with_paleoclimate(self._rows(), show_lr04=True)
        assert fig is not None
        plt.close("all")

    def test_returns_figure_with_mis(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        fig = stratigraphic_with_paleoclimate(self._rows(), show_mis=True)
        assert fig is not None
        plt.close("all")


# ---------------------------------------------------------------------------
# 2026-07 audit finding: ax_taxa's y-axis is a discrete index (0..N-1) with
# real depth/age shown only as a tick LABEL, never as the bar's actual
# y-DATA-coordinate. Every panel that shares ax_taxa's y-axis (climate
# overlays, radiocarbon dates, MIS shading, legacy zone_boundaries) used to
# plot using RAW age/depth values instead -- matplotlib's `sharey` then
# autoscaled the shared axis to whichever data dominated (often the climate
# curve, spanning thousands to millions of years), squeezing the taxa bars
# into an invisible sliver. Confirmed via `ax.get_ylim()` before the fix:
# a 3-sample plot with ages up to 12000 BP produced ylim ~(12600, -600)
# instead of the correct ~(2.5, -0.5) index range. Fixed via a new
# _age_to_yindex() interpolation helper used by every affected panel.
# ---------------------------------------------------------------------------

class TestAgeToYindex:
    def test_interpolates_between_anchors(self):
        from fillet.plot import _age_to_yindex
        # sorted_depths descending (oldest first), y = matching index 0..2
        sorted_depths = [10000.0, 5000.0, 0.0]
        y = [0, 1, 2]
        result = _age_to_yindex([2500.0], sorted_depths, y)
        assert result[0] == pytest.approx(1.5)

    def test_exact_anchor_values_map_exactly(self):
        from fillet.plot import _age_to_yindex
        sorted_depths = [10000.0, 5000.0, 0.0]
        y = [0, 1, 2]
        result = _age_to_yindex([10000.0, 5000.0, 0.0], sorted_depths, y)
        assert list(result) == pytest.approx([0.0, 1.0, 2.0])

    def test_out_of_range_ages_clip_to_endpoints(self):
        from fillet.plot import _age_to_yindex
        sorted_depths = [10000.0, 5000.0, 0.0]
        y = [0, 1, 2]
        result = _age_to_yindex([999999.0, -999999.0], sorted_depths, y)
        assert result[0] == pytest.approx(0.0)
        assert result[1] == pytest.approx(2.0)


class TestStratigraphicYAxisCoordinateFix:
    def _rows_wide_age_range(self):
        return [
            {"sample_id": "s1", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "10", "age_BP": "1000"},
            {"sample_id": "s2", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "8", "age_BP": "5000"},
            {"sample_id": "s3", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "6", "age_BP": "12000"},
        ]

    def test_paleoclimate_with_lr04_ylim_stays_in_index_range(self):
        """LR04 spans up to 5.3 million years BP -- if the climate curve were
        plotted in raw age units on ax_taxa's shared (0..N-1 index) y-axis,
        the shared ylim would blow out to that scale. It must stay bounded
        to roughly the 3-sample index range instead."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        fig = stratigraphic_with_paleoclimate(self._rows_wide_age_range(), use_age=True, show_lr04=True)
        for ax in fig.get_axes():
            lo, hi = sorted(ax.get_ylim())
            assert -1.0 <= lo and hi <= 3.0, f"ylim {ax.get_ylim()} escaped the 3-sample index range"
        plt.close("all")

    def test_paleoclimate_with_mis_ylim_stays_in_index_range(self):
        """Real MIS boundaries start at 14000 BP (MIS 1/2) -- the sample ages
        must actually straddle a real boundary for this test to exercise the
        shading code at all (a narrower age range that stays entirely below
        14000 BP would make every boundary get skipped by the age-overlap
        check, passing vacuously regardless of whether the bug is fixed)."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        rows = self._rows_wide_age_range() + [
            {"sample_id": "s4", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "4", "age_BP": "20000"},
        ]
        fig = stratigraphic_with_paleoclimate(rows, use_age=True, show_mis=True)
        for ax in fig.get_axes():
            lo, hi = sorted(ax.get_ylim())
            assert -1.0 <= lo and hi <= 4.0, f"ylim {ax.get_ylim()} escaped the 4-sample index range"
        plt.close("all")

    def test_paleoclimate_with_radiocarbon_ylim_stays_in_index_range(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.paleoclimate import RadiocarbonDate
        from fillet.plot import stratigraphic_with_paleoclimate
        dates = [RadiocarbonDate(name="d1", depth_cm=None, median_BP=6000, lo68=5800, hi68=6200, lo95=5600, hi95=6400)]
        fig = stratigraphic_with_paleoclimate(
            self._rows_wide_age_range(), use_age=True, radiocarbon_dates=dates,
        )
        for ax in fig.get_axes():
            lo, hi = sorted(ax.get_ylim())
            assert -1.0 <= lo and hi <= 3.0, f"ylim {ax.get_ylim()} escaped the 3-sample index range"
        plt.close("all")

    def test_legacy_climate_ylim_stays_in_index_range(self):
        """Same coordinate-system bug in the legacy stratigraphic_with_climate
        two-panel function (climate proxy CSV panel), fixed the same way."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_climate
        climate = [{"age_BP": "500", "value": "1.0"}, {"age_BP": "13000", "value": "5.0"}]
        fig = stratigraphic_with_climate(self._rows_wide_age_range(), climate_series=climate, use_age=True)
        for ax in fig.get_axes():
            lo, hi = sorted(ax.get_ylim())
            assert -1.0 <= lo and hi <= 3.0, f"ylim {ax.get_ylim()} escaped the 3-sample index range"
        plt.close("all")

    def test_legacy_climate_empty_pivot_does_not_crash(self):
        """Edge case introduced by the fix: when pivot is empty, sorted_depths
        is never populated inside the taxa-panel branch -- the climate panel
        must not raise a NameError/interpolation error, just skip plotting."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_climate
        climate = [{"age_BP": "500", "value": "1.0"}]
        fig = stratigraphic_with_climate([], climate_series=climate, use_age=True)
        assert fig is not None
        plt.close("all")


class TestPlotCoverageGaps:
    def _rows(self):
        return [
            {"sample_id": "s1", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "10", "depth_cm": "10", "age_BP": "500"},
            {"sample_id": "s2", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "8",  "depth_cm": "20", "age_BP": "1000"},
        ]

    def test_heatmap_empty_returns_figure(self):
        """Lines 281-283: heatmap with empty rows returns a figure with 'No data'."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import heatmap
        fig = heatmap([])
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_plot_nonnumeric_depth_ignored(self):
        """Lines 348-349: non-numeric depth value is silently skipped."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_plot
        rows = self._rows() + [
            {"sample_id": "s3", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "5", "depth_cm": "NOT_A_NUMBER"},
        ]
        fig = stratigraphic_plot(rows)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_paleoclimate_empty_returns_figure(self):
        """Lines 618-620: empty rows produce a 'No data' figure."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        fig = stratigraphic_with_paleoclimate([])
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_paleoclimate_gisp2_b(self):
        """Line 590: show_gisp2_b=True loads GISP2 B-core series."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        fig = stratigraphic_with_paleoclimate(self._rows(), show_gisp2_b=True)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_paleoclimate_gisp2_d(self):
        """Line 592: show_gisp2_d=True loads GISP2 D-core series."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        fig = stratigraphic_with_paleoclimate(self._rows(), show_gisp2_d=True)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_paleoclimate_extra_series(self):
        """Line 594: extra_series appended to active climate list."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
        from fillet.plot import stratigraphic_with_paleoclimate
        from fillet.paleoclimate import ClimateSeries
        extra = ClimateSeries(
            key="custom", label="Custom", ages_BP=np.array([0.0, 2000.0]),
            values=np.array([-1.0, -2.0]), units="test",
        )
        fig = stratigraphic_with_paleoclimate(self._rows(), extra_series=[extra])
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_paleoclimate_lr04_mis(self):
        """Lines 661-663, 670: LR04 climate panel with MIS shading."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        fig = stratigraphic_with_paleoclimate(self._rows(), show_lr04=True, show_mis=True)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_paleoclimate_14c_with_mis(self):
        """Line 682: radiocarbon panel with MIS shading."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.paleoclimate import RadiocarbonDate
        from fillet.plot import stratigraphic_with_paleoclimate
        dates = [RadiocarbonDate(name="s1", depth_cm=10.0, median_BP=500.0,
                                 lo68=480.0, hi68=520.0, lo95=460.0, hi95=540.0)]
        fig = stratigraphic_with_paleoclimate(
            self._rows(), radiocarbon_dates=dates, show_mis=True
        )
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_paleoclimate_14c_outside_range(self):
        """Lines 506-508: radiocarbon dates well outside the age range are skipped."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.paleoclimate import RadiocarbonDate
        from fillet.plot import stratigraphic_with_paleoclimate
        # median_BP=50000 is far outside the sample age range (500-1000)
        dates = [RadiocarbonDate(name="s_old", depth_cm=100.0, median_BP=50000.0,
                                 lo68=49000.0, hi68=51000.0, lo95=48000.0, hi95=52000.0)]
        fig = stratigraphic_with_paleoclimate(self._rows(), radiocarbon_dates=dates)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_paleoclimate_zone_boundaries(self):
        """Lines 686-690: legacy zone_boundaries are rendered."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        zones = [{"start": 400, "end": 700, "label": "Zone A"}]
        fig = stratigraphic_with_paleoclimate(self._rows(), zone_boundaries=zones)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_paleoclimate_normalize(self):
        """Lines 639-640: normalize=True divides by column totals."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        fig = stratigraphic_with_paleoclimate(self._rows(), normalize=True)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_climate_with_series(self):
        """Lines 749-750, 758-759: climate_series with data are plotted."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_climate
        climate = [{"age_BP": "500", "value": "-2.5"},
                   {"age_BP": "1000", "value": "-3.0"}]
        rows = self._rows()
        fig = stratigraphic_with_climate(rows, climate_series=climate)
        assert fig is not None
        plt.close("all")

    def _old_rows(self):
        """Rows with age_BP in ~10000-20000 range to overlap MIS boundaries."""
        return [
            {"sample_id": "s1", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "10", "depth_cm": "10", "age_BP": "10000"},
            {"sample_id": "s2", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "8",  "depth_cm": "20", "age_BP": "20000"},
        ]

    def test_shade_mis_on_ax_overlap(self):
        """Lines 457-466: MIS boundary overlapping sample age range executes clipping/drawing."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        # age_BP 10000-20000 overlaps the MIS 1/2 boundary at ~14000 BP
        fig = stratigraphic_with_paleoclimate(self._old_rows(), show_mis=True, show_lr04=True)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_paleoclimate_14c_below_range(self):
        """Line 506: radiocarbon date well below age_min is skipped (continue)."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.paleoclimate import RadiocarbonDate
        from fillet.plot import stratigraphic_with_paleoclimate
        # age range is 500-1000 BP; threshold is 500 - 0.3*500 = 350; median_BP=100 < 350
        dates = [RadiocarbonDate(name="s_young", depth_cm=1.0, median_BP=100.0,
                                 lo68=90.0, hi68=110.0, lo95=80.0, hi95=120.0)]
        fig = stratigraphic_with_paleoclimate(self._rows(), radiocarbon_dates=dates)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_paleoclimate_nonnumeric_age(self):
        """Lines 630-631: non-numeric age_BP in stratigraphic_with_paleoclimate is silently skipped."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_paleoclimate
        rows = self._rows() + [
            {"sample_id": "s3", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "5", "depth_cm": "30", "age_BP": "NOT_A_NUMBER"},
        ]
        fig = stratigraphic_with_paleoclimate(rows)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_climate_nonnumeric_depth(self):
        """Lines 749-750: non-numeric depth in stratigraphic_with_climate is silently skipped."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_climate
        rows = self._rows() + [
            {"sample_id": "s3", "name": "Bison bison", "rank": "species",
             "cumulative_hard_reads": "5", "depth_cm": "NOT_A_NUMBER"},
        ]
        fig = stratigraphic_with_climate(rows)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_climate_normalize(self):
        """Lines 758-759: normalize=True in stratigraphic_with_climate divides by column totals."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_climate
        fig = stratigraphic_with_climate(self._rows(), normalize=True)
        assert fig is not None
        plt.close("all")

    def test_stratigraphic_with_climate_nonnumeric_climate_data(self):
        """Lines 778-779: non-numeric climate values are silently skipped."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import stratigraphic_with_climate
        climate = [{"age_BP": "NOT_A_NUMBER", "value": "BAD"},
                   {"age_BP": "500", "value": "-2.5"}]
        fig = stratigraphic_with_climate(self._rows(), climate_series=climate)
        assert fig is not None
        plt.close("all")

    def test_damage_distribution_nonnumeric_damage_score(self):
        """Lines 816-817, 829-830: non-numeric mean_damage_score values are silently skipped."""
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.plot import damage_distribution
        rows = [
            {"sample_id": "s1", "name": "Bison bison", "mean_damage_score": "0.05"},
            {"sample_id": "s2", "name": "Bison bison", "mean_damage_score": "NOT_A_NUMBER"},
            {"sample_id": "s1", "name": "Bos taurus",  "mean_damage_score": "INVALID"},
            {"sample_id": "s2", "name": "Bos taurus",  "mean_damage_score": "0.03"},
        ]
        fig = damage_distribution(rows)
        assert fig is not None
        plt.close("all")


# ---------------------------------------------------------------------------
# paleoclimate.py coverage gaps — defensive branches in bundled data parsers
# ---------------------------------------------------------------------------

class TestPaleoClimateCoverageGaps:
    """Test defensive error-handling branches in paleoclimate data loaders.

    Each loader reads a bundled file; we monkeypatch _DATA_DIR to a temp
    directory containing a minimal valid file plus malformed lines.
    """

    def _write_lr04(self, path, extra_lines=""):
        """Write a minimal lr04 file with valid data + optional extra lines."""
        path.write_text(
            "Header line — not numeric\n"
            + extra_lines
            + "0.0\t3.23\t0.05\n"
            "1.0\t3.45\t0.06\n",
            encoding="utf-8",
        )

    def test_lr04_short_line_skipped(self, tmp_path, monkeypatch):
        """Line 112: a line with < 2 tab-fields after header is skipped."""
        import fillet.paleoclimate as pc
        monkeypatch.setattr(pc, "_DATA_DIR", tmp_path)
        f = tmp_path / "lr04_benthic_d18O.txt"
        # After header, insert a single-field line (no tab) then valid data
        f.write_text(
            "Header line — not numeric\n"
            "0.0\t3.23\t0.05\n"
            "nofields\n"           # parsed after past_header=True; split → 1 part → skip
            "2.0\t3.10\t0.04\n",
            encoding="utf-8",
        )
        result = pc.load_lr04()
        assert len(result.ages_BP) >= 2

    def test_lr04_invalid_values_skipped(self, tmp_path, monkeypatch):
        """Lines 118-119: ValueError when float() fails on data row is swallowed."""
        import fillet.paleoclimate as pc
        monkeypatch.setattr(pc, "_DATA_DIR", tmp_path)
        f = tmp_path / "lr04_benthic_d18O.txt"
        f.write_text(
            "Header line\n"
            "0.0\t3.23\n"
            "BAD\tVALUE\n"         # float("BAD") → ValueError → continue
            "1.0\t3.50\n",
            encoding="utf-8",
        )
        result = pc.load_lr04()
        assert len(result.ages_BP) == 2

    def test_mis_blank_line_skipped(self, tmp_path, monkeypatch):
        """Line 144: blank lines in mis_boundaries.txt are skipped."""
        import fillet.paleoclimate as pc
        monkeypatch.setattr(pc, "_DATA_DIR", tmp_path)
        f = tmp_path / "mis_boundaries.txt"
        f.write_text(
            "MIS\tLR04\n"
            "Boundary\tAge(ka)\n"
            "\n"                    # blank line → stripped to "" → continue
            "1/2\t14\n"
            "2/3\t29\n",
            encoding="utf-8",
        )
        result = pc.load_mis_boundaries()
        assert len(result) == 2

    def test_mis_short_line_skipped(self, tmp_path, monkeypatch):
        """Line 156: a line with < 2 parts in mis_boundaries.txt is skipped."""
        import fillet.paleoclimate as pc
        monkeypatch.setattr(pc, "_DATA_DIR", tmp_path)
        f = tmp_path / "mis_boundaries.txt"
        f.write_text(
            "MIS\tLR04\n"
            "Boundary\tAge(ka)\n"
            "onlyone\n"             # 1 part → skip
            "1/2\t14\n",
            encoding="utf-8",
        )
        result = pc.load_mis_boundaries()
        assert len(result) == 1

    def test_mis_invalid_age_skipped(self, tmp_path, monkeypatch):
        """Lines 161-162: ValueError for non-numeric age in mis_boundaries.txt is swallowed."""
        import fillet.paleoclimate as pc
        monkeypatch.setattr(pc, "_DATA_DIR", tmp_path)
        f = tmp_path / "mis_boundaries.txt"
        f.write_text(
            "MIS\tLR04\n"
            "Boundary\tAge(ka)\n"
            "1/2\tBAD_AGE\n"        # float("BAD_AGE") → ValueError → continue
            "2/3\t29\n",
            encoding="utf-8",
        )
        result = pc.load_mis_boundaries()
        assert len(result) == 1
        assert result[0].label == "2/3"

    def test_gisp2_b_short_line_skipped(self, tmp_path, monkeypatch):
        """Line 187: a line with < 4 parts in gisp2_b is skipped."""
        import fillet.paleoclimate as pc
        monkeypatch.setattr(pc, "_DATA_DIR", tmp_path)
        f = tmp_path / "gisp2_b_accumulation.txt"
        f.write_text(
            "age_CE\tage_calBP\tdepth_m\tthick_m\n"  # header
            "too\tfew\n"              # < 4 fields → skip
            "1950\t0\t0.0\t0.002\n"
            "1900\t50\t2.0\t0.003\n",
            encoding="utf-8",
        )
        result = pc.load_gisp2_b()
        assert len(result.ages_BP) == 2

    def test_gisp2_b_invalid_values_skipped(self, tmp_path, monkeypatch):
        """Lines 193-194: ValueError for bad float in gisp2_b is swallowed."""
        import fillet.paleoclimate as pc
        monkeypatch.setattr(pc, "_DATA_DIR", tmp_path)
        f = tmp_path / "gisp2_b_accumulation.txt"
        f.write_text(
            "age_CE\tage_calBP\tdepth_m\tthick_m\n"
            "BAD\tBAD\t0.0\t0.002\n"   # float("BAD") → ValueError → continue
            "1950\t0\t0.0\t0.002\n",
            encoding="utf-8",
        )
        result = pc.load_gisp2_b()
        assert len(result.ages_BP) == 1

    def test_gisp2_d_short_line_skipped(self, tmp_path, monkeypatch):
        """Line 231: a line with < 2 parts in gisp2_d is skipped."""
        import fillet.paleoclimate as pc
        monkeypatch.setattr(pc, "_DATA_DIR", tmp_path)
        f = tmp_path / "gisp2_d_age_model.txt"
        f.write_text(
            "depth_m\tage_calBP\n"  # header
            "onlyone\n"             # < 2 fields → skip
            "0.0\t0\n"
            "100.0\t10000\n",
            encoding="utf-8",
        )
        result = pc.load_gisp2_d()
        assert len(result.ages_BP) == 2

    def test_gisp2_d_invalid_values_skipped(self, tmp_path, monkeypatch):
        """Lines 237-238: ValueError for bad float in gisp2_d is swallowed."""
        import fillet.paleoclimate as pc
        monkeypatch.setattr(pc, "_DATA_DIR", tmp_path)
        f = tmp_path / "gisp2_d_age_model.txt"
        f.write_text(
            "depth_m\tage_calBP\n"
            "BAD\tBAD\n"            # float("BAD") → ValueError → continue
            "0.0\t0\n",
            encoding="utf-8",
        )
        result = pc.load_gisp2_d()
        assert len(result.ages_BP) == 1

    def test_gisp2_d18o_loads_bundled_data(self):
        """load_gisp2_d18o() returns a ClimateSeries from the bundled file."""
        import fillet.paleoclimate as pc
        result = pc.load_gisp2_d18o()
        assert result.key == "gisp2_d18o"
        assert len(result.ages_BP) > 100
        assert result.ages_BP[0] <= result.ages_BP[-1]  # ascending
        assert "SMOW" in result.units

    def test_gisp2_d18o_in_bundled_series(self):
        """gisp2_d18o key appears in BUNDLED_SERIES and SERIES_DESCRIPTIONS."""
        from fillet.paleoclimate import BUNDLED_SERIES, SERIES_DESCRIPTIONS
        assert "gisp2_d18o" in BUNDLED_SERIES
        assert "gisp2_d18o" in SERIES_DESCRIPTIONS

    def test_gisp2_d18o_invalid_values_skipped(self, tmp_path, monkeypatch):
        """ValueError for bad float in gisp2_d18o is swallowed."""
        import fillet.paleoclimate as pc
        monkeypatch.setattr(pc, "_DATA_DIR", tmp_path)
        f = tmp_path / "gisp2_d18o.txt"
        f.write_text(
            "depth_top_m\td18O_smow\tage_top_calBP\n"
            "BAD\tBAD\tBAD\n"
            "1.0\t-36.0\t500\n",
            encoding="utf-8",
        )
        result = pc.load_gisp2_d18o()
        assert len(result.ages_BP) == 1
        assert result.ages_BP[0] == 500.0


class TestWriteViewerSqliteSampleMeta:
    """Tests for write_viewer_sqlite() sample_metadata parameter and schema_version bump."""

    def _make_taxonomy(self):
        from fillet.taxonomy import Taxonomy
        tax = Taxonomy.__new__(Taxonomy)
        tax.taxa = {}
        tax.root_taxid = "1"
        tax._parents = {}
        tax._children = {}
        tax._names = {}
        tax._ranks = {}
        return tax

    def test_schema_version_is_8(self):
        # Bumped 4->5, 2026-07-15: simulation_summary gained n_TP_conservative.
        # Bumped 5->6, 2026-08-18: simulation_summary gained n_FP_{moderate,severe}_
        # {species,ancestral}; simulation_truth gained fp_specificity.
        # Bumped 6->7, 2026-09-12: read_assignment gained best_subject_id (indexed
        # column, avoids a full payload_json scan for assembly-candidate lookups).
        # Bumped 7->8: simulation_summary gained n_input_reads/n_never_aligned/
        # recall_of_input/mean_tas_of_input (true-input-denominator columns,
        # populated only when a query FASTA was supplied at scoring time).
        from fillet.viewer_sqlite import SCHEMA_VERSION
        assert SCHEMA_VERSION == 8

    def test_sample_meta_table_created(self, tmp_path):
        import sqlite3
        from fillet.viewer_sqlite import write_viewer_sqlite
        path = tmp_path / "test.fillet"
        write_viewer_sqlite(path, self._make_taxonomy(), [], [])
        con = sqlite3.connect(str(path))
        tables = {r[0] for r in con.execute(
            "SELECT name FROM sqlite_master WHERE type='table'"
        ).fetchall()}
        assert "sample_meta" in tables
        con.close()

    def test_sample_meta_written(self, tmp_path):
        import sqlite3
        from fillet.viewer_sqlite import write_viewer_sqlite
        path = tmp_path / "test.fillet"
        write_viewer_sqlite(path, self._make_taxonomy(), [], [], sample_metadata={
            "sA": {"age_BP": 5000.0, "depth_cm": 25.0, "site_name": "Cave A"},
            "sB": {"age_BP": 10000.0, "latitude": 50.1, "longitude": -125.3},
        })
        con = sqlite3.connect(str(path))
        rows = {r[0]: r for r in con.execute(
            "SELECT sample_id, age_BP, depth_cm, site_name, latitude, longitude FROM sample_meta"
        ).fetchall()}
        con.close()
        assert rows["sA"][1] == 5000.0
        assert rows["sA"][2] == 25.0
        assert rows["sA"][3] == "Cave A"
        assert rows["sB"][1] == 10000.0
        assert rows["sB"][4] == pytest.approx(50.1)

    def test_sample_meta_none_skips(self, tmp_path):
        import sqlite3
        from fillet.viewer_sqlite import write_viewer_sqlite
        path = tmp_path / "test.fillet"
        write_viewer_sqlite(path, self._make_taxonomy(), [], [], sample_metadata=None)
        con = sqlite3.connect(str(path))
        count = con.execute("SELECT COUNT(*) FROM sample_meta").fetchone()[0]
        con.close()
        assert count == 0

    def test_sample_meta_schema_version_in_db(self, tmp_path):
        import sqlite3
        from fillet.viewer_sqlite import write_viewer_sqlite, SCHEMA_VERSION
        path = tmp_path / "test.fillet"
        write_viewer_sqlite(path, self._make_taxonomy(), [], [])
        con = sqlite3.connect(str(path))
        ver = con.execute("SELECT value FROM meta WHERE key='schema_version'").fetchone()[0]
        con.close()
        assert int(ver) == SCHEMA_VERSION
