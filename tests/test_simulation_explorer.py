"""Tests for fillet.gui.simulation_explorer -- Item 7 Stage A (Simulation
Explorer window: Scorecard figures + Per-Taxon tab + cross-linking to the
main tree), Stage B (FP Explorer: magnets table, confusion chart, paginated
read drill-down), Stage C (Origin-vs-Called metric comparison + Severity
Breakdown tab), and Stage D (Cross-Scenario comparison, stretch). GUI-side
aggregation/visualisation only -- no new scoring logic, reuses
ViewerDB.simulation_summary()/fp_confusion_summary()/simulation_reads()/
simulation_sample_ids()/taxon_metrics()/lca_rank_between() exactly as the
existing Simulation dock/tab already do.
"""
from __future__ import annotations

import tempfile
from pathlib import Path

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.relic_lca import ReadAssignment, TaxonSummary  # noqa: E402
from fillet.taxonomy import Taxonomy  # noqa: E402
from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB  # noqa: E402
from fillet.gui.simulation_explorer import (  # noqa: E402
    ScorecardPanel, SimulationExplorerWindow, FPExplorerPanel, SeverityBreakdownPanel,
    CrossScenarioPanel, _find_classifier_tas_summary, _severity_tier,
)
from fillet.gui.simulation_panel import aggregate_simulation_summary  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _make_tax() -> Taxonomy:
    lines_nodes = "1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tspecies\t|\n3\t|\t1\t|\tspecies\t|\n"
    lines_names = (
        "1\t|\tall\t|\t\t|\tscientific name\t|\n"
        "2\t|\tTestSpeciesA\t|\t\t|\tscientific name\t|\n"
        "3\t|\tTestSpeciesB\t|\t\t|\tscientific name\t|\n"
    )
    with tempfile.TemporaryDirectory() as d:
        nodes = Path(d) / "nodes.dmp"
        names = Path(d) / "names.dmp"
        nodes.write_text(lines_nodes)
        names.write_text(lines_names)
        return Taxonomy.from_paths(nodes=str(nodes), names=str(names))


def _assignment(taxid, sid="S1", read_id="r1"):
    return ReadAssignment(
        read_id=read_id, sample_id=sid, assigned_taxid=taxid,
        assigned_name="", assigned_rank="",
        posterior=0.9, entropy=0.1,
        status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=taxid, best_hit_name="",
        best_bitscore=300.0, best_pident=95.0, best_qcov=0.9, best_evalue=0.0,
        best_subject_id="acc1",
        lca_taxid=taxid, lca_name="",
    )


def _sim_read_row(read_id, true_taxid, called_taxid, category="TP_exact", fp_specificity=None):
    return {
        "read_id": read_id, "true_taxid": true_taxid, "called_taxid": called_taxid,
        "category": category, "lineage_recall": 1.0, "lineage_divergence": 0.0, "tas": 1.0,
        "fp_specificity": fp_specificity,
    }


def _sim_taxon_row(taxid, name="TestSpecies", n_simulated=10, n_TP_exact=8, n_near_TP=0,
                    n_pTP=0, n_FP_moderate=0, n_FP_severe=0, n_unclassified=2, n_TN=0,
                    recall=0.8, divergence=0.0, mean_tas=0.8):
    return {
        "taxid": taxid, "name": name, "n_simulated": n_simulated, "n_TP_exact": n_TP_exact,
        "n_near_TP": n_near_TP, "n_pTP": n_pTP, "n_FP_moderate": n_FP_moderate,
        "n_FP_severe": n_FP_severe, "n_unclassified": n_unclassified, "n_TN": n_TN,
        "recall": recall, "divergence": divergence, "mean_tas": mean_tas,
    }


def _write_sim_db(tmp_path, sample_id="S1", taxon_rows=None, read_rows=None):
    tax = _make_tax()
    db_path = tmp_path / "v.fillet"
    write_viewer_sqlite(
        db_path, tax, [_assignment("2"), _assignment("3")], [],
        simulation_sample_id=sample_id,
        simulation_read_rows=read_rows or [_sim_read_row("r1", "2", "2")],
        simulation_taxon_rows=taxon_rows or [_sim_taxon_row("2", n_simulated=10, n_TP_exact=8, n_unclassified=2)],
    )
    return db_path


class TestAggregateSimulationSummaryExtraction:
    """aggregate_simulation_summary() was extracted out of
    SimulationSummaryPanel._render() so the Explorer's Scorecard and the
    existing dock compute identical numbers from one formula."""

    def test_matches_hand_computed_values(self):
        summary = {
            "2": _sim_taxon_row("2", n_simulated=10, n_TN=2, n_FP_moderate=1, n_FP_severe=0,
                                 n_unclassified=1, mean_tas=0.8, divergence=0.1),
            "3": _sim_taxon_row("3", n_simulated=20, n_TN=0, n_FP_moderate=2, n_FP_severe=1,
                                 n_unclassified=3, mean_tas=0.6, divergence=0.3),
        }
        agg = aggregate_simulation_summary(summary)
        assert agg["n_taxa"] == 2
        assert agg["total_sim"] == 30
        assert agg["total_TN"] == 2
        assert agg["total_fp"] == 4  # (1+0)+(2+1)

    def test_mean_tas_weighted_by_eligible_not_raw_n_simulated(self):
        """Found 2026-08-30 (Tyler): taxon "2" has a much higher TN (duplicate) rate
        than taxon "3" (20% vs 0%). Each taxon's own mean_tas/divergence was already
        computed over its OWN eligible count (n_simulated - n_TN) by
        summarize_by_true_taxon() -- rolling them up must weight/divide by eligible
        too, or a taxon with an unusually high duplicate rate gets over-weighted by
        its raw (duplicate-inflated) read count, silently distorting the aggregate."""
        summary = {
            "2": _sim_taxon_row("2", n_simulated=10, n_TN=2, n_FP_moderate=0, n_FP_severe=0,
                                 n_unclassified=0, mean_tas=0.8, divergence=0.1),
            "3": _sim_taxon_row("3", n_simulated=20, n_TN=0, n_FP_moderate=0, n_FP_severe=0,
                                 n_unclassified=0, mean_tas=0.6, divergence=0.3),
        }
        agg = aggregate_simulation_summary(summary)
        # eligible: taxon 2 = 8, taxon 3 = 20, total = 28
        # correct: (0.8*8 + 0.6*20) / 28 = 18.4/28 ; (0.1*8 + 0.3*20) / 28 = 6.8/28
        # the old (buggy) formula would give 20/30=0.6667 and 6.8/30=0.2267 instead.
        assert agg["mean_tas"] == pytest.approx(18.4 / 28)
        assert agg["mean_div"] == pytest.approx(6.8 / 28)


class TestScorecardPanelNoData:
    def test_no_db_shows_placeholder_not_a_crash(self):
        panel = ScorecardPanel()
        panel.refresh()
        assert panel._placeholder.isHidden() is False

    def test_db_without_simulation_data_shows_placeholder(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "plain.fillet"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])  # no --simulation
        db = ViewerDB(db_path)
        panel = ScorecardPanel()
        panel.set_db(db, str(db_path))
        assert panel._placeholder.isHidden() is False


class TestScorecardPanelWithRealData:
    def test_summary_label_reflects_real_aggregate(self, tmp_path):
        db_path = _write_sim_db(
            tmp_path,
            taxon_rows=[_sim_taxon_row("2", n_simulated=10, n_TP_exact=8, n_unclassified=2,
                                        recall=0.8, mean_tas=0.8)],
        )
        db = ViewerDB(db_path)
        panel = ScorecardPanel()
        panel.set_db(db, str(db_path))
        assert panel._placeholder.isHidden() is True
        text = panel._summary_lbl.text()
        assert "10" in text  # total simulated reads
        assert "0.800" in text or "0.8" in text  # mean TAS/recall somewhere

    def test_all_five_figures_get_real_axes(self, tmp_path):
        db_path = _write_sim_db(tmp_path)
        db = ViewerDB(db_path)
        panel = ScorecardPanel()
        panel.set_db(db, str(db_path))
        for key, fig in panel._figs.items():
            assert len(fig.axes) >= 1, f"{key} has no rendered axes"

    def test_recall_divergence_scatter_has_one_point_per_taxon(self, tmp_path):
        db_path = _write_sim_db(
            tmp_path,
            taxon_rows=[
                _sim_taxon_row("2", n_simulated=10, recall=0.8, divergence=0.1),
                _sim_taxon_row("3", n_simulated=20, recall=0.5, divergence=0.3),
            ],
        )
        db = ViewerDB(db_path)
        panel = ScorecardPanel()
        panel.set_db(db, str(db_path))
        ax = panel._figs["recall_divergence"].axes[0]
        # ax.collections also includes the "ideal zone" fill_between region --
        # the real scatter is whichever collection has the most points.
        scatter = max(ax.collections, key=lambda c: c.get_offsets().shape[0])
        assert scatter.get_offsets().shape[0] == 2

    def test_mean_tas_per_sample_one_bar_per_sample(self, tmp_path):
        # Two samples, each with their own simulation_summary rows.
        tax = _make_tax()
        db_path = tmp_path / "multi.fillet"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2", sid="S1"), _assignment("2", sid="S2")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "2", "2")],
            simulation_taxon_rows=[_sim_taxon_row("2", n_simulated=10, mean_tas=0.9)],
        )
        # Retrofit a second sample's simulation data onto the same db.
        from fillet.viewer_sqlite import write_simulation_results_to_db
        write_simulation_results_to_db(
            db_path, "S2",
            [_sim_read_row("r2", "2", "2")],
            [_sim_taxon_row("2", n_simulated=10, mean_tas=0.5)],
        )
        db = ViewerDB(db_path)
        assert set(db.simulation_sample_ids()) == {"S1", "S2"}
        panel = ScorecardPanel()
        panel.set_db(db, str(db_path))
        ax = panel._figs["mean_tas_per_sample"].axes[0]
        assert len(ax.patches) == 2  # one bar per sample


class TestScorecardLegendsAndBarWidth:
    """2026-07-24 (user report: "legends are either not present or not
    visible" and "the really wide stacked bar plots don't look the
    nicest"): tas_category_pct had NO legend at all despite drawing the same
    7-category stack as tas_category_counts (which had one, but could still
    be clipped), and neither stacked bar set a `width=`, so a single bar
    stretched to fill the whole canvas regardless of sample/category count."""

    def _db_with_categories(self, tmp_path):
        db_path = _write_sim_db(
            tmp_path,
            taxon_rows=[_sim_taxon_row(
                "2", n_simulated=10, n_TP_exact=5, n_FP_severe=3, n_unclassified=2,
            )],
        )
        return ViewerDB(db_path)

    def test_tas_category_pct_now_has_a_legend(self, tmp_path):
        db = self._db_with_categories(tmp_path)
        panel = ScorecardPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        ax = panel._figs["tas_category_pct"].axes[0]
        assert ax.get_legend() is not None

    def test_tas_category_counts_legend_still_present(self, tmp_path):
        db = self._db_with_categories(tmp_path)
        panel = ScorecardPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        ax = panel._figs["tas_category_counts"].axes[0]
        assert ax.get_legend() is not None

    def test_stacked_bars_have_a_fixed_narrow_width_not_the_full_canvas(self, tmp_path):
        from fillet.gui.simulation_explorer import _STACKED_BAR_WIDTH
        db = self._db_with_categories(tmp_path)
        panel = ScorecardPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        for key in ("tas_category_counts", "tas_category_pct"):
            ax = panel._figs[key].axes[0]
            assert ax.patches, f"{key} has no bars"
            for patch in ax.patches:
                assert patch.get_width() == pytest.approx(_STACKED_BAR_WIDTH)
            xlim = ax.get_xlim()
            assert xlim[1] - xlim[0] < 2.0  # narrow, not stretched across the canvas

    def test_recall_divergence_and_recall_vs_fp_explain_dot_size(self, tmp_path):
        db = self._db_with_categories(tmp_path)
        panel = ScorecardPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        for key in ("recall_divergence", "recall_vs_fp"):
            ax = panel._figs[key].axes[0]
            texts = [t.get_text() for t in ax.texts]
            assert any("dot size" in t for t in texts), f"{key} missing dot-size note"


class TestFindClassifierTasSummary:
    def test_returns_none_when_absent(self, tmp_path):
        db_path = tmp_path / "v.fillet"
        db_path.touch()
        assert _find_classifier_tas_summary(str(db_path)) is None

    def test_finds_file_next_to_db(self, tmp_path):
        db_path = tmp_path / "v.fillet"
        db_path.touch()
        (tmp_path / "classifier_tas_summary.csv").write_text("label,method\n")
        found = _find_classifier_tas_summary(str(db_path))
        assert found is not None
        assert Path(found).name == "classifier_tas_summary.csv"

    def test_empty_path_returns_none(self):
        assert _find_classifier_tas_summary("") is None

    def test_finds_file_under_benchmarks_sibling_dir(self, tmp_path):
        # .fillet lives in Libraries/, Benchmarks/ is a sibling of Libraries/.
        lib_dir = tmp_path / "Libraries"
        lib_dir.mkdir()
        db_path = lib_dir / "v.fillet"
        db_path.touch()
        bench_dir = tmp_path / "Benchmarks"
        bench_dir.mkdir()
        (bench_dir / "classifier_tas_summary.csv").write_text("label,method\n")
        found = _find_classifier_tas_summary(str(db_path))
        assert found is not None
        assert Path(found).resolve() == (bench_dir / "classifier_tas_summary.csv").resolve()

    def test_finds_file_under_benchmarks_figures_subdir(self, tmp_path):
        lib_dir = tmp_path / "Libraries"
        lib_dir.mkdir()
        db_path = lib_dir / "v.fillet"
        db_path.touch()
        figures_dir = tmp_path / "Benchmarks" / "figures"
        figures_dir.mkdir(parents=True)
        (figures_dir / "classifier_tas_summary.csv").write_text("label,method\n")
        found = _find_classifier_tas_summary(str(db_path))
        assert found is not None
        assert Path(found).resolve() == (figures_dir / "classifier_tas_summary.csv").resolve()

    def test_still_finds_legacy_comparison_figures_dir(self, tmp_path):
        # Pre-Benchmarks/ ad hoc convention -- must keep working for existing runs.
        lib_dir = tmp_path / "Libraries"
        lib_dir.mkdir()
        db_path = lib_dir / "v.fillet"
        db_path.touch()
        legacy_dir = tmp_path / "comparison" / "figures"
        legacy_dir.mkdir(parents=True)
        (legacy_dir / "classifier_tas_summary.csv").write_text("label,method\n")
        found = _find_classifier_tas_summary(str(db_path))
        assert found is not None
        assert Path(found).resolve() == (legacy_dir / "classifier_tas_summary.csv").resolve()


class TestSimulationExplorerWindowIntegration:
    def test_set_db_populates_both_tabs(self, tmp_path):
        db_path = _write_sim_db(tmp_path)
        db = ViewerDB(db_path)
        win = SimulationExplorerWindow()
        win.set_db(db, str(db_path))
        assert win._scorecard._placeholder.isHidden() is True
        assert win._per_taxon._db_path == str(db_path)
        # set_db_path() spawns a real QThread (SimulationBreakdownPanel's
        # _LoadWorker) -- join it and flush its queued signal before this
        # test ends, or leaving it running risks the same cross-test QThread
        # accumulation crash fixed elsewhere in the suite (2026-07-23).
        if win._per_taxon._worker is not None:
            win._per_taxon._worker.wait(2000)
        QApplication.processEvents()

    def test_per_taxon_row_click_emits_taxon_selected(self, tmp_path):
        db_path = _write_sim_db(tmp_path)
        win = SimulationExplorerWindow()
        # Populate the per-taxon table directly (bypassing the async worker,
        # matching the existing test convention in test_simulation_panel.py).
        win._per_taxon._populate_table({"2": _sim_taxon_row("2", name="TestSpeciesA")})
        captured = []
        win.taxon_selected.connect(captured.append)
        win._per_taxon._table.cellClicked.emit(0, 0)
        assert captured == ["2"]

    def test_tabs_present(self):
        win = SimulationExplorerWindow()
        titles = [win._tabs.tabText(i) for i in range(win._tabs.count())]
        assert "Scorecard" in titles
        assert "Per-Taxon" in titles
        assert "FP Explorer" in titles


class TestFPExplorerPanelNoData:
    def test_no_db_shows_placeholder(self):
        panel = FPExplorerPanel()
        panel.refresh()
        assert panel._placeholder.isHidden() is False
        assert panel._magnets_table.rowCount() == 0

    def test_db_without_simulation_data_shows_placeholder(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "plain.fillet"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])
        db = ViewerDB(db_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(db_path))
        assert panel._placeholder.isHidden() is False


class TestFPExplorerPanelMagnetsTable:
    def _db_with_confusion(self, tmp_path):
        # True taxon "2" (TestSpeciesA) has FP reads called as taxon "3"
        # (TestSpeciesB) -- "3" is the FP magnet.
        tax = _make_tax()
        db_path = tmp_path / "v.fillet"
        write_viewer_sqlite(
            db_path, tax, [_assignment("3")], [],
            simulation_sample_id="S1",
            simulation_read_rows=(
                [_sim_read_row(f"sev{i}", "2", "3", category="FP_severe") for i in range(5)]
                + [_sim_read_row(f"mod{i}", "2", "3", category="FP_moderate") for i in range(3)]
            ),
            simulation_taxon_rows=[_sim_taxon_row("2", n_simulated=8, n_FP_severe=5, n_FP_moderate=3,
                                                    n_unclassified=0, name="TestSpeciesA")],
        )
        return ViewerDB(db_path)

    def test_magnet_row_reflects_real_counts(self, tmp_path):
        db = self._db_with_confusion(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        assert len(panel._magnets) == 1
        m = panel._magnets[0]
        assert m["called_name"] == "TestSpeciesB"
        assert m["FP_severe"] == 5
        assert m["FP_moderate"] == 3
        assert "TestSpeciesA" in m["origins"]["2"]["true_name"]

    def test_magnets_sorted_by_total_fp_descending(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.fillet"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2"), _assignment("3")], [],
            simulation_sample_id="S1",
            simulation_read_rows=(
                [_sim_read_row(f"a{i}", "2", "3", category="FP_severe") for i in range(2)]
                + [_sim_read_row(f"b{i}", "3", "2", category="FP_severe") for i in range(9)]
            ),
            simulation_taxon_rows=[
                _sim_taxon_row("2", n_simulated=2, n_FP_severe=2, n_unclassified=0, name="TestSpeciesA"),
                _sim_taxon_row("3", n_simulated=9, n_FP_severe=9, n_unclassified=0, name="TestSpeciesB"),
            ],
        )
        db = ViewerDB(db_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(db_path))
        assert len(panel._magnets) == 2
        assert panel._magnets[0]["called_taxid"] == "2"  # 9 FP reads, sorted first
        assert panel._magnets[1]["called_taxid"] == "3"  # 2 FP reads

    def test_magnets_table_shows_specificity_split(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.fillet"
        write_viewer_sqlite(
            db_path, tax, [_assignment("3")], [],
            simulation_sample_id="S1",
            simulation_read_rows=(
                [_sim_read_row(f"a{i}", "2", "3", category="FP_severe", fp_specificity="species")
                 for i in range(3)]
                + [_sim_read_row("b1", "2", "3", category="FP_severe", fp_specificity="ancestral")]
            ),
            simulation_taxon_rows=[_sim_taxon_row(
                "2", n_simulated=4, n_FP_severe=4, n_unclassified=0,
            )],
        )
        db = ViewerDB(db_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(db_path))
        assert len(panel._magnets) == 1
        magnet = panel._magnets[0]
        assert magnet["n_species"] == 3
        assert magnet["n_ancestral"] == 1
        spec_cell = panel._magnets_table.item(0, 4).text()
        assert "3" in spec_cell and "1" in spec_cell

    def test_magnets_table_specificity_column_is_dash_when_unknown(self, tmp_path):
        db = self._db_with_confusion(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        spec_cell = panel._magnets_table.item(0, 4).text()
        assert spec_cell == "—"

    def test_clicking_magnet_row_emits_taxon_selected(self, tmp_path):
        db = self._db_with_confusion(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        captured = []
        panel.taxon_selected.connect(captured.append)
        panel._magnets_table.cellClicked.emit(0, 0)
        assert captured == ["3"]

    def test_clicking_magnet_row_renders_confusion_chart(self, tmp_path):
        db = self._db_with_confusion(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        panel._magnets_table.cellClicked.emit(0, 0)
        assert len(panel._confusion_fig.axes) == 1

    def test_clicking_magnet_row_loads_read_table(self, tmp_path):
        db = self._db_with_confusion(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        panel._magnets_table.cellClicked.emit(0, 0)
        assert panel._reads_table.rowCount() == 8  # 5 severe + 3 moderate
        assert panel._page_lbl.text() == "1-8 of 8"
        assert panel._prev_btn.isEnabled() is False
        assert panel._next_btn.isEnabled() is False


class TestFPExplorerPanelReadPagination:
    def _db_many_reads(self, tmp_path, n=250):
        tax = _make_tax()
        db_path = tmp_path / "v.fillet"
        write_viewer_sqlite(
            db_path, tax, [_assignment("3")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row(f"r{i}", "2", "3", category="FP_severe") for i in range(n)],
            simulation_taxon_rows=[_sim_taxon_row("2", n_simulated=n, n_FP_severe=n, n_unclassified=0,
                                                    name="TestSpeciesA")],
        )
        return ViewerDB(db_path)

    def test_first_page_shows_page_size_and_enables_next_only(self, tmp_path):
        db = self._db_many_reads(tmp_path, n=250)
        panel = FPExplorerPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        panel._magnets_table.cellClicked.emit(0, 0)
        assert panel._reads_table.rowCount() == panel._READ_PAGE_SIZE
        assert panel._page_lbl.text() == f"1-{panel._READ_PAGE_SIZE} of 250"
        assert panel._prev_btn.isEnabled() is False
        assert panel._next_btn.isEnabled() is True

    def test_next_page_shows_remainder_and_enables_prev_only(self, tmp_path):
        db = self._db_many_reads(tmp_path, n=250)
        panel = FPExplorerPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        panel._magnets_table.cellClicked.emit(0, 0)
        panel._on_next_page()
        remaining = 250 - panel._READ_PAGE_SIZE
        assert panel._reads_table.rowCount() == remaining
        assert panel._page_lbl.text() == f"{panel._READ_PAGE_SIZE + 1}-250 of 250"
        assert panel._prev_btn.isEnabled() is True
        assert panel._next_btn.isEnabled() is False

    def test_prev_page_returns_to_first_page(self, tmp_path):
        db = self._db_many_reads(tmp_path, n=250)
        panel = FPExplorerPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        panel._magnets_table.cellClicked.emit(0, 0)
        panel._on_next_page()
        panel._on_prev_page()
        assert panel._read_offset == 0
        assert panel._reads_table.rowCount() == panel._READ_PAGE_SIZE
        assert panel._prev_btn.isEnabled() is False

    def test_no_gaps_or_dupes_across_all_pages(self, tmp_path):
        db = self._db_many_reads(tmp_path, n=250)
        panel = FPExplorerPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        panel._magnets_table.cellClicked.emit(0, 0)
        seen = set()
        while True:
            for row in range(panel._reads_table.rowCount()):
                seen.add(panel._reads_table.item(row, 0).text())
            if not panel._next_btn.isEnabled():
                break
            panel._on_next_page()
        assert len(seen) == 250


class TestFPExplorerReadRowClickEmitsSelection:
    def test_clicking_a_read_row_emits_its_true_taxid(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.fillet"
        write_viewer_sqlite(
            db_path, tax, [_assignment("3")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "2", "3", category="FP_severe")],
            simulation_taxon_rows=[_sim_taxon_row("2", n_simulated=1, n_FP_severe=1, n_unclassified=0)],
        )
        db = ViewerDB(db_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(db_path))
        panel._magnets_table.cellClicked.emit(0, 0)
        captured = []
        panel.taxon_selected.connect(captured.append)
        panel._reads_table.cellClicked.emit(0, 0)
        assert captured == ["2"]


class TestFPExplorerReadTableNameAndMetricColumns:
    """The reads table previously showed only raw true/called taxids with no
    per-read alignment evidence -- simulation_reads() now resolves both
    taxa's names and, where a matching read_assignment row exists, surfaces
    per-read metrics (best_bitscore/pident/evalue/qcov/subject_id)."""

    def _db_with_matched_read(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.fillet"
        write_viewer_sqlite(
            db_path, tax, [_assignment("3", read_id="r1")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "2", "3", category="FP_severe")],
            simulation_taxon_rows=[_sim_taxon_row("2", n_simulated=1, n_FP_severe=1, n_unclassified=0)],
        )
        return ViewerDB(db_path)

    def test_true_and_called_species_name_columns_populated(self, tmp_path):
        db = self._db_with_matched_read(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        panel._magnets_table.cellClicked.emit(0, 0)
        true_col = panel._read_cols.index("true_name")
        called_col = panel._read_cols.index("called_name")
        assert panel._reads_table.item(0, true_col).text() == "TestSpeciesA"
        assert panel._reads_table.item(0, called_col).text() == "TestSpeciesB"

    def test_per_read_metric_columns_populated_from_read_assignment(self, tmp_path):
        db = self._db_with_matched_read(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(tmp_path / "v.fillet"))
        panel._magnets_table.cellClicked.emit(0, 0)
        bitscore_col = panel._read_cols.index("best_bitscore")
        pident_col = panel._read_cols.index("best_pident")
        subject_col = panel._read_cols.index("best_subject_id")
        assert panel._reads_table.item(0, bitscore_col).text() == "300.0"
        assert panel._reads_table.item(0, pident_col).text() == "95.00"
        assert panel._reads_table.item(0, subject_col).text() == "acc1"

    def test_missing_read_assignment_shows_placeholder_not_zero(self, tmp_path):
        # simulation_truth references a read ("r_orphan") with no matching
        # read_assignment row -- metric columns must show the "no data"
        # placeholder, never a fabricated 0.0 (which would be indistinguishable
        # from a genuine zero bitscore).
        tax = _make_tax()
        db_path = tmp_path / "v.fillet"
        write_viewer_sqlite(
            db_path, tax, [_assignment("3", read_id="r1")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r_orphan", "2", "3", category="FP_severe")],
            simulation_taxon_rows=[_sim_taxon_row("2", n_simulated=1, n_FP_severe=1, n_unclassified=0)],
        )
        db = ViewerDB(db_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(db_path))
        panel._magnets_table.cellClicked.emit(0, 0)
        bitscore_col = panel._read_cols.index("best_bitscore")
        assert panel._reads_table.item(0, bitscore_col).text() == "—"


def _taxon_summary(taxid, sid="S1", **overrides):
    kwargs = dict(
        taxid=taxid, name=f"Taxon{taxid}", rank="species", sample_id=sid,
        direct_hard_reads=100, cumulative_hard_reads=100,
        best_reference_breadth=0.5, mean_damage_score=0.05, terminus_ct_5p=0.1,
        mean_pident=95.0, median_frag_len=50.0, mean_hit_uniqueness=1.0,
        barcode_fraction=0.0, stack_concentration=0.1, unique_references=3,
        composite_authenticity=0.7,
    )
    kwargs.update(overrides)
    return TaxonSummary(**kwargs)


class TestFPExplorerOriginVsCalledComparison:
    """Item 7 Stage C: clicking a magnet populates the Origin-vs-Called
    metric table for that called taxon vs its top FP-contributing origin."""

    def _db_with_metrics(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.fillet"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2"), _assignment("3")],
            [
                _taxon_summary("2", unique_references=2, mean_pident=90.0, name="TestSpeciesA"),
                _taxon_summary("3", unique_references=40, mean_pident=99.0, name="TestSpeciesB"),
            ],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "2", "3", category="FP_severe")],
            simulation_taxon_rows=[_sim_taxon_row("2", n_simulated=1, n_FP_severe=1, n_unclassified=0,
                                                    name="TestSpeciesA")],
        )
        return ViewerDB(db_path), db_path

    def test_clicking_magnet_populates_compare_table(self, tmp_path):
        db, db_path = self._db_with_metrics(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(db_path))
        panel._magnets_table.cellClicked.emit(0, 0)
        assert panel._compare_table.rowCount() > 0
        assert "TestSpeciesA" in panel._compare_lbl.text()
        assert "TestSpeciesB" in panel._compare_lbl.text()

    def test_compare_table_values_match_taxon_summaries(self, tmp_path):
        db, db_path = self._db_with_metrics(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(db_path))
        panel._magnets_table.cellClicked.emit(0, 0)
        rows = {
            panel._compare_table.item(r, 0).text(): (
                panel._compare_table.item(r, 1).text(), panel._compare_table.item(r, 2).text(),
            )
            for r in range(panel._compare_table.rowCount())
        }
        origin_refs, called_refs = rows["Unique references"]
        assert origin_refs == "2"
        assert called_refs == "40"
        origin_pident, called_pident = rows["Mean %identity (bitscore proxy)"]
        assert origin_pident == "90.00"
        assert called_pident == "99.00"

    def test_no_selection_shows_placeholder_label(self, tmp_path):
        panel = FPExplorerPanel()
        panel.refresh()
        assert panel._compare_table.rowCount() == 0
        assert "select a magnet" in panel._compare_lbl.text().lower()

    def _make_tax_4(self) -> Taxonomy:
        lines_nodes = (
            "1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tspecies\t|\n"
            "3\t|\t1\t|\tspecies\t|\n4\t|\t1\t|\tspecies\t|\n"
        )
        lines_names = (
            "1\t|\tall\t|\t\t|\tscientific name\t|\n"
            "2\t|\tTestSpeciesA\t|\t\t|\tscientific name\t|\n"
            "3\t|\tTestSpeciesB\t|\t\t|\tscientific name\t|\n"
            "4\t|\tTestSpeciesC\t|\t\t|\tscientific name\t|\n"
        )
        with tempfile.TemporaryDirectory() as d:
            nodes = Path(d) / "nodes.dmp"
            names = Path(d) / "names.dmp"
            nodes.write_text(lines_nodes)
            names.write_text(lines_names)
            return Taxonomy.from_paths(nodes=str(nodes), names=str(names))

    def test_clicking_read_row_rescopes_comparison_to_that_read(self, tmp_path):
        # Two distinct origins ("2" majority, "4" minority) feed the same
        # magnet ("3"); clicking the individual read for the minority origin
        # should re-scope the comparison to it, not stay pinned to the
        # majority "top origin" picked at magnet-click time.
        tax = self._make_tax_4()
        db_path = tmp_path / "v.fillet"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2"), _assignment("3"), _assignment("4")],
            [
                _taxon_summary("2", unique_references=2, name="TestSpeciesA"),
                _taxon_summary("3", unique_references=40, name="TestSpeciesB"),
                _taxon_summary("4", unique_references=7, name="TestSpeciesC"),
            ],
            simulation_sample_id="S1",
            simulation_read_rows=(
                [_sim_read_row(f"maj{i}", "2", "3", category="FP_severe") for i in range(3)]
                + [_sim_read_row("min0", "4", "3", category="FP_severe")]
            ),
            simulation_taxon_rows=[
                _sim_taxon_row("2", n_simulated=3, n_FP_severe=3, n_unclassified=0, name="TestSpeciesA"),
                _sim_taxon_row("4", n_simulated=1, n_FP_severe=1, n_unclassified=0, name="TestSpeciesC"),
            ],
        )
        db = ViewerDB(db_path)
        panel = FPExplorerPanel()
        panel.set_db(db, str(db_path))
        panel._magnets_table.cellClicked.emit(0, 0)
        assert "TestSpeciesA" in panel._compare_lbl.text()  # top (majority) origin picked by default
        true_col = panel._read_cols.index("true_taxid")
        for row in range(panel._reads_table.rowCount()):
            if panel._reads_table.item(row, true_col).text() == "4":
                panel._reads_table.cellClicked.emit(row, true_col)
                break
        assert "TestSpeciesC" in panel._compare_lbl.text()  # re-scoped to the minority origin


class TestSeverityTierBucketing:
    def test_near_tp_ranks_map_to_genus_level(self):
        assert _severity_tier("genus") == "genus-level"
        assert _severity_tier("subgenus") == "genus-level"

    def test_moderate_ranks_map_to_family_order_class(self):
        assert _severity_tier("family") == "family/order/class"
        assert _severity_tier("order") == "family/order/class"
        assert _severity_tier("class") == "family/order/class"

    def test_everything_else_maps_to_phylum_severe(self):
        assert _severity_tier("phylum") == "phylum+ (severe)"
        assert _severity_tier("no rank") == "phylum+ (severe)"

    def test_none_rank_maps_to_no_shared_rank(self):
        assert _severity_tier(None) == "no shared rank"


class TestSeverityBreakdownPanel:
    """Item 7 Stage C: segments all FP reads by taxonomic distance of the
    error, using the same rank buckets simulation.py's categorize_call()
    checks (via ViewerDB.lca_rank_between())."""

    def _tax_with_ranks(self) -> Taxonomy:
        lines_nodes = (
            "1\t|\t1\t|\tno rank\t|\n"
            "10\t|\t1\t|\tphylum\t|\n"
            "20\t|\t10\t|\tclass\t|\n"
            "30\t|\t20\t|\torder\t|\n"
            "31\t|\t20\t|\torder\t|\n"
            "40\t|\t30\t|\tfamily\t|\n"
            "50\t|\t40\t|\tgenus\t|\n"
            "60\t|\t50\t|\tspecies\t|\n"
            "61\t|\t50\t|\tspecies\t|\n"
        )
        lines_names = "".join(
            f"{tid}\t|\tTaxon{tid}\t|\t\t|\tscientific name\t|\n"
            for tid in ("1", "10", "20", "30", "31", "40", "50", "60", "61")
        )
        with tempfile.TemporaryDirectory() as d:
            nodes = Path(d) / "nodes.dmp"
            names = Path(d) / "names.dmp"
            nodes.write_text(lines_nodes)
            names.write_text(lines_names)
            return Taxonomy.from_paths(nodes=str(nodes), names=str(names))

    def _db(self, tmp_path, read_rows, taxon_rows):
        tax = self._tax_with_ranks()
        db_path = tmp_path / "v.fillet"
        write_viewer_sqlite(
            db_path, tax, [_assignment("60"), _assignment("61"), _assignment("31")], [],
            simulation_sample_id="S1",
            simulation_read_rows=read_rows,
            simulation_taxon_rows=taxon_rows,
        )
        return ViewerDB(db_path)

    def test_no_data_shows_placeholder(self):
        panel = SeverityBreakdownPanel()
        panel.refresh()
        assert panel._placeholder.isHidden() is False

    def test_genus_level_and_class_level_pairs_bucketed_correctly(self, tmp_path):
        db = self._db(
            tmp_path,
            read_rows=(
                [_sim_read_row(f"g{i}", "60", "61", category="FP_moderate") for i in range(4)]
                + [_sim_read_row(f"c{i}", "60", "31", category="FP_severe") for i in range(6)]
            ),
            taxon_rows=[_sim_taxon_row("60", n_simulated=10, n_FP_moderate=4, n_FP_severe=6,
                                         n_unclassified=0, name="Taxon60")],
        )
        panel = SeverityBreakdownPanel()
        panel.set_db(db)
        pair_tiers = {(p["true_taxid"], p["called_taxid"]): p["tier"] for p in panel._pairs}
        assert pair_tiers[("60", "61")] == "genus-level"
        assert pair_tiers[("60", "31")] == "family/order/class"
        assert "4" in panel._summary_lbl.text() or "10" in panel._summary_lbl.text()

    def test_bar_chart_has_one_bar_per_nonzero_tier(self, tmp_path):
        db = self._db(
            tmp_path,
            read_rows=[_sim_read_row(f"g{i}", "60", "61", category="FP_moderate") for i in range(4)],
            taxon_rows=[_sim_taxon_row("60", n_simulated=4, n_FP_moderate=4, n_unclassified=0, name="Taxon60")],
        )
        panel = SeverityBreakdownPanel()
        panel.set_db(db)
        ax = panel._fig.axes[0]
        assert len(ax.patches) == 1  # only the genus-level tier is nonzero

    def test_clicking_pair_row_emits_pair_selected(self, tmp_path):
        db = self._db(
            tmp_path,
            read_rows=[_sim_read_row("g0", "60", "61", category="FP_moderate")],
            taxon_rows=[_sim_taxon_row("60", n_simulated=1, n_FP_moderate=1, n_unclassified=0, name="Taxon60")],
        )
        panel = SeverityBreakdownPanel()
        panel.set_db(db)
        captured = []
        panel.pair_selected.connect(lambda t, c: captured.append((t, c)))
        panel._pairs_table.cellClicked.emit(0, 0)
        assert captured == [("60", "61")]


class TestSeverityBreakdownTabInExplorerWindow:
    def test_tab_present_and_wired(self):
        win = SimulationExplorerWindow()
        titles = [win._tabs.tabText(i) for i in range(win._tabs.count())]
        assert "Severity Breakdown" in titles

    def test_pair_selected_forwards_called_taxid_as_taxon_selected(self):
        win = SimulationExplorerWindow()
        captured = []
        win.taxon_selected.connect(captured.append)
        win._severity.pair_selected.emit("60", "61")
        assert captured == ["61"]


class TestCrossScenarioPanel:
    """Item 7 Stage D (stretch): compare run-level accuracy across the
    current file plus any additional .fillet files added for comparison."""

    def test_no_scenarios_shows_empty_table_and_placeholder_chart(self):
        panel = CrossScenarioPanel()
        panel.refresh()
        assert panel._table.rowCount() == 0
        texts = [t.get_text() for t in panel._fig.axes[0].texts]
        assert any("No scenarios loaded" in t for t in texts)

    def test_set_db_adds_current_file_as_first_row(self, tmp_path):
        db_path = _write_sim_db(tmp_path)
        db = ViewerDB(db_path)
        panel = CrossScenarioPanel()
        panel.set_db(db, str(db_path))
        assert panel._table.rowCount() == 1
        assert "(current)" in panel._table.item(0, 0).text()

    def test_set_db_without_simulation_data_adds_no_row(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "plain.fillet"
        write_viewer_sqlite(db_path, tax, [_assignment("2")], [])
        db = ViewerDB(db_path)
        panel = CrossScenarioPanel()
        panel.set_db(db, str(db_path))
        assert panel._table.rowCount() == 0

    def test_add_scenario_from_path_appends_a_row(self, tmp_path):
        db_path_a_dir = tmp_path / "a"
        db_path_a_dir.mkdir()
        db_path_a = _write_sim_db(db_path_a_dir)
        db_path_b_dir = tmp_path / "b"
        db_path_b_dir.mkdir()
        db_path_b = _write_sim_db(db_path_b_dir)
        db_a = ViewerDB(db_path_a)
        panel = CrossScenarioPanel()
        panel.set_db(db_a, str(db_path_a))
        added = panel.add_scenario_from_path(str(db_path_b))
        assert added is True
        assert panel._table.rowCount() == 2

    def test_add_scenario_with_no_simulation_data_is_rejected(self, tmp_path):
        tax = _make_tax()
        other_dir = tmp_path / "other"
        other_dir.mkdir()
        plain_path = other_dir / "plain.fillet"
        write_viewer_sqlite(plain_path, tax, [_assignment("2")], [])
        panel = CrossScenarioPanel()
        added = panel.add_scenario_from_path(str(plain_path))
        assert added is False
        assert panel._table.rowCount() == 0

    def test_table_values_reflect_real_aggregate(self, tmp_path):
        db_path = _write_sim_db(
            tmp_path,
            taxon_rows=[_sim_taxon_row("2", n_simulated=10, n_TP_exact=8, n_unclassified=2,
                                        recall=0.8, mean_tas=0.8)],
        )
        db = ViewerDB(db_path)
        panel = CrossScenarioPanel()
        panel.set_db(db, str(db_path))
        # Columns: Scenario, Taxa, Sim. reads, Recall, Mean divergence, Mean TAS, FP fraction
        assert panel._table.item(0, 2).text() == "10"  # total_sim
        assert panel._table.item(0, 3).text() == "0.800"  # recall

    def test_remove_selected_drops_added_scenario_but_not_current(self, tmp_path):
        db_path_a_dir = tmp_path / "a"
        db_path_a_dir.mkdir()
        db_path_a = _write_sim_db(db_path_a_dir)
        db_path_b_dir = tmp_path / "b"
        db_path_b_dir.mkdir()
        db_path_b = _write_sim_db(db_path_b_dir)
        db_a = ViewerDB(db_path_a)
        panel = CrossScenarioPanel()
        panel.set_db(db_a, str(db_path_a))
        panel.add_scenario_from_path(str(db_path_b))
        assert panel._table.rowCount() == 2
        panel._table.selectRow(1)
        panel._on_remove_clicked()
        assert panel._table.rowCount() == 1
        assert "(current)" in panel._table.item(0, 0).text()

    def test_switching_db_replaces_current_row_not_duplicates(self, tmp_path):
        db_path_a_dir = tmp_path / "a"
        db_path_a_dir.mkdir()
        db_path_a = _write_sim_db(db_path_a_dir)
        db_path_b_dir = tmp_path / "b"
        db_path_b_dir.mkdir()
        db_path_b = _write_sim_db(db_path_b_dir)
        panel = CrossScenarioPanel()
        panel.set_db(ViewerDB(db_path_a), str(db_path_a))
        assert panel._table.rowCount() == 1
        panel.set_db(ViewerDB(db_path_b), str(db_path_b))
        assert panel._table.rowCount() == 1  # replaced, not appended

    def test_bar_chart_has_one_bar_per_scenario(self, tmp_path):
        db_path_a_dir = tmp_path / "a"
        db_path_a_dir.mkdir()
        db_path_a = _write_sim_db(db_path_a_dir)
        db_path_b_dir = tmp_path / "b"
        db_path_b_dir.mkdir()
        db_path_b = _write_sim_db(db_path_b_dir)
        panel = CrossScenarioPanel()
        panel.set_db(ViewerDB(db_path_a), str(db_path_a))
        panel.add_scenario_from_path(str(db_path_b))
        ax = panel._fig.axes[0]
        assert len(ax.patches) == 2


class TestCrossScenarioTabInExplorerWindow:
    def test_tab_present(self):
        win = SimulationExplorerWindow()
        titles = [win._tabs.tabText(i) for i in range(win._tabs.count())]
        assert "Cross-Scenario" in titles

    def test_set_db_populates_cross_scenario_tab(self, tmp_path):
        db_path = _write_sim_db(tmp_path)
        db = ViewerDB(db_path)
        win = SimulationExplorerWindow()
        win.set_db(db, str(db_path))
        assert win._cross_scenario._table.rowCount() == 1
        if win._per_taxon._worker is not None:
            win._per_taxon._worker.wait(2000)
        QApplication.processEvents()


class TestFPExplorerAlignmentInspectorIntegration:
    """Item 5 part 2: an "Inspect" button per FP-read row expands a
    collapsible alignment-inspector panel (reusing AlignmentViewerPanel,
    scoped to [called_taxid]) and jumps straight to that row's read via its
    find_by_id() helper -- rather than embedding a full read table +
    alignment display inline per row."""

    def _db_with_matched_read(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.fillet"
        write_viewer_sqlite(
            db_path, tax, [_assignment("3", read_id="r1")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "2", "3", category="FP_severe")],
            simulation_taxon_rows=[_sim_taxon_row("2", n_simulated=1, n_FP_severe=1, n_unclassified=0)],
        )
        return db_path

    def test_alignment_panel_starts_collapsed(self, tmp_path):
        db_path = self._db_with_matched_read(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(ViewerDB(db_path), str(db_path))
        assert panel._align_panel.isHidden() is True
        assert panel._align_header_btn.isChecked() is False

    def test_reads_table_has_an_inspect_column(self, tmp_path):
        db_path = self._db_with_matched_read(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(ViewerDB(db_path), str(db_path))
        panel._magnets_table.cellClicked.emit(0, 0)
        assert "inspect" in panel._read_cols
        inspect_col = panel._read_cols.index("inspect")
        from qtpy.QtWidgets import QPushButton
        widget = panel._reads_table.cellWidget(0, inspect_col)
        assert isinstance(widget, QPushButton)

    def test_clicking_inspect_expands_the_panel_and_scopes_to_called_taxid(self, tmp_path):
        db_path = self._db_with_matched_read(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(ViewerDB(db_path), str(db_path))
        panel._magnets_table.cellClicked.emit(0, 0)

        row_data = {"read_id": "r1", "true_taxid": "2", "true_name": "TestSpeciesA",
                    "called_taxid": "3", "called_name": "TestSpeciesB"}
        panel._on_inspect_read_clicked(row_data)

        assert panel._align_header_btn.isChecked() is True
        assert panel._align_panel.isHidden() is False
        assert panel._align_panel_loaded_taxid == "3"
        assert panel._align_pending_focus_read_id == "r1"

        # load_reads() is async -- let the worker thread actually finish and
        # confirm it jumped to the requested read end-to-end.
        if panel._align_panel._thread is not None:
            panel._align_panel._thread.wait(3000)
        QApplication.processEvents()
        assert panel._align_pending_focus_read_id is None
        assert panel._align_panel._reads
        assert panel._align_panel._reads[0]["read_id"] == "r1"

    def test_second_click_on_same_called_taxid_does_not_reload(self, tmp_path):
        db_path = self._db_with_matched_read(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(ViewerDB(db_path), str(db_path))
        panel._magnets_table.cellClicked.emit(0, 0)

        row_data = {"read_id": "r1", "true_taxid": "2", "true_name": "TestSpeciesA",
                    "called_taxid": "3", "called_name": "TestSpeciesB"}
        panel._on_inspect_read_clicked(row_data)
        if panel._align_panel._thread is not None:
            panel._align_panel._thread.wait(3000)
        QApplication.processEvents()

        calls = []
        real_find = panel._align_panel.find_by_id

        def _spy_find(read_id):
            calls.append(read_id)
            return real_find(read_id)

        panel._align_panel.find_by_id = _spy_find
        panel._on_inspect_read_clicked(row_data)  # same called_taxid -- no reload
        assert calls == ["r1"]
        assert panel._align_panel_loaded_taxid == "3"  # unchanged, no re-fetch triggered

    def test_missing_taxid_or_read_id_is_a_no_op(self, tmp_path):
        db_path = self._db_with_matched_read(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(ViewerDB(db_path), str(db_path))
        panel._on_inspect_read_clicked({"read_id": "r1", "called_taxid": None})
        assert panel._align_panel_loaded_taxid is None
        assert panel._align_header_btn.isChecked() is False

    def test_manual_header_toggle_collapses_and_expands(self, tmp_path):
        db_path = self._db_with_matched_read(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(ViewerDB(db_path), str(db_path))
        panel._align_header_btn.setChecked(True)
        assert panel._align_panel.isHidden() is False
        panel._align_header_btn.setChecked(False)
        assert panel._align_panel.isHidden() is True

    def test_refresh_resets_stale_alignment_state(self, tmp_path):
        db_path = self._db_with_matched_read(tmp_path)
        panel = FPExplorerPanel()
        panel.set_db(ViewerDB(db_path), str(db_path))
        panel._magnets_table.cellClicked.emit(0, 0)
        panel._on_inspect_read_clicked(
            {"read_id": "r1", "called_taxid": "3", "called_name": "TestSpeciesB"}
        )
        if panel._align_panel._thread is not None:
            panel._align_panel._thread.wait(3000)
        QApplication.processEvents()

        panel.set_db(ViewerDB(db_path), str(db_path))  # simulates opening a new/different DB
        assert panel._align_panel_loaded_taxid is None
        assert panel._align_header_btn.isChecked() is False
        assert panel._align_panel.isHidden() is True
