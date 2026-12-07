"""Tests for fillet.gui.simulation_panel -- the "Simulation" breakdown tab
(Phase E, third GUI surface): a new dedicated tab showing per-simulated-taxon
severity-category counts, queried straight from ViewerDB.simulation_summary()
via a background QThread worker, mirroring the AssemblyPanel/ReadFatePanel
pattern already used elsewhere in the GUI.
"""
from __future__ import annotations

import tempfile
from pathlib import Path

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.relic_lca import ReadAssignment  # noqa: E402
from fillet.taxonomy import Taxonomy  # noqa: E402
from fillet.viewer_sqlite import write_viewer_sqlite  # noqa: E402
from fillet.gui.simulation_panel import (  # noqa: E402
    SimulationBreakdownPanel, SimulationSummaryPanel, _LoadWorker, _COLUMNS, _COLUMN_TOOLTIPS,
)


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _make_tax() -> Taxonomy:
    lines_nodes = "1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tspecies\t|\n"
    lines_names = (
        "1\t|\tall\t|\t\t|\tscientific name\t|\n"
        "2\t|\tTestSpecies\t|\t\t|\tscientific name\t|\n"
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


def _sim_read_row(read_id, true_taxid, called_taxid, category="TP_exact",
                   recall=1.0, divergence=0.0, tas=1.0):
    return {
        "read_id": read_id, "true_taxid": true_taxid, "called_taxid": called_taxid,
        "category": category, "lineage_recall": recall, "lineage_divergence": divergence, "tas": tas,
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


class TestColumnsCoverAllCategories:
    def test_all_seven_categories_have_a_column(self):
        keys = {key for _, key, _ in _COLUMNS}
        for expected in (
            "n_TP_exact", "n_pTP", "n_near_TP", "n_TN",
            "n_FP_moderate", "n_FP_severe", "n_unclassified",
        ):
            assert expected in keys

    def test_every_column_has_a_header_tooltip(self):
        """2026-07-23: only "Recall" had a tooltip -- every other column
        (TP exact, pTP, FP severe, etc.) had none at all, despite several of
        them being easy to misread without an explanation."""
        headers = {header for header, _, _ in _COLUMNS}
        missing = headers - set(_COLUMN_TOOLTIPS)
        assert not missing, f"Columns missing a header tooltip: {missing}"


class TestLoadWorkerQueriesViewerDB:
    def test_run_emits_summary_from_real_db(self, tmp_path):
        tax = _make_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(
            db_path, tax, [_assignment("2")], [],
            simulation_sample_id="S1",
            simulation_read_rows=[_sim_read_row("r1", "2", "2")],
            simulation_taxon_rows=[_sim_taxon_row("2", n_simulated=10, n_TP_exact=8, n_unclassified=2)],
            simulation_metadata={"sim_tool": "gargammel"},
        )
        worker = _LoadWorker(str(db_path), None)
        captured = {}
        worker.finished.connect(
            lambda summary, metadata, error: captured.update(summary=summary, metadata=metadata, error=error)
        )
        worker.run()  # run synchronously in this thread -- no .start() needed for the test
        assert captured["error"] == ""
        assert "2" in captured["summary"]
        assert captured["summary"]["2"]["n_TP_exact"] == 8
        assert captured["metadata"] == {"sim_tool": "gargammel"}

    def test_run_emits_error_message_on_bad_path(self, tmp_path):
        # sqlite3 auto-creates an empty (but valid) db for a merely-nonexistent
        # path, so use a file that exists but isn't a valid SQLite file at all
        # to force a genuine read error.
        bad_path = tmp_path / "not_a_db.fillet"
        bad_path.write_text("this is not a sqlite database")
        worker = _LoadWorker(str(bad_path), None)
        captured = {}
        worker.finished.connect(
            lambda summary, metadata, error: captured.update(summary=summary, metadata=metadata, error=error)
        )
        worker.run()
        assert captured["summary"] == {}
        assert captured["metadata"] == {}
        assert captured["error"] != ""


class TestPanelPopulateTable:
    def test_empty_summary_shows_placeholder_not_table(self):
        panel = SimulationBreakdownPanel()
        panel._populate_table({})
        assert not panel._placeholder.isHidden()
        assert panel._table.isHidden()

    def test_nonempty_summary_hides_placeholder_and_fills_rows(self):
        panel = SimulationBreakdownPanel()
        panel._populate_table({
            "2": _sim_taxon_row("2", name="TestSpecies", n_simulated=10, n_TP_exact=8, n_unclassified=2),
        })
        assert panel._placeholder.isHidden()
        assert panel._table.rowCount() == 1
        name_col = [i for i, (_, key, _) in enumerate(_COLUMNS) if key == "name"][0]
        assert panel._table.item(0, name_col).text() == "TestSpecies"

    def test_most_fp_prone_taxon_sorts_first_by_default(self):
        panel = SimulationBreakdownPanel()
        panel._populate_table({
            "2": _sim_taxon_row("2", name="LowFP", n_FP_moderate=1, n_FP_severe=0),
            "3": _sim_taxon_row("3", name="HighFP", n_FP_moderate=5, n_FP_severe=3),
        })
        name_col = [i for i, (_, key, _) in enumerate(_COLUMNS) if key == "name"][0]
        assert panel._table.item(0, name_col).text() == "HighFP"
        assert panel._table.item(1, name_col).text() == "LowFP"


class TestSummaryPanelAggregatesAcrossTaxa:
    """Run-level 'Simulation Summary' dock -- weighted rollup across every
    simulated taxon in the run, not just a single-taxon view."""

    def test_no_data_shows_placeholder_text(self):
        panel = SimulationSummaryPanel()
        panel._render({})
        assert "No simulation data" in panel._text.toPlainText()

    def test_totals_summed_across_taxa(self):
        panel = SimulationSummaryPanel()
        panel._render({
            "2": _sim_taxon_row("2", n_simulated=10, n_TN=2, n_FP_moderate=1, n_FP_severe=0,
                                 n_unclassified=1, mean_tas=0.8, divergence=0.1),
            "3": _sim_taxon_row("3", n_simulated=20, n_TN=0, n_FP_moderate=2, n_FP_severe=1,
                                 n_unclassified=3, mean_tas=0.6, divergence=0.3),
        })
        text = panel._text.toPlainText()
        assert "30" in text  # total simulated reads (10+20)
        assert "2" in text   # total TN
        assert "4" in text   # total FP (1+0)+(2+1) = 4

    def test_mean_tas_is_weighted_by_read_count_not_naively_averaged(self):
        panel = SimulationSummaryPanel()
        # Taxon "3" has 4x the reads of taxon "2" -- a naive average of
        # (0.8+0.4)/2=0.6 would be wrong; weighted by n_simulated gives
        # (10*0.8 + 40*0.4) / 50 = 0.48.
        panel._render({
            "2": _sim_taxon_row("2", n_simulated=10, mean_tas=0.8),
            "3": _sim_taxon_row("3", n_simulated=40, mean_tas=0.4),
        })
        text = panel._text.toPlainText()
        assert "0.480" in text
        assert "0.600" not in text


class TestSummaryPanelRendersMetadata:
    """Phase F: the run-level summary dock also shows simulation-variable
    metadata (damage/fragment-length params, age, free-form notes) when
    present -- descriptive context alongside the scores, never affecting them."""

    def test_no_metadata_omits_parameters_section(self):
        panel = SimulationSummaryPanel()
        panel._render({"2": _sim_taxon_row("2")}, metadata=None)
        assert "Simulation Parameters" not in panel._text.toPlainText()

    def test_empty_metadata_dict_omits_parameters_section(self):
        panel = SimulationSummaryPanel()
        panel._render({"2": _sim_taxon_row("2")}, metadata={})
        assert "Simulation Parameters" not in panel._text.toPlainText()

    def test_metadata_present_shows_section_with_friendly_label(self):
        panel = SimulationSummaryPanel()
        panel._render({"2": _sim_taxon_row("2")}, metadata={"damage_nick": "0.03"})
        text = panel._text.toPlainText()
        assert "Simulation Parameters" in text
        assert "0.03" in text
        assert "nick rate" in text  # friendly label from SIMULATION_METADATA_FIELDS

    def test_unrecognized_key_still_shown_with_raw_key_as_label(self):
        panel = SimulationSummaryPanel()
        panel._render({"2": _sim_taxon_row("2")}, metadata={"my_custom_note": "hello"})
        text = panel._text.toPlainText()
        assert "my_custom_note" in text
        assert "hello" in text

    def test_html_special_characters_in_value_are_escaped_not_broken(self):
        # A free-form note is user-supplied text rendered as HTML -- must not
        # let '<'/'>' fragments be interpreted as real markup. Capture the
        # raw HTML string passed to setHtml() directly (rather than relying
        # on Qt's own re-serialization) to check escaping happened before
        # Qt ever parsed it.
        panel = SimulationSummaryPanel()
        captured_html = []
        panel._text.setHtml = captured_html.append
        panel._render({"2": _sim_taxon_row("2")}, metadata={"notes": "<b>bold</b> & <script>"})
        assert len(captured_html) == 1
        assert "&lt;b&gt;bold&lt;/b&gt;" in captured_html[0]
        assert "<b>bold</b>" not in captured_html[0]
        assert "<script>" not in captured_html[0]


class TestSummaryPanelMetricTooltips:
    """2026-07-23: the Simulation Summary dock had no per-metric explanations
    at all (only a single static caveat line below the table) -- a user had
    no way to learn what e.g. "Mean divergence" or "TN (dedup)" means or how
    it's calculated without leaving the GUI. Qt's rich-text engine surfaces
    an HTML `title` attribute as a real hover tooltip (QTextCharFormat.toolTip()),
    so embedding one per metric is a genuine, working tooltip, not decoration."""

    def _render_html(self, panel, summary):
        captured = []
        panel._text.setHtml = captured.append
        panel._render(summary)
        return captured[0]

    def test_every_summary_metric_has_a_title_attribute(self):
        panel = SimulationSummaryPanel()
        html = self._render_html(panel, {"2": _sim_taxon_row("2")})
        for label in ("Simulated taxa", "Simulated reads", "TN (dedup)",
                      "FP (moderate+severe)", "Classification rate", "Mean divergence", "Mean TAS"):
            idx = html.index(f">{label}<")
            # The <td ... title="...">LABEL< snippet must have a real, non-empty tooltip.
            preceding = html[:idx]
            assert 'title="' in preceding[-400:], f"no title attribute found near {label!r}"

    def test_tooltip_text_is_substantive_not_a_stub(self):
        panel = SimulationSummaryPanel()
        html = self._render_html(panel, {"2": _sim_taxon_row("2")})
        assert "PCR-duplicate" in html  # TN tooltip
        assert "taxonomic distance" in html  # divergence tooltip


class TestLoadingSignals:
    """2026-07-23: neither tab showed any indication a background load was in
    progress (SimulationSummaryPanel showed NO interim state at all -- see
    test below). load_started/load_finished let MainWindow drive the shared
    status-bar loading indicator alongside each panel's own label."""

    def test_breakdown_refresh_emits_load_started(self, tmp_path):
        panel = SimulationBreakdownPanel()
        panel._db_path = str(tmp_path / "nonexistent.fillet")
        started = []
        panel.load_started.connect(lambda: started.append(1))
        panel._refresh()
        assert started == [1]
        assert panel._status_lbl.text() == "Loading…"
        panel._worker.wait(2000)
        QApplication.processEvents()

    def test_breakdown_on_loaded_emits_load_finished(self):
        panel = SimulationBreakdownPanel()
        finished = []
        panel.load_finished.connect(lambda: finished.append(1))
        panel._on_loaded({}, {}, "some error")
        assert finished == [1]

    def test_summary_panel_set_db_path_emits_load_started_and_shows_loading_text(self, tmp_path):
        panel = SimulationSummaryPanel()
        started = []
        panel.load_started.connect(lambda: started.append(1))
        panel.set_db_path(str(tmp_path / "nonexistent.fillet"))
        assert started == [1]
        assert "Loading" in panel._text.toPlainText()
        panel._worker.wait(2000)
        QApplication.processEvents()


class TestReentrantRefreshDoesNotOrphanAWorker:
    """SimulationBreakdownPanel._refresh() has the exact same reentrancy shape
    as AssemblyPanel._refresh() (see test_assembly_panel.py's
    TestReentrantRefreshDoesNotOrphanOrMisfileAWorker): an isRunning() guard,
    then a QApplication.processEvents() call (there so "Loading..." can
    paint), and only THEN self._worker = _LoadWorker(...). A reentrant
    _refresh() call landing inside that processEvents() pump -- e.g. a queued
    Refresh click or sample-combo change -- sees self._worker still at its
    OLD (pre-dispatch) value, passes the guard, and dispatches its own
    worker; when the OUTER call resumes it overwrites self._worker with ITS
    OWN new worker, dropping the only reference to the inner call's worker.
    With no strong-ref list (pre-fix), that can abort the whole process with
    "QThread: Destroyed while thread is still running" if the orphaned
    worker is still actually running when garbage collected. Fix: a
    self._workers strong-ref list (mirrors AssemblyPanel's self._workers)."""

    def test_reentrant_refresh_does_not_orphan_the_superseded_worker(self, tmp_path, monkeypatch):
        from qtpy.QtWidgets import QApplication as _QApp

        panel = SimulationBreakdownPanel()
        panel._db_path = str(tmp_path / "nonexistent.fillet")
        panel._sample_combo.addItem("A")
        panel._sample_combo.addItem("B")

        real_process_events = _QApp.processEvents
        state = {"reentered": False}

        def _reentrant_process_events(*a, **k):
            # Simulate a queued Refresh/sample-combo-change landing during
            # this exact processEvents() pump, before the outer _refresh()
            # call has reassigned self._worker for its own dispatch.
            if not state["reentered"]:
                state["reentered"] = True
                panel._sample_combo.setCurrentText("B")
                panel._refresh()
            return real_process_events(*a, **k)

        monkeypatch.setattr(_QApp, "processEvents", _reentrant_process_events)
        panel._sample_combo.setCurrentText("A")
        panel._refresh()  # pre-fix: could abort with "QThread: Destroyed..."
        monkeypatch.setattr(_QApp, "processEvents", real_process_events)

        # self._workers must exist (the strong-ref list itself is the fix)
        # and must hold on to whichever worker(s) haven't reported back yet.
        assert hasattr(panel, "_workers")
        assert panel._worker is not None
        panel._worker.wait(2000)
        for worker in list(panel._workers):
            worker.wait(2000)
        for _ in range(5):
            QApplication.processEvents()

        # Both dispatches must have actually completed and cleaned themselves
        # out of the strong-ref list -- nothing left orphaned/stuck.
        assert panel._workers == []
