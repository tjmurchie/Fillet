"""Tests for fillet.gui.plausibility_audit_panel -- data-binding correctness.

Mirrors test_read_fate_panel.py's pattern (same panel skeleton, same testing
style) for the new Phase 4 GUI tab: a full record of every taxon flagged by
organelle_gap_flag/eco_implausibility_flag, whether or not the corresponding
enable_* gate is on or the taxon survives reported output.
"""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.plausibility_audit_panel import (  # noqa: E402
    PlausibilityAuditPanel, _GATE_COLORS, _COLUMNS, _COLUMN_TOOLTIPS,
)


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _make_rows():
    return [
        {"sample_id": "S1", "taxid": "9904", "name": "Bos gaurus",
         "plausibility_category": "eco_implausibility_flag", "weight": 0.5,
         "composite_before": 0.49, "composite_after": 0.245, "suppressed": True},
        {"sample_id": "S1", "taxid": "13", "name": "Dolphin",
         "plausibility_category": "organelle_gap_flag", "weight": 0.19,
         "composite_before": 0.6, "composite_after": 0.6, "suppressed": False},
    ]


class TestPopulateTable:
    def test_populate_table_with_real_rows_does_not_raise(self):
        panel = PlausibilityAuditPanel()
        panel._populate_table(_make_rows())

    def test_summary_labels_show_correct_values(self):
        panel = PlausibilityAuditPanel()
        panel._populate_table(_make_rows())
        assert panel._lbl_flagged.text() == "Flagged: 2"
        assert panel._lbl_suppressed.text() == "Suppressed: 1"
        assert panel._lbl_surviving.text() == "Surviving: 1"

    def test_empty_rows_shows_placeholder(self):
        # isHidden() reflects this widget's own explicit show()/hide() calls;
        # isVisible() additionally requires the whole ancestor chain (including
        # a shown top-level window) to be visible, which a standalone panel
        # instance in a unit test never has.
        panel = PlausibilityAuditPanel()
        panel._populate_table([])
        assert not panel._placeholder.isHidden()
        assert panel._table.isHidden()
        assert panel._lbl_flagged.text() == "Flagged: —"

    def test_table_row_count_matches_input(self):
        panel = PlausibilityAuditPanel()
        panel._populate_table(_make_rows())
        assert panel._table.rowCount() == 2

    def test_suppressed_column_shows_yes_no(self):
        panel = PlausibilityAuditPanel()
        panel._populate_table(_make_rows())
        # Column index 6 is "Suppressed" per _COLUMNS.
        vals = {panel._table.item(row, 1).text(): panel._table.item(row, 6).text()
                for row in range(panel._table.rowCount())}
        assert vals["Bos gaurus"] == "Yes"
        assert vals["Dolphin"] == "No"


class TestGateColors:
    def test_both_real_gate_names_have_colors(self):
        for gate in ("organelle_gap_flag", "eco_implausibility_flag"):
            assert gate in _GATE_COLORS


class TestHeaderTooltips:
    def test_every_column_has_a_header_tooltip(self):
        headers = {header for header, _, _ in _COLUMNS}
        missing = headers - set(_COLUMN_TOOLTIPS)
        assert not missing, f"Columns missing a header tooltip: {missing}"


class TestLoadingSignals:
    def test_refresh_emits_load_started_before_starting_the_worker(self, tmp_path):
        panel = PlausibilityAuditPanel()
        panel._db_path = str(tmp_path / "nonexistent.fillet")
        started = []
        panel.load_started.connect(lambda: started.append(1))
        panel._refresh()
        assert started == [1]
        assert panel._status_lbl.text() == "Loading…"
        panel._worker.wait(2000)
        QApplication.processEvents()

    def test_on_loaded_emits_load_finished(self):
        panel = PlausibilityAuditPanel()
        finished = []
        panel.load_finished.connect(lambda: finished.append(1))
        panel._on_loaded([], "some error")
        assert finished == [1]

    def test_on_loaded_with_error_shows_error_status(self):
        panel = PlausibilityAuditPanel()
        panel._on_loaded([], "boom")
        assert "boom" in panel._status_lbl.text()


class TestEndToEndWithRealDatabase:
    """Full round trip: write via write_plausibility_audit, load via the
    panel's real _LoadWorker (not a hand-built row list), confirming the
    panel is actually wired to the real reader function, not just tested
    against synthetic data that happens to match its own assumptions."""

    def test_real_db_round_trip(self, tmp_path):
        import sqlite3
        from fillet.viewer_sqlite import write_plausibility_audit

        db_path = tmp_path / "test.fillet"
        # write_plausibility_audit only needs the table to exist -- doesn't
        # require a full real .fillet schema for this narrow round-trip check.
        sqlite3.connect(str(db_path)).close()
        write_plausibility_audit(str(db_path), _make_rows())

        panel = PlausibilityAuditPanel()
        panel._db_path = str(db_path)
        panel._refresh()
        panel._worker.wait(2000)
        QApplication.processEvents()

        assert panel._table.rowCount() == 2
        assert panel._lbl_flagged.text() == "Flagged: 2"
