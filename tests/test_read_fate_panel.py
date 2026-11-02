"""Tests for fillet.gui.read_fate_panel -- data-binding correctness only.

2026-07 audit finding (Tyler: "make sure all of the info that appears in the
GUI is directly linked properly to the real data in the files"): the summary
strip's aggregation used fate-key strings that don't match ANY real
ReadFateLine.fate value read_fate.py's _build_report() actually produces
("em_demoted"/"lca_broad"/"rank_capped"/"no_hit"/"novel" instead of the real
"unclassified_em_demoted"/"unclassified_lca_broad"/"unclassified_rank_capped"/
"unclassified_no_hits", and "novel" is never a per-line fate at all -- it's
precomputed straight into report.totals). Since ReadFateReport.count(fate)
returns None when nothing matches, and _populate_table summed these directly
(`sum(r.count(...) for r in reports)`), this crashed with a TypeError
(summing None) the moment _populate_table ran with any real report data --
i.e. on essentially every real .fillet file, not just an edge case.

Separately, the per-row _FATE_COLORS dict had the same wrong-key problem,
so every table row except "assigned" ones silently fell back to the same
default grey color regardless of its real fate.
"""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.read_fate_panel import ReadFatePanel, _FATE_COLORS, _COLUMNS, _COLUMN_TOOLTIPS  # noqa: E402
from fillet.read_fate import ReadFateReport, ReadFateLine  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _make_report(sample_id="S1"):
    report = ReadFateReport(sample_id=sample_id, source="full")
    report.lines = [
        ReadFateLine(stage="classification", fate="assigned", label="Assigned",
                     count=100, pct_of_input=0.9, pct_of_stage=0.9),
        ReadFateLine(stage="classification", fate="unclassified_em_demoted", label="EM demoted",
                     count=5, pct_of_input=0.05, pct_of_stage=0.05),
        ReadFateLine(stage="classification", fate="unclassified_no_hits", label="No hits",
                     count=2, pct_of_input=0.02, pct_of_stage=0.02),
    ]
    report.totals = {"input": 110, "assigned": 100, "novel": 3, "unclassified_total": 7}
    return report


class TestSummaryStripDoesNotCrash:
    def test_populate_table_with_real_report_does_not_raise(self):
        panel = ReadFatePanel()
        # Must not raise TypeError (summing None from unmatched fate keys).
        panel._populate_table([_make_report()])

    def test_summary_labels_show_correct_values(self):
        panel = ReadFatePanel()
        panel._populate_table([_make_report()])
        assert panel._lbl_input.text() == "Input: 110"
        assert "100" in panel._lbl_assigned.text()
        assert "3" in panel._lbl_novel.text()
        assert "7" in panel._lbl_unclassified.text()

    def test_multiple_reports_sum_correctly(self):
        panel = ReadFatePanel()
        r1 = _make_report("S1")
        r2 = _make_report("S2")
        panel._populate_table([r1, r2])
        assert panel._lbl_input.text() == "Input: 220"
        assert "200" in panel._lbl_assigned.text()


class TestPercentColumnsAreActuallyPercentages:
    """2026-10 audit finding: pct_of_input/pct_of_stage are documented,
    library-wide, as a 0-1 FRACTION (read_fate.py's ReadFateLine docstring),
    and every other consumer (JSON/TSV/text-format export) multiplies by 100
    before display -- this table's "% of input"/"% of stage" columns didn't,
    so the same underlying 0.9 fraction that the summary strip correctly
    showed as "90.0%" read as "0.9%" in this table, one row below."""

    def test_pct_of_input_column_shows_the_real_percentage(self):
        panel = ReadFatePanel()
        panel._populate_table([_make_report()])
        # Row 0 is the "assigned" line: pct_of_input=0.9 -> must read "90.0%".
        assert panel._table.item(0, 4).text() == "90.0%"

    def test_pct_of_stage_column_shows_the_real_percentage(self):
        panel = ReadFatePanel()
        panel._populate_table([_make_report()])
        assert panel._table.item(0, 5).text() == "90.0%"

    def test_small_fraction_does_not_read_as_near_zero(self):
        """The row with pct_of_input=0.02 must read '2.0%', not '0.0%'
        (which .1f-formatting a bare 0.02 without *100 would have produced)."""
        panel = ReadFatePanel()
        panel._populate_table([_make_report()])
        # Row 2 is the "unclassified_no_hits" line: pct_of_input=0.02.
        assert panel._table.item(2, 4).text() == "2.0%"


class TestFateColorsMatchRealFateStrings:
    """Every real ReadFateLine.fate string read_fate.py can produce must have
    a color entry, or table rows silently fall back to one indistinguishable
    default color."""

    REAL_FATES = [
        "input", "dropped_dedup", "dropped_adapter", "dropped_short", "dropped_quality",
        "passed_preprocessing", "screen_taxa_found", "screen_no_hit_pct",
        "assigned", "unclassified_no_hits", "unclassified_em_demoted",
        "unclassified_lca_broad", "unclassified_rank_capped", "unclassified_other",
        "contamination_flagged",
    ]

    def test_every_real_fate_has_a_color(self):
        missing = [f for f in self.REAL_FATES if f not in _FATE_COLORS]
        assert not missing, f"Missing fate colors for real fate strings: {missing}"

    def test_stale_fate_keys_removed(self):
        for stale in ("em_demoted", "lca_broad", "rank_capped", "no_hit",
                      "screened_out", "preprocessed_out", "unknown"):
            assert stale not in _FATE_COLORS


class TestHeaderTooltips:
    """2026-07-23: this panel had ZERO tooltips anywhere."""

    def test_every_column_has_a_header_tooltip(self):
        headers = {header for header, _, _ in _COLUMNS}
        missing = headers - set(_COLUMN_TOOLTIPS)
        assert not missing, f"Columns missing a header tooltip: {missing}"

    def test_summary_labels_have_tooltips(self):
        panel = ReadFatePanel()
        assert panel._lbl_input.toolTip() != ""
        assert panel._lbl_assigned.toolTip() != ""
        assert panel._lbl_novel.toolTip() != ""
        assert panel._lbl_unclassified.toolTip() != ""


class TestLoadingSignals:
    """2026-07-23: this tab could sit blank for minutes with no indication a
    load was happening. load_started/load_finished let MainWindow drive the
    shared status-bar loading indicator alongside the panel's own label."""

    def test_refresh_emits_load_started_before_starting_the_worker(self, tmp_path):
        panel = ReadFatePanel()
        panel._db_path = str(tmp_path / "nonexistent.fillet")
        started = []
        panel.load_started.connect(lambda: started.append(1))
        panel._refresh()
        assert started == [1]
        assert panel._status_lbl.text() == "Loading…"
        panel._worker.wait(2000)
        QApplication.processEvents()

    def test_on_loaded_emits_load_finished(self):
        panel = ReadFatePanel()
        finished = []
        panel.load_finished.connect(lambda: finished.append(1))
        panel._on_loaded([], "some error")
        assert finished == [1]
