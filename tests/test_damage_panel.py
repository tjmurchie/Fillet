"""Tests for fillet.gui.damage_panel -- specifically the "select zero
samples must not be treated as select all" bug (2026-07 audit finding):
_DmgWorker.run()'s sample-filter branch used a truthy check on
`self._selected`, so None (no filter active) and [] (user explicitly
unchecked every sample) were treated identically -- an explicit empty
selection silently showed the full unfiltered aggregate instead of "no
data."
"""
from __future__ import annotations

from unittest.mock import MagicMock, patch

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.damage_panel import _DmgWorker  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


class _FakeDB:
    """Stands in for ViewerDB -- returns 2 samples' worth of reads with no
    real alignment evidence (compute_damage_pattern handles empty hits fine;
    the bug under test is about which reads reach it, not damage math)."""

    def __init__(self, path):
        self.path = path
        self.con = MagicMock()

    def reads(self, taxids, sample="__ALL__", limit=None, descendants=True,
              ordered=False, max_desc=0):
        return [
            {"sample_id": "S1", "hits": [], "read_len": 50, "read_sequence": "A" * 50},
            {"sample_id": "S2", "hits": [], "read_len": 50, "read_sequence": "A" * 50},
        ]


def _run_worker(selected):
    worker = _DmgWorker("fake.fillet", ["9606"], selected, limit=100)
    captured = {}
    worker.finished.connect(lambda results: captured.update(results=results))
    worker.error.connect(lambda msg: captured.update(error=msg))
    with patch("fillet.viewer_sqlite.ViewerDB", _FakeDB):
        worker.run()
    return captured


class TestDmgWorkerSelectedSamplesNoneVsEmpty:
    def test_none_shows_all_samples_combined(self):
        captured = _run_worker(None)
        assert "error" not in captured
        results = captured["results"]
        # No filter -> a single "__ALL__" group covering both samples' reads.
        assert len(results) == 1
        assert results[0][0] == "__ALL__"
        assert results[0][1]["total_reads"] == 2

    def test_empty_list_shows_nothing_not_everything(self):
        # This is the bug: an explicit "select zero samples" must produce NO
        # groups at all, not silently fall back to the full aggregate.
        captured = _run_worker([])
        assert "error" not in captured
        assert captured["results"] == []

    def test_specific_selection_filters_to_that_sample_only(self):
        captured = _run_worker(["S1"])
        assert "error" not in captured
        results = captured["results"]
        assert len(results) == 1
        assert results[0][0] == "S1"
        assert results[0][1]["total_reads"] == 1

    def test_selection_with_no_matching_reads_shows_nothing_not_all(self):
        # 2026-07 adversarial-verification finding: this used to fall back to
        # showing the pooled aggregate of the DESELECTED samples (labeled
        # "__ALL__", no visual cue it wasn't the selection's own data) --
        # functionally the same confusion as the None-vs-[] bug this file
        # fixes elsewhere, and inconsistent with _CovWorker (coverage_panel.py),
        # which already correctly showed nothing for this exact case. Fixed
        # to match: a selection with zero matching reads shows no data.
        captured = _run_worker(["S_not_present"])
        assert "error" not in captured
        assert captured["results"] == []
