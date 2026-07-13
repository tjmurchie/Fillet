"""Tests for fillet.gui.coverage_panel -- specifically the "select zero
samples must not be treated as select all" bug (2026-07 audit finding, same
class already fixed in damage_panel.py's _DmgWorker): _CovWorker.run()'s
sample-filter branch used a truthy check on `self._selected`, so None (no
filter active) and [] (user explicitly unchecked every sample) were treated
identically -- an explicit empty selection silently showed the full
unfiltered aggregate instead of "no data."
"""
from __future__ import annotations

from unittest.mock import MagicMock, patch

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.coverage_panel import _CovWorker  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


class _FakeDB:
    """Stands in for ViewerDB -- 2 samples' worth of reads for the filtered
    path, plus a distinct db.coverage() result for the unfiltered path, so
    tests can tell which code path actually ran."""

    def __init__(self, path):
        self.path = path
        self.con = MagicMock()

    def reads(self, taxids, sample="__ALL__", limit=None, descendants=True, ordered=False):
        return [
            {"sample_id": "S1", "best_subject_id": "acc1", "best_hit_name": "n1",
             "best_slen": 100, "best_sstart": 1, "best_send": 50, "posterior": 0.9,
             "read_id": "r1"},
            {"sample_id": "S2", "best_subject_id": "acc2", "best_hit_name": "n2",
             "best_slen": 100, "best_sstart": 1, "best_send": 50, "posterior": 0.9,
             "read_id": "r2"},
        ]

    def coverage(self, taxids, sample="__ALL__", limit=10000):
        return {"subjects": [{"subject_id": "acc-unfiltered", "name": "unfiltered",
                               "slen": 100, "intervals": []}], "total_reads": 2}


def _run_worker(selected):
    worker = _CovWorker("fake.fillet", ["9606"], selected)
    captured = {}
    worker.finished.connect(lambda cov: captured.update(cov=cov))
    worker.error.connect(lambda msg: captured.update(error=msg))
    with patch("fillet.viewer_sqlite.ViewerDB", _FakeDB):
        worker.run()
    return captured


class TestCovWorkerSelectedSamplesNoneVsEmpty:
    def test_none_uses_the_unfiltered_db_coverage_path(self):
        captured = _run_worker(None)
        assert "error" not in captured
        cov = captured["cov"]
        assert cov["total_reads"] == 2
        assert cov["subjects"][0]["subject_id"] == "acc-unfiltered"

    def test_empty_list_shows_nothing_not_everything(self):
        # This is the bug: an explicit "select zero samples" must produce an
        # empty coverage result, not silently fall back to the unfiltered
        # db.coverage() aggregate.
        captured = _run_worker([])
        assert "error" not in captured
        assert captured["cov"] == {"subjects": [], "total_reads": 0}

    def test_specific_selection_filters_to_that_sample_only(self):
        captured = _run_worker(["S1"])
        assert "error" not in captured
        cov = captured["cov"]
        assert cov["total_reads"] == 1
        assert cov["subjects"][0]["subject_id"] == "acc1"
