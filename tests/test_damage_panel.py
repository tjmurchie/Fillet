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
        all_reads = [
            {"sample_id": "S1", "hits": [], "read_len": 50, "read_sequence": "A" * 50},
            {"sample_id": "S2", "hits": [], "read_len": 50, "read_sequence": "A" * 50},
        ]
        # Mirror ViewerDB.reads()'s real contract: "__ALL__" (or a falsy
        # value) means no filter; a single sample_id string or a list of
        # sample_ids scopes the result server-side -- the worker under test
        # no longer does its own redundant Python-side membership filtering,
        # so this fake must actually filter (a fake that always returns
        # everything would silently hide a regression where the worker
        # forgot to pass `sample` through to the real DB at all).
        if not sample or sample == "__ALL__":
            return all_reads
        wanted = {sample} if isinstance(sample, str) else set(sample)
        return [r for r in all_reads if r["sample_id"] in wanted]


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


class TestDmgWorkerScopesTheQueryToSelectedSamples:
    """2026-07 audit finding, HIGH severity: _DmgWorker previously fetched
    sample="__ALL__" under a single global `limit`, then filtered down to
    selected samples in Python -- a real, populated selected sample could be
    entirely starved out if the global cap was consumed by OTHER (deselected)
    samples' rows first (especially likely with ordered=False, which has no
    deterministic priority order at all). The fix pushes the sample filter
    into the query itself (ViewerDB.reads()'s new list-of-sample_ids support)."""

    def test_selected_samples_passed_as_a_list_not_all(self):
        calls = []
        real_reads = _FakeDB.reads

        def _spy_reads(self, taxids, sample="__ALL__", **kwargs):
            calls.append(sample)
            return real_reads(self, taxids, sample=sample, **kwargs)

        with patch("fillet.viewer_sqlite.ViewerDB", _FakeDB):
            with patch.object(_FakeDB, "reads", _spy_reads):
                _run_worker(["S1"])
        assert calls == [["S1"]], (
            "must query with sample=['S1'] (scoping the LIMIT to just the "
            "selected sample), not sample='__ALL__' followed by a Python filter"
        )

    def test_none_selection_still_queries_all(self):
        calls = []
        real_reads = _FakeDB.reads

        def _spy_reads(self, taxids, sample="__ALL__", **kwargs):
            calls.append(sample)
            return real_reads(self, taxids, sample=sample, **kwargs)

        with patch("fillet.viewer_sqlite.ViewerDB", _FakeDB):
            with patch.object(_FakeDB, "reads", _spy_reads):
                _run_worker(None)
        assert calls == ["__ALL__"]

    def test_empty_selection_never_even_queries_the_db(self):
        calls = []
        real_reads = _FakeDB.reads

        def _spy_reads(self, taxids, sample="__ALL__", **kwargs):
            calls.append(sample)
            return real_reads(self, taxids, sample=sample, **kwargs)

        with patch("fillet.viewer_sqlite.ViewerDB", _FakeDB):
            with patch.object(_FakeDB, "reads", _spy_reads):
                _run_worker([])
        assert calls == []
