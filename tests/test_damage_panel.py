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


class TestWeightedGroupAverage:
    """Tests for _weighted_group_average() -- the overlay-mode merge bug found
    2026-09-01 (investigating a "damage curve looks wrong in the GUI" report):
    previously divided by n_p (pattern count) instead of weighting by each
    pattern's own total_reads, so a tiny noisy sample and a huge well-supported
    sample were given equal influence over the merged curve."""

    def test_weighted_by_reads_not_by_pattern_count(self):
        from fillet.gui.damage_panel import _weighted_group_average

        # Pattern A: 10 reads, rate 1.0 everywhere (noisy small sample).
        # Pattern B: 1000 reads, rate 0.1 everywhere (well-supported).
        pat_a = {"total_reads": 10, "ct_5p": [1.0, 1.0], "ga_3p": [1.0, 1.0], "fld": {}}
        pat_b = {"total_reads": 1000, "ct_5p": [0.1, 0.1], "ga_3p": [0.1, 0.1], "fld": {}}
        patterns = [("S1", pat_a), ("S2", pat_b)]

        ct_avg, ga_avg, fld_norm, total_reads = _weighted_group_average(patterns, n_pos=2)

        # Old (buggy) unweighted average: (1.0 + 0.1) / 2 = 0.55
        # New (correct) weighted average: (1.0*10 + 0.1*1000) / (10+1000) = 110/1010
        expected = (1.0 * 10 + 0.1 * 1000) / 1010
        assert ct_avg == pytest.approx([expected, expected])
        assert ga_avg == pytest.approx([expected, expected])
        assert abs(ct_avg[0] - 0.55) > 0.1, (
            "sanity check: weighted result must differ meaningfully from the "
            "old unweighted 0.55 -- otherwise this test wouldn't have caught "
            "the bug"
        )
        assert total_reads == 1010

    def test_fld_merge_also_weighted_by_reads(self):
        from fillet.gui.damage_panel import _weighted_group_average

        # Pattern A: 10 reads, all length 30 (fld sums to 1.0 -- a per-sample
        # normalized distribution, same as the real pipeline produces).
        # Pattern B: 1000 reads, all length 50.
        pat_a = {"total_reads": 10, "ct_5p": [], "ga_3p": [], "fld": {30: 1.0}}
        pat_b = {"total_reads": 1000, "ct_5p": [], "ga_3p": [], "fld": {50: 1.0}}
        patterns = [("S1", pat_a), ("S2", pat_b)]

        _, _, fld_norm, _ = _weighted_group_average(patterns, n_pos=2)

        # Old (buggy): {30: 0.5, 50: 0.5} -- equal weight regardless of read count.
        # New (correct): length 50 (1000 reads) should dominate length 30 (10 reads).
        assert fld_norm[50] > fld_norm[30]
        assert fld_norm[30] == pytest.approx(10 / 1010)
        assert fld_norm[50] == pytest.approx(1000 / 1010)

    def test_zero_total_reads_falls_back_to_plain_average(self):
        """Degenerate case (e.g. placeholder/all-zero patterns): must not divide
        by zero, and must not crash -- falls back to a plain per-pattern average."""
        from fillet.gui.damage_panel import _weighted_group_average

        pat_a = {"total_reads": 0, "ct_5p": [0.4], "ga_3p": [0.4], "fld": {}}
        pat_b = {"total_reads": 0, "ct_5p": [0.8], "ga_3p": [0.8], "fld": {}}
        patterns = [("S1", pat_a), ("S2", pat_b)]

        ct_avg, ga_avg, fld_norm, total_reads = _weighted_group_average(patterns, n_pos=1)
        assert ct_avg == pytest.approx([0.6])
        assert ga_avg == pytest.approx([0.6])
        assert total_reads == 0


class TestExportPngReportsFailure:
    """QPixmap.save() returns False instead of raising, so an ignored result
    meant a failed export looked like a success."""

    def test_ui_export_warns_when_the_png_cannot_be_written(self, tmp_path, monkeypatch):
        from fillet.gui.damage_panel import DamagePanel
        panel = DamagePanel()
        panel.resize(400, 300)
        bad_path = str(tmp_path / "does_not_exist_dir" / "out.png")
        monkeypatch.setattr(
            "qtpy.QtWidgets.QFileDialog.getSaveFileName", lambda *a, **kw: (bad_path, ""),
        )
        warnings = []
        monkeypatch.setattr(
            "qtpy.QtWidgets.QMessageBox.warning", lambda *a, **kw: warnings.append(a),
        )
        try:
            panel._export_png()
            assert warnings, "expected a warning dialog when the PNG export fails"
        finally:
            panel.deleteLater()
