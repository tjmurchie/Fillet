"""Tests for fillet.gui.community_panel.

2026-07 audit finding: PERMANOVA/ANOSIM/betadisper never recomputed when the
distance-metric dropdown changed, and neither the on-screen labels nor the
exported stats TSV recorded which of the 6 metrics produced the shown
numbers -- changing the metric updated the ordination plot but silently left
stale stats from the previous metric on screen with no way to tell.
"""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.community_panel import CommunityAnalysisPanel, _PlotSlot  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


class TestDistMetricChangeTriggersStatsRefresh:
    def test_plot_slot_emits_signal_on_metric_change(self):
        slot = _PlotSlot(0)
        received = []
        slot.dist_metric_changed.connect(received.append)
        slot._on_dist_changed("Jaccard")
        assert received == ["Jaccard"]
        assert slot._distance_metric == "Jaccard"

    def test_non_primary_slot_metric_change_does_not_touch_stats_debounce(self):
        panel = CommunityAnalysisPanel()
        assert not panel._stats_debounce.isActive()
        panel._slots[1]._on_dist_changed("Jaccard")
        # Only slot 0 drives the shared stats (see _start_stats()'s own comment) --
        # a different slot's metric changing must not trigger a recompute.
        assert not panel._stats_debounce.isActive()

    def test_slot_zero_metric_change_schedules_stats_recompute(self):
        panel = CommunityAnalysisPanel()
        assert not panel._stats_debounce.isActive()
        panel._slots[0]._on_dist_changed("Jaccard")
        assert panel._stats_debounce.isActive()

    def test_rebuild_canvas_rewires_slot_zero_each_time(self):
        # _rebuild_canvas() tears down and recreates all slots (e.g. on layout
        # mode change) -- the new slot 0 must get the same wiring, not just the
        # original one from __init__.
        panel = CommunityAnalysisPanel()
        panel._rebuild_canvas("1x2")
        assert not panel._stats_debounce.isActive()
        panel._slots[0]._on_dist_changed("Horn-Morisita (sedaDNA)")
        assert panel._stats_debounce.isActive()


class TestStatsResultLabelsShowTheMetric:
    def _panel_with_metric(self, metric):
        panel = CommunityAnalysisPanel()
        panel._stats_metric = metric
        return panel

    def test_permanova_label_includes_metric(self):
        panel = self._panel_with_metric("Horn-Morisita (sedaDNA)")
        panel._on_stats_result({"permanova": {"R2": 0.5, "F": 2.0, "p": 0.01}})
        assert "[Horn-Morisita (sedaDNA)]" in panel._stats_permanova.text()

    def test_anosim_label_includes_metric(self):
        panel = self._panel_with_metric("Jaccard")
        panel._on_stats_result({"anosim": {"R": 0.3, "p": 0.2}})
        assert "[Jaccard]" in panel._stats_anosim.text()

    def test_betadisper_label_includes_metric(self):
        panel = self._panel_with_metric("Bray-Curtis")
        panel._on_stats_result({"betadisper": {"F": 1.0, "p": 0.5}})
        assert "[Bray-Curtis]" in panel._stats_betadisper.text()

    def test_betadisper_none_label_includes_metric(self):
        panel = self._panel_with_metric("Bray-Curtis")
        panel._on_stats_result({"betadisper": None})
        assert "[Bray-Curtis]" in panel._stats_betadisper.text()

    def test_error_labels_include_metric(self):
        panel = self._panel_with_metric("Jaccard")
        panel._on_stats_result({"permanova": {"error": "boom"}, "anosim": {"error": "boom"}})
        assert "[Jaccard]" in panel._stats_permanova.text()
        assert "[Jaccard]" in panel._stats_anosim.text()

    def test_no_metric_set_omits_tag_cleanly(self):
        # Backward-compatible: before any stats have ever run, _stats_metric
        # is "" -- must not render a bare "[]" tag.
        panel = CommunityAnalysisPanel()
        panel._on_stats_result({"permanova": {"R2": 0.1, "F": 1.0, "p": 0.5}})
        assert "[]" not in panel._stats_permanova.text()

    def test_export_stats_carries_the_metric_tag(self, tmp_path, monkeypatch):
        panel = self._panel_with_metric("Horn-Morisita (sedaDNA)")
        panel._on_stats_result({"permanova": {"R2": 0.5, "F": 2.0, "p": 0.01}})
        out_path = tmp_path / "stats.tsv"
        monkeypatch.setattr(
            "fillet.gui.community_panel.QFileDialog.getSaveFileName",
            lambda *a, **k: (str(out_path), ""),
        )
        monkeypatch.setattr(
            "fillet.gui.community_panel.QMessageBox.information",
            lambda *a, **k: None,
        )
        panel._export_stats()
        text = out_path.read_text()
        assert "Horn-Morisita (sedaDNA)" in text


class TestReentrantStartStatsDoesNotOrphanASupersededWorker:
    """_start_stats() re-fires on its own debounce timer whenever
    grouping/samples/n_perm change again. Pre-fix it did
    `if isRunning(): quit(); wait(500)` and then unconditionally overwrote
    self._stats_worker -- quit() is a no-op (_StatsWorker.run() never starts
    a Qt event loop, it's a plain synchronous computation) and a real
    permutation test (n_perm defaults to 999) routinely takes longer than
    500ms, so the old worker could still be running when its only Python
    reference was dropped. Qt aborts with "QThread: Destroyed while thread
    is still running" the moment a still-running QThread is garbage
    collected (same bug class as assembly_panel's _LoadWorker/_workers). It
    also left the superseded worker's result_ready connected, so its stale
    result could land AFTER and clobber the newer run's on-screen numbers.
    """

    def test_reentrant_start_stats_keeps_old_worker_alive_and_ignores_its_stale_result(
        self, monkeypatch
    ):
        import threading
        import time

        import numpy as np

        import fillet.gui.community_panel as cp

        received = []
        monkeypatch.setattr(
            CommunityAnalysisPanel, "_on_stats_result",
            lambda self, out: received.append(out),
        )

        call_idx = {"n": 0}
        started_evt = threading.Event()

        def _fake_permanova(D, groups, n_perm):
            idx = call_idx["n"]
            call_idx["n"] += 1
            if idx == 0:
                started_evt.set()
                time.sleep(0.2)  # still running when the 2nd _start_stats() fires
            return {"call": idx}

        monkeypatch.setattr(cp, "run_permanova", _fake_permanova)
        monkeypatch.setattr(cp, "run_anosim", lambda D, groups, n_perm: {})
        monkeypatch.setattr(cp, "run_betadisper", lambda D, groups: None)

        panel = CommunityAnalysisPanel()
        panel._all_samples = ["s1", "s2"]
        panel._matrix_samples = ["s1", "s2"]      # the stats use the samples that entered the matrix
        panel._grouping = {"s1": "G1", "s2": "G2"}
        # taxa (rows) x samples (columns) -- matches compute_distance's
        # expected orientation, one column per sample in panel._all_samples.
        panel._mat = np.array([[5, 0], [0, 5], [2, 1]], dtype=np.int64)

        panel._start_stats()
        first_worker = panel._stats_worker
        assert started_evt.wait(2.0), "background worker never started running"
        assert first_worker is not None and first_worker.isRunning()

        panel._start_stats()  # simulates the debounce timer re-firing mid-run
        second_worker = panel._stats_worker
        assert second_worker is not first_worker

        # The superseded worker must be kept alive (not orphaned) until it
        # actually finishes -- this is the fix itself.
        assert first_worker in panel._retiring_stats_workers

        second_worker.wait(2000)
        first_worker.wait(2000)
        for _ in range(5):
            QApplication.processEvents()

        assert panel._retiring_stats_workers == [], (
            "superseded worker must remove itself once actually finished"
        )
        # Only the SECOND (superseding) run's result should ever have reached
        # _on_stats_result -- the first (stale, slow) run's result must have
        # been silently dropped, not allowed to clobber the display later.
        assert len(received) == 1
        assert received[0]["permanova"]["call"] == 1
