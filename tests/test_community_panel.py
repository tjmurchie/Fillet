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
