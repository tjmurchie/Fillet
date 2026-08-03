"""Tests for fillet.gui.auth_panel -- data-binding correctness only.

2026-07 audit finding (Tyler: "make sure all of the info that appears in the
GUI is directly linked properly to the real data in the files"): tier 0
("Rejected") is a real, meaningful classification (relic_lca.py) -- but
load_node() tested truthiness (`if tier:`) at two sites, treating tier 0 the
same as "no tier data at all" (the exact same bug class already found and
fixed in analysis_panel.py, main_window.py, and community_engine.py this
session). The tier badge never showed for a rejected taxon, and the "Tier"
metric row showed "-" instead of "T0 Rejected".
"""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.auth_panel import AuthenticationPanel  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _node(tier=None, taxid="1", name="TestTaxon"):
    metrics = {"by_sample": {}}
    if tier is not None:
        metrics["authenticity_tier"] = tier
    return {"taxid": taxid, "name": name, "metrics": metrics}


class TestTierBadgeVisibility:
    def test_tier_zero_shows_badge_not_hides_it(self):
        panel = AuthenticationPanel()
        panel.load_node(_node(tier=0))
        assert panel._tier_badge.isHidden() is False
        assert panel._tier_badge.text() == "T0 Rejected"

    def test_tier_one_shows_badge(self):
        panel = AuthenticationPanel()
        panel.load_node(_node(tier=1))
        assert panel._tier_badge.isHidden() is False
        assert panel._tier_badge.text() == "T1 Excellent"

    def test_no_tier_data_hides_badge(self):
        panel = AuthenticationPanel()
        panel.load_node(_node(tier=None))
        assert panel._tier_badge.isHidden() is True


class TestPanelLevelTooltips:
    """2026-07-23: only 4 setToolTip calls existed in this file (font
    buttons + the Details tab's per-metric rows built via a shared _kv/_row
    helper) -- the tier badge and the two scatter charts themselves (a single
    matplotlib canvas, not addressable per-point) had no tooltip at all."""

    def test_tier_badge_has_a_tooltip(self):
        panel = AuthenticationPanel()
        assert panel._tier_badge.toolTip() != ""

    def test_canvas_has_a_tooltip_explaining_both_scatters(self):
        panel = AuthenticationPanel()
        panel.load_node(_node(tier=2))
        tip = panel._canvas.toolTip()
        assert "Classification Evidence" in tip
        assert "Authentication" in tip
        assert "Modern/contaminant" in tip


def _multi_sample_node(by_sample, taxid="1", name="TestTaxon"):
    metrics = {"by_sample": by_sample}
    return {"taxid": taxid, "name": name, "metrics": metrics}


def _row_value(panel, label: str) -> str:
    """Find a _kv() row by its label text and return the value label's text --
    _row()/_kv() add a plain QWidget(QHBoxLayout(label_lbl, value_lbl)) per row
    to panel._metrics_layout with no other addressable reference."""
    lay = panel._metrics_layout
    for i in range(lay.count()):
        w = lay.itemAt(i).widget()
        if w is None or w.layout() is None:
            continue
        row_lay = w.layout()
        if row_lay.count() < 2:
            continue
        lbl_widget = row_lay.itemAt(0).widget()
        if lbl_widget is not None and lbl_widget.text() == f"{label}:":
            return row_lay.itemAt(1).widget().text()
    raise AssertionError(f"No row found with label {label!r}")


class TestEcologicalRowGradedState:
    """Phase 4 of the graduated-plausibility plan: the 'Ecological' row used to
    be a plain binary checkmark/dash. It now shows a 3rd state (a warning) when
    eco_implausibility_flag/organelle_gap_flag fired, since those cases are
    otherwise indistinguishable from 'no ecological data at all'."""

    def _node_with_metrics(self, metrics):
        return {"taxid": "1", "name": "TestTaxon", "metrics": {**metrics, "by_sample": {}}}

    def test_eco_support_true_shows_checkmark(self):
        panel = AuthenticationPanel()
        panel.load_node(self._node_with_metrics({"eco_support": True}))
        assert _row_value(panel, "Ecological") == "✓"

    def test_no_data_shows_dash(self):
        panel = AuthenticationPanel()
        panel.load_node(self._node_with_metrics({}))
        assert _row_value(panel, "Ecological") == "—"

    def test_eco_implausibility_flag_shows_warning(self):
        panel = AuthenticationPanel()
        panel.load_node(self._node_with_metrics({
            "eco_support": False, "eco_implausibility_flag": True,
            "eco_implausibility_weight": 0.5,
        }))
        assert _row_value(panel, "Ecological") == "⚠"

    def test_organelle_gap_flag_shows_warning(self):
        panel = AuthenticationPanel()
        panel.load_node(self._node_with_metrics({
            "eco_support": False, "organelle_gap_flag": True,
            "organelle_gap_weight": 0.19,
        }))
        assert _row_value(panel, "Ecological") == "⚠"


class TestAuthScatterPerSampleTerminusCT:
    """2026-07-23 audit finding: a damaged, well-covered taxon (Tier 2, real 5'
    C->T damage curve) was plotted in the "Modern/contaminant?" zone of the
    right-hand Authentication scatter. Root cause: _draw_scatter() broadcast a
    single taxon-wide terminus C->T value to every sample's point instead of
    using each sample's own rate -- one low-signal sample's value silently
    overwrote every other sample's real damage signal.
    """

    def test_precomputed_5pos_avg_uses_each_samples_own_value(self):
        # No live DmgWorker update -- falls back to each sample's own
        # pre-computed terminus_ct_5p, not one taxon-wide aggregate.
        by_sample = {
            "low_signal": {"hard_reads": 10, "best_reference_breadth": 0.9,
                            "mean_posterior": 0.9, "terminus_ct_5p": 0.01},
            "high_damage": {"hard_reads": 500, "best_reference_breadth": 0.92,
                             "mean_posterior": 0.98, "terminus_ct_5p": 0.18},
        }
        panel = AuthenticationPanel()
        panel.load_node(_multi_sample_node(by_sample))
        ax2 = panel._fig.axes[1]
        ys = [pt[1] for pt in ax2.collections[0].get_offsets()]
        assert ys == pytest.approx([0.01, 0.18])

    def test_live_terminus_uses_each_samples_own_value_not_broadcast(self):
        by_sample = {
            "low_signal": {"hard_reads": 10, "best_reference_breadth": 0.9,
                            "mean_posterior": 0.9, "terminus_ct_5p": 0.01},
            "high_damage": {"hard_reads": 500, "best_reference_breadth": 0.92,
                             "mean_posterior": 0.98, "terminus_ct_5p": 0.18},
        }
        panel = AuthenticationPanel()
        panel.load_node(_multi_sample_node(by_sample))
        # Live DmgWorker pos-1 rates differ per sample -- the bug broadcast
        # max(values())==0.18 (or whichever arrived last) to BOTH points.
        panel.update_terminus_ct({"low_signal": 0.005, "high_damage": 0.18}, 0.0)
        ax2 = panel._fig.axes[1]
        ys = [pt[1] for pt in ax2.collections[0].get_offsets()]
        assert ys == pytest.approx([0.005, 0.18])
        assert ys[0] != ys[1]

    def test_live_terminus_falls_back_to_per_sample_precomputed_when_missing(self):
        # A sample not covered by the live DmgWorker dict falls back to its OWN
        # pre-computed terminus_ct_5p, not the other sample's live value.
        by_sample = {
            "no_live_data": {"hard_reads": 200, "best_reference_breadth": 0.85,
                              "mean_posterior": 0.95, "terminus_ct_5p": 0.15},
            "has_live_data": {"hard_reads": 500, "best_reference_breadth": 0.92,
                               "mean_posterior": 0.98, "terminus_ct_5p": 0.18},
        }
        panel = AuthenticationPanel()
        panel.load_node(_multi_sample_node(by_sample))
        panel.update_terminus_ct({"has_live_data": 0.19}, 0.0)
        ax2 = panel._fig.axes[1]
        ys = [pt[1] for pt in ax2.collections[0].get_offsets()]
        assert ys == pytest.approx([0.15, 0.19])
