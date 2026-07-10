"""Tests for fillet.gui.analysis_panel -- data-binding correctness only.

2026-07 audit finding (Tyler: "make sure all of the info that appears in the
GUI is directly linked properly to the real data in the files"): _node_tier()
correctly returns 0 (not None) for a genuine Tier-0 ("Rejected") taxon
(relic_lca.py explicitly assigns tier 0 to flagged/contaminant/high-blank-
fraction taxa), but nearly every consumer across this file tested truthiness
(`if t`) rather than `if t is not None`, and in Python 0 is falsy -- so a
rejected taxon was silently treated as "no tier data" (default grey color,
no tier badge, blank tier column on CSV/reproducible-script export) in every
chart and export path, indistinguishable from a taxon with no authenticity
assessment at all.
"""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.analysis_panel import (  # noqa: E402
    AnalysisPanel,
    _node_tier,
    _TIER_COLORS,
)


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _node(tier, taxid="1", name="TestTaxon"):
    return {"taxid": taxid, "name": name, "rank": "species",
            "metrics": {"authenticity_tier": tier}}


class TestNodeTier:
    def test_tier_zero_returns_int_zero_not_none(self):
        assert _node_tier(_node(0)) == 0

    def test_missing_tier_returns_none(self):
        assert _node_tier({"metrics": {}}) is None


class TestTierColorForNode:
    def test_tier_zero_gets_real_tier_color_not_default_grey(self):
        panel = AnalysisPanel()
        assert panel._tier_color_for_node(_node(0)) == _TIER_COLORS[0]
        assert panel._tier_color_for_node(_node(0)) != "#7890a0"

    def test_tier_one_still_gets_its_own_color(self):
        panel = AnalysisPanel()
        assert panel._tier_color_for_node(_node(1)) == _TIER_COLORS[1]

    def test_no_tier_data_falls_back_to_default(self):
        panel = AnalysisPanel()
        assert panel._tier_color_for_node({"metrics": {}}) == "#7890a0"


class TestTaxaColorFor:
    def test_tier_zero_used_as_fallback_color_when_no_palette_or_override(self):
        panel = AnalysisPanel()
        panel._active_palette = "Tier (auth.)"
        color = panel._taxa_color_for(_node(0), 0)
        assert color == _TIER_COLORS[0]


class TestReproducibleScriptTierColors:
    """The exported reproducible-code ZIP's embedded tier-color dict must
    match the live _TIER_COLORS exactly, not a stale hand-copied version
    (previously: tier 5 wrongly red, tier 0 missing, a phantom tier 6)."""

    def test_reproducible_script_dict_matches_canonical(self):
        import inspect
        import fillet.gui.analysis_panel as mod
        src = inspect.getsource(mod)
        assert "tier_colors_repr = repr(dict(_TIER_COLORS))" in src
        # Confirm the old stale literal is gone.
        assert '"#e03838", 6: "#9e9e9e"' not in src


class TestRenderTierSummaryExcludesMissingTierData:
    """2026-07 audit finding (independent verification pass on the earlier
    Tier-0 falsy-check fix): _render_tier_summary's non-stacked branch still
    used `_node_tier(n) or 0`, folding nodes with NO tier data at all into
    the Tier-0 ("Rejected") bucket -- inconsistent with the stacked branch
    just above it, which correctly excludes such nodes via
    `_node_tier(n) == tier` (None never equals a real tier)."""

    def test_no_tier_node_not_counted_as_tier_zero(self):
        from matplotlib.figure import Figure
        panel = AnalysisPanel()
        panel._fig = Figure(figsize=(6, 4))
        node_tier0 = {"taxid": "1", "name": "Rejected", "metrics": {"authenticity_tier": 0}}
        node_no_tier = {"taxid": "2", "name": "Unassessed", "metrics": {}}
        panel._render_tier_summary([node_tier0, node_no_tier], ["S1"], {})
        ax = panel._fig.axes[0]
        tier0_bar_height = ax.patches[0].get_height()
        assert tier0_bar_height == 1
