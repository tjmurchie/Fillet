"""Tests for fillet.gui.spider_widget -- data-binding correctness for the
spider chart's Reads spoke (metrics_to_values()) and the taxon-authenticity-
tier colour palette (_TIER_PALETTE).

The Reads spoke must not fall back through direct_weighted_reads ->
direct_hard_reads -> hard_reads. "hard_reads" is cumulative_hard_reads
(relic_lca.py rolls this up to include every descendant's reads too), not a
schema-compatible direct-reads fallback. An LCA-collapsed ancestor node with
zero reads assigned directly to it (direct_hard_reads == 0) would show a
maxed-out Reads spoke driven entirely by descendant reads it has no direct
evidence for.
"""
from __future__ import annotations

import pytest

qtpy = pytest.importorskip("qtpy")

from fillet.gui.spider_widget import metrics_to_values


READS_INDEX = 3  # [v_dmg, v_coverage, v_post, v_reads, v_blank, v_comp, v_identity]


class TestReadsSpokeNoCumulativeFallback:
    def test_passthrough_node_with_zero_direct_reads_shows_near_zero_spoke(self):
        """A genus/family-level LCA-collapsed node whose reads all resolved
        to child species (direct_hard_reads == 0) must NOT show a
        maxed-out Reads spoke just because its cumulative rollup is huge."""
        metrics = {
            "direct_weighted_reads": 0.0,
            "direct_hard_reads": 0,
            "hard_reads": 50000,  # cumulative -- rolled up from descendants
            "by_sample": {},
        }
        values = metrics_to_values(metrics)
        assert values[READS_INDEX] == 0.0

    def test_real_direct_reads_still_produce_a_nonzero_spoke(self):
        metrics = {
            "direct_weighted_reads": 0.0,
            "direct_hard_reads": 500,
            "hard_reads": 50000,
            "by_sample": {},
        }
        values = metrics_to_values(metrics)
        assert values[READS_INDEX] > 0.5  # 500 direct reads is well into the green zone


class TestTierPaletteMatchesCanonicalSemantics:
    """_TIER_PALETTE's colour for a taxon's authenticity_tier (0=rejected/
    flagged .. 5=present only/minimal evidence, per relic_lca.py's own
    ReadAssignment.authenticity_tier docstring) must agree with the SAME
    tier's colour everywhere else in the GUI (tree_graphics.py's
    _AUTH_TIER_COLORS, auth_panel.py's _TIER_COLORS) -- otherwise a flagged
    taxon renders as a neutral/grey spider chart (looking fine) while a
    merely-thin-evidence taxon renders in alarm red, exactly backwards from
    what the colour is supposed to communicate. This is the same class of
    tier-0/tier-5 colour inversion already found and fixed in
    tree_graphics.py's own inline spider-glyph dict."""

    def test_tier_0_is_red_not_grey(self):
        from fillet.gui.spider_widget import _TIER_PALETTE

        assert _TIER_PALETTE[0].name() == "#e03838", (
            "tier 0 (rejected/flagged) must be red, matching "
            "tree_graphics.py's _AUTH_TIER_COLORS[0]"
        )

    def test_tier_5_is_grey_not_red(self):
        from fillet.gui.spider_widget import _TIER_PALETTE

        assert _TIER_PALETTE[5].name() == "#7890a0", (
            "tier 5 (present only, minimal evidence) must be blue-grey, "
            "matching tree_graphics.py's _AUTH_TIER_COLORS[5]"
        )

    def test_matches_tree_graphics_auth_tier_colors_for_every_tier(self):
        from fillet.gui.spider_widget import _TIER_PALETTE
        from fillet.gui.tree_graphics import _AUTH_TIER_COLORS

        for tier in range(6):
            assert _TIER_PALETTE[tier].name() == _AUTH_TIER_COLORS[tier].name(), (
                f"tier {tier}: spider_widget._TIER_PALETTE "
                f"({_TIER_PALETTE[tier].name()}) disagrees with "
                f"tree_graphics._AUTH_TIER_COLORS ({_AUTH_TIER_COLORS[tier].name()})"
            )
