"""Tests for fillet.gui.spider_widget's metrics_to_values() -- data-binding
correctness for the spider chart's Reads spoke.

2026-07 audit finding (agent review): the Reads spoke fell back through
direct_weighted_reads -> direct_hard_reads -> hard_reads. "hard_reads" is
cumulative_hard_reads (relic_lca.py rolls this up to include every
descendant's reads too), not a schema-compatible direct-reads fallback --
same bug class already fixed in assembly_readiness.py/krona_panel.py this
session. An LCA-collapsed ancestor node with zero reads assigned directly
to it (direct_hard_reads == 0) would show a maxed-out Reads spoke driven
entirely by descendant reads it has no direct evidence for.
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
