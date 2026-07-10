"""Tests for fillet.assembly_readiness -- tier ordering/filtering correctness.

2026-07 audit finding (found while auditing assembly_panel.py's GUI data
bindings -- Tyler: "make sure all of the info that appears in the GUI is
directly linked properly to the real data in the files"): both
_passes_min_tier() and get_assembly_candidates()'s internal sort key used a
tier-order dict with "D": -1, contradicting this module's own stated
ordering ("A < B < C < D < COMPETITIVE < ?"). assembly_panel.py's "Any tier"
dropdown option maps to min_tier="D" -- with the buggy dict,
_passes_min_tier(tier, "D") only returned True for tier=="D" itself (since
order.get(tier) <= -1 is false for A/B/C), so "Any tier" silently hid every
tier-A/B/C candidate instead of showing everything. The sort key had the
same bug, sorting tier-D candidates FIRST instead of last.
"""
from __future__ import annotations

from fillet.assembly_readiness import _passes_min_tier


class TestPassesMinTier:
    def test_any_tier_min_d_includes_every_letter_tier(self):
        """assembly_panel.py's "Any tier" option maps to min_tier="D" --
        this must include A, B, C, and D, not just D."""
        for tier in ("A", "B", "C", "D"):
            assert _passes_min_tier(tier, "D") is True

    def test_any_tier_excludes_competitive_and_unknown(self):
        assert _passes_min_tier("COMPETITIVE", "D") is False
        assert _passes_min_tier("?", "D") is False

    def test_a_only_excludes_worse_tiers(self):
        assert _passes_min_tier("A", "A") is True
        assert _passes_min_tier("B", "A") is False
        assert _passes_min_tier("C", "A") is False
        assert _passes_min_tier("D", "A") is False

    def test_a_or_b_includes_a_and_b_only(self):
        assert _passes_min_tier("A", "B") is True
        assert _passes_min_tier("B", "B") is True
        assert _passes_min_tier("C", "B") is False
        assert _passes_min_tier("D", "B") is False

    def test_a_b_or_c_excludes_only_d(self):
        assert _passes_min_tier("A", "C") is True
        assert _passes_min_tier("B", "C") is True
        assert _passes_min_tier("C", "C") is True
        assert _passes_min_tier("D", "C") is False
