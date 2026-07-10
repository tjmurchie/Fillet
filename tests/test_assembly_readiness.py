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

import pytest

from fillet.assembly_readiness import _passes_min_tier, _assess_taxon, DEFAULT_THRESHOLDS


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


class TestAssessTaxonDirectReadsFallback:
    """2026-07-10 audit finding: _assess_taxon's direct_reads fallback used
    metrics.get("hard_reads", ...) -- hard_reads is cumulative_hard_reads
    (relic_lca.py rolls this up to include every descendant's reads too, via
    `for anc in taxonomy.ancestors(a.assigned_taxid, include_self=True):
    cum_hard[akey] += 1`), not a direct-reads count. A passthrough ancestor
    node (direct_hard_reads == 0, e.g. a genus/family-level LCA collapse
    with all its reads actually resolved to child species) would report
    thousands of "direct" reads scattered across many descendant species --
    nonsensical for assembly viability, which needs reads actually assigned
    to this taxon. Confirmed via direct repro before fixing: a synthetic
    family-rank node with direct_hard_reads=0 but hard_reads=50000 reported
    direct_reads=50000 pre-fix."""

    def _taxon_map(self):
        return {"999": ("Sciuridae", "family", "1")}

    def test_passthrough_node_with_zero_direct_reads_is_excluded(self):
        metrics = {
            "direct_weighted_reads": 0.0,
            "direct_hard_reads": 0,
            "hard_reads": 50000,  # cumulative -- rolled up from descendants
            "n_covered_windows": 2,
            "stack_concentration": 0.9,
        }
        cand = _assess_taxon(
            taxid="999", metrics=metrics, taxon_map=self._taxon_map(),
            sample_id="s1", ref_mode="organelles-nuclear",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
        )
        # direct_reads < 1 -> excluded entirely, not reported as a 50000-read candidate
        assert cand is None

    def test_real_direct_reads_used_when_weighted_is_zero(self):
        metrics = {
            "direct_weighted_reads": 0.0,
            "direct_hard_reads": 42,
            "hard_reads": 50000,
            "n_covered_windows": 2,
            "stack_concentration": 0.9,
        }
        cand = _assess_taxon(
            taxid="999", metrics=metrics, taxon_map=self._taxon_map(),
            sample_id="s1", ref_mode="organelles-nuclear",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
        )
        assert cand is not None
        assert cand.direct_reads == 42


class TestAssessTaxonFragmentLength:
    """2026-07-10 audit finding: est_depth used metrics.get("mean_read_len", 60)
    -- mean_read_len is not a real TaxonSummary field (always missing), so
    this always silently used the hardcoded 60bp fallback regardless of the
    taxon's actual observed fragment lengths. median_frag_len is the real
    per-taxon field; using it makes the depth estimate reflect real aDNA
    fragment-length variation instead of a constant assumption."""

    def test_median_frag_len_changes_depth_estimate(self):
        taxon_map = {"1": ("Test", "species", "1")}
        base_metrics = {
            "direct_weighted_reads": 100,
            "n_covered_windows": 10,
            "stack_concentration": 0.1,
        }
        short = _assess_taxon(
            taxid="1", metrics={**base_metrics, "median_frag_len": 35.0},
            taxon_map=taxon_map, sample_id="s1", ref_mode="organelles-nuclear",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
        )
        long = _assess_taxon(
            taxid="1", metrics={**base_metrics, "median_frag_len": 120.0},
            taxon_map=taxon_map, sample_id="s1", ref_mode="organelles-nuclear",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
        )
        # Same read count, different real fragment length -> different depth
        assert long.est_depth > short.est_depth
        assert short.est_depth == pytest.approx(100 * 2.0 * 35.0 / 16500, rel=1e-6)

    def test_missing_median_frag_len_falls_back_to_60bp(self):
        taxon_map = {"1": ("Test", "species", "1")}
        cand = _assess_taxon(
            taxid="1",
            metrics={"direct_weighted_reads": 100, "n_covered_windows": 10, "stack_concentration": 0.1},
            taxon_map=taxon_map, sample_id="s1", ref_mode="organelles-nuclear",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
        )
        assert cand.est_depth == pytest.approx(100 * 2.0 * 60.0 / 16500, rel=1e-6)
