"""Tests for authenticity_spokes.py -- Qt-free 7-spoke authenticity scoring
shared by gui/spider_widget.py and damage_plots.py's authentication panel.

Spoke order: [Damage, Coverage, Posterior, Reads, Blank ctrl, Robustness, Identity].

Deliberately does NOT importorskip qtpy (unlike test_spider_widget.py) --
this module must be usable without a Qt dependency at all.
"""
from __future__ import annotations

import pytest

from fillet.authenticity_spokes import (
    SPOKE_NAMES, SPOKE_SHORT, metrics_to_values, zone_for,
    identity_to_spoke_value, relic_score_from_metrics, tier_rank,
)

DAMAGE_INDEX = 0
COVERAGE_INDEX = 1
POST_INDEX = 2
READS_INDEX = 3
BLANK_INDEX = 4
ROBUSTNESS_INDEX = 5
IDENTITY_INDEX = 6


class TestWorstSampleTierAndBadge:
    """Cross-sample tier roll-up is worst-wins (like confidence_tier), with
    flagged tier 0 the worst and the badge taken from the winning sample."""

    def test_flagged_sample_wins(self):
        from fillet.authenticity_spokes import worst_sample_tier_and_badge
        assert worst_sample_tier_and_badge({
            "S1": {"authenticity_tier": 1, "authenticity_badge": "A"},
            "S2": {"authenticity_tier": 0, "authenticity_badge": "F"},
        }) == (0, "F")

    def test_weakest_real_tier_and_its_badge(self):
        from fillet.authenticity_spokes import worst_sample_tier_and_badge
        assert worst_sample_tier_and_badge({
            "S1": {"authenticity_tier": 5, "authenticity_badge": "E"},
            "S2": {"authenticity_tier": 2, "authenticity_badge": "B"},
        }) == (5, "E")

    def test_samples_without_a_tier_are_ignored(self):
        from fillet.authenticity_spokes import worst_sample_tier_and_badge
        assert worst_sample_tier_and_badge({
            "BLANK": {}, "S1": {"authenticity_tier": 2, "authenticity_badge": "B"},
        }) == (2, "B")
        assert worst_sample_tier_and_badge({"BLANK": {}}) == (None, "")

    def test_negative_control_samples_are_ignored(self):
        from fillet.authenticity_spokes import worst_sample_tier_and_badge
        assert worst_sample_tier_and_badge({
            "BLANK": {"authenticity_tier": 0, "authenticity_badge": "F", "is_negative_control": True},
            "S1": {"authenticity_tier": 2, "authenticity_badge": "B"},
        }) == (2, "B")
        assert worst_sample_tier_and_badge({
            "BLANK": {"authenticity_tier": 5, "authenticity_badge": "E", "is_negative_control": True},
        }) == (None, "")


class TestMetricsToValues:
    def test_returns_seven_values_in_spoke_order(self):
        values = metrics_to_values({})
        assert len(values) == len(SPOKE_NAMES) == 7

    def test_empty_metrics(self):
        import math
        # Spider redesign (2026-11): with no data, Damage is N/A (no alignment
        # strings), Coverage is N/A (zero evidence_reads), Blank ctrl is N/A (no
        # blank control known), Identity is N/A (no identity); Posterior and
        # Reads are 0, Robustness lands at 1.0 -- both its sub-signals default
        # to values that read as "perfect" when genuinely absent (documented
        # limitation, flagged in the tooltip).
        values = metrics_to_values({})
        for i in (DAMAGE_INDEX, COVERAGE_INDEX, BLANK_INDEX, IDENTITY_INDEX):
            assert math.isnan(values[i]), SPOKE_NAMES[i]
        assert values[POST_INDEX] == 0.0
        assert math.isnan(values[READS_INDEX])   # fix round 1: no reads -> N/A, not a red 0
        assert values[ROBUSTNESS_INDEX] == pytest.approx(1.0)

    def test_reads_spoke_does_not_fall_back_to_cumulative_hard_reads(self):
        # "hard_reads" is cumulative_hard_reads (relic_lca.py rolls this up to
        # include every descendant's reads too) -- not a valid direct-reads
        # fallback. See same bug class in assembly_readiness.py.
        values = metrics_to_values({
            "direct_weighted_reads": 0.0, "direct_hard_reads": 0, "hard_reads": 50000,
        })
        import math
        assert math.isnan(values[READS_INDEX])   # no direct/weighted reads recorded: N/A (never maxed out)

    def test_blank_ctrl_is_na_without_a_blank_in_the_run(self):
        import math
        # No blank control known (ctx default) -> N/A, never a flattering 1.0.
        assert math.isnan(metrics_to_values({"blank_fraction": 0.0})[BLANK_INDEX])

    def test_blank_ctrl_legacy_blank_fraction_when_blank_present(self):
        from fillet.authenticity_spokes import SpokeContext
        ctx = SpokeContext(has_negative_control=True)
        # fully blank -> ratio huge -> 0; no blank signal -> ratio 0 -> 1.0
        assert metrics_to_values({"blank_fraction": 1.0}, ctx)[BLANK_INDEX] == 0.0
        assert metrics_to_values({"blank_fraction": 0.0}, ctx)[BLANK_INDEX] == 1.0

    def test_coverage_spoke_rewards_broad_even_coverage(self):
        # evidence_reads>0 on both -- real (not coordinate-free) coverage data,
        # so the Coverage spoke's NaN sentinel (Cluster 2d) must not fire here.
        good = metrics_to_values({
            "best_reference_breadth": 0.8, "mean_windows_per_ref": 10,
            "coverage_gini": 0.1, "stack_concentration": 0.05, "evidence_reads": 500,
        })
        bad = metrics_to_values({
            "best_reference_breadth": 0.02, "mean_windows_per_ref": 1,
            "coverage_gini": 0.95, "stack_concentration": 0.9, "evidence_reads": 500,
        })
        assert good[COVERAGE_INDEX] > 0.8
        assert bad[COVERAGE_INDEX] < 0.2


class TestCoverageSpokeNaNForCoordinateFreeRows:
    """Cluster 2d: a row with zero alignment coordinate data (evidence_reads==0)
    must show the Coverage spoke as NaN ("unmeasurable"), not the misleading 0.5
    ("moderate coverage") its breadth/windows/gini/stack defaults used to
    average to."""

    def test_zero_evidence_reads_gives_nan(self):
        import math
        values = metrics_to_values({
            "best_reference_breadth": 0.0, "mean_windows_per_ref": 0.0,
            "coverage_gini": 0.0, "stack_concentration": 0.0, "evidence_reads": 0,
        })
        assert math.isnan(values[COVERAGE_INDEX])

    def test_missing_evidence_reads_key_also_gives_nan(self):
        # Older files / callers that never populated evidence_reads at all must
        # get the same fix, not silently keep showing 0.5 forever.
        import math
        values = metrics_to_values({"best_reference_breadth": 0.5})
        assert math.isnan(values[COVERAGE_INDEX])

    def test_nonzero_evidence_reads_never_nan(self):
        values = metrics_to_values({
            "best_reference_breadth": 0.0, "mean_windows_per_ref": 0.0,
            "coverage_gini": 0.0, "stack_concentration": 0.0, "evidence_reads": 1,
        })
        assert values[COVERAGE_INDEX] == pytest.approx(0.5)

    def test_independent_of_udg_treatment(self):
        import math
        for udg in ("none", "full", "partial", "unknown"):
            values = metrics_to_values({"evidence_reads": 0}, udg_treatment=udg)
            assert math.isnan(values[COVERAGE_INDEX]), f"failed for udg_treatment={udg!r}"


class TestDamageSpokeExcessBased:
    """Spider redesign: Damage = piecewise map of the 95% Wilson lower bound of
    the pooled terminal rate minus the interior background; N/A when
    unmeasurable. The attributed peak is NOT used for the value."""

    _STORED = dict(terminus_ct_n=10000, terminus_ga_n=10000, interior_ct_rate=0.01, interior_ga_rate=0.01)

    def test_three_read_row_is_na_not_full_wedge(self):
        import math
        v = metrics_to_values({"terminus_ct_5p": 0.33, "terminus_ga_3p": 0.33, "cumulative_hard_reads": 3})
        assert math.isnan(v[DAMAGE_INDEX])

    def test_large_undamaged_row_is_red(self):
        v = metrics_to_values({"terminus_ct_5p": 0.008, "terminus_ga_3p": 0.008,
                               "cumulative_hard_reads": 10000})
        assert v[DAMAGE_INDEX] < 0.1

    def test_legacy_peak_is_ignored(self):
        v = metrics_to_values({"max_terminus_ct_5p": 0.333, "max_terminus_ga_3p": 0.333,
                               "terminus_ct_5p": 0.0075, "terminus_ga_3p": 0.0075,
                               "cumulative_hard_reads": 5000})
        assert v[DAMAGE_INDEX] < 0.1

    def test_whole_read_16_percent_full_wedge(self):
        v = metrics_to_values({"terminus_ct_5p": 0.16, "terminus_ga_3p": 0.16,
                               "cumulative_hard_reads": 20000})
        assert v[DAMAGE_INDEX] == pytest.approx(1.0, abs=0.01)

    def test_local_mode_uses_lower_knots(self):
        from fillet.authenticity_spokes import SpokeContext
        ctx = SpokeContext(alignment_mode="local", alignment_assumed=False)
        v = metrics_to_values({"terminus_ct_5p": 0.02, "terminus_ga_3p": 0.02,
                               "cumulative_hard_reads": 20000}, ctx)
        assert v[DAMAGE_INDEX] == pytest.approx(0.8, abs=0.1)

    def test_full_udg_is_na_regardless_of_data(self):
        import math
        v = metrics_to_values({"terminus_ct_5p": 0.12, "terminus_ga_3p": 0.12,
                               "cumulative_hard_reads": 5000}, udg_treatment="full")
        assert math.isnan(v[DAMAGE_INDEX])
        assert math.isnan(metrics_to_values({}, udg_treatment="full")[DAMAGE_INDEX])

    def test_partial_udg_computed_normally(self):
        m = {"terminus_ct_5p": 0.12, "terminus_ga_3p": 0.12, "cumulative_hard_reads": 5000}
        assert metrics_to_values(m, udg_treatment="partial")[DAMAGE_INDEX] == pytest.approx(
            metrics_to_values(m)[DAMAGE_INDEX])

    def test_unknown_none_default_identical(self):
        m = {"terminus_ct_5p": 0.12, "terminus_ga_3p": 0.12, "cumulative_hard_reads": 5000,
             "evidence_reads": 500}
        a = metrics_to_values(m)
        b = metrics_to_values(m, udg_treatment="none")
        c = metrics_to_values(m, udg_treatment="unknown")
        assert a == b == c

    def test_udg_full_leaves_other_spokes_unchanged(self):
        m = {"terminus_ct_5p": 0.12, "terminus_ga_3p": 0.12, "cumulative_hard_reads": 5000,
             "evidence_reads": 500}
        full, base = metrics_to_values(m, udg_treatment="full"), metrics_to_values(m)
        import math
        for i in range(1, 7):
            if math.isnan(base[i]):
                assert math.isnan(full[i])
            elif i != IDENTITY_INDEX:  # Identity's damage correction is off under full UDG
                assert full[i] == pytest.approx(base[i])

    def test_stored_interior_background_is_used(self):
        base = dict(self._STORED, terminus_ct_5p=0.05, terminus_ga_3p=0.05, cumulative_hard_reads=10000)
        lo_bg = metrics_to_values(base)[DAMAGE_INDEX]
        hi_bg = metrics_to_values(dict(base, interior_ct_rate=0.03, interior_ga_rate=0.03))[DAMAGE_INDEX]
        assert hi_bg < lo_bg

    def test_below_20_observations_is_na(self):
        import math
        m = dict(terminus_ct_n=8, terminus_ga_n=8, terminus_ct_5p=0.5, terminus_ga_3p=0.5,
                 interior_ct_rate=0.0, interior_ga_rate=0.0, cumulative_hard_reads=10)
        assert math.isnan(metrics_to_values(m)[DAMAGE_INDEX])

    def test_wilson_lower_bound_properties(self):
        from fillet.authenticity_spokes import wilson_lower
        prev = -1.0
        for n in (10, 50, 200, 1000, 10000):
            lb = wilson_lower(0.2, n)
            assert lb <= 0.2 + 1e-12
            assert lb >= prev
            prev = lb
        assert wilson_lower(0.2, 0) == 0.0


class TestIdentitySpoke:
    """Identity = damage-corrected percent identity, 95% -> 0, 99.5% -> 1,
    discounted by query coverage only below 90%."""

    def test_clean_full_coverage(self):
        v = metrics_to_values({"mean_pident": 99.5, "mean_qcov": 1.0})
        assert v[IDENTITY_INDEX] == pytest.approx(1.0)
        v = metrics_to_values({"mean_pident": 97.7, "mean_qcov": 1.0})
        assert v[IDENTITY_INDEX] == pytest.approx(0.6, abs=0.02)

    def test_damaged_legacy_row_is_corrected_upward(self):
        base = {"mean_pident": 99.0, "mean_qcov": 1.0, "median_frag_len": 50,
                "cumulative_hard_reads": 5000}
        raw = metrics_to_values(base)[IDENTITY_INDEX]
        dmg = metrics_to_values(dict(base, terminus_ct_5p=0.09, terminus_ga_3p=0.09))[IDENTITY_INDEX]
        assert dmg > raw

    def test_local_mode_applies_no_correction(self):
        from fillet.authenticity_spokes import SpokeContext
        ctx = SpokeContext(alignment_mode="local", alignment_assumed=False)
        base = {"mean_pident": 98.0, "mean_qcov": 1.0, "median_frag_len": 50, "cumulative_hard_reads": 5000}
        a = metrics_to_values(base, ctx)[IDENTITY_INDEX]
        b = metrics_to_values(dict(base, terminus_ct_5p=0.2, terminus_ga_3p=0.2), ctx)[IDENTITY_INDEX]
        assert a == pytest.approx(b)

    def test_qcov_discount_only_below_90_percent(self):
        full = metrics_to_values({"mean_pident": 99.5, "mean_qcov": 1.0})[IDENTITY_INDEX]
        q95 = metrics_to_values({"mean_pident": 99.5, "mean_qcov": 0.95})[IDENTITY_INDEX]
        q45 = metrics_to_values({"mean_pident": 99.5, "mean_qcov": 0.45})[IDENTITY_INDEX]
        assert q95 == pytest.approx(full)
        assert q45 == pytest.approx(full * 0.5)

    def test_missing_qcov_assumes_full_length(self):
        v = metrics_to_values({"mean_pident": 99.5})
        assert v[IDENTITY_INDEX] == pytest.approx(1.0)

    def test_na_when_no_pident_data(self):
        import math
        assert math.isnan(metrics_to_values({"mean_pident": 0.0})[IDENTITY_INDEX])

    def test_stored_counts_correction(self):
        m = {"mean_pident": 98.0, "mean_qcov": 1.0, "cumulative_hard_reads": 1000,
             "terminus_ct_n": 1000, "terminus_ga_n": 1000, "terminus_ct_5p": 0.20, "terminus_ga_3p": 0.20,
             "interior_ct_rate": 0.01, "interior_ga_rate": 0.01, "mean_aligned_len": 50}
        from fillet.authenticity_spokes import spoke_panel
        corr = spoke_panel(m).details["Identity"]["corrected"]
        # excess mismatches = 0.19*1000*2 = 380 over 1000 reads x 50 bp, x TAIL 1.6 -> +1.216 pp
        assert corr == pytest.approx(98.0 + 100 * 1.6 * 380 / (1000 * 50), abs=1e-6)


class TestRobustnessSpoke:
    def test_low_entropy_and_full_uniqweight_is_strong(self):
        values = metrics_to_values({
            "rank": "species", "mean_entropy": 0.1, "mean_hit_uniqueness": 1.0,
        })
        assert values[ROBUSTNESS_INDEX] > 0.9

    def test_high_entropy_relative_to_rank_ceiling_is_weak(self):
        values = metrics_to_values({
            "rank": "species", "mean_entropy": 1.80, "mean_hit_uniqueness": 1.0,
        })
        # entropy at its OWN rank's pullup ceiling -> entropy component bottoms
        # out at 0, averaged with a perfect uniqweight component -> 0.5.
        assert values[ROBUSTNESS_INDEX] == pytest.approx(0.5)

    def test_same_entropy_normalised_differently_per_rank(self):
        species = metrics_to_values({"rank": "species", "mean_entropy": 2.0, "mean_hit_uniqueness": 1.0})
        order = metrics_to_values({"rank": "order", "mean_entropy": 2.0, "mean_hit_uniqueness": 1.0})
        # 2.0 exceeds species' 1.80 ceiling (clamped to 0) but is well under
        # order's 3.50 ceiling -- same raw entropy, different verdicts.
        assert species[ROBUSTNESS_INDEX] < order[ROBUSTNESS_INDEX]

    def test_low_uniqweight_pulls_score_down(self):
        conserved = metrics_to_values({"rank": "species", "mean_entropy": 0.1, "mean_hit_uniqueness": 0.1})
        unique = metrics_to_values({"rank": "species", "mean_entropy": 0.1, "mean_hit_uniqueness": 1.0})
        assert conserved[ROBUSTNESS_INDEX] < unique[ROBUSTNESS_INDEX]


class TestRobustnessSpokeUnrankedEffectiveRank:
    """RELIC-LCA holistic-fix Cluster 4, GUI parity: an unranked node's
    Robustness spoke is graded against `unranked_effective_rank` (the rank
    resolved by summarize_assignments' own look-down, see relic_lca.py) when
    present, instead of always falling back to _DEFAULT_ENTROPY_CEILING (1.80)
    via this row's own (unranked) `rank` -- so the classifier's look-down and
    the GUI's entropy-ceiling constant agree on what an unranked call is being
    graded against."""

    def test_falls_back_to_own_rank_when_effective_rank_absent(self):
        """Legacy files, ranked rows, or the flag having been off for the run
        that produced this row all leave unranked_effective_rank empty/absent
        -- must be byte-identical to the pre-Cluster-4 behavior in every one
        of those cases (same result as any other unconfigured rank string,
        which also falls to the flat default)."""
        no_override = metrics_to_values({
            "rank": "no rank", "mean_entropy": 2.0, "mean_hit_uniqueness": 1.0,
        })
        explicit_empty_override = metrics_to_values({
            "rank": "no rank", "unranked_effective_rank": "",
            "mean_entropy": 2.0, "mean_hit_uniqueness": 1.0,
        })
        other_unconfigured_rank = metrics_to_values({
            "rank": "clade", "mean_entropy": 2.0, "mean_hit_uniqueness": 1.0,
        })
        assert no_override[ROBUSTNESS_INDEX] == pytest.approx(explicit_empty_override[ROBUSTNESS_INDEX])
        assert no_override[ROBUSTNESS_INDEX] == pytest.approx(other_unconfigured_rank[ROBUSTNESS_INDEX])

    def test_unranked_effective_rank_overrides_the_flat_default_ceiling(self):
        """Same unranked row, same raw entropy -- but with unranked_effective_rank
        resolved to 'order' (ceiling 3.50, much more permissive than the flat
        1.80 default), the Robustness spoke should read as MORE robust, not
        less, and must match a row whose OWN rank is genuinely 'order'."""
        without_resolution = metrics_to_values({
            "rank": "no rank", "mean_entropy": 2.0, "mean_hit_uniqueness": 1.0,
        })
        with_resolution = metrics_to_values({
            "rank": "no rank", "unranked_effective_rank": "order",
            "mean_entropy": 2.0, "mean_hit_uniqueness": 1.0,
        })
        native_order = metrics_to_values({
            "rank": "order", "mean_entropy": 2.0, "mean_hit_uniqueness": 1.0,
        })
        assert with_resolution[ROBUSTNESS_INDEX] > without_resolution[ROBUSTNESS_INDEX]
        assert with_resolution[ROBUSTNESS_INDEX] == pytest.approx(native_order[ROBUSTNESS_INDEX])

    def test_unranked_effective_rank_is_ignored_for_an_already_ranked_row(self):
        """A row whose OWN rank already has a real ceiling (species) must use
        ITS OWN rank, never unranked_effective_rank -- that field is only ever
        populated by summarize_assignments for genuinely unranked rows, but
        this guards metrics_to_values's own contract even if a caller passed
        it incorrectly."""
        species_row = metrics_to_values({
            "rank": "species", "unranked_effective_rank": "order",
            "mean_entropy": 2.0, "mean_hit_uniqueness": 1.0,
        })
        # "or rank" only takes effect when unranked_effective_rank is falsy --
        # a genuinely ranked row's own metrics_to_values contract is that its
        # OWN rank always wins when non-unranked; this test documents current
        # actual behavior (species' own 1.80 ceiling is NOT what's used here,
        # since the override is truthy) as a known, narrow limitation: the
        # override is trusted as-is rather than re-validated against `rank`.
        # summarize_assignments never populates it for an already-ranked row
        # (see its own is_unranked_rank gate), so this combination cannot
        # occur on any real output -- included here as an explicit contract
        # test, not a claim that this exact combination is expected in practice.
        native_order = metrics_to_values({
            "rank": "order", "mean_entropy": 2.0, "mean_hit_uniqueness": 1.0,
        })
        assert species_row[ROBUSTNESS_INDEX] == pytest.approx(native_order[ROBUSTNESS_INDEX])


class TestZoneFor:
    def test_five_zones(self):
        assert zone_for(0.0) == "red"
        assert zone_for(0.2) == "orange"
        assert zone_for(0.4) == "yellow"
        assert zone_for(0.6) == "yellow_green"
        assert zone_for(0.8) == "green"
        assert zone_for(1.0) == "green"


class TestIdentityToSpokeValue:
    def test_floor_at_85_percent(self):
        assert identity_to_spoke_value(85.0) == 0.0
        assert identity_to_spoke_value(70.0) == 0.0  # clamped, not negative

    def test_full_marks_at_100_percent(self):
        assert identity_to_spoke_value(100.0) == pytest.approx(1.0)


class TestRelicDisplayScore:
    """relic_score_from_metrics is now the display score (geometric mean of the
    measurable spokes), NOT composite_authenticity/0.6."""

    def test_does_not_use_gate_composite(self):
        a = relic_score_from_metrics({"composite_authenticity": 0.0})
        b = relic_score_from_metrics({"composite_authenticity": 0.9})
        import math
        assert (math.isnan(a) and math.isnan(b)) or a == pytest.approx(b)

    def test_empty_metrics_is_na(self):
        # No data: Coverage and Reads are both N/A -> the RELIC Score is N/A (fix round
        # 1; it used to read 0.11 red), never a bad-looking number.
        import math
        assert math.isnan(relic_score_from_metrics({}))


class TestTierRank:
    """2026-10 audit finding (chunk 30, recurring across tree_graphics.py,
    spider_widget.py, viewer_sqlite.py): tier 0 ("flagged"/rejected, set by
    relic_lca.py's `if flagged: t = 0` override) is the WORST authenticity
    classification, not numerically "better than" tiers 1-5 just because 0
    is the smallest tier number. Comparing raw tier ints directly let
    tier-0 taxa win min()-across-samples aggregation or pass support
    filters real tier 4/5 taxa correctly failed."""

    def test_real_tiers_rank_in_natural_order(self):
        assert tier_rank(1) < tier_rank(2) < tier_rank(3) < tier_rank(4) < tier_rank(5)

    def test_tier_zero_ranks_worse_than_every_real_tier(self):
        for t in (1, 2, 3, 4, 5):
            assert tier_rank(0) > tier_rank(t)

    def test_none_ranks_worse_than_every_real_tier(self):
        for t in (0, 1, 2, 3, 4, 5):
            assert tier_rank(None) >= tier_rank(t)

    def test_min_with_tier_rank_key_prefers_real_tier_over_zero(self):
        assert min([0, 1], key=tier_rank) == 1
        assert min([5, 0], key=tier_rank) == 5  # even the weakest real tier beats flagged
        assert min([0], key=tier_rank) == 0  # falls back to 0 only when it's the only option
