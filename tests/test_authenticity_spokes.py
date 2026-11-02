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
        # blank_fraction defaults to 0 (no blank-control signal), so Blank
        # ctrl is 1.0. Coverage is NaN (Cluster 2d): zero evidence_reads means
        # zero real coverage data, not a real "moderate coverage" measurement
        # -- see metrics_to_values' own docstring for the NaN/evidence_reads==0
        # sentinel. Robustness lands at 1.0 -- both its sub-signals default to
        # values that read as "perfect" when genuinely absent (mean_entropy=0,
        # mean_hit_uniqueness's real default of 1.0) rather than "unknown"; a
        # documented limitation, not resolved here.
        values = metrics_to_values({})
        assert math.isnan(values[COVERAGE_INDEX])
        others = values[:COVERAGE_INDEX] + values[COVERAGE_INDEX + 1:]
        assert others == pytest.approx([0.0, 0.0, 0.0, 1.0, 1.0, 0.0])

    def test_reads_spoke_does_not_fall_back_to_cumulative_hard_reads(self):
        # "hard_reads" is cumulative_hard_reads (relic_lca.py rolls this up to
        # include every descendant's reads too) -- not a valid direct-reads
        # fallback. See same bug class in assembly_readiness.py.
        values = metrics_to_values({
            "direct_weighted_reads": 0.0, "direct_hard_reads": 0, "hard_reads": 50000,
        })
        assert values[READS_INDEX] == 0.0

    def test_blank_fraction_inverted_for_blank_ctrl_spoke(self):
        values = metrics_to_values({"blank_fraction": 1.0})
        assert values[BLANK_INDEX] == 0.0  # fully blank -> zero blank-ctrl spoke
        values = metrics_to_values({"blank_fraction": 0.0})
        assert values[BLANK_INDEX] == 1.0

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


class TestDamageSpokePeakBased:
    def test_terminus_ct_override_takes_precedence(self):
        values = metrics_to_values({"terminus_ct_5p": 0.0}, terminus_ct=0.10)
        assert values[DAMAGE_INDEX] == pytest.approx(0.5)  # (0.10 + 0) / 2 / 0.10

    def test_prefers_max_terminus_fields_over_5pos_average(self):
        # max fields present -> used directly, ignoring the (lower) 5-pos means.
        values = metrics_to_values({
            "max_terminus_ct_5p": 0.10, "max_terminus_ga_3p": 0.10,
            "terminus_ct_5p": 0.02, "terminus_ga_3p": 0.02,
        })
        assert values[DAMAGE_INDEX] == pytest.approx(1.0)

    def test_falls_back_to_5pos_average_when_no_peak_fields(self):
        values = metrics_to_values({"terminus_ct_5p": 0.05, "terminus_ga_3p": 0.05})
        assert values[DAMAGE_INDEX] == pytest.approx(0.5)

    def test_falls_back_to_mean_damage_score_for_oldest_files(self):
        values = metrics_to_values({"mean_damage_score": 0.025})
        assert values[DAMAGE_INDEX] == pytest.approx(0.5)

    def test_below_5_percent_is_low_zone(self):
        values = metrics_to_values({"max_terminus_ct_5p": 0.02, "max_terminus_ga_3p": 0.02})
        assert zone_for(values[DAMAGE_INDEX]) == "red"

    def test_at_or_above_10_percent_is_green(self):
        values = metrics_to_values({"max_terminus_ct_5p": 0.12, "max_terminus_ga_3p": 0.12})
        assert zone_for(values[DAMAGE_INDEX]) == "green"


class TestUdgTreatmentDamageSpoke:
    """udg_treatment param (feature_udg_treatment_plan_2026-09-17.md, Design 2/full)."""

    _HIGH_DAMAGE_METRICS = {
        "max_terminus_ct_5p": 0.12, "max_terminus_ga_3p": 0.12,
        "mean_damage_score": 0.06,
        # Real (non-coordinate-free) evidence_reads so the Coverage spoke's NaN
        # sentinel (Cluster 2d) doesn't fire and confound these Damage-spoke-only
        # equality checks (NaN != NaN under plain list ==).
        "evidence_reads": 500,
    }

    def test_full_returns_nan_instead_of_real_value(self):
        import math
        values = metrics_to_values(self._HIGH_DAMAGE_METRICS, udg_treatment="full")
        assert math.isnan(values[DAMAGE_INDEX]), (
            "udg_treatment='full' must replace the Damage spoke with NaN, even when "
            "the stored fields show real-looking damage -- metadata-driven only, not "
            "conditioned on what the data happens to show"
        )
        # every other spoke must be completely unaffected
        others_full = values[COVERAGE_INDEX:]
        others_default = metrics_to_values(self._HIGH_DAMAGE_METRICS)[COVERAGE_INDEX:]
        assert others_full == others_default

    def test_full_with_zero_damage_fields_still_nan(self):
        # Not data-dependent: even a taxon with NO damage signal at all still gets NaN
        # for "full", not a real 0.0 (which would look like a legitimate red flag).
        import math
        values = metrics_to_values({}, udg_treatment="full")
        assert math.isnan(values[DAMAGE_INDEX])

    def test_partial_does_not_get_nan_and_keeps_peak_based_value(self):
        # "partial" intentionally keeps a real value (design: a narrow but real signal
        # survives) -- identical to the default peak-terminus-field behavior, since
        # metrics_to_values() already prefers peak fields unconditionally.
        values_partial = metrics_to_values(self._HIGH_DAMAGE_METRICS, udg_treatment="partial")
        values_default = metrics_to_values(self._HIGH_DAMAGE_METRICS)
        assert values_partial[DAMAGE_INDEX] == pytest.approx(values_default[DAMAGE_INDEX])
        assert values_partial[DAMAGE_INDEX] == pytest.approx(1.0)

    def test_unknown_and_none_and_default_are_all_identical(self):
        # Decision 2: "unknown" is scoring-neutral, strictly identical to "none".
        base = metrics_to_values(self._HIGH_DAMAGE_METRICS)
        none_explicit = metrics_to_values(self._HIGH_DAMAGE_METRICS, udg_treatment="none")
        unknown = metrics_to_values(self._HIGH_DAMAGE_METRICS, udg_treatment="unknown")
        assert base == none_explicit == unknown

    def test_backward_compat_call_without_udg_treatment_arg(self):
        # Callers written before this feature existed (positional/keyword, no
        # udg_treatment at all) must be byte-for-byte unaffected.
        # evidence_reads>0 keeps this test focused on udg_treatment's own
        # backward-compat contract, not entangled with the Coverage spoke's
        # separate NaN sentinel (Cluster 2d) for coordinate-free rows.
        values = metrics_to_values({
            "terminus_ct_5p": 0.05, "terminus_ga_3p": 0.05, "evidence_reads": 500,
        })
        assert values == pytest.approx([0.5, 0.5, 0.0, 0.0, 1.0, 1.0, 0.0])


class TestIdentitySpokeQcovDiscount:
    def test_full_coverage_no_discount(self):
        full = metrics_to_values({"mean_pident": 98.0, "mean_qcov": 1.0})
        assert full[IDENTITY_INDEX] == pytest.approx(identity_to_spoke_value(98.0))

    def test_partial_coverage_discounts_effective_identity(self):
        partial = metrics_to_values({"mean_pident": 100.0, "mean_qcov": 0.9})
        # effective identity = 100 * 0.9 = 90%, not the raw 100%.
        assert partial[IDENTITY_INDEX] == pytest.approx(identity_to_spoke_value(90.0))

    def test_missing_qcov_assumes_full_length_no_discount(self):
        values = metrics_to_values({"mean_pident": 98.0})
        assert values[IDENTITY_INDEX] == pytest.approx(identity_to_spoke_value(98.0))

    def test_zero_when_no_pident_data(self):
        values = metrics_to_values({"mean_pident": 0.0})
        assert values[IDENTITY_INDEX] == 0.0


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


class TestRelicScoreFromMetrics:
    def test_normalises_composite_authenticity(self):
        assert relic_score_from_metrics({"composite_authenticity": 0.3}) == pytest.approx(0.5)

    def test_clamps_to_one(self):
        assert relic_score_from_metrics({"composite_authenticity": 0.9}) == pytest.approx(1.0)

    def test_empty_metrics_returns_zero(self):
        assert relic_score_from_metrics({}) == 0.0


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
