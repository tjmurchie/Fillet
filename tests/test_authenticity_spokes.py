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
    identity_to_spoke_value, relic_score_from_metrics,
)

DAMAGE_INDEX = 0
COVERAGE_INDEX = 1
POST_INDEX = 2
READS_INDEX = 3
BLANK_INDEX = 4
ROBUSTNESS_INDEX = 5
IDENTITY_INDEX = 6


class TestMetricsToValues:
    def test_returns_seven_values_in_spoke_order(self):
        values = metrics_to_values({})
        assert len(values) == len(SPOKE_NAMES) == 7

    def test_empty_metrics(self):
        # blank_fraction defaults to 0 (no blank-control signal), so Blank
        # ctrl is 1.0. Coverage lands at 0.5 (see coverage-specific test
        # module docstring for why). Robustness lands at 1.0 -- both its
        # sub-signals default to values that read as "perfect" when genuinely
        # absent (mean_entropy=0, mean_hit_uniqueness's real default of 1.0)
        # rather than "unknown"; a documented limitation, not resolved here.
        values = metrics_to_values({})
        assert values == pytest.approx([0.0, 0.5, 0.0, 0.0, 1.0, 1.0, 0.0])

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
        good = metrics_to_values({
            "best_reference_breadth": 0.8, "mean_windows_per_ref": 10,
            "coverage_gini": 0.1, "stack_concentration": 0.05,
        })
        bad = metrics_to_values({
            "best_reference_breadth": 0.02, "mean_windows_per_ref": 1,
            "coverage_gini": 0.95, "stack_concentration": 0.9,
        })
        assert good[COVERAGE_INDEX] > 0.8
        assert bad[COVERAGE_INDEX] < 0.2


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
        assert metrics_to_values({"terminus_ct_5p": 0.05, "terminus_ga_3p": 0.05}) == \
            pytest.approx([0.5, 0.5, 0.0, 0.0, 1.0, 1.0, 0.0])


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
