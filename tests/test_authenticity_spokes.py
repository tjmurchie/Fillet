"""Tests for authenticity_spokes.py -- Qt-free 7-spoke authenticity scoring
shared by gui/spider_widget.py and damage_plots.py's authentication panel.

Spoke order: [Damage, Coverage, Posterior, Reads, Blank ctrl, Composite, Identity].

Deliberately does NOT importorskip qtpy (unlike test_spider_widget.py) --
this module must be usable without a Qt dependency at all.
"""
from __future__ import annotations

import pytest

from fillet.authenticity_spokes import (
    SPOKE_NAMES, SPOKE_SHORT, ZONE_GREEN_THR, ZONE_AMBER_THR,
    COMPOSITE_SPOKE_INDEX, metrics_to_values, zone_for,
    tac_from_spoke_values, identity_to_spoke_value,
)

READS_INDEX = 3
BLANK_INDEX = 4
IDENTITY_INDEX = 6


class TestMetricsToValues:
    def test_returns_seven_values_in_spoke_order(self):
        values = metrics_to_values({})
        assert len(values) == len(SPOKE_NAMES) == 7

    def test_empty_metrics(self):
        # blank_fraction defaults to 0 (no blank-control signal), so Blank
        # ctrl is 1.0 -- "no evidence of contamination" isn't "no evidence at
        # all" for that one spoke. Coverage lands at 0.5, not 0, because two
        # of its four sub-signals (coverage_gini, stack_concentration) are
        # ALSO 0 by default, which reads as "perfectly even"/"no stacking"
        # rather than "never computed" -- a known ambiguity (ideally gated on
        # evidence_reads > 0), not fully resolved here; Breadth/Windows being
        # genuinely 0 in this same scenario keeps the overall Coverage value
        # from misleadingly reading as strong evidence.
        values = metrics_to_values({})
        assert values == pytest.approx([0.0, 0.5, 0.0, 0.0, 1.0, 0.0, 0.0])

    def test_identity_spoke_reflects_mean_pident(self):
        values = metrics_to_values({"mean_pident": 98.0})
        assert values[IDENTITY_INDEX] == pytest.approx(identity_to_spoke_value(98.0))

    def test_identity_spoke_zero_when_no_pident_data(self):
        values = metrics_to_values({"mean_pident": 0.0})
        assert values[IDENTITY_INDEX] == 0.0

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

    def test_terminus_ct_override_takes_precedence_over_metrics_dict(self):
        values_with_override = metrics_to_values({"terminus_ct_5p": 0.0}, terminus_ct=0.225)
        assert values_with_override[0] == 1.0  # 0.225 / 0.225 == full spoke

    def test_coverage_spoke_rewards_broad_even_coverage(self):
        good = metrics_to_values({
            "best_reference_breadth": 0.8, "mean_windows_per_ref": 10,
            "coverage_gini": 0.1, "stack_concentration": 0.05,
        })
        bad = metrics_to_values({
            "best_reference_breadth": 0.02, "mean_windows_per_ref": 1,
            "coverage_gini": 0.95, "stack_concentration": 0.9,
        })
        assert good[1] > 0.8
        assert bad[1] < 0.2


class TestZoneFor:
    def test_boundaries(self):
        assert zone_for(ZONE_GREEN_THR) == "green"
        assert zone_for(ZONE_AMBER_THR) == "amber"
        assert zone_for(0.0) == "red"
        assert zone_for(1.0) == "green"


class TestIdentityToSpokeValue:
    def test_floor_at_85_percent(self):
        assert identity_to_spoke_value(85.0) == 0.0
        assert identity_to_spoke_value(70.0) == 0.0  # clamped, not negative

    def test_full_marks_at_100_percent(self):
        assert identity_to_spoke_value(100.0) == pytest.approx(1.0)

    def test_green_zone_boundary_at_95_percent(self):
        assert identity_to_spoke_value(95.0) == pytest.approx(ZONE_GREEN_THR, abs=0.01)


class TestTacFromSpokeValues:
    def test_excludes_composite_from_average(self):
        values = [1.0] * len(SPOKE_NAMES)
        values[COMPOSITE_SPOKE_INDEX] = 0.0  # would drag a naive mean down
        tac = tac_from_spoke_values(values)
        assert tac == pytest.approx(1.0)  # unaffected by Composite's low value

    def test_matches_plain_mean_when_composite_equals_other_spokes(self):
        values = [0.5] * len(SPOKE_NAMES)
        assert tac_from_spoke_values(values) == pytest.approx(0.5)

    def test_empty_list_returns_zero(self):
        assert tac_from_spoke_values([]) == 0.0
