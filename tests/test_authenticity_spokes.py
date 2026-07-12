"""Tests for authenticity_spokes.py -- Qt-free 8-spoke authenticity scoring
shared by gui/spider_widget.py and damage_plots.py's authentication panel.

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


class TestMetricsToValues:
    def test_returns_eight_values_in_spoke_order(self):
        values = metrics_to_values({})
        assert len(values) == len(SPOKE_NAMES) == 8

    def test_empty_metrics_all_zero_except_blank_ctrl(self):
        # blank_fraction defaults to 0 (no blank-control signal), so the
        # Blank ctrl spoke (index 5) is 1.0 -- "no evidence of contamination"
        # is a different thing from "no evidence at all" for that one spoke.
        values = metrics_to_values({})
        for i, v in enumerate(values):
            assert v == (1.0 if i == 5 else 0.0)

    def test_identity_spoke_reflects_mean_pident(self):
        values = metrics_to_values({"mean_pident": 98.0})
        assert values[7] == pytest.approx(identity_to_spoke_value(98.0))

    def test_identity_spoke_zero_when_no_pident_data(self):
        values = metrics_to_values({"mean_pident": 0.0})
        assert values[7] == 0.0

    def test_reads_spoke_does_not_fall_back_to_cumulative_hard_reads(self):
        # "hard_reads" is cumulative_hard_reads (relic_lca.py rolls this up to
        # include every descendant's reads too) -- not a valid direct-reads
        # fallback. See same bug class in assembly_readiness.py.
        values = metrics_to_values({
            "direct_weighted_reads": 0.0, "direct_hard_reads": 0, "hard_reads": 50000,
        })
        assert values[4] == 0.0  # Reads spoke index

    def test_blank_fraction_inverted_for_blank_ctrl_spoke(self):
        values = metrics_to_values({"blank_fraction": 1.0})
        assert values[5] == 0.0  # fully blank -> zero blank-ctrl spoke
        values = metrics_to_values({"blank_fraction": 0.0})
        assert values[5] == 1.0

    def test_terminus_ct_override_takes_precedence_over_metrics_dict(self):
        values_with_override = metrics_to_values({"terminus_ct_5p": 0.0}, terminus_ct=0.225)
        assert values_with_override[0] == 1.0  # 0.225 / 0.225 == full spoke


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
