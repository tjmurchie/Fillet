"""Tests for the expectation-aware Coverage spoke and the damage-page layout
fixes (adaptive y-limit, low-n flagging, tick de-collision, spoke width)."""
from __future__ import annotations

import math

import pytest

from fillet.authenticity_spokes import metrics_to_values

COV = 1


def _m(**kw):
    base = {
        "evidence_reads": 1000, "coverage_terms_available": True,
        "best_reference_breadth": 0.2, "windows_ratio": 0.95,
        "mean_windows_per_ref": 500.0, "coverage_gini": 0.99,
        "stack_concentration": 0.0005,
    }
    base.update(kw)
    return base


class TestCoverageSpoke:
    def test_monotone_in_breadth(self):
        vals = [metrics_to_values(_m(best_reference_breadth=b))[COV] for b in (0.005, 0.02, 0.1, 0.3, 0.6)]
        assert vals == sorted(vals) and vals[-1] > vals[0] + 0.3

    def test_saturates_at_high_breadth_and_even_spread(self):
        v = metrics_to_values(_m(best_reference_breadth=0.9, windows_ratio=1.0))[COV]
        assert 0.95 <= v <= 1.0

    def test_low_for_tiny_breadth_and_few_windows(self):
        v = metrics_to_values(_m(best_reference_breadth=0.001, mean_windows_per_ref=3.0))[COV]
        assert v < 0.4

    def test_patchy_placement_lowers_value(self):
        even = metrics_to_values(_m(windows_ratio=1.0))[COV]
        patchy = metrics_to_values(_m(windows_ratio=0.6))[COV]
        assert patchy < even - 0.1

    def test_range_is_0_1(self):
        for b in (0, 1e-6, 0.5, 1.0, 5.0):
            for w in (0.01, 1.0, 9.0):
                v = metrics_to_values(_m(best_reference_breadth=b, windows_ratio=w))[COV]
                assert 0.0 <= v <= 1.0

    def test_no_longer_pinned_near_half_for_real_hits(self):
        good = metrics_to_values(_m(best_reference_breadth=0.18))[COV]
        assert good > 0.7  # legacy formula gave ~0.55

    def test_string_flag_from_tsv_row_is_honoured(self):
        v = metrics_to_values(_m(coverage_terms_available="True", windows_ratio="0.95"))[COV]
        assert v > 0.7

    def test_legacy_rows_without_scale_free_terms_keep_old_formula(self):
        m = {"evidence_reads": 100, "best_reference_breadth": 0.8, "mean_windows_per_ref": 8.0,
             "coverage_gini": 0.1, "stack_concentration": 0.05}
        expected = (0.8 + math.log1p(8.0) / math.log1p(10.0) + 0.9 + 0.95) / 4.0
        assert metrics_to_values(m)[COV] == pytest.approx(expected)

    def test_zero_evidence_still_nan(self):
        assert math.isnan(metrics_to_values(_m(evidence_reads=0))[COV])


class TestDamageLayoutHelpers:
    def test_ylim_fixed_when_data_below_ceiling(self):
        from fillet.damage_plots import _damage_ylim
        assert _damage_ylim([0.1, 0.05], [0.2], 0.3) == 0.3

    def test_ylim_extends_for_high_curve(self):
        from fillet.damage_plots import _damage_ylim
        y = _damage_ylim([0.1], [0.35, 0.1], 0.3)
        assert y > 0.35 and y == pytest.approx(0.4)

    def test_low_n_uses_terminal_value_not_interior_spike(self):
        from fillet.damage_plots import _damage_peak
        vals = [0.1, 0.12, 0.35, 0.05]
        assert _damage_peak(vals, 20) == 0.1
        assert _damage_peak(vals, 5000) == 0.35

    def test_page_extends_ylim_flags_low_n_and_drops_edge_tick(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.damage_plots import render_damage_fld_page
        from fillet.relic_lca import TaxonSummary
        s = TaxonSummary(taxid="9", name="X y", rank="species", sample_id="s",
                         direct_hard_reads=40, cumulative_hard_reads=40, authenticity_tier=1)
        ct = [0.2 - 0.005 * i for i in range(25)]
        ga = [0.35 - 0.01 * i for i in range(25)]
        data = {"ct_5p": ct, "ga_3p": ga, "lengths": [40, 50, 60]}
        fig = render_damage_fld_page([(s, data)], "t")
        ax_ct, ax_ga = fig.axes[0], fig.axes[1]
        assert ax_ga.get_ylim()[1] >= 0.35 and ax_ct.get_ylim()[1] == ax_ga.get_ylim()[1]
        assert "noisy" in "".join(t.get_text() for t in ax_ct.texts)
        assert 25 not in list(ax_ct.get_xticks()) and 25 not in list(ax_ga.get_xticks())
        # spoke column is wide enough for the outside category labels
        assert fig.axes[4].get_position().width > 0.05
        plt.close(fig)

    def test_assembly_note_drops_duplicate_reference(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from fillet.damage_plots import _render_coverage_panel
        fig, ax = plt.subplots()
        cov = {"depth": [1, 2, 3], "slen": 300, "accession": "ACC1", "breadth_pct": 100.0}
        _render_coverage_panel(ax, cov, assembly_note="Coverage class A assembly candidate — recommended reference: ACC1")
        title = ax.get_title(loc="left")
        assert "Coverage class A assembly candidate" in title and title.count("ACC1") == 1
        plt.close(fig)
