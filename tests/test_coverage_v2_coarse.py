"""Coverage spoke v2: coarse (~200-bin) breadth / evenness / max-gap terms."""
from __future__ import annotations


from fillet.authenticity_spokes import metrics_to_values
from fillet.coarse_coverage import coarse_profile, coarse_stats_from_intervals as _coarse_stats

COV = 1


def _m(**kw):
    base = {
        "evidence_reads": 1000, "coverage_terms_available": True,
        "best_reference_breadth": 0.1, "windows_ratio": 0.95,
        "mean_windows_per_ref": 500.0, "coverage_gini": 0.99,
        "stack_concentration": 0.0005,
        "coarse_terms_available": True, "coarse_breadth_200": 1.0,
        "coarse_expected_200": 1.0, "coarse_max_gap_200": 0.0, "coarse_n_reads": 1000,
    }
    base.update(kw)
    return base


def v(**kw):
    return metrics_to_values(_m(**kw))[COV]


def test_ordering_even_beats_dropouts_beats_big_gaps():
    even = v()
    dropouts = v(coarse_breadth_200=0.99, coarse_max_gap_200=0.01)
    gappy = v(coarse_breadth_200=0.55, coarse_max_gap_200=0.2, coarse_n_reads=150)
    assert even >= dropouts > gappy + 0.3
    assert even > 0.9 and gappy < 0.6


def test_monotone_in_coarse_breadth():
    vals = [v(coarse_breadth_200=b, coarse_max_gap_200=0.0) for b in (0.2, 0.4, 0.6, 0.8, 1.0)]
    assert vals == sorted(vals) and vals[-1] > vals[0] + 0.4


def test_max_gap_penalised():
    assert v(coarse_max_gap_200=0.3) < v(coarse_max_gap_200=0.0) - 0.1


def test_few_reads_not_punished_for_low_base_breadth_if_coarse_even():
    # 100 reads on a huge genome: base breadth tiny, but 100/100 expected bins hit.
    hi = v(best_reference_breadth=0.002, coarse_breadth_200=0.39, coarse_expected_200=0.39,
           coarse_max_gap_200=0.02, coarse_n_reads=100)
    assert hi > 0.75


def test_very_few_reads_fall_back_toward_base_formula():
    few = v(coarse_breadth_200=0.01, coarse_expected_200=0.01, coarse_max_gap_200=0.5,
            coarse_n_reads=2, best_reference_breadth=0.0005, mean_windows_per_ref=2.0)
    base = v(coarse_terms_available=False, coarse_breadth_200=0.01, coarse_expected_200=0.01,
             coarse_max_gap_200=0.5, coarse_n_reads=2, best_reference_breadth=0.0005,
             mean_windows_per_ref=2.0)
    assert few < 0.5 and abs(few - base) < 0.15


def test_range_and_stack_gate():
    for b in (0.0, 0.3, 1.0):
        for g in (0.0, 0.5, 1.0):
            assert 0.0 <= v(coarse_breadth_200=b, coarse_max_gap_200=g) <= 1.0
    assert v(stack_concentration=0.9) < 0.2


def test_legacy_rows_fall_back_to_base_level_formula():
    m = _m()
    for k in list(m):
        if k.startswith("coarse_"):
            del m[k]
    assert metrics_to_values(m)[COV] == metrics_to_values(_m(coarse_terms_available=False))[COV]


def test_string_flags_from_tsv():
    assert v(coarse_terms_available="True", coarse_breadth_200="1.0") > 0.9


def test_nan_when_no_evidence_unchanged():
    import math
    assert math.isnan(v(evidence_reads=0))


def test_coarse_stats_matches_panel_binning():
    ivs = {"A": [(0, 99, 20000)] * 3 + [(10000, 10100, 20000)] * 2}
    ok, br, exp, gap, n = _coarse_stats(ivs)
    assert ok and n == 5
    assert abs(br - 3 / 200) < 1e-9  # bins 0, 100, 101
    assert abs(gap - 99 / 200) < 1e-9  # bins 1..99 empty
    assert exp > 0


def test_coarse_stats_unavailable_without_slen_or_tiny_ref():
    assert _coarse_stats({"A": [(1, 50, None)]})[0] is False
    assert _coarse_stats({"A": [(1, 5, 8)]})[0] is False
    assert _coarse_stats({})[0] is False


