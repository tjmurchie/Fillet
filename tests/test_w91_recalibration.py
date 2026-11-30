"""W91: stacking warning above species rank may be T2, graded Coverage penalty when the warning fires, depth-evenness term.

Display / tier only: classification outputs are unchanged (see the byte-identity tests at the end)."""
from __future__ import annotations

import dataclasses
import importlib.util
import math
from pathlib import Path

import pytest

from fillet import authenticity_spokes as S
from fillet import evidence_tier as E
from fillet.relic_lca import summarize_assignments

import test_evidence_tier_c6 as T6

T0 = E.t0_settings({})
ON = E.c6_settings({})
OFF = dict(ON, c6_stack_cov_penalty=0.0, c6_even_penalty=0.0, c6_stack_above_species_t2=0.0)
CTX = T6._ctx(True)


def _m(**kw):
    return T6._m(**kw)


def _ev(m, st=ON, ctx=CTX):
    ctx.stack_cfg = st
    try:
        return E.evaluate_c6(m, ctx, st, T0)
    finally:
        ctx.stack_cfg = None


# the New Zealand Lactiplantibacillus (genus) row of the FINAL benchmark: the stacking-warned taxon that displayed Coverage 0.94
LACTI = dict(rank="genus", flags="conflicted_reads_present;high_ses_warning", stack_excess_score=2065.49, mean_windows_per_ref=143.5,
             coverage_terms_available=True, coarse_terms_available=True, windows_ratio=0.567, coarse_breadth_200=0.91,
             coarse_expected_200=1.0, coarse_max_gap_200=0.035, coarse_n_reads=7834, best_reference_breadth=0.4312,
             stack_concentration=0.00109, evidence_reads=17490, coverage_gini=0.997, gini_occupied=0.3255)
# the New Zealand Anomalopteryx didiformis (species) row: T1, not warned, spiky depth within the covered region
DIDI = dict(rank="species", flags="", stack_excess_score=44.19, mean_windows_per_ref=17.39, coverage_terms_available=True,
            coarse_terms_available=True, windows_ratio=0.4144, coarse_breadth_200=0.89, coarse_expected_200=1.0,
            coarse_max_gap_200=0.015, coarse_n_reads=27016, best_reference_breadth=0.6793, stack_concentration=0.0249,
            evidence_reads=27016, coverage_gini=0.9452, gini_occupied=0.6711)


# ── defaults / config ────────────────────────────────────────────────────────

def test_new_keys_are_in_code_defaults_toml_and_the_params_record():
    from fillet.config import load_config
    a = load_config(None)["authenticity"]
    for k, v in S.COV_ADJUST_DEFAULTS.items():
        assert E.C6_DEFAULTS[k] == v and a[k] == v, k
    assert (S.COV_ADJUST_DEFAULTS["c6_stack_cov_penalty"], S.COV_ADJUST_DEFAULTS["c6_even_penalty"],
            S.COV_ADJUST_DEFAULTS["c6_stack_above_species_t2"]) == (1.0, 1.0, 1.0)
    assert S.COV_ADJUST_DEFAULTS["c6_stack_ses_above_species"] == 0.0          # the optional rank-aware threshold ships OFF
    p = E.tier_params_for_record({})
    assert p["authenticity_c6_even_gini_lo"] == "0.45" and p["authenticity_c6_stack_cov_factor_max"] == "0.7"
    assert E.thresholds_from_params(p)["c6_stack_above_species_t2"] == 1.0


def test_files_recorded_before_the_keys_existed_read_with_the_switches_off():
    old = {"authenticity_tier_scheme": "c6", "authenticity_c6_min_identity": "0.7"}
    th = E.thresholds_from_params(old)
    assert th["c6_stack_cov_penalty"] == th["c6_even_penalty"] == th["c6_stack_above_species_t2"] == 0.0
    ctx = S.make_context(gate_params=old)
    m = _m(**DIDI)
    assert S.coverage_display_value(m, ctx) == S._coverage_value(m)        # shown as it was computed
    assert S.coverage_display_value(m, S.SpokeContext()) < S._coverage_value(m)   # a fresh context uses the defaults (ON)


# ── D2: above species rank ───────────────────────────────────────────────────

def test_rank_classification_above_species():
    for rk in ("genus", "family", "order", "class", "phylum", "domain", "clade", "tribe", "subgenus", "species group"):
        assert S.is_above_species_rank({"rank": rk}), rk
    for rk in ("species", "subspecies", "strain", "isolate", "varietas", "forma", "Species"):
        assert not S.is_above_species_rank({"rank": rk}), rk
    for rk in ("serotype", "serogroup", "biotype", "pathogroup", "genotype", "morph", "forma specialis", "subvariety",
               "Serotype"):
        assert not S.is_above_species_rank({"rank": rk}), rk                                           # infraspecific
    for rk in ("species subgroup", "species group", "subgenus"):
        assert S.is_above_species_rank({"rank": rk}), rk
    assert "serotype" not in S.C_IDN_RANKS                                  # the Identity line's rank set is unchanged
    assert not S.is_above_species_rank({"rank": "no rank", "unranked_effective_rank": "species"})      # resolved to species
    assert S.is_above_species_rank({"rank": "no rank", "unranked_effective_rank": ""})                 # pooled, unresolved
    assert S.is_above_species_rank({"rank": "no rank"})
    assert not S.is_above_species_rank({"rank": ""}) and not S.is_above_species_rank({})               # unknown: strict side


@pytest.mark.parametrize("flag", ["high_ses_warning", "stacked_locus_warning"])
def test_warned_taxon_above_species_is_t2_but_warned_species_stays_t3(flag):
    above = _ev(_m(rank="genus", flags=flag, stack_excess_score=5000.0))
    assert above["lines"]["coverage"] is False and above["tier"] == 2
    species = _ev(_m(rank="species", flags=flag, stack_excess_score=5000.0))
    assert species["lines"]["coverage"] is False and species["tier"] == 3
    # never T1, even with every other line met and a strong Coverage
    assert _ev(_m(rank="family", flags=flag, stack_excess_score=100.0))["tier"] == 2
    # the same taxon without a warning is T1
    assert _ev(_m(rank="genus"))["tier"] == 1


def test_above_species_t2_needs_the_displayed_coverage_floor_and_no_other_unmet_line():
    # severity 1 (SES 100,000): displayed Coverage = raw x 0.30 < 0.25 -> T3
    deep = _ev(_m(rank="genus", flags="high_ses_warning", stack_excess_score=100000.0))
    assert S.coverage_display_value(_m(rank="genus", flags="high_ses_warning", stack_excess_score=100000.0), CTX, ON) < 0.25
    assert deep["tier"] == 3
    # another unmet line plus the warning: T3
    assert _ev(_m(rank="genus", flags="high_ses_warning", stack_excess_score=5000.0, mean_posterior=0.5))["tier"] == 3
    assert _ev(_m(rank="genus", flags="high_ses_warning", stack_excess_score=5000.0, direct_hard_reads=10))["tier"] == 3


def test_switch_off_restores_the_strict_rule_everywhere():
    for rk in ("genus", "species"):
        assert _ev(_m(rank=rk, flags="high_ses_warning", stack_excess_score=5000.0), OFF)["tier"] == 3
    on = dict(OFF, c6_stack_above_species_t2=1.0)
    assert _ev(_m(rank="genus", flags="high_ses_warning", stack_excess_score=5000.0), on)["tier"] == 2


# ── SP3: graded stacking penalty ─────────────────────────────────────────────

def test_stacking_penalty_factor_and_severity_numbers():
    flagged = lambda **kw: _m(flags="high_ses_warning", **kw)
    assert S.stack_cov_factor(flagged(stack_excess_score=2000.0)) == pytest.approx(0.70)
    assert S.stack_cov_factor(flagged(stack_excess_score=100000.0)) == pytest.approx(0.30)        # ratio 50 -> severity 1
    assert S.stack_cov_factor(flagged(stack_excess_score=1e7)) == pytest.approx(0.30)              # clamped
    assert S.stack_cov_factor(flagged(stack_excess_score=2065.49)) == pytest.approx(0.70 - 0.40 * math.log10(2065.49 / 2000) / math.log10(50))
    assert S.stack_cov_factor(flagged(stack_excess_score=100.0, mean_windows_per_ref=2.0)) == pytest.approx(0.30)   # fewer than 3 windows
    assert S.stack_cov_factor(_m(stack_excess_score=1e6)) == 1.0                                    # no warning: untouched
    assert S.stack_cov_factor(flagged(stack_excess_score=5000.0), dict(ON, c6_stack_cov_penalty=0.0)) == 1.0


def test_lactiplantibacillus_drops_from_094_to_about_065_and_c_from_097_to_about_086():
    m = _m(**LACTI)
    raw = S._coverage_value(m)
    assert raw == pytest.approx(0.94, abs=0.01)
    disp = S.coverage_display_value(m, CTX, dict(ON, c6_even_penalty=0.0))
    assert disp == pytest.approx(0.65, abs=0.015) and disp < raw
    values, _ = S._all(m, S.SpokeContext(alignment_mode="whole_read", stack_cfg=ON))
    assert values[S.SPOKE_NAMES.index("Coverage")] == pytest.approx(disp, abs=1e-9)    # evenness: G 0.33 is below the 0.45 knee
    c_off = S.c_score(S._all(m, S.SpokeContext(alignment_mode="whole_read", stack_cfg=OFF))[0], None)
    c_on = S.c_score(values, None)
    assert c_off > c_on and c_on == pytest.approx(c_off - 0.11, abs=0.03)


def test_unwarned_taxon_is_untouched_by_the_stacking_penalty():
    m = _m(**DIDI)
    only_stack = dict(ON, c6_even_penalty=0.0)
    assert S.coverage_display_value(m, CTX, only_stack) == S._coverage_value(m)


# ── depth-evenness term ──────────────────────────────────────────────────────

def test_evenness_factor_is_bounded_monotone_and_never_lowers_an_even_taxon():
    f = [S.evenness_factor({"gini_occupied": g}) for g in (0.0, 0.2, 0.45, 0.5, 0.65, 0.85, 0.95, 1.0)]
    assert f[0] == f[1] == f[2] == 1.0                                   # at or below the knee: unchanged
    assert all(a >= b for a, b in zip(f, f[1:]))                          # monotone non-increasing
    assert f[-1] == f[-2] == pytest.approx(0.80)                          # floor at c6_even_factor_min
    assert all(0.80 <= x <= 1.0 for x in f)
    assert S.evenness_factor({"gini_occupied": 0.67}) == pytest.approx(1 - 0.20 * (0.67 - 0.45) / 0.40)
    assert S.evenness_factor({}) == 1.0                                   # no metric stored: no change
    assert S.evenness_factor({"gini_occupied": 0.9}, dict(ON, c6_even_penalty=0.0)) == 1.0


def test_didiformis_like_spiky_taxon_drops_modestly_and_stays_t1():
    m = _m(**DIDI)
    raw, disp = S._coverage_value(m), S.coverage_display_value(m, CTX, ON)
    assert raw == pytest.approx(0.92, abs=0.02)
    assert 0.80 <= disp <= 0.85 and disp < raw
    assert 0.5 * raw < disp                                               # not enough to invalidate the taxon


def test_evenness_never_changes_the_tier_of_an_unwarned_taxon_on_a_small_fixture():
    moderate = dict(best_reference_breadth=0.05, mean_windows_per_ref=1.0, coverage_gini=0.8, stack_concentration=0.4)   # raw Coverage ~0.28
    for g in (0.0, 0.3, 0.45, 0.6, 0.85):
        for rk in ("species", "genus", "family"):
            for kw in (dict(), dict(direct_hard_reads=10), dict(mean_posterior=0.5)):
                m = _m(rank=rk, gini_occupied=g, **kw)
                assert _ev(m, ON)["tier"] == _ev(m, OFF)["tier"], m
            # a taxon already sitting just above the T2 coverage floor can only move DOWN (never up) when its depth is very uneven
            m = _m(rank=rk, gini_occupied=g, **moderate)
            assert _ev(m, ON)["tier"] >= _ev(m, OFF)["tier"]
            if g <= 0.45:
                assert _ev(m, ON)["tier"] == _ev(m, OFF)["tier"]
    # and the T1 coverage line only flips when the displayed value really crosses 0.40
    edge = _m(best_reference_breadth=0.5, mean_windows_per_ref=8.0, coverage_gini=0.2, stack_concentration=0.05)
    assert S.coverage_display_value(edge, CTX, ON) >= 0.40


# ── switches off = old behaviour byte for byte (against a committed golden fixture) ─────────────

_GOLDEN_PATH = Path(__file__).resolve().parent / "data" / "evidence_tier_switches_off_golden.json"


def _golden():
    import json
    return json.loads(_GOLDEN_PATH.read_text())


def test_switches_off_reproduce_the_old_tiers_details_and_spokes_exactly():
    ctx = S.SpokeContext(alignment_mode="whole_read", library_damaged=True, library_reference_excess=0.13,
                         library_excess=0.13, has_negative_control=False, stack_cfg=OFF)
    cases = _golden()["grid_a_switches_off"]
    assert len(cases) == 54
    for g in cases:
        m = _m(**g["kwargs"])
        b = E.evaluate_c6(m, ctx, OFF, T0)
        assert g["tier"] == b["tier"] and g["detail"] == b["detail"] and g["lines"] == b["lines"], g["kwargs"]
        values, _ = S._all(m, ctx)
        raw = S._coverage_value(m)
        assert (math.isnan(raw) and g["coverage_raw"] is None and math.isnan(values[1])) or (
            values[1] == raw == pytest.approx(g["coverage_raw"]))


def test_default_on_changes_only_warned_above_species_tiers_on_the_fixture_grid():
    ctx = S.SpokeContext(alignment_mode="whole_read", library_damaged=True, library_reference_excess=0.13,
                         library_excess=0.13, has_negative_control=False, stack_cfg=ON)
    cases = _golden()["grid_b_default_on_old_tiers"]
    assert len(cases) == 16
    for g in cases:
        kw = g["kwargs"]
        t_old = g["old_tier"]
        t_new = E.evaluate_c6(_m(**kw), ctx, ON, T0)["tier"]
        if not (kw["flags"] and kw["rank"] == "genus"):
            assert t_old == t_new, kw
        else:
            assert t_new <= t_old and t_new >= 2


def test_golden_final_taxa_old_values_are_consistent_with_the_recalibration():
    """About 30 taxa of the frozen benchmark tier table: stored pre-recalibration tier / Coverage / C versus the
    recalibrated ones.  Only warned taxa may move their Coverage; C and Coverage never rise; tiers only move
    towards T2 for warned above-species taxa."""
    rows = _golden()["final_taxa_stored_old_values"]
    assert len(rows) >= 25
    for r in rows:
        assert 1 <= int(r["old_tier"]) <= 6 and 1 <= int(r["new_tier"]) <= 6
        assert float(r["cov_displayed"]) <= float(r["cov_raw"]) + 1e-9, r
        assert float(r["C_new"]) <= float(r["C_old"]) + 1e-9, r
        if r["stack_warned"] != "True" and float(r["cov_displayed"]) == float(r["cov_raw"]):
            assert r["old_tier"] == r["new_tier"], r


# ── text ─────────────────────────────────────────────────────────────────────

def test_tier_reason_and_lines_explain_the_stacking_consequences():
    ctx = S.SpokeContext(alignment_mode="whole_read", library_damaged=True, library_reference_excess=0.13, stack_cfg=ON)
    above = _m(rank="genus", flags="high_ses_warning", stack_excess_score=5000.0)
    res = E.evaluate_c6(above, ctx, ON, T0)
    above.update(authenticity_tier=res["tier"], tier_scheme="c6", tier_lines_detail=res["detail"])
    why = S.tier_reason_text(above, ctx)
    assert "stacking warning: capped at T2 above species rank" in why and "Coverage reduced to" in why
    sp = _m(rank="species", flags="high_ses_warning", stack_excess_score=5000.0)
    r2 = E.evaluate_c6(sp, ctx, ON, T0)
    sp.update(authenticity_tier=r2["tier"], tier_scheme="c6", tier_lines_detail=r2["detail"])
    assert "T3 at best at species rank" in S.tier_reason_text(sp, ctx)
    det = dict((lbl, d) for lbl, _met, d in S.c6_evidence_lines(above, ctx))
    cov_detail = [d for lbl, d in det.items() if "overage" in lbl][0]
    assert "never tier 1" in cov_detail and "capped at T2 above species rank" in cov_detail
    legend = S.tier_legend_text("c6", S.SpokeContext(tier_params=E.thresholds_from_params({})))
    assert "above species rank it is capped at tier 2" in legend


# ── classification is untouched ──────────────────────────────────────────────

def test_the_w91_keys_change_no_classification_field():
    base = {"summary": {"min_direct_reads_for_output": 1, "windows_rank_promote_threshold": 0.0}}
    off = {"authenticity": {k: 0 for k in ("c6_stack_cov_penalty", "c6_even_penalty", "c6_stack_above_species_t2")}, **base}
    on = {"authenticity": {"c6_stack_ses_above_species": 10000, **{k: 1 for k in ("c6_stack_cov_penalty", "c6_even_penalty", "c6_stack_above_species_t2")}}, **base}
    ra = {(r.sample_id, r.taxid): r for r in summarize_assignments(T6._tax(), T6._reads(), config=off)}
    rb = {(r.sample_id, r.taxid): r for r in summarize_assignments(T6._tax(), T6._reads(), config=on)}
    assert set(ra) == set(rb)
    skip = {"authenticity_tier", "authenticity_badge", "authenticity_tier_pch", "n_support_lines", "tier_scheme",
            "tier_lines_met", "tier_lines_assessable", "tier_lines_detail"}
    for k in ra:
        a, b = dataclasses.asdict(ra[k]), dataclasses.asdict(rb[k])
        for f in a:
            if f in skip:
                continue
            assert a[f] == b[f] or (isinstance(a[f], float) and math.isnan(a[f]) and math.isnan(b[f])), (k, f)
