"""Evidence tier scheme "c6" (W24, 2026-11-26): T1..T6 strongest -> weakest, FLAGGED = T6, lines mirror the RELIC
spokes (+ ecological plausibility), strict T1 (all assessable lines met and >= 5 assessable). c5 and legacy stay
selectable and old files keep rendering by their recorded scheme. The tier is display / output selection only."""
from __future__ import annotations

import dataclasses
import math
import tempfile
from pathlib import Path

import pytest

from fillet import authenticity_spokes as S
from fillet import evidence_tier as E
from fillet.relic_lca import ReadAssignment, summarize_assignments
from fillet.taxonomy import Taxonomy

ST = E.c6_settings({})
T0 = E.t0_settings({})


def _m(rate=0.15, n=2000, **kw):
    """A strong species-rank taxon: every c6 line met (damage, coverage, posterior, reads, robustness, identity)."""
    m = dict(terminus_ct_5p=rate, terminus_ga_3p=rate, terminus_ct_n=n, terminus_ga_n=n,
             interior_ct_rate=0.01, interior_ga_rate=0.01, mean_posterior=0.95, direct_hard_reads=100,
             cumulative_hard_reads=100, best_reference_breadth=0.5, mean_windows_per_ref=8.0,
             coverage_gini=0.2, stack_concentration=0.05, evidence_reads=100, mean_damage_score=0.1, flags="",
             rank="species", mean_pident=99.5, mean_qcov=1.0, mean_aligned_len=50.0,
             mean_entropy=0.05, mean_hit_uniqueness=1.0)
    m.update(kw)
    return m


def _ctx(damaged: bool, negatives: bool = False, udg: str = "none"):
    e = 0.13 if damaged else 0.0
    return S.SpokeContext(alignment_mode="whole_read", library_damaged=damaged, library_reference_excess=e,
                          library_excess=e, has_negative_control=negatives, udg_treatment=udg)


def _ev(m, ctx=None, st=None):
    return E.evaluate_c6(m, ctx or _ctx(True), st or ST, T0)


ECO_OK = dict(plausibility_category="extant_in_region")


# ── defaults, config, badges ─────────────────────────────────────────────────

def test_default_scheme_is_c6_with_the_three_schemes_selectable():
    assert E.DEFAULT_TIER_SCHEME == "c6" and E.TIER_SCHEMES == ("c6", "c5", "legacy")
    assert E.tier_scheme_from_config(None) == "c6"
    for s in ("c5", "legacy", "c6"):
        assert E.tier_scheme_from_config({"authenticity": {"tier_scheme": s}}) == s


def test_c6_defaults_in_toml_and_code_agree_and_t1_needs_five_lines():
    from fillet.config import load_config
    a = load_config(None)["authenticity"]
    assert a["tier_scheme"] == "c6"
    for k, v in E.C6_DEFAULTS.items():
        assert a[k] == v, k
    assert E.C6_DEFAULTS["c6_min_lines_for_t1"] == 5
    # W29: Robustness 0.70 (was 0.60), Identity 0.70, T2 geometry rule on
    assert (E.C6_DEFAULTS["c6_min_robustness"], E.C6_DEFAULTS["c6_min_identity"]) == (0.70, 0.70)
    assert E.C6_DEFAULTS["c6_t2_min_coverage"] == 0.25


def test_flagged_badge_and_pch_exist_for_tier_6_and_tier_0():
    assert E.BADGES[6] == E.BADGES[0] == "✕" and E.PCH[6] == E.PCH[0] == 4
    assert set(E.BADGES) == {0, 1, 2, 3, 4, 5, 6} and E.FLAGGED_TIERS == (0, 6)


# ── the lines ────────────────────────────────────────────────────────────────

def test_strong_species_in_damaged_library_without_tables_is_t1_with_six_lines():
    r = _ev(_m())
    assert r["tier"] == 1 and r["assessable"] == 6 and r["met"] == 6
    assert r["lines"]["blank"] is None and r["lines"]["eco"] is None          # no blank control / no plausibility result
    assert r["lines"]["robustness"] is True and r["lines"]["identity"] is True
    assert r["detail"].startswith("damage=met;coverage=met;posterior=met;reads=met;blank=na;robustness=met;identity=met;eco=na")


def test_stacking_warning_is_the_coverage_line_unmet_not_a_separate_line():
    r = _ev(_m(flags="stacked_locus_warning"))
    assert r["lines"]["coverage"] is False
    assert "stacking" not in r["lines"] and "stacking" not in r["detail"]
    assert r["assessable"] == 6 and r["met"] == 5 and r["tier"] == 3      # W29: at species rank a stacking warning is never a moderate shortfall: T3 (W91: above species rank it can be T2)
    assert _ev(_m(flags="high_ses_warning"))["lines"]["coverage"] is False


def test_robustness_line_uses_the_spoke_value_and_threshold():
    ok = _ev(_m(mean_entropy=0.05, mean_hit_uniqueness=1.0))
    bad = _ev(_m(mean_entropy=3.0, mean_hit_uniqueness=0.1))
    assert ok["lines"]["robustness"] is True and bad["lines"]["robustness"] is False
    assert S._robustness_value(_m(mean_entropy=3.0, mean_hit_uniqueness=0.1)) < ST["c6_min_robustness"]
    lo = dict(ST, c6_min_robustness=0.0)
    assert _ev(_m(mean_entropy=3.0, mean_hit_uniqueness=0.1), st=lo)["lines"]["robustness"] is True


def test_identity_line_is_species_rank_only_and_thresholded():
    assert _ev(_m(rank="species"))["lines"]["identity"] is True
    assert _ev(_m(rank="genus"))["lines"]["identity"] is None
    assert _ev(_m(rank="family"))["lines"]["identity"] is None
    assert _ev(_m(rank="subspecies"))["lines"]["identity"] is True
    low = _ev(_m(mean_pident=80.0))                      # damage-corrected Identity spoke ~0.64 < 0.70
    assert low["lines"]["identity"] is False and low["tier"] == 3     # W29: any unmet line other than a moderate Coverage shortfall is T3
    assert S._identity_terms(_m(mean_pident=80.0), _ctx(True), {"rate": 0.15, "bg": 0.01, "n_obs": 4000.0})[0] < ST["c6_min_identity"]
    assert _ev(_m(mean_pident=0.0))["lines"]["identity"] is None     # no identity recorded -> not assessable


def test_eco_line_states():
    assert _ev(_m(**ECO_OK))["lines"]["eco"] is True
    assert _ev(_m(eco_support=True))["lines"]["eco"] is True
    assert _ev(_m(pal_support=True))["lines"]["eco"] is True       # the pollen / fossil bonus stays attached to the eco line
    assert _ev(_m(fos_support=True))["lines"]["eco"] is True
    assert _ev(_m(plausibility_category="implausible_fossil_range"))["lines"]["eco"] is False
    for neutral in ("genus_only_neutral", "neutral_capped_fossil_native", ""):
        assert _ev(_m(plausibility_category=neutral))["lines"]["eco"] is None, neutral
    r = _ev(_m(plausibility_category="implausible_fossil_range"))
    assert r["tier"] == 3 and r["assessable"] == 7 and r["met"] == 6      # W29: an unmet eco line is T3 (was T2)


def test_blank_line_only_with_a_blank_control():
    assert _ev(_m(), _ctx(True))["lines"]["blank"] is None
    r = _ev(_m(blank_fraction=0.0, negative_weighted_reads=0.0), _ctx(True, negatives=True))
    assert r["lines"]["blank"] is True and r["assessable"] == 7
    r2 = _ev(_m(blank_fraction=0.3, negative_weighted_reads=1.0, blank_rate_ratio=0.2), _ctx(True, negatives=True))
    assert r2["lines"]["blank"] is False and r2["tier"] == 3              # W29: unmet blank line is T3 (was T2)


def test_damage_line_unchanged_from_c5_states():
    assert _ev(_m(rate=0.15))["lines"]["damage"] is True
    r = _ev(_m(rate=0.0))                                  # clearly below a damaged library -> unmet, capped at T4
    assert r["lines"]["damage"] is False and r["damage_state"] == "below_library"
    assert r["tier"] >= 4 and r["cap_applied"] is False or r["tier"] == 4


# ── tiers ────────────────────────────────────────────────────────────────────

def test_t1_requires_all_assessable_met_and_at_least_five_lines():
    full = _ev(_m())
    assert full["tier"] == 1 and full["assessable"] >= 5
    # genus rank, no tables: damage, coverage, posterior, reads, robustness = exactly 5 -> still T1
    assert _ev(_m(rank="genus"))["assessable"] == 5 and _ev(_m(rank="genus"))["tier"] == 1
    # an undamaged library makes damage not assessable: 4 lines -> cannot be T1 (and the cap holds it at T2 anyway)
    five = dict(ST, c6_min_lines_for_t1=5)
    r = _ev(_m(rank="genus", rate=0.0), _ctx(False), five)
    assert r["lines"]["damage"] is None and r["assessable"] == 4 and r["met"] == 4 and r["tier"] == 2
    # a species in an undamaged library has five assessable lines, all met: T1 by the lines but held at T2 by the damage cap
    rs = _ev(_m(rate=0.0), _ctx(False), five)
    assert rs["assessable"] == 5 and rs["met"] == 5 and rs["tier"] == 2 and rs["cap_applied"] is True
    # a damaged library, genus, with robustness unassessable (no entropy/uniqueness): 4 lines -> not T1 although all met
    m = _m(rank="genus")
    m.pop("mean_entropy"), m.pop("mean_hit_uniqueness")
    r4 = _ev(m)
    assert (r4["assessable"], r4["met"]) == (4, 4) and r4["tier"] == 2
    assert _ev(m, st=dict(ST, c6_min_lines_for_t1=4))["tier"] == 1     # the key is honoured


def test_tier_boundaries_t2_t3_t4_t5():
    ctx = _ctx(True)
    assert _ev(_m(direct_hard_reads=10), ctx)["tier"] == 3                           # one unmet (not a Coverage shortfall): T3 since W29
    assert _ev(_m(direct_hard_reads=10, mean_posterior=0.5), ctx)["tier"] == 3       # two unmet, four met
    r = _ev(_m(direct_hard_reads=10, mean_posterior=0.5, mean_pident=70.0), ctx)     # three unmet, four met of seven
    assert (r["met"], r["assessable"], r["tier"]) == (3, 6, 4)       # (unchanged)
    weak = dict(direct_hard_reads=10, mean_posterior=0.5, best_reference_breadth=0.0, mean_windows_per_ref=0.0,
                coverage_gini=1.0, stack_concentration=1.0, mean_pident=70.0, mean_entropy=3.0, mean_hit_uniqueness=0.1)
    r1 = _ev(_m(**weak), ctx)
    assert (r1["met"], r1["tier"]) == (1, 4)        # only damage met
    r0 = _ev(_m(rate=0.01, **weak), ctx)
    assert (r0["met"], r0["tier"]) == (0, 5)


def test_t3_two_unmet_with_two_met_and_no_non_monotone_hole():
    # u=2, m=2 (four lines): T3; u=1, m=2 (three lines) is also T3, never worse than u=2 (the literal reading would give T4)
    ctx = _ctx(False)                                # undamaged library: damage not assessable (the cap is T2, irrelevant here)
    m = _m(rank="genus", rate=0.0, direct_hard_reads=10, mean_posterior=0.5)   # coverage + robustness met, posterior + reads unmet
    r = _ev(m, ctx)
    assert (r["met"], r["assessable"], r["tier"]) == (2, 4, 3)
    m3 = _m(rank="genus", rate=0.0, direct_hard_reads=10)      # coverage, posterior, robustness met; reads unmet
    r3 = _ev(m3, ctx)
    assert r3["tier"] == 3 and r3["met"] == 3                  # W29: single unmet Reads line is T3
    m4 = _m(rank="genus", rate=0.0, direct_hard_reads=10)      # no robustness fields: coverage + posterior met, reads unmet
    m4.pop("mean_entropy"), m4.pop("mean_hit_uniqueness")
    r4 = _ev(m4, ctx)
    assert (r4["met"], r4["assessable"], r4["tier"]) == (2, 3, 3)    # u=1, m=2: T3, not the T4 a literal "2 unmet" reading would give


def test_t2_tolerates_only_a_moderate_coverage_shortfall_everything_else_unmet_is_t3():
    """W29 rule: T2 = at least three met and NO unmet line, except one Coverage line whose spoke value is still >= c6_t2_min_coverage."""
    ctx = _ctx(True)
    moderate = dict(best_reference_breadth=0.05, mean_windows_per_ref=1.0, coverage_gini=0.8, stack_concentration=0.4)   # Coverage ~0.28
    deep = dict(best_reference_breadth=0.02, mean_windows_per_ref=1.0, coverage_gini=0.9, stack_concentration=0.5)      # Coverage ~0.23
    assert 0.25 <= S._coverage_value(_m(**moderate)) < 0.40 and S._coverage_value(_m(**deep)) < 0.25
    r = _ev(_m(**moderate), ctx)
    assert r["lines"]["coverage"] is False and (r["met"], r["assessable"]) == (5, 6) and r["tier"] == 2
    r = _ev(_m(**deep), ctx)
    assert r["lines"]["coverage"] is False and r["tier"] == 3                        # deeper shortfall -> T3
    assert _ev(_m(best_reference_breadth=0.0, mean_windows_per_ref=0.0, coverage_gini=1.0, stack_concentration=1.0), ctx)["tier"] == 3
    # at species rank a stacking warning is never a "moderate" shortfall (W91: above species rank it is, see test_w91_recalibration)
    assert _ev(_m(flags="stacked_locus_warning", **moderate), ctx)["tier"] == 3
    # every other single unmet line is T3
    assert _ev(_m(mean_posterior=0.5), ctx)["tier"] == 3                             # Posterior
    assert _ev(_m(direct_hard_reads=10), ctx)["tier"] == 3                           # Reads
    assert _ev(_m(mean_entropy=3.0, mean_hit_uniqueness=0.1), ctx)["tier"] == 3      # Robustness
    assert _ev(_m(mean_pident=80.0), ctx)["tier"] == 3                               # Identity
    assert _ev(_m(plausibility_category="implausible_fossil_range"), ctx)["tier"] == 3   # eco
    # moderate coverage shortfall plus another unmet line is T3; T1 is untouched
    assert _ev(_m(direct_hard_reads=10, **moderate), ctx)["tier"] == 3
    assert _ev(_m(), ctx)["tier"] == 1
    # the floor is a config key and is recorded in the params
    lo = dict(ST, c6_t2_min_coverage=0.0)
    assert _ev(_m(**deep), ctx, lo)["tier"] == 2
    assert _ev(_m(direct_hard_reads=10), ctx, lo)["tier"] == 3
    assert E.thresholds_from_params(E.tier_params_for_record({}))["c6_t2_min_coverage"] == 0.25


def test_t2_text_describes_the_rule_and_plain_meanings_everywhere_it_is_described():
    from fillet import relic_overview as ro
    for t in (1, 2, 3, 4, 5, 6):
        assert S.tier_wording(t, "c6").startswith(f"Evidence tier {t}")
    w = {t: S.tier_wording(t, "c6") for t in range(1, 7)}
    assert "strongly supported" in w[1] and "definitely" not in w[1] and "very likely present" in w[2]   # W41b (A3) and "moderate Coverage shortfall" in w[2]
    assert "likely present" in w[3] and "potentially present" in w[4] and "possibly present" in w[5] and "blank-associated" in w[6]
    assert "moderate Coverage shortfall" in " ".join(ro.tier_explanation_text("c6"))
    assert "moderate Coverage shortfall" in S.tier_legend_text("c6")
    ctx = S.SpokeContext(alignment_mode="whole_read", library_damaged=True, library_reference_excess=0.13)
    m = _m(authenticity_tier=2, tier_scheme="c6")
    pc = S.spoke_popup_content(S.spoke_panel(m, ctx), m, ctx, "tier")
    assert "moderate Coverage shortfall" in "\n".join("\n".join(ls) for _t, ls in pc.sections)
    assert "at most two assessable lines are unmet and at least two" in w[3]


def test_damage_caps_still_apply():
    assert _ev(_m(rate=0.0), _ctx(False))["tier"] == 2                # undamaged library caps at T2
    assert _ev(_m(), _ctx(True, udg="full"))["tier"] == 2             # UDG-treated caps at T2
    r = _ev(_m(rate=0.0), _ctx(True))
    assert r["tier"] >= 4                                             # below-library damage -> T4 or worse


def test_flagged_is_t6_and_beats_every_line():
    assert _ev(_m(flags="user_contaminant"))["tier"] == 6
    assert _ev(_m(blank_fraction=0.6), _ctx(True, negatives=True))["tier"] == 6
    r = _ev(_m(negative_weighted_reads=5.0, blank_rate_ratio=4.0), _ctx(True, negatives=True))
    assert r["tier"] == 6
    # ... and the cap never lifts or moves a flagged taxon
    assert _ev(_m(flags="user_contaminant"), _ctx(False))["tier"] == 6
    # old schemes keep tier 0 for the same taxon
    assert E.evaluate_c5(_m(flags="user_contaminant"), _ctx(True), E.c5_settings({}), T0)["tier"] == 0


def test_tiers_are_monotone_in_unmet_lines():
    ctx = _ctx(True)
    mutations = [dict(), dict(direct_hard_reads=10), dict(direct_hard_reads=10, mean_posterior=0.5),
                 dict(direct_hard_reads=10, mean_posterior=0.5, mean_pident=70.0)]
    tiers = [_ev(_m(**mu), ctx)["tier"] for mu in mutations]
    assert tiers == sorted(tiers) and tiers[0] == 1


# ── annotate (pipeline) ──────────────────────────────────────────────────────

_NODES = "1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tgenus\t|\n3\t|\t2\t|\tspecies\t|\n"
_NAMES = ("1\t|\troot\t|\t\t|\tscientific name\t|\n2\t|\tGen\t|\t\t|\tscientific name\t|\n"
          "3\t|\tGen sp\t|\t\t|\tscientific name\t|\n")


def _tax():
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "nodes.dmp").write_text(_NODES)
        (Path(d) / "names.dmp").write_text(_NAMES)
        return Taxonomy.from_paths(nodes=str(Path(d) / "nodes.dmp"), names=str(Path(d) / "names.dmp"))


def _reads(n=60, damage=0.15, sid="S1"):
    return [ReadAssignment(
        read_id=f"{sid}r{i}", sample_id=sid, assigned_taxid="3", assigned_name="Gen sp", assigned_rank="species",
        lca_taxid="3", lca_name="Gen sp", posterior=0.95, entropy=0.05, status="assigned", reason="",
        n_hits_raw=3, n_hits_used=3, best_hit_taxid="3", best_hit_name="Gen sp", best_bitscore=300.0,
        best_pident=98.0, best_qcov=0.95, best_aln_len=50, best_subject_id="REF_A",
        best_sstart=(i % 40) * 120 + 1, best_send=(i % 40) * 120 + 50, best_slen=5000,
        damage_ct_5p=damage, damage_ga_3p=damage, damage_score=damage, damage_computable=True,
    ) for i in range(n)]


_CFG = {"summary": {"min_direct_reads_for_output": 1, "windows_rank_promote_threshold": 0.0}}


def test_summarize_default_is_c6_and_records_lines():
    rows = summarize_assignments(_tax(), _reads(), config=_CFG)
    row = next(r for r in rows if r.taxid == "3")
    assert row.tier_scheme == "c6"
    assert 1 <= row.authenticity_tier <= 5
    assert "robustness=" in row.tier_lines_detail and "identity=" in row.tier_lines_detail and "eco=" in row.tier_lines_detail
    assert row.n_support_lines == row.tier_lines_met <= row.tier_lines_assessable <= 8
    assert "stacking=" not in row.tier_lines_detail


def test_contaminant_flagged_tier_6_under_c6_and_0_under_c5_and_legacy():
    out = {}
    for sch in ("c6", "c5", "legacy"):
        rows = summarize_assignments(_tax(), _reads(), contaminants={"3"},
                                     config={"authenticity": {"tier_scheme": sch}, **_CFG})
        out[sch] = next(r for r in rows if r.taxid == "3")
    assert out["c6"].authenticity_tier == 6 and out["c6"].authenticity_badge == "✕" and out["c6"].authenticity_tier_pch == 4
    assert out["c5"].authenticity_tier == 0 and out["legacy"].authenticity_tier == 0
    assert out["c6"].authenticity_tier_legacy == 0     # the legacy tier stays stored (0 = flagged there)


def test_scheme_changes_no_classification_field():
    """Golden property: switching the tier scheme changes only the tier display fields, never a call or a count."""
    cs = {sch: {(r.sample_id, r.taxid): r for r in summarize_assignments(
        _tax(), _reads(), config={"authenticity": {"tier_scheme": sch}, **_CFG})} for sch in ("c6", "c5", "legacy")}
    skip = {"authenticity_tier", "authenticity_badge", "authenticity_tier_pch", "n_support_lines", "tier_scheme",
            "tier_lines_met", "tier_lines_assessable", "tier_lines_detail"}
    for sch in ("c5", "legacy"):
        assert set(cs["c6"]) == set(cs[sch])
        for k in cs["c6"]:
            a, b = dataclasses.asdict(cs["c6"][k]), dataclasses.asdict(cs[sch][k])
            for f in a:
                if f in skip:
                    continue
                av, bv = a[f], b[f]
                assert av == bv or (isinstance(av, float) and math.isnan(av) and math.isnan(bv)), (sch, k, f)


def test_blank_rows_keep_the_neutral_tier_5_under_c6():
    rows = summarize_assignments(_tax(), _reads() + _reads(5, 0.0, "B"), sample_roles={"B": "blank"}, config=_CFG)
    b = next(r for r in rows if r.sample_id == "B" and r.taxid == "3")
    assert b.authenticity_tier == 5 and b.authenticity_badge == "○"


def test_params_record_roundtrip_includes_c6_keys_and_old_files_read_as_legacy():
    cfg = {"authenticity": {"tier_scheme": "c6", "c6_min_identity": 0.8, "c5_min_coverage": 0.5}}
    p = E.tier_params_for_record(cfg)
    assert p["authenticity_tier_scheme"] == "c6" and p["authenticity_c6_min_identity"] == "0.8"
    th = E.thresholds_from_params(p)
    assert th["tier_scheme"] == "c6" and th["recorded"] and th["c6_min_identity"] == 0.8 and th["c5_min_coverage"] == 0.5
    old = E.thresholds_from_params({})
    assert old["tier_scheme"] == "legacy" and not old["recorded"]
    ctx = S.make_context(has_negative_control=False, pipeline_params=p) if "pipeline_params" in S.make_context.__code__.co_varnames else None
    if ctx is not None:
        assert ctx.tier_scheme == "c6" and S.c6_thresholds(ctx)["c6_min_identity"] == 0.8


# ── display surfaces by recorded scheme ──────────────────────────────────────

def _node(tier, scheme, **kw):
    m = _m()
    m.update(authenticity_tier=tier, tier_scheme=scheme, **kw)
    return m


def test_tier_rank_orders_c6_flagged_last_and_old_zero_last():
    assert sorted([6, 1, 3, 0, 5], key=S.tier_rank) == [1, 3, 5, 6, 0]
    t, b = S.worst_sample_tier_and_badge({"A": {"authenticity_tier": 2, "authenticity_badge": "●"},
                                         "B": {"authenticity_tier": 6, "authenticity_badge": "✕"}})
    assert (t, b) == (6, "✕")


def test_wording_per_scheme_and_flagged_numbers():
    assert S.flagged_tier("c6") == 6 and S.flagged_tier("c5") == 0 and S.flagged_tier("legacy") == 0 and S.flagged_tier(None) == 6
    assert "tier 6" in S.tier_wording(6, "c6").lower() and "flagged" in S.tier_wording(6, "c6")
    assert "tier 0" in S.tier_wording(0, "c5").lower() and "flagged" in S.tier_wording(0, "legacy")
    assert "at least 5 lines" in S.tier_wording(1, "c6") and "at least 3 lines" in S.tier_wording(1, "c5")
    assert S.tier_numbers("c6") == (1, 2, 3, 4, 5, 6) and S.tier_numbers("c5") == (1, 2, 3, 4, 5, 0)
    assert S.TIER_GLYPHS[6] == S.TIER_GLYPHS[0] == "✕"
    assert "flagged" in S.TIER_SHORT[6] and "flagged" in S.TIER_SHORT[0]


def test_c6_lines_mirror_the_spokes_in_order():
    m = _node(1, "c6", tier_lines_detail=_ev(_m(**ECO_OK))["detail"])
    labels = [lab for lab, _met, _d in S.tier_lines(m, S.SpokeContext())]
    # W41b (A2): the c6 reads line is DIRECT reads and is labelled so (the Reads spoke is cumulative)
    assert labels == ["Damage", "Coverage", "Posterior", "Direct reads", "Blank ctrl", "Robustness", "Identity", "Ecological plausibility"]
    assert labels[:7] == ["Damage", "Coverage", "Posterior", "Direct reads", "Blank ctrl", "Robustness", "Identity"]
    assert S.tier_counts(_node(1, "c6", tier_lines_met=7, tier_lines_assessable=7), None) == (7, 7)


def test_c6_lines_reevaluate_when_the_file_has_no_detail():
    m = _node(1, "c6")                     # no tier_lines_detail stored
    lines = S.tier_lines(m, S.SpokeContext(alignment_mode="whole_read", library_damaged=True, library_reference_excess=0.13))
    assert len(lines) >= 5 and all(isinstance(d, str) and d for _l, _m2, d in lines)


def test_popup_and_hover_for_c6_c5_and_old_zero_tiers():
    ctx = S.SpokeContext(alignment_mode="whole_read", library_damaged=True, library_reference_excess=0.13)
    for scheme, tier in (("c6", 1), ("c6", 6), ("c5", 0), ("legacy", 0), (None, 3)):
        m = _m(authenticity_tier=tier)
        if scheme:
            m["tier_scheme"] = scheme
        panel = S.spoke_panel(m, ctx)
        pc = S.spoke_popup_content(panel, m, ctx, "tier")
        text = str(pc.title) + "\n" + "\n".join("\n".join(ls) for _t, ls in pc.sections)
        assert text.strip()
        if scheme == "c6" and tier == 6:
            assert "flagged" in text.lower() and "Tier 6" in text
        if scheme == "c6":
            assert "Robustness" in text and "Ecological plausibility" in text
        hover = S.spoke_hover_text(panel, m, "tier", ctx)
        assert "T%d" % tier in hover


def test_legend_text_for_c6_lists_t1_to_t6_and_thresholds():
    t = S.tier_legend_text("c6")
    for needle in ("tier 6", "Robustness >= 0.7", "Identity >= 0.7", "provisional"):
        assert needle in t, needle
    c5 = S.tier_legend_text("c5")
    assert "tier 0" in c5.lower() and "Identity" not in c5


def test_overview_text_for_c6_registered_and_c5_kept():
    from fillet import relic_overview as ro
    c6 = " ".join(ro.tier_explanation_text("c6"))
    assert "T1 to T6" in c6 and "is decided first" in c6 and "contamination or blank-associated" in c6 and "Robustness" in c6 and "Identity" in c6
    assert "provisional" in c6 and "simulated benchmark" in c6
    c5 = " ".join(ro.tier_explanation_text("c5"))
    assert "T0 to T5" in c5 and "T0 is decided first" in c5


def test_reported_tier_one_share_is_the_measured_number_not_the_old_claim():
    """The old '60-70% of taxa reach T1' wording must not come back, and (W29) no document or GUI string may hard-code the
    '~45%' T1 share any more: it is phrased without a number (S.C6_T1_SHARE_PHRASE)."""
    root = Path(__file__).resolve().parents[1]
    for rel in ("docs/GETTING_STARTED.md", "FILLET_MANUAL.md", "docs/DESIGN.md"):
        text = (root / rel).read_text(encoding="utf-8")
        assert "60-70%" not in text and "60–70%" not in text, rel
    import re
    for rel in ("docs/GETTING_STARTED.md", "docs/DESIGN.md", "src/fillet/authenticity_spokes.py", "src/fillet/gui/main_window.py",
               "src/fillet/relic_overview.py", "src/fillet/spoke_plain.py", "src/fillet/glossary.py"):
        text = (root / rel).read_text(encoding="utf-8")
        assert not re.search(r"about 4[0-9]%|4[0-9]% of (the )?(reported )?taxa", text), rel
    assert "45%" not in (root / "FILLET_MANUAL.md").read_text(encoding="utf-8").split("What to expect (c6")[0]
    # W74: the share is the 12-library FINAL gated number (T1 = 361 of 1,023 taxa = 35.3%, 50.5% of direct reads)
    assert "about a third of the taxa" in S.C6_T1_SHARE_PHRASE
    assert "35.3%" in S.C6_T1_SHARE_PHRASE and "50.5%" in S.C6_T1_SHARE_PHRASE and "twelve" in S.C6_T1_SHARE_PHRASE
    # W74: precision is stated with counts only (1 of 361 T1 false positive), never as "no false positive in T1/T2"
    # W91: the stacking rule above species rank moved 117 near-correct taxa from T3 to T2 (T2 0 of 190, T3 3 of 467; nine libraries 0 of 147 / 1 of 308)
    assert "1 of 361" in S.C6_TIER_PRECISION_PHRASE and "0 of 190" in S.C6_TIER_PRECISION_PHRASE and "3 of 467" in S.C6_TIER_PRECISION_PHRASE
    assert "0 of 235" in S.C6_TIER_PRECISION_PHRASE and "1 of 308" in S.C6_TIER_PRECISION_PHRASE and "%" not in S.C6_TIER_PRECISION_PHRASE
    for rel in ("docs/GETTING_STARTED.md", "docs/DESIGN.md", "FILLET_MANUAL.md"):
        t74 = (root / rel).read_text(encoding="utf-8")
        assert "1 of 361" in t74, rel
        for stale in ("no false-positive taxon reached tier 1", "No false-positive taxon was observed in T1 or T2",
                      "0 of 273 and 0 of 72", "none of the benchmark false positives reached T1 or T2"):
            assert stale not in t74, (rel, stale)
    assert "minority to about half" not in S.C6_T1_SHARE_PHRASE
    for rel in ("docs/GETTING_STARTED.md", "docs/DESIGN.md", "FILLET_MANUAL.md"):
        text = (root / rel).read_text(encoding="utf-8")
        for stale in ("237 of 569", "T1 n = 92 and 237", "160 (87%) are in T1", "minority to about half"):
            assert stale not in text, (rel, stale)


# ── downstream selection ─────────────────────────────────────────────────────

def test_damage_plot_selection_never_picks_flagged_tiers():
    from fillet.damage_plots import select_top_taxa
    from fillet.relic_lca import TaxonSummary
    rows = [TaxonSummary(taxid=str(10 + i), name=f"sp{i}", rank="species", sample_id="S", cumulative_hard_reads=100 - i,
                         authenticity_tier=t) for i, t in enumerate((1, 3, 6, 0, 5))]
    sel = {s.taxid for s in select_top_taxa(rows, top_n=10, max_tier=6)}
    assert "12" not in sel and "13" not in sel and {"10", "11", "14"} <= sel


def test_plausibility_review_tier_column_handles_flagged_six():
    from fillet import plausibility_review as pr
    assert pr.REVIEW_COLUMNS[7] == "tier"
