"""W41b (2026-11-26): wording / display-corner-case pass after the W32 review.
A1 reason-neutral T2/T3 + the actual reason appended; A2 'Direct reads'; A3 'strongly supported'; B1 merged-node
Peak LB; B2 cap text vs library state; B3 identity effective rank; B4 list-valued flags; B5 per-scheme short text;
B6 flag-rule numbers from the run; B7 pooled fallback mean damage; B11 blank-control text; B12 runinfo 'flagged'."""
from __future__ import annotations

import re
from pathlib import Path

from fillet import authenticity_spokes as S
from fillet import evidence_tier as E

ROOT = Path(__file__).resolve().parents[1]
ST = E.c6_settings({})
T0 = E.t0_settings({})


def _m(rate=0.15, n=2000, **kw):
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


def _stamped(m, ctx):
    r = E.evaluate_c6(m, ctx, ST, T0)
    return dict(m, authenticity_tier=r["tier"], tier_scheme="c6", tier_lines_detail=r["detail"],
                tier_lines_met=r["met"], tier_lines_assessable=r["assessable"])


# ── A1 ───────────────────────────────────────────────────────────────────────
def test_t2_t3_wording_is_reason_neutral_everywhere():
    for txt in (S.TIER_WORDING_C6[2], S.TIER_WORDING_C6[3], S.TIER_SHORT[2], S.TIER_SHORT[3]):
        low = txt.lower()
        assert "lack of coverage" not in low and "lower coverage" not in low and "some lack" not in low
    assert "damage gate" in S.TIER_SHORT[2] and "damage gate" in S.TIER_SHORT[3]
    assert "very likely present" in S.TIER_SHORT[2] and "likely present" in S.TIER_SHORT[3]


def test_undamaged_library_t2_says_capped_not_coverage():
    m = _stamped(_m(rate=0.0), _ctx(False))
    assert m["authenticity_tier"] == 2 and "cap=2:damage_undamaged_library" in m["tier_lines_detail"]
    why = S.tier_reason_text(m, _ctx(False))
    assert why == "capped at T2: undamaged library"
    short = S.node_tier_short(m, _ctx(False))
    assert "capped at T2: undamaged library" in short and "coverage" not in short.lower().replace("capped", "")
    assert "Why: capped at T2: undamaged library" in S.tier_tooltip_text(m, _ctx(False))
    assert "capped at T2: undamaged library" in S.node_tier_phrase(m, _ctx(False))


def test_udg_and_inconclusive_caps_name_their_reason():
    m = _stamped(_m(), _ctx(True, udg="full"))
    assert S.tier_reason_text(m, _ctx(True, udg="full")) == "capped at T2: UDG-treated library"
    assert S.tier_reason_text({"tier_scheme": "c6", "authenticity_tier": 3,
                               "tier_lines_detail": "damage=na;coverage=met;damage_state=inconclusive;cap=3:damage_inconclusive"},
                              None) == "capped at T3: damage inconclusive"


def test_unmet_line_reason_is_listed_with_values():
    ctx = _ctx(True)
    m = _stamped(_m(mean_posterior=0.5), ctx)
    assert m["authenticity_tier"] == 3
    why = S.tier_reason_text(m, ctx)
    assert why.startswith("unmet: ") and "Posterior 0.50 < 0.9" in why
    m2 = _stamped(_m(direct_hard_reads=30), ctx)
    assert "Direct reads 30 < 50" in S.tier_reason_text(m2, ctx)


def test_tier1_and_flagged_have_no_reason():
    ctx = _ctx(True)
    assert S.tier_reason_text(_stamped(_m(), ctx), ctx) == ""
    assert S.tier_reason_text({"tier_scheme": "c6", "authenticity_tier": 6}, ctx) == ""


# ── A2 ───────────────────────────────────────────────────────────────────────
def test_reads_line_is_labelled_direct_reads_and_docstring_does_not_claim_same_quantity():
    assert S.C6_LINE_LABELS["reads"] == "Direct reads"
    m = _stamped(_m(direct_hard_reads=30), _ctx(True))
    labs = [lab for lab, met, _d in S.c6_evidence_lines(m, _ctx(True))]
    assert "Direct reads" in labs and "Reads" not in labs
    doc = E.__doc__
    assert "same quantities the spokes use" not in doc and "DIRECT reads" in doc


# ── A3 ───────────────────────────────────────────────────────────────────────
def test_no_definitely_anywhere_in_live_wording_and_docs():
    from fillet import glossary, relic_overview
    texts = [S.TIER_WORDING_C6[1], S.TIER_SHORT[1], str(glossary.__dict__.get("GLOSSARY", ""))]
    texts += [S.tier_legend_text("c6"), " ".join(relic_overview.tier_explanation_text("c6"))]
    for t in texts:
        assert "definitely" not in t.lower()
    for rel in ("FILLET_MANUAL.md", "docs/GETTING_STARTED.md", "src/fillet/data/default_config.toml",
                "src/fillet/spoke_plain.py", "src/fillet/relic_overview.py", "src/fillet/glossary.py"):
        assert "definitely present" not in (ROOT / rel).read_text(encoding="utf-8"), rel
    assert "strongly supported" in S.TIER_WORDING_C6[1]
    gs = (ROOT / "docs" / "GETTING_STARTED.md").read_text(encoding="utf-8")
    assert "not a guarantee" in gs and "strongly supported" in gs


# ── B1 ───────────────────────────────────────────────────────────────────────
def test_merged_multi_sample_node_gets_no_peak_lower_bound():
    one = _m(max_terminus_ct_5p=0.2, max_terminus_ga_3p=0.2)
    assert S.terminal_damage_summary(one, None)["lb_ct"] is not None
    merged = dict(one, by_sample={"A": dict(one), "B": dict(one)})
    d = S.terminal_damage_summary(merged, None)
    assert d["lb_ct"] is None and d["lb_ga"] is None
    one_nonblank = dict(one, by_sample={"A": dict(one), "BLANK": dict(one, is_negative_control=True)})
    assert S.terminal_damage_summary(one_nonblank, None)["lb_ct"] is not None


# ── B2 ───────────────────────────────────────────────────────────────────────
def test_inconclusive_text_does_not_claim_damaged_library_when_undamaged():
    und = S.damage_state_text("inconclusive", _ctx(False))
    dam = S.damage_state_text("inconclusive", _ctx(True))
    assert "damaged library" not in und and "no damage" in und
    assert "in a damaged library" in dam
    m = {"tier_scheme": "c6", "authenticity_tier": 3,
         "tier_lines_detail": "damage=na;coverage=met;posterior=met;reads=met;blank=na;robustness=met;identity=met;eco=na;"
                              "damage_state=inconclusive;cap=3:damage_inconclusive"}
    det = dict((lab, d) for lab, _met, d in S.c6_evidence_lines(m, _ctx(False)))["Damage"]
    assert "damaged library" not in det


# ── B3 ───────────────────────────────────────────────────────────────────────
def test_identity_line_uses_unranked_effective_rank():
    assert E.identity_line(0.9, {"rank": "no rank", "unranked_effective_rank": "species"}, 0.7) is True
    assert E.identity_line(0.9, {"rank": "no rank"}, 0.7) is None
    assert E.identity_line(0.9, {"rank": "genus"}, 0.7) is None


# ── B4 ───────────────────────────────────────────────────────────────────────
def test_stacking_flag_as_list_is_seen_on_the_fallback_path():
    m = dict(_m(), authenticity_tier=3, tier_scheme="c6", flags=["stacked_locus_warning"])   # no tier_lines_detail
    det = dict((lab, d) for lab, _met, d in S.c6_evidence_lines(m, _ctx(True)))["Coverage"]
    assert "stacking warning" in det
    assert E.coverage_line_c6(m, 0.4) is False
    assert S._flag_names({"flags": "a;b"}) == {"a", "b"} and S._flag_names({"flags": ["a", "b"]}) == {"a", "b"}


# ── B5 ───────────────────────────────────────────────────────────────────────
def test_c5_node_never_gets_c6_short_text():
    c5 = {"authenticity_tier": 2, "tier_scheme": "c5"}
    assert S.node_tier_short(c5, None) == S.TIER_SHORT_C5[2]
    assert "damage gate" not in S.node_tier_short(c5, None)
    c6 = {"authenticity_tier": 4, "tier_scheme": "c6"}
    assert S.node_tier_short(c6, None).startswith("potentially present")
    legacy = {"authenticity_tier": 3, "tier_scheme": "legacy"}
    assert "Evidence tier" not in S.node_tier_short(legacy, None)


def test_gui_panels_use_the_scheme_aware_helper():
    for rel in ("src/fillet/gui/auth_panel.py", "src/fillet/gui/top_taxa_panel.py"):
        assert "node_tier_short" in (ROOT / rel).read_text(encoding="utf-8"), rel


# ── B6 ───────────────────────────────────────────────────────────────────────
def test_flag_rule_numbers_come_from_the_run():
    cfg = {"summary": {"blank_rate_ratio_reject": 5.0, "blank_rate_ratio_min_blank_reads": 7.0}}
    p = E.tier_params_for_record(cfg)
    ctx = S.make_context(has_negative_control=True, gate_params=p) if "gate_params" in S.make_context.__code__.co_varnames else None
    assert ctx is not None
    txt = S.tier_wording(6, "c6", ctx)
    assert "ratio >= 5 with >= 7 blank reads" in txt and "ratio >= 3" not in txt
    default = S.tier_wording(6, "c6")
    assert "ratio >= 3 with >= 3 blank reads" in default
    assert "ratio >= 5" in S.tier_legend_text("c6", ctx)
    off = S.make_context(gate_params=E.tier_params_for_record({"summary": {"blank_rate_ratio_reject": 0}}))
    assert "switched off" in S.tier_wording(6, "c6", off)


# ── B7 ───────────────────────────────────────────────────────────────────────
def test_fallback_mean_damage_is_hard_read_weighted_and_excludes_blanks():
    m = {"mean_damage_score": 0, "by_sample": {
        "S1": {"mean_damage_score": 0.20, "hard_reads": 900},
        "S2": {"mean_damage_score": 0.0, "hard_reads": 100},
        "BLK": {"mean_damage_score": 0.0, "hard_reads": 500, "is_negative_control": True}}}
    v = S.node_mean_damage_score(m)
    assert abs(v - 0.18) < 1e-9                      # (0.2*900 + 0)/1000, NOT the unweighted mean incl. blank (0.0667)
    assert S.node_mean_damage_score({"mean_damage_score": 0.12}) == 0.12
    assert S.node_mean_damage_score({}) == 0.0
    for rel in ("src/fillet/gui/main_window.py", "src/fillet/gui/tree_graphics.py"):
        src = (ROOT / rel).read_text(encoding="utf-8")
        assert "node_mean_damage_score" in src, rel
        assert "sum(vals) / len(vals)" not in src and "sum(_vals) / len(_vals)" not in src and "sum(dmg_vals) / len(dmg_vals)" not in src, rel


# ── B11 ──────────────────────────────────────────────────────────────────────
def test_blank_control_rows_say_blank_control_not_t5_wording():
    b = {"authenticity_tier": 5, "tier_scheme": "c6", "is_negative_control": True}
    assert S.node_tier_short(b, None) == "blank control (not graded)"
    assert "possibly present" not in S.node_tier_phrase(b, None) and "blank control" in S.node_tier_phrase(b, None)
    merged = {"authenticity_tier": 5, "tier_scheme": "c6", "by_sample": {"BLK": {"is_negative_control": True}}}
    assert S.is_blank_control_node(merged)
    assert not S.is_blank_control_node({"by_sample": {"A": {}, "BLK": {"is_negative_control": True}}})
    assert "blank-control row" in S.tier_tooltip_text(b, None)


# ── B12 ──────────────────────────────────────────────────────────────────────
def test_runinfo_strip_names_the_flagged_tier():
    from fillet import runinfo
    entry = {"sample": "S1", "tier_counts": {"1": 3, "6": 2}}
    txt = runinfo.render_sample_readme({"fillet": {"version": "x"}, "generated": "2026-11-26"}, entry, {})
    assert "1:3, 6:2 flagged" in txt
    assert "1:3 flagged" not in txt
