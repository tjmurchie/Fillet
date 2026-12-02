"""Evidence tier schemes: "c6" (default; T1-T6), "c5" (T0-T5) and "legacy" (T0-T5).

The authenticity / "evidence" tier is a DISPLAY and OUTPUT-SELECTION number only (GUI badge and
colour, taxon_summary columns, damage-plot selection, community presets). Nothing in
classification or gating reads it (confirmed by the W10/W4 audits), so changing the scheme never
changes which reads or taxa are called.

Scheme "legacy" (old behaviour, byte-identical, computed in relic_lca.summarize_assignments)
    counts up to 7 yes/no lines (damage proxy, breadth, posterior, blank fraction, eco, pollen,
    fossil) and sets the tier from the count and the mean per-read damage score.

Scheme "c5" (this module; recalibration of 2026-11-25, W10 section 3) renormalises over the
evidence lines that are ASSESSABLE for the taxon and gates on the per-taxon damage state of the
C/A redesign (authenticity_spokes.a_damage_component):

  lines (met / unmet / not assessable):
    damage     met = taxon damaged (excess >= TAXON_DAMAGED_EXCESS); unmet = clearly BELOW the
               library's damage level (below_library); not assessable = inconclusive, mixed,
               unmeasurable, or the library is not damaged / UDG-treated (damage not judged).
    coverage   Coverage spoke value >= c5_min_coverage (not assessable when the row has no
               coordinate evidence).
    posterior  mean posterior >= c5_min_posterior.
    reads      direct (hard) reads >= c5_min_direct_reads.
    blank      only when the run has a blank control: met = blank fraction <= c5_max_blank_fraction
               AND no blank veto is active on A (the evidence-weighted blank rule the A score
               uses, authenticity_spokes.blank_veto_cap); otherwise unmet.
    support    bonus line: met when the taxon is supported by the regional (eco), palynology or
               fossil table; otherwise not assessable (a missing table is never a penalty).
    stacking   only present when a stacking warning fired: one extra unmet line.
  tier (T0 first): flagged -> T0 (rules unchanged: user contaminant, blank fraction > 0.5, or
    blank rate ratio >= blank_rate_ratio_reject with >= blank_rate_ratio_min_blank_reads blank
    reads). Otherwise, with u = unmet and m = met lines among the assessable ones:
    T1 u == 0 and at least c5_min_lines_for_t1 lines; T2 u == 1 and m >= 2; T3 u == 2 and m >= 1;
    T4 m >= 1; T5 nothing met. Damage gate (a worse tier is never improved): below_library
    caps the tier at c5_cap_below_library (T4); inconclusive / mixed / unmeasurable damage caps at
    c5_cap_inconclusive (T3; W41b: the displayed text says "in a damaged library" only when the library is damaged); an undamaged or UDG-treated library caps
    at c5_cap_undamaged_library (T2).

Scheme "c6" (this module; 2026-11-26, W24; the default) keeps the c5 machinery but (a) numbers the tiers T1..T6 from
strongest to weakest evidence of being ancient (FLAGGED is now T6, not T0; the flag rules are unchanged), (b) makes the
evidence lines mirror the RELIC spokes and (c) makes T1 much stricter:

  lines (met / unmet / not assessable); thresholds are on the spokes' quantities EXCEPT Reads, which is DIRECT reads
  (the node's own reads, not the cumulative reads the Reads spoke uses; W41b: labelled "Direct reads" everywhere):
    damage      as c5 (damaged = met, below the library = unmet, otherwise not assessable).
    coverage    Coverage spoke value >= c5_min_coverage; a stacking warning (stacked_locus_warning /
                high_ses_warning) makes this line UNMET (stacking is part of the Coverage spoke); not assessable
                when the row has no coordinate evidence and no stacking warning.
    posterior   mean posterior >= c5_min_posterior.        reads   DIRECT reads >= c5_min_direct_reads (not the spoke's cumulative reads).
    blank       as c5 (only when the run has a blank control).
    robustness  Robustness spoke value >= c6_min_robustness (assessable whenever the entropy / uniqueness fields exist).
    identity    Identity spoke value >= c6_min_identity; ONLY at species rank (and below), when the spoke is measurable.
    eco         ecological plausibility: met = supported by the regional table (extant / fossil / curated) or by the
                pollen or fossil support bonus; unmet = the plausibility step found the taxon implausible; every
                other state (neutral, no record, not checked, no table provided) is not assessable.
  tier: flagged -> T6. Otherwise with u unmet, m met, n assessable: T1 u == 0 and n >= c6_min_lines_for_t1 (5);
    T2 m >= 3 and either u == 0 or (u == 1 and the unmet line is Coverage with a MODERATE shortfall: Coverage spoke value
    >= c6_t2_min_coverage (0.25); a stacking warning excludes T2 at species rank and below but not above species rank, where
    it still makes the Coverage line unmet (never T1) yet allows T2: W91) (W29; plain meaning "very likely present"; any other
    unmet line or a deeper coverage shortfall is T3); T3 u <= 2 and m >= 2 ("likely present"); T4 m >= 1; T5 nothing met.
    The Coverage value used is the DISPLAYED one: the raw spoke value x a depth-evenness factor (all taxa) x, when a stacking
    warning fires, a graded stacking penalty (authenticity_spokes.coverage_display_value). The c5 damage caps apply
    unchanged (a worse tier is never improved); a capped tier says so (W41b: T2/T3 wording is reason-neutral because the tier
    can come from a damage cap or from any non-coverage unmet line; the reason is shown beside the label). T1..T5 therefore run
    strongest -> weakest and T6 is "flagged". Defaults (W29, 2026-11-26): Robustness >= 0.70, Identity >= 0.70.

Old files keep their recorded scheme: tier 0 under "c5" / "legacy" still means flagged (consumers label by the
recorded scheme; see FLAGGED_TIERS).

Thresholds are the [authenticity] config keys (default_config.toml); code defaults below match.
"""
from __future__ import annotations

import math
from typing import Any, Dict, Iterable, List, Mapping, Optional, Tuple

from . import authenticity_spokes as S

TIER_SCHEMES: Tuple[str, ...] = ("c6", "c5", "legacy")
DEFAULT_TIER_SCHEME = "c6"

#: c5 thresholds (the [authenticity] keys; validated against the benchmark, W10 section 3).
C5_DEFAULTS: Dict[str, float] = {
    "c5_min_coverage": 0.40,
    "c5_min_posterior": 0.90,
    "c5_min_direct_reads": 50,
    "c5_max_blank_fraction": 0.10,
    "c5_min_lines_for_t1": 3,
    "c5_cap_below_library": 4,
    "c5_cap_inconclusive": 3,
    "c5_cap_undamaged_library": 2,
}
#: extra c6 thresholds (the [authenticity] keys; the c5 thresholds/caps above are shared by c6). See the W24 report for the data.
C6_DEFAULTS: Dict[str, float] = {
    "c6_min_lines_for_t1": 5,
    "c6_min_robustness": 0.70,
    "c6_min_identity": 0.70,
    # T2 may carry ONE unmet line, but only Coverage and only a moderate shortfall: the Coverage spoke value must still be
    # >= this floor (the Coverage line itself needs c5_min_coverage = 0.40). Any other unmet line, a stacking warning or
    # a deeper coverage shortfall gives T3. 0 = any coverage shortfall is tolerated in T2 (other unmet lines still give T3).
    "c6_t2_min_coverage": 0.25,
}
# W91: stacking-warning / depth-evenness settings of the Coverage display value and the T2 rule (authenticity_spokes.COV_ADJUST_DEFAULTS).
C6_DEFAULTS.update(S.COV_ADJUST_DEFAULTS)
#: the switches among them: 0 when a file's recorded settings predate the keys (its stored C / tier were computed without them)
_W91_SWITCH_KEYS: Tuple[str, ...] = ("c6_stack_cov_penalty", "c6_even_penalty", "c6_stack_above_species_t2")
#: legacy keys of the [authenticity] section (still read when tier_scheme = "legacy").
LEGACY_DEFAULTS: Dict[str, float] = {
    "damage_tier1": 0.05, "damage_tier2": 0.02, "min_breadth": 0.05,
    "min_posterior": 0.75, "max_blank_fraction": 0.10,
}
#: [summary] keys that decide the unchanged T0 (flagged) rule.
T0_SUMMARY_DEFAULTS: Dict[str, float] = {
    "blank_rate_ratio_reject": 3.0, "blank_rate_ratio_min_blank_reads": 3.0,
}

#: badge / pch per tier. 0 = flagged under the old schemes (c5, legacy); 6 = flagged under c6. Same glyph.
BADGES = {1: "★", 2: "●", 3: "◆", 4: "▲", 5: "○", 0: "✕", 6: "✕"}
PCH = {1: 8, 2: 16, 3: 18, 4: 17, 5: 1, 0: 4, 6: 4}
#: tier numbers that mean "flagged" (0 in c5 / legacy files, 6 in c6 files)
FLAGGED_TIERS: Tuple[int, ...] = (0, 6)
FLAGGED_TIER_C6 = 6

#: display names of the c5 lines, in order
LINE_NAMES: Tuple[str, ...] = ("damage", "coverage", "posterior", "reads", "blank", "support", "stacking")
#: display names of the c6 lines, in order (mirror the spokes: Damage, Coverage, Posterior, Reads, Blank ctrl, Robustness, Identity; + eco)
C6_LINE_NAMES: Tuple[str, ...] = ("damage", "coverage", "posterior", "reads", "blank", "robustness", "identity", "eco")


def tier_scheme_from_config(config: Optional[Mapping[str, Any]]) -> str:
    """"c6" (default), "c5" or "legacy"; anything else raises ValueError (never a silent fallback)."""
    raw = ((config or {}).get("authenticity") or {}).get("tier_scheme", DEFAULT_TIER_SCHEME)
    s = str(raw or DEFAULT_TIER_SCHEME).strip().lower()
    if s not in TIER_SCHEMES:
        raise ValueError(f"Unrecognised [authenticity] tier_scheme {raw!r}; expected one of {TIER_SCHEMES}")
    return s


def c5_settings(config: Optional[Mapping[str, Any]]) -> Dict[str, float]:
    """Effective c5 thresholds: [authenticity] values over the code defaults."""
    a = (config or {}).get("authenticity") or {}
    out: Dict[str, float] = {}
    for k, d in C5_DEFAULTS.items():
        try:
            out[k] = type(d)(float(a.get(k, d)))
        except (TypeError, ValueError):
            out[k] = d
    return out


def c6_settings(config: Optional[Mapping[str, Any]]) -> Dict[str, float]:
    """Effective c6 thresholds: the (shared) c5 thresholds/caps plus the c6-only keys ([authenticity] over code defaults)."""
    a = (config or {}).get("authenticity") or {}
    out: Dict[str, float] = dict(c5_settings(config))
    for k, d in C6_DEFAULTS.items():
        try:
            out[k] = type(d)(float(a.get(k, d)))
        except (TypeError, ValueError):
            out[k] = d
    return out


def t0_settings(config: Optional[Mapping[str, Any]]) -> Dict[str, float]:
    s = (config or {}).get("summary") or {}
    out: Dict[str, float] = {}
    for k, d in T0_SUMMARY_DEFAULTS.items():
        try:
            out[k] = float(s.get(k, d))
        except (TypeError, ValueError):
            out[k] = d
    return out


def _flags_set(m: Mapping[str, Any]) -> set:
    f = m.get("flags") or ""
    if isinstance(f, (list, tuple, set, frozenset)):   # W41b (B4): GUI node dicts carry flags as a list
        return {str(x).strip() for x in f if str(x).strip()}
    return set(str(f).split(";")) if f else set()


def is_flagged(m: Mapping[str, Any], t0: Mapping[str, float]) -> bool:
    """The T0 rule (unchanged from the legacy tier)."""
    ratio_reject = t0["blank_rate_ratio_reject"]
    return bool(
        "user_contaminant" in _flags_set(m)
        or S._best(m, "blank_fraction") > 0.5
        or (ratio_reject > 0
            and S._best(m, "negative_weighted_reads") >= t0["blank_rate_ratio_min_blank_reads"]
            and S._best(m, "blank_rate_ratio") >= ratio_reject)
    )


def damage_line(m: Mapping[str, Any], ctx: "S.SpokeContext", st: Mapping[str, float]) -> Tuple[Optional[bool], Optional[int], str]:
    """(met, cap, state): the damage line (True/False/None) and the damage-gate cap tier (or None)."""
    _v, state, _info = S.a_damage_component(m, ctx)
    if state == "damaged":
        return True, None, state
    if state == "below_library":
        return False, int(st["c5_cap_below_library"]), state
    if state in ("inconclusive", "mixed"):
        return None, int(st["c5_cap_inconclusive"]), state
    # na / no_reference: damage cannot be judged for this taxon
    if ctx.udg_treatment in ("full", "partial", "half"):
        return None, int(st["c5_cap_undamaged_library"]), "udg_treated"
    if ctx.library_damaged is True:
        return None, int(st["c5_cap_inconclusive"]), state + "_in_damaged_library"
    return None, int(st["c5_cap_undamaged_library"]), "undamaged_library"


def blank_line(m: Mapping[str, Any], ctx: "S.SpokeContext", max_bf: float) -> Optional[bool]:
    """None without a blank control; else met = blank fraction <= max AND no blank veto on A."""
    if ctx.has_negative_control is not True:
        return None
    if S._best(m, "blank_fraction") > max_bf:
        return False
    v, info = S._blank_terms(m, ctx)
    if S.is_na(v):
        return True
    return S.blank_veto_cap(info, v) is None


def evaluate_c5(m: Mapping[str, Any], ctx: "S.SpokeContext", st: Mapping[str, float],
                t0: Mapping[str, float]) -> Dict[str, Any]:
    """The c5 evidence tier of one taxon-summary metrics mapping. Pure function (no mutation)."""
    d_met, cap, d_state = damage_line(m, ctx, st)
    cov = S._coverage_value(m)
    cv_met = None if S.is_na(cov) else bool(cov >= st["c5_min_coverage"])
    p_met = bool(S._best(m, "mean_posterior") >= st["c5_min_posterior"])
    r_met = bool(S._best(m, "direct_hard_reads") >= st["c5_min_direct_reads"])
    k_met = blank_line(m, ctx, st["c5_max_blank_fraction"])
    e_met: Optional[bool] = True if (S._flag(m, "eco_support") or S._flag(m, "pal_support") or S._flag(m, "fos_support")) else None
    stack = bool({"stacked_locus_warning", "high_ses_warning"} & _flags_set(m))
    s_met: Optional[bool] = False if stack else None
    states = [d_met, cv_met, p_met, r_met, k_met, e_met, s_met]
    assessable = [x for x in states if x is not None]
    met = sum(1 for x in assessable if x)
    unmet = len(assessable) - met
    n_ass = len(assessable)
    if is_flagged(m, t0):
        t = 0
    elif unmet == 0 and n_ass >= int(st["c5_min_lines_for_t1"]):
        t = 1
    elif unmet == 1 and met >= 2:
        t = 2
    elif unmet == 2 and met >= 1:
        t = 3
    elif met >= 1:
        t = 4
    else:
        t = 5
    cap_note = ""
    if t != 0 and cap is not None and t < cap:
        t = cap
        cap_note = f"{cap}:damage_{d_state}"
    word = {True: "met", False: "unmet", None: "na"}
    detail = ";".join(f"{n}={word[s]}" for n, s in zip(LINE_NAMES, states))
    detail += f";damage_state={d_state}"
    if cap_note:
        detail += f";cap={cap_note}"
    return {"tier": t, "met": met, "assessable": n_ass, "detail": detail,
            "lines": dict(zip(LINE_NAMES, states)), "damage_state": d_state, "cap_applied": bool(cap_note)}


def stack_warned(m: Mapping[str, Any], st: Optional[Mapping[str, float]] = None) -> bool:
    """True when a stacking warning applies to this row (the flags, optionally with the rank-aware threshold of ``st``)."""
    return S.stack_warning_active(m, st)


def coverage_line_c6(m: Mapping[str, Any], min_cov: float, st: Optional[Mapping[str, float]] = None,
                     ctx: Optional["S.SpokeContext"] = None) -> Optional[bool]:
    """c6 coverage line (stacking folded in): a stacking warning -> unmet; else the DISPLAYED Coverage value >= min
    (None without coordinates). The displayed value includes the depth-evenness factor and the stacking penalty."""
    if stack_warned(m, st):
        return False
    cov = S.coverage_display_value(m, ctx, st)
    return None if S.is_na(cov) else bool(cov >= min_cov)


def robustness_line(m: Mapping[str, Any], min_value: float) -> Optional[bool]:
    """Robustness spoke value >= min; None when the row carries neither entropy nor uniqueness (older files)."""
    has = any(k in m for k in ("mean_entropy", "mean_hit_uniqueness")) or any(
        any(k in (sm or {}) for k in ("mean_entropy", "mean_hit_uniqueness")) for sm in (m.get("by_sample") or {}).values())
    if not has:
        return None
    return bool(S._robustness_value(m) >= min_value)


def identity_line(value: float, m: Mapping[str, Any], min_value: float) -> Optional[bool]:
    """Identity spoke value >= min; assessable only at species rank (and below) and when the spoke is measurable."""
    # W41b (B3): same effective rank as the C score / identity_penalty_factor (an unranked node resolved to species counts as species)
    rank = str(m.get("unranked_effective_rank") or m.get("rank") or "").strip().lower()
    if rank not in S.C_IDN_RANKS or S.is_na(value):
        return None
    return bool(value >= min_value)


def eco_line(m: Mapping[str, Any], ctx: "S.SpokeContext") -> Optional[bool]:
    """Ecological plausibility line. met = supported (regional table, or the pollen / fossil support bonus);
    unmet = the plausibility step judged the taxon implausible; everything else (neutral, no record, not checked,
    no table) is not assessable and never held against the taxon."""
    support = S._flag(m, "eco_support") or S._flag(m, "pal_support") or S._flag(m, "fos_support")
    try:
        state = S.eco_context(m, ctx)[0]
    except Exception:  # pragma: no cover - defensive (eco_context imports relic_lca lazily)
        state = "supported" if support else "unknown"
    if support or state == "supported":
        return True
    if state == "implausible":
        return False
    return None


def t2_ok(m: Mapping[str, Any], states: List[Optional[bool]], unmet: int, met: int, st: Mapping[str, float],
          ctx: Optional["S.SpokeContext"] = None) -> bool:
    """c6 T2 test (W29, W91): at least three lines met and either nothing unmet, or exactly one unmet line that is Coverage with a
    MODERATE shortfall (displayed Coverage value >= c6_t2_min_coverage). A stacking warning excludes T2 at species rank and below;
    for a taxon ranked ABOVE species it does not (c6_stack_above_species_t2 = 1): the warning still makes the Coverage line unmet
    (so never T1) but the taxon can be T2 when that is its only unmet line and its displayed Coverage is still >= the floor.
    Every other unmet line or a deeper coverage shortfall is T3 at best."""
    if unmet > 1 or met < 3:
        return False
    if unmet == 0:
        return True
    bad = [nm for nm, s in zip(C6_LINE_NAMES, states) if s is False]
    if bad != ["coverage"]:
        return False
    _above_ok = float(st.get("c6_stack_above_species_t2", S.COV_ADJUST_DEFAULTS["c6_stack_above_species_t2"])) > 0
    if stack_warned(m, st) and not (_above_ok and S.is_above_species_rank(m)):
        return False
    cov = S.coverage_display_value(m, ctx, st)
    return (not S.is_na(cov)) and bool(cov >= float(st.get("c6_t2_min_coverage", 0.25)))


def evaluate_c6(m: Mapping[str, Any], ctx: "S.SpokeContext", st: Mapping[str, float],
                t0: Mapping[str, float]) -> Dict[str, Any]:
    """The c6 evidence tier of one taxon-summary metrics mapping (T1 strongest ... T5; flagged = T6). Pure function."""
    d_met, cap, d_state = damage_line(m, ctx, st)
    try:
        values, _infos = S._all(m, ctx)
        idn_val = values[S.SPOKE_NAMES.index("Identity")]
    except Exception:  # pragma: no cover - defensive
        idn_val = float("nan")
    states = [
        d_met,
        coverage_line_c6(m, st["c5_min_coverage"], st, ctx),
        bool(S._best(m, "mean_posterior") >= st["c5_min_posterior"]),
        bool(S._best(m, "direct_hard_reads") >= st["c5_min_direct_reads"]),
        blank_line(m, ctx, st["c5_max_blank_fraction"]),
        robustness_line(m, st["c6_min_robustness"]),
        identity_line(idn_val, m, st["c6_min_identity"]),
        eco_line(m, ctx),
    ]
    assessable = [x for x in states if x is not None]
    met = sum(1 for x in assessable if x)
    unmet = len(assessable) - met
    n_ass = len(assessable)
    if is_flagged(m, t0):
        t = FLAGGED_TIER_C6
    elif unmet == 0 and n_ass >= int(st["c6_min_lines_for_t1"]):
        t = 1
    elif t2_ok(m, states, unmet, met, st, ctx):
        t = 2
    elif unmet <= 2 and met >= 2:
        t = 3
    elif met >= 1:
        t = 4
    else:
        t = 5
    cap_note = ""
    if t != FLAGGED_TIER_C6 and cap is not None and t < cap:
        t = cap
        cap_note = f"{cap}:damage_{d_state}"
    word = {True: "met", False: "unmet", None: "na"}
    detail = ";".join(f"{n}={word[s]}" for n, s in zip(C6_LINE_NAMES, states))
    detail += f";damage_state={d_state}"
    if cap_note:
        detail += f";cap={cap_note}"
    return {"tier": t, "met": met, "assessable": n_ass, "detail": detail,
            "lines": dict(zip(C6_LINE_NAMES, states)), "damage_state": d_state, "cap_applied": bool(cap_note)}


# --------------------------------------------------------------------------------------------------------------------
# T1 guard (W210, 2026-12-01): a tier-assignment-only cap. A species-rank row that would be T1 is capped at T2 when
#   R02  its ecological-plausibility category is exactly "genus_only_neutral" (the regional / fossil table holds the
#        genus but no species-level record), or
#   R06b a same-family sister row of the SAME sample has >= c6_t1_guard_sister_ratio x the row's direct reads AND the
#        row's median fragment is >= c6_t1_guard_frag_diff_nt shorter than that sister's (the nearest-relative
#        substitution / damage-mimicry signature: the reads of a rare relative are short, those of the abundant sister
#        are not).
# Offline rule U7 of the W180 FP R&D (variants/W180_FP_RND/scripts/s03_counterfactuals.py); thresholds were chosen on the
# same benchmark rows (in-sample). It NEVER changes read assignments or any classification output: only
# authenticity_tier / badge / pch and the recorded reason (TaxonSummary.tier_guard_reason). Default ON, switch off with
# [authenticity] c6_t1_guard = false.
# --------------------------------------------------------------------------------------------------------------------
T1_GUARD_DEFAULTS: Dict[str, Any] = {
    "c6_t1_guard": True,
    "c6_t1_guard_r02": True,
    "c6_t1_guard_sister_ratio": 20.0,
    "c6_t1_guard_frag_diff_nt": 7.0,
}
#: [authenticity] keys of the guard that are pipeline_params-recorded
T1_GUARD_KEYS: Tuple[str, ...] = tuple(T1_GUARD_DEFAULTS)
#: ranks a sister row may have (as in the W180 analysis: the "low ranks")
_GUARD_SISTER_RANKS = frozenset({"species", "genus", "subspecies", "strain", "subgenus", "species group"})
#: ranks the guard applies to (a species-level call and below)
_GUARD_ROW_RANKS = frozenset({"species", "subspecies", "strain"})


def _as_bool(v: Any, default: bool) -> bool:
    if isinstance(v, bool):
        return v
    if v is None:
        return default
    if isinstance(v, (int, float)):
        return bool(v)
    s = str(v).strip().lower()
    if s in ("1", "true", "yes", "on"):
        return True
    if s in ("0", "false", "no", "off", ""):
        return False
    return default


def t1_guard_settings(config: Optional[Mapping[str, Any]]) -> Dict[str, Any]:
    """Effective T1-guard settings ([authenticity] over the code defaults; default ON)."""
    a = (config or {}).get("authenticity") or {}
    out: Dict[str, Any] = {}
    for k, d in T1_GUARD_DEFAULTS.items():
        v = a.get(k, d)
        if isinstance(d, bool):
            out[k] = _as_bool(v, d)
        else:
            try:
                out[k] = float(v)
            except (TypeError, ValueError):
                out[k] = d
    return out


def _pos_num(v: Any) -> Optional[float]:
    """A strictly positive finite number, else None (0.0 is the dataclass default = 'not recorded')."""
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if (math.isfinite(x) and x > 0) else None


def _row_get(r: Any, key: str, default: Any = None) -> Any:
    return r.get(key, default) if isinstance(r, Mapping) else getattr(r, key, default)


def t1_guard_reason(m: Mapping[str, Any], sister: Optional[Tuple[float, str, Optional[float]]],
                    settings: Mapping[str, Any]) -> str:
    """Pure function. The T1-guard reason ('' = the guard does not fire) for one taxon-summary mapping that is at tier 1.
    ``sister`` = (sister direct reads / this row's direct reads, sister name, sister median fragment length) for the
    most abundant non-nested same-family low-rank sister of the same sample, or None when there is none (or no taxonomy).
    Only a species-level row (species, subspecies, strain) is ever capped. Missing data never fires the guard: R02 needs the
    category to be exactly 'genus_only_neutral' (so a run without plausibility, '' / not checked, is never capped) and R06b
    needs both median fragment lengths recorded (> 0) and a sister."""
    if not settings.get("c6_t1_guard", True):
        return ""
    rank = str(m.get("unranked_effective_rank") or m.get("rank") or "").strip().lower()
    if rank not in _GUARD_ROW_RANKS:
        return ""
    name = str(m.get("name") or "this taxon")
    if settings.get("c6_t1_guard_r02", True) and str(m.get("plausibility_category") or "").strip().lower() == "genus_only_neutral":
        return (f"no species-level regional or fossil record for {name} (only genus-level evidence), "
                "so a nearest-relative substitution cannot be ruled out")
    if sister is not None and float(settings.get("c6_t1_guard_sister_ratio", 20.0)) > 0:
        ratio, sname, smfl = sister
        mfl = _pos_num(m.get("median_frag_len"))
        smfl = _pos_num(smfl)
        if (mfl is not None and smfl is not None and ratio >= float(settings.get("c6_t1_guard_sister_ratio", 20.0))
                and (smfl - mfl) >= float(settings.get("c6_t1_guard_frag_diff_nt", 7.0))):
            return (f"the same-family sister {sname} has {ratio:.0f}x the reads and longer fragments (median {smfl:.0f} vs "
                    f"{mfl:.0f} nt): possible nearest-relative substitution")
    return ""


def t1_guard_sisters(rows: List[Any], taxonomy: Any, candidates: Optional[set] = None) -> Dict[Tuple[str, str], Tuple[float, str, Optional[float]]]:
    """For each (sample_id, taxid) in ``candidates`` (default: every low-rank row with direct reads) find the most abundant
    non-nested same-family sister among the SAME sample's low-rank rows (any tier): {(sample, taxid): (ratio, name, median
    fragment)}. ``ratio`` = sister direct reads / the row's direct reads; the family is the taxonomy ancestor of rank 'family'
    exactly. Rows without a family, without direct reads, or when ``taxonomy`` is None produce no entry."""
    out: Dict[Tuple[str, str], Tuple[float, str, Optional[float]]] = {}
    if taxonomy is None:
        return out
    by_fam: Dict[Tuple[str, str], List[Tuple[Any, str, float, set]]] = {}
    fam_cache: Dict[str, str] = {}
    lin_cache: Dict[str, set] = {}

    def lineage_set(tid: str) -> set:
        if tid not in lin_cache:
            try:
                lin_cache[tid] = set(taxonomy.lineage(tid))
            except Exception:
                lin_cache[tid] = set()
        return lin_cache[tid]

    def family_of(tid: str) -> str:
        if tid not in fam_cache:
            try:
                fam_cache[tid] = str(taxonomy.ranked_ancestor(tid, ("family",)) or "")
            except Exception:
                fam_cache[tid] = ""
        return fam_cache[tid]

    for r in rows:
        if _row_get(r, "is_negative_control", False) in (True, "True", "true", 1):
            continue
        if str(_row_get(r, "rank", "")).strip().lower() not in _GUARD_SISTER_RANKS:
            continue
        direct = _pos_num(_row_get(r, "direct_hard_reads"))
        if direct is None:
            continue
        tid = str(_row_get(r, "taxid"))
        fam = family_of(tid)
        if not fam:
            continue
        by_fam.setdefault((str(_row_get(r, "sample_id")), fam), []).append((r, tid, direct, lineage_set(tid)))
    for (sid, _fam), members in by_fam.items():
        for r, tid, direct, lin in members:
            if candidates is not None and (sid, tid) not in candidates:
                continue
            best = None
            for o, otid, odirect, olin in members:
                if otid == tid or otid in lin or tid in olin:
                    continue  # itself or nested
                if best is None or odirect > best[2]:
                    best = (o, otid, odirect)
            if best is not None:
                mfl = _row_get(best[0], "median_frag_len")
                out[(sid, tid)] = (best[2] / direct, str(_row_get(best[0], "name", best[1])), _pos_num(mfl))
    return out


def apply_t1_guard(rows: List[Any], config: Optional[Mapping[str, Any]], taxonomy: Any = None,
                   skip_samples: Optional[set] = None) -> int:
    """Cap guarded T1 species rows at T2 in place (authenticity_tier / badge / pch) and record the reason in
    ``tier_guard_reason`` (every row gets the field; '' when the guard did not fire). Idempotent given freshly computed tiers.
    Returns the number of rows capped. c6 scheme only (the caller checks)."""
    st = t1_guard_settings(config)
    for r in rows:
        r.tier_guard_reason = ""
    if not st["c6_t1_guard"]:
        return 0
    skip = skip_samples or set()
    t1 = [r for r in rows if str(r.sample_id) not in skip and not getattr(r, "is_negative_control", False)
          and int(getattr(r, "authenticity_tier", 0) or 0) == 1
          and str(getattr(r, "rank", "")).strip().lower() in _GUARD_ROW_RANKS]
    if not t1:
        return 0
    cands = {(str(r.sample_id), str(r.taxid)) for r in t1}
    sisters = t1_guard_sisters(rows, taxonomy, cands) if st["c6_t1_guard_sister_ratio"] > 0 else {}
    n = 0
    for r in t1:
        why = t1_guard_reason(r.__dict__, sisters.get((str(r.sample_id), str(r.taxid))), st)
        if why:
            r.authenticity_tier = 2
            r.authenticity_badge = BADGES[2]
            r.authenticity_tier_pch = PCH[2]
            r.tier_guard_reason = why
            n += 1
    return n


def apply_config_to_contexts(ctx_by_sample: Mapping[str, "S.SpokeContext"], config: Optional[Mapping[str, Any]]) -> None:
    """Record the run's Coverage-adjustment settings ([authenticity] keys, W91) on each SpokeContext so the displayed Coverage
    value (and so C) uses exactly the settings the tier used. In place; a ``None`` config leaves the contexts unchanged."""
    if config is None:
        return
    st = c6_settings(config)
    cfg = {k: float(st[k]) for k in S.COV_ADJUST_DEFAULTS}
    for ctx in ctx_by_sample.values():
        ctx.stack_cfg = dict(cfg)


def _contexts(rows: List[Any], alignment_mode: Any, udg_by_sample: Mapping[str, str], negative: set,
              regional_provided: Any) -> Dict[str, "S.SpokeContext"]:
    by_s: Dict[str, List[Dict[str, Any]]] = {}
    for r in rows:
        by_s.setdefault(str(r.sample_id), []).append(r.__dict__)
    out: Dict[str, S.SpokeContext] = {}
    for sid, rs in by_s.items():
        root = next((r for r in rs if str(r.get("taxid")) == "1"), None)
        out[sid] = S.make_context(
            alignment_mode=alignment_mode, udg_treatment=(udg_by_sample or {}).get(sid),
            has_negative_control=bool(negative), library_metrics=root, library_rows=rs,
            regional_provided=regional_provided)
    return out


def annotate_evidence_tiers(
    rows: Iterable[Any],
    config: Optional[Mapping[str, Any]] = None,
    negative_samples: Optional[Iterable[str]] = None,
    sample_udg_treatment: Optional[Mapping[str, str]] = None,
    regional_provided: Any = None,
    alignment_mode: Any = None,
    ctx_by_sample: Optional[Mapping[str, "S.SpokeContext"]] = None,
    taxonomy: Any = None,
) -> str:
    """Set authenticity_tier / badge / pch / n_support_lines and the tier_* fields of TaxonSummary
    rows in place for the configured scheme; return the scheme. Idempotent. The legacy tier is
    left untouched (and stays in authenticity_tier_legacy). Display only. ``taxonomy`` (optional) lets the c6 T1 guard find
    same-family sisters (its R06b part); without it only the plausibility part (R02) can fire."""
    scheme = tier_scheme_from_config(config)
    rows = list(rows)
    if scheme == "legacy":
        return scheme
    neg = {str(x) for x in (negative_samples or [])}
    st = c6_settings(config) if scheme == "c6" else c5_settings(config)
    evaluate = evaluate_c6 if scheme == "c6" else evaluate_c5
    t0 = t0_settings(config)
    ctxs = dict(ctx_by_sample) if ctx_by_sample is not None else _contexts(
        rows, alignment_mode, sample_udg_treatment or {}, neg, regional_provided)
    apply_config_to_contexts(ctxs, config)
    for r in rows:
        if str(r.sample_id) in neg or getattr(r, "is_negative_control", False):
            continue  # blank rows keep the neutral tier 5 set by summarize_assignments
        ctx = ctxs.get(str(r.sample_id)) or S.SpokeContext()
        res = evaluate(r.__dict__, ctx, st, t0)
        t = res["tier"]
        r.authenticity_tier = t
        r.authenticity_badge = BADGES[t]
        r.authenticity_tier_pch = PCH[t]
        r.n_support_lines = res["met"]
        r.tier_scheme = scheme
        r.tier_lines_met = res["met"]
        r.tier_lines_assessable = res["assessable"]
        r.tier_lines_detail = res["detail"]
        r.tier_guard_reason = ""
    if scheme == "c6":
        # T1 guard (default on; tier assignment only): the taxonomy is needed only for its sister (R06b) part
        apply_t1_guard([r for r in rows if str(r.sample_id) not in neg], config, taxonomy, skip_samples=neg)
    return scheme


def tier_params_for_record(config: Optional[Mapping[str, Any]]) -> Dict[str, str]:
    """Effective tier-relevant config values as flat strings for the .fillet pipeline_params table
    (stage 'classify'), so popups/tooltips quote the thresholds the run really used."""
    a = (config or {}).get("authenticity") or {}
    out: Dict[str, str] = {"authenticity_tier_scheme": tier_scheme_from_config(config)}
    for k, v in c6_settings(config).items():
        out[f"authenticity_{k}"] = str(v)
    for k, d in LEGACY_DEFAULTS.items():
        out[f"authenticity_{k}"] = str(a.get(k, d))
    for k, v in t0_settings(config).items():
        out[f"summary_{k}"] = str(v)
    s = (config or {}).get("summary") or {}
    out["summary_eco_support_min_tier"] = str(s.get("eco_support_min_tier", "") or "")
    for k, v in t1_guard_settings(config).items():
        out[f"authenticity_{k}"] = ("1" if v else "0") if isinstance(v, bool) else str(v)
    return out


def thresholds_from_params(params: Optional[Mapping[str, Any]]) -> Dict[str, Any]:
    """Inverse of tier_params_for_record for a pipeline_params mapping: {scheme, c5 thresholds, legacy
    thresholds}; missing keys fall back to the shipped defaults (older files -> legacy scheme)."""
    p = params or {}
    scheme = str(p.get("authenticity_tier_scheme") or "").strip().lower()
    recorded = scheme in TIER_SCHEMES
    out: Dict[str, Any] = {"tier_scheme": scheme if recorded else "legacy", "recorded": recorded}
    for k, d in list(C5_DEFAULTS.items()) + list(C6_DEFAULTS.items()) + list(LEGACY_DEFAULTS.items()):
        # W91: a file that recorded other settings but not the Coverage-adjustment switches predates them: switches OFF
        if k in _W91_SWITCH_KEYS and p and f"authenticity_{k}" not in p:
            d = 0.0
        try:
            out[k] = type(d)(float(p.get(f"authenticity_{k}", d)))
        except (TypeError, ValueError):
            out[k] = d
    # W210: the T1 guard settings the run used; a file that recorded other settings but not the guard keys predates it: OFF
    for k, d in T1_GUARD_DEFAULTS.items():
        raw = p.get(f"authenticity_{k}")
        if isinstance(d, bool):
            out[k] = _as_bool(raw, False if (p and raw is None) else d)
        else:
            try:
                out[k] = float(raw) if raw is not None else d
            except (TypeError, ValueError):
                out[k] = d
    # W41b (B6): the T0/T6 flag-rule numbers the run really used, so the flagged wording is not hard-coded
    for k, d in T0_SUMMARY_DEFAULTS.items():
        try:
            out[f"summary_{k}"] = float(p.get(f"summary_{k}", d))
        except (TypeError, ValueError):
            out[f"summary_{k}"] = d
    return out
