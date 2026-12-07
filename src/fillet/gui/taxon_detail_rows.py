"""Row models for the Taxon details panel (display only, no Qt).

Everything here is derived from a node's stored metrics through the shared helpers in
:mod:`fillet.authenticity_spokes` (spoke values, tier reason, blank-control terms), so the panel can never show a
different number from the RELIC chart. A row whose value is absent from the stored metrics is simply not returned.
"""
from __future__ import annotations

from typing import Any, Dict, List, Mapping, Optional, Tuple

from .. import user_tier as _ut
from ..authenticity_spokes import (
    SPOKE_NAMES, SPOKE_SHORT, SpokeContext, is_na, spoke_panel, tier_reason_text, zone_for,
)

# Row = (label, value text, tooltip)
Row = Tuple[str, str, str]

#: zone name -> display colour (the spider chart's own palette, authenticity_spokes.zone_for names)
ZONE_HEX = {"green": "#2ecc71", "yellow_green": "#8bc34a", "yellow": "#f1c40f", "orange": "#e67e22", "red": "#e03838"}
NA_HEX = "#7c8a98"


def _f(m: Mapping[str, Any], key: str) -> Optional[float]:
    """Float value of ``m[key]`` or None when the key is absent / not numeric."""
    v = m.get(key)
    if v is None or isinstance(v, bool):
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


# ── numeric spoke strip ────────────────────────────────────────────────────────────────────────────────────────

def spoke_strip(m: Optional[Mapping[str, Any]], ctx: Optional[SpokeContext] = None) -> List[Dict[str, Any]]:
    """The seven spoke values in chart order: [{short, name, text, colour, tip}]. Values and zones are exactly the RELIC
    chart's (``spoke_panel``); an N/A spoke reads 'N/A' in grey."""
    panel = spoke_panel(dict(m or {}), ctx)
    out: List[Dict[str, Any]] = []
    for short, name, v, lab in zip(SPOKE_SHORT, SPOKE_NAMES, panel.values, panel.labels):
        if is_na(v):
            why = panel.na_reasons.get(name, "")
            out.append(dict(short=short, name=name, text="N/A", colour=NA_HEX,
                            tip=f"{name}: N/A" + (f" ({why})" if why else "") + ". Not measurable for this taxon."))
        else:
            out.append(dict(short=short, name=name, text=f"{v:.2f}", colour=ZONE_HEX[zone_for(v)],
                            tip=f"{name}: {v:.2f} on the chart's 0-1 scale ({lab}). Zones: red <0.2, orange <0.4, "
                                f"yellow <0.6, yellow-green <0.8, green >=0.8."))
    return out


# ── tier row text + reason ─────────────────────────────────────────────────────────────────────────────────────

def tier_text(tier: int, glyph: str, m: Mapping[str, Any], fraction: str) -> str:
    """'<glyph>  tier 6 (user-set; computed T2)  (n/N lines)' -- the same user-set wording as the Data tab."""
    eff, comp, usr = _ut.tier_info(dict(m))
    t = f"{glyph}  tier {tier}"
    if usr:
        t += f" (user-set; computed {'T' + str(comp) if comp is not None else 'no tier'})"
    return f"{t}  ({fraction} lines)"


def tier_why(m: Mapping[str, Any], ctx: Optional[SpokeContext] = None) -> str:
    """Visible reason text for the tier row ('capped at T2: ...', 'unmet: ...', T1-guard reason). For a user-set T6 the
    reason is that of the COMPUTED tier, prefixed 'computed T2:'. '' when there is nothing to say (tier 1, flagged,
    blank control, other scheme)."""
    m = dict(m or {})
    eff, comp, usr = _ut.tier_info(m)
    if usr:
        if comp is None:
            return ""
        why = tier_reason_text(dict(m, authenticity_tier=comp), ctx)
        return f"computed T{comp}: {why}" if why else ""
    return tier_reason_text(m, ctx)


# ── conflicted fraction ────────────────────────────────────────────────────────────────────────────────────────

def has_direct_reads(m: Mapping[str, Any], inferred_direct: int) -> bool:
    """True when the node has reads assigned directly to it. A stored ``direct_hard_reads`` (even 0) is authoritative:
    windows_rank_promote zeroes it (relic_lca.py:7008) but leaves direct_conflicted_fraction at its old value, so a
    stale 1.0 must not be shown for a node with no direct reads."""
    if m.get("direct_hard_reads") is not None:
        return int(m.get("direct_hard_reads") or 0) > 0
    return inferred_direct > 0


def conflicted_fraction_text(m: Mapping[str, Any], inferred_direct: int) -> str:
    """'' = no row; '-' = node has no direct reads (fraction undefined); else '37.0%' (+ '  [~]' at >=50%)."""
    dcf = float(m.get("direct_conflicted_fraction") or 0.0)
    if not has_direct_reads(m, inferred_direct):
        return "-" if dcf > 0.0 else ""
    if dcf <= 0.0:
        return ""
    return f"{dcf:.1%}" + ("  [~]" if dcf >= 0.50 else "")


# ── plausibility ───────────────────────────────────────────────────────────────────────────────────────────────

def eco_state_text(m: Mapping[str, Any]) -> str:
    """'yes' (on the regional list), 'checked: no', 'not checked', or '' when the file does not record eco_checked."""
    if m.get("eco_support"):
        return "yes"
    if "eco_checked" not in m:
        return ""
    return "checked: no (not on the regional list)" if m.get("eco_checked") else "not checked (no regional data for this group)"


def _pretty(s: str) -> str:
    return s.replace("_", " ").strip()


# ── groups of extra rows ───────────────────────────────────────────────────────────────────────────────────────

def extra_groups(m: Mapping[str, Any], ctx: Optional[SpokeContext] = None) -> List[Tuple[str, str, List[Row]]]:
    """[(section title, section tooltip, rows)] for the measures that help interpret a call. Rows whose value is absent
    from the stored metrics are left out; a group with no rows is left out."""
    m = dict(m or {})
    groups: List[Tuple[str, str, List[Row]]] = []

    # reads and alignment
    rows: List[Row] = []
    pid = _f(m, "mean_pident")
    if pid:
        rows.append(("Mean identity (%)", f"{pid:.2f}",
                     "Mean percent identity of this taxon's reads to their best reference (raw, before the Identity spoke's damage "
                     "correction). A low value on a species-level call suggests the true species is missing from the database."))
    qc = _f(m, "mean_qcov")
    if qc:
        rows.append(("Mean query cover", f"{qc * 100:.1f}%",
                     "Mean share of each read that aligned (query coverage). Low values mean only part of the reads matched."))
    mf = _f(m, "median_frag_len")
    if mf:
        rows.append(("Median frag. (bp)", f"{mf:.0f}",
                     "Median length of this taxon's direct reads. Ancient DNA is short (often 35-60 bp); a long median "
                     "points to modern DNA. Also the length the T1 guard checks."))
    ent = _f(m, "mean_entropy")
    if ent is not None and (m.get("hard_reads") or 0):
        rows.append(("Mean entropy", f"{ent:.2f}",
                     "Mean per-read entropy of the candidate-taxon scores (Robustness spoke input): low = the reads point to "
                     "one taxon, high = they fit many taxa about equally."))
    uq = _f(m, "mean_hit_uniqueness")
    if uq is not None and (m.get("hard_reads") or 0) and uq != 1.0:
        rows.append(("Hit uniqueness", f"{uq:.3f}",
                     "Mean uniqueness of this taxon's best hits in the reference database (1 = every hit is unique to this "
                     "taxon; lower = shared with other taxa)."))
    if rows:
        groups.append(("Reads and alignment", "Identity, fragment length and hit ambiguity of the reads behind this call.", rows))

    # evenness
    rows = []
    ss = str(m.get("stacking_status") or "").strip()
    if ss:
        rows.append(("Stacking status", _pretty(ss),
                     "The pile-up check's verdict for this taxon (stack concentration, stack excess score and windows per "
                     "reference). A stacking warning caps the Coverage spoke and the evidence tier."))
    gini = _f(m, "coverage_gini")
    if gini is not None and (m.get("evidence_reads") or 0):
        rows.append(("Coverage Gini", f"{gini:.3f}",
                     "Inequality of read depth across the reference windows: 0 = perfectly even, 1 = all reads in one place. "
                     "High values together with few covered windows indicate a pile-up."))
    if rows:
        groups.append(("Coverage evenness", "How evenly the reads are spread over the reference.", rows))

    # damage background
    rows = []
    ict = _f(m, "interior_ct_rate")
    if ict:
        rows.append(("Interior C→T (%)", f"{ict * 100:.2f}",
                     "C→T rate at interior read positions (11-20), the background the terminal damage peak must exceed. A "
                     "peak is only meaningful relative to this."))
    iga = _f(m, "interior_ga_rate")
    if iga:
        rows.append(("Interior G→A (%)", f"{iga * 100:.2f}",
                     "G→A rate at interior read positions (11-20): the background for the 3' damage peak."))
    if rows:
        groups.append(("Damage background", "Interior (undamaged-position) substitution rates: the baseline for the Peak rows.", rows))

    # plausibility
    rows = []
    cat = str(m.get("plausibility_category") or "").strip()
    if cat:
        rows.append(("Plausibility", _pretty(cat),
                     "Category assigned by the ecological-plausibility check (regional occurrence / fossil record). Context "
                     "only: it never changes the spokes or the tier."))
    eco = eco_state_text(m)
    if eco:
        rows.append(("Eco support", eco,
                     "yes = this taxon (or an ancestor) is on the regional reference list. checked: no = the group was "
                     "checked against the list and is absent from it. not checked = no regional data covers this group, so "
                     "absence says nothing."))
    w = _f(m, "eco_implausibility_weight")
    if m.get("eco_implausibility_flag") or (w is not None and w < 1.0):
        rows.append(("Plausibility weight",
                     (f"{w:.2f}" if w is not None else "flagged") + ("  (flagged implausible here)" if m.get("eco_implausibility_flag") else ""),
                     "Graduated plausibility-gate weight (1 = no penalty, lower = more implausible for the region)."))
    if m.get("organelle_gap_flag"):
        rows.append(("Organelle gap", "flagged",
                     "Reads of this taxon match only organelle references while the nuclear genome is expected: possible gap flagged."))
    rev = str(m.get("plausibility_review") or "").strip()
    if rev:
        rows.append(("Plausibility review", _pretty(rev), "Reviewer note recorded by the plausibility check."))
    if rows:
        groups.append(("Plausibility", "Regional / palaeo plausibility context for this taxon.", rows))
    return groups


def blank_rows(m: Mapping[str, Any], ctx: Optional[SpokeContext] = None) -> List[Row]:
    """Blank-control rows: the blank fraction (share of weighted reads also in blanks) and, when the Blank ctrl spoke is
    scored, the blank/sample RATE RATIO the spoke is actually built on."""
    m = dict(m or {})
    rows: List[Row] = [("Blank fraction", f"{float(m.get('blank_fraction') or 0):.4f}", "")]
    panel = spoke_panel(m, ctx)
    bi = panel.details.get("Blank ctrl", {})
    if not is_na(panel.values[SPOKE_NAMES.index("Blank ctrl")]) and bi.get("ratio") is not None:
        r = float(bi["ratio"])
        txt = f"{r:.3g}"
        if bi.get("neg_reads"):
            txt += f"  ({float(bi['neg_reads']):.1f} blank reads)"
        if bi.get("approx"):
            txt += "  (derived from blank fraction)"
        rows.append(("Blank rate ratio", txt, ""))
    return rows
