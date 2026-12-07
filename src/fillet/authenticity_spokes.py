"""authenticity_spokes -- shared, Qt-free authenticity-spoke normalisation and the C/A scores.

Single source of truth for the 7-spoke [Damage, Coverage, Posterior, Reads, Blank ctrl,
Robustness, Identity] RELIC display used by BOTH the GUI's spider chart (gui/spider_widget.py,
the tree mini-glyphs) and the static per-taxon panel in damage_plots.py. Neither renderer
computes or overrides a spoke or a score: they call spoke_panel(m, ctx) and draw what comes
back, so the PDF and the GUI always show identical numbers.

DISPLAY-ONLY. Nothing here feeds a classifier gate: composite_authenticity (v1) /
composite_authenticity_v2 and their thresholds are untouched in relic_lca.py. The v4 C/A
redesign (2026-11-25) replaced the single blended "RELIC Score" by two scores:
- C (classification quality) = weighted geometric mean of Coverage, Reads (1), Posterior,
  Robustness (0.5), times a penalty-only Identity factor at species rank and below;
- A (authenticity) = geometric mean of the per-taxon Damage component and the evidence-weighted
  Blank component (a dash when neither is assessable, never 1.0);
- an ecological-context badge (never blended into C or A).
The gate composite is shown only in the tooltip / legend / exports (gate_composite_text).

Each spoke makes ONE claim (see SPOKE_DOCS, the single source for tooltip, PDF legend and
manual text); N/A (NaN) is a first-class state. Callers must test math.isnan before
zone_for.

Do not confuse these with TAS (Taxonomic Accuracy Score), a benchmark-only metric
needing ground truth.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Dict, List, Mapping, Optional, Tuple

SPOKE_NAMES: List[str] = [
    "Damage", "Coverage", "Posterior", "Reads", "Blank ctrl", "Robustness", "Identity",
]
SPOKE_SHORT: List[str] = ["Dmg", "Cov", "Post", "Rds", "Blk", "Rob", "Idn"]

# 5-zone colour system (quintiles of the normalised [0, 1] spoke value),
# applied uniformly to every spoke AND the C/A ring arcs.
ZONE_NAMES: List[str] = ["red", "orange", "yellow", "yellow_green", "green"]

NAN = float("nan")


def is_na(v: Any) -> bool:
    return isinstance(v, float) and math.isnan(v)


def zone_for(v: float) -> str:
    """Return one of ZONE_NAMES for a normalised [0, 1] spoke/score value."""
    if v >= 0.8:
        return "green"
    if v >= 0.6:
        return "yellow_green"
    if v >= 0.4:
        return "yellow"
    if v >= 0.2:
        return "orange"
    return "red"


def tier_rank(tier: Optional[int]) -> float:
    """Map an authenticity_tier (1=best ... 5=weakest real evidence; flagged/rejected = 6
    under scheme c6, 0 under the older schemes c5/legacy -- see relic_lca.py's
    summarize_assignments() and evidence_tier.py: an override that preempts the normal
    evidence scoring) to an ordinal rank where SMALLER is always better.

    Tier 0 (old schemes) is NOT "better than" tiers 1-5 just because 0 is numerically
    smallest -- it's the worst possible classification (tier 6 of c6 is already the
    largest number). Comparing raw tier
    numbers directly (0 < 1 < ... < 5) silently lets a flagged/rejected tier
    win any "pick the best/lowest tier across samples" aggregation, or pass
    any "tier <= threshold" support filter meant to admit only confident
    calls. Use this wherever tiers are compared/min()'d/sorted, instead of
    the raw tier value -- this exact bug recurred independently in
    tree_graphics.py, spider_widget.py, and viewer_sqlite.py before being
    consolidated here.
    """
    if tier is None:
        return float("inf")
    return float("inf") if tier == 0 else float(tier)


def worst_sample_tier_and_badge(by_sample: Mapping[str, Any]) -> Tuple[Optional[int], str]:
    """Worst evidence tier across a node's per-sample metrics (ranked by
    tier_rank(), so tier 0 = flagged/rejected is the worst) and the badge of
    a sample holding THAT tier. Worst-wins, like confidence_tier, so a taxon
    flagged or weak in any sample never shows another sample's better tier.
    The badge is derived from the tier, so taking it from whichever sample
    happens to come first could pair one sample's tier with another's badge.
    Samples without a tier, and negative-control samples (flagged
    is_negative_control), are ignored."""
    tiers = [
        (int(sm["authenticity_tier"]), str(sm.get("authenticity_badge") or ""))
        for sm in (s or {} for s in by_sample.values())
        if sm.get("authenticity_tier") is not None and not sm.get("is_negative_control")
    ]
    if not tiers:
        return None, ""
    worst = max((t for t, _ in tiers), key=tier_rank)
    badge = next((b for t, b in tiers if t == worst and b), "")
    return worst, badge


# ── named calibration constants (v1 starting points; calibrated on simulations) ──
# Damage: piecewise-linear map of the EXCESS terminal rate (95% Wilson lower
# bound minus interior background) -> [0, 1]. Local alignment clips terminal
# mismatches, so damaged sims pool at only ~0.02 under -T 0 and need lower knots.
DMG_KNOTS: Dict[str, List[Tuple[float, float]]] = {
    "whole_read": [(0.0, 0.0), (0.02, 0.4), (0.05, 0.8), (0.15, 1.0)],
    "local": [(0.0, 0.0), (0.005, 0.4), (0.015, 0.8), (0.04, 1.0)],
}
DMG_BG_DEFAULT: Dict[str, float] = {"whole_read": 0.01, "local": 0.005}
DMG_MIN_OBS = 20                  # fewer terminal reference-C/G observations -> N/A
DMG_Z = 1.645                     # one-sided 95% Wilson lower bound
OBS_PER_READ_PER_TERMINUS = 1.0   # legacy n approximation (conservative)
# W34: file without stored terminal counts / interior background (older .fillet). The Damage
# spoke and A use the stored pooled rate with (a) an assumed background raised by the taxon's
# divergence, (b) a stricter taxon threshold (APPROX_DAMAGED_MARGIN x the stored-count one) and
# (c) the library excess reference (the library must itself be damaged) -- see a_damage_component.
APPROX_BG_DIVERGENCE_FRAC = 0.4
APPROX_DAMAGED_MARGIN = 2.0
# Identity: damage correction + scale.
IDN_TAIL = 1.6                    # positions 6+ also carry damage
IDN_LEGACY_C = 4.0                # legacy form: excess mismatches per read per unit excess rate
IDN_FLOOR_PCT = 95.0              # corrected identity at which the spoke is 0
IDN_SPAN_PCT = 4.5                # ... and 99.5% -> 1.0
IDN_QCOV_FULL = 0.9               # qcov discount only bites below this
IDN_DEFAULT_FRAG_LEN = 50.0
# Posterior / Reads / Blank scales.
POST_FLOOR = 0.80
READS_HALF = 2.0                  # value = log10(n / READS_HALF) / log10(READS_FULL)
READS_FULL = 2500.0
BLANK_FULL_LOG10 = 2.0            # r = 0.01 -> 1.0, 0.1 -> 0.5, 1 -> 0
# RELIC display score: weighted GEOMETRIC mean of the measurable spokes.
RELIC_WEIGHTS: Dict[str, float] = {
    "Damage": 1.0, "Coverage": 1.0, "Reads": 1.0, "Blank ctrl": 1.0,
    "Posterior": 0.5, "Robustness": 0.5, "Identity": 0.0,
}
RELIC_FLOOR = 0.05
# Wedge geometry shared by the PDF and the GUI: a true value (incl. 0) is drawn at
# max(WEDGE_MIN_FRAC, value) of the radius (a visible sliver at the base); a genuinely
# missing value (NaN) is a dashed outlined ghost wedge at WEDGE_NA_GHOST_FRAC.
WEDGE_MIN_FRAC = 0.06
WEDGE_NA_GHOST_FRAC = 1.0
NOT_SCORED_SUFFIX = " (not judged)"
# A library whose own excess damage is below this is "undamaged": Damage then
# is left out of A and the wedge is drawn grey/hatched ("not scored").
LIB_DAMAGED_EXCESS: Dict[str, float] = {"whole_read": 0.02, "local": 0.005}
# Taxon excess below this fraction of the library's excess -> amber note.
BELOW_LIBRARY_FRACTION = 0.5
# Blank-enriched veto: when the taxon is at least as abundant (per read) in a
# blank control as in the sample (rate ratio >= 1, Blank spoke value 0) the
# RELIC display score is capped at the top of the orange band.
BLANK_ENRICHED_CAP = 0.39
# ── RELIC C/A two-score redesign (v4, 2026-11-25; DISPLAY ONLY) ──────────────
# C = classification quality, A = authenticity, plus an ecological-context badge.
# None of this feeds a gate; composite_authenticity (v1/v2) is untouched.
SPOKE_DISPLAY_ORDER: List[str] = [
    "Damage", "Blank ctrl", "Coverage", "Reads", "Posterior", "Robustness", "Identity",
]
SPOKE_GROUP: Dict[str, str] = {
    "Damage": "A", "Blank ctrl": "A", "Coverage": "C", "Reads": "C",
    "Posterior": "C", "Robustness": "C", "Identity": "C",
}
GROUP_GAP_DEG: Dict[str, float] = {"pdf": 6.0, "gui": 8.0, "glyph": 10.0}
C_WEIGHTS: Dict[str, float] = {"Coverage": 1.0, "Reads": 1.0, "Posterior": 0.5, "Robustness": 0.5}
C_FLOOR = 0.05
C_IDN_KNEE = 0.6
C_IDN_EXP = 0.5 / 3.5
C_IDN_RANKS = {"species", "subspecies", "strain", "isolate", "varietas", "forma"}
A_WEIGHTS: Dict[str, float] = {"Damage": 1.0, "Blank ctrl": 1.0}
A_FLOOR = 0.05
A_BLANK_VETO_CAP = 0.19
TAXON_DAMAGED_EXCESS: Dict[str, float] = {"whole_read": 0.02, "local": 0.005}   # = LIB_DAMAGED_EXCESS
REF_K = 2
REF_MIN_OBS = 500
REF_RANKS = {"species"}
A_DAMAGE_HALF_UDG = "na"
# Evidence-weighted blank component (owner amendment 4): the Blank spoke value and the
# A veto both depend on HOW MANY blank reads support the ratio, not on the ratio alone.
#   r_lo  = r * exp(-BLANK_Z * sqrt(1/(b+.5) + 1/(s+.5)))   (one-sided ~90% lower bound on
#           the blank-vs-sample per-read rate ratio; b = blank reads, s = sample reads)
#   e     = b / (b + BLANK_EVID_K)                           (evidence weight in [0, 1))
#   log10 r_eff = e * log10(r_lo) + (1 - e) * BLANK_PRIOR_LOG10     (shrink to a neutral prior r = 0.1)
#   Blank spoke value = clamp(-log10(r_eff) / BLANK_FULL_LOG10)
#   veto (A capped red): weight = ramp(b: 5 -> 20) * ramp(r_lo: 1 -> 2), cap = 0.19 + 0.81*(1-weight).
# When the blank-count FIELD is absent (legacy files) the old ratio-only behaviour applies
# (a present zero count is NOT legacy).
BLANK_Z = 1.2816
BLANK_EVID_K = 8.0
BLANK_PRIOR_LOG10 = -1.0
BLANK_VETO_B_LO = 5.0
BLANK_VETO_B_HI = 20.0
# Veto also ramps with the lower-bound ratio: none at r_lo <= BLANK_VETO_R_LO, full at >= _R_HI
# (multiplied with the read-count ramp), so A has no step at the r_lo = 1 boundary.
BLANK_VETO_R_LO = 1.0
BLANK_VETO_R_HI = 2.0
# Display text for the gate composite line: the shipped gate defaults
# (cli.py min_composite_authenticity 0.20; default_config.toml composite_version
# "hybrid_above_genus", v2 0.50 / 0.35 last-surviving). Overridden by the run's
# recorded pipeline_params when present (SpokeContext.gate_*).
GATE_V1_MIN = 0.20
GATE_V2_MIN = 0.50
GATE_V2_LEAF = 0.35
GATE_VERSION_DEFAULT = "hybrid_above_genus"
_AT_OR_BELOW_GENUS = {
    "species", "subspecies", "strain", "isolate", "varietas", "forma",
    "species group", "species subgroup", "genus", "subgenus",
}

_NEGATIVE_ROLES = {"negative", "neg", "blank", "control_negative", "extraction_blank", "library_blank"}


# ── SPOKE_DOCS: the ONE source of spoke description text ─────────────────────
SPOKE_DOCS: Dict[str, str] = {
    "Damage": (
        "Excess terminal C->T/G->A rate above the interior background (95% lower "
        "bound), so a handful of reads cannot fill the wedge. The printed label is "
        "that excess (e.g. '18% exc.'), not the raw C->T rate; wedge length is the excess rescaled so that "
        "5% excess (whole-read alignment) reaches green (0.8) and 15% fills the wedge. Red means no "
        "detectable deamination: expected for modern DNA or UDG-treated libraries; it "
        "does not by itself mean the call is wrong, and damaged reads misassigned "
        "from a true relative are damaged too. Tick = this library's overall damage. "
        "Wedge length always encodes the value when one exists, so 0% is a thin "
        "sliver at the base of the spoke. When the library has no damaged reference "
        "(modern or UDG-treated), or the taxon has too few terminal observations to be "
        "told from the library, the measured value is drawn grey and hatched at its true "
        "length ('0% exc. (not judged)') and is left out of A. A dashed "
        "outlined ghost wedge at full height labelled 'N/A' means the spoke could not "
        "be measured at all (e.g. fewer than 20 terminal observations, full UDG, "
        "or no blank control); it is also left out of A. Half-UDG libraries keep the measured "
        "wedge but grey and hatched ('not judged'): the CpG-restricted signal is not "
        "comparable, so A ignores it."
    ),
    "Coverage": (
        "Evenness of reads along the primary reference versus random placement of the "
        "same number of reads, plus the largest unexplained gap. Shallow but even "
        "coverage scores high. For nodes above genus this reflects the single "
        "most-read genome."
    ),
    "Posterior": (
        "Mean EM posterior rescaled 0.80 -> 0, 1.00 -> 1. Weak on its own; high "
        "Posterior with low Coverage is the single-locus stacking signature."
    ),
    "Reads": (
        "Reads assigned to this taxon and its descendants, log scale (approximate): "
        "10 -> 0.2, 200 -> 0.6, 1,050 -> 0.8 (green), 5,000+ -> 1. "
        "N/A when no reads."
    ),
    "Blank ctrl": (
        "How strongly the taxon is depleted in blank controls relative to this sample "
        "(per-read rates): 0.01 or lower -> 1, 0.1 -> 0.5, 1 or higher -> 0 (as common "
        "in the blank as in the sample: likely contaminant). The value is evidence-weighted: "
        "it uses a ~90% lower bound on the blank/sample rate ratio, shrunk toward a neutral "
        "ratio of 0.1 when the taxon has only a few blank reads (e.g. 3 blank reads at ratio 3 "
        "gives ~0.34, not 0). N/A when the run has no blank."
    ),
    "Robustness": (
        "Low read-level ambiguity (entropy vs this rank's ceiling) and unique "
        "(non-conserved) loci. Weak discriminator on the benchmark; higher ranks "
        "naturally carry more entropy."
    ),
    "Identity": (
        "Percent identity after discounting terminal deamination mismatches; 99.5% -> 1, "
        "95% -> 0. It saturates at 1 for well-represented taxa in damaged libraries (the "
        "discount lifts them to ~99.5-100%), so its only job is to flag a LOW value: "
        "an unsampled relative (the call may be right only at a higher rank). It does "
        "not expose a false positive whose reads come from a true relative (those align "
        "at ~100%). Only a species-rank Identity below ~97.7% lowers C (penalty only)."
    ),
    "C": (
        "Classification quality: is this the right organism, at this rank? Weighted geometric "
        "mean of Coverage, Reads (weight 1) and Posterior, Robustness (weight 0.5); at species "
        "rank a low damage-corrected Identity (below ~97.7%) lowers it (possible unsampled "
        "relative: trust the call at a higher rank). One weak spoke visibly lowers C. When Coverage "
        "is N/A, C is computed from the other spokes only and is drawn DASHED (partial: Coverage is the "
        "main false-positive discriminator, so never read it as a confident green). Evidence "
        "strength, not a probability. A green C is one line of evidence, not the whole story: "
        "false positives built from reads of a true relative can still score green or yellow-green, "
        "so read C together with A, the eco badge and the blank result (the strongest case comes "
        "from these agreeing), and check the Posterior and Coverage wedges and the tree context."
    ),
    "A": (
        "Authenticity: does it look ancient/endogenous and not a contaminant? Built from this "
        "taxon's own terminal damage and, when the run has blank controls, its depletion in the "
        "blanks. Damage counts FOR A when this taxon is damaged; it counts AGAINST A only when the "
        "library has a damaged reference (at least two well-observed damaged species) and this "
        "taxon is confidently below half of it (possible modern component). Too few terminal "
        "observations, an undamaged library or UDG treatment make Damage not judged. The blank "
        "component is evidence-weighted: a handful of blank reads lowers A mildly; A is capped red "
        "only when the taxon is demonstrably at least as common per read in the blank (lower-bound "
        "ratio >= 1) with many blank reads (full cap at 20 or more). If nothing can be judged, A "
        "shows a dash (no evidence either way), never a perfect score; 'damage only' / 'blank only' "
        "says what A rests on. Damaged reads misassigned from a true relative are damaged too: A "
        "cannot detect those false positives (C can). The ring is split: the arc over Damage and "
        "Blank ctrl is coloured by A, the arc over the other five spokes by C. Dashed grey = not "
        "assessable. Each header number carries an underline in its arc's colour."
    ),
    "Ecological context": (
        "A neutral badge (never a zone colour, never part of C or A): whether the run's regional "
        "plausibility table supports the taxon here ('eco: fossil, native', 'eco: GBIF, nearby'), "
        "is neutral about it, finds it implausible (amber outline), has no record (plausibility "
        "was run for the taxon and found none), was not checked (bacteria, archaea, fungi and "
        "ranks above genus are outside the plausibility step; also shown for files that do not "
        "record it) or was not provided. Plausibility already weights the classifier (regional prior) and the "
        "evidence tier; the badge is context only. Introduced or extinct-elsewhere taxa can "
        "be authentic, and false positives built from a true relative are usually plausible."
    ),
    "RELIC C.A": (
        "Table number: geometric mean of C and A (C alone when A is a dash); for sorting only, "
        "never drawn on the chart."
    ),
}
BLANK_CALIBRATION_NOTE = (
    "Blank component (evidence-weighted): lower bound r_lo = ratio * exp(-1.28*sqrt(1/(b+.5)+"
    "1/(s+.5))) (b blank reads, s sample reads); weight e = b/(b+8); log10 r_eff = e*log10(r_lo) "
    "+ (1-e)*(-1); Blank value = clamp(-log10(r_eff)/2). Veto cap on A (0.19, red): weight = "
    "(ramp in b from 5 -> 20) x (ramp in r_lo from 1 -> 2), cap = 0.19 + 0.81*(1 - weight), so "
    "there is no step in either variable. Examples with Damage 0.97 (sample reads s = 5000): "
    "b=3 ratio 3 -> Blank 0.34, A 0.57 (yellow); b=10 ratio 3 -> A 0.37 (orange); b=20 ratio 3 -> "
    "A 0.19 (red); b=200 ratio 30 -> A 0.19 (red); b=200 ratio 0.2 -> A 0.60. Fine-step check: "
    "A never rises with more blank evidence and moves by < 0.03 per 0.25 blank reads or 1.2% of ratio."
)
SPOKE_LEGEND_LINE = (
    "Damage: excess terminal rate (95% LB); Identity: damage-corrected % id; "
    "Reads: reads incl. descendants"
)
RELIC_FULLNAME = "Read Evidence-weighted Likelihoods for Inferred Classification"
ZONE_LEGEND = "Zones: red < 0.2 <= orange < 0.4 <= yellow < 0.6 <= yellow-green < 0.8 <= green"


# ── run context ──────────────────────────────────────────────────────────────

def _truthy(v: Any) -> Optional[bool]:
    if v is None:
        return None
    if isinstance(v, bool):
        return v
    s = str(v).strip().lower()
    if s in ("1", "true", "yes", "t"):
        return True
    if s in ("0", "false", "no", "f"):
        return False
    return None


def normalise_alignment_mode(v: Any) -> Optional[str]:
    """True / "True" / "whole_read" -> "whole_read"; False / "local" -> "local"; else None."""
    if v is None:
        return None
    if isinstance(v, str) and v.strip().lower() in ("whole_read", "whole-read", "whole"):
        return "whole_read"
    if isinstance(v, str) and v.strip().lower() in ("local",):
        return "local"
    b = _truthy(v)
    if b is None:
        return None
    return "whole_read" if b else "local"


@dataclass
class SpokeContext:
    """Per-run context for the display spokes (Qt-free). Defaults are the
    documented legacy fallbacks: whole-read alignment (assumed), no UDG, no
    known blank control (Blank N/A), no library damage marker."""
    alignment_mode: str = "whole_read"
    alignment_assumed: bool = True
    udg_treatment: str = "none"
    has_negative_control: Optional[bool] = None
    library_damage_rate: Optional[float] = None
    library_excess: Optional[float] = None     # LB - bg of the library root row
    library_damage_value: Optional[float] = None  # Damage spoke value of the root row
    # Gate thresholds actually in force for the run (for the gate text in the tooltip/legend only;
    # no gate reads these). gate_recorded False = the shipped defaults are assumed.
    gate_version: str = GATE_VERSION_DEFAULT
    gate_v1_min: float = GATE_V1_MIN
    gate_v2_min: float = GATE_V2_MIN
    gate_v2_leaf: float = GATE_V2_LEAF
    gate_recorded: bool = False
    # C/A redesign: library damage reference (E_ref, see library_reference()), whether
    # the library counts as damaged, a per-sample dict {sample_id: (E_ref, damaged)} for
    # merged GUI files, and whether the run supplied a regional (plausibility) table.
    library_reference_excess: Optional[float] = None
    library_damaged: Optional[bool] = None
    library_reference_by_sample: Dict[str, Tuple[float, bool]] = field(default_factory=dict)
    regional_provided: Optional[bool] = None
    # Evidence-tier scheme and thresholds recorded by the run (pipeline_params, see
    # evidence_tier.thresholds_from_params). tier_recorded False = an older file: legacy scheme
    # and the shipped code defaults are assumed. Wording/tooltips only: nothing here changes a tier.
    tier_scheme: str = "legacy"
    tier_recorded: bool = False
    tier_params: Dict[str, Any] = field(default_factory=dict)
    # Effective Coverage-adjustment settings of the run (cov_adjust_settings); None = read them from tier_params / the defaults.
    stack_cfg: Optional[Dict[str, float]] = None

    @property
    def mode(self) -> str:
        return self.alignment_mode if self.alignment_mode in DMG_KNOTS else "whole_read"


def make_context(
    alignment_mode: Any = None,
    udg_treatment: Optional[str] = None,
    has_negative_control: Any = None,
    library_metrics: Optional[Mapping[str, Any]] = None,
    gate_params: Optional[Mapping[str, Any]] = None,
    library_rows: Optional[Any] = None,
    regional_provided: Any = None,
    assumed_mode: str = "whole_read",
) -> SpokeContext:
    """Build a SpokeContext. ``alignment_mode`` accepts a bool (last_whole_read),
    its string form or "whole_read"/"local"; None (not recorded) -> ``assumed_mode``
    (default whole_read; file-derived contexts pass "local": a pre -T 1 file).
    ``library_metrics`` is the sample's root-row (taxid "1") metrics dict (for a
    multi-sample file: the pooled root row, see ``pool_sample_metrics``).
    ``gate_params`` is the run's pipeline_params mapping (composite_version,
    min_composite_authenticity[_v2[_leaf]]); blank/missing keys keep the shipped
    defaults and leave ``gate_recorded`` False."""
    mode = normalise_alignment_mode(alignment_mode)
    udg = str(udg_treatment or "none").strip().lower() or "none"
    ctx = SpokeContext(
        # W23: callers that read a stored file (context_from_pipeline_params) pass
        # assumed_mode="local": a file that does not record last_whole_read predates the -T 1
        # default (all earlier runs used local alignment, -T 0). Programmatic callers with no
        # file keep the whole-read (current default) assumption.
        alignment_mode=mode or assumed_mode,
        alignment_assumed=mode is None,
        udg_treatment=udg,
        has_negative_control=_truthy(has_negative_control),
    )
    gp = gate_params or {}

    def _f(key: str, default: float) -> Tuple[float, bool]:
        try:
            s = str(gp.get(key, "")).strip()
            return (float(s), True) if s != "" else (default, False)
        except (TypeError, ValueError):
            return default, False

    ver = str(gp.get("composite_version", "") or "").strip()
    ctx.gate_v1_min, r1 = _f("min_composite_authenticity", GATE_V1_MIN)
    ctx.gate_v2_min, r2 = _f("min_composite_authenticity_v2", GATE_V2_MIN)
    ctx.gate_v2_leaf, r3 = _f("min_composite_authenticity_v2_leaf", min(GATE_V2_LEAF, ctx.gate_v2_min))
    if ver:
        ctx.gate_version = ver
    # recorded = the run told us its composite_version (the thresholds then
    # default exactly as the classifier does when a key is left at its default)
    ctx.gate_recorded = bool(ver) or r1 or r2 or r3
    if library_metrics:
        v, info = _damage_terms(library_metrics, ctx)
        if not is_na(v):
            ctx.library_damage_rate = info["rate"]
            ctx.library_excess = info["excess"]
            ctx.library_damage_value = v
        elif info.get("rate"):
            ctx.library_damage_rate = info["rate"]
    ctx.regional_provided = _truthy(regional_provided)
    try:
        from .evidence_tier import thresholds_from_params as _tier_th
        _th = _tier_th(gate_params)
        ctx.tier_scheme = str(_th.get("tier_scheme") or "legacy")
        ctx.tier_recorded = bool(_th.get("recorded"))
        ctx.tier_params = dict(_th)
    except Exception:  # never let wording metadata break a context
        pass
    # Library damage reference (C/A redesign): second-most-damaged well-observed
    # species, or the root row, whichever is larger. Without per-species rows only the
    # root row is available.
    if library_rows is not None:
        e_ref, _e_root, _e_sp = library_reference(library_rows, ctx)
    else:
        e_ref = ctx.library_excess if ctx.library_excess is not None else None
    if e_ref is not None:
        ctx.library_reference_excess = e_ref
        ctx.library_damaged = e_ref >= LIB_DAMAGED_EXCESS[ctx.mode]
    return ctx


def context_from_pipeline_params(
    params: Optional[Mapping[str, Any]],
    summary_rows: Any = None,
    library_metrics: Optional[Mapping[str, Any]] = None,
    library_rows: Optional[Any] = None,
) -> SpokeContext:
    """Context for a .fillet: ``params`` is the flat classify-stage
    pipeline_params mapping (keys last_whole_read, udg_treatment,
    negative_samples). Missing keys use the legacy fallbacks; a missing
    negative_samples key falls back to scanning ``summary_rows`` (metrics
    dicts) for any blank-control signal."""
    params = params or {}
    hnc: Optional[bool] = None
    if "negative_samples" in params:
        raw = params.get("negative_samples")
        hnc = bool(str(raw or "").strip())
    else:
        for r in (summary_rows or []):
            if r and (r.get("is_negative_control") or float(r.get("negative_weighted_reads") or 0) > 0):
                hnc = True
                break
    return make_context(
        alignment_mode=params.get("last_whole_read"),
        assumed_mode="local",   # W23: file without last_whole_read = pre -T 1 run (-T 0)
        udg_treatment=(params.get("udg_treatment") or None),
        has_negative_control=hnc,
        library_metrics=library_metrics,
        gate_params=params,
        library_rows=library_rows,
        regional_provided=(bool(str(params.get("regional_taxa") or "").strip())
                           if "regional_taxa" in params else None),
    )


def context_from_fillet_connection(con: Any, root_taxid: str = "1") -> SpokeContext:
    """SpokeContext for an open .fillet sqlite connection (pipeline_params
    stage 'classify', root summary row for the library damage tick, and a
    scan for any blank-control signal when negative_samples was not recorded).
    Every lookup is best-effort: a missing table/key gives the legacy fallbacks."""
    import json
    params: Dict[str, Any] = {}
    try:
        for k, v in con.execute("SELECT param_key, param_value FROM pipeline_params WHERE stage='classify'"):
            params[k] = v
    except Exception:
        params = {}
    lib: Optional[Dict[str, Any]] = None
    try:
        # Library damage tick: the root row POOLED across samples (same pooling
        # as ViewerDB.payload() uses for a merged node), not the largest sample.
        per_sample: Dict[str, Any] = {}
        for sid, mj in con.execute("SELECT sample_id, metrics_json FROM summary WHERE taxid=?",
                                   (str(root_taxid),)):
            per_sample[str(sid)] = json.loads(mj)
        if per_sample:
            lib = dict(pool_sample_metrics(per_sample))
            lib["hard_reads"] = sum(_num(d.get("hard_reads")) for d in per_sample.values()
                                    if not d.get("is_negative_control"))
            lib["by_sample"] = per_sample
    except Exception:
        lib = None
    rows = None
    if "negative_samples" not in params:
        try:
            hit = con.execute(
                "SELECT 1 FROM summary WHERE json_extract(metrics_json,'$.negative_weighted_reads') > 0 "
                "OR json_extract(metrics_json,'$.is_negative_control') = 1 LIMIT 1"
            ).fetchone()
            rows = [{"is_negative_control": True}] if hit else []
        except Exception:
            rows = []
    ctx = context_from_pipeline_params(params, rows, library_metrics=lib)
    # Library damage reference per sample (C/A redesign): species rows of each
    # non-negative sample (one query; thousands of rows) + that sample's root row.
    try:
        import json as _json
        by_s: Dict[str, List[Dict[str, Any]]] = {}
        for sid, tid, rk, mj in con.execute(
                "SELECT s.sample_id, s.taxid, t.rank, s.metrics_json FROM summary s "
                "JOIN taxon t ON t.taxid = s.taxid WHERE t.rank = 'species' OR s.taxid = ?",
                (str(root_taxid),)):
            d = _json.loads(mj)
            d["taxid"] = str(tid)
            d["rank"] = rk or ""
            by_s.setdefault(str(sid), []).append(d)
        refs: Dict[str, Tuple[float, bool]] = {}
        wts: Dict[str, float] = {}
        for sid, rws in by_s.items():
            if any(r.get("is_negative_control") for r in rws):
                continue
            e = library_reference(rws, ctx)[0]
            refs[sid] = (e, e >= LIB_DAMAGED_EXCESS[ctx.mode])
            root = next((r for r in rws if r.get("taxid") == str(root_taxid)), {})
            wts[sid] = max(1.0, _num(root.get("hard_reads")))
        if refs:
            ctx.library_reference_by_sample = refs
            tw = sum(wts.values())
            e_mean = sum(refs[s][0] * wts[s] for s in refs) / tw
            ctx.library_reference_excess = e_mean
            ctx.library_damaged = e_mean >= LIB_DAMAGED_EXCESS[ctx.mode]
    except Exception:
        pass
    return ctx


def negative_samples_from_roles(roles: Mapping[str, str]) -> List[str]:
    """Sample ids whose role marks them as a blank/negative control (same
    vocabulary as relic_lca.summarize_assignments)."""
    return sorted(s for s, r in (roles or {}).items() if str(r).lower() in _NEGATIVE_ROLES)


# ── metric access ────────────────────────────────────────────────────────────
_ALIASES = {
    "cumulative_hard_reads": "hard_reads",
    "cumulative_weighted_reads": "weighted_reads",
}


def _num(v: Any) -> float:
    try:
        x = float(v)
    except (TypeError, ValueError):
        return 0.0
    return 0.0 if math.isnan(x) else x


def _best(m: Mapping[str, Any], key: str) -> float:
    """Top-level value; when 0/absent fall back to the max across by_sample
    (merged-DB node dicts carry per-sample values). Also resolves the
    TaxonSummary -> metrics_json name aliases (cumulative_* -> hard/weighted)."""
    names = [key] + ([_ALIASES[key]] if key in _ALIASES else [])
    for k in names:
        v = _num(m.get(k))
        if v != 0:
            return v
    by_s = m.get("by_sample") or {}
    vals = []
    for sm in by_s.values():
        for k in names:
            x = _num((sm or {}).get(k))
            if x != 0:
                vals.append(x)
                break
    return max(vals) if vals else 0.0


def _flag(m: Mapping[str, Any], key: str) -> bool:
    """Boolean metric: top-level truthy OR truthy in any by_sample entry (merged-DB
    node dicts may carry the flag only per sample)."""
    def _t(v: Any) -> bool:
        if isinstance(v, str):
            return v.strip().lower() in ("1", "true", "yes", "t")
        return bool(v)
    if _t(m.get(key)):
        return True
    return any(_t((sm or {}).get(key)) for sm in (m.get("by_sample") or {}).values())


# Coverage-v2 inputs that describe ONE reference's geometry: a pooled node takes
# them (and the two availability flags) from its primary (largest) sample, so the
# flags and the numbers they describe always come from the same sample.
_COVERAGE_GROUP = ("coverage_terms_available", "coarse_terms_available", "windows_ratio",
                   "coarse_breadth_200", "coarse_expected_200", "coarse_max_gap_200", "coarse_n_reads")


def node_mean_damage_score(m: Optional[Mapping[str, Any]]) -> float:
    """W41b (B7): ONE definition of a node's mean damage score for the status bar, HTML report, tree colour and filters:
    the node's own top-level value when present, else the W23 pooled value (hard_reads-weighted over the NON-BLANK
    samples, pool_sample_metrics) -- never the old unweighted mean over by_sample that included blank samples."""
    m = m or {}
    try:
        top = float(m.get("mean_damage_score") or 0)
    except (TypeError, ValueError):
        top = 0.0
    if top != 0:
        return top
    by_s = m.get("by_sample") or {}
    if not by_s:
        return 0.0
    try:
        v = pool_sample_metrics(by_s).get("mean_damage_score")
        return float(v) if v is not None else 0.0
    except Exception:
        return 0.0


def pool_sample_metrics(per_sample: Mapping[str, Mapping[str, Any]]) -> Dict[str, Any]:
    """Pool the display-spoke inputs of one taxon over its per-sample metrics.

    The single implementation shared by ``ViewerDB.payload()`` (merged node) and
    ``context_from_fillet_connection`` (pooled library row), so GUI numbers do not
    depend on which sample is largest:
    - terminal observation counts (terminus_ct_n / terminus_ga_n) are SUMMED;
    - terminal rates are n-weighted means (sum(rate*n)/sum(n)) and the interior
      background rates are weighted by the same terminal n (their own n is not
      stored); mean_aligned_len is weighted by hard_reads;
    - blank_rate_ratio is the hard_reads-weighted mean over samples that carry it;
    - the coverage geometry group comes from the primary sample (most hard_reads).
    Negative-control samples are ignored unless every sample is one. Returns only
    the keys it could pool (a single sample reproduces its own values exactly)."""
    items = [(sid, sm or {}) for sid, sm in per_sample.items()]
    use = [(s, d) for s, d in items if not d.get("is_negative_control")] or items
    out: Dict[str, Any] = {}
    if not use:
        return out

    def hw(d: Mapping[str, Any]) -> float:
        return _num(d.get("hard_reads")) or _num(d.get("cumulative_hard_reads"))

    def wmean(key: str, wkey) -> Optional[float]:
        num = den = 0.0
        for _s, d in use:
            if d.get(key) is None:
                continue
            w = wkey(d)
            num += _num(d.get(key)) * w
            den += w
        return num / den if den > 0 else None

    n_ct = sum(_num(d.get("terminus_ct_n")) for _s, d in use)
    n_ga = sum(_num(d.get("terminus_ga_n")) for _s, d in use)
    if n_ct + n_ga > 0:
        out["terminus_ct_n"] = int(n_ct)
        out["terminus_ga_n"] = int(n_ga)
    for key, nk in (("terminus_ct_5p", "terminus_ct_n"), ("terminus_ga_3p", "terminus_ga_n"),
                    ("interior_ct_rate", "terminus_ct_n"), ("interior_ga_rate", "terminus_ga_n")):
        v = wmean(key, lambda d, nk=nk: _num(d.get(nk)))
        if v is None:
            v = wmean(key, hw)           # legacy rows: no stored n -> weight by reads
        if v is not None:
            out[key] = v
    v = wmean("mean_aligned_len", hw)
    if v is not None:
        out["mean_aligned_len"] = v
    # W23: the per-read mean damage score is pooled the SAME way as the terminal rates above (a
    # hard_reads-weighted mean over the non-blank samples), not max-reduced across samples: the
    # details pane used to show max(mean score) beside the n-weighted pooled terminal rates.
    v = wmean("mean_damage_score", hw)
    if v is not None:
        out["mean_damage_score"] = v
    # Robustness input: payload() did not roll it up at all, so a GUI node always
    # read the neutral 1.0 default while the PDF row had the real value.
    v = wmean("mean_hit_uniqueness", hw)
    if v is not None:
        out["mean_hit_uniqueness"] = v
    if any("blank_rate_ratio" in d for _s, d in use):
        v = wmean("blank_rate_ratio", hw)
        if v is None:
            v = max(_num(d.get("blank_rate_ratio")) for _s, d in use)
        out["blank_rate_ratio"] = v
    # Blank evidence: relic_lca stores the SAME pooled blank count on every row (incl. the
    # blank sample's own), and payload() sums it per sample. Take the MAX (the pooled count,
    # identical per row), never the sum, and take the sample-read term (display_hard_reads) and
    # the Reads-spoke counts from NON-blank samples only, so a blank sample or a merged node
    # cannot multiply the blank count or add the blank's own reads to the sample.
    negs = [_num(d.get("negative_weighted_reads")) for _s, d in items if "negative_weighted_reads" in d]
    if negs:
        out["negative_weighted_reads"] = max(negs)
    if len(use) < len(items):          # a blank control is among the per-sample rows
        out["display_hard_reads"] = sum(hw(d) for _s, d in use)
        out["weighted_reads"] = sum(_num(d.get("weighted_reads")) for _s, d in use)
        out["direct_weighted_reads"] = sum(_num(d.get("direct_weighted_reads")) for _s, d in use)
        out["hard_reads"] = sum(_num(d.get("hard_reads")) for _s, d in use)
        out["direct_hard_reads"] = sum(_num(d.get("direct_hard_reads")) for _s, d in use)
    prim = max(use, key=lambda sd: hw(sd[1]))[1]
    for k in _COVERAGE_GROUP:
        if k in prim:
            out[k] = prim[k]
    return out


def _clamp(x: float, lo: float = 0.0, hi: float = 1.0) -> float:
    return max(lo, min(hi, x))


def piecewise(x: float, knots: List[Tuple[float, float]]) -> float:
    """Piecewise-linear interpolation through (x, y) knots, clamped at both ends."""
    if x <= knots[0][0]:
        return knots[0][1]
    for (x0, y0), (x1, y1) in zip(knots, knots[1:]):
        if x <= x1:
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    return knots[-1][1]


def damage_zone_excess_cuts(mode: str = "whole_read") -> List[Tuple[float, float]]:
    """[(spoke value, excess)] at the zone boundaries 0.2 / 0.4 / 0.6 / 0.8 of the Damage spoke: the excess
    (lower 95% bound minus interior background) that the piecewise Damage scale maps to each boundary. The
    tree's Damage colour mode and its legend quote these, so tree colour, spoke and legend share ONE scale."""
    knots = DMG_KNOTS.get(mode, DMG_KNOTS["whole_read"])
    out: List[Tuple[float, float]] = []
    for target in (0.2, 0.4, 0.6, 0.8):
        ex = knots[-1][0]
        for (x0, y0), (x1, y1) in zip(knots, knots[1:]):
            if y0 <= target <= y1 and y1 > y0:
                ex = x0 + (x1 - x0) * (target - y0) / (y1 - y0)
                break
        out.append((target, ex))
    return out


def damage_legend_rows(mode: str = "whole_read") -> List[Tuple[str, str]]:
    """[(zone name or "na", label)] for the tree's Damage colour legend, best first. Thresholds come from
    :func:`damage_zone_excess_cuts` (the Damage spoke's own scale), so they can never drift from the spoke."""
    cuts = {round(v, 1): e for v, e in damage_zone_excess_cuts(mode)}

    def pc(x: float) -> str:
        return f"{round(x * 100, 3):g}%"
    basis = "excess = lower 95% bound of the terminal C->T / G->A rate minus the interior background"
    return [
        ("green", f"Strong damage: excess >= {pc(cuts[0.8])} (Damage spoke >= 0.8, green)"),
        ("yellow_green", f"Good: excess {pc(cuts[0.6])} to {pc(cuts[0.8])} (spoke 0.6-0.8)"),
        ("yellow", f"Moderate: excess {pc(cuts[0.4])} to {pc(cuts[0.6])} (spoke 0.4-0.6)"),
        ("orange", f"Weak: excess {pc(cuts[0.2])} to {pc(cuts[0.4])} (spoke 0.2-0.4)"),
        ("red", f"Very low or no excess: < {pc(cuts[0.2])} (spoke < 0.2); assessed, nothing detectable"),
        ("na", "Damage not assessable (too few terminal reads: < "
               f"{DMG_MIN_OBS} observations, or UDG-treated library)"),
        ("basis", basis),
    ]


def wilson_lower(p: float, n: float, z: float = DMG_Z) -> float:
    """One-sided Wilson lower bound of a proportion p observed in n trials."""
    if n <= 0:
        return 0.0
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    s = z * math.sqrt(max(0.0, p * (1 - p) / n + z * z / (4 * n * n)))
    return max(0.0, (c - s) / d)


# ── Entropy ceilings (Robustness) ────────────────────────────────────────────
# Entropy-pullup ceilings per rank (relic_lca.py's RelicLCAClassifier defaults:
# max_entropy_for_species/genus/family/order) -- reused as the Robustness
# normalisation anchor rather than inventing new calibration.
_ENTROPY_RANK_CEILING: Dict[str, float] = {
    "species": 1.80, "subspecies": 1.80, "strain": 1.80, "isolate": 1.80,
    "varietas": 1.80, "forma": 1.80,
    "genus": 2.20,
    "family": 3.00,
    "order": 3.50,
}
_DEFAULT_ENTROPY_CEILING = 1.80  # conservative default for other/unranked nodes


def _entropy_ceiling_for_rank(rank: Optional[str]) -> float:
    key = (rank or "").strip().lower().replace(" ", "_")
    return _ENTROPY_RANK_CEILING.get(key, _DEFAULT_ENTROPY_CEILING)


def identity_to_spoke_value(pident: float) -> float:
    """Legacy (pre-redesign) identity scale, kept for backward compatibility
    only: 85% -> 0, 100% -> 1. The display Identity spoke now uses the
    damage-corrected scale (IDN_FLOOR_PCT/IDN_SPAN_PCT); see _identity_terms."""
    return max(0.0, min(1.0, (pident - 85.0) / 15.0))


# ── per-spoke computations ───────────────────────────────────────────────────

def _damage_terms(m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[float, Dict[str, Any]]:
    """(value, info). value is NaN when unmeasurable (info["na"] gives the reason)."""
    mode = ctx.mode
    ct, ga = _best(m, "terminus_ct_5p"), _best(m, "terminus_ga_3p")
    n_ct, n_ga = _best(m, "terminus_ct_n"), _best(m, "terminus_ga_n")
    reads = _best(m, "cumulative_hard_reads") or _best(m, "direct_hard_reads")
    stored = (n_ct + n_ga) > 0
    if stored:
        n = n_ct + n_ga
        bg = (_best(m, "interior_ct_rate") + _best(m, "interior_ga_rate")) / 2.0
    else:
        n = 2.0 * OBS_PER_READ_PER_TERMINUS * reads if (ct > 0 or ga > 0 or reads > 0) else 0.0
        bg = DMG_BG_DEFAULT[mode]
        # W34: no stored interior background. Divergence (a lower mean identity) alone puts
        # C->T / G->A mismatches at the read ends, so raise the assumed background with the
        # taxon's own divergence (~0.4 of mismatches per terminal reference C/G observation).
        _pid = _best(m, "mean_pident")
        if _pid > 0:
            bg = max(bg, APPROX_BG_DIVERGENCE_FRAC * max(0.0, 100.0 - _pid) / 100.0)
    p = (ct + ga) / 2.0
    info: Dict[str, Any] = {
        "rate": p, "n_obs": n, "approx": not stored, "bg": bg, "mode": mode,
        "peak_ct": _best(m, "max_terminus_ct_5p"), "peak_ga": _best(m, "max_terminus_ga_3p"),
        "lb": 0.0, "excess": 0.0,
    }
    if ctx.udg_treatment == "full":
        info["na"] = "full UDG"
        return NAN, info
    if (stored and n == 0) or (not stored and ct == 0 and ga == 0 and _best(m, "mean_damage_score") == 0):
        info["na"] = "no alignment strings"
        return NAN, info
    if n < DMG_MIN_OBS:
        info["na"] = f"<{DMG_MIN_OBS} terminal obs"
        return NAN, info
    lb = wilson_lower(p, n)
    ex = max(0.0, lb - bg)
    info.update(lb=lb, excess=ex)
    return _clamp(piecewise(ex, DMG_KNOTS[mode])), info


def _identity_terms(m: Mapping[str, Any], ctx: SpokeContext, dmg_info: Dict[str, Any]) -> Tuple[float, Dict[str, Any]]:
    pid = _best(m, "mean_pident")
    if pid <= 0:
        return NAN, {"na": "no identity", "pident": pid}
    reads = _best(m, "cumulative_hard_reads") or _best(m, "direct_hard_reads")
    L = _best(m, "mean_aligned_len")
    n_ct, n_ga = _best(m, "terminus_ct_n"), _best(m, "terminus_ga_n")
    ct, ga = _best(m, "terminus_ct_5p"), _best(m, "terminus_ga_3p")
    approx = False
    add = 0.0
    if ctx.mode == "whole_read" and ctx.udg_treatment != "full" and (n_ct + n_ga) >= DMG_MIN_OBS:
        if L > 0 and reads > 0:
            exm = ((ct - _best(m, "interior_ct_rate")) * n_ct + (ga - _best(m, "interior_ga_rate")) * n_ga)
            exm = max(0.0, exm)
            add = 100.0 * IDN_TAIL * exm / (reads * L)
        else:
            # stored counts but no aligned length: same rate-excess form as the legacy branch
            approx = True
            L2 = _best(m, "median_frag_len") or IDN_DEFAULT_FRAG_LEN
            ex = max(0.0, dmg_info.get("rate", 0.0) - dmg_info.get("bg", 0.01))
            add = 100.0 * IDN_LEGACY_C * ex / L2
    elif ctx.mode == "whole_read" and ctx.udg_treatment != "full" and dmg_info.get("n_obs", 0) >= DMG_MIN_OBS:
        # Legacy file (no stored counts): approximate from the pooled rate.
        approx = True
        ex = max(0.0, dmg_info.get("rate", 0.0) - dmg_info.get("bg", 0.01))
        L2 = _best(m, "median_frag_len") or IDN_DEFAULT_FRAG_LEN
        add = 100.0 * IDN_LEGACY_C * ex / L2
    corr = min(100.0, pid + add)
    qcov = _best(m, "mean_qcov")
    qf = _clamp(qcov / IDN_QCOV_FULL) if qcov > 0 else 1.0
    info = {"pident": pid, "corrected": corr, "approx": approx and add > 0.05, "qcov": qcov, "qf": qf}
    return _clamp((corr - IDN_FLOOR_PCT) / IDN_SPAN_PCT) * qf, info


def _reads_terms(m: Mapping[str, Any]) -> Tuple[float, Dict[str, Any]]:
    n = _best(m, "cumulative_weighted_reads") or _best(m, "direct_weighted_reads") or _best(m, "direct_hard_reads")
    info = {"n": n, "direct": _best(m, "direct_weighted_reads") or _best(m, "direct_hard_reads"),
            "rpm": m.get("reads_per_million"), "rel": m.get("relative_abundance")}
    if n <= 0:
        info["na"] = "no reads"
        return NAN, info
    return _clamp(math.log10(max(n, 1e-9) / READS_HALF) / math.log10(READS_FULL)), info


def _blank_terms(m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[float, Dict[str, Any]]:
    info: Dict[str, Any] = {"neg_reads": _best(m, "negative_weighted_reads")}
    if ctx.has_negative_control is not True:
        info["na"] = "no blank in run"
        return NAN, info
    if "blank_rate_ratio" in m or any("blank_rate_ratio" in (sm or {}) for sm in (m.get("by_sample") or {}).values()):
        r = _best(m, "blank_rate_ratio")
    else:  # legacy: derive from the count-based blank_fraction
        bf = _best(m, "blank_fraction")
        r = bf / (1.0 - bf) if 0 < bf < 1 else (1e9 if bf >= 1 else 0.0)
        info["approx"] = True
    info["ratio"] = r
    if r <= 0:
        return 1.0, info
    b = info["neg_reads"]
    # Sample reads for the blank evidence term: pooled over NON-blank samples only when the
    # node was pooled with a blank present (display_hard_reads, see pool_sample_metrics).
    s = _num(m.get("display_hard_reads")) if "display_hard_reads" in m else 0.0
    s = s or _best(m, "cumulative_hard_reads") or _best(m, "direct_hard_reads")
    # Legacy = the blank-count FIELD is absent (old files). A present zero count with a
    # positive ratio is a real (if odd) value and takes the evidence-weighted path.
    has_count = ("negative_weighted_reads" in m
                 or any("negative_weighted_reads" in (sm or {}) for sm in (m.get("by_sample") or {}).values()))
    if not has_count or info.get("approx"):
        # blank read count unknown (legacy file): the old ratio-only behaviour
        info.update(b=None, s=s, r_lo=r, evidence=1.0)
        return _clamp(-math.log10(r) / BLANK_FULL_LOG10), info
    var = 1.0 / (b + 0.5) + (1.0 / (s + 0.5) if s > 0 else 0.0)
    r_lo = r * math.exp(-BLANK_Z * math.sqrt(var))
    e = b / (b + BLANK_EVID_K)
    lg = e * math.log10(max(r_lo, 1e-12)) + (1.0 - e) * BLANK_PRIOR_LOG10
    info.update(b=b, s=s, r_lo=r_lo, evidence=e)
    return _clamp(-lg / BLANK_FULL_LOG10), info


def blank_veto_cap(info: Optional[Mapping[str, Any]], blank_value: float) -> Optional[float]:
    """A-score cap for a blank-enriched taxon, or None when there is no veto.

    Applies only when the lower-bound blank/sample rate ratio r_lo >= 1 (the taxon is
    demonstrably at least as common per read in the blank) and ramps in smoothly with the
    blank read count b: no cap at b <= BLANK_VETO_B_LO, the full A_BLANK_VETO_CAP (red) at
    b >= BLANK_VETO_B_HI. Unknown b (legacy file): full veto when the ratio is >= 1 (the
    Blank value is then 0)."""
    if is_na(blank_value):
        return None
    if not info or info.get("r_lo") is None:
        return A_BLANK_VETO_CAP if blank_value <= 0 else None
    r_lo = info["r_lo"]
    if r_lo <= BLANK_VETO_R_LO:
        return None
    # Two multiplicative ramps (no cliff in either): evidence (read count b) and the
    # lower-bound ratio (none at r_lo <= 1, full at r_lo >= BLANK_VETO_R_HI).
    w_r = _clamp(math.log(r_lo / BLANK_VETO_R_LO) / math.log(BLANK_VETO_R_HI / BLANK_VETO_R_LO))
    b = info.get("b")
    w_b = 1.0 if b is None else _clamp((b - BLANK_VETO_B_LO) / (BLANK_VETO_B_HI - BLANK_VETO_B_LO))
    w = w_r * w_b
    if w <= 0:
        return None
    return A_BLANK_VETO_CAP + (1.0 - A_BLANK_VETO_CAP) * (1.0 - w)


def posterior_spoke_value(p: float) -> float:
    """The Posterior spoke value (0-1) for a raw mean posterior ``p``: (p - POST_FLOOR) / (1 - POST_FLOOR), clamped.
    NaN stays NaN.  Pure helper shared by every display that colours or bands by posterior."""
    try:
        pf = float(p)
    except (TypeError, ValueError):
        return NAN
    if math.isnan(pf):
        return NAN
    return _clamp((pf - POST_FLOOR) / (1.0 - POST_FLOOR))


def posterior_from_spoke_value(v: float) -> float:
    """Inverse of :func:`posterior_spoke_value`: the raw mean posterior that sits at spoke value ``v``."""
    return POST_FLOOR + (1.0 - POST_FLOOR) * float(v)


#: (zone name, lower bound on the 0-1 spoke scale), highest first -- the same cuts as :func:`zone_for`.
ZONE_LOWER_BOUNDS: Tuple[Tuple[str, float], ...] = (
    ("green", 0.8), ("yellow_green", 0.6), ("yellow", 0.4), ("orange", 0.2), ("red", 0.0))


def _posterior_value(m: Mapping[str, Any]) -> float:
    return _clamp((_best(m, "mean_posterior") - POST_FLOOR) / (1.0 - POST_FLOOR))


def _coverage_value(m: Mapping[str, Any]) -> float:
    """Coverage v2 (formula unchanged from the 2026-11-25 coverage work): see
    AGENT_NOTES_coverage_v2.md. NaN when the row has no coordinate evidence."""
    breadth = _best(m, "best_reference_breadth")
    windows = _best(m, "mean_windows_per_ref")
    gini = _best(m, "coverage_gini")
    stack = _best(m, "stack_concentration")
    v_breadth = max(0.0, min(1.0, breadth))
    v_windows = min(math.log1p(windows) / math.log1p(10.0), 1.0)
    v_evenness = max(0.0, min(1.0, 1.0 - gini))
    v_nonstack = max(0.0, min(1.0, 1.0 - stack))
    v_coverage = (v_breadth + v_windows + v_evenness + v_nonstack) / 4.0
    # Expectation-aware Coverage (2026-11): windows_ratio = observed/expected
    # distinct 50bp windows under uniform placement. Legacy rows (no
    # coverage_terms_available / windows_ratio) keep the legacy formula.
    _cta = _flag(m, "coverage_terms_available")
    wratio = _best(m, "windows_ratio")
    if _cta and wratio > 0:
        v_spread = max(0.0, min(1.0, (min(wratio, 1.0) - 0.5) / 0.5))
        v_babs = max(0.0, min(1.0, math.log10(max(breadth, 1e-9) / 0.01) / math.log10(50.0)))
        v_wloci = min(math.log1p(windows) / math.log1p(100.0), 1.0)
        v_coverage = (0.50 * v_babs + 0.30 * v_spread + 0.20 * v_wloci) * v_nonstack
        # Coverage v2: coarse (~200-bin) coverage of the primary reference.
        _cca = _flag(m, "coarse_terms_available")
        cexp = _best(m, "coarse_expected_200")
        if _cca and cexp > 0:
            cobs = _best(m, "coarse_breadth_200")
            cgap = _best(m, "coarse_max_gap_200")
            cn = max(1, int(_best(m, "coarse_n_reads")))
            v_coarse = max(0.0, min(1.0, (min(cobs / cexp, 1.0) - 0.25) / 0.70))
            h_n = sum(1.0 / i for i in range(1, min(cn, 2000) + 1)) / cn
            v_gap = 1.0 - max(0.0, min(1.0, (cgap - h_n) / 0.40))
            v_core = (0.60 * v_coarse + 0.25 * v_gap + 0.15 * v_babs) * v_nonstack
            conf = min(1.0, cexp * 200.0 / 10.0)
            v_coverage = conf * v_core + (1.0 - conf) * v_coverage
    # A row with NO alignment coordinate data at all has breadth/windows/gini/
    # stack silently defaulting to values that average to a misleading 0.5:
    # report NaN ("unmeasurable") instead.
    if _best(m, "evidence_reads") == 0:
        v_coverage = NAN
    return v_coverage


# ── Coverage display value: stacking-warning penalty and depth-evenness term (display + tier only) ──
#: The two flags of the stacking warning (set in relic_lca.summarize_assignments; this module only reads them).
STACK_WARNING_FLAGS = ("stacked_locus_warning", "high_ses_warning")
#: Settings of the Coverage display adjustments. They are the [authenticity] keys of the same names
#: (evidence_tier.C6_DEFAULTS includes them, so they are recorded with the run and read back from a file).
#: The adjustments change the DISPLAYED Coverage value (and so C and the tier lines); no classification reads them.
COV_ADJUST_DEFAULTS: Dict[str, float] = {
    # stacking-warning penalty: when the warning fires the raw Coverage value is multiplied by
    #   c6_stack_cov_factor_max - (c6_stack_cov_factor_max - c6_stack_cov_factor_min) * severity
    # severity (0-1) = log10(SES / c6_stack_sev_ses_lo) / log10(c6_stack_sev_ses_span), clamped, from the stack excess score
    # (SES); 1 when fewer than c6_stack_sev_low_windows distinct genomic windows per reference are covered. 1 = on, 0 = off.
    "c6_stack_cov_penalty": 1.0,
    "c6_stack_cov_factor_max": 0.70,
    "c6_stack_cov_factor_min": 0.30,
    "c6_stack_sev_ses_lo": 2000.0,
    "c6_stack_sev_ses_span": 50.0,
    "c6_stack_sev_low_windows": 3.0,
    # a stacking warning on a taxon ranked ABOVE species no longer excludes tier 2 (it still excludes tier 1). 1 = on, 0 = off.
    "c6_stack_above_species_t2": 1.0,
    # optional rank-aware warning threshold: when > 0, a high-SES warning on a taxon ranked above species counts only if
    # SES exceeds this value (or fewer than c6_stack_sev_low_windows windows per reference). 0 = off (the flag as set).
    "c6_stack_ses_above_species": 0.0,
    # depth-evenness term (all taxa): Coverage x (1 - (1 - c6_even_factor_min) * s), s = clamp((G - c6_even_gini_lo) /
    # (c6_even_gini_hi - c6_even_gini_lo)), G = gini_occupied (Gini of the 50 bp-bin depth over the OCCUPIED bins).
    # G <= c6_even_gini_lo leaves Coverage untouched. 1 = on, 0 = off.
    "c6_even_penalty": 1.0,
    "c6_even_gini_lo": 0.45,
    "c6_even_gini_hi": 0.85,
    "c6_even_factor_min": 0.80,
}


def cov_adjust_settings(ctx: Optional["SpokeContext"] = None, cfg: Optional[Mapping[str, Any]] = None) -> Dict[str, float]:
    """Effective Coverage-adjustment settings: ``cfg`` (explicit mapping) > ``ctx.stack_cfg`` > the run's recorded
    values in ``ctx.tier_params`` > the code defaults. A file whose tier settings were recorded before these keys existed
    gets the adjustments OFF (its stored C and tier were computed without them)."""
    d: Dict[str, float] = dict(COV_ADJUST_DEFAULTS)
    src: Optional[Mapping[str, Any]] = cfg
    if src is None:
        src = getattr(ctx, "stack_cfg", None)
    if src is None:
        tp = getattr(ctx, "tier_params", None) or {}
        if getattr(ctx, "tier_recorded", False) and "c6_stack_cov_penalty" not in tp:
            d["c6_stack_cov_penalty"] = 0.0
            d["c6_even_penalty"] = 0.0
            d["c6_stack_above_species_t2"] = 0.0
        src = tp
    for k in d:
        if k in src:
            try:
                d[k] = float(src[k])
            except (TypeError, ValueError):
                pass
    return d


# Ranks that count as "species or below" for the stacking-warning rank rule: the Identity ranks plus the other NCBI ranks
# that sit BELOW species (serotype, serogroup, biotype, pathogroup, genotype, morph, forma specialis, subvariety, ...).
# 'species group', 'species subgroup' and 'subgenus' stay ABOVE species. C_IDN_RANKS itself (the Identity line) is unchanged.
SPECIES_OR_BELOW_RANKS = C_IDN_RANKS | {"serotype", "serogroup", "biotype", "pathogroup", "pathovar", "genotype", "morph",
                                        "forma specialis", "subvariety", "cultivar", "breed"}


def is_above_species_rank(m: Mapping[str, Any]) -> bool:
    """True for a taxon ranked ABOVE species. The rank used is the effective rank (``unranked_effective_rank`` when the node is
    unranked, else ``rank``): species and every NCBI rank below it (subspecies, strain, isolate, varietas, forma, forma specialis,
    serotype, serogroup, biotype, pathogroup, pathovar, genotype, morph, subvariety; SPECIES_OR_BELOW_RANKS) are species-level; every
    other rank (genus .. domain, clade, tribe, subgenus, species group, species subgroup ...) is above species. An unranked ('no rank') node whose
    effective rank was resolved to species counts as species; an unranked pooled node with no resolved rank (e.g. 'unclassified
    Pseudomonas') counts as above species. An empty / unknown rank counts as species (the strict side)."""
    rank = str((m or {}).get("unranked_effective_rank") or (m or {}).get("rank") or "").strip().lower()
    if not rank:
        return False
    return rank not in SPECIES_OR_BELOW_RANKS


def stack_warning_active(m: Mapping[str, Any], cfg: Optional[Mapping[str, Any]] = None) -> bool:
    """True when a stacking warning (stacked_locus_warning / high_ses_warning) applies to this node. With the optional
    rank-aware threshold set (c6_stack_ses_above_species > 0) a high-SES-only warning on a taxon above species counts only
    when its SES exceeds that threshold (or the low-windows clause holds)."""
    fl = _flag_names(m)
    if not (set(STACK_WARNING_FLAGS) & fl):
        return False
    c = cfg if cfg is not None else COV_ADJUST_DEFAULTS
    thr = float(c.get("c6_stack_ses_above_species", 0.0) or 0.0)
    if thr > 0 and is_above_species_rank(m) and "stacked_locus_warning" not in fl:
        low_w = float(c.get("c6_stack_sev_low_windows", 3.0))
        mw = _best(m, "mean_windows_per_ref")
        return bool(_best(m, "stack_excess_score") > thr or (0.0 < mw < low_w))
    return True


def stack_severity(m: Mapping[str, Any], cfg: Optional[Mapping[str, Any]] = None) -> float:
    """Severity in [0, 1] of a stacking warning: log10(SES / lo) / log10(span) clamped; 1 with fewer than
    c6_stack_sev_low_windows distinct windows per reference."""
    c = cfg if cfg is not None else COV_ADJUST_DEFAULTS
    mw = _best(m, "mean_windows_per_ref")
    if 0.0 < mw < float(c.get("c6_stack_sev_low_windows", 3.0)):
        return 1.0
    lo = max(float(c.get("c6_stack_sev_ses_lo", 2000.0)), 1e-9)
    span = max(float(c.get("c6_stack_sev_ses_span", 50.0)), 1.0000001)
    ses = max(_best(m, "stack_excess_score"), lo)
    return max(0.0, min(1.0, math.log10(ses / lo) / math.log10(span)))


def stack_cov_factor(m: Mapping[str, Any], cfg: Optional[Mapping[str, Any]] = None) -> float:
    """Multiplier of the Coverage value for a stacking-warned node (1.0 when no warning / the penalty is off)."""
    c = cfg if cfg is not None else COV_ADJUST_DEFAULTS
    if float(c.get("c6_stack_cov_penalty", 0.0)) <= 0 or not stack_warning_active(m, c):
        return 1.0
    fmax, fmin = float(c.get("c6_stack_cov_factor_max", 0.70)), float(c.get("c6_stack_cov_factor_min", 0.30))
    return fmax - (fmax - fmin) * stack_severity(m, c)


def evenness_factor(m: Mapping[str, Any], cfg: Optional[Mapping[str, Any]] = None) -> float:
    """Multiplier in [c6_even_factor_min, 1] for depth unevenness: 1 at gini_occupied <= c6_even_gini_lo, falling linearly to
    c6_even_factor_min at gini_occupied >= c6_even_gini_hi (bounded, monotone, never above 1)."""
    c = cfg if cfg is not None else COV_ADJUST_DEFAULTS
    if float(c.get("c6_even_penalty", 0.0)) <= 0:
        return 1.0
    lo, hi = float(c.get("c6_even_gini_lo", 0.45)), float(c.get("c6_even_gini_hi", 0.85))
    fmin = max(0.0, min(1.0, float(c.get("c6_even_factor_min", 0.80))))
    if hi <= lo:
        return 1.0
    s = max(0.0, min(1.0, (_best(m, "gini_occupied") - lo) / (hi - lo)))
    return 1.0 - (1.0 - fmin) * s


def coverage_display_value(m: Mapping[str, Any], ctx: Optional["SpokeContext"] = None,
                           cfg: Optional[Mapping[str, Any]] = None) -> float:
    """The DISPLAYED Coverage spoke value: the raw value (``_coverage_value``) x the depth-evenness factor x, when a stacking
    warning fires, the stacking-penalty factor. NaN stays NaN. Display and tier only (no classification reads it)."""
    raw = _coverage_value(m)
    if is_na(raw):
        return raw
    c = cov_adjust_settings(ctx, cfg)
    return max(0.0, min(1.0, raw * evenness_factor(m, c) * stack_cov_factor(m, c)))


def stack_reason_text(m: Mapping[str, Any], cfg: Optional[Mapping[str, Any]] = None,
                      ctx: Optional["SpokeContext"] = None) -> str:
    """Plain-text consequence of a stacking warning for this node, quoting the run's own settings: the tier ceiling for its rank
    and the reduced Coverage value. Used by the tier reason, the evidence-line detail and the tooltips."""
    c = cov_adjust_settings(ctx, cfg)
    if is_above_species_rank(m) and float(c.get("c6_stack_above_species_t2", 0.0)) > 0:
        cap = "stacking warning: capped at T2 above species rank"
    else:
        cap = "stacking warning: T3 at best at species rank and below" if not is_above_species_rank(m) else "stacking warning: T3 at best"
    if float(c.get("c6_stack_cov_penalty", 0.0)) > 0:
        v = coverage_display_value(m, ctx, c)
        if not is_na(v):
            cap += f"; Coverage reduced to {v:.2f}"
    return cap


def _robustness_value(m: Mapping[str, Any]) -> float:
    rank = m.get("rank")
    # Unranked nodes grade against the rank resolved by walking down the
    # dominant-descendant chain (unranked_effective_rank), as the classifier does.
    ceiling = _entropy_ceiling_for_rank(m.get("unranked_effective_rank") or rank)
    entropy_val = _best(m, "mean_entropy")
    # mean_hit_uniqueness's real default is 1.0 (not 0.0) whenever UniqWeight
    # wasn't run: read directly rather than via the 0 -> by_sample fallback.
    uniq = float(m.get("mean_hit_uniqueness", 1.0) or 1.0)
    v_ent = max(0.0, min(1.0, 1.0 - (entropy_val / ceiling if ceiling > 0 else 0.0)))
    v_uniq = max(0.0, min(1.0, uniq))
    return (v_ent + v_uniq) / 2.0


def _all(m: Mapping[str, Any], ctx: SpokeContext):
    """(values, infos) in SPOKE_NAMES order."""
    v_dmg, i_dmg = _damage_terms(m, ctx)
    v_idn, i_idn = _identity_terms(m, ctx, i_dmg)
    v_rds, i_rds = _reads_terms(m)
    v_blk, i_blk = _blank_terms(m, ctx)
    values = [v_dmg, coverage_display_value(m, ctx), _posterior_value(m), v_rds, v_blk, _robustness_value(m), v_idn]
    infos = {"Damage": i_dmg, "Identity": i_idn, "Reads": i_rds, "Blank ctrl": i_blk}
    return values, infos


def metrics_to_values(
    m: dict,
    ctx: Optional[SpokeContext] = None,
    terminus_ct: Optional[float] = None,
    udg_treatment: Optional[str] = None,
) -> List[float]:
    """7 normalised [0, 1] spoke values (SPOKE_NAMES order; NaN = N/A) for a
    node metrics dict (TaxonSummary field names or a metrics_json blob).

    ``terminus_ct`` is DEPRECATED and ignored (the live per-position override
    made the GUI differ from the PDF; the damage PANEL still uses it, the spoke
    value does not). ``udg_treatment`` is merged into ``ctx`` (a copy)."""
    ctx = _merge_udg(ctx, udg_treatment)
    values, _ = _all(m or {}, ctx)
    return values


def _merge_udg(ctx: Optional[SpokeContext], udg_treatment: Optional[str]) -> SpokeContext:
    if ctx is None:
        ctx = SpokeContext()
    if udg_treatment and udg_treatment != ctx.udg_treatment:
        from dataclasses import replace
        ctx = replace(ctx, udg_treatment=udg_treatment)
    return ctx


def damage_counted(values: List[float], ctx: Optional[SpokeContext]) -> bool:
    """Whether Damage enters A: measurable AND the library itself
    shows damage (library excess >= LIB_DAMAGED_EXCESS; unknown library -> counted)."""
    ctx = ctx or SpokeContext()
    if is_na(values[0]):
        return False
    if ctx.library_excess is not None and ctx.library_excess < LIB_DAMAGED_EXCESS[ctx.mode]:
        return False
    return True


def relic_display_score(values: List[float], ctx: Optional[SpokeContext] = None) -> float:
    """DEPRECATED (v4 C/A redesign): the single blended RELIC Score no longer exists.
    Thin wrapper kept for external callers: returns the C.A table number computed from
    the spoke values alone (no rank/Identity factor, no library reference); no renderer
    may call it. Use ca_scores() / spoke_panel().ca."""
    ctx = ctx or SpokeContext()
    c = c_score(values, None)
    if is_na(c):
        return NAN
    a_dmg = values[0] if damage_counted(values, ctx) else NAN
    a, _basis, _cap = a_score(values, a_dmg, None)
    return c if is_na(a) else math.sqrt(c * a)


def blank_enriched(values: List[float]) -> bool:
    """True when the Blank spoke is measurable and 0, i.e. the taxon is at least as
    common (per read) in a blank control as in the sample (rate ratio >= 1)."""
    return (not is_na(values[4])) and values[4] <= 0.0


def relic_score_from_metrics(m: dict, ctx: Optional[SpokeContext] = None) -> float:
    """DEPRECATED thin wrapper: the C.A table number (sqrt(C*A), C alone when A is N/A)
    for one node; display only, never the gate composite. NaN when unmeasurable."""
    ctx = ctx or SpokeContext()
    values, _ = _all(m or {}, ctx)
    return ca_scores(values, m or {}, ctx).ca


# ── RELIC C/A two-score redesign (v4): helpers ───────────────────────────────

def wilson_upper(p: float, n: float, z: float = DMG_Z) -> float:
    """One-sided Wilson UPPER bound of a proportion p observed in n trials."""
    if n <= 0:
        return 1.0
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    s = z * math.sqrt(max(0.0, p * (1 - p) / n + z * z / (4 * n * n)))
    return min(1.0, (c + s) / d)


# ── W23: terminal damage as shown in panes / popups / plots ──────────────────
# One definition of "the terminal damage rate of a taxon" for every display that is NOT the
# Damage spoke: the POOLED rate over the first / last 5 aligned positions (sum(count)/sum(denom),
# stored as terminus_ct_5p / terminus_ga_3p). Position 1 alone is NOT used for any gate-like or
# colour-like decision: under -T 0 (local alignment) position 1 is structurally 0 (the terminal
# base is clipped), under -T 1 (whole read) it is ~1.5x the pooled 5-position rate, so it means a
# different thing in the two modes. Units are PERCENT in every display (labels say so).
TERMINAL_WINDOW_POSITIONS = 5


def terminal_damage_summary(m: Optional[Mapping[str, Any]], taxid: Any = None) -> Dict[str, Any]:
    """Pooled terminal rates and the significance-gated peak of one taxon, for display.

    Returns fractions (0-1): ``pooled_ct``/``pooled_ga`` (first/last 5 aligned positions pooled over
    all reads of the clade), their observation counts ``n_ct``/``n_ga`` (0 when the file stores none),
    ``peak_ct``/``peak_ga`` (the exact-binomial, Sidak-gated peak: 0.0 when no terminal rate
    exceeded the interior background significantly), ``lb_ct``/``lb_ga`` (one-sided 95% Wilson lower
    bound of the peak rate; None unless the peak belongs to this taxon itself and counts are stored),
    ``source_taxid``/``source_name`` (the taxon the peak was measured on; may be a descendant),
    ``from_descendant`` and ``measured`` (False: nothing stored)."""
    m = m or {}
    ct, ga = _best(m, "terminus_ct_5p"), _best(m, "terminus_ga_3p")
    n_ct, n_ga = _best(m, "terminus_ct_n"), _best(m, "terminus_ga_n")
    pk_ct, pk_ga = _best(m, "max_terminus_ct_5p"), _best(m, "max_terminus_ga_3p")
    src = str(m.get("damage_peak_source_taxid") or "")
    own = (not src) or (taxid is not None and src == str(taxid))
    # W41b (B1): a merged multi-sample node carries the MAX peak over samples but the SUM of the observation counts, so a
    # Wilson bound from (one sample's peak, all samples' n) would be too tight: no bound for such nodes (bare rate shown).
    n_nonblank = sum(1 for sm in (m.get("by_sample") or {}).values() if not (sm or {}).get("is_negative_control"))
    pooled_counts_mismatch = n_nonblank > 1
    lb_ct = wilson_lower(pk_ct, n_ct) if (own and not pooled_counts_mismatch and pk_ct > 0 and n_ct > 0) else None
    lb_ga = wilson_lower(pk_ga, n_ga) if (own and not pooled_counts_mismatch and pk_ga > 0 and n_ga > 0) else None
    return {
        "pooled_ct": ct, "pooled_ga": ga, "n_ct": n_ct, "n_ga": n_ga,
        "peak_ct": pk_ct, "peak_ga": pk_ga, "lb_ct": lb_ct, "lb_ga": lb_ga,
        "source_taxid": src, "source_name": str(m.get("damage_peak_source_name") or ""),
        "from_descendant": bool(src and not own),
        "measured": bool(ct > 0 or ga > 0 or n_ct > 0 or n_ga > 0 or pk_ct > 0 or pk_ga > 0
                         or m.get("mean_damage_score") is not None),
    }


def pooled_terminal_from_pattern(pat: Optional[Mapping[str, Any]], window: int = TERMINAL_WINDOW_POSITIONS,
                                 min_obs: int = DMG_MIN_OBS) -> Tuple[Optional[float], Optional[float]]:
    """(C->T 5', G->A 3') pooled over the first/last ``window`` positions of a per-position pattern
    (``compute_damage_pattern`` output with its ``ct_5p_n`` / ``ga_3p_n`` observation counts):
    sum(rate * n) / sum(n). A component is None when the pattern carries no counts or fewer than
    ``min_obs`` reference-C (G) observations (a 0.0 from an empty denominator must never read as
    'no damage')."""
    pat = pat or {}

    def _pool(rk: str, nk: str) -> Optional[float]:
        rates, ns = list(pat.get(rk) or [])[:window], list(pat.get(nk) or [])[:window]
        if not rates or len(ns) < len(rates):
            return None
        tot = sum(float(n) for n in ns[:len(rates)])
        if tot < min_obs:
            return None
        return sum(float(r) * float(n) for r, n in zip(rates, ns)) / tot

    return _pool("ct_5p", "ct_5p_n"), _pool("ga_3p", "ga_3p_n")


def peak_rate_text(rate: float, lb: Optional[float]) -> str:
    """'19.4%  (95% lower bound 18.1%)', or 'n/a (no significant excess over the interior background)'
    when the peak is 0 (the gate did not pass); percent units."""
    if not rate or rate <= 0:
        return "n/a (not significant)"
    if lb is None:
        return f"{rate * 100:.1f}%"
    return f"{rate * 100:.1f}%  (95% LB {lb * 100:.1f}%)"


def mean_damage_score_text(score: float) -> str:
    """Per-read mean damage score as a percent (same units as the terminal rates elsewhere)."""
    return f"{score * 100:.1f}%"


def spoke_angle_deg(name: str) -> float:
    """Display angle (degrees CLOCKWISE from north) of a spoke centre: Damage and
    Blank ctrl straddle 12 o'clock (-25.7 / +25.7). Renderers must use this, never a
    hard-coded angle. The data order SPOKE_NAMES is unchanged."""
    step = 360.0 / len(SPOKE_DISPLAY_ORDER)
    return -step / 2.0 + SPOKE_DISPLAY_ORDER.index(name) * step


def a_sector_deg() -> Tuple[float, float]:
    """(start, end) clockwise-from-north angles of the A group sector."""
    step = 360.0 / len(SPOKE_DISPLAY_ORDER)
    return -step, step


def library_reference(rows: Any, ctx: SpokeContext) -> Tuple[float, float, float]:
    """(E_ref, E_root, E_sp): the library's damage reference excess.
    E_root = Damage lower-bound excess of the root row (taxid '1'); E_sp = the REF_K-th
    highest excess among SPECIES rows with >= REF_MIN_OBS terminal observations
    (negative-control rows ignored); E_ref = max(E_root, E_sp). One damaged species is
    not enough (REF_K = 2) so a single noisy taxon cannot declare a modern library damaged."""
    e_root = None
    cand: List[float] = []
    for r in (rows or ()):
        if not r or r.get("is_negative_control"):
            continue
        tid = str(r.get("taxid", ""))
        if tid == "1":
            v, i = _damage_terms(r, ctx)
            e_root = i.get("excess", 0.0) if not is_na(v) else 0.0
            continue
        if str(r.get("rank") or "").strip().lower() not in REF_RANKS:
            continue
        v, i = _damage_terms(r, ctx)
        if is_na(v) or i["n_obs"] < REF_MIN_OBS:
            continue
        cand.append(i["excess"])
    cand.sort(reverse=True)
    e_sp = cand[REF_K - 1] if len(cand) >= REF_K else 0.0
    if e_root is None:
        e_root = ctx.library_excess or 0.0
    return max(e_root, e_sp), e_root, e_sp


def _reference_for(m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[Optional[float], bool]:
    """(E_ref, mixed) for a node: per-sample reference for merged nodes (n-weighted mean
    when all member samples agree on damaged/undamaged; mixed=True when they disagree)."""
    by_s = m.get("by_sample") or {}
    ids = [s for s, sm in by_s.items()
           if s in ctx.library_reference_by_sample and not (sm or {}).get("is_negative_control")]
    if len(ids) > 1:
        refs = [(ctx.library_reference_by_sample[s], max(1.0, _num((by_s[s] or {}).get("hard_reads")
                                                                   or (by_s[s] or {}).get("cumulative_hard_reads"))))
                for s in ids]
        if len({bool(r[0][1]) for r in refs}) > 1:
            return None, True
        tw = sum(w for _r, w in refs)
        return sum(r[0] * w for r, w in refs) / tw, False
    if len(ids) == 1:
        return ctx.library_reference_by_sample[ids[0]][0], False
    e = ctx.library_reference_excess
    if e is None:
        e = ctx.library_excess
    return e, False


def a_damage_component(m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[float, str, Dict[str, Any]]:
    """Per-taxon damage component of A: (value, state, info).
    state: damaged | below_library | inconclusive | no_reference | mixed | na.
    value is NaN for every state except damaged and below_library."""
    v, info = _damage_terms(m, ctx)
    info = dict(info)
    if ctx.udg_treatment in ("partial", "half"):
        info["na"] = "half UDG: terminal damage not comparable"
        return NAN, "na", info
    if is_na(v):
        return NAN, "na", info
    mode = ctx.mode
    if info.get("approx"):
        # W23: the file stores no terminal counts / interior background, so the excess is
        # computed against an ASSUMED background; divergent taxa in an undamaged library
        # exceed the default one (pident 92-96% -> pooled 0.03 -> "damaged").
        # W34: judge from the stored pooled rate (the same data the damage plot summarises) but
        # only when (1) the file's library reference is damaged, (2) the excess over the
        # divergence-raised background clears APPROX_DAMAGED_MARGIN x the damaged threshold.
        # Otherwise inconclusive (never "damaged"). Regenerating the file supplies the counts.
        e_ref0, mixed0 = _reference_for(m, ctx)
        info["e_ref"] = e_ref0
        if mixed0:
            return NAN, "mixed", info
        lib_ok = e_ref0 is not None and e_ref0 >= LIB_DAMAGED_EXCESS[mode]
        if lib_ok and info["excess"] >= APPROX_DAMAGED_MARGIN * TAXON_DAMAGED_EXCESS[mode]:
            info["approx_judged"] = True
            return v, "damaged", info
        info["inconclusive_reason"] = (
            "stored terminal counts / interior background absent (older file); "
            + ("pooled terminal excess too small to separate damage from divergence" if lib_ok
               else "the library shows no damage excess against the file's reference"))
        return NAN, "inconclusive", info
    if info["excess"] >= TAXON_DAMAGED_EXCESS[mode]:
        return v, "damaged", info
    e_ref, mixed = _reference_for(m, ctx)
    info["e_ref"] = e_ref
    if mixed:
        return NAN, "mixed", info
    if e_ref is None or e_ref < LIB_DAMAGED_EXCESS[mode]:
        return NAN, "no_reference", info
    ub = wilson_upper(info["rate"], info["n_obs"])
    info["ub"] = ub
    if max(0.0, ub - info["bg"]) < BELOW_LIBRARY_FRACTION * e_ref:
        return v, "below_library", info
    return NAN, "inconclusive", info


def _gmean(vals: List[float], weights: List[float], floor: float) -> float:
    num = den = 0.0
    for v, w in zip(vals, weights):
        if w <= 0 or is_na(v):
            continue
        num += w * math.log(max(floor, v))
        den += w
    return math.exp(num / den) if den > 0 else NAN


def c_score(values: List[float], m: Optional[Mapping[str, Any]]) -> float:
    """C = classification quality: weighted geometric mean of Coverage, Reads
    (weight 1), Posterior, Robustness (0.5), times a penalty-only Identity factor at
    species rank and below. Damage and Blank ctrl never enter C. NaN when Coverage and
    Reads are both N/A. ``m`` None skips the Identity factor."""
    d = dict(zip(SPOKE_NAMES, values))
    if is_na(d["Coverage"]) and is_na(d["Reads"]):
        return NAN
    keys = list(C_WEIGHTS)
    c = _gmean([d[k] for k in keys], [C_WEIGHTS[k] for k in keys], C_FLOOR)
    if is_na(c):
        return NAN
    if m is not None and not is_na(d["Identity"]):
        rank = str(m.get("unranked_effective_rank") or m.get("rank") or "").strip().lower()
        if rank in C_IDN_RANKS:
            c *= max(C_FLOOR, min(1.0, d["Identity"] / C_IDN_KNEE)) ** C_IDN_EXP
    return c


def a_score(values: List[float], a_dmg: float,
            blank_info: Optional[Mapping[str, Any]] = None) -> Tuple[float, str, bool]:
    """A = authenticity: weighted geometric mean of the per-taxon damage component and the
    (evidence-weighted) Blank spoke value, N/A components dropped; NaN when neither is
    assessable. Evidence-weighted blank veto (see blank_veto_cap). -> (A, basis, capped)."""
    blank = dict(zip(SPOKE_NAMES, values))["Blank ctrl"]
    a = _gmean([a_dmg, blank], [A_WEIGHTS["Damage"], A_WEIGHTS["Blank ctrl"]], A_FLOOR)
    dm, bl = not is_na(a_dmg), not is_na(blank)
    basis = ("damage+blank" if dm and bl else "damage only" if dm else "blank only" if bl else "none")
    capped = False
    if not is_na(a):
        cap = blank_veto_cap(blank_info, blank)
        if cap is not None and a > cap:
            a, capped = cap, True
    return a, basis, capped


@dataclass
class CAResult:
    C: float
    A: float
    basis: str            # damage+blank | damage only | blank only | none
    damage_state: str     # damaged | below_library | inconclusive | no_reference | mixed | na
    ca: float             # sqrt(C*A) (C alone when A is N/A); sorting only, never drawn
    capped: bool          # A capped by the blank veto
    a_dmg: float = NAN
    notes: List[str] = field(default_factory=list)
    damage_reason: str = ""
    c_partial: bool = False   # Coverage N/A: C rests on Reads/Posterior/Robustness only (drawn dashed)


def ca_scores(values: List[float], m: Mapping[str, Any], ctx: Optional[SpokeContext] = None) -> CAResult:
    """The single shared computation of C and A (PDF, GUI, glyphs, post-pass)."""
    ctx = ctx or SpokeContext()
    m = m or {}
    a_dmg, state, dinfo = a_damage_component(m, ctx)
    _bv, binfo = _blank_terms(m, ctx)
    c = c_score(values, m)
    a, basis, capped = a_score(values, a_dmg, binfo)
    notes: List[str] = []
    if state == "below_library":
        notes.append("below library damage")
    elif state == "inconclusive":
        notes.append("inconclusive damage")
    elif state == "mixed":
        notes.append("mixed libraries: damage not judged")
    if capped:
        notes.append("blank-enriched (capped)")
    elif basis == "blank only" and not is_na(a) and a < 0.2:
        notes.append("blank-enriched")
    # Coverage is the main false-positive discriminator: when it cannot be measured C is
    # computed from the remaining spokes and flagged partial (dashed arc/underline, note).
    c_partial = (not is_na(c)) and is_na(dict(zip(SPOKE_NAMES, values))["Coverage"])
    if c_partial:
        notes.append("C without Coverage (partial)")
    ca = c if is_na(a) else (NAN if is_na(c) else math.sqrt(c * a))
    return CAResult(C=c, A=a, basis=basis, damage_state=state, ca=ca, capped=capped,
                    a_dmg=a_dmg, notes=notes, damage_reason=dinfo.get("na", ""), c_partial=c_partial)


# ── ecological context badge (never part of C or A) ──────────────────────────
_ECO_NEUTRAL_REASON = {
    "domesticate_neutral": "domesticate", "gbif_palaeo_conflict": "probably introduced",
    "few_observations": "few records", "pollen_capped": "pollen only",
    "captive_prone_neutral": "captive-prone",
}


def eco_context(m: Mapping[str, Any], ctx: Optional[SpokeContext] = None) -> Tuple[str, str, str]:
    """(state, badge_text, tooltip). state: supported | neutral | implausible | unknown |
    no_record | not_checked | not_provided. Display only: plausibility already weights the
    classifier and the evidence tier; it is NOT part of C or A."""
    m = m or {}
    ctx = ctx or SpokeContext()
    cat = str(m.get("plausibility_category") or "").strip()
    review = str(m.get("plausibility_review") or "").strip()
    fos = _flag(m, "fos_support")
    eco = _flag(m, "eco_support")
    provided = ctx.regional_provided
    if provided is None:
        provided = bool(cat or eco or fos)
    tip_tail = (f"; fossil-table support: {'yes' if fos else 'no'}; review flag: {review or 'none'}. "
                "Plausibility already weights the classifier (regional prior) and the authenticity "
                "tier; it is shown here only as context, not as part of C or A.")
    if cat:
        from .relic_lca import _regional_row_tier
        tier = _regional_row_tier({"plausibility_category": cat})
        low = cat.lower()
        if tier in ("native", "nearby", "broad"):
            src = "fossil" if low.startswith("fossil_") else ("GBIF" if low.startswith("extant_") else "curated")
            text = f"eco: {src}, {tier}" + (" + fossil table" if fos else "")
            state = "supported"
        elif tier == "neutral":
            why = _ECO_NEUTRAL_REASON.get(review, "genus only" if low.startswith("genus_only") else "no evidence either way")
            text, state = f"eco: neutral ({why})", "neutral"
        elif tier == "implausible":
            text, state = "eco: implausible (far fossil range)", "implausible"
        else:
            text, state = "eco: unrecognised category", "unknown"
        return state, text, f"Ecological context (not part of C or A): {cat}; tier {tier}{tip_tail}"
    if eco:
        return "supported", "eco: supported", "Ecological context (not part of C or A): regional support" + tip_tail
    if not provided:
        return ("not_provided", "eco: not provided",
                "Ecological context (not part of C or A): this run had no regional (plausibility) table.")
    if _flag(m, "eco_checked"):
        return ("no_record", "eco: no record",
                "Ecological context (not part of C or A): plausibility was run for this taxon and the "
                "regional table has no deciding record.")
    has_key = "eco_checked" in m or any("eco_checked" in (sm or {}) for sm in (m.get("by_sample") or {}).values())
    if has_key:
        return ("not_checked", "eco: not checked",
                "Ecological context (not part of C or A): the plausibility step does not check this taxon "
                "(bacteria, archaea, fungi, and ranks above genus are outside its scope), so there is "
                "nothing to show. This is not evidence of implausibility.")
    return ("not_checked", "eco: not checked",
            "Ecological context (not part of C or A): not recorded whether this taxon was checked "
            "(file written before the 'checked' flag existed); shown as not checked. Re-run the "
            "classifier to record it. Not evidence of implausibility.")


# ── post-pass: stored display_* fields ───────────────────────────────────────

def contexts_for_summaries(summaries: Any, alignment_mode: Any = None, udg_treatment: Optional[str] = None,
                           negative_samples: Any = None, gate_params: Optional[Mapping[str, Any]] = None,
                           regional_provided: Any = None) -> Dict[str, SpokeContext]:
    """One SpokeContext per sample id from in-memory TaxonSummary objects (run-time
    equivalent of context_from_fillet_connection)."""
    by_s: Dict[str, List[Dict[str, Any]]] = {}
    for s in summaries:
        by_s.setdefault(str(s.sample_id), []).append(s.__dict__)
    neg = {str(x) for x in (negative_samples or [])}
    out: Dict[str, SpokeContext] = {}
    for sid, rows in by_s.items():
        root = next((r for r in rows if str(r.get("taxid")) == "1"), None)
        out[sid] = make_context(alignment_mode=alignment_mode, udg_treatment=udg_treatment,
                                has_negative_control=bool(neg), library_metrics=root,
                                gate_params=gate_params, library_rows=rows,
                                regional_provided=regional_provided)
    return out


def annotate_display_scores(summaries: Any, ctx_by_sample: Mapping[str, SpokeContext]) -> None:
    """Fill the display_* fields of TaxonSummary objects in place (after ALL gating;
    nothing reads them back into a gate)."""
    for s in summaries:
        ctx = ctx_by_sample.get(str(s.sample_id)) or SpokeContext()
        m = s.__dict__
        values, _ = _all(m, ctx)
        res = ca_scores(values, m, ctx)
        s.display_relic_C = res.C
        s.display_relic_A = res.A
        s.display_relic_A_basis = res.basis
        s.display_relic_A_damage_state = res.damage_state
        s.display_relic_CA = res.ca
        s.display_eco_context = eco_context(m, ctx)[1]


def gate_composite_text(m: Optional[Mapping[str, Any]], ctx: Optional["SpokeContext"] = None) -> str:
    """Tooltip/legend text: the classifier's own gate composite (NOT part of C or A),
    rank-aware and built from the run's recorded gate thresholds (shipped defaults,
    marked '(default thresholds)', when the run did not record them).

    Default composite_version 'hybrid_above_genus': species/genus rows are gated by
    v1 alone; rows above genus also need v2 >= v2_min (v2_leaf for a last-surviving
    row). '1' = v1 only; 'hybrid' = v1 and v2 at every rank."""
    m = m or {}
    ctx = ctx or SpokeContext()
    v1 = _best(m, "composite_authenticity")
    v2 = _best(m, "composite_authenticity_v2")
    ver = (ctx.gate_version or GATE_VERSION_DEFAULT).strip()
    rank = str(m.get("unranked_effective_rank") or m.get("rank") or "").strip().lower()
    leaf = ctx.gate_v2_leaf
    v2bar = f"{ctx.gate_v2_min:.2f}" if abs(leaf - ctx.gate_v2_min) < 1e-9 else \
        f"{ctx.gate_v2_min:.2f} ({leaf:.2f} if last)"
    if ver == "1":
        t = f"gate: v1 {v1:.2f} >= {ctx.gate_v1_min:.2f}"
    elif ver == "hybrid":
        t = f"gate: v1 {v1:.2f} >= {ctx.gate_v1_min:.2f}; v2 {v2:.2f} >= {ctx.gate_v2_min:.2f}"
    elif rank in _AT_OR_BELOW_GENUS:
        t = f"gate: v1 {v1:.2f} >= {ctx.gate_v1_min:.2f} (v1 only at genus/species)"
    else:
        t = f"gate: v1 {v1:.2f} >= {ctx.gate_v1_min:.2f}; v2 {v2:.2f} >= {v2bar}"
    if not ctx.gate_recorded:
        t += " [defaults]"
    return t


# ── panel object shared by both renderers ────────────────────────────────────

def _fmt_count(n: float) -> str:
    if n >= 1e6:
        return f"{n / 1e6:.1f}M"
    if n >= 1000:
        return f"{n / 1000:.1f}k"
    return f"{n:.0f}"


@dataclass
class SpokePanel:
    """Everything a renderer needs; computed ONCE by ``spoke_panel``."""
    names: List[str]
    values: List[float]
    labels: List[str]                    # printed value labels (PDF)
    na_reasons: Dict[str, str]
    details: Dict[str, Dict[str, Any]]
    ca: CAResult                         # C, A, basis, damage state, table number
    c_text: str                          # "C 0.98"
    a_text: str                          # "A 0.91" / "A —"
    a_basis_text: str                    # "" / "damage only" / "blank only" / "no A evidence" (+ notes)
    eco_state: str
    eco_text: str                        # "eco: fossil, native"
    eco_tooltip: str
    gate_text: str                       # tooltip / legend / exports only; NOT drawn on the face
    damage_scored: bool                  # Damage enters A (damaged or below-library)
    lib_tick: Optional[float]            # Damage spoke value of the library, if known
    notes: List[str] = field(default_factory=list)       # short footnotes (N/A reasons, ~)
    node_tooltip: List[str] = field(default_factory=list)  # per-node number lines (GUI)
    approximate: bool = False
    damage_muted: bool = False           # Damage measurable but NOT judged (no reference/inconclusive/mixed): grey/hatched
    blank_capped: bool = False           # A capped because the taxon is blank-enriched

    @property
    def relic(self) -> float:            # DEPRECATED alias: the C.A table number
        return self.ca.ca


def spoke_panel(m: Optional[dict], ctx: Optional[SpokeContext] = None) -> SpokePanel:
    """The single shared implementation: values, N/A states, labels, RELIC
    display score, gate-composite line, library tick and per-node tooltip
    lines for one node metrics dict."""
    m = m or {}
    ctx = ctx or SpokeContext()
    values, infos = _all(m, ctx)
    di, ii, ri, bi = infos["Damage"], infos["Identity"], infos["Reads"], infos["Blank ctrl"]
    labels: List[str] = []
    na: Dict[str, str] = {}
    for name, v in zip(SPOKE_NAMES, values):
        if is_na(v):
            if name == "Damage":
                na[name] = di.get("na", "")
            elif name == "Blank ctrl":
                na[name] = bi.get("na", "")
            elif name == "Identity":
                na[name] = ii.get("na", "")
            elif name == "Coverage":
                na[name] = "no coordinate evidence"
            elif name == "Reads":
                na[name] = ri.get("na", "no reads")
            else:
                na[name] = "unmeasurable"
            labels.append("N/A")
            continue
        if name == "Damage":
            lbl = f"{di['excess'] * 100:.0f}% exc."
            lbl = ("~" + lbl) if di.get("approx") else lbl
            labels.append(lbl)
        elif name == "Identity":
            lbl = f"{ii['corrected']:.1f}%"
            labels.append(("~" + lbl) if ii.get("approx") else lbl)
        elif name == "Reads":
            labels.append(_fmt_count(ri["n"]))
        else:
            labels.append(f"{v:.2f}")
    ca = ca_scores(values, m, ctx)
    dstate = ca.damage_state
    scored = dstate in ("damaged", "below_library")
    # dstate "na" with a measured Damage value = half UDG (terminal damage not comparable): A
    # ignores it, so the wedge gets the same neutral not-judged style as the other unjudged states.
    muted = (not is_na(values[0])) and dstate in ("no_reference", "mixed", "inconclusive", "na")
    if muted:
        labels[0] = labels[0] + (" (inconclusive)" if dstate == "inconclusive" else NOT_SCORED_SUFFIX)
    c_text = "C —" if is_na(ca.C) else f"C {ca.C:.2f}"
    a_text = "A —" if is_na(ca.A) else f"A {ca.A:.2f}"
    basis_bits = {"damage only": "damage only", "blank only": "blank only", "none": "no A evidence"}
    a_basis_text = " · ".join([x for x in [basis_bits.get(ca.basis, "")] + ca.notes if x])
    eco_state, eco_text, eco_tip = eco_context(m, ctx)
    capped = ca.capped
    notes: List[str] = []
    for name in SPOKE_NAMES:
        if name in na and na[name]:
            notes.append(f"{name}: N/A ({na[name]})")
    approx = bool(di.get("approx") and not is_na(values[0])) or bool(ii.get("approx"))
    if dstate in ("no_reference", "mixed", "inconclusive", "below_library", "na") and not is_na(values[0]):
        notes.append("A damage: " + _DAMAGE_STATE_TEXT[dstate]
                     + (f" ({ca.damage_reason})" if dstate == "na" and ca.damage_reason else ""))
    if approx:
        notes.append("~ approximate (file predates stored terminal counts)")
    lib_tick = ctx.library_damage_value if (ctx.library_damage_value is not None and not is_na(values[0])) else None

    # per-node tooltip lines (numbers behind each spoke)
    tl: List[str] = []
    if not is_na(values[0]):
        s = (f"Damage: taxon {di['rate'] * 100:.1f}% (95% LB {di['lb'] * 100:.1f}%, "
             f"{_fmt_count(di['n_obs'])} terminal obs{' approx.' if di.get('approx') else ''}) "
             f"vs background {di['bg'] * 100:.1f}%")
        if ctx.library_damage_rate is not None:
            s += f"; library {ctx.library_damage_rate * 100:.1f}%"
        tl.append(s)
        if di.get("peak_ct") or di.get("peak_ga"):
            tl.append(f"   attributed peak (not used for the value): C->T {di['peak_ct'] * 100:.1f}%, "
                      f"G->A {di['peak_ga'] * 100:.1f}%")
        if di["excess"] < 0.0005 or values[0] < 0.2:
            tl.append("   no detectable deamination: expected for modern DNA, UDG-treated or "
                      "exceptionally preserved material; not evidence of a false call")
        if ctx.udg_treatment in ("partial", "half"):
            tl.append("   half UDG: CpG-restricted signal retained")
        tl.append("   A damage state: " + _DAMAGE_STATE_TEXT.get(dstate, dstate)
                  + (f" (taxon excess {di['excess'] * 100:.1f}% vs library reference "
                     f"{(di.get('e_ref') if di.get('e_ref') is not None else (ctx.library_reference_excess or 0)) * 100:.1f}%)"
                     if dstate == "below_library" else ""))
    else:
        tl.append(f"Damage: N/A ({na.get('Damage', '')})")
    tl.append(f"Coverage: {'N/A (no coordinate evidence)' if is_na(values[1]) else f'{values[1]:.2f}'}"
              f"  [primary reference only; above genus = the single most-read genome]")
    tl.append(f"Posterior: mean {_best(m, 'mean_posterior'):.3f}")
    s = f"Reads: {_fmt_count(ri['n'])} incl. descendants"
    if ri.get("direct"):
        s += f" ({_fmt_count(ri['direct'])} direct)"
    if ri.get("rpm"):
        s += f", RPM {float(ri['rpm']):.1f}"
    tl.append(s)
    if ri.get("rel") not in (None, 0) and float(ri["rel"]) < 1e-4:
        tl.append("   very low relative abundance: cross-sample/index-hopping range")
    if is_na(values[4]):
        tl.append(f"Blank ctrl: N/A ({na.get('Blank ctrl', '')})")
    else:
        tl.append(f"Blank ctrl: {bi.get('neg_reads', 0):.1f} blank reads, rate ratio {bi.get('ratio', 0):.3g}"
                  + (" (derived from blank_fraction)" if bi.get("approx") else "")
                  + ("" if bi.get("b") is None else
                     f"; lower-bound ratio {bi['r_lo']:.3g} (evidence weight {bi['evidence']:.2f})"))
        if capped:
            tl.append("   blank-enriched: A capped (lower-bound ratio >= 1 with enough blank reads)")
    tl.append(f"Robustness: {values[5]:.2f}"
              + ("" if m.get("mean_hit_uniqueness") not in (None, 1.0) else
                 "  [UniqWeight may not have run: fully-unique default cannot be distinguished]"))
    if is_na(values[6]):
        tl.append("Identity: N/A (no identity)")
    else:
        tl.append(f"Identity: raw {ii['pident']:.2f}% -> corrected {ii['corrected']:.2f}%"
                  f"{' (approx.)' if ii.get('approx') else ''}, mean qcov {ii['qcov']:.2f}")
    if ctx.alignment_assumed:
        tl.append(f"Alignment mode: {ctx.mode.replace('_', '-')} (assumed; not recorded in this file"
                  f"{', which predates the -T 1 default' if ctx.mode == 'local' else ''})")
    else:
        tl.append(f"Alignment mode: {ctx.mode.replace('_', '-')}")
    if dstate in ("no_reference", "mixed", "inconclusive", "na"):
        tl.append("   A damage state: " + _DAMAGE_STATE_TEXT.get(dstate, dstate)
                  + (f" ({ca.damage_reason})" if ca.damage_reason and dstate == "na" else ""))
    return SpokePanel(
        names=list(SPOKE_NAMES), values=values, labels=labels, na_reasons=na, details=infos,
        ca=ca, c_text=c_text, a_text=a_text, a_basis_text=a_basis_text,
        eco_state=eco_state, eco_text=eco_text, eco_tooltip=eco_tip,
        gate_text=gate_composite_text(m, ctx),
        damage_scored=scored, lib_tick=lib_tick, notes=notes, node_tooltip=tl, approximate=approx,
        damage_muted=muted, blank_capped=capped,
    )


_DAMAGE_STATE_TEXT = {
    "damaged": "damaged: supports authenticity",
    "below_library": "below library damage: possible modern component",
    "inconclusive": "inconclusive: too few terminal observations to tell from the library",
    "no_reference": "not judged: the library shows no damaged reference (modern, UDG-treated or "
                    "exceptionally preserved)",
    "mixed": "not judged: merged libraries disagree on whether the library is damaged",
    "na": "not judged",
}


def spoke_tooltip_text(panel: Optional[SpokePanel] = None) -> str:
    """Tooltip body (GUI) / legend body (PDF legend page): SPOKE_DOCS verbatim,
    followed by per-node numbers when a panel is given. The gate composite lives
    here (not on the chart face)."""
    lines = [f"RELIC-LCA -- {RELIC_FULLNAME}", ""]
    for name in SPOKE_NAMES + ["C", "A", "Ecological context"]:
        lines.append(f"{name}: {SPOKE_DOCS[name]}")
        lines.append("")
    lines.append(ZONE_LEGEND)
    if panel is not None:
        lines += ["", f"This node -- {panel.c_text}; {panel.a_text}"
                      + (f" ({panel.a_basis_text})" if panel.a_basis_text else "")
                      + f"; {panel.eco_text}; {panel.gate_text}", panel.eco_tooltip]
        lines += panel.node_tooltip
        # The notes that the PDF no longer prints under each chart (N/A reasons, not-judged states,
        # approximation, the full eco text) are listed here so nothing is lost.
        extra = [n for n in panel.notes if n]
        if getattr(panel, "_eco_truncated", False) and panel.eco_text:
            extra.append("eco badge (full text): " + panel.eco_text)
        if extra:
            lines += ["", "Notes for this node (N/A and not-judged states):"] + [f"   {n}" for n in extra]
        lines += ["", "N/A = the spoke could not be measured (dashed ghost wedge); it is left out of C/A. "
                      "'Not judged' = measured but not counted (grey, hatched). '~' = approximate value "
                      "(older file without stored terminal counts). Each measure is one line of evidence; "
                      "together they build a case for the call, so read them together (C, A, plausibility "
                      "and blanks), with Posterior, Coverage and the tree context."]
    return "\n".join(lines)


# ══ W3 (2026-11-25): content for the interactive spider chart (hover tooltips + click popups) ══
# DISPLAY ONLY and Qt-free. Every number comes from the SAME objects the PDF/GUI use
# (spoke_panel(): values, labels, details, ca; _best()/ctx for raw inputs), so the popup,
# the tooltip and the PDF never disagree. No spoke or score formula is re-implemented here:
# C/A "what if" numbers call c_score()/a_score(); the few display sub-terms (Robustness
# entropy/uniqueness halves, Identity penalty factor) are unit-tested against the panel values.

SPOKE_ONE_LINE: Dict[str, str] = {
    "Damage": "Excess terminal C->T / G->A deamination above the interior background (95% lower bound); feeds A.",
    "Coverage": "How evenly reads spread along the reference versus random placement, plus the largest gap; feeds C.",
    "Posterior": "Mean EM posterior of the reads, rescaled 0.80 -> 0 and 1.00 -> 1; feeds C.",
    "Reads": "Reads assigned to this taxon and its descendants, log scale; feeds C.",
    "Blank ctrl": "Depletion in blank controls relative to this sample (per-read rate ratio, evidence-weighted); feeds A.",
    "Robustness": "Low read-level ambiguity (entropy) and unique, non-conserved loci; feeds C.",
    "Identity": "Damage-corrected percent identity; only a low species-rank value lowers C (penalty only).",
}
GROUP_ONE_LINE: Dict[str, str] = {
    "C": "Classification quality: is this the right organism at this rank? (Coverage, Reads, Posterior, Robustness, Identity penalty)",
    "A": "Authenticity: does it look ancient/endogenous and not a contaminant? (Damage + Blank ctrl)",
    "eco": "Ecological context badge (never part of C or A): does the regional plausibility table support the taxon here?",
    "tier": "Evidence tier: how many of the assessable evidence lines are met (n/N). A yes/no tally that is NOT the C/A scores and NOT an authenticity verdict.",
}
# (green/yellow-green, yellow/orange, red) interpretation per spoke. Bands are the value bands
# of the 5-zone colour system collapsed to three lines: >= 0.6, 0.2 to < 0.6, < 0.2.
BAND_LABELS: Tuple[str, str, str] = ("Green / yellow-green (value >= 0.6)", "Yellow / orange (0.2 to < 0.6)", "Red (< 0.2)")
SPOKE_BAND_TEXT: Dict[str, Tuple[str, str, str]] = {
    "Damage": (
        "clear terminal deamination in this taxon's own reads, consistent with ancient DNA (supports A). One line of evidence: damaged reads from a misassigned relative look the same, so read it with Coverage and Posterior.",
        "weak or borderline excess: modest damage or few observations. Read it as inconclusive, not as negative.",
        "no detectable excess deamination. Expected for modern DNA, UDG-treated libraries or exceptionally preserved material; it counts against A only when the library itself is damaged and this taxon is confidently below half of it.",
    ),
    "Coverage": (
        "reads are spread over the reference about as evenly as random placement predicts, with no big unexplained gap: the pattern of a genuine genome-wide source.",
        "patchy spread or a sizeable gap: could be a low-depth real taxon or partial stacking. Look at the coverage plot.",
        "reads pile up in a few places (stacking) or leave most of the reference empty: the signature of a conserved-locus false positive. A stacking warning multiplies the value down; uneven depth lowers it a little.",
    ),
    "Posterior": (
        "reads are confidently assigned to this taxon rather than to relatives (mean posterior >= about 0.92). Weak on its own.",
        "mean posterior about 0.84 to 0.92: support is shared with other taxa.",
        "mean posterior below about 0.84: the reads fit other taxa nearly as well. High Posterior with low Coverage is the single-locus stacking signature.",
    ),
    "Reads": (
        "about 200 or more reads: enough for the other spokes to be informative (green at about 1,050).",
        "about 10 to 200 reads: thin; damage, coverage and blank estimates are noisy.",
        "fewer than about 10 reads: too few for reliable damage, coverage or blank estimates.",
    ),
    "Blank ctrl": (
        "per-read rate in the blanks is far below the sample's (effective ratio <= about 0.06): no sign of contamination.",
        "notable presence in the blanks (effective ratio about 0.06 to 0.4): possible contaminant; see the lower bound and blank read count.",
        "about as common per read in the blank as in the sample (effective ratio >= about 0.4): likely contaminant. With a demonstrably enriched ratio and 20 or more blank reads A is capped red.",
    ),
    "Robustness": (
        "little read-level ambiguity and mostly unique loci: the reads point to this clade and not to many others.",
        "moderate ambiguity or partly conserved loci; higher ranks naturally carry more entropy.",
        "highly ambiguous reads or conserved loci. A weak discriminator on the benchmark, so do not over-read it.",
    ),
    "Identity": (
        "damage-corrected identity of about 97.7% or more: the database holds a close relative or the taxon itself; no penalty to C.",
        "about 95.9% to 97.7%: only a more distant relative may be in the database; at species rank this lowers C.",
        "below about 95.9%: the call may be right only at a higher rank (unsampled relative).",
    ),
    "C": (
        "strong, balanced evidence that this is the right organism at this rank. A green C is one line of evidence, not the whole story: false positives built from a true relative's reads can still score green or yellow-green, so read it with A, plausibility and the blanks.",
        "one or more weak spokes (see the C summary): treat the call as tentative and read Coverage and Posterior.",
        "weak evidence for the call at this rank: possible stacking, ambiguity, thin reads or an unsampled relative.",
    ),
    "A": (
        "looks ancient/endogenous (damaged) and not blank-enriched. This cannot detect false positives built from a damaged true relative (C can).",
        "partial or ambiguous authenticity evidence: modest damage, a few blank reads, or damage not comparable to the library.",
        "no support for authenticity, damage below the library reference, or blank-enriched. Modern or UDG-treated libraries cannot show damage: check the A damage state before reading red as 'contaminant'.",
    ),
}
ECO_CATEGORY_TEXT: List[Tuple[str, str]] = [
    ("native", "inside your point/bbox area (or a confirmed local fossil range): the strongest support."),
    ("nearby", "not confirmed locally but present in the wider regional buffer: supportive."),
    ("broad", "present in the broad region only: weakly supportive (counts for eco_support only when the run's minimum tier allows)."),
    ("fossil", "supported by a fossil / palaeo occurrence record ('fossil_native', 'fossil_nearby', ...); also shown with the source (GBIF / fossil / curated)."),
    ("neutral", "no evidence either way (domesticate, few records, pollen only, captive-prone, genus only): neither support nor concern."),
    ("implausible", "far outside the known range: amber outline. Introduced or extinct-elsewhere taxa can still be authentic."),
]

TIER_DEFAULTS: Dict[str, float] = {
    "damage_tier1": 0.05, "damage_tier2": 0.02, "min_breadth": 0.05, "min_posterior": 0.75,
    "max_blank_fraction": 0.10, "blank_rate_ratio_reject": 3.0, "blank_rate_ratio_min_blank_reads": 3.0,
}
TIER_LINE_NAMES: List[str] = [
    "Damage proxy", "Breadth", "Posterior", "Blank fraction", "Ecological (regional)", "Palynology", "Fossil record",
]
_T0_WORDING = "Evidence tier 0: flagged (user-marked contaminant, blank fraction > 0.5, or blank rate ratio >= 3 with >= 3 blank reads)."
_T6_WORDING = ("Evidence tier 6: flagged as likely contamination / blank-associated (user-marked contaminant, blank fraction > 0.5, "
               "or blank rate ratio >= 3 with >= 3 blank reads).")
#: tier numbers that mean "flagged": 0 in files made with the c5 / legacy schemes, 6 in files made with c6
FLAGGED_TIERS = (0, 6)
#: Wording of the LEGACY seven-line scheme (kept for files made with tier_scheme = "legacy" and for older files).
TIER_WORDING_LEGACY: Dict[int, str] = {
    1: "Evidence tier 1: 4 or more evidence lines including a strong damage proxy (mean per-read damage score >= 0.05), no stacking warning.",
    2: "Evidence tier 2: 3 or more evidence lines including a damage proxy (>= 0.02).",
    3: "Evidence tier 3: 2 evidence lines.",
    4: "Evidence tier 4: one evidence line only (not a verdict on whether the taxon is modern).",
    5: "Evidence tier 5: no evidence lines met (present only).",
    0: _T0_WORDING,
    6: _T0_WORDING,
}
#: Wording of the recalibrated scheme "c5" (the previous default; kept selectable). The counts are over
#: the evidence lines that could be ASSESSED for the taxon; the damage gate can lower (never raise) the tier.
TIER_WORDING_C5: Dict[int, str] = {
    1: "Evidence tier 1: every assessable evidence line is met (at least 3 lines).",
    2: "Evidence tier 2: one assessable line is unmet and at least two are met.",
    3: "Evidence tier 3: two assessable lines are unmet and at least one is met.",
    4: "Evidence tier 4: at least one line is met but the rest are not (also the cap for damage clearly below the library's).",
    5: "Evidence tier 5: no evidence line met (present only).",
    0: _T0_WORDING,
    6: _T0_WORDING,
}
#: Wording of the scheme "c6" (the default since W24, 2026-11-26; provisional until validated on real data). Tiers run T1
#: (strongest) to T5; T6 is "flagged". Lines mirror the RELIC spokes (see evidence_tier.py); counts are over assessable lines.
TIER_WORDING_C6: Dict[int, str] = {
    1: "Evidence tier 1 (strongly supported): every assessable evidence line is met, and at least 5 lines could be assessed.",
    2: "Evidence tier 2 (very likely present): strong evidence, with at least three lines met and none unmet except possibly one moderate Coverage shortfall (above species rank a stacking warning counts as such a shortfall); also the highest tier reachable when the damage gate caps the taxon (undamaged or UDG-treated library).",
    3: "Evidence tier 3 (likely present): weaker evidence: at most two assessable lines are unmet and at least two are met; also the highest tier reachable when damage evidence is inconclusive. The reason for a given taxon is shown beside the label.",
    4: "Evidence tier 4 (potentially present): at least one line is met but the rest are not (also the cap for damage clearly below the library's).",
    5: "Evidence tier 5 (possibly present, low support; interpret cautiously): no evidence line met.",
    6: _T6_WORDING,
    0: _T6_WORDING.replace("tier 6", "tier 0"),
}
#: Default wording = the default scheme (c6). Use tier_wording(tier, scheme) for a file's own scheme.
TIER_WORDING: Dict[int, str] = TIER_WORDING_C6
#: TEXT glyph per tier (MetaMerge shape set: hexagon, pentagon, square, diamond, triangle, X). The painted symbols
#: (tree badge, spider centre badge, figures) come from ``tier_symbols``; this table is its text lookalike for places
#: that can only show characters (legend rows, hover tooltips, chart keys). 0 (old schemes) and 6 (c6) both mean flagged.
#: NOTE: the stored ``authenticity_badge`` data column (evidence_tier.BADGES) keeps its legacy characters so result
#: tables stay byte-identical; display always goes through this table / tier_symbols, keyed by the tier number.
from .tier_symbols import TEXT_GLYPHS as _TIER_TEXT_GLYPHS  # noqa: E402
TIER_GLYPHS: Dict[int, str] = dict(_TIER_TEXT_GLYPHS)
#: Short per-tier phrase for legends, hover and chart keys (c6 meaning: the default scheme).
TIER_SHORT: Dict[int, str] = {
    1: "strongly supported: every assessable evidence line met (5 or more lines)",
    2: "very likely present: strong evidence (at most one moderate shortfall, which above species rank can be a stacking warning) or capped by the damage gate",
    3: "likely present: weaker evidence (at most two lines unmet) or capped by the damage gate",
    4: "potentially present: at least one line met",
    5: "possibly present, interpret cautiously: no line met (present only)",
    6: "flagged as likely contamination / blank-associated",
    0: "flagged (contaminant flag or blank enrichment)",
}
#: Size of tier 1 in the benchmark, used by every text that describes how selective tier 1 is, as in the preprint (v1.1.0, T1 guard on):
#: T1 = 459 of 1,242 taxon calls (37.0%) and 53.9% of direct reads over the 14 simulated libraries (the share depends on
#: the data and thresholds). Percentages live only in this constant (the explainer-page tests allow no other tier percentages).
C6_T1_SHARE_PHRASE = "37.0% of the taxa (53.9% of direct reads) across the fourteen simulated libraries"
#: Observed per-tier precision (counts only, no percentages), as in the preprint: 14 simulated libraries; before the T1 guard
#: 3 of 463 T1 taxa were false positives (EAfrica Elephas maximus, Australia Albizia odoratissima and Lasiorhinus krefftii);
#: with the guard (v1.1.0 default) 0 of 459 (the guard also demoted 1 true T1 call, Yukon_varlen Carex gibba); with the guard
#: T2 3 of 227 and T3 4 of 551. The guard thresholds were fitted post hoc on the same 14 libraries (in-sample).
C6_TIER_PRECISION_PHRASE = (
    "Across the fourteen simulated libraries, before the tier-1 guard 3 of 463 tier-1 taxa were false positives (calls to a close "
    "relative of the true taxon, with every assessable evidence line met); with the guard (the default) 0 of 459 were, and the "
    "guard also demoted 1 true tier-1 call. With the guard, 3 of 227 tier-2 taxa and 4 of 551 tier-3 taxa were false positives. "
    "The guard was fitted after the fact on these same libraries (in-sample). A tier cannot catch a call to a near-identical "
    "sister species.")
#: the same phrases for files made with the c5 scheme (flagged = tier 0)
TIER_SHORT_C5: Dict[int, str] = {
    1: "every assessable evidence line met",
    2: "one line unmet",
    3: "two lines unmet",
    4: "at least one line met",
    5: "no line met (present only)",
    0: "flagged (contaminant flag or blank enrichment)",
    6: "flagged (contaminant flag or blank enrichment)",
}
TIER_LEGACY_NOTE = "Files made with the legacy scheme count up to 7 lines instead (tier 1 = 4 or more lines)."
TIER_SCHEMES_KNOWN = ("c6", "c5", "legacy")
TIER_C5_PROVISIONAL_NOTE = "provisional scheme c5: calibrated on simulated benchmarks, not yet validated on real data"
TIER_C6_PROVISIONAL_NOTE = "provisional scheme c6: calibrated on simulated benchmarks, not yet validated on real data"
#: schemes that count only the ASSESSABLE lines (c5, c6)
ASSESSABLE_SCHEMES = ("c6", "c5")


def flag_rule_text(ctx: Optional["SpokeContext"] = None) -> str:
    """W41b (B6): the flagged-tier rule quoted with the run's own numbers (recorded [summary] blank_rate_ratio_reject /
    blank_rate_ratio_min_blank_reads when the file has them, else the shipped defaults, so it is never hard-coded)."""
    tp = getattr(ctx, "tier_params", None) or {}
    try:
        ratio = float(tp.get("summary_blank_rate_ratio_reject", 3.0))
    except (TypeError, ValueError):
        ratio = 3.0
    try:
        nmin = float(tp.get("summary_blank_rate_ratio_min_blank_reads", 3.0))
    except (TypeError, ValueError):
        nmin = 3.0
    ratio_part = (f"blank rate ratio >= {ratio:g} with >= {nmin:g} blank reads" if ratio > 0
                  else "(the blank-rate-ratio rule is switched off in this run)")
    return f"user-marked contaminant, blank fraction > 0.5, or {ratio_part}"


def tier_wording(tier: Optional[int], scheme: Optional[str] = None, ctx: Optional["SpokeContext"] = None) -> str:
    """One-sentence definition of an evidence tier for ``scheme`` ('c6' default; 'c5'; 'legacy' = the seven-line scheme).
    ``ctx`` (optional) lets the flagged tier quote the run's own blank-rule numbers."""
    sch = (scheme or "").strip().lower()
    table = TIER_WORDING_LEGACY if sch == "legacy" else TIER_WORDING_C5 if sch == "c5" else TIER_WORDING_C6
    if tier is None:
        return "no tier recorded"
    if tier in FLAGGED_TIERS:
        rule = flag_rule_text(ctx)
        if sch in ("c5", "legacy"):
            return f"Evidence tier {tier}: flagged ({rule})."
        return f"Evidence tier {tier}: flagged as likely contamination / blank-associated ({rule})."
    return table.get(tier, "no tier recorded")


_CAP_REASON_TEXT: Dict[str, str] = {
    "undamaged_library": "undamaged library",
    "udg_treated": "UDG-treated library",
    "inconclusive": "damage inconclusive",
    "mixed": "damage mixed across samples",
    "below_library": "damage below the library's",
}


def _cap_reason_text(reason: str) -> str:
    r = str(reason or "").strip()
    if r.startswith("damage_"):
        r = r[len("damage_"):]
    if r in _CAP_REASON_TEXT:
        return _CAP_REASON_TEXT[r]
    if r.endswith("_in_damaged_library"):
        return "damage not judged in a damaged library"
    return r.replace("_", " ") or "damage gate"


def _flag_names(m: Mapping[str, Any]) -> set:
    """W41b (B4): flags as a set whether stored as 'a;b' text (pipeline rows) or as a list/tuple/set (GUI node dicts)."""
    f = (m or {}).get("flags")
    if not f:
        return set()
    if isinstance(f, (list, tuple, set, frozenset)):
        return {str(x).strip() for x in f if str(x).strip()}
    return {x.strip() for x in str(f).split(";") if x.strip()}


def tier_reason_text(m: Optional[Mapping[str, Any]], ctx: Optional["SpokeContext"] = None) -> str:
    """W41b (A1): the ACTUAL reason a c6 node is not tier 1, e.g. 'capped at T2: undamaged library' or
    'unmet: Coverage 0.31 < 0.4'. '' for tier 1, flagged tiers, blank-control rows, other schemes or nothing to say.
    T2/T3 plain wording is reason-neutral (a damage cap or any non-coverage unmet line can set them); this supplies the reason."""
    m = m or {}
    if node_tier_scheme(m, ctx) != "c6" or is_blank_control_node(m):
        return ""
    try:
        tier = int(m.get("authenticity_tier"))
    except (TypeError, ValueError):
        return ""
    if tier == 1 or tier in FLAGGED_TIERS:
        return ""
    # W210: the T1 guard capped this species-rank row from T1 to T2 (evidence_tier.apply_t1_guard); the recorded reason wins
    _guard = str(m.get("tier_guard_reason") or "").strip()
    if _guard and tier == 2:
        return f"capped at T2: {_guard}"
    detail = m.get("tier_lines_detail")
    if not detail:
        try:
            from .evidence_tier import evaluate_c6, t0_settings
            detail = evaluate_c6(dict(m), ctx or SpokeContext(), c6_thresholds(ctx), t0_settings(None))["detail"]
        except Exception:
            detail = ""
    lines, extra = parse_tier_detail(detail)
    cap = str(extra.get("cap") or "")
    if cap and ":" in cap:
        n, why = cap.split(":", 1)
        return f"capped at T{n}: {_cap_reason_text(why)}"
    th = c6_thresholds(ctx)
    bits: List[str] = []
    for name, met in lines.items():
        if met is not False:
            continue
        if name == "damage":
            bits.append("Damage below the library's")
        elif name == "coverage":
            if stack_warning_active(m, th):
                bits.append("Coverage: " + stack_reason_text(m, th, ctx))
            else:
                cv = coverage_display_value(m, ctx, th)
                bits.append("Coverage" + (f" {cv:.2f} < {float(th['c5_min_coverage']):g}" if not is_na(cv) else ""))
        elif name == "posterior":
            bits.append(f"Posterior {_best(m, 'mean_posterior'):.2f} < {float(th['c5_min_posterior']):g}")
        elif name == "reads":
            bits.append(f"Direct reads {_best(m, 'direct_hard_reads'):g} < {int(th['c5_min_direct_reads'])}")
        elif name == "blank":
            bits.append(f"Blank ctrl fraction {_best(m, 'blank_fraction'):.2f} > {float(th['c5_max_blank_fraction']):g}")
        elif name == "robustness":
            bits.append(f"Robustness {_robustness_value(m):.2f} < {float(th['c6_min_robustness']):g}")
        elif name == "identity":
            try:
                iv = _all(m, ctx or SpokeContext())[0][SPOKE_NAMES.index("Identity")]
            except Exception:
                iv = NAN
            bits.append("Identity" + (f" {iv:.2f} < {float(th['c6_min_identity']):g}" if not is_na(iv) else ""))
        elif name == "eco":
            bits.append("Ecological plausibility: implausible for the region")
    return ("unmet: " + "; ".join(bits)) if bits else ""


def is_blank_control_node(m: Optional[Mapping[str, Any]]) -> bool:
    """W41b (B11): True for a node that belongs to a blank-control sample (single sample flagged is_negative_control,
    or a merged node whose every sample is a blank). Such rows carry a display-only tier 5 and are not graded."""
    m = m or {}
    if m.get("is_negative_control"):
        return True
    bs = m.get("by_sample") or {}
    return bool(bs) and all((sm or {}).get("is_negative_control") for sm in bs.values())


BLANK_CONTROL_TIER_TEXT = "blank control (not graded)"


def node_tier_phrase(m: Optional[Mapping[str, Any]], ctx: Optional["SpokeContext"] = None) -> str:
    """Long wording of this node's tier for its own scheme, with the flagged-rule numbers of the run and, for c6, the
    actual reason appended (W41b A1/B11/B6). Blank-control rows say 'blank control (not graded)'."""
    m = m or {}
    tier = m.get("authenticity_tier")
    if is_blank_control_node(m):
        return "Blank control sample: " + BLANK_CONTROL_TIER_TEXT + "; its taxa are shown with a display-only tier and are never counted as evidence."
    if tier is None:
        tier, _b = worst_sample_tier_and_badge(m.get("by_sample") or {})
    if tier is None:
        return "no tier recorded"
    base = tier_wording(int(tier), node_tier_scheme(m, ctx), ctx)
    why = tier_reason_text(dict(m, authenticity_tier=tier), ctx)
    return f"{base} [{why}]" if why else base


def node_tier_short(m: Optional[Mapping[str, Any]], ctx: Optional["SpokeContext"] = None) -> str:
    """Short label of this node's tier in ITS OWN scheme (B5: c5 files never get c6 text), with the c6 reason appended."""
    m = m or {}
    if is_blank_control_node(m):
        return BLANK_CONTROL_TIER_TEXT
    try:
        tier = int(m.get("authenticity_tier"))
    except (TypeError, ValueError):
        return ""
    sch = node_tier_scheme(m, ctx)
    if sch == "legacy":
        txt = TIER_WORDING_LEGACY.get(tier, "").split(": ", 1)[-1].rstrip(".")
    elif sch == "c5":
        txt = TIER_SHORT_C5.get(tier, "")
    else:
        txt = TIER_SHORT.get(tier, "")
    why = tier_reason_text(m, ctx)
    return f"{txt} [{why}]" if why else txt


def flagged_tier(scheme: Optional[str] = None) -> int:
    """The tier number that means 'flagged' in ``scheme``: 6 for c6 (the default), 0 for c5 / legacy files."""
    return 0 if (scheme or "").strip().lower() in ("c5", "legacy") else 6


# W13 (2026-11-25): one plain-language sentence per spider element, written for a reader with no background.
# Shown as "In short" at the top of each popup and in the hover tooltips. SHARED CONSTANT: the PDF legend page
# (damage_plots.ca_legend_page) can import it so the printed legend and the GUI use the same words.
SPOKE_IN_SHORT: Dict[str, str] = {
    "Damage": "Does this taxon's DNA show the end-of-fragment wear typical of ancient DNA? High supports 'ancient'; low alone proves nothing.",
    "Coverage": "Are the reads spread along the genome like real DNA, or piled into a few spots? Pile-ups are a classic false-positive sign.",
    "Posterior": "How sure the classifier is that these reads belong to this taxon and not to a close relative.",
    "Reads": "How many reads support this taxon. The more reads, the more reliable every other number is.",
    "Blank ctrl": "Is this taxon much rarer in the blank control than in your sample? If not, it may be a contaminant.",
    "Robustness": "How clear-cut the reads are: do they point to this taxon alone, or fit many taxa about equally well?",
    "Identity": "How closely the reads match the database after allowing for ancient damage. Low suggests the true species is missing.",
    "C": "Classification quality: how well the evidence supports this identification at this rank. One line of evidence (not a probability): read it with A, plausibility and the blanks.",
    "A": "Authenticity: does this taxon look ancient and not like a contaminant? It cannot tell whether the identification is right.",
    "eco": "Does the region's occurrence and fossil record make this taxon plausible here? Context only: it never changes C or A.",
    "tier": "A yes/no tally of the evidence lines that can be assessed for this taxon (n of N met). Not an authenticity verdict and separate from C and A.",
}


@dataclass
class PopupContent:
    """Structured content of one click popup / hover tooltip (Qt-free)."""
    key: str                       # spoke name | "C" | "A" | "eco" | "tier"
    title: str
    value: float                   # normalised value (NaN = N/A or not a banded item)
    headline: str                  # e.g. "0.97 | 18% exc. | scored"
    state: str                     # scored | not_scored | na | info
    state_text: str                # supported / inconclusive / against / not judged / N/A / scored ...
    value_text: str                # printed label ("18% exc.", "0.97", "T2")
    one_line: str
    zone: str                      # zone name, or "na" / "none"
    sections: List[Tuple[str, List[str]]] = field(default_factory=list)
    banded: bool = True            # draw the colour band bar with a marker
    approximate: bool = False
    legacy: bool = False

    def section(self, title: str) -> List[str]:
        for t, ls in self.sections:
            if t == title:
                return ls
        return []

    def text(self) -> str:
        out = [self.title, self.headline, ""]
        for t, ls in self.sections:
            out.append(t.upper())
            out += ls
            out.append("")
        return "\n".join(out)


def _split_doc(doc: str, limit: int = 260) -> Tuple[str, str]:
    """Split a SPOKE_DOCS text at a sentence end into (head, rest); head is at least one sentence and stops
    once it reaches ``limit`` characters. head + ' ' + rest reproduces the text."""
    import re
    parts = re.split(r"(?<=[a-z0-9\)'])\.\s+(?=[A-Z'])", doc)
    if len(parts) <= 1:
        return doc, ""
    head = parts[0] + "."
    k = 1
    while k < len(parts) and len(head) < limit:
        head += " " + parts[k] + ("." if k < len(parts) - 1 or doc.rstrip().endswith(".") else "")
        k += 1
    if k >= len(parts):
        return doc, ""
    rest = doc[len(head):].lstrip()
    return head, rest


def _pc(x: float, d: int = 1) -> str:
    return f"{x * 100:.{d}f}%"


def _v2(v: float) -> str:
    return "N/A" if is_na(v) else f"{v:.2f}"


def _band_index(v: float) -> Optional[int]:
    if is_na(v):
        return None
    return 0 if v >= 0.6 else (1 if v >= 0.2 else 2)


def _band_lines(key: str, v: float) -> List[str]:
    texts = SPOKE_BAND_TEXT.get(key)
    if not texts:
        return []
    act = _band_index(v)
    out = []
    for i, (lab, txt) in enumerate(zip(BAND_LABELS, texts)):
        out.append(("> " if i == act else "") + f"{lab}: {txt}")
    return out


def _pooled_note(m: Mapping[str, Any]) -> List[str]:
    ids = [s for s, sm in (m.get("by_sample") or {}).items() if not (sm or {}).get("is_negative_control")]
    if len(ids) > 1:
        return [f"Merged node: pooled over {len(ids)} samples (terminal counts summed, rates n-weighted, "
                "blank evidence = the pooled blank count, coverage from the primary sample)."]
    return []


def _approx_lines(panel: Optional["SpokePanel"]) -> List[str]:
    if panel is not None and panel.approximate:
        state = getattr(getattr(panel, "ca", None), "damage_state", "")
        tail = ("Damage is called only because the library itself is damaged and the pooled terminal excess "
                "clears a doubled threshold." if state == "damaged" else
                "The damage state is reported as inconclusive: the pooled terminal excess is too small, or the "
                "library shows no damage, so divergence cannot be ruled out without the interior background.")
        return ["~ approximate: this file predates stored terminal counts, so the damage/identity numbers use "
                "the stored pooled rate (observations ~ 2 x reads; background = default raised by the taxon's "
                "divergence). " + tail + " Re-run the classifier for exact values."]
    return []


def _legacy_blank(panel: Optional["SpokePanel"]) -> bool:
    return bool(panel is not None and (panel.details.get("Blank ctrl") or {}).get("approx"))


def _damage_state_short(panel: "SpokePanel") -> Tuple[str, str, str]:
    """(state, state_text, why) for the Damage spoke: scored | not_scored | na."""
    v = panel.values[0]
    st = panel.ca.damage_state
    if is_na(v):
        return "na", "N/A", panel.na_reasons.get("Damage", "")
    return {
        "damaged": ("scored", "supported", "damaged: supports authenticity"),
        "below_library": ("scored", "against", _DAMAGE_STATE_TEXT["below_library"]),
        "inconclusive": ("not_scored", "inconclusive", _DAMAGE_STATE_TEXT["inconclusive"]),
        "no_reference": ("not_scored", "not judged", _DAMAGE_STATE_TEXT["no_reference"]),
        "mixed": ("not_scored", "not judged", _DAMAGE_STATE_TEXT["mixed"]),
        "na": ("not_scored", "not judged", _DAMAGE_STATE_TEXT["na"]),
    }.get(st, ("scored", st, st))


def spoke_state(panel: Optional["SpokePanel"], name: str) -> Tuple[str, str]:
    """(state, text) of a spoke for hover tooltips/popups: scored | not_scored | na."""
    if panel is None:
        return "info", ""
    i = SPOKE_NAMES.index(name)
    if is_na(panel.values[i]):
        return "na", "N/A"
    if name == "Damage":
        s, t, _ = _damage_state_short(panel)
        return s, t
    if name == "Identity":
        return "scored", "scored (penalty only; used in C at species rank and below)"
    return "scored", "scored"


def robustness_terms(m: Mapping[str, Any]) -> Dict[str, float]:
    """Display parts of the Robustness spoke ((entropy part + uniqueness part) / 2); unit-tested
    to equal the panel value."""
    ceiling = _entropy_ceiling_for_rank(m.get("unranked_effective_rank") or m.get("rank"))
    ent = _best(m, "mean_entropy")
    uniq = float(m.get("mean_hit_uniqueness", 1.0) or 1.0)
    v_ent = max(0.0, min(1.0, 1.0 - (ent / ceiling if ceiling > 0 else 0.0)))
    v_uniq = max(0.0, min(1.0, uniq))
    return {"entropy": ent, "ceiling": ceiling, "v_entropy": v_ent, "uniqueness": uniq, "v_uniq": v_uniq,
            "value": (v_ent + v_uniq) / 2.0}


def identity_penalty_factor(values: List[float], m: Mapping[str, Any]) -> Optional[float]:
    """The multiplicative factor Identity applies to C (1.0 = none); None when Identity is N/A or
    the rank is above species. Mirrors c_score() exactly (tested)."""
    idn = dict(zip(SPOKE_NAMES, values))["Identity"]
    if is_na(idn):
        return None
    rank = str(m.get("unranked_effective_rank") or m.get("rank") or "").strip().lower()
    if rank not in C_IDN_RANKS:
        return None
    return max(C_FLOOR, min(1.0, idn / C_IDN_KNEE)) ** C_IDN_EXP


def _c_member_lines(name: str, panel: "SpokePanel", m: Mapping[str, Any]) -> List[str]:
    """How a C spoke enters C: weight, share of the geometric mean and the 'if it were 1.0' effect."""
    if name not in C_WEIGHTS:
        return []
    vals = panel.values
    d = dict(zip(SPOKE_NAMES, vals))
    w = C_WEIGHTS[name]
    tot = sum(C_WEIGHTS[k] for k in C_WEIGHTS if not is_na(d[k]))
    out = []
    if is_na(d[name]):
        out.append(f"{name} is N/A, so it is left out of C (C uses the other spokes"
                   + ("; C is drawn dashed because Coverage is the main false-positive discriminator)." if name == "Coverage" else ")."))
        return out
    out.append(f"Enters C as a weighted geometric mean: weight {w:g} of a total {tot:g} among the measurable C spokes "
               f"({w / tot * 100:.0f}% of the log-average; floor {C_FLOOR}).")
    others = [k for k in C_WEIGHTS if k != name and not is_na(d[k])]
    if d[name] < 0.6 and others:
        alt = list(vals)
        alt[SPOKE_NAMES.index(name)] = 1.0
        c_alt = c_score(alt, m)
        if not is_na(c_alt) and not is_na(panel.ca.C):
            out.append(f"Pulls C down: with {name} at 1.00, C would be {c_alt:.2f} instead of {panel.ca.C:.2f}.")
    elif d[name] >= 0.8:
        out.append(f"Supports C: {name} is in the green band (>= 0.8).")
    return out


def _damage_content(panel: "SpokePanel", m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[List[str], List[str], List[str]]:
    di = panel.details["Damage"]
    v = panel.values[0]
    stt, stxt, swhy = _damage_state_short(panel)
    this: List[str] = [f"Alignment mode: {ctx.mode.replace('_', '-')}{' (assumed)' if ctx.alignment_assumed else ''}; "
                       f"UDG treatment: {ctx.udg_treatment}."]
    if is_na(v):
        this.append(f"State: N/A. Reason: {panel.na_reasons.get('Damage', '') or 'not measurable'}.")
        this.append(f"Terminal observations: {_fmt_count(di.get('n_obs', 0))} (need >= {DMG_MIN_OBS}).")
        why = ["Damage could not be measured for this taxon, so it is left out of A (A uses the remaining component, "
               "or shows a dash when nothing else is assessable)."]
        return this, why, []
    ct, ga = _best(m, "terminus_ct_5p"), _best(m, "terminus_ga_3p")
    n_ct, n_ga = _best(m, "terminus_ct_n"), _best(m, "terminus_ga_n")
    if n_ct + n_ga > 0:
        this.append(f"Terminal C->T (5' end) {_pc(ct)} over {_fmt_count(n_ct)} reference-C observations; "
                    f"G->A (3' end) {_pc(ga)} over {_fmt_count(n_ga)} reference-G observations.")
    else:
        this.append(f"Terminal C->T (5') {_pc(ct)}, G->A (3') {_pc(ga)}; terminal counts are not stored in this file.")
    this.append(f"Mean terminal rate {_pc(di['rate'])}; observations n = {_fmt_count(di['n_obs'])}"
                f"{' (approximated)' if di.get('approx') else ''}; interior background {_pc(di['bg'])}.")
    this.append(f"95% lower bound {_pc(di['lb'])}; excess = lower bound - background = {_pc(di['excess'])} "
                f"(label '{panel.labels[0].split(' (')[0]}').")
    knots = DMG_KNOTS[ctx.mode]
    this.append("Value " + f"{v:.2f}" + ": excess maps through " + ", ".join(f"{_pc(x, 1).rstrip('0').rstrip('.')} -> {y:g}" for x, y in knots)
                + f" ({ctx.mode.replace('_', '-')} knots).")
    e_ref = di.get("e_ref")
    if e_ref is None:
        e_ref = ctx.library_reference_excess
    if e_ref is not None:
        this.append(f"Library damage reference (E_ref): {_pc(e_ref)} excess -> library "
                    f"{'damaged' if e_ref >= LIB_DAMAGED_EXCESS[ctx.mode] else 'NOT damaged'} "
                    f"(threshold {_pc(LIB_DAMAGED_EXCESS[ctx.mode])}).")
    else:
        this.append("Library damage reference: not available for this file (Damage is counted when the taxon itself is damaged).")
    if ctx.library_damage_rate is not None:
        this.append(f"Library-wide terminal rate (tick on the wedge): {_pc(ctx.library_damage_rate)}.")
    this.append(f"State: {stxt} - {swhy}.")
    exc = di["excess"]
    why: List[str] = []
    dmg_thr = TAXON_DAMAGED_EXCESS[ctx.mode]
    st = panel.ca.damage_state
    if st == "damaged":
        why.append(f"Taxon excess {_pc(exc)} >= the 'damaged' threshold {_pc(dmg_thr)}, so Damage counts FOR A "
                   "(weight 1.0 in the A geometric mean with Blank ctrl).")
    elif st == "below_library":
        why.append(f"Taxon excess {_pc(exc)} is confidently below half of the library reference {_pc(e_ref or 0)} "
                   f"(upper bound {_pc(di.get('ub', 0))}), so Damage counts AGAINST A: possible modern component.")
    elif st == "inconclusive":
        why.append(f"Taxon excess {_pc(exc)} is under the damaged threshold, but its upper bound "
                   f"({_pc(di.get('ub', 0))}) is still within half of the library reference {_pc(e_ref or 0)}: "
                   "too few terminal observations to tell it from the library. Left out of A.")
    elif st == "no_reference":
        why.append("The library has no damaged reference (modern, UDG-treated or exceptionally preserved), so a low "
                   "excess is expected and is NOT evidence against the call. Drawn grey/hatched and left out of A.")
    elif st == "mixed":
        why.append("Merged libraries disagree on whether the library is damaged, so Damage is not judged and is left out of A.")
    else:
        why.append(f"Not judged ({panel.ca.damage_reason or 'half UDG: CpG-restricted signal is not comparable'}); left out of A.")
    if v < 0.6 and stt == "scored":
        why.append(f"Wedge value {v:.2f} is below the green band: green needs an excess of about "
                   f"{_pc(knots[2][0], 0)} or more (value 0.8 at {_pc(knots[2][0], 0)}).")
    extra = []
    if stt == "not_scored":
        extra.append("Grey hatched wedge = measured but NOT judged (not part of A). Dashed ghost wedge = could not be measured (N/A).")
    return this, why, extra


def _blank_content(panel: "SpokePanel", m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[List[str], List[str], List[str]]:
    bi = panel.details["Blank ctrl"]
    v = panel.values[4]
    if is_na(v):
        this = [f"N/A: {panel.na_reasons.get('Blank ctrl', 'no blank in run')}.",
                "Blank controls recorded for this run: " + ("yes" if ctx.has_negative_control else "no / unknown") + "."]
        why = ["Without a blank control there is nothing to compare against, so Blank ctrl is left out of A "
               "(A then rests on Damage alone, labelled 'damage only'). A missing blank is NOT evidence of contamination, "
               "and it is not evidence that the taxon is clean either."]
        return this, why, []
    b, ratio = bi.get("neg_reads", 0.0), bi.get("ratio", 0.0)
    this = [f"Blank reads for this taxon: b = {b:.1f}; blank/sample per-read rate ratio = {ratio:.3g}"
            f"{' (derived from the count-based blank fraction; older file)' if bi.get('approx') else ''}."]
    why: List[str] = []
    if bi.get("b") is not None:
        r_lo, e = bi["r_lo"], bi["evidence"]
        lg = e * math.log10(max(r_lo, 1e-12)) + (1.0 - e) * BLANK_PRIOR_LOG10
        this.append(f"Sample reads s = {_fmt_count(bi.get('s', 0))}; ~90% lower-bound ratio r_lo = {r_lo:.3g}; "
                    f"evidence weight e = b/(b+{BLANK_EVID_K:g}) = {e:.2f}.")
        this.append(f"Effective ratio r_eff = 10^({lg:.2f}) = {10 ** lg:.3g}; value = -log10(r_eff)/{BLANK_FULL_LOG10:g} = {v:.2f}.")
        why.append("With only a few blank reads the value is shrunk toward a neutral ratio of 0.1 (e small), so a handful of "
                   "blank reads lowers it mildly instead of zeroing it." if e < 0.5 else
                   f"{b:.0f} blank reads give a fairly firm ratio (evidence weight {e:.2f}), so the value follows the lower-bound ratio.")
    else:
        this.append("Blank read count not recorded (older file): the old ratio-only rule applies, value = -log10(ratio)/2.")
    cap = blank_veto_cap(bi, v)
    if panel.ca.capped and cap is not None:
        why.append(f"A is CAPPED at {cap:.2f}: the lower-bound ratio is >= 1 (as common per read in the blank as in the sample) "
                   f"with enough blank reads (veto ramps in over b = {BLANK_VETO_B_LO:g} to {BLANK_VETO_B_HI:g} and r_lo = "
                   f"{BLANK_VETO_R_LO:g} to {BLANK_VETO_R_HI:g}; full cap {A_BLANK_VETO_CAP}).")
    elif cap is not None:
        why.append(f"Blank veto partly engaged (cap {cap:.2f}) but A is below it.")
    else:
        why.append(f"No veto: r_lo {bi.get('r_lo', ratio):.3g} <= {BLANK_VETO_R_LO:g} or too few blank reads (< {BLANK_VETO_B_LO:g}).")
    why.append(f"Enters A as a geometric-mean component with weight {A_WEIGHTS['Blank ctrl']:g} (equal to Damage).")
    return this, why, []


def _coverage_content(panel: "SpokePanel", m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[List[str], List[str], List[str]]:
    v = panel.values[1]
    reads = _best(m, "evidence_reads")
    this: List[str] = []
    if is_na(v):
        return ([f"N/A: {panel.na_reasons.get('Coverage', 'no coordinate evidence')} (evidence reads with alignment coordinates: {reads:.0f})."],
                ["Coverage could not be measured, so it is left out of C. C is then computed from the other spokes and drawn "
                 "DASHED (partial), because Coverage is the main false-positive discriminator."], [])
    cexp, cobs, cgap = _best(m, "coarse_expected_200"), _best(m, "coarse_breadth_200"), _best(m, "coarse_max_gap_200")
    if _flag(m, "coarse_terms_available") and cexp > 0:
        nb = 200
        this.append(f"Coarse coverage of the primary reference ({nb} bins): bins covered {cobs * nb:.0f} ({_pc(cobs, 0)}), "
                    f"expected under random placement {cexp * nb:.0f} ({_pc(cexp, 0)}); longest gap {cgap * nb:.0f} bins ({_pc(cgap, 0)}).")
    else:
        this.append("Coarse (200-bin) coverage terms are not stored in this file; the 50 bp window terms are used.")
    br = _best(m, "best_reference_breadth")
    this.append(f"Breadth (fraction of the primary reference's bases covered by at least one read): {_pc(br)}; mean number of "
                f"distinct 50 bp windows hit per reference {_best(m, 'mean_windows_per_ref'):.1f}; windows ratio "
                f"(observed/expected) {_best(m, 'windows_ratio'):.2f}.")
    span, efl = _best(m, "best_reference_span"), _best(m, "effective_ref_length")
    if span:
        this.append(f"Bases covered: reads span {_fmt_count(span)} bp of the most-covered reference"
                    + (f" (breadth x total reference length {_fmt_count(br * efl)} bp across all references)." if efl else "."))
    alen = _best(m, "mean_aligned_len")
    if efl and alen and reads:
        this.append(f"Mean depth (approx.): {reads * alen / efl:.3g}x = evidence reads x mean aligned length / total reference length.")
    this.append(f"Evidence reads with coordinates: {reads:.0f}; stack concentration {_best(m, 'stack_concentration'):.2f} "
                f"(share of reads at the single deepest locus); coverage Gini {_best(m, 'coverage_gini'):.2f}.")
    why = []
    if v < 0.6:
        why.append("Pulled down by one or more of: fewer covered bins than random placement would give, a large "
                   "unexplained gap, a low windows ratio, or a high stack concentration (reads piled on one locus).")
    else:
        why.append("Bins covered, gap size and spread are close to what random placement of this many reads predicts.")
    why.append("Shallow but even coverage can score high; deep but stacked coverage scores low. For nodes above genus this "
               "reflects the single most-read genome.")
    _cfg = cov_adjust_settings(ctx)
    _ef, _sf, _raw = evenness_factor(m, _cfg), stack_cov_factor(m, _cfg), _coverage_value(m)
    if not is_na(_raw) and (_ef < 0.9995 or _sf < 0.9995):
        _parts = []
        if _ef < 0.9995:
            _parts.append(f"a depth-evenness factor {_ef:.2f} (reads concentrated in few bins of the covered region; Gini of the "
                          f"occupied-bin depth {_best(m, 'gini_occupied'):.2f})")
        if _sf < 0.9995:
            _parts.append(f"a stacking-warning factor {_sf:.2f} ({stack_reason_text(m, _cfg, ctx).split(';')[0]})")
        why.append(f"The value shown, {v:.2f}, is the spread / gap value {_raw:.2f} multiplied by " + " and by ".join(_parts) + ".")
    why += _c_member_lines("Coverage", panel, m)
    return this, why, []


def _posterior_content(panel: "SpokePanel", m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[List[str], List[str], List[str]]:
    mp = _best(m, "mean_posterior")
    v = panel.values[2]
    this = [f"Mean EM posterior = {mp:.3f}; rescale: (posterior - {POST_FLOOR:g}) / {1 - POST_FLOOR:g} = {v:.2f}.",
            f"Conflicted reads (cross-clade ambiguity): {_best(m, 'conflicted_reads'):.0f}."]
    why = [f"A mean posterior of {mp:.3f} is " + ("high" if mp >= 0.92 else "moderate" if mp >= 0.84 else "low")
           + " on the 0.80 (value 0) to 1.00 (value 1) scale: the posterior is the EM share of the reads' support that "
           "lands on this taxon rather than on its relatives."]
    why += _c_member_lines("Posterior", panel, m)
    return this, why, []


def _reads_content(panel: "SpokePanel", m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[List[str], List[str], List[str]]:
    ri = panel.details["Reads"]
    v = panel.values[3]
    if is_na(v):
        return ["N/A: no reads assigned."], ["Left out of C."], []
    this = [f"Reads incl. descendants (weighted): {_fmt_count(ri['n'])} ({ri['n']:.1f})"
            + (f"; direct: {_fmt_count(ri['direct'])}" if ri.get("direct") else "") + ".",
            f"Log scale: value = log10(n / {READS_HALF:g}) / log10({READS_FULL:g}) = {v:.2f}.",
            "Landmarks: 10 reads -> 0.2, 200 -> 0.6, 1,050 -> 0.8, 5,000+ -> 1."]
    if ri.get("rpm"):
        this.append(f"Reads per million: {float(ri['rpm']):.1f}.")
    if ri.get("rel") not in (None, 0) and float(ri["rel"]) < 1e-4:
        this.append("Very low relative abundance: within the cross-sample / index-hopping range.")
    why = [f"{ri['n']:.0f} reads is " + ("plenty" if v >= 0.6 else "thin" if v >= 0.2 else "very few")
           + " for the damage, coverage and blank estimates to be stable."]
    why += _c_member_lines("Reads", panel, m)
    return this, why, []


def _robust_content(panel: "SpokePanel", m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[List[str], List[str], List[str]]:
    t = robustness_terms(m)
    this = [f"Mean read entropy {t['entropy']:.2f} bits vs this rank's ceiling {t['ceiling']:.2f} -> ambiguity part {t['v_entropy']:.2f} "
            f"(1 - entropy/ceiling).",
            f"UniqWeight mean hit uniqueness {t['uniqueness']:.2f} -> uniqueness part {t['v_uniq']:.2f}.",
            f"Value = mean of the two parts = {t['value']:.2f}."]
    why = []
    if m.get("mean_hit_uniqueness") in (None, 1.0):
        why.append("Hit uniqueness is exactly 1.0: UniqWeight may not have run (a fully-unique default cannot be told from a real 1.0).")
    if t["v_entropy"] < 0.6:
        why.append("The reads' evidence is spread over several taxa (high entropy for this rank), which lowers the ambiguity part.")
    if t["v_uniq"] < 0.6:
        why.append("Many hits fall in conserved (non-unique) loci, which lowers the uniqueness part.")
    why += _c_member_lines("Robustness", panel, m)
    return this, why, []


def _identity_content(panel: "SpokePanel", m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[List[str], List[str], List[str]]:
    ii = panel.details["Identity"]
    v = panel.values[6]
    if is_na(v):
        return [f"N/A: {panel.na_reasons.get('Identity', 'no identity')}."], ["No identity recorded; Identity is not shown and applies no penalty."], []
    this = [f"Raw mean identity {ii['pident']:.2f}% -> damage-corrected {ii['corrected']:.2f}%"
            f"{' (approximate: legacy file)' if ii.get('approx') else ''}.",
            f"Mean query coverage {ii['qcov']:.2f}" + (f" (discount factor {ii['qf']:.2f}: short partial alignments count less)." if ii['qf'] < 1 else " (no discount)."),
            f"Scale: {IDN_FLOOR_PCT:g}% -> 0, {IDN_FLOOR_PCT + IDN_SPAN_PCT:g}% -> 1; value = {v:.2f}."]
    f = identity_penalty_factor(panel.values, m)
    rank = str(m.get("unranked_effective_rank") or m.get("rank") or "").strip().lower() or "unknown"
    if f is None:
        this.append(f"Rank rule: this node's rank ({rank}) is above species, so Identity is shown but applies NO penalty to C.")
        rule = "Identity does not change C at this rank."
    else:
        this.append(f"Rank rule: species rank or below ({rank}): Identity below {C_IDN_KNEE:g} (about 97.7% corrected) multiplies C by "
                    f"(Identity/{C_IDN_KNEE:g})^{C_IDN_EXP:.3f}; penalty-only, never a bonus. Factor here: {f:.3f}.")
        rule = (f"Identity multiplies C by {f:.3f} (a penalty)." if f < 0.999 else "Identity is above the knee, so C is not penalised.")
    why = [rule + " It saturates near 1 for well-represented taxa in damaged libraries, so its only job is to flag a LOW value (unsampled relative).",
           "It cannot expose a false positive whose reads come from a true relative (those align at ~100%)."]
    return this, why, []


def _c_summary_content(panel: "SpokePanel", m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[List[str], List[str], List[str]]:
    d = dict(zip(SPOKE_NAMES, panel.values))
    tot = sum(C_WEIGHTS[k] for k in C_WEIGHTS if not is_na(d[k]))
    this = []
    for k in ("Coverage", "Reads", "Posterior", "Robustness"):
        if is_na(d[k]):
            this.append(f"{k}: N/A (weight {C_WEIGHTS[k]:g}, left out)")
        else:
            this.append(f"{k}: {d[k]:.2f} x weight {C_WEIGHTS[k]:g} ({C_WEIGHTS[k] / tot * 100:.0f}% of the log-average)")
    f = identity_penalty_factor(panel.values, m)
    if is_na(d["Identity"]):
        this.append("Identity: N/A (no penalty)")
    elif f is None:
        this.append(f"Identity: {d['Identity']:.2f}, shown only (above species rank: no penalty)")
    else:
        this.append(f"Identity: {d['Identity']:.2f}, species rank or below -> factor {f:.3f} (penalty-only below {C_IDN_KNEE:g})")
    this.append(f"C = weighted geometric mean (floor {C_FLOOR}) x Identity factor = {_v2(panel.ca.C)}.")
    why = []
    if is_na(panel.ca.C):
        why.append("C is N/A: Coverage and Reads are both unmeasurable.")
    else:
        weak = sorted((k for k in C_WEIGHTS if not is_na(d[k])), key=lambda k: d[k])
        if weak and d[weak[0]] < 0.6:
            why.append(f"Weakest spoke: {weak[0]} {d[weak[0]]:.2f} - a geometric mean lets one weak spoke visibly lower C.")
        else:
            why.append("All measurable C spokes are in the green / yellow-green bands.")
        if panel.ca.c_partial:
            why.append("C is PARTIAL (Coverage is N/A): drawn dashed, never to be read as a confident green.")
        if f is not None and f < 0.999:
            why.append(f"Identity penalty factor {f:.3f} applied at species rank (possible unsampled relative).")
    return this, why, []


def _a_summary_content(panel: "SpokePanel", m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[List[str], List[str], List[str]]:
    ca = panel.ca
    stt, stxt, swhy = _damage_state_short(panel)
    this = [f"Damage component: {_v2(ca.a_dmg)} ({stxt}"
            + (f"; {panel.na_reasons.get('Damage', '')}" if stt == 'na' and panel.na_reasons.get('Damage') else "") + ")",
            f"Blank component: {_v2(panel.values[4])}" + (f" ({panel.na_reasons.get('Blank ctrl', '')})" if is_na(panel.values[4]) else ""),
            f"A = geometric mean of the available components (weight 1 each, floor {A_FLOOR}); basis: {ca.basis}"
            f"{' -> ' + _v2(ca.A) if not is_na(ca.A) else ' -> a dash (nothing assessable)'}."]
    e_ref = ctx.library_reference_excess
    if e_ref is not None:
        this.append(f"Library damage reference: {_pc(e_ref)} excess -> library {'damaged' if e_ref >= LIB_DAMAGED_EXCESS[ctx.mode] else 'NOT damaged'}.")
    why = []
    if is_na(ca.A):
        why.append("A is a dash: no damage evidence was judged and there is no blank control. A dash means no evidence either way, never a perfect score.")
    if is_na(ca.a_dmg) and not is_na(panel.values[0]):
        why.append(f"Damage is measured but not judged ({swhy}), so it is left out of A.")
    if is_na(panel.values[4]):
        why.append("No blank control in the run: Blank ctrl is N/A and A rests on damage only.")
    comps = [(k, v) for k, v in (("Damage", ca.a_dmg), ("Blank ctrl", panel.values[4])) if not is_na(v)]
    if len(comps) == 2:
        lo = min(comps, key=lambda kv: kv[1])
        why.append(f"Both components count (geometric mean): {lo[0]} ({lo[1]:.2f}) is the lower one and pulls A "
                   f"{'down' if lo[1] < 0.6 else 'only slightly'}.")
    elif len(comps) == 1:
        why.append(f"Only {comps[0][0]} ({comps[0][1]:.2f}) is judged, so A equals it.")
    if ca.capped:
        cap = blank_veto_cap(panel.details["Blank ctrl"], panel.values[4])
        why.append(f"Blank veto: A is capped at {cap:.2f} (red) because the taxon is demonstrably as common per read in the blank "
                   f"(lower-bound ratio >= {BLANK_VETO_R_LO:g}) with many blank reads.")
    why.append(f"Veto ramp: no cap at <= {BLANK_VETO_B_LO:g} blank reads or r_lo <= {BLANK_VETO_R_LO:g}; full cap ({A_BLANK_VETO_CAP}) at >= "
               f"{BLANK_VETO_B_HI:g} blank reads and r_lo >= {BLANK_VETO_R_HI:g}; smooth in between.")
    return this, why, []


def node_tier_scheme(m: Optional[Mapping[str, Any]], ctx: Optional[SpokeContext] = None) -> str:
    """The evidence-tier scheme that produced this node's tier: the node's own ``tier_scheme`` field, else the
    scheme recorded in the file's run parameters (ctx), else 'legacy' (older files)."""
    s = str((m or {}).get("tier_scheme") or "").strip().lower()
    if s in TIER_SCHEMES_KNOWN:
        return s
    c = str(getattr(ctx, "tier_scheme", "") or "").strip().lower()
    return c if (c in TIER_SCHEMES_KNOWN and getattr(ctx, "tier_recorded", False)) else "legacy"


def _legacy_defaults(ctx: Optional[SpokeContext]) -> Dict[str, float]:
    """Legacy-scheme thresholds: the file's recorded values, else the shipped code defaults."""
    D = dict(TIER_DEFAULTS)
    tp = getattr(ctx, "tier_params", None) or {}
    if getattr(ctx, "tier_recorded", False):
        for k in ("damage_tier1", "damage_tier2", "min_breadth", "min_posterior", "max_blank_fraction"):
            if k in tp:
                D[k] = float(tp[k])
    return D


def c5_thresholds(ctx: Optional[SpokeContext] = None) -> Dict[str, float]:
    """c5 thresholds in force: the file's recorded values over the shipped code defaults."""
    from .evidence_tier import C5_DEFAULTS
    d: Dict[str, float] = dict(C5_DEFAULTS)
    tp = getattr(ctx, "tier_params", None) or {}
    for k in d:
        if k in tp:
            d[k] = tp[k]
    return d


def c6_thresholds(ctx: Optional[SpokeContext] = None) -> Dict[str, float]:
    """c6 thresholds in force: the file's recorded values over the shipped code defaults (c5 keys are shared)."""
    from .evidence_tier import C5_DEFAULTS, C6_DEFAULTS
    d: Dict[str, float] = dict(C5_DEFAULTS)
    d.update(C6_DEFAULTS)
    tp = getattr(ctx, "tier_params", None) or {}
    for k in d:
        if k in tp:
            d[k] = tp[k]
    return d


def thresholds_source_text(ctx: Optional[SpokeContext], scheme: str) -> str:
    """Where the quoted thresholds come from (honest about older files)."""
    if getattr(ctx, "tier_recorded", False):
        return "Thresholds are the ones recorded in this file's run settings."
    return ("This file does not record its evidence-tier settings, so the shipped code defaults are shown"
            + ("" if scheme == "legacy" else " (they may differ from what the run used)") + ".")


def legacy_evidence_lines(m: Optional[Mapping[str, Any]], ctx: Optional[SpokeContext] = None) -> List[Tuple[str, Optional[bool], str]]:
    """The seven 'evidence lines' of the LEGACY tier (relic_lca.summarize_assignments, legacy scheme):
    (label, met, detail); met None = not assessable (e.g. no blank in the run). Thresholds: the file's recorded
    values, else the shipped code defaults."""
    m = m or {}
    ctx = ctx or SpokeContext()
    D = _legacy_defaults(ctx)
    dmg, br, post = _best(m, "mean_damage_score"), _best(m, "best_reference_breadth"), _best(m, "mean_posterior")
    bf = _best(m, "blank_fraction")
    out: List[Tuple[str, Optional[bool], str]] = [
        (TIER_LINE_NAMES[0], dmg >= D["damage_tier2"], f"mean per-read damage score {dmg:.3f} (needs >= {D['damage_tier2']:g}; tier 1 needs >= {D['damage_tier1']:g})"),
        (TIER_LINE_NAMES[1], br >= D["min_breadth"], f"best reference breadth {br:.3f} (needs >= {D['min_breadth']:g})"),
        (TIER_LINE_NAMES[2], post >= D["min_posterior"], f"mean posterior {post:.3f} (needs >= {D['min_posterior']:g})"),
    ]
    if ctx.has_negative_control is True:
        out.append((TIER_LINE_NAMES[3], bf <= D["max_blank_fraction"], f"blank fraction {bf:.3f} (needs <= {D['max_blank_fraction']:g})"))
    else:
        out.append((TIER_LINE_NAMES[3], None, "not assessable: no blank control in the run (the line can never be met)"))
    for lab, key in ((TIER_LINE_NAMES[4], "eco_support"), (TIER_LINE_NAMES[5], "pal_support"), (TIER_LINE_NAMES[6], "fos_support")):
        out.append((lab, _flag(m, key), "supported by the run's table" if _flag(m, key) else "no support (or no such table provided)"))
    return out


C5_LINE_LABELS: Dict[str, str] = {
    "damage": "Damage", "coverage": "Coverage", "posterior": "Posterior", "reads": "Direct reads",
    "blank": "Blank control", "support": "Regional / pollen / fossil support", "stacking": "No stacking warning",
}
#: c6 lines: the RELIC spokes (Damage, Coverage, Posterior, Reads, Blank ctrl, Robustness, Identity) + ecological plausibility.
C6_LINE_LABELS: Dict[str, str] = {
    "damage": "Damage", "coverage": "Coverage", "posterior": "Posterior", "reads": "Direct reads",
    "blank": "Blank ctrl", "robustness": "Robustness", "identity": "Identity", "eco": "Ecological plausibility",
}
_ALL_LINE_KEYS = set(C5_LINE_LABELS) | set(C6_LINE_LABELS)
_C5_DAMAGE_TEXT: Dict[str, str] = {
    "damaged": "this taxon shows damage above the background",
    "below_library": "this taxon is clearly less damaged than the rest of a damaged library (tier capped)",
    "inconclusive": "damage evidence is inconclusive (not counted; tier capped in a damaged library)",
    "mixed": "damage evidence is mixed (not counted; tier capped in a damaged library)",
    "udg_treated": "the library was UDG-treated, so damage cannot be judged (not counted; tier capped)",
    "undamaged_library": "the library shows no damage to compare with (not counted; tier capped)",
}


def damage_state_text(state: str, ctx: Optional[SpokeContext] = None) -> str:
    """W41b (B2): line text for a damage state. 'in a damaged library' is said only when the library really is damaged
    (old files without stored counts are 'inconclusive' whatever the library is)."""
    det = _C5_DAMAGE_TEXT.get(state, "")
    if state in ("inconclusive", "mixed"):
        lib = getattr(ctx, "library_damaged", None)
        suffix = "tier capped in a damaged library" if lib is True else "tier capped" + (
            "; the library shows no damage" if lib is False else "")
        det = ("damage evidence is inconclusive" if state == "inconclusive" else "damage evidence is mixed") + f" (not counted; {suffix})"
    return det


def parse_tier_detail(detail: Any) -> Tuple[Dict[str, Optional[bool]], Dict[str, str]]:
    """Split a ``tier_lines_detail`` string (evidence_tier.evaluate_c5) into ({line: met|unmet|None}, {extra: value})."""
    lines: Dict[str, Optional[bool]] = {}
    extra: Dict[str, str] = {}
    for part in str(detail or "").split(";"):
        if "=" not in part:
            continue
        k, v = part.split("=", 1)
        k, v = k.strip(), v.strip()
        if k in _ALL_LINE_KEYS:
            lines[k] = True if v == "met" else False if v == "unmet" else None
        else:
            extra[k] = v
    return lines, extra


def c5_evidence_lines(m: Optional[Mapping[str, Any]], ctx: Optional[SpokeContext] = None) -> List[Tuple[str, Optional[bool], str]]:
    """The assessable-lines view of the c5 tier: (label, met, detail), from the node's own ``tier_lines_detail``
    (falls back to re-evaluating the lines from the node's numbers when a file lacks it)."""
    m = m or {}
    ctx = ctx or SpokeContext()
    th = c5_thresholds(ctx)
    lines, extra = parse_tier_detail(m.get("tier_lines_detail"))
    if not lines:
        try:
            from .evidence_tier import evaluate_c5, t0_settings
            res = evaluate_c5(dict(m), ctx, th, t0_settings(None))
            lines, extra = dict(res["lines"]), {"damage_state": res["damage_state"]}
        except Exception:
            lines, extra = {}, {}
    cov = _coverage_value(m)
    out: List[Tuple[str, Optional[bool], str]] = []
    for name in C5_LINE_LABELS:
        if name not in lines:
            continue
        met = lines[name]
        if name == "damage":
            det = damage_state_text(extra.get("damage_state", ""), ctx)
            if not det:
                st = extra.get("damage_state", "")
                det = ("this taxon's damage could not be judged (not counted; tier capped)" if st else "damage state not recorded")
        elif name == "coverage":
            det = ("no coordinate evidence stored: not assessable" if met is None
                   else f"Coverage value {cov:.2f} (needs >= {th['c5_min_coverage']:g})")
        elif name == "posterior":
            det = f"mean posterior {_best(m, 'mean_posterior'):.3f} (needs >= {th['c5_min_posterior']:g})"
        elif name == "reads":
            det = f"{_best(m, 'direct_hard_reads'):g} direct reads (needs >= {int(th['c5_min_direct_reads'])})"
        elif name == "blank":
            det = ("not assessable: no blank control in the run" if met is None
                   else f"blank fraction {_best(m, 'blank_fraction'):.3f} (needs <= {th['c5_max_blank_fraction']:g}, and no blank veto on A)")
        elif name == "support":
            det = ("supported by the regional, pollen or fossil table" if met
                   else "no support found (a missing table is never held against the taxon)")
        else:  # stacking
            if met is None:
                continue
            det = "a stacking warning fired (reads piled on a short stretch): counts as one unmet line"
        out.append((C5_LINE_LABELS[name], met, det))
    return out


def c6_evidence_lines(m: Optional[Mapping[str, Any]], ctx: Optional[SpokeContext] = None) -> List[Tuple[str, Optional[bool], str]]:
    """The assessable-lines view of the c6 tier: (label, met, detail), one per RELIC spoke (Damage, Coverage, Posterior,
    Reads, Blank ctrl, Robustness, Identity) plus Ecological plausibility. From the node's own ``tier_lines_detail`` (falls
    back to re-evaluating from the node's numbers). The quantities are the spokes' own (shared implementation)."""
    m = m or {}
    ctx = ctx or SpokeContext()
    th = c6_thresholds(ctx)
    lines, extra = parse_tier_detail(m.get("tier_lines_detail"))
    if not lines:
        try:
            from .evidence_tier import evaluate_c6, t0_settings
            res = evaluate_c6(dict(m), ctx, th, t0_settings(None))
            lines, extra = dict(res["lines"]), {"damage_state": res["damage_state"]}
        except Exception:
            lines, extra = {}, {}
    cov = coverage_display_value(m, ctx, th)
    try:
        values, _infos = _all(m, ctx)
        by = dict(zip(SPOKE_NAMES, values))
    except Exception:
        by = {}
    rob = _robustness_value(m)
    out: List[Tuple[str, Optional[bool], str]] = []
    for name in C6_LINE_LABELS:
        if name not in lines:
            continue
        met = lines[name]
        if name == "damage":
            det = damage_state_text(extra.get("damage_state", ""), ctx)
            if not det:
                st = extra.get("damage_state", "")
                det = ("this taxon's damage could not be judged (not counted; tier capped)" if st else "damage state not recorded")
        elif name == "coverage":
            if stack_warning_active(m, th):
                det = ("a stacking warning fired (reads piled on a short stretch or on conserved loci): the Coverage line is unmet, "
                       "so the taxon is never tier 1 (" + stack_reason_text(m, th, ctx) + ")")
            elif met is None:
                det = "no coordinate evidence stored: not assessable"
            else:
                det = f"Coverage value {cov:.2f} (needs >= {th['c5_min_coverage']:g}; includes the stacking check and depth evenness)"
        elif name == "posterior":
            det = f"mean posterior {_best(m, 'mean_posterior'):.3f} (needs >= {th['c5_min_posterior']:g})"
        elif name == "reads":
            det = f"{_best(m, 'direct_hard_reads'):g} direct reads (needs >= {int(th['c5_min_direct_reads'])})"
        elif name == "blank":
            det = ("not assessable: no blank control in the run" if met is None
                   else f"blank fraction {_best(m, 'blank_fraction'):.3f} (needs <= {th['c5_max_blank_fraction']:g}, and no blank veto on A)")
        elif name == "robustness":
            det = ("not assessable: no entropy / uniqueness recorded" if met is None
                   else f"Robustness value {rob:.2f} (needs >= {th['c6_min_robustness']:g})")
        elif name == "identity":
            iv = by.get("Identity", NAN)
            det = (f"Identity value {iv:.2f} (needs >= {th['c6_min_identity']:g})" if met is not None else
                   "not assessable: Identity is judged only at species rank (or below) and when identity is measurable")
        else:  # eco
            if met is True:
                det = "supported by the regional table or by the pollen / fossil support"
            elif met is False:
                det = "the plausibility step judged this taxon implausible for the region"
            else:
                det = "not assessable: no plausibility result for this taxon (neutral, no record, not checked or no table); never held against it"
        out.append((C6_LINE_LABELS[name], met, det))
    return out


def tier_lines(m: Optional[Mapping[str, Any]], ctx: Optional[SpokeContext] = None) -> List[Tuple[str, Optional[bool], str]]:
    """Evidence lines of this node's own tier scheme (c6 / c5: assessable lines; legacy: the seven lines)."""
    sch = node_tier_scheme(m, ctx)
    if sch == "c6":
        return c6_evidence_lines(m, ctx)
    if sch == "c5":
        return c5_evidence_lines(m, ctx)
    return legacy_evidence_lines(m, ctx)


def evidence_lines(m: Optional[Mapping[str, Any]], ctx: Optional[SpokeContext] = None) -> List[Tuple[str, Optional[bool], str]]:
    """Evidence lines behind the node's tier, for the node's own scheme (see tier_lines)."""
    return tier_lines(m, ctx)


def tier_counts(m: Optional[Mapping[str, Any]], ctx: Optional[SpokeContext] = None) -> Tuple[int, int]:
    """(n met, N) for the centre badge 'n/N'. c5: tier_lines_met / tier_lines_assessable (of the sample that sets
    the shown tier); legacy: the seven lines recomputed from the node's numbers (N = 7). The stored n_support_lines
    is not used (the viewer payload re-derives it for merged nodes)."""
    m = m or {}
    _sch = node_tier_scheme(m, ctx)
    if _sch in ASSESSABLE_SCHEMES:
        try:
            if m.get("tier_lines_met") is not None and m.get("tier_lines_assessable") is not None \
                    and int(m.get("tier_lines_assessable") or 0) > 0:
                return int(m["tier_lines_met"]), int(m["tier_lines_assessable"])
        except (TypeError, ValueError):
            pass
        ls = tier_lines(m, ctx)
        ass = [x for x in ls if x[1] is not None]
        return sum(1 for x in ass if x[1]), len(ass)
    ls = legacy_evidence_lines(m, ctx)
    return sum(1 for _l, met, _d in ls if met), 7


def evidence_line_count(m: Optional[Mapping[str, Any]], ctx: Optional[SpokeContext] = None) -> int:
    """Number of evidence lines met (see tier_counts)."""
    return tier_counts(m, ctx)[0]


def tier_fraction_text(m: Optional[Mapping[str, Any]], ctx: Optional[SpokeContext] = None) -> str:
    """'n/N' for the centre badge."""
    n, tot = tier_counts(m, ctx)
    return f"{n}/{tot}"


def tier_scheme_label(scheme: str) -> str:
    return ("scheme c6, provisional" if scheme == "c6" else "scheme c5, provisional" if scheme == "c5"
            else "legacy seven-line scheme")


def tier_numbers(scheme: Optional[str] = None) -> Tuple[int, ...]:
    """Tier numbers of ``scheme`` in display order, strongest first, flagged last: c6 1..6; c5 / legacy 1..5 then 0."""
    return (1, 2, 3, 4, 5, 6) if (scheme or "").strip().lower() not in ("c5", "legacy") else (1, 2, 3, 4, 5, 0)


def tier_legend_text(scheme: Optional[str] = None, ctx: Optional[SpokeContext] = None) -> str:
    """Multi-line plain-text definition of the evidence tier for ``scheme`` ('c6' default / 'c5' / 'legacy'), with the
    thresholds from ``ctx`` (the file's recorded values) or the shipped code defaults. Used by tooltips."""
    _s = (scheme or "").strip().lower()
    sch = _s if _s in ("legacy", "c5") else "c6"
    glyph = TIER_GLYPHS
    if sch == "c6":
        th = c6_thresholds(ctx)
        head = ["Evidence tier (scheme c6, provisional): a yes/no tally of the evidence lines that can be assessed for this taxon; "
                "tier 1 is the strongest overall support (every assessable line met, including the taxon's own damage where it "
                "can be judged) and tier 6 means flagged.",
                "NOT an authenticity verdict and NOT the C and A scores. " + TIER_C6_PROVISIONAL_NOTE + ".",
                f"Lines (the RELIC spokes, plus ecology): damage; Coverage >= {th['c5_min_coverage']:g} (no stacking warning; "
                "a warning lowers the Coverage value and makes the line unmet); "
                f"posterior >= {th['c5_min_posterior']:g}; direct reads >= {int(th['c5_min_direct_reads'])}; "
                f"blank fraction <= {th['c5_max_blank_fraction']:g} (only when the run has a blank control); "
                f"Robustness >= {th['c6_min_robustness']:g}; Identity >= {th['c6_min_identity']:g} (species rank only); "
                "ecological plausibility (supported = met, implausible = unmet; pollen / fossil support counts as support). "
                "A missing blank control or plausibility result is left out, never held against the taxon; damage that cannot be "
                "judged caps the tier instead (see the damage gate). "
                "Tier 2 tolerates only a moderate Coverage shortfall (Coverage value still at least "
                f"{th['c6_t2_min_coverage']:g}); any other unmet line or a deeper coverage shortfall makes the taxon tier 3. "
                + ("A stacking warning is never tier 1: above species rank it is capped at tier 2 (when that is its only shortfall), "
                   "at species rank and below it makes the taxon tier 3 at best."
                   if float(th.get("c6_stack_above_species_t2", 0.0)) > 0 else
                   "A stacking warning makes the taxon tier 3 at best.")]
    elif sch == "c5":
        th = c5_thresholds(ctx)
        head = ["Evidence tier (scheme c5, provisional): a yes/no tally of the evidence lines that can be assessed for this taxon.",
                "NOT an authenticity verdict and NOT the C and A scores. " + TIER_C5_PROVISIONAL_NOTE + ".",
                f"Lines: damage; Coverage >= {th['c5_min_coverage']:g}; posterior >= {th['c5_min_posterior']:g}; "
                f"direct reads >= {int(th['c5_min_direct_reads'])}; blank fraction <= {th['c5_max_blank_fraction']:g} "
                "(only when the run has a blank control); regional/pollen/fossil support (bonus). "
                "A line that cannot be assessed is left out, never held against the taxon."]
    else:
        D = _legacy_defaults(ctx)
        head = ["Evidence tier (legacy seven-line scheme): a count of up to 7 yes/no evidence lines.",
                "NOT an authenticity verdict and NOT the C and A scores.",
                f"Lines: damage proxy >= {D['damage_tier2']:g}; breadth >= {D['min_breadth']:g}; posterior >= {D['min_posterior']:g}; "
                f"blank fraction <= {D['max_blank_fraction']:g} (needs a blank control); regional support; pollen support; fossil support."]
    body = [f"  {glyph[t]} {tier_wording(t, sch, ctx)}" for t in tier_numbers(sch)]
    return "\n".join(head + body)


def tier_tooltip_text(m: Optional[Mapping[str, Any]], ctx: Optional[SpokeContext] = None) -> str:
    """Tooltip for a node's evidence-tier badge/row: its own n/N and scheme, then the legend for that scheme."""
    m = m or {}
    sch = node_tier_scheme(m, ctx)
    first = ""
    if m.get("authenticity_tier") is not None:
        first = (f"This taxon: tier {int(m['authenticity_tier'])}, {tier_fraction_text(m, ctx)} evidence lines met"
                 + (" of those assessable" if sch in ASSESSABLE_SCHEMES else "") + ".")
        if is_blank_control_node(m):
            first += " This is a blank-control row (not graded)."
        else:
            _why = tier_reason_text(m, ctx)    # W41b (A1): the actual reason beside the reason-neutral T2/T3 wording
            if _why:
                first += f" Why: {_why}."
        first += "\n"
    return first + tier_legend_text(sch, ctx)


def tier_mismatch_hint(tier: Optional[int], panel: Optional["SpokePanel"], scheme: Optional[str] = None) -> str:
    """One-line hint when the evidence tier looks better than C/A (tier 1-2 with A N/A or C low)."""
    if tier is None or panel is None or tier in FLAGGED_TIERS or tier > 2:
        return ""
    bits = []
    if is_na(panel.ca.A):
        bits.append("A is not assessed")
    if not is_na(panel.ca.C) and panel.ca.C < 0.5:
        bits.append(f"C is low ({panel.ca.C:.2f})")
    if not bits:
        return ""
    if (scheme or "").lower() in ASSESSABLE_SCHEMES:
        return ("Hint: the evidence tier is a yes/no tally of the lines that could be assessed; it does not weigh how strong each "
                "line is. " + " and ".join(bits).capitalize() + ": read C and A first.")
    return ("Hint: this evidence tier counts the legacy damage proxy and read-level support lines; it ignores Coverage, "
            "read counts and the per-taxon A. " + " and ".join(bits).capitalize() + ": read C and A first.")


def _tier_content(panel: Optional["SpokePanel"], m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[List[str], List[str], List[str], Optional[int], str]:
    tier = m.get("authenticity_tier")
    if tier is None:
        tier, _ = worst_sample_tier_and_badge(m.get("by_sample") or {})
    scheme = node_tier_scheme(m, ctx)
    lines = tier_lines(m, ctx)
    nmet, ntot = tier_counts(m, ctx)
    if scheme in ASSESSABLE_SCHEMES:
        this = [f"Evidence lines met: {nmet} of the {ntot} that could be assessed for this taxon ({tier_scheme_label(scheme)}; "
                "a merged node shows the worst tier across its samples, and n/N comes from that sample)."]
    else:
        this = [f"Evidence lines met: {nmet}/{ntot} ({tier_scheme_label(scheme)}; recomputed from this node's numbers; a merged node "
                "shows the worst tier across its samples)."]
    for lab, met, det in lines:
        this.append(("[x] " if met else "[ ] " if met is False else "[-] ") + f"{lab}: {det}")
    this.append(("This node: " + node_tier_phrase(dict(m, authenticity_tier=tier), ctx)) if tier is not None else "No tier recorded for this node.")
    if scheme == "c6":
        th = c6_thresholds(ctx)
        this.append(f"Thresholds: Coverage >= {th['c5_min_coverage']:g}, posterior >= {th['c5_min_posterior']:g}, "
                    f"direct reads >= {int(th['c5_min_direct_reads'])}, blank fraction <= {th['c5_max_blank_fraction']:g}, "
                    f"Robustness >= {th['c6_min_robustness']:g}, Identity >= {th['c6_min_identity']:g}; tier 1 needs at least "
                    f"{int(th['c6_min_lines_for_t1'])} assessable lines; tier 2 needs at least three met and no unmet line except "
                    f"a moderate Coverage shortfall (Coverage value >= {th['c6_t2_min_coverage']:g}). Flagged (tier 6): {flag_rule_text(ctx)}. "
                    + thresholds_source_text(ctx, scheme))
        _l, ex = parse_tier_detail(m.get("tier_lines_detail"))
        if ex.get("cap"):
            this.append(f"Damage gate: this tier was lowered by the damage gate ({ex['cap']}); damage can only lower a tier, never raise it.")
        if str(m.get("tier_guard_reason") or "").strip() and tier == 2:
            this.append("T1 guard: every evidence line was met, but this species-level row was capped at tier 2 because "
                        + str(m.get("tier_guard_reason")).strip() + ". The guard changes only the tier shown: no read assignment or "
                        "classification changes. Switch it off with [authenticity] c6_t1_guard = false (wizard: Advanced page, Evidence tier).")
    elif scheme == "c5":
        th = c5_thresholds(ctx)
        this.append(f"Thresholds: Coverage >= {th['c5_min_coverage']:g}, posterior >= {th['c5_min_posterior']:g}, "
                    f"direct reads >= {int(th['c5_min_direct_reads'])}, blank fraction <= {th['c5_max_blank_fraction']:g}. "
                    + thresholds_source_text(ctx, scheme))
        _l, ex = parse_tier_detail(m.get("tier_lines_detail"))
        if ex.get("cap"):
            this.append(f"Damage gate: this tier was lowered by the damage gate ({ex['cap']}); damage can only lower a tier, never raise it.")
    else:
        D = _legacy_defaults(ctx)
        this.append(f"Thresholds: damage {D['damage_tier2']:g}/{D['damage_tier1']:g}, breadth {D['min_breadth']:g}, posterior {D['min_posterior']:g}, "
                    f"blank fraction <= {D['max_blank_fraction']:g}. " + thresholds_source_text(ctx, scheme))
    why = [tier_wording(t, scheme, ctx) for t in tier_numbers(scheme)]
    hint = tier_mismatch_hint(tier, panel, scheme)
    extra = [hint] if hint else []
    if scheme == "c6":
        extra.append("This number is NOT an authenticity verdict and is separate from C and A: it is a yes/no tally over the "
                     "lines that could be assessed (the RELIC spokes Damage, Coverage, Posterior, Reads, Blank ctrl, Robustness, "
                     "Identity, plus ecological plausibility). Tier 1 is the strongest overall support and needs every "
                     "assessable line met, including the taxon's own damage where it can be judged; tier 2 tolerates only a moderate Coverage shortfall; tier 3 allows two unmet "
                     "lines (with at least two met); tier 6 means flagged. It is " + TIER_C6_PROVISIONAL_NOTE + ". In simulated "
                     "benchmarks tier 1 held " + C6_T1_SHARE_PHRASE + " and none in undamaged or UDG-treated libraries "
                     "(capped at tier 2). Multi-sample nodes show the WORST tier across samples.")
    elif scheme == "c5":
        extra.append("This number is NOT an authenticity verdict and is separate from C and A: it is a yes/no tally over the "
                     "lines that could be assessed (damage, Coverage, posterior, direct reads, blank control, regional support). "
                     "It is " + TIER_C5_PROVISIONAL_NOTE + ". In damaged libraries most taxa reach T1, so a good tier is "
                     "expected and not a mark of distinction. Multi-sample nodes show the WORST tier across samples.")
    else:
        extra.append("This number is NOT an authenticity verdict and is separate from C and A: it counts yes/no lines (7 at most) and is "
                     "blind to Coverage and read counts. Multi-sample nodes show the WORST tier across samples.")
    return this, why, extra, tier, hint


def _eco_content(panel: Optional["SpokePanel"], m: Mapping[str, Any], ctx: SpokeContext) -> Tuple[List[str], List[str], List[str]]:
    if panel is None:
        return ["No node selected."], [], []
    this = [f"Badge: {panel.eco_text or 'n/a'} (state: {panel.eco_state or 'n/a'}).",
            panel.eco_tooltip,
            f"Plausibility category: {m.get('plausibility_category') or 'none'}; review flag: {m.get('plausibility_review') or 'none'}; "
            f"regional support: {'yes' if _flag(m, 'eco_support') else 'no'}; fossil table: {'yes' if _flag(m, 'fos_support') else 'no'}."]
    why = ["Categories: " + "; ".join(f"{k}: {v}" for k, v in ECO_CATEGORY_TEXT)]
    why.append("'eco: not checked' = the plausibility step does not look at this taxon (bacteria, archaea, fungi and ranks above "
               "genus are outside its scope; also shown for older files that did not record it): it is NOT evidence against the taxon. "
               "'eco: no record' = plausibility WAS run for this taxon and the regional table had no deciding record. "
               "'eco: not provided' = the run had no regional table.")
    extra = ["Context only: never blended into C or A. Plausibility already weights the classifier (regional prior). Introduced or "
             "extinct-elsewhere taxa can be authentic, and false positives built from a true relative are usually plausible."]
    return this, why, extra


TECH_PREFIX = "Technical details: "


def _with_plain(key: str, panel: Optional["SpokePanel"], m: Mapping[str, Any], ctx: SpokeContext, val: float,
                tech: List[Tuple[str, List[str]]], tier: Optional[int] = None) -> List[Tuple[str, List[str]]]:
    """W13: prepend the six plain-language sections (spoke_plain.plain_sections) and demote the earlier expert
    sections to 'Technical details: ...' (shown collapsed by the popup). Numbers are unchanged."""
    from .spoke_plain import plain_sections
    plain = plain_sections(key, panel, m, ctx, val, tier=tier)
    return plain + [(TECH_PREFIX + t, ls) for t, ls in tech]


def spoke_popup_content(panel: Optional["SpokePanel"], metrics: Optional[Mapping[str, Any]],
                        ctx: Optional[SpokeContext] = None, key: str = "Damage",
                        value: Optional[float] = None) -> PopupContent:
    """Structured popup content for one spider element. ``key`` is a spoke name, "C", "A", "eco" or
    "tier". ``panel`` is spoke_panel(metrics, ctx) (None for an averaged multi-selection or when
    nothing is loaded: then only the generic definition is shown, never a crash)."""
    m = dict(metrics or {})
    ctx = ctx or SpokeContext()
    legacy = bool(panel is not None and (panel.approximate or _legacy_blank(panel)))
    title = {"C": "C - classification quality", "A": "A - authenticity", "eco": "Ecological context",
             "tier": "Evidence tier (evidence lines met, n/N)"}.get(key, key)
    if key in SPOKE_NAMES:
        title = f"{key} spoke"
    one = SPOKE_ONE_LINE.get(key) or GROUP_ONE_LINE.get(key, "")
    what = [GROUP_ONE_LINE["tier"]]
    doc_rest = ""
    if key in SPOKE_DOCS or key == "eco":
        # the first sentence(s) of the shared SPOKE_DOCS text up front; the remainder goes to a closing section
        head, doc_rest = _split_doc(SPOKE_DOCS[key if key in SPOKE_DOCS else "Ecological context"])
        what = [head]
    if key == "tier":
        if node_tier_scheme(m, ctx) == "c6":
            what = ["A yes/no tally of the evidence lines that can be assessed for this taxon (one per RELIC spoke: Damage, Coverage, "
                    "Posterior, Reads, Blank ctrl, Robustness, Identity; plus ecological plausibility), mapped to a tier 1 (strongest "
                    "overall support) to 5, with tier 6 = flagged. It is shown as a small 'T#' with 'n/N' "
                    "(lines met out of lines assessed). It is NOT the C or A score and NOT an authenticity verdict. It is "
                    + TIER_C6_PROVISIONAL_NOTE + "."]
        elif node_tier_scheme(m, ctx) == "c5":
            what = ["A yes/no tally of the evidence lines that can be assessed for this taxon (damage, Coverage, posterior, direct "
                    "reads, blank control, regional/pollen/fossil support), mapped to a tier 0-5. It is shown as a small 'T#' with 'n/N' "
                    "(lines met out of lines assessed). It is NOT the C or A score and NOT an authenticity verdict. It is "
                    + TIER_C5_PROVISIONAL_NOTE + "."]
        else:
            what = ["A count of seven yes/no evidence lines (damage proxy, breadth, posterior, blank fraction, regional/eco, "
                    "palynology, fossil record) mapped to a tier 0-5 (legacy scheme). It is shown as a small 'T#' and 'n/7' label. "
                    "It is NOT the C or A score and NOT an authenticity verdict."]
    if panel is None:
        v = float("nan") if value is None else float(value)
        approx_note = []
        sec = [("What it measures", what),
               ("This taxon", ["No single taxon is loaded (an averaged multi-selection, or nothing selected): select one taxon "
                               "for its numbers." + (f" Average value shown: {v:.2f}." if not is_na(v) else "")]),
               ("Why the score is what it is", ["Select a single taxon to see which inputs pull the score up or down."]),
               ("How to interpret it", _band_lines(key, v) + [ZONE_LEGEND])]
        if doc_rest:
            sec.append(("Full definition (continued)", [doc_rest]))
        sec = _with_plain(key, None, m, ctx, v, sec)
        return PopupContent(key=key, title=title, value=v, headline=("avg " + _v2(v)) if not is_na(v) else "no taxon",
                            state="info", state_text="average / none", value_text=_v2(v), one_line=one,
                            zone="na" if is_na(v) else zone_for(v), sections=sec,
                            banded=key in SPOKE_NAMES or key in ("C", "A"))
    caveat = ["Each measure is one line of evidence; together they build a case for the call. A single green score does not by "
              "itself establish that a taxon is present or ancient (false positives built from reads of a true relative can still "
              "score green): the strongest case comes from C, A, plausibility and the blanks agreeing. Read Posterior, Coverage "
              "and the tree context too."]
    pooled = _pooled_note(m)
    this: List[str]
    why: List[str]
    extra: List[str]
    state, state_text = "info", ""
    val = float("nan")
    vtxt = ""
    banded = True
    if key in SPOKE_NAMES:
        i = SPOKE_NAMES.index(key)
        val = panel.values[i]
        vtxt = panel.labels[i]
        state, state_text = spoke_state(panel, key)
        builder = {"Damage": _damage_content, "Coverage": _coverage_content, "Posterior": _posterior_content,
                   "Reads": _reads_content, "Blank ctrl": _blank_content, "Robustness": _robust_content,
                   "Identity": _identity_content}[key]
        this, why, extra = builder(panel, m, ctx)
        interpret = _band_lines(key, val) + extra
    elif key == "C":
        val, vtxt = panel.ca.C, _v2(panel.ca.C)
        state, state_text = ("na", "N/A") if is_na(val) else ("scored", "partial (no Coverage)" if panel.ca.c_partial else "scored")
        this, why, extra = _c_summary_content(panel, m, ctx)
        interpret = _band_lines("C", val) + extra
    elif key == "A":
        val, vtxt = panel.ca.A, _v2(panel.ca.A)
        state, state_text = ("na", "N/A (no evidence either way)") if is_na(val) else ("scored", panel.ca.basis)
        this, why, extra = _a_summary_content(panel, m, ctx)
        interpret = _band_lines("A", val) + extra
    elif key == "eco":
        vtxt = panel.eco_text
        state, state_text = "info", panel.eco_state
        banded = False
        this, why, extra = _eco_content(panel, m, ctx)
        interpret = extra
    elif key == "tier":
        banded = False
        this, why, extra, tier, hint = _tier_content(panel, m, ctx)
        vtxt = "no tier" if tier is None else f"T{tier}"
        state, state_text = "info", ("no tier" if tier is None else f"tier {tier}")
        interpret = extra
        why = ["Tier definitions:"] + why
    else:
        this, why, extra, interpret = [f"Unknown element '{key}'."], [], [], []
    interpret = list(interpret) + _approx_lines(panel)
    if key in SPOKE_NAMES or key in ("C", "A"):
        interpret += caveat if key in ("C", "A", "Posterior", "Coverage") else []
        if is_na(val):
            interpret.append("N/A (dashed grey): the spoke could not be measured; it is left out of C/A, which is different from a low score.")
    headline = ((f"{_v2(val)}  |  " + (f"{vtxt}  |  " if vtxt != _v2(val) else "") + state_text) if banded
                else f"{vtxt}  |  {state_text}")
    sec = [("What it measures", what), ("This taxon", pooled + this), ("Why the score is what it is", why),
           ("How to interpret it", interpret + [ZONE_LEGEND])]
    if doc_rest:
        sec.append(("Full definition (continued)", [doc_rest]))
    sec = _with_plain(key, panel, m, ctx, val, sec, tier=(tier if key == "tier" else None))
    return PopupContent(key=key, title=title, value=val, headline=headline, state=state, state_text=state_text,
                        value_text=vtxt, one_line=one, zone=("na" if is_na(val) else zone_for(val)) if banded else "none",
                        sections=sec, banded=banded, approximate=panel.approximate, legacy=legacy)


def spoke_hover_text(panel: Optional["SpokePanel"], metrics: Optional[Mapping[str, Any]], key: str,
                     value: Optional[float] = None, ctx: Optional[SpokeContext] = None) -> str:
    """Short tooltip for hovering one spider element: name, value, state and the one-line meaning (plus the
    click hint). Built from the same panel as the popup."""
    if key in SPOKE_NAMES:
        one = SPOKE_IN_SHORT[key]
        if panel is None:
            v = float("nan") if value is None else value
            return f"{key}: {'N/A' if is_na(v) else format(v, '.2f') + ' (average)'}\n{one}\nClick for a full explanation."
        i = SPOKE_NAMES.index(key)
        state, stxt = spoke_state(panel, key)
        v = panel.values[i]
        lab = panel.labels[i]
        head = f"{key}: {_v2(v)}" + ("" if is_na(v) or lab == _v2(v) else f" ({lab})") + f" - {stxt}"
        extra = ""
        if is_na(v) and panel.na_reasons.get(key):
            extra = f"\nN/A because: {panel.na_reasons[key]}"
        return f"{head}{extra}\n{one}\nClick for a full explanation."
    if key in ("C", "A"):
        one = SPOKE_IN_SHORT[key]
        if panel is None:
            v = float("nan") if value is None else value
            return f"{key}: {_v2(v)} (average)\n{one}\nClick for a full explanation."
        v = panel.ca.C if key == "C" else panel.ca.A
        sp = "Coverage, Reads, Posterior, Robustness (+ Identity penalty)" if key == "C" else "Damage + Blank ctrl"
        basis = "" if key == "C" else f" - basis: {panel.ca.basis}"
        part = " - partial (Coverage N/A)" if key == "C" and panel.ca.c_partial else ""
        return f"{key} {_v2(v)}{basis}{part}\n{one}\nSpokes: {sp}\nClick for a full explanation."
    if key == "eco":
        if panel is None:
            return "Ecological context badge\nClick for a full explanation."
        return f"{panel.eco_text}\n{SPOKE_IN_SHORT['eco']}\n{panel.eco_tooltip}\nClick for a full explanation."
    if key == "tier":
        m = metrics or {}
        tier = m.get("authenticity_tier")
        if tier is None:
            tier, _ = worst_sample_tier_and_badge(m.get("by_sample") or {})
        if tier is None:
            return "Evidence tier: none recorded for this node.\nClick for a full explanation."
        scheme = node_tier_scheme(m, ctx)
        lines = tier_lines(m, ctx)
        met = [lab for lab, ok, _d in lines if ok]
        n, tot = tier_counts(m, ctx)
        kind = (f"evidence lines met of those assessable; {tier_scheme_label(scheme)}" if scheme in ASSESSABLE_SCHEMES
                else "evidence lines (legacy seven-line scheme)")
        out = [f"Evidence tier T{tier}: {n}/{tot} {kind}; NOT an authenticity verdict",
               "Met: " + (", ".join(met) if met else "none"),
               "Unmet: " + ", ".join(lab for lab, ok, _d in lines if ok is False) if any(ok is False for _l, ok, _d in lines) else "",
               "Not assessable: " + ", ".join(lab for lab, ok, _d in lines if ok is None) if any(ok is None for _l, ok, _d in lines) else ""]
        hint = tier_mismatch_hint(tier, panel, scheme)
        if hint:
            out.append(hint)
        return "\n".join(x for x in out if x) + "\nClick for a full explanation."
    return ""
