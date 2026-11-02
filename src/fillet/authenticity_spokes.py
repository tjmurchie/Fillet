"""authenticity_spokes — shared, Qt-free authenticity-spoke normalisation.

Single source of truth for the 7-spoke [Damage, Coverage, Identity, Reads,
Posterior, Blank ctrl, Robustness] authenticity scoring used by both the
GUI's spider chart (gui/spider_widget.py) and the static per-taxon
authentication panel in damage_plots.py, plus the RELIC Score (formerly
"Composite"/"TAC") shown as a border/ring colour around both charts rather
than a spoke. Split out of spider_widget.py so the latter (which has no Qt
dependency, per its own module docstring) doesn't have to import qtpy just
to reuse this normalisation logic.

Design notes:
- Coverage merges 4 signals that mostly move together for genuine hits but
  each catch a distinct failure mode a stacking FP can slip through:
  best_reference_breadth, mean_windows_per_ref, coverage_gini (depth
  evenness), stack_concentration (single-reference dominance).
- Robustness merges Entropy (how many OTHER taxa were nearly as plausible
  for this read?) and UniqWeight/mean_hit_uniqueness (how conserved/shared
  is the genomic region the winning hit landed on?) -- two angles on the
  same underlying question: is this call resting on a locus that could just
  as easily have supported a close relative, or a database-bias artefact?
- RELIC Score (composite_authenticity) is ITSELF a weighted blend of most of
  the other spokes (breadth, gini, reads, damage, SES, posterior, windows --
  see relic_lca._composite_authenticity) plus a global stacking-excess term
  not otherwise shown -- not an independent evidence axis, so it is not one
  of the 7 spoke wedges. It's rendered as a border/ring colour around the
  whole chart instead: the "how does this all add up" verdict, kept visually
  and conceptually separate from the individual evidence axes that feed it.
- Do not confuse the RELIC Score with TAS (Taxonomic Accuracy Score,
  Comparisons/alpha-comparisons/taxonomic_accuracy_score.py): the RELIC Score
  is a per-taxon display summary computable on ANY real sample (no ground
  truth needed). TAS is a benchmark-only metric (recall-rightness minus
  recall-wrongness) that requires simulated data with a KNOWN true taxon per
  read -- entirely separate from anything in this module, unaffected by any
  of the spoke/scoring changes here.
"""
from __future__ import annotations

import math
from typing import Any, Dict, List, Mapping, Optional, Tuple

SPOKE_NAMES: List[str] = [
    "Damage", "Coverage", "Posterior", "Reads", "Blank ctrl", "Robustness", "Identity",
]
SPOKE_SHORT: List[str] = ["Dmg", "Cov", "Post", "Rds", "Blk", "Rob", "Idn"]

# 5-zone colour system (quintiles of the normalised [0, 1] spoke value),
# applied uniformly to every spoke AND the RELIC Score border/ring.
ZONE_NAMES: List[str] = ["red", "orange", "yellow", "yellow_green", "green"]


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
    """Map an authenticity_tier (1=best ... 5=weakest real evidence, 0=
    flagged/rejected -- see relic_lca.py's summarize_assignments(): `if
    flagged: t = 0`, an override that preempts the normal 1-5 evidence
    scoring) to an ordinal rank where SMALLER is always better.

    Tier 0 is NOT "better than" tiers 1-5 just because 0 is numerically
    smallest -- it's the worst possible classification. Comparing raw tier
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
    """Worst authenticity tier across a node's per-sample metrics (ranked by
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


# Entropy-pullup ceilings per rank (relic_lca.py's RelicLCAClassifier defaults:
# max_entropy_for_species/genus/family/order) -- reused here as the Robustness
# spoke's entropy normalisation anchor rather than inventing new calibration:
# a taxon whose entropy sits AT its own rank's pullup ceiling is already at
# the point the classifier itself treats it as too ambiguous to trust at that
# rank, so that's a sensible "this spoke bottoms out" reference point.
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
    """Normalise (query-coverage-discounted) percent identity (0-100) to a
    [0, 1] spoke value.

    85% -> 0.0 (red-zone floor; below this is not credible for a surviving
    hit), 95% -> green-zone boundary, 100% -> 1.0. Calibrated against
    relic_lca.py's own empirical notes: confirmed spurious cross-mapping hits
    cluster at 92-96% identity, while genuine TPs are typically >=92-98%.
    """
    return max(0.0, min(1.0, (pident - 85.0) / 15.0))


def relic_score_from_metrics(m: dict) -> float:
    """The RELIC Score (composite_authenticity, normalised) -- the chart's
    border/ring colour, NOT one of the spoke wedges (see module docstring).
    """
    m = m or {}

    def _best(key: str) -> float:
        v = float(m.get(key) or 0)
        if v == 0:
            by_s = m.get("by_sample") or {}
            vals = [float((sm or {}).get(key) or 0) for sm in by_s.values()]
            v = max(vals) if vals else 0
        return v

    comp = _best("composite_authenticity")
    return max(0.0, min(1.0, comp / 0.6))


def metrics_to_values(
    m: dict, terminus_ct: Optional[float] = None, udg_treatment: str = "none"
) -> List[float]:
    """Convert a node metrics dict (TaxonSummary field names, e.g. from
    dataclasses.asdict() or a metrics_json blob) to 7 normalised [0, 1] spoke
    values, in SPOKE_NAMES order.

    terminus_ct: optional override (from a live per-position damage
    computation, CT only) for the Damage spoke. When None, uses the stored
    peak terminal rate (max_terminus_ct_5p/max_terminus_ga_3p) if present,
    else falls back to the older 5-position-average fields, else
    mean_damage_score.

    udg_treatment: "none"/"full"/"partial"/"unknown" (default "none"; "unknown" is a
    no-op here, identical to "none" -- see feature_udg_treatment_plan_2026-09-17.md
    decision 2). When "full", the Damage spoke value is replaced with ``float("nan")``
    instead of whatever the real (near-zero, chemically-masked) damage rate happens to
    compute to -- a full-UDG sample's low damage number looks visually identical to a
    modern contaminant otherwise, which is misleading. NaN (not None) is used
    deliberately: this function's contract is a plain ``List[float]`` and NaN is a
    valid float, so callers doing arithmetic on the returned list don't get a
    TypeError merely from passing udg_treatment through; a caller that wants to render
    this spoke as a neutral "N/A" state (rather than the worst/red zone -- NaN
    comparisons are always False, so ``zone_for(float('nan'))`` currently falls
    through to "red") must check ``math.isnan()`` BEFORE calling ``zone_for()``/
    plotting it -- not handled inside this module; see spider_widget.py/
    damage_panel.py. "partial" intentionally does NOT get this treatment (a real,
    if narrow, signal survives) -- it already benefits from the existing
    peak-terminus-field preference below with no further change needed.

    The Coverage spoke uses the SAME ``float("nan")`` sentinel/caller contract,
    independent of ``udg_treatment``: a row with zero alignment coordinate data
    (``evidence_reads == 0``) has its breadth/windows/evenness/nonstack
    components all silently default to values that average to a misleading 0.5
    ("moderate coverage") rather than "unmeasurable".
    """
    m = m or {}
    rank = m.get("rank")
    # RELIC-LCA holistic-fix Cluster 4, GUI parity: an unranked node ("no rank"/
    # "clade", e.g. Boreoeutheria) has no entry in _ENTROPY_RANK_CEILING and
    # would otherwise grade against the flat conservative _DEFAULT_ENTROPY_CEILING
    # below -- the same "loosest default" problem the classifier's own posterior-
    # threshold/entropy-pullup look-down (RelicLCAClassifier._lookdown_rank) fixes.
    # unranked_effective_rank (populated by summarize_assignments, same opt-in
    # flag) carries the rank actually resolved by walking DOWN this row's
    # dominant-descendant chain, so the Robustness spoke and the classifier agree
    # on what an unranked call is being graded against. "" (absent, the default
    # for every legacy file, every ranked row, and every row where the flag was
    # off or no descendant resolved one) falls back to this row's own `rank`,
    # exactly the pre-Cluster-4 behavior.
    entropy_ceiling_rank = m.get("unranked_effective_rank") or rank

    # Fall back to per-sample values when the top-level aggregate is missing.
    def _best(key: str) -> float:
        v = float(m.get(key) or 0)
        if v == 0:
            by_s = m.get("by_sample") or {}
            vals = [float((sm or {}).get(key) or 0) for sm in by_s.values()]
            v = max(vals) if vals else 0
        return v

    dmg     = _best("mean_damage_score")
    breadth = _best("best_reference_breadth")
    windows = _best("mean_windows_per_ref")
    gini    = _best("coverage_gini")
    stack   = _best("stack_concentration")
    post    = _best("mean_posterior")
    # Prefer direct_weighted_reads; fall back to direct_hard_reads for older files.
    # Do NOT fall further back to "hard_reads" -- that field is
    # cumulative_hard_reads (relic_lca.py rolls this up to include every
    # descendant's reads too), not a schema-compatible direct-reads count.
    reads   = _best("direct_weighted_reads") or _best("direct_hard_reads")
    blank   = _best("blank_fraction")
    pident  = _best("mean_pident")
    qcov    = _best("mean_qcov")
    entropy_val = _best("mean_entropy")
    # mean_hit_uniqueness's real default is 1.0 (not 0.0) whenever UniqWeight
    # wasn't run, or ran but every read happened to land on a fully-unique
    # region -- these two cases are NOT distinguishable from this dict alone.
    # Falling through _best()'s "0 -> try by_sample" path would incorrectly
    # treat a genuinely-absent field as 0.0 (worst case) rather than 1.0
    # (its real historical default), so this one is read directly.
    uniqweight_val = float(m.get("mean_hit_uniqueness", 1.0) or 1.0)

    # Damage: pooled rate blended toward a breadth-gated, attributed peak. A
    # narrow, taxonomically coherent lineage (damage_breadth_d2 ~= 1) reads
    # close to its own peak; a broad, heterogeneous pool of descendants
    # (damage_breadth_d2 >> 1) fades smoothly toward the honest pooled mean --
    # see relic_lca.py's summarize_assignments breadth-gated attribution pass,
    # which is what actually computes max_terminus_ct_5p/ga_3p (a confidence-
    # gated, source-attributed value, not a raw per-read max). Older files
    # lacking damage_breadth_d2 default to 1.0 (narrow), which reduces the
    # blend to "use the stored peak as-is" -- the same behavior those files
    # always had.
    # Norms: <5% -> red, ~5% -> mid-scale, >=10% -> green (0.05/0.10 human-
    # friendly cutoffs, matching mapDamage-style reporting conventions).
    mean_ct = _best("terminus_ct_5p")
    mean_ga = _best("terminus_ga_3p")
    peak_ct = _best("max_terminus_ct_5p")
    peak_ga = _best("max_terminus_ga_3p")
    d2 = float(m.get("damage_breadth_d2", 1.0) or 1.0)
    if terminus_ct is not None:
        # Live per-position override (CT only) -- bypasses the blend, matching
        # this parameter's pre-existing contract.
        ct_component = terminus_ct
        ga_component = peak_ga if peak_ga > 0 else mean_ga
        if ct_component > 0 or ga_component > 0:
            v_dmg = max(0.0, min(1.0, (ct_component + ga_component) / 2.0 / 0.10))
        else:
            v_dmg = min(dmg / 0.05, 1.0)
    elif mean_ct > 0 or mean_ga > 0 or peak_ct > 0 or peak_ga > 0:
        if peak_ct > 0 or peak_ga > 0:
            blended_ct = mean_ct + (peak_ct - mean_ct) / d2
            blended_ga = mean_ga + (peak_ga - mean_ga) / d2
        else:
            blended_ct, blended_ga = mean_ct, mean_ga
        v_dmg = max(0.0, min(1.0, (blended_ct + blended_ga) / 2.0 / 0.10))
    else:
        v_dmg = min(dmg / 0.05, 1.0)
    if udg_treatment == "full":
        # Overrides whatever was just computed above, unconditionally -- deliberately
        # not data-dependent (metadata-driven only, per plan decision 3): even a taxon
        # whose stored fields happen to show nonzero peak damage still gets the
        # sentinel, because for a full-UDG library any such reading is not
        # trustworthy evidence either way. See docstring for why NaN, not None.
        v_dmg = float("nan")

    # Coverage: see module docstring.
    v_breadth   = max(0.0, min(1.0, breadth))
    v_windows   = min(math.log1p(windows) / math.log1p(10.0), 1.0)
    v_evenness  = max(0.0, min(1.0, 1.0 - gini))
    v_nonstack  = max(0.0, min(1.0, 1.0 - stack))
    v_coverage  = (v_breadth + v_windows + v_evenness + v_nonstack) / 4.0
    # A row with NO alignment coordinate data at all (evidence_reads==0, e.g. a
    # "coordinate-free" direct row -- see relic_lca.py's no_coordinate_evidence
    # flag) has breadth/windows/gini/stack ALL silently defaulting to values
    # that average out to a misleading 0.5 ("moderate coverage") above, not "no
    # measurement possible". NaN (not None) is used deliberately here, same
    # convention as the Damage spoke's udg_treatment=="full" sentinel below --
    # see this function's own docstring for the isnan()-before-zone_for()
    # caller contract.
    if _best("evidence_reads") == 0:
        v_coverage = float("nan")

    v_post    = max(0.0, min(1.0, post))
    # Reads (direct_weighted_reads) on log scale: 1 000 reads = 1.0
    #   10 reads -> 0.28 (red)  100 reads -> 0.57 (amber)  1 000+ reads -> green
    v_reads  = min(math.log1p(reads) / math.log1p(1000), 1.0)
    v_blank  = max(0.0, min(1.0, 1.0 - blank))

    # Robustness: see module docstring. Entropy is normalised against the
    # SAME rank's own entropy-pullup ceiling used during classification (so a
    # species node and a genus node are graded on their own, different,
    # already-calibrated scale, not one shared number). UniqWeight's real
    # ambiguity (not-run vs. genuinely fully-unique) is a known, documented
    # limitation, not resolved here.
    ceiling = _entropy_ceiling_for_rank(entropy_ceiling_rank)
    v_entropy_component = max(0.0, min(1.0, 1.0 - (entropy_val / ceiling if ceiling > 0 else 0.0)))
    v_uniq_component = max(0.0, min(1.0, uniqweight_val))
    v_robustness = (v_entropy_component + v_uniq_component) / 2.0

    # Identity: mean percent identity discounted by mean query coverage --
    # 100% identity over only 90% of the read is weaker evidence than 100%
    # over the full length, so the uncovered fraction is treated as 0%
    # identity rather than simply ignored. qcov defaults to 0.0 on older
    # files that never tracked it; treat that as "assume full-length" (no
    # discount) rather than "zero coverage", matching this module's general
    # graceful-degradation-for-old-files convention.
    qcov_factor = qcov if qcov > 0 else 1.0
    effective_pident = pident * qcov_factor
    v_identity = identity_to_spoke_value(effective_pident) if pident > 0 else 0.0

    return [v_dmg, v_coverage, v_post, v_reads, v_blank, v_robustness, v_identity]
