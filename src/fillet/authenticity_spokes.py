"""authenticity_spokes — shared, Qt-free authenticity-spoke normalisation.

Single source of truth for the 7-spoke [Damage, Coverage, Posterior, Reads,
Blank ctrl, Composite, Identity] authenticity scoring used by both the GUI's
spider chart (gui/spider_widget.py) and the static per-taxon authentication
panel in damage_plots.py. Split out of spider_widget.py so the latter (which
has no Qt dependency, per its own module docstring) doesn't have to import
qtpy just to reuse this normalisation logic.

Redundancy notes (2026-07, Tyler's "reduce spoke overlap" request):
- Coverage merges what used to be 4 semi-redundant coverage-shape signals
  into one: best_reference_breadth (does coverage reach a lot of the
  genome?), mean_windows_per_ref (how many distinct regions?), coverage_gini
  (is DEPTH within the covered region even, or piled on one spot?), and
  stack_concentration (is one single reference dominating?). The first two
  were previously separate spokes (Breadth, Windows) that mostly moved
  together in practice; Gini/stack_concentration were previously invisible,
  buried only inside Composite's own weighted formula. One well-designed
  spoke beats four thin, overlapping ones.
- Composite is itself a weighted blend of several of the OTHER spokes
  (breadth, gini, reads, damage, SES, posterior, windows -- see
  relic_lca._composite_authenticity), not an independent evidence axis. TAC
  ("Total Authenticity Composite", the one-number summary shown in both the
  GUI and the static panel) therefore deliberately EXCLUDES Composite from
  its own average via tac_from_spoke_values() -- including it would
  double-count those components a second time rather than add independent
  information. Composite is still shown as its own spoke (so the recombined
  filtering score itself is visible), just not folded into TAC.
- Do not confuse TAC with TAS (Taxonomic Accuracy Score, comparison/
  taxonomic_accuracy_score.py): TAC is a per-taxon display summary computable
  on ANY real sample (no ground truth needed). TAS is a benchmark-only metric
  (recall-rightness minus recall-wrongness) that requires simulated data with
  a KNOWN true taxon per read -- it is not affected by how many spokes this
  module shows, only by whether the underlying classifier calls are actually
  right or wrong.
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional

SPOKE_NAMES: List[str] = [
    "Damage", "Coverage", "Posterior", "Reads", "Blank ctrl", "Composite", "Identity",
]
SPOKE_SHORT: List[str] = ["Dmg", "Cov", "Post", "Rds", "Blk", "Comp", "Idn"]

# Index of "Composite" within SPOKE_NAMES/the metrics_to_values() output --
# excluded from tac_from_spoke_values()'s own average (see module docstring).
COMPOSITE_SPOKE_INDEX = SPOKE_NAMES.index("Composite")

# Zone thresholds (spoke fraction) -- above GREEN_THR = green zone, above
# AMBER_THR (below GREEN_THR) = amber zone, below AMBER_THR = red zone.
ZONE_GREEN_THR = 0.67
ZONE_AMBER_THR = 0.33


def zone_for(v: float) -> str:
    """Return "green" / "amber" / "red" for a normalised [0, 1] spoke value."""
    if v >= ZONE_GREEN_THR:
        return "green"
    if v >= ZONE_AMBER_THR:
        return "amber"
    return "red"


def tac_from_spoke_values(values: List[float]) -> float:
    """Total Authenticity Composite: mean of the spoke values, EXCLUDING the
    Composite spoke itself (see module docstring for why)."""
    others = [v for i, v in enumerate(values) if i != COMPOSITE_SPOKE_INDEX]
    return sum(others) / len(others) if others else 0.0


def identity_to_spoke_value(pident: float) -> float:
    """Normalise mean percent identity (0-100) to a [0, 1] spoke value.

    85% -> 0.0 (red-zone floor; below this is not credible for a surviving
    hit), 95% -> 0.67 (green-zone boundary), 100% -> 1.0. Calibrated against
    relic_lca.py's own empirical notes: confirmed spurious cross-mapping hits
    cluster at 92-96% identity, while genuine TPs are typically >=92-98%.
    """
    return max(0.0, min(1.0, (pident - 85.0) / 15.0))


def metrics_to_values(m: dict, terminus_ct: Optional[float] = None) -> List[float]:
    """Convert a node metrics dict (TaxonSummary field names, e.g. from
    dataclasses.asdict() or a metrics_json blob) to 7 normalised [0, 1] spoke
    values, in SPOKE_NAMES order.

    terminus_ct: optional override (from a live per-position damage
    computation) for the Damage spoke. When None, uses terminus_ct_5p from
    the metrics dict if present (pre-computed 5-pos-average), else falls
    back to mean_damage_score.
    """
    m = m or {}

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
    comp    = _best("composite_authenticity")
    pident  = _best("mean_pident")

    # Damage spoke normalisation (three tiers, best available metric wins):
    #   1. Live pos-1 C->T (most precise; only available when a caller supplies one)
    #      Norms: 5% pos-1 = amber, 15% = green, 22.5% = full.
    #   2. Pre-computed terminus_ct_5p (5-pos average; always in v0.9+ files)
    #      Norms: 2% = amber (~3% pos-1), 5% = green (~8%), 10% = full (~15%).
    #   3. mean_damage_score fallback for old files without terminus_ct_5p.
    #      Norms: 1.6% = amber, 3.3% = green, 5% = full.
    if terminus_ct is not None:
        v_dmg = min(terminus_ct / 0.225, 1.0)
    else:
        tc = _best("terminus_ct_5p")
        if tc > 0:
            v_dmg = min(tc / 0.10, 1.0)   # 10% 5-pos-avg (~15% pos-1) = full spoke
        else:
            v_dmg = min(dmg / 0.05, 1.0)
    # Coverage: merges 4 signals that mostly move together for genuine hits
    # but each catch a distinct failure mode a stacking FP can slip through --
    # breadth (does coverage reach much of the genome?), windows (how many
    # distinct 50bp regions, log-scaled, 5+ -> green), evenness (1 - Gini:
    # is DEPTH within the covered region spread out, or piled on one spot?),
    # and non-stacking (1 - stack_concentration: is one reference dominating
    # all others?). All four are already bounded fractions -- a plain mean
    # is a reasonable single "how good AND even is the coverage" score.
    v_breadth   = max(0.0, min(1.0, breadth))
    v_windows   = min(math.log1p(windows) / math.log1p(10.0), 1.0)
    v_evenness  = max(0.0, min(1.0, 1.0 - gini))
    v_nonstack  = max(0.0, min(1.0, 1.0 - stack))
    v_coverage  = (v_breadth + v_windows + v_evenness + v_nonstack) / 4.0
    v_post    = max(0.0, min(1.0, post))
    # Reads (direct_weighted_reads) on log scale: 1 000 reads = 1.0
    #   10 reads -> 0.28 (red)  100 reads -> 0.57 (amber)  1 000+ reads -> green
    v_reads  = min(math.log1p(reads) / math.log1p(1000), 1.0)
    v_blank  = max(0.0, min(1.0, 1.0 - blank))
    # Composite authenticity: normalised / 0.6 so that >=0.40 raw -> green zone.
    v_comp   = max(0.0, min(1.0, comp / 0.6))
    # mean_pident defaults to 0.0 when absent (older files / no reads) -- that
    # correctly floors to a red-zone Identity spoke rather than a misleading
    # full/empty one, matching every other spoke's "no data = weakest zone"
    # convention above.
    v_identity = identity_to_spoke_value(pident) if pident > 0 else 0.0

    return [v_dmg, v_coverage, v_post, v_reads, v_blank, v_comp, v_identity]
