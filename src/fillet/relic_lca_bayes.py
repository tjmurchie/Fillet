"""Experimental Bayesian extensions to RelicLCAClassifier (RELIC-LCA).

Two independent extensions, each toggled via constructor arguments:

Option 1 — Dirichlet-regularised EM  (dirichlet_alpha > 0)
    Applies pseudocount shrinkage to the per-taxon EM support map.  Any taxon
    whose accumulated weighted read count is below *dirichlet_alpha* has its EM
    boost suppressed to zero.  This directly addresses the positive-feedback
    problem where a handful of spurious ambiguous reads can accumulate support
    and pull further ambiguous reads toward a false taxon (the "Giraffa effect").

    Also annotates each TaxonSummary with a Dirichlet-multinomial credible
    interval on its proportion, giving calibrated uncertainty for low-count taxa.

Option 2 — Damage-integrated likelihood  (damage_likelihood_weight > 0)
    After the first EM pass, estimates per-taxon ancient DNA damage rates
    (C→T at 5' terminus) from high-confidence assignments that carry alignment
    strings (LAST output only — not BLAST cap40).  In subsequent EM passes each
    hit's score is multiplied by exp(w * log_LR) where log_LR is the binomial
    log-likelihood ratio:

        log P(observed_damage | lambda_ancient_taxon)
      - log P(observed_damage | lambda_modern = 0.02)

    Reads with high C→T consistent with a taxon's ancient profile score higher;
    reads with low damage (likely modern contamination) are suppressed relative
    to their alignment score alone.

    Requires qseq/sseq columns in the alignment input.  Falls back to standard
    scoring when those fields are absent from a hit.

Usage in CLI
    fillet classify  --dirichlet-alpha 0.5 --damage-weight 0.3  ...
    fillet metagenome --dirichlet-alpha 0.5 --damage-weight 0.3 ...
"""

from __future__ import annotations

import math
from dataclasses import replace as dc_replace
from typing import Any, Dict, List, Optional, Tuple

from .io import Hit
from .relic_lca import (
    ReadAssignment,
    RelicLCAClassifier,
    TaxonSummary,
    compute_read_damage,
    _normalize_sequence_pool,
    _pop_next_sequence,
)
from .taxonomy import Taxonomy

# Background deamination rate assumed for modern / non-ancient sequences.
_MODERN_DAMAGE_RATE: float = 0.02
# Minimum number of confident assignments required before estimating a damage rate.
_MIN_READS_FOR_DAMAGE_ESTIMATE: int = 5
# Posterior threshold for a read to contribute to damage rate estimation.
_DAMAGE_ESTIMATE_POSTERIOR: float = 0.80


# ---------------------------------------------------------------------------
# Standalone helpers
# ---------------------------------------------------------------------------

def estimate_taxon_damage_rates(
    assignments: List[ReadAssignment],
    sample_id: str,
    min_reads: int = _MIN_READS_FOR_DAMAGE_ESTIMATE,
    min_posterior: float = _DAMAGE_ESTIMATE_POSTERIOR,
) -> Dict[Tuple[str, str], float]:
    """Estimate per-taxon C→T damage rates from confident first-pass assignments.

    Returns a dict keyed by ``(sample_id, taxid)`` → estimated lambda_ct (C→T
    rate at the 5' terminus).  Only taxa with at least *min_reads* qualifying
    assignments are included.  Taxa not present in the returned dict will have
    their damage log-LR treated as 0 (neutral).
    """
    bucket: Dict[Tuple[str, str], List[float]] = {}
    for a in assignments:
        if (
            a.sample_id != sample_id
            or a.assigned_taxid == "0"
            or a.posterior < min_posterior
            or not a.damage_computable
        ):
            continue
        key = (sample_id, a.assigned_taxid)
        bucket.setdefault(key, []).append(a.damage_ct_5p)

    return {
        k: sum(v) / len(v)
        for k, v in bucket.items()
        if len(v) >= min_reads
    }


def compute_dirichlet_ci(
    weighted_count: float,
    total_weighted: float,
    n_taxa: int,
    alpha: float,
) -> Tuple[float, float, float]:
    """Dirichlet-multinomial posterior mean and 95% credible interval for one taxon.

    Uses a symmetric Dirichlet(alpha) prior over *n_taxa* categories.
    The posterior is Dir(alpha + counts), and we approximate the marginal
    Beta distribution for each taxon:

        pi_k | data  ~  Beta(alpha + count_k, (n_taxa - 1)*alpha + total - count_k)

    Returns (posterior_mean, ci_low, ci_high).  Falls back to a normal
    approximation when scipy is unavailable.
    """
    a_k = alpha + weighted_count
    b_k = (n_taxa - 1) * alpha + max(total_weighted - weighted_count, 0.0)
    denom = a_k + b_k
    mean = a_k / denom if denom > 0 else 0.0

    try:
        from scipy.stats import beta as beta_dist  # type: ignore
        lo = float(beta_dist.ppf(0.025, a_k, b_k))
        hi = float(beta_dist.ppf(0.975, a_k, b_k))
    except Exception:
        # Normal approximation: mean ± 1.96 * sqrt(var)
        var = a_k * b_k / (denom * denom * (denom + 1)) if denom > 0 else 0.0
        sd = math.sqrt(max(var, 0.0))
        lo = max(0.0, mean - 1.96 * sd)
        hi = min(1.0, mean + 1.96 * sd)

    return mean, max(0.0, lo), min(1.0, hi)


def annotate_dirichlet_ci(
    summaries: List[TaxonSummary],
    alpha: float,
    damage_rates: Optional[Dict[Tuple[str, str], float]] = None,
) -> List[TaxonSummary]:
    """Return a new list of TaxonSummary with Dirichlet CI fields populated.

    Groups by sample, computes Dirichlet credible intervals, and optionally
    attaches estimated per-taxon damage rates from *damage_rates*.
    """
    if alpha < 0:
        alpha = 0.0

    # Group by sample
    by_sample: Dict[str, List[TaxonSummary]] = {}
    for ts in summaries:
        by_sample.setdefault(ts.sample_id, []).append(ts)

    result: List[TaxonSummary] = []
    for sid, group in by_sample.items():
        # direct_weighted_reads is a true partition of this sample's reads (each
        # read counted exactly once, at the taxon it was directly assigned to).
        # cumulative_weighted_reads is an ANCESTOR-ROLLUP field (relic_lca.py
        # deliberately includes every descendant's reads too, at every ancestor
        # rank an LCA call ever landed on) -- summing it across every row in a
        # sample double- (often 8-30x over-) counts each read once per ancestor
        # row that also appears in `group`, badly inflating both the Dirichlet
        # total and each taxon's own count against a compositional model that
        # assumes counts partition the total exactly once.
        total = sum(ts.direct_weighted_reads for ts in group)
        n_taxa = len(group)
        for ts in group:
            mean, lo, hi = compute_dirichlet_ci(
                ts.direct_weighted_reads, total, n_taxa, alpha
            )
            dmg = damage_rates.get((sid, ts.taxid), 0.0) if damage_rates else 0.0
            result.append(
                dc_replace(
                    ts,
                    proportion_posterior_mean=mean,
                    proportion_ci_low=lo,
                    proportion_ci_high=hi,
                    estimated_damage_rate=dmg,
                )
            )
    return result


# ---------------------------------------------------------------------------
# Classifier
# ---------------------------------------------------------------------------

class BayesianRelicLCAClassifier(RelicLCAClassifier):
    """RelicLCAClassifier extended with Dirichlet-regularised EM and
    damage-integrated likelihood scoring.

    Parameters
    ----------
    dirichlet_alpha:
        Pseudocount threshold.  Any taxon whose accumulated weighted read count
        in the EM support map is below this value has its EM boost suppressed.
        0.0 → identical behaviour to the base RelicLCAClassifier.
        Recommended starting value: 0.5 (Jeffrey's prior).
    damage_likelihood_weight:
        Weight applied to the damage log-likelihood ratio in _base_score.
        0.0 → damage not used in scoring (standard behaviour).
        Recommended starting value: 0.3.
    """

    def __init__(
        self,
        taxonomy: Taxonomy,
        config: Dict,
        regional_taxa: Optional[Dict] = None,
        reference_metadata: Optional[Dict] = None,
        dirichlet_alpha: float = 0.5,
        damage_likelihood_weight: float = 0.0,
    ) -> None:
        super().__init__(taxonomy, config, regional_taxa, reference_metadata)
        self._dirichlet_alpha = float(dirichlet_alpha)
        self._w_damage_likelihood = float(damage_likelihood_weight)
        # Holds per-taxon damage rates during EM re-classification pass; None otherwise.
        self._current_damage_rates: Optional[Dict[Tuple[str, str], float]] = None
        self._current_sample_id: str = ""

    # ------------------------------------------------------------------
    # Option 1 helpers
    # ------------------------------------------------------------------

    def _apply_dirichlet_shrinkage(
        self,
        raw_support: Dict[Tuple[str, str], float],
        sample_id: str,
    ) -> Dict[Tuple[str, str], float]:
        """Suppress EM support for taxa below the Dirichlet pseudocount threshold.

        Taxa for other samples are passed through unchanged.  For the current
        sample, any entry whose count <= alpha is dropped (zero boost).
        Entries above alpha are reduced by alpha so the scale is continuous.
        """
        alpha = self._dirichlet_alpha
        if alpha <= 0.0:
            return raw_support

        result: Dict[Tuple[str, str], float] = {}
        for k, v in raw_support.items():
            if k[0] != sample_id:
                result[k] = v
                continue
            shrunk = v - alpha
            if shrunk > 0.0:
                result[k] = shrunk
            # else: omit — taxon has insufficient support to earn an EM boost
        return result

    # ------------------------------------------------------------------
    # Option 2 helpers
    # ------------------------------------------------------------------

    def _damage_log_lr(
        self,
        h: Hit,
        anc_cache: Optional[Dict[str, List[str]]],
    ) -> float:
        """Binomial log-likelihood ratio for the damage pattern of a single hit.

        Looks up the estimated C→T damage rate for the hit's taxon (walking
        ancestors if needed).  Returns 0.0 when no rate is available or the
        hit has no alignment strings.
        """
        if not h.qseq or not h.sseq or not self._current_damage_rates:
            return 0.0

        sample_id = self._current_sample_id
        ancs = (
            anc_cache[h.taxid]
            if anc_cache and h.taxid in anc_cache
            else self.taxonomy.ancestors(h.taxid, include_self=True)
        )

        lambda_ancient = 0.0
        for anc in reversed(ancs):
            rate = self._current_damage_rates.get((sample_id, anc))
            if rate is not None:
                lambda_ancient = rate
                break

        if lambda_ancient <= _MODERN_DAMAGE_RATE:
            # Taxon not estimated to be genuinely ancient — neutral.
            return 0.0

        ct_rate, _, _ = compute_read_damage(
            h.qseq, h.sseq,
            strand=h.sstrand or "plus",
            n_term=self._damage_n_term,
        )

        n = float(self._damage_n_term)
        la = max(1e-6, min(1.0 - 1e-6, lambda_ancient))
        lm = max(1e-6, min(1.0 - 1e-6, _MODERN_DAMAGE_RATE))

        # Continuous binomial LLR using fractional observed count k = ct_rate * n
        k = ct_rate * n
        llr = k * math.log(la / lm) + (n - k) * math.log((1.0 - la) / (1.0 - lm))
        return llr

    # ------------------------------------------------------------------
    # Override _base_score to inject damage LR when active
    # ------------------------------------------------------------------

    def _base_score(
        self,
        h: Hit,
        max_bits: float,
        em_support: Optional[Dict[Tuple[str, str], float]] = None,
        sample_id: str = "",
        anc_cache: Optional[Dict[str, List[str]]] = None,
        is_ancient: bool = False,
    ) -> float:
        score = super()._base_score(h, max_bits, em_support, sample_id, anc_cache, is_ancient)
        if self._w_damage_likelihood > 0.0 and self._current_damage_rates is not None:
            llr = self._damage_log_lr(h, anc_cache)
            if llr != 0.0:
                score *= math.exp(self._w_damage_likelihood * llr)
        return score

    # ------------------------------------------------------------------
    # Override EM loop to apply Dirichlet shrinkage + damage rates
    # ------------------------------------------------------------------

    def classify_groups_with_em(
        self,
        groups,
        sample_id: str,
        sequences: Optional[Dict[str, Any]] = None,
        em_iterations: int = 1,
        emit_unaligned: bool = False,
        udg_treatment: str = "none",
    ) -> List[ReadAssignment]:
        """EM with Dirichlet shrinkage (Option 1) and damage likelihood (Option 2).

        The first pass is identical to the base classifier.  Each subsequent EM
        pass applies:
        1. Dirichlet shrinkage to the EM support map (if dirichlet_alpha > 0).
        2. Per-taxon damage rate estimation and damage-integrated re-scoring
           (if damage_likelihood_weight > 0 and qseq/sseq are available).

        emit_unaligned: see RelicLCAClassifier.classify_groups_with_em() --
        same pop-from-`sequences` consumption and unclassified:no_alignment
        rows for reads that never appear in `groups` at all.

        udg_treatment: accepted for call-site parity with the base classifier's
        classify_groups_with_em() (cmd_classify calls whichever classifier variant
        is active identically -- see feature_udg_treatment_plan_2026-09-17.md).
        Only the "full" case has any effect here: it pre-populates
        self._ancient_samples (inherited from RelicLCAClassifier) before the
        first read is classified, same as the base implementation, so
        classify_read()'s is_ancient check sees this sample as ancient under
        "auto" damage_mode. This experimental classifier does not otherwise
        implement any UDG-specific damage-rate adjustment (Option 2's damage
        likelihood is a separate, unrelated mechanism) -- consistent with its
        existing documented gaps (no UniqWeight/barcode-index support, no
        post-EM coherence-lift/rank-cap cleanup). Default "none" is a no-op,
        identical to omitting the argument entirely.
        """
        pool = _normalize_sequence_pool(sequences)
        em_reclass_threshold = self._em_reclass_threshold
        if udg_treatment == "full":
            self._ancient_samples.add(sample_id)

        if em_iterations <= 0:
            if emit_unaligned:
                assignments = [
                    self.classify_read(rid, hits, sample_id=sample_id,
                                       sequence=_pop_next_sequence(pool, rid))
                    for rid, hits in groups
                ]
                assignments.extend(
                    self.classify_read(rid, [], sample_id=sample_id, sequence=seq)
                    for rid, remaining in pool.items() for seq in remaining
                )
                pool.clear()
                if sequences is not None:
                    sequences.clear()
                return assignments
            return [
                self.classify_read(rid, hits, sample_id=sample_id,
                                   sequence=_pop_next_sequence(pool, rid))
                for rid, hits in groups
            ]

        # ── First pass (identical to base) ───────────────────────────────────
        assignments: List[ReadAssignment] = []
        # Keyed by stream ordinal (index in `assignments`), not read_id: physical reads
        # sharing a read_id must each be re-classified with their OWN hits (same as
        # the parent class).
        ambiguous_hits: Dict[int, List[Hit]] = {}

        for rid, hits in groups:
            seq = _pop_next_sequence(pool, rid)
            a = self.classify_read(rid, hits, sample_id=sample_id, sequence=seq)
            assignments.append(a)
            if (
                a.assigned_taxid != "0"
                and (a.posterior < em_reclass_threshold or "conflicted" in a.status)
            ):
                ambiguous_hits[len(assignments) - 1] = hits

        if emit_unaligned:
            assignments.extend(
                self.classify_read(rid, [], sample_id=sample_id, sequence=seq)
                for rid, remaining in pool.items() for seq in remaining
            )
            pool.clear()
            if sequences is not None:
                sequences.clear()

        # Cross-clade ties found on prior-free evidence keep their LCA floor through
        # EM re-classification (see the parent classify_groups_with_em).
        tie_floored = set()
        if em_iterations > 0 and self._cross_clade_tie_symmetric:
            tie_floored = {
                i for i, hits in ambiguous_hits.items()
                if self._prior_free_cross_clade_tie(hits, sample_id)
            }

        # ── EM iterations ────────────────────────────────────────────────────
        for _iter in range(em_iterations):

            # Build raw EM support (same logic as parent)
            raw_support: Dict[Tuple[str, str], float] = {}
            for a in assignments:
                if a.assigned_taxid == "0":
                    continue
                key: Tuple[str, str] = (sample_id, a.assigned_taxid)
                raw_support[key] = raw_support.get(key, 0.0) + a.posterior
                for anc in self.taxonomy.ancestors(a.assigned_taxid, include_self=False):
                    akey: Tuple[str, str] = (sample_id, anc)
                    raw_support[akey] = raw_support.get(akey, 0.0) + a.posterior * 0.5

            # Option 1: suppress low-evidence taxa
            em_support = self._apply_dirichlet_shrinkage(raw_support, sample_id)

            # Option 2: damage rates from this iteration's confident assignments
            damage_rates: Optional[Dict[Tuple[str, str], float]] = None
            if self._w_damage_likelihood > 0.0:
                damage_rates = estimate_taxon_damage_rates(assignments, sample_id)

            # Install damage rates on instance so _base_score can access them
            self._current_damage_rates = damage_rates
            self._current_sample_id = sample_id

            try:
                new_assignments: List[ReadAssignment] = []
                for i, a in enumerate(assignments):
                    hits = ambiguous_hits.get(i)
                    if hits is not None:
                        refined = self.classify_read(
                            a.read_id,
                            hits,
                            sample_id=sample_id,
                            sequence=a.read_sequence or "",
                            em_support=em_support,
                            em_refined=False,
                            force_tie_floor=i in tie_floored,
                        )
                        actually_changed = (
                            refined.assigned_taxid != a.assigned_taxid
                            or abs(refined.posterior - a.posterior) > 0.02
                        )
                        if actually_changed:
                            clean_status = refined.status.replace(";em_refined", "")
                            refined = dc_replace(
                                refined,
                                em_refined=1,
                                status=clean_status + ";em_refined",
                            )
                        new_assignments.append(refined)
                    else:
                        new_assignments.append(a)
                assignments = new_assignments
            finally:
                # Always clear instance-level damage state after the pass
                self._current_damage_rates = None
                self._current_sample_id = ""

            if _iter < em_iterations - 1:
                ambiguous_hits = {
                    i: ambiguous_hits[i]
                    for i, a in enumerate(assignments)
                    if i in ambiguous_hits
                    and a.assigned_taxid != "0"
                    and (a.posterior < em_reclass_threshold or "conflicted" in a.status)
                }

        return assignments

