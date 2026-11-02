"""Automated within-clade Bayesian source deconvolution.

When Fillet assigns reads to multiple species within the same genus or family,
some of those assignments may be alignment artefacts — a single source taxon
attracting reads to closely related reference sequences.  This module runs a
light EM mixture model to estimate the most probable per-species proportions
within each ambiguous clade, using:

  - Alignment bitscore evidence from alignment_evidence_json on each read
  - Dirichlet priors informed by eco/pal/fos support, damage, breadth,
    blank fraction, and user-flagged contaminants
  - Beta marginal credible intervals on each species proportion
  - Bayes factor relative to a uniform prior for reporting

Usage
-----
Called automatically at the end of `fillet classify` and `fillet metagenome`
for any genus/family clade where ≥2 species each have ≥10 assigned reads.
Output is written to `{prefix}.deconvolution.tsv`.

Pass `--no-deconvolve` to skip this step.
"""

from __future__ import annotations

import dataclasses
import json
import logging
import math
import re
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

from .relic_lca import ReadAssignment, TaxonSummary
from .taxonomy import Taxonomy

log = logging.getLogger(__name__)

# ── tuneable constants ────────────────────────────────────────────────────────

# Softmax temperature for bitscore → emission likelihood.
# Higher → more uniform (less confident per-hit species calls).
# Lower → more winner-takes-all.
_TEMPERATURE: float = 50.0

# EM convergence: stop when max absolute change in any proportion < this.
_CONVERGENCE_TOL: float = 1e-4

# Maximum EM iterations before accepting current state as converged.
_MAX_EM_ITER: int = 200

# Minimum number of reads assigned within the clade to trigger deconvolution.
_MIN_READS_CLADE: int = 20

# Minimum reads per species (across the whole clade group) to include a
# species as a candidate.  Species below this threshold are collapsed out.
_MIN_READS_SPECIES: int = 10

# Ranks at which we look for multi-species ambiguity.
_TARGET_RANKS: Tuple[str, ...] = ("genus", "family")

# Prior evidence multipliers applied to the Dirichlet concentration.
_ECO_MULT: float = 5.0
_PAL_MULT: float = 3.0
_FOS_MULT: float = 2.0
_CONTAMINANT_MULT: float = 0.1
_HIGH_BLANK_MULT: float = 0.3      # blank_fraction > threshold
_HIGH_BLANK_THRESHOLD: float = 0.3
_HIGH_DAMAGE_MULT: float = 1.5     # mean_damage_score > threshold
_HIGH_DAMAGE_THRESHOLD: float = 0.15
_LOW_BREADTH_MULT: float = 0.5     # best_reference_breadth < threshold (pile-up)
_LOW_BREADTH_THRESHOLD: float = 0.10


# ── reference-length helpers ──────────────────────────────────────────────────

_TAXID_PAT = re.compile(r'\|taxid:(\d+)')


def _count_fasta_bases_by_taxid(fasta_path: Path) -> Dict[str, int]:
    """Count total bases per taxid from a mini-DB FASTA (header: >acc|taxid:NNN)."""
    counts: Dict[str, int] = {}
    current_tid: Optional[str] = None
    current_len = 0
    with open(fasta_path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if current_tid is not None:
                    counts[current_tid] = counts.get(current_tid, 0) + current_len
                current_len = 0
                m = _TAXID_PAT.search(line)
                current_tid = m.group(1) if m else None
            else:
                current_len += len(line)
    if current_tid is not None:
        counts[current_tid] = counts.get(current_tid, 0) + current_len
    return counts


def _map_to_species_ref_bases(
    raw_bases: Dict[str, int],
    species_taxids: List[str],
    taxonomy: "Taxonomy",
) -> Dict[str, int]:
    """Aggregate per-accession base counts up to candidate species taxids."""
    species_bases: Dict[str, int] = {sp: 0 for sp in species_taxids}
    sp_anc: Dict[str, Set[str]] = {
        sp: set(taxonomy.ancestors(sp, include_self=True)) for sp in species_taxids
    }
    for tid, bases in raw_bases.items():
        hit_ancs = set(taxonomy.ancestors(tid, include_self=True))
        matched: List[str] = []
        for sp in species_taxids:
            if sp in hit_ancs or tid in sp_anc[sp]:
                matched.append(sp)
        if matched:
            share = bases // len(matched)
            for sp in matched:
                species_bases[sp] += share
    return species_bases


# ── dataclasses ───────────────────────────────────────────────────────────────

@dataclass
class SpeciesEstimate:
    taxid: str
    name: str
    proportion_mean: float          # posterior mean proportion (Dirichlet)
    proportion_ci_low: float        # 95% credible interval lower bound
    proportion_ci_high: float       # 95% credible interval upper bound
    bayes_factor: float             # BF vs uniform prior (>3 = positive evidence)
    supporting_reads: int           # reads whose MAP assignment is this species
    prior_alpha: float              # Dirichlet concentration used
    prior_evidence: str             # comma-separated modifiers applied to prior
    ref_bases_in_db: int = 0        # total reference bases in mini-DB for this species


@dataclass
class DeconvolutionResult:
    clade_taxid: str
    clade_name: str
    clade_rank: str
    sample_id: str
    n_reads_total: int
    n_species_tested: int
    species: List[SpeciesEstimate]
    converged: bool
    n_em_iterations: int
    sensitivity: str = "unknown"    # mini-DB sensitivity preset used
    length_normalized: bool = True  # whether reference-length normalization was applied


# ── emission likelihood ───────────────────────────────────────────────────────

def _parse_alignment_evidence(json_str: str) -> Dict[str, float]:
    """Return {taxid: max_bitscore} from alignment_evidence_json."""
    if not json_str or json_str == "[]":
        return {}
    try:
        items = json.loads(json_str)
    except (json.JSONDecodeError, TypeError):
        return {}
    out: Dict[str, float] = {}
    for item in items:
        tid = str(item.get("taxid", ""))
        bs = float(item.get("bitscore", 0.0))
        if tid and bs > 0:
            if tid not in out or bs > out[tid]:
                out[tid] = bs
    return out


def _emission_likelihoods(
    assignment: ReadAssignment,
    species_taxids: List[str],
    taxonomy: Taxonomy,
    temperature: float = _TEMPERATURE,
) -> Dict[str, float]:
    """Softmax-normalised emission probabilities over candidate species.

    For each candidate species k:
      score_k = max bitscore among alignment hits whose taxid is a descendant
                (or equal) of k.
    Then p_k = exp(score_k / T) / sum_j exp(score_j / T).

    Falls back to uniform if no alignment evidence is available.
    """
    raw_bits = _parse_alignment_evidence(assignment.alignment_evidence_json)

    # Map each bitscore hit to the best matching candidate species.
    species_max: Dict[str, float] = {k: 0.0 for k in species_taxids}

    # Precompute ancestor sets for each candidate species.
    sp_anc_sets = {
        sp: set(taxonomy.ancestors(sp, include_self=True))
        for sp in species_taxids
    }

    for hit_tid, bs in raw_bits.items():
        hit_ancs = set(taxonomy.ancestors(hit_tid, include_self=True))
        for sp in species_taxids:
            # Two valid mappings:
            # 1. sp in hit_ancs  → hit is at or below species level (e.g. subspecies hit)
            # 2. hit_tid in sp_anc_sets[sp] → hit is above species level (genus/family hit
            #    encompasses this species, e.g. a genus-level hit maps to all species below)
            if sp in hit_ancs or hit_tid in sp_anc_sets[sp]:
                if bs > species_max[sp]:
                    species_max[sp] = bs

    # Softmax over the collected max bitscores.
    vals = [species_max[sp] for sp in species_taxids]
    if max(vals) == 0.0:
        # No alignment evidence — uniform.
        n = len(species_taxids)
        return {sp: 1.0 / n for sp in species_taxids}

    shifted = [v / temperature for v in vals]
    max_s = max(shifted)
    exps = [math.exp(s - max_s) for s in shifted]
    total = sum(exps)
    return {sp: e / total for sp, e in zip(species_taxids, exps)}


# ── prior construction ────────────────────────────────────────────────────────

def _build_prior_alpha(
    species_taxids: List[str],
    sample_id: str,
    summaries_by_key: Dict[Tuple[str, str], TaxonSummary],
    base_alpha: float = 1.0,
) -> Tuple[Dict[str, float], Dict[str, str]]:
    """Return (prior_alphas, prior_evidence_strings) for each candidate species.

    Multipliers applied to base_alpha for each species based on TaxonSummary
    evidence fields.  Returns dictionaries keyed by taxid.
    """
    alphas: Dict[str, float] = {}
    evidence: Dict[str, str] = {}

    for sp in species_taxids:
        key = (sample_id, sp)
        ts = summaries_by_key.get(key)
        alpha = base_alpha
        mods: List[str] = []

        if ts is not None:
            if ts.eco_support:
                alpha *= _ECO_MULT
                mods.append("eco")
            if ts.pal_support:
                alpha *= _PAL_MULT
                mods.append("pal")
            if ts.fos_support:
                alpha *= _FOS_MULT
                mods.append("fos")
            if "user_contaminant" in ts.flags:
                alpha *= _CONTAMINANT_MULT
                mods.append("contaminant")
            if ts.blank_fraction > _HIGH_BLANK_THRESHOLD:
                alpha *= _HIGH_BLANK_MULT
                mods.append("high_blank")
            if ts.mean_damage_score >= _HIGH_DAMAGE_THRESHOLD:
                alpha *= _HIGH_DAMAGE_MULT
                mods.append("damage")
            if (
                ts.best_reference_breadth > 0
                and ts.best_reference_breadth < _LOW_BREADTH_THRESHOLD
            ):
                alpha *= _LOW_BREADTH_MULT
                mods.append("low_breadth")

        alphas[sp] = max(alpha, 1e-6)
        evidence[sp] = ",".join(mods) if mods else "uniform"

    return alphas, evidence


# ── core EM deconvolution ─────────────────────────────────────────────────────

def _beta_ci(a_k: float, b_k: float) -> Tuple[float, float]:
    """95% credible interval from Beta(a_k, b_k); falls back to normal approx."""
    try:
        from scipy.stats import beta as beta_dist  # type: ignore
        return float(beta_dist.ppf(0.025, a_k, b_k)), float(beta_dist.ppf(0.975, a_k, b_k))
    except Exception:
        denom = a_k + b_k
        mean = a_k / denom if denom > 0 else 0.0
        var = a_k * b_k / (denom * denom * (denom + 1)) if denom > 0 else 0.0
        sd = math.sqrt(max(var, 0.0))
        return max(0.0, mean - 1.96 * sd), min(1.0, mean + 1.96 * sd)


def deconvolve_clade(
    clade_taxid: str,
    sample_id: str,
    clade_assignments: List[ReadAssignment],
    taxonomy: Taxonomy,
    species_taxids: List[str],
    prior_alphas: Dict[str, float],
    prior_evidence: Dict[str, str],
    temperature: float = _TEMPERATURE,
    max_em_iterations: int = _MAX_EM_ITER,
    convergence_tol: float = _CONVERGENCE_TOL,
    ref_bases: Optional[Dict[str, int]] = None,
    length_normalize: bool = True,
    sensitivity: str = "unknown",
) -> DeconvolutionResult:
    """EM mixture model for a single clade.

    E-step: for each read, compute per-species responsibility
            r_ik = pi_k * p(read_i | species_k) / sum_j (pi_j * p(read_i | species_j))
    M-step: pi_k = (alpha_k + sum_i r_ik) / (sum_k alpha_k + N)

    where p(read_i | species_k) is the softmax-normalised bitscore emission.
    """
    K = len(species_taxids)
    n_reads = len(clade_assignments)

    # Precompute emission likelihoods (constant across EM — bitscores don't change).
    emissions: List[Dict[str, float]] = [
        _emission_likelihoods(a, species_taxids, taxonomy, temperature)
        for a in clade_assignments
    ]

    # Initialise proportions from prior alphas.
    alpha_sum = sum(prior_alphas[sp] for sp in species_taxids)
    pi: Dict[str, float] = {
        sp: prior_alphas[sp] / alpha_sum for sp in species_taxids
    }

    # Precompute reference-length normalization factors (constant across EM iterations).
    # ref_factors[sp] = ref_bases[sp] / mean_ref_bases, so species with more reference
    # sequence have their emission probability divided by a proportionally larger factor.
    # This corrects for the database-size bias: a species with 3× more reference bases
    # has 3× more opportunities to attract reads by chance alone.
    _ref_factors: Dict[str, float] = {sp: 1.0 for sp in species_taxids}
    if length_normalize and ref_bases:
        _nonzero = {sp: float(ref_bases[sp]) for sp in species_taxids if ref_bases.get(sp, 0) > 0}
        if _nonzero:
            _mean_b = sum(_nonzero.values()) / len(_nonzero)
            for sp in species_taxids:
                b = float(ref_bases.get(sp, 0))
                _ref_factors[sp] = max(b / _mean_b, 0.01) if b > 0 else 1.0

    converged = False
    n_iter = 0

    for n_iter in range(1, max_em_iterations + 1):
        # E-step: responsibilities (with optional reference-length correction)
        # Dividing emission by _ref_factors[sp] means a species with larger reference
        # needs proportionally stronger alignment evidence to win responsibility.
        responsibilities: List[Dict[str, float]] = []
        for em_vals in emissions:
            unnorm = {sp: pi[sp] * em_vals[sp] / _ref_factors[sp] for sp in species_taxids}
            total = sum(unnorm.values())
            if total <= 0:
                responsibilities.append({sp: 1.0 / K for sp in species_taxids})
            else:
                responsibilities.append({sp: unnorm[sp] / total for sp in species_taxids})

        # M-step: update proportions with Dirichlet prior.
        alpha_total = sum(prior_alphas[sp] for sp in species_taxids)
        new_pi: Dict[str, float] = {}
        for sp in species_taxids:
            weighted_count = sum(r[sp] for r in responsibilities)
            new_pi[sp] = (prior_alphas[sp] + weighted_count) / (alpha_total + n_reads)

        # Check convergence.
        max_delta = max(abs(new_pi[sp] - pi[sp]) for sp in species_taxids)
        pi = new_pi
        if max_delta < convergence_tol:
            converged = True
            break

    # Build output SpeciesEstimates.
    # MAP assignment count: each read goes to the species with highest responsibility.
    map_counts: Dict[str, int] = {sp: 0 for sp in species_taxids}
    for r in responsibilities:
        best_sp = max(species_taxids, key=lambda sp: r[sp])
        map_counts[best_sp] += 1

    # Uniform BF denominator: proportion under flat Dirichlet(1) = 1/K.
    uniform_p = 1.0 / K

    species_list: List[SpeciesEstimate] = []
    for sp in species_taxids:
        # Posterior Beta parameters for this species' marginal.
        alpha_sp = prior_alphas[sp]
        alpha_rest = alpha_total - alpha_sp
        weighted_sp = sum(r[sp] for r in responsibilities)
        weighted_rest = n_reads - weighted_sp

        a_k = alpha_sp + weighted_sp
        b_k = alpha_rest + weighted_rest
        mean_p = a_k / (a_k + b_k) if (a_k + b_k) > 0 else uniform_p
        ci_lo, ci_hi = _beta_ci(a_k, b_k)

        # Bayes factor: posterior_mean / uniform_p.
        bf = mean_p / uniform_p if uniform_p > 0 else 1.0

        species_list.append(
            SpeciesEstimate(
                taxid=sp,
                name=taxonomy.name(sp),
                proportion_mean=round(mean_p, 6),
                proportion_ci_low=round(max(0.0, ci_lo), 6),
                proportion_ci_high=round(min(1.0, ci_hi), 6),
                bayes_factor=round(bf, 4),
                supporting_reads=map_counts[sp],
                prior_alpha=round(prior_alphas[sp], 4),
                prior_evidence=prior_evidence.get(sp, "uniform"),
                ref_bases_in_db=ref_bases.get(sp, 0) if ref_bases else 0,
            )
        )

    # Sort highest proportion first.
    species_list.sort(key=lambda s: s.proportion_mean, reverse=True)

    return DeconvolutionResult(
        clade_taxid=clade_taxid,
        clade_name=taxonomy.name(clade_taxid),
        clade_rank=taxonomy.rank(clade_taxid),
        sample_id=sample_id,
        n_reads_total=n_reads,
        n_species_tested=K,
        species=species_list,
        converged=converged,
        n_em_iterations=n_iter,
        sensitivity=sensitivity,
        length_normalized=length_normalize and ref_bases is not None and any(v > 0 for v in ref_bases.values()),
    )


# ── mini-DB alignment enrichment ─────────────────────────────────────────────

def enrich_alignment_evidence(
    clade_reads: List[ReadAssignment],
    mini_db_prefix: Path,
    query_fasta: Path,
    threads: int,
    workdir: Path,
    verbose: bool = False,
    last_m: int = 1000,
) -> List[ReadAssignment]:
    """Re-align clade reads against mini-DB; return updated ReadAssignment list.

    Steps:
    1. Write a temp FASTA of clade read sequences to workdir/mini_db_query.fa
       (use ReadAssignment.read_id as header, ReadAssignment.read_sequence as seq;
        skip reads with empty read_sequence)
    2. Run lastal against mini_db_prefix using run_chunked_alignment() from align.py
       with last_output_format='maf'
    3. Parse MAF hits via iter_last_maf_hits() from io.py
    4. For each read: merge evidence → take max(main_bitscore, mini_bitscore)
       per taxid, update alignment_evidence_json
    5. Return updated copies of clade_reads (use dataclasses.replace())

    Returns the original list unchanged if no reads have read_sequence populated
    or if alignment produces no hits.
    """
    from .align import run_chunked_alignment
    from .io import iter_last_maf_hits

    # 1. Filter reads with sequences
    reads_with_seq = [r for r in clade_reads if r.read_sequence]
    if not reads_with_seq:
        if verbose:
            log.debug("enrich_alignment_evidence: no reads with sequence — skipping")
        return clade_reads

    workdir.mkdir(parents=True, exist_ok=True)
    mini_query = workdir / "mini_db_query.fa"
    mini_maf = workdir / "mini_db.maf"

    # 1. Write temp FASTA
    with mini_query.open("w", encoding="utf-8") as fh:
        for r in reads_with_seq:
            fh.write(f">{r.read_id}\n{r.read_sequence}\n")

    if verbose:
        log.debug(
            "enrich_alignment_evidence: wrote %d reads to %s",
            len(reads_with_seq), mini_query,
        )

    # 2. Run lastal via run_chunked_alignment
    try:
        run_chunked_alignment(
            aligner="last",
            query=mini_query,
            output=mini_maf,
            workdir=workdir,
            last_db_prefix=str(mini_db_prefix),
            last_train_file=None,
            last_output_format="maf",
            threads=threads,
            chunk_size=50000,
            resume=True,
            verbose=verbose,
            last_m=last_m,
        )
    except Exception as exc:
        if verbose:
            log.warning("enrich_alignment_evidence: lastal failed (%s) — skipping enrichment", exc)
        return clade_reads

    if not mini_maf.exists() or mini_maf.stat().st_size == 0:
        return clade_reads

    # 3. Parse MAF hits → {read_id: {taxid: max_bitscore}}
    mini_hits: Dict[str, Dict[str, float]] = {}
    try:
        for hit in iter_last_maf_hits(mini_maf):
            if hit.read_id not in mini_hits:
                mini_hits[hit.read_id] = {}
            tid = str(hit.taxid)
            bs = float(hit.bitscore)
            if tid not in mini_hits[hit.read_id] or bs > mini_hits[hit.read_id][tid]:
                mini_hits[hit.read_id][tid] = bs
    except Exception as exc:
        if verbose:
            log.warning("enrich_alignment_evidence: MAF parsing failed (%s) — returning original reads", exc)
        return clade_reads

    if not mini_hits:
        return clade_reads

    # 4. Merge evidence per read: take max bitscore per taxid
    updated: List[ReadAssignment] = []
    for r in clade_reads:
        read_mini = mini_hits.get(r.read_id)
        if not read_mini:
            updated.append(r)
            continue

        # Parse existing evidence
        existing = _parse_alignment_evidence(r.alignment_evidence_json)

        # Merge: keep max per taxid
        merged = dict(existing)
        for tid, bs in read_mini.items():
            if tid not in merged or bs > merged[tid]:
                merged[tid] = bs

        new_json = json.dumps(
            [{"taxid": t, "bitscore": b} for t, b in merged.items()]
        )
        updated.append(dataclasses.replace(r, alignment_evidence_json=new_json))

    return updated


# ── taxonomy-based mini-DB config inference ──────────────────────────────────

# NCBI taxonomy root taxids for major domains
_BACTERIA_TAXID = "2"
_ARCHAEA_TAXID = "2157"
_EUKARYOTA_TAXID = "2759"
_VIRUSES_TAXID = "10239"
_MAMMALIA_TAXID = "40674"   # mammals — short aDNA reads → organelle+barcode only
_AVES_TAXID = "8782"        # birds — same reasoning as mammals
_PROK_ROOTS = frozenset([_BACTERIA_TAXID, _ARCHAEA_TAXID, _VIRUSES_TAXID])
# Eukaryote groups where nuclear chromosomes are too large/conserved for short aDNA reads.
_EUK_SEDADNA_ROOTS = frozenset([_MAMMALIA_TAXID, _AVES_TAXID])


def _infer_clade_ref_mode(clade_tid: str, taxonomy: Taxonomy) -> str:
    """Return the best mini-DB ref_mode for a clade based on its domain.

    - Prokaryotic/viral clades → "mini-db-prok" (complete genomes + 16S barcodes).
    - Mammalian / avian clades → "mini-db-euk-sedadna" (organelle + barcode only;
      nuclear chromosomes are too conserved for short sediment aDNA reads ≤80 bp).
    - Other eukaryotic clades → "mini-db" (organelle-first + limited nuclear).
    - Unknown / mixed domains → "mini-db-mixed" (balanced across tiers).
    """
    def _is_under(tid: str, root: str) -> bool:
        return tid == root or taxonomy.is_descendant(tid, root)

    is_prok = any(_is_under(clade_tid, r) for r in _PROK_ROOTS)
    is_euk = _is_under(clade_tid, _EUKARYOTA_TAXID)
    is_sedadna_euk = any(_is_under(clade_tid, r) for r in _EUK_SEDADNA_ROOTS)

    if is_prok and not is_euk:
        return "mini-db-prok"
    if is_sedadna_euk:
        return "mini-db-euk-sedadna"
    if is_euk:
        return "mini-db"
    return "mini-db-mixed"


# ── clade detection ───────────────────────────────────────────────────────────

def detect_ambiguous_clades(
    taxonomy: Taxonomy,
    summaries: List[TaxonSummary],
    assignments: List[ReadAssignment],
    min_species: int = 2,
    min_reads_per_species: int = _MIN_READS_SPECIES,
    min_reads_clade: int = _MIN_READS_CLADE,
    target_ranks: Tuple[str, ...] = _TARGET_RANKS,
    restrict_to_ancestors: Optional[set] = None,
) -> List[Tuple[str, str]]:
    """Identify (clade_taxid, sample_id) pairs that warrant deconvolution.

    A clade is flagged when:
    - Its rank is in target_ranks (genus or family by default), OR
      it is the LCA of ≥2 species that each have ≥ min_reads_per_species
    - Total reads within the clade group ≥ min_reads_clade

    restrict_to_ancestors:
        If provided, only detect clades that are descendants (or equal) of at
        least one of these taxids.  Use to limit detection to a specific clade
        (e.g. {"33554"} for Carnivora) without scanning the whole sample.
    """
    # Map sample → TaxonSummary for quick lookup.
    # First pass: collect all species-level taxa per (sample, genus/family).
    # We look at direct species-level assignments within the clade.

    # Collect species-level summaries grouped by (clade, sample).
    species_by_clade: Dict[Tuple[str, str], List[TaxonSummary]] = {}

    for ts in summaries:
        if ts.rank not in ("species", "subspecies"):
            continue
        for rank in target_ranks:
            anc = taxonomy.ranked_ancestor(ts.taxid, [rank])
            if anc is None:
                continue
            # Skip clades outside the requested ancestor set (fast path for targeted runs)
            if restrict_to_ancestors is not None:
                if not any(
                    str(anc) == str(ra) or taxonomy.is_descendant(str(anc), str(ra))
                    for ra in restrict_to_ancestors
                ):
                    continue
            key = (anc, ts.sample_id)
            species_by_clade.setdefault(key, []).append(ts)

    results: List[Tuple[str, str]] = []
    seen: set = set()
    for (clade_tid, sid), species in species_by_clade.items():
        qualifying = [
            sp for sp in species
            if sp.cumulative_hard_reads >= min_reads_per_species
        ]
        if len(qualifying) < min_species:
            continue
        total_reads = sum(sp.cumulative_hard_reads for sp in qualifying)
        if total_reads < min_reads_clade:
            continue
        key = (clade_tid, sid)
        if key not in seen:
            seen.add(key)
            results.append(key)

    return results


# ── top-level runner ──────────────────────────────────────────────────────────

def run_deconvolution(
    taxonomy: Taxonomy,
    summaries: List[TaxonSummary],
    assignments: List[ReadAssignment],
    base_alpha: float = 1.0,
    temperature: float = _TEMPERATURE,
    min_species: int = 2,
    min_reads_per_species: int = _MIN_READS_SPECIES,
    min_reads_clade: int = _MIN_READS_CLADE,
    target_ranks: Tuple[str, ...] = _TARGET_RANKS,
    restrict_to_ancestors: Optional[set] = None,
    # Mini-DB enrichment
    nodes_path: Optional[str | Path] = None,
    blast_db_dir: Optional[str | Path] = None,
    query_fasta: Optional[Path] = None,
    deconv_db_dir: Optional[Path] = None,
    threads: int = 8,
    max_clade_seqs_per_taxon: int = 5000,
    use_mini_db: bool = True,
    max_clade_db_mb: float = 50.0,
    mini_db_timeout_sec: Optional[int] = None,
    max_parallel_mini_dbs: int = 1,
    mini_db_ref_mode: str = "auto",
    mini_db_index_path: Optional[str | Path] = None,
    sensitivity: str = "balanced",
    length_normalize: bool = True,
) -> List[DeconvolutionResult]:
    """Run within-clade deconvolution for all ambiguous clades.

    Returns a list of DeconvolutionResult, one per (clade, sample) pair.
    Empty list if no clades meet the criteria.

    If use_mini_db is True and blast_db_dir / nodes_path are provided, a
    per-clade mini LAST DB is built and used to enrich alignment evidence
    before running the EM mixture model.

    mini_db_ref_mode controls which sequences are prioritised in the mini-DB:
    - "auto" (default): infers config from clade domain — prokaryotes/viruses
      use "mini-db-prok" (nuclear+barcode heavy, no organelle slots);
      eukaryotes use "mini-db" (organelle-first); mixed/unknown use
      "mini-db-mixed" (balanced).
    - Any explicit _REF_MODES key bypasses inference.
    """
    ambiguous = detect_ambiguous_clades(
        taxonomy, summaries, assignments,
        min_species=min_species,
        min_reads_per_species=min_reads_per_species,
        min_reads_clade=min_reads_clade,
        target_ranks=target_ranks,
        restrict_to_ancestors=restrict_to_ancestors,
    )
    if not ambiguous:
        return []

    # Resolve deconv_db_dir
    _do_mini_db = (
        use_mini_db
        and blast_db_dir is not None
        and nodes_path is not None
    )
    if _do_mini_db:
        if deconv_db_dir is None:
            if query_fasta is not None:
                deconv_db_dir = Path(query_fasta).parent / "deconvolution_dbs"
            else:
                deconv_db_dir = Path(tempfile.mkdtemp(prefix="fillet_deconv_dbs_"))
        deconv_db_dir = Path(deconv_db_dir)
        deconv_db_dir.mkdir(parents=True, exist_ok=True)

    # Build lookup indexes.
    summaries_by_key: Dict[Tuple[str, str], TaxonSummary] = {
        (ts.sample_id, ts.taxid): ts for ts in summaries
    }

    # Collect species-level taxa per clade.
    clade_species: Dict[Tuple[str, str], List[str]] = {}
    for ts in summaries:
        if ts.rank not in ("species", "subspecies"):
            continue
        for rank in target_ranks:
            anc = taxonomy.ranked_ancestor(ts.taxid, [rank])
            if anc is None:
                continue
            key = (anc, ts.sample_id)
            if key in {(c, s) for c, s in ambiguous}:
                clade_species.setdefault(key, [])
                sp_sum = summaries_by_key.get((ts.sample_id, ts.taxid))
                if (
                    sp_sum is not None
                    and sp_sum.cumulative_hard_reads >= min_reads_per_species
                ):
                    if ts.taxid not in clade_species[key]:
                        clade_species[key].append(ts.taxid)

    # Index assignments by (sample_id, assigned_taxid and ancestors).
    # A read belongs to a clade if its assigned taxid is a descendant of the clade.
    results: List[DeconvolutionResult] = []

    # --- Phase 1: Build mini-DBs in parallel (one per unique clade_taxid) ---
    mini_db_prefixes: Dict[str, Optional[Path]] = {}

    if _do_mini_db and deconv_db_dir is not None:
        from .builddb import (
            build_clade_mini_db, LastDbTimeoutError,
            MINI_DB_SENSITIVITY, apply_sensitivity_to_config, _REF_MODES,
        )

        _sens_preset = MINI_DB_SENSITIVITY.get(sensitivity, MINI_DB_SENSITIVITY["balanced"])
        log.info(
            "Mini-DB sensitivity: %s (pool=%d, keep=%d, scope=%s)",
            _sens_preset.label, _sens_preset.organelle_pool,
            _sens_preset.organelle_keep, _sens_preset.scope_rank,
        )

        # --- A priori narrowing: compute per-clade scope expansion taxids ---
        # For each clade, collect observed species taxids, then expand to genus/family
        # based on sensitivity scope.  This gives the "fetch from" seed set — the
        # expansion will include all congeneric (or confamilial) species, not just those
        # that appeared in the data, but the origin is anchored in observed signal.
        _scope_seeds: Dict[str, Set[str]] = {}   # clade_taxid → set of seed taxids for expand_taxids

        for clade_tid, sid in ambiguous:
            observed_sp = set(clade_species.get((clade_tid, sid), []))
            if not observed_sp or _sens_preset.scope_rank == "clade":
                # "clade" scope: let build_clade_mini_db use its default full expansion
                _scope_seeds[clade_tid] = set()
                continue
            seed_set: Set[str] = set()
            for sp_tid in observed_sp:
                anc = taxonomy.ranked_ancestor(sp_tid, [_sens_preset.scope_rank])
                seed_set.add(anc if anc else sp_tid)
            # Union across samples for the same clade
            existing = _scope_seeds.get(clade_tid, set())
            _scope_seeds[clade_tid] = existing | seed_set

        unique_clades = list({clade_tid for clade_tid, _sid in ambiguous})

        # --- Pre-load NT index once for ALL clades (avoids one gzip read per clade) ---
        # Each gzip read can take 30+ min on cold NFS cache; pre-loading trades memory
        # for a single pass covering the union of all clade taxid sets.
        _preloaded_nt_index: Optional[Dict] = None
        if mini_db_index_path is not None and Path(mini_db_index_path).exists():
            from .builddb import load_nt_accession_index
            log.info(
                "Pre-loading NT accession index for %d clades (single gzip pass) …",
                len(unique_clades),
            )
            # Use in-memory taxonomy.descendants() — avoids re-reading nodes.dmp per clade.
            _union_taxids: set = set()
            for _ct in unique_clades:
                _seeds_ct = _scope_seeds.get(_ct) or None
                if _seeds_ct:
                    for _seed in _seeds_ct:
                        _union_taxids.update(taxonomy.descendants(_seed))
                else:
                    _union_taxids.update(taxonomy.descendants(_ct))
            log.info(
                "NT index pre-load: %d union taxids across all clades …",
                len(_union_taxids),
            )
            _preloaded_nt_index = load_nt_accession_index(
                mini_db_index_path, taxids=_union_taxids
            )
            log.info(
                "NT index pre-loaded: %d taxid entries in memory.",
                len(_preloaded_nt_index),
            )

        def _build_one_mini_db(clade_tid: str) -> Tuple[str, Optional[Path]]:
            try:
                _ref_mode = (
                    _infer_clade_ref_mode(clade_tid, taxonomy)
                    if mini_db_ref_mode == "auto"
                    else mini_db_ref_mode
                )
                # Apply sensitivity caps on top of base ref mode config
                _base_config = _REF_MODES.get(_ref_mode)
                _eff_config = (
                    apply_sensitivity_to_config(_base_config, _sens_preset)
                    if _base_config is not None else None
                )
                # A priori scope seeds (empty set → no restriction)
                _seeds = _scope_seeds.get(clade_tid) or None
                log.debug(
                    "Mini-DB clade %s: ref_mode=%s sensitivity=%s scope_seeds=%d",
                    clade_tid, _ref_mode, sensitivity, len(_seeds) if _seeds else 0,
                )
                prefix = build_clade_mini_db(
                    clade_taxid=clade_tid,
                    nodes_path=nodes_path,
                    blast_db_dir=blast_db_dir,
                    output_dir=deconv_db_dir,
                    threads=threads,
                    max_seqs_per_taxon=max_clade_seqs_per_taxon,
                    verbose=False,
                    max_clade_db_mb=max_clade_db_mb,
                    timeout_sec=mini_db_timeout_sec,
                    ref_mode=_ref_mode,
                    index_path=mini_db_index_path,
                    restrict_taxids=_seeds,
                    ref_mode_override=_eff_config,
                    preloaded_per_taxid=_preloaded_nt_index,
                )
                return clade_tid, prefix
            except LastDbTimeoutError as exc:
                log.warning(
                    "Mini-DB for clade %s timed out (%s) — using main-DB evidence.",
                    clade_tid, exc,
                )
                return clade_tid, None
            except Exception as exc:
                log.warning(
                    "Mini-DB build failed for clade %s: %s — using main-DB evidence.",
                    clade_tid, exc,
                )
                return clade_tid, None

        if max_parallel_mini_dbs <= 1:
            for ct in unique_clades:
                ct_key, prefix = _build_one_mini_db(ct)
                mini_db_prefixes[ct_key] = prefix
        else:
            from concurrent.futures import ThreadPoolExecutor, as_completed
            with ThreadPoolExecutor(max_workers=max_parallel_mini_dbs) as pool:
                futs = {pool.submit(_build_one_mini_db, ct): ct for ct in unique_clades}
                for fut in as_completed(futs):
                    ct_key, prefix = fut.result()
                    mini_db_prefixes[ct_key] = prefix

    # --- Count reference bases per taxid from built mini-DB FASTAs ---
    # Used for reference-length normalization in deconvolve_clade().
    # Priority: subsampled.fa > extracted.fa (subsampled is what LAST actually indexed).
    mini_db_raw_bases: Dict[str, Dict[str, int]] = {}
    if _do_mini_db and length_normalize:
        for ct, prefix in mini_db_prefixes.items():
            if prefix is None:
                continue
            for suffix in (".subsampled.fa", ".extracted.fa"):
                fa_path = Path(str(prefix) + suffix)
                if fa_path.exists():
                    try:
                        mini_db_raw_bases[ct] = _count_fasta_bases_by_taxid(fa_path)
                        log.debug(
                            "Mini-DB base counts for clade %s: %d taxids from %s",
                            ct, len(mini_db_raw_bases[ct]), fa_path.name,
                        )
                    except Exception as exc:
                        log.warning("Failed to count FASTA bases for clade %s: %s", ct, exc)
                    break

    # --- Phase 2: EM deconvolution per (clade, sample) ---
    for clade_tid, sid in ambiguous:
        species_taxids = clade_species.get((clade_tid, sid), [])
        if len(species_taxids) < min_species:
            continue

        clade_reads: List[ReadAssignment] = [
            a for a in assignments
            if a.sample_id == sid
            and a.assigned_taxid != "0"
            and taxonomy.is_descendant(a.assigned_taxid, clade_tid)
        ]
        if len(clade_reads) < min_reads_clade:
            continue

        if _do_mini_db and deconv_db_dir is not None:
            mini_prefix = mini_db_prefixes.get(clade_tid)
            if mini_prefix is not None:
                try:
                    workdir = deconv_db_dir / f"clade_{clade_tid}" / "align_work"
                    clade_reads = enrich_alignment_evidence(
                        clade_reads=clade_reads,
                        mini_db_prefix=mini_prefix,
                        query_fasta=query_fasta or (deconv_db_dir / "query.fa"),
                        threads=threads,
                        workdir=workdir,
                        verbose=False,
                    )
                except Exception as exc:
                    log.warning(
                        "Mini-DB enrichment failed for clade %s sample %s: %s — "
                        "falling back to main-DB alignment evidence.",
                        clade_tid, sid, exc,
                    )

        prior_alphas, prior_evidence = _build_prior_alpha(
            species_taxids, sid, summaries_by_key, base_alpha
        )

        # Build per-species reference base counts for length normalization
        _clade_raw = mini_db_raw_bases.get(clade_tid, {})
        _ref_bases: Optional[Dict[str, int]] = (
            _map_to_species_ref_bases(_clade_raw, set(species_taxids), taxonomy)
            if _clade_raw
            else None
        )

        result = deconvolve_clade(
            clade_taxid=clade_tid,
            sample_id=sid,
            clade_assignments=clade_reads,
            taxonomy=taxonomy,
            species_taxids=species_taxids,
            prior_alphas=prior_alphas,
            prior_evidence=prior_evidence,
            temperature=temperature,
            ref_bases=_ref_bases,
            length_normalize=length_normalize,
            sensitivity=sensitivity,
        )
        results.append(result)

    return results


# ── TSV serialisation ─────────────────────────────────────────────────────────

def deconvolution_to_rows(results: List[DeconvolutionResult]) -> List[Dict]:
    """Flatten DeconvolutionResult list to a list of dicts suitable for TSV writing."""
    rows: List[Dict] = []
    for r in results:
        for sp in r.species:
            rows.append(
                {
                    "clade_taxid": r.clade_taxid,
                    "clade_name": r.clade_name,
                    "clade_rank": r.clade_rank,
                    "sample_id": r.sample_id,
                    "n_reads_total": r.n_reads_total,
                    "n_species_tested": r.n_species_tested,
                    "converged": r.converged,
                    "n_em_iterations": r.n_em_iterations,
                    "species_taxid": sp.taxid,
                    "species_name": sp.name,
                    "proportion_mean": sp.proportion_mean,
                    "proportion_ci_low": sp.proportion_ci_low,
                    "proportion_ci_high": sp.proportion_ci_high,
                    "bayes_factor": sp.bayes_factor,
                    "supporting_reads": sp.supporting_reads,
                    "prior_alpha": sp.prior_alpha,
                    "prior_evidence": sp.prior_evidence,
                    "ref_bases_in_db": sp.ref_bases_in_db,
                    "sensitivity": r.sensitivity,
                    "length_normalized": r.length_normalized,
                }
            )
    return rows


# ── Runtime estimation ────────────────────────────────────────────────────────

@dataclass
class CladeRuntimeEstimate:
    """Per-clade runtime estimate for a single sensitivity level."""
    clade_taxid: str
    clade_name: str
    n_reads: int
    n_species: int
    est_minutes_low: float
    est_minutes_high: float


@dataclass
class DeconvolutionRuntimeEstimate:
    """Full runtime estimate across all clades for a given sensitivity level."""
    sensitivity: str
    label: str
    description: str
    n_clades: int
    total_reads: int
    est_hours_low: float
    est_hours_high: float
    per_clade: List[CladeRuntimeEstimate]

    @property
    def summary(self) -> str:
        lo, hi = self.est_hours_low, self.est_hours_high
        if hi < 0.17:  # <10 min
            return f"{int(lo * 60)}–{int(hi * 60)} min"
        if hi < 2.0:
            return f"{lo:.1f}–{hi:.1f} hr"
        return f"{lo:.0f}–{hi:.0f} hr"

    @property
    def walk_away_threshold(self) -> str:
        """Human-readable walk-away guidance."""
        hi = self.est_hours_high
        if hi < 0.25:
            return "Coffee break (< 15 min)"
        if hi < 1.0:
            return "Short break (< 1 hr)"
        if hi < 4.0:
            return "Walk away for a few hours"
        if hi < 12.0:
            return "Overnight run"
        return "Multi-day run — consider a faster sensitivity"


# Timing anchors (min/clade) from MiniDbSensitivity.est_time strings, validated
# against NHB-7-E runs.  Scaled by read count relative to a 10K-read baseline.
_TIMING_PER_CLADE: Dict[str, Tuple[float, float]] = {
    "fast":       (1.0,   3.0),
    "balanced":   (5.0,  15.0),
    "thorough":  (15.0,  45.0),
    "exhaustive": (30.0, 120.0),
}
_READ_BASELINE = 10_000  # reads/clade at which anchors were calibrated


def estimate_deconvolution_runtime(
    ambiguous_clades: List[Tuple[str, str]],
    clade_species: Dict[Tuple[str, str], List[str]],
    clade_read_counts: Dict[Tuple[str, str], int],
    taxonomy: "Taxonomy",
    min_reads_clade: int = 20,
    min_species: int = 2,
) -> List[DeconvolutionRuntimeEstimate]:
    """Estimate deconvolution wall-clock time at each sensitivity level.

    Parameters
    ----------
    ambiguous_clades:
        (clade_taxid, sample_id) pairs that qualify for deconvolution.
    clade_species:
        Candidate species list per (clade_taxid, sample_id).
    clade_read_counts:
        Number of reads in each (clade_taxid, sample_id).
    taxonomy:
        Taxonomy instance for clade name lookup.
    min_reads_clade / min_species:
        Filtering thresholds — clades below either are excluded.

    Returns
    -------
    One DeconvolutionRuntimeEstimate per sensitivity level (fast → exhaustive),
    sorted fastest first.
    """
    from fillet.builddb import MINI_DB_SENSITIVITY  # local import avoids circular

    # Deduplicate clades across samples — same clade built once per sample pair
    qualifying: List[Tuple[str, str]] = []
    seen_clades: Set[str] = set()
    for clade_tid, sid in ambiguous_clades:
        n_sp = len(clade_species.get((clade_tid, sid), []))
        n_reads = clade_read_counts.get((clade_tid, sid), 0)
        if n_sp < min_species or n_reads < min_reads_clade:
            continue
        qualifying.append((clade_tid, sid))
        seen_clades.add(clade_tid)

    results: List[DeconvolutionRuntimeEstimate] = []

    for sens_name, preset in MINI_DB_SENSITIVITY.items():
        t_low, t_high = _TIMING_PER_CLADE.get(sens_name, (5.0, 30.0))
        per_clade: List[CladeRuntimeEstimate] = []
        total_reads = 0

        for clade_tid, sid in qualifying:
            species_taxids = clade_species.get((clade_tid, sid), [])
            n_reads = clade_read_counts.get((clade_tid, sid), 0)
            total_reads += n_reads

            # Scale timing by read count relative to calibration baseline
            scale = max(1.0, n_reads / _READ_BASELINE)
            cl_low = t_low * scale
            cl_high = t_high * scale

            try:
                clade_name = taxonomy.name(clade_tid) or clade_tid
            except Exception:
                clade_name = clade_tid

            per_clade.append(CladeRuntimeEstimate(
                clade_taxid=clade_tid,
                clade_name=clade_name,
                n_reads=n_reads,
                n_species=len(species_taxids),
                est_minutes_low=cl_low,
                est_minutes_high=cl_high,
            ))

        total_low_min = sum(c.est_minutes_low for c in per_clade)
        total_high_min = sum(c.est_minutes_high for c in per_clade)

        results.append(DeconvolutionRuntimeEstimate(
            sensitivity=sens_name,
            label=preset.label,
            description=preset.description,
            n_clades=len(per_clade),
            total_reads=total_reads,
            est_hours_low=total_low_min / 60.0,
            est_hours_high=total_high_min / 60.0,
            per_clade=per_clade,
        ))

    return results
