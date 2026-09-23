"""relic_lca — RELIC-LCA classifier core for ancient-DNA metagenomics.

RELIC-LCA (Ranked Evidence Likelihood Integrated Classification — Lowest Common
Ancestor) assigns each aligned read a posterior probability distribution over
taxonomy using a Bayesian EM model that accounts for aDNA damage patterns,
reference breadth, edit distance, and bitscore quality.

Algorithm overview:
  1. Parse BLAST/LAST hits per read; apply kingdom-specific bitscore/identity
     filters and genus soft-cap (``genus_soft_cap_tbf``).
  2. Build an LCA candidate set per read; score candidates with graduated
     cross-clade penalties (``cross_clade_graduated``).
  3. EM iterations refine per-taxon expected abundances and per-read posteriors
     until convergence or the iteration limit is reached.
  4. Hard filters (stacking, SES+windows, blank fraction) prune FPs after EM.
  5. Cascade ghost-node cleanup removes orphaned ancestor nodes.
  6. Output: read assignments + per-taxon TaxonSummary objects.

Key classes / functions:
  RelicLCA          — top-level entry point; configure and call classify_reads()
  TaxonSummary      — per-taxon metric bundle written to SQLite + TSV
  ReadAssignment    — per-read LCA result
  classify_reads()  — orchestrates EM + filters + output
  _walk_tree()      — bottom-up LCA resolution
  _gini_sparse()    — sparse Gini coefficient (357× faster than zero-padded list)

Called by: metagenome.py (via cli.py cmd_classify), relic_lca CLI
Calls:     taxonomy.py (tree traversal), io.py (BLAST/LAST hit parsing)
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, asdict, replace as dc_replace
from typing import Any, Dict, Iterable, List, Optional, Tuple, Set
import json
import math

from .io import Hit, _bare_accession
from .taxonomy import Taxonomy

# Rank levels for cross-clade detection.  Mirrors builddb._RANK_LEVEL (subset).
# Used to determine whether the LCA of a candidate hit with the best hit is above
# the order rank (level 16), which triggers the cross_clade_hit_penalty.
_RANK_LEVEL: Dict[str, int] = {
    "species": 3, "genus": 7, "family": 11,
    "order": 16, "superorder": 17,
    "class": 20, "superclass": 21,
    "phylum": 23, "kingdom": 26, "superkingdom": 27,
}

# Rank-group tiers for the per-read hit-diversity rank-promotion mechanism
# (RelicLCAClassifier._compute_diversity_boosts / _walk_tree). Mirrors the
# family/order rank-vocabulary groups used elsewhere in this module
# (summarize_assignments's local _FAM_RANKS/_ORD_RANKS) so "family" and
# "order" tiers correctly absorb subfamily/suborder/etc rather than treating
# them as unranked and falling through to a coarser tier.
_HIT_DIVERSITY_GENUS_RANKS: List[str] = ["genus"]
_HIT_DIVERSITY_FAMILY_RANKS: List[str] = ["family", "superfamily"]
_HIT_DIVERSITY_ORDER_RANKS: List[str] = ["order", "suborder", "infraorder", "superorder"]
_HIT_DIVERSITY_CLASS_RANKS: List[str] = ["class"]

# Numeric _RANK_LEVEL cutoff for each tier (the FINEST level among the tier's
# own rank-group members that actually have a defined numeric level) -- used
# by _walk_tree to decide whether a given descent step is "at this tier or
# finer" and should therefore receive that tier's boost. Ranks not present in
# _RANK_LEVEL (e.g. suborder, infraorder, superfamily) don't contribute a
# cutoff value directly; _effective_rank_level() resolves them to the nearest
# coarser ancestor rank that IS in _RANK_LEVEL before comparing against these
# cutoffs.
#
# Deliberately the MIN (not max) of the group's *defined* levels: this list
# doubles as the rank-group passed to ranked_ancestor() for counting distinct
# ancestors (a nominal/set-membership use, where lumping order/suborder/
# infraorder/superorder together is correct), but here it also derives a
# NUMERIC threshold, where the two uses are not interchangeable. _RANK_LEVEL
# happens to independently define "superorder": 17 (one level COARSER than
# "order": 16) while "suborder"/"infraorder" are left undefined -- taking
# max() over the raw group therefore silently extended the order-tier cutoff
# to superorder's coarser level, applying the order-tier boost one rank
# higher than the tier's own name/docstring ("suppresses descent into family/
# genus/species-rank nodes") ever claimed.
# (family/genus/class tiers were unaffected -- "superfamily" has no
# independent _RANK_LEVEL entry, so max()/min() agreed for them already.)
def _tier_level_cutoff(ranks: List[str]) -> int:
    defined = [_RANK_LEVEL[r] for r in ranks if r in _RANK_LEVEL]
    return min(defined) if defined else -1


_HIT_DIVERSITY_GENUS_LEVEL_CUTOFF = _tier_level_cutoff(_HIT_DIVERSITY_GENUS_RANKS)
_HIT_DIVERSITY_FAMILY_LEVEL_CUTOFF = _tier_level_cutoff(_HIT_DIVERSITY_FAMILY_RANKS)
_HIT_DIVERSITY_ORDER_LEVEL_CUTOFF = _tier_level_cutoff(_HIT_DIVERSITY_ORDER_RANKS)

# NCBI superkingdom / kingdom anchor taxids for per-taxon filter dispatch.
# These match the same constants in builddb.py — kept separate to avoid a
# circular import between the two modules.
_SK_BACTERIA     = "2"
_SK_ARCHAEA      = "2157"
_SK_EUKARYOTA    = "2759"
_SK_METAZOA      = "33208"   # Animals
_SK_VIRIDIPLANTAE = "33090"  # Plants
_SK_FUNGI        = "4751"
_SK_VIRUSES      = "10239"

# Finer-than-kingdom anchors, used only for the per-group coverage-density
# safeguard (_taxon_eco_group() below) -- matches plausibility.py's
# _GBIF_GROUP_ALIASES vocabulary so a coverage_density dict (keyed by whatever
# taxa_groups a generate_plausibility() run actually queried) can be looked up
# directly, without a separate name-mapping table.
_SK_MAMMALIA       = "40674"
_SK_AVES           = "8782"
_SK_ACTINOPTERYGII = "7898"   # ray-finned fish -- matches _GBIF_GROUP_ALIASES["fish"]
_SK_AMPHIBIA       = "8292"
_SK_INSECTA        = "50557"
_SK_SAUROPSIDA     = "8457"   # reptiles+birds; checked AFTER aves below so this
                              # branch only ever matches non-avian reptiles

# Expected full-length (bp) for each barcode locus type, used to scale the barcode
# downweight: a reference that spans the whole gene/region carries more taxonomic
# signal than a short PCR-amplicon-sized fragment of the same locus, so it should be
# penalized less. Values are approximate typical full-length sizes; a reference at or
# above this length gets the least penalty, shorter fragments are penalized more.
_LOCUS_FULL_LENGTH: Dict[str, int] = {
    "rbcL": 1400, "matK": 1500, "trnL": 700, "trnH": 500, "trnS": 400,
    "psbA": 1050, "psbB": 1500, "rpoB": 1200, "rpoC": 1500, "atpB": 1500,
    "12S_rRNA": 950, "16S_rRNA": 1500, "18S_rRNA": 1800, "28S_rRNA": 3000, "23S_rRNA": 2900,
    "ITS": 700, "COI": 650, "cytb": 1140,
}
_LOCUS_FULL_LENGTH_DEFAULT = 1000

# Kingdoms for which stk/SES stacking filters are safe.  Eukaryotes using
# organelle/barcode references have high stk by construction — not a filter signal.
_STACKING_FILTER_KINGDOMS = frozenset({"bacteria", "archaea", "viruses", "unknown"})
# Kingdoms for the strict eukaryote stacking filter (max_stack_concentration_filter_eukaryotes).
# Applied at a much higher threshold than the prokaryote filter: only fires when stk is extreme
# (≥ 0.95 default) AND mean_windows_per_ref is very low (< 3 default), which is the signature
# of a cross-genus conserved-locus hit with no genuine coverage breadth at all.
_EUK_STACKING_KINGDOMS = frozenset({"plants", "animals", "fungi", "eukaryota"})
# Kingdoms where short-reference filters (min_reads_fungi, damage-weight down-scaling)
# apply: ITS/18S references are too short for stk/SES to discriminate.
_SHORT_REF_KINGDOMS = frozenset({"fungi", "eukaryota"})

# Detection order: most specific first.
_KINGDOM_DETECT_ORDER: List[Tuple[str, str]] = [
    ("animals",   _SK_METAZOA),
    ("plants",    _SK_VIRIDIPLANTAE),
    ("fungi",     _SK_FUNGI),
    ("bacteria",  _SK_BACTERIA),
    ("archaea",   _SK_ARCHAEA),
    ("eukaryota", _SK_EUKARYOTA),
    ("viruses",   _SK_VIRUSES),
]


def _taxon_kingdom(taxid: str, taxonomy: "Taxonomy") -> str:
    """Return the broad kingdom for *taxid* using the Taxonomy object.

    Returns one of: ``"bacteria"``, ``"archaea"``, ``"animals"``,
    ``"plants"``, ``"fungi"``, ``"eukaryota"`` (other/protists),
    ``"viruses"``, or ``"unknown"``.
    """
    ancestor_set = set(taxonomy.ancestors(taxid))
    for kingdom, anchor in _KINGDOM_DETECT_ORDER:
        if anchor in ancestor_set:
            return kingdom
    return "unknown"


# Detection order most-specific-first; mirrors plausibility.py's taxa_groups
# vocabulary (mammals/birds/fish/amphibians/insects/reptiles).
_ECO_GROUP_DETECT_ORDER: List[Tuple[str, str]] = [
    ("mammals",    _SK_MAMMALIA),
    ("birds",      _SK_AVES),
    ("fish",       _SK_ACTINOPTERYGII),
    ("amphibians", _SK_AMPHIBIA),
    ("insects",    _SK_INSECTA),
    ("reptiles",   _SK_SAUROPSIDA),
]

# When looking up a taxon's own finest group in a coverage_density dict, also
# try progressively coarser groups actually present in that dict -- a run
# scoped to taxa_groups=["vertebrates"] (one broad query) or ["animals"]
# still carries real density information for a "fish" taxid, just filed under
# a coarser key. The absolute density thresholds apply the same way at any
# level: they measure "how much does GBIF/palaeo know about this general kind
# of organism here," not a per-taxon-count expectation tied to group size.
_ECO_GROUP_FALLBACK_CHAIN: Dict[str, Tuple[str, ...]] = {
    "mammals":    ("mammals", "vertebrates", "animals"),
    "birds":      ("birds", "vertebrates", "animals"),
    "fish":       ("fish", "vertebrates", "animals"),
    "amphibians": ("amphibians", "vertebrates", "animals"),
    "reptiles":   ("reptiles", "vertebrates", "animals"),
    "insects":    ("insects", "animals"),
    "animals":    ("animals",),
    "plants":     ("plants",),
    "fungi":      ("fungi",),
}

# Below this, a group's GBIF/palaeo coverage in a run's region is too thin to
# trust an absence from regional_taxa as real evidence -- see
# _eco_coverage_sufficient()'s docstring. Thresholds are set well below
# real-world native-scale (tier-1) GBIF coverage for a well-sampled
# high-latitude region across mammals/birds/fish/insects/amphibians/reptiles:
# mammals and birds clear both bars comfortably, and insects clear both too
# (species count is inflated by natural insect diversity, but total
# occurrence count is comparable to mammals'), while amphibians/fish/reptiles
# fail both -- reflecting genuine high-latitude biological scarcity as much
# as a GBIF sampling gap. Both thresholds must clear for a group to count as
# sufficient (requiring BOTH catches two distinct failure shapes: a
# species-poor-but-deep fauna alone isn't enough, and neither is a
# species-rich-but-shallow one). Set with a deliberate safety margin below
# mammals'/birds' real coverage numbers -- these are exactly the groups this
# project's ground truth most often needs eco_support/eco_checked to resolve
# correctly, and must not tip into "insufficient" just because a different
# region/query returns a somewhat smaller number. The safe, conservative
# fallback when a group fails (treat as unchecked, not implausible) is
# correct either way.
_ECO_COVERAGE_MIN_SPECIES = 30.0
_ECO_COVERAGE_MIN_OCCURRENCES = 1500.0


def _taxon_eco_group(taxid: str, taxonomy: "Taxonomy") -> str:
    """Finer-than-kingdom ecological group for *taxid* (mammals/birds/fish/
    amphibians/insects/reptiles), falling back to the broad kingdom
    ("animals"/"plants"/"fungi"/...) when no finer group matches -- e.g.
    other invertebrates, which have no dedicated GBIF alias today.
    """
    ancestor_set = set(taxonomy.ancestors(taxid))
    for group, anchor in _ECO_GROUP_DETECT_ORDER:
        if anchor in ancestor_set:
            return group
    return _taxon_kingdom(taxid, taxonomy)


def _eco_coverage_sufficient(
    group: str,
    coverage_density: Optional[Dict[str, Dict[str, float]]],
) -> bool:
    """True iff *group* (or a coarser fallback already present in
    *coverage_density*) has dense-enough GBIF/palaeo coverage in this run's
    region to trust an absence from regional_taxa as real evidence rather
    than a sampling gap.

    *coverage_density* is generate_plausibility()'s per-taxa_group companion
    output (``plausibility.read_coverage_density()``), keyed by whichever
    ``taxa_groups`` that run actually queried -- NOT necessarily by
    ``_taxon_eco_group()``'s full vocabulary. A taxon whose own group (and
    every coarser fallback) was never queried at all (e.g. a run scoped to
    ``taxa_groups=["mammals","birds"]`` encountering a fish or insect taxid)
    has NO entry here at any level in its fallback chain -- deliberately
    treated as insufficient (False), not permissive: a group that was never
    even queried carries even less information than one queried-but-thin.

    When *coverage_density* is None/empty (no companion coverage-density
    data at all, e.g. a plausibility.tsv that predates this feature),
    callers must NOT reach this function at all and instead keep the
    kingdom-only ``eco_checked`` -- that backward-compatible dispatch lives
    in the ``eco_checked`` computation itself, not here.
    """
    if not coverage_density:
        return False
    for candidate in _ECO_GROUP_FALLBACK_CHAIN.get(group, (group,)):
        d = coverage_density.get(candidate)
        if d is not None:
            return (
                d.get("n_species", 0.0) >= _ECO_COVERAGE_MIN_SPECIES
                and d.get("total_occurrence_count", 0.0) >= _ECO_COVERAGE_MIN_OCCURRENCES
            )
    return False


def _eco_match_keys(taxid: str, taxonomy: "Taxonomy", base: "Set[str]") -> "Set[str]":
    """*base* (an already-built ancestors+self taxid/name set) plus, ONLY for
    species-rank taxa, that taxon's descendant names too.

    Descendant names matter because a species-rank call sitting one level
    above a confirmed-plausible subspecies would otherwise never match a
    plausibility.tsv entry that lists only the more specific descendant --
    e.g. roughly 95.7% of *Alnus alnobetula*'s reads are genuinely *subsp.
    maximowiczii*, which alone is in a plausibility.tsv, so the species-rank
    call would otherwise wrongly read as ecologically implausible.

    Scoped to species rank only (not genus/family/etc): ``taxonomy.
    descendants()`` is a full recursive walk, and a genus/family-rank taxon
    can have hundreds of descendant species -- needlessly expensive, and out
    of scope anyway, since only species/subspecies-rank calls are ever gated
    on eco_support to begin with.

    Deliberately NOT folded into the shared ``anc_and_self`` set at this
    function's call site in ``summarize_assignments`` -- that set is also
    used for ``pal_support``/``fos_support``, and extending descendant-name
    matching to those hasn't been validated; keeping this separate avoids
    silently changing their behavior alongside an eco_support-specific
    change."""
    if taxonomy.rank(taxid) != "species":
        return base
    return base | {taxonomy.name(d) for d in taxonomy.descendants(taxid)}


def _eco_support_from_regional(anc_and_self: "Set[str]", regional_taxa: Optional[Dict[str, Dict[str, str]]]) -> bool:
    """True iff at least one of *anc_and_self*'s keys matches a regional_taxa
    row that genuinely confirms presence (not a curator's deliberate
    "implausible_*"-category decoy/confusor flag, e.g. "implausible_decoy_
    congener"). io.read_regional_taxa() deliberately KEEPS implausible_*
    rows in its returned dict (RelicLCAClassifier._regional_prior() needs
    their low numeric weight for its own continuous per-hit downweight) --
    this function is where the boolean eco_support flag must instead inspect
    each matched row's own plausibility_category before treating it as
    confirmed presence."""
    if not regional_taxa:
        return False
    for k in anc_and_self & set(regional_taxa.keys()):
        category = (regional_taxa[k].get("plausibility_category") or regional_taxa[k].get("category") or "")
        if not category.strip().lower().startswith("implausible"):
            return True
    return False


@dataclass
class ReadAssignment:
    read_id: str
    sample_id: str
    assigned_taxid: str
    assigned_name: str
    assigned_rank: str
    posterior: float
    entropy: float
    status: str
    reason: str
    n_hits_raw: int
    n_hits_used: int
    best_hit_taxid: str
    best_hit_name: str
    best_bitscore: float
    best_pident: float
    best_qcov: Optional[float]
    read_len: Optional[int] = None
    read_sequence: str = ""
    best_subject_id: str = ""
    best_subject_name: str = ""
    best_aln_len: int = 0
    best_qstart: Optional[int] = None
    best_qend: Optional[int] = None
    best_sstart: Optional[int] = None
    best_send: Optional[int] = None
    best_slen: Optional[int] = None
    best_evalue: float = 0.0
    second_path_taxid: str = ""
    second_path_name: str = ""
    second_path_posterior: float = 0.0
    lca_taxid: str = ""
    lca_name: str = ""
    alignment_evidence_json: str = "[]"
    # aDNA damage metrics (computed from qseq/sseq when available)
    damage_ct_5p: float = 0.0   # C→T rate at 5' terminus
    damage_ga_3p: float = 0.0   # G→A rate at 3' terminus
    damage_score: float = 0.0   # combined damage score (mean of above)
    damage_computable: bool = False  # True when qseq/sseq was present — needed for unbiased mean
    # Number of terminal reference-C/reference-G observations damage_ct_5p/damage_ga_3p were each
    # computed from (see _terminal_evidence_counts). Used only to gate max_damage_score reporting
    # against small-denominator noise -- NOT consumed by any classification/tier decision.
    damage_ct_denom: int = 0
    damage_ga_denom: int = 0
    # EM refinement flag
    em_refined: int = 0         # 1 if this assignment was updated by EM pass
    # Experimental Bayesian fields (populated by BayesianRelicLCAClassifier only)
    damage_log_lr: float = 0.0  # log LR: P(damage|ancient_taxon) / P(damage|modern)
    # Weighted mean uniqueness of hits that determined this assignment (1.0 = fully unique).
    # Near 0 → reads align only to conserved loci shared by many taxa (FP risk).
    # Only populated when a uniqueness index is loaded (else stays 1.0).
    mean_hit_uniqueness: float = 1.0
    # True when the best-scoring hit for this read is a known barcode locus (rbcL, matK, etc.).
    is_barcode_dominant: bool = False
    # Barcode locus type of the best-scoring hit (e.g. "rbcL"), or "" if not a barcode locus.
    # May also be a real gene name resolved from a whole-genome reference's named
    # gene-locus interval (e.g. "cytb") rather than only a standalone barcode-locus
    # accession -- see GeneLocusIndex.locus_for_hit() in io.py.
    locus_type: str = ""
    # The best-scoring hit's barcode_weight (Hit.barcode_weight -- the same downweight factor
    # actually used in scoring, AFTER any multi-locus-corroboration relaxation), carried through
    # purely for reporting (supplementary_report.py's per-taxon "supporting loci" breakdown).
    # Reporting-only: nothing reads this field for scoring, so its addition cannot perturb any
    # existing classification behavior.
    best_barcode_weight: float = 1.0
    # Exact reason the best raw hit failed _hit_passes() (see _hit_reject_reason()),
    # populated only on the no-candidate-hits path -- "" for every read that reached
    # the tree walk. Single source of truth with the actual filter logic, unlike
    # read_fate._hit_filter_reason()'s post-hoc approximation (which cannot see
    # evalue or the taxonomy.exists() check and infers only from the best hit).
    hit_filter_reason: str = ""
    # Compact "reason:count|reason:count" breakdown across ALL raw hits for this
    # read (not just the best one), e.g. "min_bitscore:12|min_pident:3".
    hit_filter_breakdown: str = ""


@dataclass
class TaxonSummary:
    taxid: str
    name: str
    rank: str
    sample_id: str
    direct_hard_reads: int = 0
    direct_weighted_reads: float = 0.0
    cumulative_hard_reads: int = 0
    cumulative_weighted_reads: float = 0.0
    mean_posterior: float = 0.0
    conflicted_reads: int = 0
    negative_weighted_reads: float = 0.0
    blank_fraction: float = 0.0
    evidence_reads: int = 0
    unique_references: int = 0
    best_reference_breadth: float = 0.0
    mean_reference_breadth: float = 0.0
    best_reference_span: int = 0   # max(send)-min(sstart) on the most-covered reference; 0 when no coords
    max_stack_depth: int = 0
    top_locus_fraction: float = 0.0
    # stack_concentration: peak stack depth divided by total evidence reads.
    # Values near 1 → nearly all reads pile on one locus (suspicious).
    # Values near 0 → reads are spread across the reference (credible).
    # Robust to multi-reference scenarios; works even when slen is absent.
    stack_concentration: float = 0.0
    # Stack-quality metrics (reference-length-aware)
    # coverage_gini: Gini coefficient of 50 bp-bin depth profile across all references.
    # 0 = reads perfectly spread; ~1 = all reads at one locus (FP fingerprint).
    # Includes zero bins for uncovered regions when reference length is known.
    coverage_gini: float = 0.0
    # stack_excess_score (SES): how many times more concentrated is the peak read density
    # than expected under uniform coverage across the full reference length?
    # SES = max_50bp_bin * total_ref_length / (evidence_reads * 50)
    # SES ≈ 1 → uniform; SES >> 1 → stacking.
    stack_excess_score: float = 0.0
    # n_covered_windows: count of distinct (accession, 50bp-bin) pairs with ≥1 read.
    # Directly measures "multiple distinct genomic regions". Stacking FPs concentrate all
    # reads in 1-2 windows on one accession; genuine TPs spread across 10-1000s of windows.
    n_covered_windows: int = 0
    # mean_windows_per_ref: n_covered_windows / unique_references. Normalises by accession
    # count so multi-accession taxa are not penalised for adding new references.
    mean_windows_per_ref: float = 0.0
    # max_per_ref_ses: maximum per-accession SES across all reference accessions.
    # Global SES can be diluted when a stacked accession is outnumbered by clean ones.
    # Per-ref SES = (max_50bp_bin_for_ref * slen) / (ref_n_reads * 50).
    max_per_ref_ses: float = 0.0
    # Total length (bp) of all reference sequences for this taxon (sum of accession slens).
    effective_ref_length: int = 0
    # Composite authenticity score (0-1, higher = more likely genuine TP).
    composite_authenticity: float = 0.0
    # aDNA damage summary
    mean_damage_score: float = 0.0
    max_damage_score: float = 0.0
    # Terminus-specific deamination rates (5-position average from read termini).
    # terminus_ct_5p: mean C→T frequency across the first 5 positions of the 5′ end.
    # terminus_ga_3p: mean G→A frequency across the last 5 positions of the 3′ end.
    # These are the mapDamage-style aDNA authenticity signal. For genuine aDNA:
    # terminus_ct_5p ≈ 0.05–0.25 (5–25%); mean_damage_score ≈ 0.01–0.05 (diluted).
    # Only populated when qseq/sseq was present in the BLAST output.
    terminus_ct_5p: float = 0.0
    terminus_ga_3p: float = 0.0
    # Mean percent identity (best_pident, 0-100) across every read that reaches
    # this node -- same cumulative (ancestor-rollup) scope as mean_damage_score/
    # terminus_ct_5p/mean_posterior above, not direct-only: a genus/family node
    # legitimately summarises "reads that landed somewhere in this subtree",
    # unlike count-based fields (direct_hard_reads) where rollup would double-
    # count a passthrough node's own evidence.
    mean_pident: float = 0.0
    # Mean query coverage (best_qcov, 0-1) across every read reaching this node --
    # same cumulative scope as mean_pident above. Used to discount the Identity
    # spoke: a short, high-identity partial alignment is weaker evidence than a
    # full-length one at the same identity.
    mean_qcov: float = 0.0
    # Mean per-read Shannon entropy (bits, ReadAssignment.entropy) across every
    # read reaching this node -- low entropy = the read's evidence was
    # concentrated on this clade with little competing support elsewhere; high
    # entropy = many taxa were nearly as plausible. Feeds the Robustness spoke.
    mean_entropy: float = 0.0
    # Peak (not averaged) terminal deamination rate across every read reaching
    # this node -- max(damage_ct_5p)/max(damage_ga_3p), NOT the 5-position mean
    # terminus_ct_5p/terminus_ga_3p above. A single well-preserved read showing
    # strong terminal damage is real positive evidence even when most reads are
    # less damaged; averaging in less-damaged reads dilutes that signal.
    max_terminus_ct_5p: float = 0.0
    max_terminus_ga_3p: float = 0.0
    flags: str = ""
    # Normalized abundance (Item 17)
    reads_per_million: float = 0.0     # RPM (hard reads / total input reads × 1e6)
    weighted_per_million: float = 0.0  # weighted reads / total input reads × 1e6
    relative_abundance: float = 0.0   # cumulative_weighted / total_assigned_weighted
    # Multi-proxy authenticity support (Item 3)
    eco_support: bool = False   # taxon in regional reference DB
    pal_support: bool = False   # matches palynology table
    fos_support: bool = False   # matches fossil occurrence table
    fos_evidence_text: str = ""  # semicolon-joined evidence strings from fossil records
    n_support_lines: int = 0    # total independent lines of positive evidence
    authenticity_tier: int = 0  # 1 (strongest) … 5 (present only); 0 = rejected/flagged
    authenticity_badge: str = ""  # ★ ● ◆ ▲ ○ ✕ or ""  (T1–T5, T0)
    authenticity_tier_pch: int = 0  # R/ggplot2 pch value: T0→4, T1→8, T2→16, T3→18, T4→17, T5→1
    # Evidence quality tier: HIGH / MEDIUM / LOW (computed in summarize_assignments).
    # HIGH: reads>=10, stk<0.05, n_covered_windows>=5 (or no alignment data), no warning flags.
    # MEDIUM: reads>=3, stk<0.15, n_covered_windows>=2 (or no alignment data).
    # LOW: everything else that survived hard filters.
    confidence_tier: str = ""
    # Stack-exclusion robustness metrics (populated when stack_exclusion_enabled=True).
    # non_stack_reads: reads with ≥1 alignment interval bin outside the identified stack zone.
    # stack_excluded_breadth: best reference breadth after removing stacked 50bp bins.
    # best_ref_length: length (bp) of best reference accession; 0 when slen unavailable.
    # stacking_status: "" = not assessed; "stacking_present_but_supported" = stacking
    #   detected but assignment holds without stacked reads; "stacking_fp" = collapsed
    #   (row removed from output); "short_reference_unassessable" = ref < min length.
    non_stack_reads: int = 0
    stack_excluded_breadth: float = 0.0
    best_ref_length: int = 0
    stacking_status: str = ""
    # Fraction of direct reads flagged conflicted_cross_clade (hits span multiple orders/classes).
    # Near 0 → reads cleanly resolve within one clade (genuine TP signature).
    # Near 1 → reads predominantly hit multiple distantly related clades (cross-species FP risk).
    # Note: high-level LCA nodes (family/order) will have elevated fractions by definition;
    # interpret cautiously at ranks above genus.
    direct_conflicted_fraction: float = 0.0
    # Fraction of direct reads whose dominant hit is a known barcode locus (rbcL, matK, 16S rRNA, etc.).
    # Near 0 → reads align to diverse genomic regions (genuine TP signature).
    # Near 1 → reads almost exclusively hit conserved barcode markers (cross-family FP risk).
    barcode_fraction: float = 0.0
    # Per-taxon "supporting loci" breakdown, JSON-encoded: {label: {"reads": N, "mean_weight": W}},
    # scoped to direct reads (same convention as barcode_fraction/direct_conflicted_fraction above).
    # ``label`` is the real gene name when known (e.g. "cytb", "16S_rRNA", "rbcL"), or
    # "genomic" for hits with no locus classification at all.
    # ``mean_weight`` is the mean best_barcode_weight (post-relaxation) of direct reads in that
    # bucket -- purely descriptive; nothing in scoring reads this field back.
    locus_breakdown_json: str = "{}"
    # Weighted mean uniqueness of hits classified to this taxon (posterior-weighted across reads).
    # Near 0 → assignments dominated by conserved-locus hits (FP risk, likely plant cp gene FP).
    # Near 1 → reads aligning to unique genomic regions (genuine TP signature).
    # Only populated when a uniqueness index is loaded (else stays 1.0).
    mean_hit_uniqueness: float = 1.0
    # Experimental Bayesian fields (populated by BayesianRelicLCAClassifier only)
    proportion_posterior_mean: float = 0.0  # Dirichlet posterior mean proportion
    proportion_ci_low: float = 0.0          # 95% credible interval lower bound
    proportion_ci_high: float = 0.0         # 95% credible interval upper bound
    estimated_damage_rate: float = 0.0      # estimated C→T rate for this taxon
    # Child distribution: probabilistic soft-call for LCA-collapsed nodes.
    # Populated when at least one direct taxonomy child appears in this sample's output.
    # top_child_taxid/name: the single highest-weight direct child.
    # top_child_fraction: that child's cumulative_weighted_reads / parent's cumulative_weighted_reads.
    # child_distribution: JSON dict of top-5 {taxid: fraction} sorted by descending weight.
    top_child_taxid: str = ""
    top_child_name: str = ""
    top_child_fraction: float = 0.0
    child_distribution: str = ""
    # windows_capped: set when direct reads were promoted to a safer ancestor by the
    # windows_rank_promote_threshold soft filter. The row remains in the output tree
    # but direct_hard_reads and direct_weighted_reads are zeroed; cumulative counts
    # from the initial propagation pass are unaffected and still appear at ancestors.
    windows_capped: bool = False
    # Fragment-length summary (reviewer pushback on very short reads, e.g. 24 bp).
    # Computed purely from per-read read_len values already stored on directly-assigned
    # reads (same "direct" scope as barcode_fraction/direct_conflicted_fraction above) —
    # reporting only, never fed back into scoring.
    median_frag_len: float = 0.0
    min_frag_len: int = 0
    max_frag_len: int = 0
    frac_reads_24_30bp: float = 0.0
    # short_fragment_only: taxon's direct reads are (almost) entirely in the shortest,
    # least-resolvable length band. Threshold is >=90% rather than literally 100% so one
    # stray longer read doesn't flip the flag off — same all-but-unanimous convention as
    # this file's other quality thresholds (e.g. confidence_tier's HIGH/MEDIUM cuts).
    short_fragment_only: bool = False
    # length_cutoff_survival: JSON dict {"<cutoff_bp>": reads_surviving} for a fixed set of
    # post-hoc minimum-length cutoffs, precomputed from the same read_len values so the GUI
    # can plot a cutoff-survival curve without re-touching alignment data. Same
    # JSON-in-a-flat-column convention as child_distribution above.
    length_cutoff_survival: str = "{}"
    # Organelle coverage-deficit metric (see organelle_locus.py) -- REPORTING
    # ONLY, not folded into composite_authenticity or any live weighting yet.
    # Computed only
    # when an OrganelleRefIndex is supplied to summarize_assignments(); all 3
    # fields default to their "no organelle evidence / no index available"
    # no-op values otherwise, so this is always safe to leave unpopulated.
    #
    # organelle_read_fraction: fraction of this taxon's direct evidence reads
    # whose best hit landed on an organelle-tier (mito/plastid) reference at
    # all (0 when the taxon has no organelle-reference support, in which case
    # the other two fields are not meaningful).
    organelle_read_fraction: float = 0.0
    # organelle_coverage_ratio: observed vs. expected occupied-50bp-bin ratio
    # (organelle_locus.compute_organelle_coverage_stats) -- how this taxon's
    # organelle-reference coverage compares to what a UNIFORM RANDOM sample of
    # its own read count would produce. Near 1.0 = consistent with a genuine
    # (if shallow) sample of the whole molecule; well below 1.0 = coverage is
    # concentrated onto far fewer distinct positions than chance predicts (the
    # Dasycercus cristicauda signature: high read count, but reads piled onto
    # only a couple of narrow conserved motifs on one thin mitogenome
    # reference, not spread across it the way a true positive's reads are).
    # 1.0 when the taxon has no organelle-reference support at all.
    organelle_coverage_ratio: float = 1.0
    # organelle_locus_weight: candidate (NOT applied) trust weight in [floor, 1]
    # from organelle_locus.organelle_locus_weight() -- 1.0 means "no organelle
    # evidence, no adjustment"; low values flag the coverage-deficit signature above.
    # WARNING: this raw-ratio weight correlates with read depth more than
    # TP/FP status -- see organelle_gap_weight/organelle_gap_flag below for
    # the redesign that addresses this. Kept for diagnostic comparison only.
    organelle_locus_weight: float = 1.0
    # organelle_min_accession_ratio: the WORST per-accession ratio across this
    # taxon's organelle references (vs. organelle_coverage_ratio's read-count-
    # weighted average, which can hide one patchy accession behind a dominant
    # well-covered one). Diagnostic only.
    organelle_min_accession_ratio: float = 1.0
    # organelle_gap_weight / organelle_gap_flag: the multi-signal-gated
    # redesign (organelle_locus.organelle_gap_weight) -- requires rank
    # (species/subspecies only), thin reference support, low barcode
    # recognition, AND low coverage_ratio to ALL agree before applying any
    # downweight, addressing organelle_locus_weight's depth confound.
    # Catches known real FPs with zero false suppression of genuine calls
    # against real ground-truth read categorizations. STILL REPORTING ONLY
    # -- not folded into composite_authenticity or any live filter.
    organelle_gap_weight: float = 1.0
    organelle_gap_flag: bool = False
    # eco_implausibility_weight / eco_implausibility_flag: a direct
    # ecological-implausibility downweight, independent of reference
    # thinness/coverage entirely (organelle_locus.eco_implausibility_weight).
    # Motivating case: Bos gaurus absorbing Bison priscus reads (real
    # hybridization/introgression history -- no reference-count or coverage
    # signal can separate them; organelle_gap_weight above never even fires
    # for this pair since Bos gaurus's best-hit references are mostly
    # partial-genome deposits, Tier 5 not Tier 1). Kingdom-gated (only fires
    # for kingdoms plausibility.py actually checks -- see
    # ECO_SUPPORT_CHECKED_KINGDOMS) so it can't fire for a taxon whose
    # eco_support is False purely from lack of data coverage.
    eco_implausibility_weight: float = 1.0
    eco_implausibility_flag: bool = False


def clamp(x: float, lo: float = 0.0, hi: float = 1.0) -> float:
    return max(lo, min(hi, x))


def entropy(probs: Iterable[float]) -> float:
    vals = [p for p in probs if p > 0]
    return -sum(p * math.log(p, 2) for p in vals)


def _format_hit_filter_breakdown(counts: Counter) -> str:
    """Render a reject-reason Counter as "reason:count|reason:count", most
    common first (ties broken alphabetically for determinism). Naturally
    bounded -- _hit_reject_reason()'s vocabulary is 8 fixed strings, so this
    is at most 8 short entries regardless of how many raw hits a read has."""
    return "|".join(f"{reason}:{n}" for reason, n in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0])))


def _safe_float(x: object, default: float = 0.0) -> float:
    try:
        if x is None or x == "":
            return default
        return float(x)
    except Exception:
        return default


def _safe_int(x: object, default: int = 0) -> int:
    try:
        if x is None or x == "":
            return default
        return int(float(x))
    except Exception:
        return default


def _locus_report_label(locus_type: str) -> str:
    """Map a raw ``ReadAssignment.locus_type``/``Hit.locus_type`` string to the
    display label used by the supplementary report's "supporting loci"
    breakdown (see ``TaxonSummary.locus_breakdown_json``).

    - ``""`` (no locus classification at all) -> "genomic"
    - ``"cons:ACCESSION:run_id"`` -> "unnamed conserved region": legacy label
      for a since-reverted anonymous-conserved-run id. No current code path
      produces this locus_type anymore, but the branch is kept (harmlessly
      dead) in case an old on-disk index/report still carries one.
    - anything else (a real locus name, whether from BarcodeIndex's
      whole-accession classification or GeneLocusIndex's alignment-based
      naming, e.g. "cytb", "16S_rRNA", "rbcL") -> returned unchanged
    """
    if not locus_type:
        return "genomic"
    if locus_type.startswith("cons:"):
        return "unnamed conserved region"
    return locus_type


def compute_damage_pattern(
    alignments: List[Tuple[str, str]],
    n_pos: int = 15,
) -> Dict[str, List[float]]:
    """Compute per-position C→T (5') and G→A (3') rates across many reads.

    Used for mapDamage-style visualisation.  Returns a dict:
        {
          "ct_5p": [rate_pos1, rate_pos2, ..., rate_posN],   # C→T at 5' terminus
          "ga_3p": [rate_pos1, rate_pos2, ..., rate_posN],   # G→A at 3' terminus
          "n_reads": int,                                    # reads contributing
        }

    Each element at index i gives the misincorporation frequency at position i+1
    from the respective terminus.  Positions with no reference C (5') or G (3') in
    any read have rate 0.0.

    Parameters
    ----------
    alignments : list of (qseq, sseq) pairs (BLAST alignment strings, no gaps handled)
    n_pos      : number of positions from each terminus to report (default 15)
    """
    ct_counts  = [0] * n_pos   # C→T observations at each 5' position
    ct_denoms  = [0] * n_pos   # C observations at each 5' position
    ga_counts  = [0] * n_pos   # G→A observations at each 3' position
    ga_denoms  = [0] * n_pos   # G observations at each 3' position
    n_reads    = 0

    for qseq, sseq in alignments:
        if not qseq or not sseq or len(qseq) != len(sseq):
            continue
        q = qseq.upper()
        s = sseq.upper()
        pairs = [(qi, si) for qi, si in zip(q, s) if qi != '-' and si != '-']
        if not pairs:
            continue
        n_reads += 1
        # 5' C→T
        for pos_idx, (qi, si) in enumerate(pairs[:n_pos]):
            if si == 'C':
                ct_denoms[pos_idx] += 1
                if qi == 'T':
                    ct_counts[pos_idx] += 1
        # 3' G→A (count from the 3' end inward)
        for pos_idx, (qi, si) in enumerate(reversed(pairs[-n_pos:])):
            if si == 'G':
                ga_denoms[pos_idx] += 1
                if qi == 'A':
                    ga_counts[pos_idx] += 1

    ct_rates = [c / d if d > 0 else 0.0 for c, d in zip(ct_counts, ct_denoms)]
    ga_rates = [c / d if d > 0 else 0.0 for c, d in zip(ga_counts, ga_denoms)]
    return {"ct_5p": ct_rates, "ga_3p": ga_rates, "n_reads": n_reads}


# Minimum terminal reference-C (or reference-G) observations EACH terminus needs,
# independently, before a read's damage_score is trusted to update a taxon's
# reported max_damage_score. See its use in the summary-aggregation loop.
_MIN_DAMAGE_PEAK_EVIDENCE = 3


def compute_read_damage(
    qseq: str,
    sseq: str,
    strand: str = "plus",
    n_term: int = 5,
) -> Tuple[float, float, float]:
    """Compute classic aDNA deamination damage from BLAST qseq/sseq alignment strings.

    Returns (ct_5prime_rate, ga_3prime_rate, combined_score).

    Ancient DNA shows characteristic deamination at read termini:
    - 5' end: cytosine deamination → C→T substitutions (reference C, query T)
    - 3' end: G→A on the minus strand appears as G→A in plus-strand hits

    Gaps ('-') in qseq or sseq are skipped. Both strings must be equal length
    (as output by BLAST -outfmt 6 with qseq/sseq fields).

    Parameters
    ----------
    qseq:   Query sequence string from BLAST output
    sseq:   Subject (reference) sequence string from BLAST output
    strand: 'plus' or 'minus' — BLAST already reverse-complements minus-strand
            query sequences, so the 5'/3' orientation is preserved in both cases
    n_term: Number of terminal positions to examine (default 5)
    """
    if not qseq or not sseq or len(qseq) != len(sseq):
        return 0.0, 0.0, 0.0

    q = qseq.upper()
    s = sseq.upper()

    # Build list of aligned (query, subject) base pairs, skipping gaps
    pairs = [(qi, si) for qi, si in zip(q, s) if qi != '-' and si != '-']
    if not pairs:
        return 0.0, 0.0, 0.0

    # 5' end: reference C → query T
    five_pairs = pairs[:n_term]
    ct_denom = sum(1 for _q, _s in five_pairs if _s == 'C')
    ct_count = sum(1 for _q, _s in five_pairs if _s == 'C' and _q == 'T')
    ct_rate = ct_count / ct_denom if ct_denom > 0 else 0.0

    # 3' end: reference G → query A
    three_pairs = pairs[-n_term:]
    ga_denom = sum(1 for _q, _s in three_pairs if _s == 'G')
    ga_count = sum(1 for _q, _s in three_pairs if _s == 'G' and _q == 'A')
    ga_rate = ga_count / ga_denom if ga_denom > 0 else 0.0

    combined = (ct_rate + ga_rate) / 2.0
    return ct_rate, ga_rate, combined


def _terminal_evidence_counts(qseq: str, sseq: str, n_term: int = 5) -> Tuple[int, int]:
    """Count terminal reference-C/reference-G observations behind compute_read_damage's rates.

    Mirrors compute_read_damage's own pairing/windowing exactly, so the counts
    describe the same positions its ct_rate/ga_rate were computed from. A rate
    computed from a denom of 1 (e.g. 1/1 = 100%) is not a trustworthy percentage
    -- see its use in the taxon-summary max_damage_score aggregation.
    """
    if not qseq or not sseq or len(qseq) != len(sseq):
        return 0, 0
    q = qseq.upper()
    s = sseq.upper()
    pairs = [(qi, si) for qi, si in zip(q, s) if qi != '-' and si != '-']
    if not pairs:
        return 0, 0
    ct_denom = sum(1 for _q, _s in pairs[:n_term] if _s == 'C')
    ga_denom = sum(1 for _q, _s in pairs[-n_term:] if _s == 'G')
    return ct_denom, ga_denom


def _best_hit_damage(hits: List[Hit], n_term: int = 5) -> Tuple[float, float, float, bool, int, int]:
    """Compute damage from the best hit that has qseq/sseq available.

    Returns (ct_5p, ga_3p, combined, computable, ct_denom, ga_denom) where
    computable=True means qseq was present and the rates are trustworthy
    (even if all zero), and ct_denom/ga_denom are the number of terminal
    reference-C/reference-G observations each rate was computed from.
    """
    for h in hits:
        if h.qseq and h.sseq:
            ct, ga, dmg = compute_read_damage(h.qseq, h.sseq, strand=h.sstrand or "plus", n_term=n_term)
            ct_denom, ga_denom = _terminal_evidence_counts(h.qseq, h.sseq, n_term=n_term)
            return ct, ga, dmg, True, ct_denom, ga_denom
    return 0.0, 0.0, 0.0, False, 0, 0


def _normalize_sequence_pool(sequences: Optional[Dict[str, Any]]) -> Dict[str, List[str]]:
    """Normalize a caller-supplied ``sequences`` mapping into ``{read_id: [seq, ...]}``.

    Accepts either the legacy ``{read_id: seq}`` shape (each value wrapped
    into a single-element list, preserving old callers' exact behavior for
    non-colliding IDs) or the collision-safe ``{read_id: [seq, ...]}`` shape
    produced by :func:`fillet.io.read_fasta_records_multi` (multiple ART/
    gargammel-simulated physical reads can legitimately share one
    coordinate-derived read_id -- see that function's docstring). Returns a
    fresh dict of fresh lists so popping from it never mutates the caller's
    original mapping.
    """
    if not sequences:
        return {}
    return {k: (list(v) if isinstance(v, list) else [v]) for k, v in sequences.items()}


def _pop_next_sequence(pool: Dict[str, List[str]], read_id: str) -> str:
    """Pop and return the next queued sequence for *read_id*, or "" if none remain.

    Consuming in FIFO order gives each of several colliding-ID physical reads
    its own distinct sequence (matching MAF/group encounter order) instead of
    every one silently sharing whichever sequence a plain ``{read_id: seq}``
    dict happened to retain.
    """
    lst = pool.get(read_id)
    if not lst:
        return ""
    return lst.pop(0)


def describe_absolute_quality_bands() -> Dict[str, Any]:
    """Single source of truth for the graduated absolute-quality-band constants,
    for display purposes (TUI settings summary, docs) — importers should call
    this rather than reaching into RelicLCAClassifier's leading-underscore class
    attributes directly, so the printed values can never drift out of sync with
    the real calibration used at classification time (see the constants'
    definitions just inside the class below for the full calibration rationale).
    """
    return {
        "identity_bands": list(RelicLCAClassifier._IDENTITY_QUALITY_BANDS),
        "coverage_bands": list(RelicLCAClassifier._COVERAGE_QUALITY_BANDS),
        "bitscore_floor": RelicLCAClassifier._BITSCORE_QUALITY_FLOOR,
        "bitscore_floor_factor": RelicLCAClassifier._BITSCORE_QUALITY_FLOOR_FACTOR,
    }


class RelicLCAClassifier:
    """Probabilistic/weighted LCA resolver for ancient metagenomic reads.

    RELIC-LCA (Read Evidence-weighted Likelihoods for Inferred Classification).
    Fillet does not try to make a brittle best-hit choice. It scores each candidate
    hit, aggregates evidence up the taxonomy, and walks down the tree only while
    one child clade remains stable enough to justify going deeper.

    v0.6 additions:
    - aDNA damage detection from qseq/sseq alignment strings
    - Sample-level EM refinement via classify_groups_with_em()
    """

    def __init__(
        self,
        taxonomy: Taxonomy,
        config: Dict,
        regional_taxa: Optional[Dict[str, Dict[str, str]]] = None,
        reference_metadata: Optional[Dict[str, Dict[str, str]]] = None,
        uniqueness_index=None,
        barcode_index=None,
        gene_locus_index=None,
    ):
        self.taxonomy = taxonomy
        self.cfg = config
        self.regional_taxa = regional_taxa or {}
        self.reference_metadata = reference_metadata or {}
        self._uniqueness_index = uniqueness_index
        self._barcode_index = barcode_index
        # Gene-locus index (per-hit locus identity for whole-genome references,
        # resolved via sequence-homology alignment against barcode-classified
        # exemplars -- see GeneLocusIndex in io.py). None when no
        # ``<prefix>.gene_loci.tsv`` sidecar was discovered/passed in.
        self._gene_locus_index = gene_locus_index
        self._cache_config()

    def _cache_config(self) -> None:
        """Cache config scalars as instance attrs to avoid repeated dict lookups in hot loops."""
        f = self.cfg.get("hit_filters", {})
        self._min_bitscore   = float(f.get("min_bitscore", 0))
        self._max_evalue     = float(f.get("max_evalue", 1e99))
        self._min_aln_len    = int(f.get("min_aln_len", 0))
        self._min_pident     = float(f.get("min_pident", 0))
        self._min_read_len   = int(f.get("min_read_len", 0) or 0)
        self._max_read_len   = int(f.get("max_read_len", 0) or 0)
        self._top_bitscore_frac    = float(f.get("top_bitscore_fraction", 0.80))
        self._max_hits_per_read    = int(f.get("max_hits_per_read", 5000))
        # Default 1: keep only the best hit per reference taxon before LCA scoring.
        # Multiple hits from the same taxon (e.g. 14 human loci for one conserved read)
        # are not independent evidence — summing them creates NT-abundance bias.
        self._max_hits_per_taxon   = int(f.get("max_hits_per_taxon", 1))
        self._min_qcov             = float(f.get("min_qcov", 0.0))
        w = self.cfg.get("weights", {})
        self._w_bitscore   = float(w.get("bitscore", 1.0))
        self._w_qcov       = float(w.get("query_coverage", 0.85))
        self._w_identity   = float(w.get("identity", 0.65))
        self._w_aln_len    = float(w.get("alignment_length", 0.30))
        self._w_read_len   = float(w.get("read_length", 0.20))
        self._w_regional   = float(w.get("regional_prior", 0.0))
        self._w_database   = float(w.get("database_weight", 0.0))
        self._w_em         = float(w.get("em_support", 0.30))
        self._w_coherence  = float(w.get("taxonomic_coherence", 0.60))
        self._w_isolated   = float(w.get("isolated_hit_penalty", 0.45))
        self._cross_clade_penalty = float(w.get("cross_clade_hit_penalty", 0.25))
        # rank level above which a hit's LCA with the plurality-winner is considered cross-clade.
        # With graduated penalties enabled this becomes the lowest level that receives any penalty.
        # Default 16 = order: cross-order and above get graduated suppression.
        self._cross_clade_rank_threshold = int(w.get("cross_clade_rank_threshold", 16))
        # Graduated cross-clade penalty: severity scales with phylogenetic distance.
        # True (default): use the factor table below instead of a single flat factor.
        # False: fall back to the original binary threshold + flat factor.
        self._cross_clade_graduated = bool(w.get("cross_clade_graduated", True))
        # Graduated absolute identity/coverage/bitscore quality factor (see
        # _absolute_quality_factor). Default True; disable via
        # weights.absolute_quality_enabled=false.
        self._absolute_quality_enabled = bool(w.get("absolute_quality_enabled", True))
        # Cap hits at the genus level: at most this many hits from any single genus (i.e.,
        # all species-level hits under the same genus share a single slot).  This prevents
        # NT over-representation of a genus (e.g. 14 Epinephelus species) from swamping
        # a correctly-matching taxon with fewer NT sequences.  0 = disabled.
        self._max_hits_per_genus = int(f.get("max_hits_per_genus", 1))
        # Soft genus cap: when True, hits that score within top_bitscore_frac% of the best
        # hit in the same genus bypass the hard per-genus cap.  This lets near-identical
        # sister species (e.g. B. amyloliquefaciens vs B. velezensis) both enter LCA scoring
        # so the read resolves to their common genus rather than arbitrarily picking one.
        # For reads at species-discriminating loci the sister falls below the tbf threshold
        # and is excluded normally — correct species assignment is preserved.
        self._genus_soft_cap_tbf = bool(f.get("genus_soft_cap_tbf", True))
        # Cap hits at the family level: at most this many (post-genus-collapse) hits
        # from any single family. The genus cap above stops one over-represented genus
        # from swamping a correct call, but does nothing when MANY DIFFERENT genera in
        # the same family each contribute their own (already genus-collapsed) hit --
        # e.g. a monotypic genus like Calluna (Ericaceae) sitting next to Rhodoreae,
        # a tribe spanning ~570 distinct genera in the reference DB, none individually
        # over-represented but collectively outweighing Calluna's single-genus signal
        # at the shared family ancestor (WEurope investigation, 2026-08-31). Unlike the
        # sibling caps above, this is a NEW, unvalidated mechanism -- defaults to 0
        # (disabled) so existing behavior is unchanged unless explicitly requested.
        self._max_hits_per_family = int(f.get("max_hits_per_family", 0))
        # Soft family cap: same rationale as genus_soft_cap_tbf, one rank up -- hits
        # that score within top_bitscore_frac% of the best hit in the same family
        # bypass the hard per-family cap, so genuinely tied sister genera/tribes still
        # reach LCA scoring and resolve to their common family rather than one being
        # arbitrarily dropped.
        self._family_soft_cap_tbf = bool(f.get("family_soft_cap_tbf", True))
        # Separate, stricter tie-break threshold for the family cap specifically, instead
        # of reusing top_bitscore_fraction (the same 0.80 threshold used for basic hit
        # admission and the genus cap). Rationale (WEurope Calluna investigation,
        # 2026-09-01): a threshold loose enough for basic hit admission is too loose to
        # distinguish "genuinely tied sister genera" from "noise from one lab's
        # single-species phylogenetic accession dump" -- e.g. ~40 Rhododendron species
        # from one matK sequencing project scored 86% of Calluna vulgaris's own correct
        # hit (199 vs 231): comfortably inside 0.80, but not a meaningful tie. Only
        # consulted when max_hits_per_family > 0 and family_soft_cap_tbf is True; default
        # 0.95 is deliberately tighter than the 0.80 used elsewhere since this is a
        # brand-new, unvalidated knob -- max_hits_per_family itself still defaults to 0
        # (disabled), so this has no effect on any existing config regardless of its own
        # default value.
        self._family_soft_cap_tbf_fraction = float(f.get("family_soft_cap_tbf_fraction", 0.95))
        # Kingdom scope for the family cap (WEurope investigation, 2026-09-01 follow-up):
        # even with the stricter family_soft_cap_tbf_fraction above, the cap still
        # regressed Megaloceros giganteus (+528 FP reads, WEurope) -- traced to a
        # DIFFERENT mechanism than the Calluna case it was built for. Calluna's problem
        # was ~40 REDUNDANT same-species-project accessions all saying "not Calluna";
        # capping to 1 loses nothing. Megaloceros's problem is a SMALL number (~14
        # distinct destinations) of genuinely-informative sister subfamilies/genera
        # within Cervidae, each carrying real partial evidence the LCA consensus needs
        # to correctly resolve the read's true position (or safely retreat to a shared
        # ancestor) -- capping to 1 discards that evidence and can flip a correct
        # conservative call (e.g. "Cervinae", Megaloceros's true subfamily) to a wrong
        # sibling (e.g. "Muntiacinae") or worse. A single score-ratio threshold can't
        # distinguish these two cases; scoping BY KINGDOM can, since only the plant case
        # has been validated. Only families whose _taxon_kingdom() is in this set are
        # capped; every other family's hits bypass the cap entirely, regardless of count
        # or score. Default ("plants",) reflects what's actually been validated -- not
        # "all kingdoms" -- so enabling max_hits_per_family without further configuration
        # cannot silently regress animal (or any other kingdom's) calls.
        _family_cap_kingdoms_raw = f.get("family_cap_kingdoms", ["plants"])
        self._family_cap_kingdoms = frozenset(_family_cap_kingdoms_raw)
        # Family-level lineage-support diversity dampening (item 22 exploration, 2026-09-15).
        # Distinct from max_hits_per_family above: that mechanism DROPS candidate hits outright
        # once a family's hit count exceeds the cap -- exactly the mechanism that regressed
        # Megaloceros giganteus (+1,195% FP) when tried on animals, because dropping a real
        # hit can discard genuine supporting evidence and flip a correct conservative call to a
        # wrong sibling (see the comment above). This mechanism never drops anything -- it only
        # DAMPENS how much a family-level (or higher) ancestor's summed lineage_support benefits
        # from having MANY DISTINCT GENERA each contribute their own (already genus-capped) hit,
        # vs. genuinely concentrated support from one genus. At alpha=1.0 (default) this is an
        # exact no-op, mathematically identical to today's plain sum -- see
        # `_dampened_genus_sum()`. Lower alpha reduces (never zeros, never drops evidence) the
        # marginal contribution of the 2nd/3rd/... distinct genus under the same family ancestor.
        # Opt-in: default 1.0 = current shipped behaviour, unchanged. Scoped by kingdom exactly
        # like family_cap_kingdoms, since only tested against real WEurope animal data so far.
        self._family_diversity_dampening_alpha = float(f.get("family_diversity_dampening_alpha", 1.0))
        _family_dampening_kingdoms_raw = f.get("family_dampening_kingdoms", ["animals"])
        self._family_dampening_kingdoms = frozenset(_family_dampening_kingdoms_raw)
        # Subfamily-level lineage-support diversity dampening (2026-09-16, follow-up to the
        # family-tier mechanism above). Same surgical-replace design, one rank deeper: targets
        # the case a family-tier fix cannot reach by construction -- two SUBFAMILIES competing
        # as siblings within the same family (e.g. WEurope's Muntiacinae outscoring the true
        # Cervinae within Cervidae), which the family-tier mechanism never even looks at since
        # it only ever rewrites node[family_taxid], not node[subfamily_taxid]. Unlike
        # genus/family, "subfamily" has no entry in _RANK_LEVEL (see that dict's own comment) --
        # _subfamily_ancestor() therefore does an EXACT rank match, not a level-threshold walk,
        # and returns None for a lineage with no subfamily-rank node at all (nothing to dampen).
        # At alpha=1.0 (default) this is an exact no-op, identical in structure to the
        # family-tier default. Opt-in, kingdom-scoped the same way, default off pending real
        # validation (only tested against WEurope animal data so far, same caveat as the
        # family-tier mechanism).
        self._subfamily_diversity_dampening_alpha = float(f.get("subfamily_diversity_dampening_alpha", 1.0))
        _subfamily_dampening_kingdoms_raw = f.get("subfamily_dampening_kingdoms", ["animals"])
        self._subfamily_dampening_kingdoms = frozenset(_subfamily_dampening_kingdoms_raw)
        # Per-instance cache for genus-ancestor lookups (populated lazily during classification).
        if not hasattr(self, "_genus_cache"):
            self._genus_cache: Dict[str, str] = {}
        # Per-instance cache for family-ancestor lookups (populated lazily during classification).
        if not hasattr(self, "_family_cache"):
            self._family_cache: Dict[str, str] = {}
        # Per-instance cache for subfamily-ancestor lookups (populated lazily during classification).
        if not hasattr(self, "_subfamily_cache"):
            self._subfamily_cache: Dict[str, Optional[str]] = {}
        # Per-instance cache for family-kingdom-in-scope lookups (populated lazily).
        if not hasattr(self, "_family_kingdom_in_scope_cache"):
            self._family_kingdom_in_scope_cache: Dict[str, bool] = {}
        a = self.cfg.get("assignment", {})
        self._min_posterior_margin      = float(a.get("min_posterior_margin", 0.10))
        self._min_node_posterior        = float(a.get("min_node_posterior", 0.65))
        # Cache per-rank posterior thresholds into a dict for fast _walk_tree lookups.
        # Defaults are intentionally conservative at high taxonomic ranks to prevent
        # NT-database-coverage FPs: reads from conserved loci that BLAST primarily to
        # a non-target superorder/order (e.g. Laurasiatheria) because the target species
        # is underrepresented in NT for those loci.  Genuine detections have posteriors
        # well above these thresholds (typically 0.94+); NT-bias artifacts cluster at
        # 0.80-0.89.  Overridable per-project via config `assignment.min_posterior_<rank>`.
        self._rank_thresholds: Dict[str, float] = {
            "superorder": 0.90,
            "order": 0.85,
        }
        for k, v in a.items():
            if k.startswith("min_posterior_") and k not in ("min_posterior_margin",):
                rank_key = k[len("min_posterior_"):]
                self._rank_thresholds[rank_key] = float(v)
        self._em_reclass_threshold      = float(a.get("em_reclass_posterior_threshold", 0.80))
        # Pool candidate hits by their species-rank ancestor before computing entropy
        # (default True). Without pooling, entropy conflates two very different signals:
        # (a) genuine cross-species/cross-genus ambiguity (the FP signature this metric is
        # meant to catch, e.g. reads spread across Spermophilus/Cynomys/Marmota/Otospermophilus)
        # and (b) ordinary within-species subspecies diversity for well-sequenced TP species
        # (e.g. Canis lupus reads scoring similarly against C. l. signatus/orion/lupus/
        # campestris/etc -- a dozen*named* wolf subspecies in NT, all still correctly "wolf").
        # (b) inflates entropy for TPs just as much as (a) inflates it for genuine FPs, making
        # a single raw-entropy threshold unable to separate them (wolf reads can have HIGHER
        # raw entropy than the target FP genera). Pooling by species collapses
        # (b) to near zero while leaving (a) intact, since it only merges taxa that share a
        # species-rank ancestor -- verified empirically: pooled median entropy dropped from
        # 2.75->0.71 for Canis lupus and 1.67->0.00 for Rangifer tarandus (TPs), while
        # Spermophilus/Marmota (FPs) barely moved (2.48->1.97, 2.39->2.21).
        self._entropy_pool_by_species   = bool(a.get("entropy_pool_by_species", True))
        self._max_entropy_species       = float(a.get("max_entropy_for_species", 1.80))
        self._max_entropy_genus         = float(a.get("max_entropy_for_genus", 2.20))
        self._max_entropy_family        = float(a.get("max_entropy_for_family", 3.00))
        self._max_entropy_order         = float(a.get("max_entropy_for_order", 3.50))
        # When True, a read whose accepted rank has entropy above that rank's threshold
        # is pulled up to the parent rank instead of just tagging it (high_entropy_<rank>
        # status) with no effect on the call.
        # DEFAULT: True. Species-pooled entropy (entropy_pool_by_species, above) already
        # fixes the failure mode raw per-taxon entropy used to have: it couldn't distinguish
        # "genuinely ambiguous background noise" from "real organism with many well-sequenced
        # close relatives in NT" (e.g. Canis lupus has higher entropy than target FP genera
        # like Spermophilus/Marmota purely from reference density, not ambiguity). With
        # pooling on, pullup reduces FP_moderate/FP_severe and never increases per-read
        # divergence in any tested scenario -- pulling a call up to a true ancestor of the
        # correct taxon is divergence=0 by construction (called lineage is a strict subset of
        # true lineage). The only residual cost is a small mean_TAS dip (~0.006-0.01) confined
        # to bacteria-heavy/multi-organism scenarios: TAS's rightness term rewards lineage
        # depth, so a shallower-but-correct call loses some depth credit even though nothing
        # became wrong.
        self._entropy_pullup_enabled    = bool(a.get("entropy_pullup_enabled", True))
        # Length-weighted pullup: continuously tighten the per-rank entropy threshold
        # for reads shorter than length_pullup_reference_bp, so entropy_pullup (above)
        # triggers more readily -- and pulls to a safer rank -- the shorter a read is,
        # scaling smoothly to zero effect at/above the reference length. Deliberately
        # reuses entropy_pullup's own mechanism/walk rather than a second, separate
        # length-based rank-walk: real Phase14 data shows the length effect and the
        # entropy effect are correlated (short reads tend toward higher entropy) but
        # not identical (a small minority of very short reads still have low entropy
        # and resolve cleanly), so scaling the EXISTING entropy gate by length --
        # rather than a hard min-length cutoff -- lets a short-but-genuinely-
        # unambiguous read keep its specific call while a short-and-ambiguous one gets
        # pulled up sooner than it would on entropy alone.
        # length_pullup_alpha=0.2 default (2026-09-16, after real Phase14 validation +
        # an independent adversarial re-derivation across Ontario/WEurope/Yukon,
        # including a per-taxon cost check on each dataset's 3 largest true-taxon
        # populations): 5-25% of 30-50bp FP_moderate/FP_severe reads pulled to a safer
        # rank, 0.0000% TP_exact cost -- confirmed at both the aggregate AND per-taxon
        # level, not just averaged across a population. Cost only appears at the
        # extreme alpha=1.0, well past this default. length_pullup_alpha=0.0 disables
        # this entirely (still supported, exact no-op, byte-for-byte identical to
        # pre-2026-09-16 behavior) -- set explicitly if this default is ever
        # unwanted for a given run. reference_bp=70.0 matches _base_score's existing
        # qlen=70 reference point (the same "typical informative read length" already
        # used elsewhere in this scoring pipeline), not a new arbitrary constant.
        self._length_pullup_alpha       = float(a.get("length_pullup_alpha", 0.2))
        self._length_pullup_reference_bp = float(a.get("length_pullup_reference_bp", 70.0))
        # Sample-coherence lift: after EM, reads assigned to taxa with very low sample
        # support relative to the dominant clade are lifted to their common ancestor with
        # the dominant taxon (or to unclassified if the LCA is at/above order level).
        # min_em_coherence_fraction=0 disables the lift.
        self._em_coherence_lift_fraction = float(a.get("min_em_coherence_fraction", 0.0))
        # If the LCA of the assigned taxon with the dominant taxon is at or above this
        # rank level, set the read to unclassified rather than assigning to a very broad
        # ancestor.  Default: class (20) → reads lifted to class+ go to unclassified.
        # Set to 0 to always assign to LCA (never go unclassified via this path).
        self._em_coherence_max_lca_level = int(a.get("em_coherence_max_lca_level", 20))
        # Hard rank cap: after all EM and coherence-lift processing, any assignment whose
        # rank level (walking up through clade/no-rank nodes) exceeds this value is
        # demoted to unclassified.  This eliminates broad-ancestor FPs (e.g. Boreoeutheria,
        # Rodentia) for samples expected to contain only a single target taxon.
        # 0 = disabled (default).  11 = family-level cap (allows genus, tribe, family).
        self._max_assignment_rank_level = int(a.get("max_assignment_rank_level", 0))
        # Hit-diversity boost: raise walk-tree thresholds when candidates span many classes.
        self._hit_diversity_alpha       = float(w.get("hit_diversity_alpha", 0.10))
        self._hit_diversity_min_classes = int(w.get("hit_diversity_min_classes", 1))
        # Per-read rank-promotion generalization of the mechanism above: same formula,
        # but keyed on the read's OWN candidate hits' genus/family/order-rank ancestor
        # spread (anc_map, recomputed fresh for every read) rather than class. All three
        # default to 0.0 (inert) -- see [weights] in default_config.toml for rationale.
        self._hit_diversity_alpha_genus   = float(w.get("hit_diversity_alpha_genus", 0.0))
        self._hit_diversity_min_genera    = int(w.get("hit_diversity_min_genera", 1))
        self._hit_diversity_alpha_family  = float(w.get("hit_diversity_alpha_family", 0.0))
        self._hit_diversity_min_families  = int(w.get("hit_diversity_min_families", 1))
        self._hit_diversity_alpha_order   = float(w.get("hit_diversity_alpha_order", 0.0))
        self._hit_diversity_min_orders    = int(w.get("hit_diversity_min_orders", 1))
        v = self.cfg.get("viewer", {})
        self._max_detail_hits           = int(v.get("max_alignment_hits_per_read", 80))
        d = self.cfg.get("damage", {})
        self._damage_n_term             = int(d.get("n_terminal_bases", 5))
        # Damage-aware scoring: "auto", "ancient", or "modern".
        self._damage_mode               = str(d.get("damage_mode", "auto"))
        self._ancient_damage_threshold  = float(d.get("ancient_damage_threshold", 0.05))
        # Bits to add back per C→T (5') or G→A (3') damage mismatch when computing
        # damage-adjusted bitscores for candidate filtering.  Prevents correct-taxon
        # alignments from being excluded by the top_bitscore_fraction threshold solely
        # because terminal damage mismatches lower their raw bitscore relative to a
        # competing taxon that naturally carries T/A at those positions.
        # Default 8.0 ≈ LAST transition mismatch penalty + lost match score for DNA.
        self._damage_bitscore_correction = float(d.get("bitscore_correction_per_mismatch", 8.0))
        # Per-taxon damage-likelihood scoring [experimental, off by default] -- see
        # [damage] in default_config.toml for the full rationale of each knob.
        self._taxon_damage_likelihood_weight = float(d.get("taxon_damage_likelihood_weight", 0.0))
        self._taxon_damage_modern_rate       = float(d.get("taxon_damage_modern_rate", 0.02))
        self._taxon_damage_min_reads         = int(d.get("taxon_damage_min_reads", 5))
        self._taxon_damage_min_posterior     = float(d.get("taxon_damage_min_posterior", 0.80))
        self._taxon_damage_max_log_lr        = float(d.get("taxon_damage_max_log_lr", 2.0))
        # Per-sample, per-EM-iteration stash of estimated taxon damage rates, set by
        # classify_groups_with_em and read by _base_score/_taxon_damage_log_lr. Always
        # None outside an active EM re-classification loop -- see the finally block
        # there for why this must never leak between samples/callers.
        self._taxon_damage_rates: Optional[Dict[Tuple[str, str], float]] = None
        # Per-sample antiquity state (populated at runtime by classify_groups_with_em).
        if not hasattr(self, "_ancient_samples"):
            self._ancient_samples: Set[str] = set()
        # Barcode-locus weight: bitscore multiplier applied to hits matching known barcode
        # markers (rbcL, matK, 16S rRNA, COI, etc.) in the BarcodeIndex.  Reduces the
        # contribution of conserved-locus alignments to LCA scoring without excluding them
        # entirely — a read with only barcode hits still gets classified but at a higher rank.
        # This is a floor/ceiling pair, not a single flat weight:
        #   barcode_locus_weight      = floor, applied to a minimal/fragment-length reference
        #   barcode_locus_weight_full = ceiling, applied when the reference spans the full
        #                               locus (see _LOCUS_FULL_LENGTH) — still only one locus
        #                               worth of independent evidence, so this stays < 1.0.
        # Actual weight interpolates between the two by reference length (see
        # _size_scaled_barcode_weight). Defaults: 0.05 minimal fragment, 0.5 full-length gene.
        self._barcode_locus_weight = float(w.get("barcode_locus_weight", 0.05))
        self._barcode_locus_weight_full = float(w.get("barcode_locus_weight_full", 0.5))
        # When a candidate taxon already has independent read support from this many distinct
        # locus types (barcode loci + "genomic" for non-barcode hits), the barcode downweight
        # is fully relaxed for that taxon's hits (weight -> 1.0): multiple independent
        # conserved markers agreeing is no longer a single-locus-stacking FP risk. Only takes
        # effect during EM refinement passes (needs a prior pass's provisional assignments).
        self._barcode_multi_locus_min_types = int(w.get("barcode_multi_locus_min_types", 2))

    # ── Graduated cross-clade factor table ────────────────────────────────────
    # Keys are the *inclusive upper bound* of lca_level for that band.
    # Reads: "lca_level ≤ key → return this factor".
    _GRADUATED_FACTORS: List[Tuple[int, float]] = [
        (11, 1.00),   # ≤ family: same order or closer — no penalty
        (16, 0.60),   # ≤ order: cross-order within same class (e.g. Rodentia vs Lagomorpha)
        (20, 0.25),   # ≤ class: cross-class within phylum (e.g. mammal vs reptile)
        (23, 0.08),   # ≤ phylum: cross-phylum within kingdom (mammal vs fish in Chordata — KEY CASE)
        (99, 0.02),   # above: cross-kingdom / superkingdom (animal vs plant)
    ]

    def _graduated_cross_clade_factor(self, lca_level: int) -> float:
        """Return a graduated suppression factor for a hit whose LCA with the
        plurality-winner falls at *lca_level*.  Falls back to the original flat
        factor if graduated mode is disabled."""
        if not self._cross_clade_graduated:
            return (
                self._cross_clade_penalty
                if lca_level > self._cross_clade_rank_threshold
                else 1.0
            )
        if lca_level < 0:
            return 1.0
        for cap, factor in self._GRADUATED_FACTORS:
            if lca_level <= cap:
                return factor
        return 0.02

    # ── Graduated absolute hit-quality factor tables ──────────────────────────
    # Unlike bits_factor/qcov_factor/id_factor in _base_score (relative to this
    # read's OWN best hit), these bands are ABSOLUTE thresholds. A read whose every
    # candidate hit is mediocre (e.g. a single-locus conserved-region collision with
    # no real reference for the true source organism) scores 1.0 on the relative
    # terms regardless — these absolute bands are what actually suppress it.
    # True-positive reads (e.g. Urocitellus) typically have pident p10=98%/min=92%
    # (undamaged), min=94.1% (damaged); qcov min=90.2% (undamaged), min=88.2%
    # (damaged); real bacterial hits run min pident=96.1%, min qcov=98%. Spurious
    # single/few-locus cross-mapping hits (Balaenoptera/Panthera-style) cluster at
    # pident 92-96%, qcov 72-100%. Bands keep the true-positive tail only mildly
    # discounted while meaningfully suppressing the spurious cluster — graduated,
    # not a hard cutoff, so a single damaged/short-alignment TP read never gets
    # zeroed out.
    _IDENTITY_QUALITY_BANDS: List[Tuple[float, float]] = [
        (98.0, 1.00), (95.0, 0.85), (90.0, 0.55), (0.0, 0.20),
    ]
    _COVERAGE_QUALITY_BANDS: List[Tuple[float, float]] = [
        (0.98, 1.00), (0.90, 0.75), (0.0, 0.30),
    ]
    _BITSCORE_QUALITY_FLOOR = 50.0
    _BITSCORE_QUALITY_FLOOR_FACTOR = 0.35

    def _absolute_quality_factor(self, pident: float, qcov: Optional[float], bitscore: float) -> float:
        """Graduated multiplier in (0, 1] combining absolute identity/coverage/bitscore
        quality bands (see class-level tables above). Independent of and multiplied
        into the existing relative bits_factor/qcov_factor/id_factor terms."""
        if not self._absolute_quality_enabled:
            return 1.0
        id_f = self._IDENTITY_QUALITY_BANDS[-1][1]
        for floor, factor in self._IDENTITY_QUALITY_BANDS:
            if pident >= floor:
                id_f = factor
                break
        cov_f = 1.0
        if qcov is not None:
            cov_f = self._COVERAGE_QUALITY_BANDS[-1][1]
            for floor, factor in self._COVERAGE_QUALITY_BANDS:
                if qcov >= floor:
                    cov_f = factor
                    break
        bits_f = 1.0 if bitscore >= self._BITSCORE_QUALITY_FLOOR else self._BITSCORE_QUALITY_FLOOR_FACTOR
        return id_f * cov_f * bits_f

    def _genus_ancestor(self, taxid: str) -> str:
        """Return the genus-level ancestor of *taxid*, or *taxid* itself when it
        is already at or above genus level.  Results are cached per-instance."""
        cached = self._genus_cache.get(taxid)
        if cached is not None:
            return cached
        _genus_level = _RANK_LEVEL["genus"]  # 7
        ancs = self.taxonomy.ancestors(taxid, include_self=True)  # root → leaf order
        result = taxid
        # Walk leaf→root: first ancestor whose rank level ≥ genus is the genus
        # (or the nearest coarser group if genus is missing from the lineage).
        for anc in reversed(ancs):
            lvl = _RANK_LEVEL.get(self.taxonomy.rank(anc), -1)
            if lvl >= _genus_level:
                result = anc
                break
        self._genus_cache[taxid] = result
        return result

    def _family_ancestor(self, taxid: str) -> str:
        """Return the family-level ancestor of *taxid*, or *taxid* itself when it
        is already at or above family level.  Results are cached per-instance.

        Mirrors :meth:`_genus_ancestor` one rank higher. Intermediate ranks not
        present in ``_RANK_LEVEL`` (e.g. tribe, subfamily) are skipped over
        automatically by the ``lvl >= _family_level`` walk, so a tribe-rank
        taxon (e.g. Rhodoreae) still correctly resolves to its family (e.g.
        Ericaceae) rather than stopping short.
        """
        cached = self._family_cache.get(taxid)
        if cached is not None:
            return cached
        _family_level = _RANK_LEVEL["family"]  # 11
        ancs = self.taxonomy.ancestors(taxid, include_self=True)  # root → leaf order
        result = taxid
        # Walk leaf→root: first ancestor whose rank level ≥ family is the family
        # (or the nearest coarser group if family is missing from the lineage).
        for anc in reversed(ancs):
            lvl = _RANK_LEVEL.get(self.taxonomy.rank(anc), -1)
            if lvl >= _family_level:
                result = anc
                break
        self._family_cache[taxid] = result
        return result

    def _subfamily_ancestor(self, taxid: str) -> Optional[str]:
        """Return the subfamily-rank ancestor of *taxid*, or ``None`` if no
        ancestor (including *taxid* itself) is ranked exactly ``"subfamily"``.
        Results are cached per-instance.

        Unlike :meth:`_genus_ancestor`/:meth:`_family_ancestor`, this is an
        EXACT rank match, not a ``_RANK_LEVEL`` threshold walk -- "subfamily"
        has no entry in ``_RANK_LEVEL`` (it sits between genus and family with
        no assigned numeric level; see that dict's own comment), so a
        threshold walk would silently skip over it the same way it already
        intentionally skips tribe/subgenus/etc. A lineage with no subfamily
        rank at all (common -- many families have no subfamily subdivision,
        or NCBI taxonomy simply doesn't record one) correctly returns
        ``None``, distinct from "self" or "family" -- callers must treat
        ``None`` as "not applicable here", not as a taxid.
        """
        if taxid in self._subfamily_cache:
            return self._subfamily_cache[taxid]
        ancs = self.taxonomy.ancestors(taxid, include_self=True)  # root → leaf order
        result: Optional[str] = None
        for anc in ancs:
            if self.taxonomy.rank(anc) == "subfamily":
                result = anc
                break
        self._subfamily_cache[taxid] = result
        return result

    def _hit_reject_reason(self, h: Hit) -> str:
        """Return "" if *h* passes every _hit_passes() filter, else the name of
        the FIRST failing predicate, in the same order _hit_passes() checks
        them. _hit_passes() is defined in terms of this function so the two
        can never drift apart -- the exact failure mode
        read_fate._hit_filter_reason()'s post-hoc approximation exists to work
        around (it infers only from the best hit's bitscore/aln_len/pident/
        qcov/read_len and cannot see evalue or the taxonomy.exists() check at
        all). Vocabulary: min_bitscore | max_evalue | min_aln_len | min_pident
        | min_qcov | min_read_len | max_read_len | unknown_taxid.
        """
        if h.bitscore < self._min_bitscore:
            return "min_bitscore"
        if h.evalue > self._max_evalue:
            return "max_evalue"
        if h.aln_len < self._min_aln_len:
            return "min_aln_len"
        if h.pident < self._min_pident:
            return "min_pident"
        if self._min_qcov > 0 and h.query_coverage is not None and h.query_coverage < self._min_qcov:
            return "min_qcov"
        if self._min_read_len and h.qlen is not None and h.qlen < self._min_read_len:
            return "min_read_len"
        if self._max_read_len and h.qlen is not None and h.qlen > self._max_read_len:
            return "max_read_len"
        if not self.taxonomy.exists(h.taxid):
            return "unknown_taxid"
        return ""

    def _hit_passes(self, h: Hit) -> bool:
        return not self._hit_reject_reason(h)

    def _regional_prior(self, h: Hit) -> float:
        """Continuous per-hit score multiplier from *regional_taxa* (see module
        docstring / plausibility.py).

        Ancestor-based matching is capped at genus rank -- a family/order-rank
        regional_taxa entry (e.g. a PBDB fossil identified only to "Cervidae",
        weight 1.25) must not generalize its weight to every living descendant
        species globally, only to genus-and-finer relatives. An uncapped match
        would let *Cervidae*=1.25 boost *Rucervus eldii* (an unrelated
        Southeast Asian deer) exactly as much as *Cervus elaphus* (a genuinely
        European one), pulling some *Megaloceros giganteus* (extinct, no
        direct reference genome) reads from a safe ancestral pTP call onto the
        wrong specific living relative as regional_prior_weight increases. The
        taxon's OWN taxid/name always match regardless of its own rank
        (self-match is never over-generalization); only ancestors coarser
        than genus are excluded. regional_taxa may be keyed by either raw
        taxid or scientific name (both are checked, matching pre-existing
        behavior)."""
        if not self.regional_taxa:
            return 1.0
        keys = {h.taxid, self.taxonomy.name(h.taxid)}
        genus_taxid = self._genus_ancestor(h.taxid)
        ancs = self.taxonomy.ancestors(h.taxid, include_self=True)  # root → leaf order
        if genus_taxid in ancs:
            capped = ancs[ancs.index(genus_taxid):]
            keys.update(capped)
            keys.update(self.taxonomy.name(a) for a in capped)
        for k in keys:
            if k in self.regional_taxa:
                row = self.regional_taxa[k]
                raw = row.get("weight") or row.get("prior") or row.get("regional_weight") or "1.25"
                try:
                    return max(0.05, float(raw))
                except Exception:
                    return 1.25
        return 1.0

    def _database_prior(self, h: Hit) -> float:
        if not self.reference_metadata:
            return 1.0
        row = self.reference_metadata.get(h.subject_id) or self.reference_metadata.get(h.subject_id.split(".", 1)[0])
        if not row:
            return 1.0
        raw = row.get("weight") or row.get("reference_weight") or row.get("quality_weight")
        if raw is None:
            return 1.0
        try:
            return max(0.01, float(raw))
        except Exception:
            return 1.0

    def _damage_corrected_pident(self, h: Hit) -> float:
        """Return pident with terminal C→T (5') and G→A (3') ignored as authentic deamination.

        Deamination mismatches counted at the first/last n_terminal_bases positions are
        added back to the match count, so ancient reads are not unfairly penalised for
        authentic damage signatures.  Falls back to raw pident when qseq/sseq unavailable.
        """
        if not h.qseq or not h.sseq or len(h.qseq) != len(h.sseq):
            return h.pident
        q = h.qseq.upper()
        s = h.sseq.upper()
        pairs = [(qi, si) for qi, si in zip(q, s) if qi != '-' and si != '-']
        if not pairs:
            return h.pident
        n_term = self._damage_n_term
        damage_mismatches = 0
        for qi, si in pairs[:n_term]:
            if si == 'C' and qi == 'T':
                damage_mismatches += 1
        for qi, si in pairs[-n_term:]:
            if si == 'G' and qi == 'A':
                damage_mismatches += 1
        aln_len = max(h.aln_len, 1)
        original_matches = (h.pident / 100.0) * aln_len
        corrected_matches = min(float(aln_len), original_matches + damage_mismatches)
        return corrected_matches / aln_len * 100.0

    def _apply_uniqueness_weights(self, hits: List[Hit]) -> None:
        """Set h.uniqueness_weight for each hit using the loaded uniqueness index.

        No-op when no index is loaded (weights remain 1.0).  Uses the per-50bp-window
        mean uniqueness for the [sstart, send] interval of each hit.
        """
        if self._uniqueness_index is None:
            return
        from fillet.builddb import lookup_uniqueness
        for h in hits:
            if h.sstart is not None and h.send is not None:
                # The index is keyed by the bare accession; subject_id carries the
                # "|taxid:NNN" header suffix, which must be stripped or the lookup
                # misses and every hit defaults to 1.0 (the pre-fix silent failure).
                h.uniqueness_weight = lookup_uniqueness(
                    self._uniqueness_index, _bare_accession(h.subject_id),
                    h.sstart, h.send,
                )

    def _size_scaled_barcode_weight(self, locus: str, ref_length: int) -> float:
        """Interpolate barcode weight between the fragment floor and full-length ceiling.

        A reference at or above the locus's expected full length gets
        ``barcode_locus_weight_full``; a reference of length 0 (unknown, e.g. an
        old-format index without length data) gets the conservative floor.
        """
        floor = self._barcode_locus_weight
        ceiling = self._barcode_locus_weight_full
        if ref_length <= 0:
            return floor
        full_len = _LOCUS_FULL_LENGTH.get(locus, _LOCUS_FULL_LENGTH_DEFAULT)
        frac = clamp(ref_length / full_len)
        return floor + (ceiling - floor) * frac

    def _apply_barcode_weights(
        self,
        hits: List[Hit],
        locus_diversity: Optional[Dict[Tuple[str, str], Set[str]]] = None,
        sample_id: str = "",
    ) -> None:
        """Set h.barcode_weight / h.locus_type for hits that match a known barcode locus.

        No-op when no BarcodeIndex is loaded (weights remain 1.0). Extracts the bare
        accession from ``h.subject_id`` (strips ``|taxid:...`` suffix) and checks
        against the (whole-accession) BarcodeIndex first; if that accession is not a
        standalone barcode-classified sequence (e.g. it's a "complete genome"-titled
        whole mitogenome, invisible to the title-based classifier) and a
        GeneLocusIndex is loaded, falls back to intersecting the hit's own subject
        coordinates against that accession's named gene-locus intervals (resolved via
        sequence-homology alignment -- see GeneLocusIndex in io.py) — this is what
        lets a read that stacks on the cytb/16S/COI region INSIDE a whole mitogenome
        still be recognized as single-conserved-locus evidence, without broadly
        down-weighting mitogenomes that get hit on non-conserved, genome-specific
        regions (those keep locus_type="" / barcode_weight=1.0, same as today).

        Weight is scaled by how much of the full locus the reference spans (see
        _size_scaled_barcode_weight); if ``locus_diversity`` shows this hit's taxon
        already has independent support from multiple distinct locus types (from a
        prior EM pass), the downweight is fully relaxed — corroborating evidence
        from independent conserved markers is no longer single-locus-stacking FP
        risk.
        """
        if self._barcode_index is None and not (
            self._gene_locus_index is not None and self._gene_locus_index.available
        ):
            return
        min_types = self._barcode_multi_locus_min_types
        for h in hits:
            acc = _bare_accession(h.subject_id)
            locus = ""
            ref_length = 0
            if self._barcode_index is not None:
                locus = self._barcode_index.locus_type(acc)
                if locus:
                    ref_length = self._barcode_index.locus_length(acc)
            if (
                not locus
                and self._gene_locus_index is not None
                and self._gene_locus_index.available
                and h.sstart is not None
                and h.send is not None
            ):
                # GeneLocusIndex has no accession-level "reference length" concept
                # (it names a homology-matched region inside a whole-genome
                # reference, not a standalone barcode accession) -- ref_length stays
                # 0 (unknown), which _size_scaled_barcode_weight treats as the
                # conservative floor weight, same as an old-format barcode index
                # without length data.
                locus = self._gene_locus_index.locus_for_hit(acc, h.sstart, h.send)
            if not locus:
                continue
            h.locus_type = locus
            weight = self._size_scaled_barcode_weight(locus, ref_length)
            if locus_diversity is not None and sample_id:
                types = locus_diversity.get((sample_id, h.taxid))
                if types and len(types) >= min_types:
                    weight = 1.0
            h.barcode_weight = weight

    def _damage_adjusted_bitscore(self, h: Hit) -> float:
        """Return bitscore boosted by estimated terminal-damage mismatch correction.

        C→T (5') and G→A (3') mismatches at read termini are expected aDNA artefacts.
        These mismatches lower the LAST/BLAST bitscore of the correct-taxon alignment,
        potentially excluding it from the candidate set when a competing taxon naturally
        carries T (or A) at those positions and therefore scores higher.  Estimating the
        bitscore the hit would have without those penalties allows the candidate-filtering
        threshold to re-include alignments that are only below the bar because of damage.
        Falls back to raw bitscore when alignment strings are unavailable.
        """
        if not h.qseq or not h.sseq or len(h.qseq) != len(h.sseq):
            return h.bitscore
        q = h.qseq.upper()
        s = h.sseq.upper()
        pairs = [(qi, si) for qi, si in zip(q, s) if qi != '-' and si != '-']
        if not pairs:
            return h.bitscore
        n_term = self._damage_n_term
        n_damage = 0
        for qi, si in pairs[:n_term]:
            if si == 'C' and qi == 'T':
                n_damage += 1
        for qi, si in pairs[-n_term:]:
            if si == 'G' and qi == 'A':
                n_damage += 1
        if n_damage == 0:
            return h.bitscore
        return h.bitscore + n_damage * self._damage_bitscore_correction

    def _terminal_ct_counts(self, h: Hit) -> Tuple[int, int]:
        """Return (C→T mismatch count, reference-C count) in the 5' terminal window.

        Unlike _damage_corrected_pident/_damage_adjusted_bitscore above (which only
        need the mismatch count), the damage-likelihood LLR needs the true number of
        binomial trials -- how many reference-C positions actually existed in the
        window -- not a fixed n_terminal_bases constant, since not every terminal
        base is a reference C. Returns (0, 0) when qseq/sseq are absent or ragged.
        """
        if not h.qseq or not h.sseq or len(h.qseq) != len(h.sseq):
            return (0, 0)
        q = h.qseq.upper()
        s = h.sseq.upper()
        pairs = [(qi, si) for qi, si in zip(q, s) if qi != '-' and si != '-']
        if not pairs:
            return (0, 0)
        window = pairs[:self._damage_n_term]
        ct_denom = sum(1 for _qi, si in window if si == 'C')
        ct_count = sum(1 for qi, si in window if si == 'C' and qi == 'T')
        return (ct_count, ct_denom)

    def _estimate_taxon_damage_rates(
        self, assignments: List["ReadAssignment"], sample_id: str,
    ) -> Dict[Tuple[str, str], float]:
        """Estimate each taxon's own mean 5' C→T damage rate from confident assignments.

        Includes assignments with damage_ct_5p == 0.0 as long as damage_computable is
        True -- excluding genuinely undamaged reads (as the dormant Bayesian variant's
        equivalent function does) inflates every taxon's estimated rate, the same bias
        test_damage_and_em.py's test_damage_mean_unbiased_includes_zero_damage_reads
        guards against for the sample-level mean. Emits a rate only for taxa with
        >= taxon_damage_min_reads qualifying contributors.
        """
        sums: Dict[str, float] = {}
        counts: Dict[str, int] = {}
        for a in assignments:
            if (
                a.sample_id != sample_id
                or a.assigned_taxid == "0"
                or a.posterior < self._taxon_damage_min_posterior
                or not a.damage_computable
            ):
                continue
            sums[a.assigned_taxid] = sums.get(a.assigned_taxid, 0.0) + a.damage_ct_5p
            counts[a.assigned_taxid] = counts.get(a.assigned_taxid, 0) + 1
        return {
            (sample_id, taxid): sums[taxid] / counts[taxid]
            for taxid in counts
            if counts[taxid] >= self._taxon_damage_min_reads
        }

    def _taxon_damage_log_lr(
        self, h: Hit, sample_id: str, anc_cache: Optional[Dict[str, List[str]]] = None,
    ) -> float:
        """Log-likelihood-ratio comparing this hit's own damage pattern against its
        taxon's own estimated ancient rate vs. a modern background rate.

        Walks the hit's lineage from its own taxid toward the root -- i.e. the
        REVERSE of Taxonomy.ancestors()'s root-first return order -- so the MOST
        SPECIFIC ancestor with an estimated rate wins. Walking in the un-reversed
        order would silently collapse onto a broad ancestor's rate instead of the
        hit's own taxon, losing the per-taxon specificity this mechanism exists to
        provide. Returns 0.0 (no effect) when self._taxon_damage_rates is None (not
        currently in an EM re-classification pass), no ancestor has an estimated
        rate, the found rate is at or below taxon_damage_modern_rate (nothing to
        distinguish), or the hit has no usable terminal-C positions. Result is
        clamped to +/- taxon_damage_max_log_lr.
        """
        if self._taxon_damage_rates is None:
            return 0.0
        ancs = anc_cache[h.taxid] if anc_cache else self.taxonomy.ancestors(h.taxid, include_self=True)
        rate = None
        for anc in reversed(ancs):
            r = self._taxon_damage_rates.get((sample_id, anc))
            if r is not None:
                rate = r
                break
        if rate is None or rate <= self._taxon_damage_modern_rate:
            return 0.0
        k, n = self._terminal_ct_counts(h)
        if n == 0:
            return 0.0
        p_ancient = clamp(rate, 1e-6, 1.0 - 1e-6)
        p_modern = clamp(self._taxon_damage_modern_rate, 1e-6, 1.0 - 1e-6)
        llr = (
            k * math.log(p_ancient / p_modern)
            + (n - k) * math.log((1.0 - p_ancient) / (1.0 - p_modern))
        )
        return max(-self._taxon_damage_max_log_lr, min(self._taxon_damage_max_log_lr, llr))

    def _diversity_tier_boost(self, anc_map: Dict[str, List[str]], alpha: float, min_count: int, ranks: List[str]) -> float:
        """Shared formula for one hit-diversity tier: alpha × max(0, n_distinct − min_count),
        where n_distinct is the number of distinct *ranks*-ancestors among anc_map's unique
        candidate taxids (anc_map is keyed by the read's own real candidate hits, recomputed
        fresh per read/EM-pass -- not a precomputed database property)."""
        if alpha <= 0 or not anc_map:
            return 0.0
        distinct: Set[str] = set()
        for taxid in anc_map:
            anc = self.taxonomy.ranked_ancestor(taxid, ranks)
            if anc:
                distinct.add(anc)
        return alpha * max(0, len(distinct) - min_count)

    def _compute_diversity_boosts(self, anc_map: Dict[str, List[str]]) -> Dict[str, float]:
        """Return a per-rank-tier threshold boost proportional to the phylogenetic spread of
        a read's own candidate hits.

        Conserved-region reads produce hits across many distantly related organisms (fungi,
        fish, mammals).  Boosting the walk-tree thresholds in proportion to the number of
        distinct ancestors at a given rank tier prevents over-specific assignment when
        evidence is phylogenetically ambiguous.  Boost = alpha × max(0, n_distinct − min_count),
        computed independently for four tiers: genus, family, order, class.

        The "class" tier is the original mechanism (alpha=hit_diversity_alpha, default 0.10)
        and is byte-identical to the pre-existing `_compute_diversity_boost` when the newer
        genus/family/order tiers are left at their default alpha=0.0 (inert until tuned --
        see [weights] in default_config.toml). The family/order tiers use the same rank-group
        vocabulary as summarize_assignments' local _FAM_RANKS/_ORD_RANKS (subfamily/suborder/
        etc absorbed into their parent tier) so a read's real per-read competing evidence --
        not a static database-density proxy -- drives the boost.
        """
        return {
            "genus": self._diversity_tier_boost(
                anc_map, self._hit_diversity_alpha_genus, self._hit_diversity_min_genera,
                _HIT_DIVERSITY_GENUS_RANKS,
            ),
            "family": self._diversity_tier_boost(
                anc_map, self._hit_diversity_alpha_family, self._hit_diversity_min_families,
                _HIT_DIVERSITY_FAMILY_RANKS,
            ),
            "order": self._diversity_tier_boost(
                anc_map, self._hit_diversity_alpha_order, self._hit_diversity_min_orders,
                _HIT_DIVERSITY_ORDER_RANKS,
            ),
            "class": self._diversity_tier_boost(
                anc_map, self._hit_diversity_alpha, self._hit_diversity_min_classes,
                _HIT_DIVERSITY_CLASS_RANKS,
            ),
        }

    def _effective_rank_level(self, taxid: str) -> int:
        """Resolve *taxid* to a numeric _RANK_LEVEL, walking up through unranked/clade
        ancestors (mirrors the LCA-level walk used for cross-clade suppression in
        _score_hits) so ranks not present in _RANK_LEVEL (e.g. tribe, subgenus) resolve
        to their nearest named ancestor rank rather than being treated as level -1."""
        cur = taxid
        for _ in range(20):
            lvl = _RANK_LEVEL.get(self.taxonomy.rank(cur), -1)
            if lvl >= 0:
                return lvl
            p = self.taxonomy.parent(cur)
            if not p or p == cur:
                return 99
            cur = p
        return 99

    def _diversity_boost_for_rank(self, taxid: str, diversity_boosts: Dict[str, float]) -> float:
        """Sum the per-tier diversity boosts that apply when the walk is considering
        descent into *taxid*.

        The class-tier boost (the original single-scalar mechanism) applies at every
        step, unchanged -- this is the backward-compatibility anchor: with genus/family/
        order boosts at 0.0, this reduces exactly to the old `+ diversity_boost` behavior.
        The newer genus/family/order tiers apply only when *taxid*'s effective rank is at
        that tier or finer, e.g. the order-tier boost also suppresses descent into family/
        genus/species-rank nodes (order-level ambiguity implies everything finer than
        order is at least as uncertain) -- not uniformly at every rank the way a single
        flat scalar would.
        """
        total = diversity_boosts.get("class", 0.0)
        order_b = diversity_boosts.get("order", 0.0)
        family_b = diversity_boosts.get("family", 0.0)
        genus_b = diversity_boosts.get("genus", 0.0)
        if order_b or family_b or genus_b:
            level = self._effective_rank_level(taxid)
            if order_b and level <= _HIT_DIVERSITY_ORDER_LEVEL_CUTOFF:
                total += order_b
            if family_b and level <= _HIT_DIVERSITY_FAMILY_LEVEL_CUTOFF:
                total += family_b
            if genus_b and level <= _HIT_DIVERSITY_GENUS_LEVEL_CUTOFF:
                total += genus_b
        return total

    def _base_score(self, h: Hit, max_bits: float, em_support: Optional[Dict[Tuple[str, str], float]] = None, sample_id: str = "", anc_cache: Optional[Dict[str, List[str]]] = None, is_ancient: bool = False) -> float:
        uq_factor = h.uniqueness_weight
        bits_factor = clamp((h.bitscore * uq_factor * h.barcode_weight) / max(max_bits, 1.0))
        qcov = h.query_coverage
        qcov_factor = 1.0 if qcov is None else clamp(qcov)
        pident = self._damage_corrected_pident(h) if is_ancient else h.pident
        id_factor = clamp(pident / 100.0)
        len_factor = clamp(math.sqrt(max(h.aln_len, 0) / 80.0))
        read_len_factor = 1.0
        if h.qlen:
            # Long enough ancient reads are useful, but do not make longer modern-ish reads dominate.
            read_len_factor = clamp(math.sqrt(max(h.qlen, 0) / 70.0), 0.15, 1.35)
        eps = 1e-9
        score = (bits_factor + eps) ** self._w_bitscore
        score *= (qcov_factor + eps) ** self._w_qcov
        score *= (id_factor + eps) ** self._w_identity
        score *= (len_factor + eps) ** self._w_aln_len
        score *= (read_len_factor + eps) ** self._w_read_len
        score *= self._absolute_quality_factor(pident, qcov, h.bitscore)
        if self._w_regional:
            score *= self._regional_prior(h) ** self._w_regional
        if self._w_database:
            score *= self._database_prior(h) ** self._w_database
        # EM prior: multiply by sample-level support for this taxon (normalized)
        if em_support and sample_id and self._w_em > 0:
            ancs = anc_cache[h.taxid] if anc_cache else self.taxonomy.ancestors(h.taxid, include_self=True)
            lineage_support = max(
                (em_support.get((sample_id, anc), 0.0) for anc in ancs),
                default=0.0,
            )
            # Soft prior: scale from 1.0 (no support) to 2.0 (strong support).
            # We use log(1 + support) to avoid runaway feedback on already dominant taxa.
            em_factor = 1.0 + math.log1p(max(lineage_support, 0.0)) * 0.25
            score *= em_factor ** self._w_em
        # Per-taxon damage-likelihood scoring [experimental, off by default]. Guarded
        # on the stash being populated (only true inside an active EM re-classification
        # pass, see classify_groups_with_em) so the added cost with the weight at its
        # default of 0.0 is a single float comparison and the result is bit-identical
        # to today's.
        if self._taxon_damage_likelihood_weight > 0.0 and self._taxon_damage_rates is not None:
            llr = self._taxon_damage_log_lr(h, sample_id, anc_cache)
            if llr != 0.0:
                score *= math.exp(self._taxon_damage_likelihood_weight * llr)
        return score

    def _candidate_hits(self, hits: List[Hit], is_ancient: bool = False) -> List[Hit]:
        passed = [h for h in hits if self._hit_passes(h)]
        if not passed:
            return []
        passed.sort(key=lambda x: x.bitscore, reverse=True)
        # rank_score is the score used for EVERY threshold/tie-break comparison in
        # this function (top-level top_bitscore_fraction filter AND the genus
        # soft-cap tie-break below) -- both must use the SAME score, or a hit that
        # the top-level filter rescues via damage-adjustment can still be dropped
        # moments later by the genus tie-break comparing against raw bitscore.
        # Concretely: true species X (raw bitscore suppressed by real terminal
        # C->T/G->A damage, adjusted score clears the top-level threshold) sharing
        # a genus with an undamaged sister species Y that scores higher on RAW
        # bitscore -- X would incorrectly lose to Y at the genus soft-cap even
        # though the top-level filter had just confirmed X as a genuine candidate,
        # producing a confidently wrong species call instead of the correct
        # genus-level LCA pull (2026-07 audit finding).
        if is_ancient:
            # Use damage-adjusted bitscores for threshold computation so that hits
            # whose raw bitscore is suppressed only by terminal C→T/G→A damage
            # mismatches are not excluded from the candidate set.  The adjusted score
            # is used for filtering only; downstream scoring still uses raw bitscore.
            rank_score = {id(h): self._damage_adjusted_bitscore(h) for h in passed}
            max_bits = max(rank_score.values())
            threshold = max_bits * self._top_bitscore_frac
            candidates = [h for h in passed if rank_score[id(h)] >= threshold]
        else:
            rank_score = {id(h): h.bitscore for h in passed}
            max_bits = passed[0].bitscore
            threshold = max_bits * self._top_bitscore_frac
            candidates = [h for h in passed if h.bitscore >= threshold]
        if self._max_hits_per_taxon > 0:
            per_taxon: Dict[str, int] = {}
            deduped = []
            for h in candidates:
                n = per_taxon.get(h.taxid, 0)
                if n < self._max_hits_per_taxon:
                    deduped.append(h)
                    per_taxon[h.taxid] = n + 1
            candidates = deduped
        # Genus-level cap: collapse species-level hits from the same genus.
        # Hard cap: at most max_hits_per_genus representatives per genus (prevents
        # NT-abundance bias from genera with 100s of sequences, e.g. 14 Epinephelus spp.).
        # Soft tie-break (genus_soft_cap_tbf=True, default): hits that score within
        # top_bitscore_frac% of the best hit in the same genus bypass the hard cap.
        # This resolves near-identical sister pairs (e.g. B. amyloliquefaciens vs
        # B. velezensis) to their common genus via LCA rather than arbitrarily picking one.
        # At species-discriminating loci the sister falls below the tbf threshold and is
        # excluded normally, so genuine species-level assignments are preserved.
        if self._max_hits_per_genus > 0:
            # First pass: find the best rank_score within each genus (same score
            # basis as the top-level filter above -- damage-adjusted for ancient
            # reads, raw otherwise -- see the note at the top of this function).
            genus_best_bits: Dict[str, float] = {}
            for h in candidates:
                genus = self._genus_ancestor(h.taxid)
                score = rank_score[id(h)]
                if genus not in genus_best_bits or score > genus_best_bits[genus]:
                    genus_best_bits[genus] = score
            per_genus: Dict[str, int] = {}
            genus_deduped = []
            for h in candidates:
                genus = self._genus_ancestor(h.taxid)
                n = per_genus.get(genus, 0)
                within_hard_cap = n < self._max_hits_per_genus
                # Soft tie-break: admit hits tied with the genus best even past the hard cap
                within_genus_tbf = (
                    self._genus_soft_cap_tbf
                    and rank_score[id(h)] >= genus_best_bits[genus] * self._top_bitscore_frac
                )
                if within_hard_cap or within_genus_tbf:
                    genus_deduped.append(h)
                    per_genus[genus] = n + 1
            candidates = genus_deduped
        # Family-level cap: collapse (already genus-collapsed) hits from the same family.
        # Hard cap: at most max_hits_per_family representatives per family. The genus cap
        # above only helps when ONE genus is over-represented; it does nothing when MANY
        # DIFFERENT genera in the same family each contribute their own (already
        # genus-collapsed) hit -- e.g. a monotypic genus sitting next to a species-rich
        # sister tribe spanning hundreds of genera, none individually capped but
        # collectively outweighing the monotypic genus's signal once every hit's lineage
        # support is pooled at their shared family ancestor.
        # Soft tie-break (family_soft_cap_tbf=True, default): same rationale as the genus
        # tie-break, one rank up -- hits that score within top_bitscore_frac% of the best
        # hit in the same family bypass the hard cap, so genuinely tied sister genera still
        # reach LCA scoring and resolve to their common family rather than one being
        # arbitrarily dropped. Off by default (max_hits_per_family=0); opt in explicitly.
        if self._max_hits_per_family > 0:
            family_best_bits: Dict[str, float] = {}
            for h in candidates:
                family = self._family_ancestor(h.taxid)
                score = rank_score[id(h)]
                if family not in family_best_bits or score > family_best_bits[family]:
                    family_best_bits[family] = score
            per_family: Dict[str, int] = {}
            family_deduped = []
            for h in candidates:
                family = self._family_ancestor(h.taxid)
                # Kingdom gate: a family whose kingdom isn't in family_cap_kingdoms
                # bypasses the cap entirely -- its hits always survive, regardless of
                # count or score. See family_cap_kingdoms's own comment for why (the
                # Megaloceros/Cervidae regression this closes).
                if not self._family_in_cap_scope(family):
                    family_deduped.append(h)
                    continue
                n = per_family.get(family, 0)
                within_hard_cap = n < self._max_hits_per_family
                # Soft tie-break: admit hits tied with the family best even past the hard cap.
                # Uses family_soft_cap_tbf_fraction (own, stricter threshold), NOT
                # top_bitscore_frac -- see that field's own comment for why the two must
                # be decoupled.
                within_family_tbf = (
                    self._family_soft_cap_tbf
                    and rank_score[id(h)] >= family_best_bits[family] * self._family_soft_cap_tbf_fraction
                )
                if within_hard_cap or within_family_tbf:
                    family_deduped.append(h)
                    per_family[family] = n + 1
            candidates = family_deduped
        return candidates[:self._max_hits_per_read]

    def _family_in_cap_scope(self, family_taxid: str) -> bool:
        """Return True if *family_taxid*'s kingdom is in family_cap_kingdoms (cached)."""
        cached = self._family_kingdom_in_scope_cache.get(family_taxid)
        if cached is not None:
            return cached
        result = _taxon_kingdom(family_taxid, self.taxonomy) in self._family_cap_kingdoms
        self._family_kingdom_in_scope_cache[family_taxid] = result
        return result

    def _score_hits(self, hits: List[Hit], em_support: Optional[Dict[Tuple[str, str], float]] = None, sample_id: str = "", is_ancient: bool = False) -> Tuple[List[float], Dict[str, List[str]]]:
        if not hits:
            return [], {}
        max_bits = max(h.bitscore for h in hits)
        # Precompute ancestors once per unique taxid to avoid redundant cache lookups
        anc_map: Dict[str, List[str]] = {}
        for h in hits:
            if h.taxid not in anc_map:
                anc_map[h.taxid] = self.taxonomy.ancestors(h.taxid, include_self=True)
        # Use a list instead of dict — keys are 0..n-1 so list indexing is faster.
        base: List[float] = [self._base_score(h, max_bits, em_support=em_support, sample_id=sample_id, anc_cache=anc_map, is_ancient=is_ancient) for h in hits]
        total = sum(base) or 1.0
        # Group base scores by taxid before propagating to ancestors.
        # Same numeric result as the per-hit loop, but O(unique_taxids × lineage)
        # instead of O(all_hits × lineage) — a large win when many hits share a taxid.
        base_by_taxid: Dict[str, float] = {}
        for i, h in enumerate(hits):
            base_by_taxid[h.taxid] = base_by_taxid.get(h.taxid, 0.0) + base[i]
        lineage_support: Dict[str, float] = {}
        for taxid, bscore in base_by_taxid.items():
            for anc in anc_map[taxid]:
                lineage_support[anc] = lineage_support.get(anc, 0.0) + bscore
        coherence_w = self._w_coherence
        isolated_penalty = self._w_isolated
        # Precompute normalised support to avoid per-hit divisions inside max().
        support_norm: Dict[str, float] = {anc: v / total for anc, v in lineage_support.items()}
        # Coherence and parent_share are taxid-level properties — compute once per unique
        # taxid rather than once per hit.  With cap40 data and many duplicate-taxid hits,
        # this can reduce the coherence loop by 10-20x.
        coh_by_taxid: Dict[str, float] = {}
        parent_share_by_taxid: Dict[str, float] = {}
        for taxid, ancs in anc_map.items():
            informative = ancs[2:] if len(ancs) > 2 else ancs
            coh_by_taxid[taxid] = max([support_norm.get(a, 0.0) for a in informative]) if informative else 1.0
            parent = self.taxonomy.parent(taxid)
            parent_share_by_taxid[taxid] = support_norm.get(parent, 0.0) if parent else 1.0
        multi_hit = len(hits) > 1
        penalty_factor = max(0.05, 1.0 - isolated_penalty)

        # Cross-clade suppression: hits whose LCA with the plurality-winner taxid is at or
        # above the cross_clade_rank_threshold receive a graduated suppression factor.
        # Using the plurality winner (highest total base score) rather than the single
        # best-bitscore hit avoids penalising e.g. bovids when the single best hit is a
        # dolphin at marginally higher bitscore.
        # Graduated mode: factor scales continuously with phylogenetic distance:
        #   ≤ family (11)  → 1.00 (no penalty)
        #   ≤ order  (16)  → 0.60 (mild: cross-order within same class)
        #   ≤ class  (20)  → 0.25 (moderate: e.g. mammal vs reptile)
        #   ≤ phylum (23)  → 0.08 (strong: e.g. mammal vs fish in Chordata)
        #   above          → 0.02 (near-zero: cross-kingdom)
        ref_taxid = max(base_by_taxid, key=lambda t: base_by_taxid[t])
        ref_anc_set: frozenset = frozenset(anc_map[ref_taxid])
        cross_clade_weight_by_taxid: Dict[str, float] = {}
        for taxid, ancs in anc_map.items():
            if taxid == ref_taxid:
                cross_clade_weight_by_taxid[taxid] = 1.0
                continue
            # LCA = deepest ancestor shared with the plurality-winner (ancs is root-first, leaf-last)
            lca_txid = next((t for t in reversed(ancs) if t in ref_anc_set), None)
            if lca_txid is None:
                cross_clade_weight_by_taxid[taxid] = self._graduated_cross_clade_factor(99)
                continue
            # Walk up from lca_txid until we find a named Linnean rank.
            cur = lca_txid
            lca_level = -1
            for _ in range(20):
                lvl = _RANK_LEVEL.get(self.taxonomy.rank(cur), -1)
                if lvl >= 0:
                    lca_level = lvl
                    break
                p = self.taxonomy.parent(cur)
                if not p or p == cur:
                    lca_level = 99
                    break
                cur = p
            cross_clade_weight_by_taxid[taxid] = self._graduated_cross_clade_factor(lca_level)

        scores: List[float] = []
        for i, h in enumerate(hits):
            coh = coh_by_taxid[h.taxid]
            score = base[i] * ((0.5 + 0.5 * coh) ** coherence_w)
            if parent_share_by_taxid[h.taxid] < 0.25 and multi_hit:
                score *= penalty_factor
            score *= cross_clade_weight_by_taxid.get(h.taxid, 1.0)
            scores.append(score)
        return scores, anc_map

    def _node_support(self, hits: List[Hit], scores: List[float], anc_map: Optional[Dict[str, List[str]]] = None) -> Tuple[Dict[str, float], float]:
        node: Dict[str, float] = {}
        total = sum(scores) or 0.0
        if anc_map is None:
            anc_map = {}
            for h in hits:
                if h.taxid not in anc_map:
                    anc_map[h.taxid] = self.taxonomy.ancestors(h.taxid, include_self=True)
        # Group scores by taxid first, then propagate once per unique taxid.
        score_by_taxid: Dict[str, float] = {}
        for i, h in enumerate(hits):
            score_by_taxid[h.taxid] = score_by_taxid.get(h.taxid, 0.0) + scores[i]
        if self._family_diversity_dampening_alpha >= 1.0 and self._subfamily_diversity_dampening_alpha >= 1.0:
            # Fast path: mathematically identical to the original plain-sum behaviour.
            # Both dampening tiers must be at their no-op default for this shortcut to be
            # valid -- either one alone being <1.0 needs the full path below.
            for taxid, s in score_by_taxid.items():
                for anc in anc_map[taxid]:
                    node[anc] = node.get(anc, 0.0) + s
            return node, total
        # Item 22 exploration (2026-09-15): first compute the exact same plain-sum propagation
        # as the alpha=1.0 fast path above -- this is the correct base for EVERY node, including
        # family ranks. Dampening then SURGICALLY REPLACES (never adds to) only the specific
        # node[[family_taxid]] entries for in-scope, multi-genus families, leaving every other
        # ancestor -- finer (genus/species) AND coarser (order/class/kingdom/root) -- untouched.
        #
        # Two earlier, broken designs were tried and rejected against real Phase 14 WEurope data
        # before landing on this one (kept here so the reasoning isn't lost):
        # 1. Dampening every ancestor at-or-above family: caused calls to regress all the way to
        #    "root"/a near-useless superorder like "Boreoeutheria" instead of a reasonable
        #    conservative call, because it broke the invariant that `_walk_tree()`'s posterior/
        #    margin thresholds implicitly rely on: node_support summed across ANY node's children
        #    (all the way up to root) must equal `total` exactly when nothing is being
        #    down-weighted globally. Dampening a coarser ancestor's total removes real mass from
        #    the tree without a matching change to `total`, so an otherwise-unambiguous read's
        #    very first root-level threshold check could fail.
        # 2. Propagating a dampened PER-FAMILY total upward to coarser ancestors (instead of each
        #    individual taxid's raw score): same underlying problem -- still breaks the
        #    root-mass-equals-total invariant, just one level removed.
        # This version breaks neither: node[root]/node[order]/etc. are always the full, undamped
        # sum (identical to alpha=1.0), so a read's ability to descend AT ALL is completely
        # unaffected by dampening. Only the specific comparison `_walk_tree()` makes BETWEEN
        # sibling families (e.g. Cervidae's node value vs Bovidae's, as children of their shared
        # parent) is rebalanced.
        for taxid, s in score_by_taxid.items():
            for anc in anc_map[taxid]:
                node[anc] = node.get(anc, 0.0) + s
        if self._family_diversity_dampening_alpha < 1.0:
            alpha = self._family_diversity_dampening_alpha
            family_genus_scores: Dict[str, Dict[str, float]] = {}
            fam_in_scope_cache: Dict[str, bool] = {}
            for taxid, s in score_by_taxid.items():
                fam = self._family_ancestor(taxid)
                if fam not in anc_map[taxid]:
                    continue  # no recognized family rank in this lineage -- nothing to dampen
                in_scope = fam_in_scope_cache.get(fam)
                if in_scope is None:
                    in_scope = _taxon_kingdom(fam, self.taxonomy) in self._family_dampening_kingdoms
                    fam_in_scope_cache[fam] = in_scope
                if not in_scope:
                    continue
                genus = self._genus_ancestor(taxid)
                bucket = family_genus_scores.setdefault(fam, {})
                bucket[genus] = bucket.get(genus, 0.0) + s
            for fam, genus_scores in family_genus_scores.items():
                if len(genus_scores) < 2:
                    continue  # only one genus contributing -- plain sum already correct, no-op
                sorted_scores = sorted(genus_scores.values(), reverse=True)
                node[fam] = sorted_scores[0] + alpha * sum(sorted_scores[1:])
        if self._subfamily_diversity_dampening_alpha < 1.0:
            # Mirrors the family-tier block above exactly, one rank deeper (2026-09-16, the
            # Muntiacinae/Cervinae-within-Cervidae follow-up). Uses the SAME raw score_by_taxid
            # grouping as the family-tier block, not its (already-rewritten) node[fam] output --
            # keeps the two tiers independent/composable, since they only ever write DIFFERENT
            # node keys (a subfamily taxid is never also a family taxid) and neither depends on
            # the other's result. Only in-lineage taxa with a real subfamily-rank ancestor
            # participate (_subfamily_ancestor returns None otherwise) -- most non-Cervidae-like
            # families have no subfamily subdivision at all and are correctly untouched.
            sf_alpha = self._subfamily_diversity_dampening_alpha
            subfamily_genus_scores: Dict[str, Dict[str, float]] = {}
            sf_in_scope_cache: Dict[str, bool] = {}
            for taxid, s in score_by_taxid.items():
                subfam = self._subfamily_ancestor(taxid)
                if subfam is None or subfam not in anc_map[taxid]:
                    continue  # no subfamily rank in this lineage -- nothing to dampen
                in_scope = sf_in_scope_cache.get(subfam)
                if in_scope is None:
                    in_scope = _taxon_kingdom(subfam, self.taxonomy) in self._subfamily_dampening_kingdoms
                    sf_in_scope_cache[subfam] = in_scope
                if not in_scope:
                    continue
                genus = self._genus_ancestor(taxid)
                bucket = subfamily_genus_scores.setdefault(subfam, {})
                bucket[genus] = bucket.get(genus, 0.0) + s
            for subfam, genus_scores in subfamily_genus_scores.items():
                if len(genus_scores) < 2:
                    continue  # only one genus contributing -- plain sum already correct, no-op
                sorted_scores = sorted(genus_scores.values(), reverse=True)
                node[subfam] = sorted_scores[0] + sf_alpha * sum(sorted_scores[1:])
        return node, total

    def _threshold_for_rank(self, rank: str) -> float:
        return self._rank_thresholds.get(rank.replace(" ", "_"), self._min_node_posterior)

    def _walk_tree(self, node_support: Dict[str, float], total: float, diversity_boosts: Optional[Dict[str, float]] = None) -> Tuple[str, float, str, float, str]:
        margin_min = self._min_posterior_margin
        diversity_boosts = diversity_boosts or {}
        root = self.taxonomy.root_taxid if self.taxonomy.root_taxid in self.taxonomy.taxa else next(iter(self.taxonomy.taxa))
        cur = root
        reason_bits: List[str] = []
        while True:
            children = [c for c in self.taxonomy.taxa.get(cur).children if node_support.get(c, 0.0) > 0] if cur in self.taxonomy.taxa else []
            if not children:
                break
            ranked = sorted(children, key=lambda c: node_support.get(c, 0.0), reverse=True)
            best = ranked[0]
            best_post = node_support.get(best, 0.0) / total if total else 0.0
            second = ranked[1] if len(ranked) > 1 else ""
            second_post = node_support.get(second, 0.0) / total if second and total else 0.0
            margin = best_post - second_post
            thresh = self._threshold_for_rank(self.taxonomy.rank(best)) + self._diversity_boost_for_rank(best, diversity_boosts)
            if best_post >= thresh and margin >= margin_min:
                cur = best
                reason_bits.append(f"descended to {self.taxonomy.name(cur)} ({best_post:.3f}; margin {margin:.3f})")
            else:
                reason_bits.append(
                    f"stopped above {self.taxonomy.name(best)}: posterior {best_post:.3f}, margin {margin:.3f}, threshold {thresh:.3f}"
                )
                break
        post = node_support.get(cur, 0.0) / total if total else 0.0
        sec, sec_post = self._second_path_info(cur, node_support, total)
        return cur, post, sec, sec_post, "; ".join(reason_bits)

    def _second_path_info(self, taxid: str, node_support: Dict[str, float], total: float) -> Tuple[str, float]:
        """Return (runner-up sibling taxid, its posterior) for *taxid*'s parent node."""
        parent = self.taxonomy.parent(taxid)
        siblings = [c for c in self.taxonomy.taxa.get(parent, self.taxonomy.taxa.get(taxid)).children
                    if c != taxid and node_support.get(c, 0.0) > 0] if parent in self.taxonomy.taxa else []
        if not siblings:
            return "", 0.0
        sec = max(siblings, key=lambda c: node_support.get(c, 0.0))
        return sec, (node_support.get(sec, 0.0) / total if total else 0.0)

    def _length_pullup_factor(self, read_len: Optional[float]) -> float:
        """Return the multiplier applied to an entropy-pullup threshold for a
        read of *read_len* bp. 1.0 (no adjustment) when length_pullup_alpha=0.0
        (default), read_len is unknown, or read_len is at/above
        length_pullup_reference_bp. Below the reference length, scales down
        linearly to (1 - length_pullup_alpha) at read_len=0, clamped so alpha=1.0
        is the most aggressive setting possible (thresholds never go negative).
        """
        if self._length_pullup_alpha <= 0.0 or read_len is None or read_len < 0:
            return 1.0
        ref = self._length_pullup_reference_bp
        if ref <= 0 or read_len >= ref:
            return 1.0
        shortfall_frac = (ref - read_len) / ref  # in (0, 1]
        return 1.0 - min(1.0, self._length_pullup_alpha) * shortfall_frac

    def _entropy_threshold_for_rank(
        self, rank: str, read_len: Optional[float] = None,
    ) -> Optional[float]:
        base = {
            "species": self._max_entropy_species,
            "genus": self._max_entropy_genus,
            "family": self._max_entropy_family,
            "order": self._max_entropy_order,
        }.get(rank)
        if base is None:
            return None
        return base * self._length_pullup_factor(read_len)

    def _entropy_pool_key(self, taxid: str) -> str:
        """Return the species-rank ancestor of *taxid* for entropy pooling, or
        *taxid* itself if no species rank exists in its lineage (e.g. a hit
        landing directly on a genus/family-rank taxon)."""
        sp = self.taxonomy.ranked_ancestor(taxid, ["species"])
        return sp if sp else taxid

    def _apply_entropy_pullup(
        self, assigned: str, rank: str, ent: float, read_len: Optional[float] = None,
    ) -> Tuple[str, str, bool]:
        """Pull the call up to the parent rank when the accepted rank's own hit-
        distribution entropy exceeds its threshold (repeating until the new
        rank's threshold clears, or the rank has no configured threshold, e.g.
        tribe/superorder -- those are left as-is, matching the pre-existing
        per-rank threshold set used by the (formerly cosmetic) high_entropy_*
        status tags).

        Rationale: high entropy at a rank means the read's evidence is spread
        thinly across multiple sibling taxa at that rank (e.g. several
        congeneric species/genera scoring similarly) -- confidently naming one
        specific sibling is less defensible than reporting the shared ancestor
        both/all of them agree on.

        *read_len*, when length_pullup_alpha > 0, continuously tightens each
        rank's threshold for shorter reads (see _length_pullup_factor) -- a
        no-op at the default alpha=0.0.
        """
        original = assigned
        seen: Set[str] = set()
        while True:
            thresh = self._entropy_threshold_for_rank(rank, read_len)
            if thresh is None or ent <= thresh:
                break
            if assigned in seen:
                break  # defensive: never loop on a taxonomy cycle
            seen.add(assigned)
            parent = self.taxonomy.parent(assigned)
            if not parent or parent == assigned:
                break
            assigned = parent
            rank = self.taxonomy.rank(assigned)
        return assigned, rank, assigned != original

    # Ranks at or above family are considered "discordant" for chimera detection.
    _DISCORDANT_RANKS: Set[str] = {
        "superkingdom", "kingdom", "phylum", "class", "order", "family",
    }

    def _detect_chimeric_segments(
        self,
        candidates: List[Hit],
        min_segment_len: int = 15,
        max_overlap_fraction: float = 0.30,
        bitscore_frac: float = 0.80,
    ) -> Optional[str]:
        """Return a status tag if top hits cover discordant, non-overlapping query segments.

        Chimeric reads arise from ligation artefacts: the 5' portion of a read maps
        confidently to taxon A while the 3' portion maps to an unrelated taxon B.
        BLAST reports these as separate hits with different qstart/qend ranges.

        Detection criteria (all must hold):
        - At least two top-scoring hits (bitscore ≥ bitscore_frac * max) have qstart/qend.
        - Their query intervals overlap by ≤ max_overlap_fraction of the shorter interval.
        - Each segment is ≥ min_segment_len bp.
        - Their LCA in the taxonomy tree is at family rank or above (truly discordant).

        Returns a string like "chimeric_segments:1-30(Homo sapiens)/35-65(Ursus arctos)@family"
        or None if no chimeric pattern is detected.
        """
        if not candidates:
            return None

        max_bits = candidates[0].bitscore  # already sorted by bitscore desc
        threshold = max_bits * bitscore_frac
        # Deduplicate by taxid: keep the hit with the widest query span per taxid.
        # Hits from the same taxon are never discordant, so only one representative
        # per taxid is needed.  This reduces O(n_hits²) to O(n_taxa²).
        best_per_taxid: Dict[str, Hit] = {}
        for h in candidates:
            if h.bitscore < threshold or h.qstart is None or h.qend is None:
                continue
            span = abs(h.qend - h.qstart)
            prev = best_per_taxid.get(h.taxid)
            if prev is None or span > abs(prev.qend - prev.qstart):  # type: ignore[operator]
                best_per_taxid[h.taxid] = h
        top = list(best_per_taxid.values())[:50]  # hard cap — one rep/taxon is enough
        if len(top) < 2:
            return None

        for i, ha in enumerate(top):
            a0 = min(ha.qstart, ha.qend)
            a1 = max(ha.qstart, ha.qend)
            len_a = a1 - a0 + 1
            if len_a < min_segment_len:
                continue
            for hb in top[i + 1:]:
                if hb.taxid == ha.taxid:
                    continue
                b0 = min(hb.qstart, hb.qend)
                b1 = max(hb.qstart, hb.qend)
                len_b = b1 - b0 + 1
                if len_b < min_segment_len:
                    continue
                overlap = max(0, min(a1, b1) - max(a0, b0) + 1)
                if overlap / min(len_a, len_b) > max_overlap_fraction:
                    continue  # segments overlap too much — not separate regions
                lca = self.taxonomy.lca([ha.taxid, hb.taxid]) or "0"
                lca_rank = self.taxonomy.rank(lca)
                if lca_rank not in self._DISCORDANT_RANKS:
                    continue  # same genus/species level disagreement, not a chimera
                name_a = self.taxonomy.name(ha.taxid)
                name_b = self.taxonomy.name(hb.taxid)
                return f"chimeric_segments:{a0}-{a1}({name_a})/{b0}-{b1}({name_b})@{lca_rank}"
        return None

    def _hit_details(self, hits: List[Hit], scores: List[float], max_hits: int) -> str:
        total = sum(scores) or 1.0
        rows = []
        for i, h in enumerate(hits[:max_hits]):
            interval = h.subject_interval
            # Per-hit damage if qseq/sseq available
            ct, ga, dmg = (0.0, 0.0, 0.0)
            if h.qseq and h.sseq:
                ct, ga, dmg = compute_read_damage(h.qseq, h.sseq, strand=h.sstrand or "plus")
            rows.append({
                "subject_id": h.subject_id,
                "subject_name": h.subject_name or "",
                "taxid": h.taxid,
                "taxon_name": self.taxonomy.name(h.taxid),
                "rank": self.taxonomy.rank(h.taxid),
                "bitscore": h.bitscore,
                "pident": h.pident,
                "evalue": h.evalue,
                "aln_len": h.aln_len,
                "mismatch": h.mismatch,
                "gapopen": h.gapopen,
                "qstart": h.qstart,
                "qend": h.qend,
                "qlen": h.qlen,
                "qcov": h.query_coverage,
                "sstart": h.sstart,
                "send": h.send,
                "slen": h.slen,
                "sstrand": h.sstrand or "",
                "qseq": h.qseq or "",
                "sseq": h.sseq or "",
                "btop": h.btop or "",
                "subject_interval": list(interval) if interval else None,
                "hit_weight": scores[i],
                "hit_posterior": scores[i] / total,
                "damage_ct_5p": round(ct, 4),
                "damage_ga_3p": round(ga, 4),
                "damage_score": round(dmg, 4),
            })
        return json.dumps(rows, ensure_ascii=False, separators=(",", ":"))

    def classify_read(
        self,
        read_id: str,
        hits: List[Hit],
        sample_id: str = "sample",
        sequence: str = "",
        em_support: Optional[Dict[Tuple[str, str], float]] = None,
        em_refined: bool = False,
        locus_diversity: Optional[Dict[Tuple[str, str], Set[str]]] = None,
    ) -> ReadAssignment:
        n_raw = len(hits)
        # Apply uniqueness and barcode weights before candidate filtering (weights don't
        # affect candidate selection — that still uses raw bitscore — only scoring).
        self._apply_uniqueness_weights(hits)
        self._apply_barcode_weights(hits, locus_diversity=locus_diversity, sample_id=sample_id)
        # Determine antiquity before candidate filtering so that damage-adjusted
        # bitscores can be used to widen the candidate set for ancient reads.
        # _ancient_samples may be pre-populated for a sample before its first read
        # even reaches this method -- see classify_groups_with_em()'s udg_treatment
        # "full" override, which forces this branch True regardless of measured
        # mean_damage_score.
        is_ancient = (
            self._damage_mode == "ancient"
            or (self._damage_mode == "auto" and sample_id in self._ancient_samples)
        )
        candidates = self._candidate_hits(hits, is_ancient=is_ancient)
        max_detail_hits = self._max_detail_hits
        if not candidates:
            read_len = len(sequence) if sequence else (hits[0].qlen if hits else None)
            # Surface the best RAW hit's fields (the one _hit_passes() rejected, or the
            # top of an empty-after-threshold set) even though no candidate survived --
            # without this, best_bitscore/best_pident/best_qcov/best_aln_len silently
            # stayed at their dataclass zero/None defaults for EVERY no-candidate-hits
            # read, indistinguishable from "this read never aligned at all" and making
            # any downstream "which threshold caused this rejection" analysis (e.g.
            # read_fate.hit_filter_reason_breakdown_from_tsv) always see 0.0/None and
            # misreport every such read as failing the same (lowest) threshold.
            best_raw = max(hits, key=lambda h: h.bitscore) if hits else None
            # n_raw == 0 means this read never had a single raw alignment block at
            # all -- distinct from n_raw > 0 (it aligned, but nothing survived the
            # candidate filters). Read-fate ledger plan Part 3, Gap A: without this
            # split, a genuinely never-aligned read is indistinguishable from one
            # that aligned but failed every threshold, which matters for anyone
            # diagnosing why a read has no taxon.
            _hit_filter_reason = ""
            _hit_filter_breakdown = ""
            if n_raw == 0:
                _no_cand_status = "unclassified:no_alignment"
                _no_cand_reason = "Read had zero LAST alignment blocks."
            else:
                _no_cand_status = "unclassified:no_candidate_hits"
                _no_cand_reason = "No hits passed minimal junk filters or mapped to known taxonomy."
                # Exact reason, not the post-hoc read_fate._hit_filter_reason()
                # approximation -- single source of truth with _hit_passes()
                # itself (Gap B, plan Part 3).
                _hit_filter_reason = self._hit_reject_reason(best_raw) if best_raw else ""
                _hit_filter_breakdown = _format_hit_filter_breakdown(
                    Counter(self._hit_reject_reason(h) for h in hits)
                )
            return ReadAssignment(
                read_id=read_id,
                sample_id=sample_id,
                assigned_taxid="0",
                assigned_name="unclassified",
                assigned_rank="no rank",
                posterior=0.0,
                entropy=0.0,
                status=_no_cand_status,
                reason=_no_cand_reason,
                n_hits_raw=n_raw,
                n_hits_used=0,
                best_hit_taxid=best_raw.taxid if best_raw else "",
                best_hit_name=self.taxonomy.name(best_raw.taxid) if best_raw else "",
                best_bitscore=best_raw.bitscore if best_raw else 0.0,
                best_pident=best_raw.pident if best_raw else 0.0,
                best_evalue=best_raw.evalue if best_raw else 0.0,
                best_qcov=best_raw.query_coverage if best_raw else None,
                best_subject_id=best_raw.subject_id if best_raw else "",
                best_subject_name=(best_raw.subject_name or "") if best_raw else "",
                best_aln_len=best_raw.aln_len if best_raw else 0,
                best_qstart=best_raw.qstart if best_raw else None,
                best_qend=best_raw.qend if best_raw else None,
                best_sstart=best_raw.sstart if best_raw else None,
                best_send=best_raw.send if best_raw else None,
                best_slen=best_raw.slen if best_raw else None,
                read_len=read_len,
                read_sequence=sequence,
                lca_taxid="",
                lca_name="",
                hit_filter_reason=_hit_filter_reason,
                hit_filter_breakdown=_hit_filter_breakdown,
            )
        candidates.sort(key=lambda h: h.bitscore, reverse=True)
        scores, anc_map = self._score_hits(candidates, em_support=em_support, sample_id=sample_id, is_ancient=is_ancient)
        node_support, total = self._node_support(candidates, scores, anc_map=anc_map)
        diversity_boosts = self._compute_diversity_boosts(anc_map)
        assigned, post, sec, sec_post, reason = self._walk_tree(node_support, total, diversity_boosts=diversity_boosts)
        leaf_probs: Dict[str, float] = {}
        for i, h in enumerate(candidates):
            key = self._entropy_pool_key(h.taxid) if self._entropy_pool_by_species else h.taxid
            leaf_probs[key] = leaf_probs.get(key, 0.0) + scores[i]
        probs = [v / total for v in leaf_probs.values()] if total else []
        ent = entropy(probs)
        unique_taxids = list(anc_map)  # anc_map keys are already unique taxids
        lca = self.taxonomy.lca(unique_taxids) or "0"
        status = "assigned"
        if len({self.taxonomy.ranked_ancestor(t, ["class", "order", "family"]) or t for t in unique_taxids}) > 1:
            status += ";conflicted_cross_clade"
        rank = self.taxonomy.rank(assigned)
        original_rank = rank
        if rank == "species" and ent > self._max_entropy_species:
            status += ";high_entropy_species"
        if rank == "genus" and ent > self._max_entropy_genus:
            status += ";high_entropy_genus"
        if rank == "family" and ent > self._max_entropy_family:
            status += ";high_entropy_family"
        if rank == "order" and ent > self._max_entropy_order:
            status += ";high_entropy_order"
        best = candidates[0]
        read_len = len(sequence) if sequence else best.qlen
        # Act on the high-entropy signal instead of only tagging it: when the read's
        # evidence is too spread across sibling taxa to trust the accepted rank,
        # pull the call up to the (safer) parent rank rather than confidently
        # naming one specific sister taxon out of several similarly-scoring ones.
        # read_len feeds the opt-in length-weighted tightening (see
        # _length_pullup_factor) -- a no-op at the default length_pullup_alpha=0.0.
        if self._entropy_pullup_enabled:
            assigned, rank, pulled_up = self._apply_entropy_pullup(assigned, rank, ent, read_len)
            if pulled_up:
                post = node_support.get(assigned, 0.0) / total if total else 0.0
                sec, sec_post = self._second_path_info(assigned, node_support, total)
                status += f";entropy_pullup:{original_rank}->{rank}"
        chimera_tag = self._detect_chimeric_segments(candidates)
        if chimera_tag:
            status += f";{chimera_tag}"
        if em_refined:
            status += ";em_refined"
        # Compute aDNA damage from best-scoring hit that has qseq/sseq
        damage_n_term = self._damage_n_term
        ct_5p, ga_3p, dmg, dmg_computable, dmg_ct_denom, dmg_ga_denom = _best_hit_damage(
            candidates, n_term=damage_n_term
        )
        # Posterior-weighted mean uniqueness across candidate hits.
        # Reflects the average uniqueness of the alignments that drove this assignment.
        _uq_num = sum(scores[i] * candidates[i].uniqueness_weight for i in range(len(candidates)))
        mean_uq = _uq_num / total if total > 0 else 1.0
        # True when the best-scoring hit is a known barcode locus (rbcL, matK, 16S, COI, etc.).
        # Based on the raw locus classification, not the (possibly relaxed) barcode_weight,
        # so multi-locus corroboration doesn't mask that this was a barcode-locus hit.
        _is_bc = bool(best.locus_type)
        # Per-taxon damage-likelihood LLR of the winning candidate hit -- i.e. the
        # highest-scoring candidate whose taxid is on the assigned lineage. Stays
        # 0.0 (the dataclass default) whenever the mechanism is off or inactive for
        # this read, matching _base_score's own no-op guard.
        _dmg_llr = 0.0
        if self._taxon_damage_likelihood_weight > 0.0 and self._taxon_damage_rates is not None:
            _winning_idx = None
            _winning_score = -1.0
            for i, h in enumerate(candidates):
                if assigned in anc_map.get(h.taxid, ()) and scores[i] > _winning_score:
                    _winning_score = scores[i]
                    _winning_idx = i
            if _winning_idx is not None:
                _dmg_llr = self._taxon_damage_log_lr(candidates[_winning_idx], sample_id, anc_map)
        return ReadAssignment(
            read_id=read_id,
            sample_id=sample_id,
            assigned_taxid=assigned,
            assigned_name=self.taxonomy.name(assigned),
            assigned_rank=rank,
            posterior=post,
            entropy=ent,
            status=status,
            reason=reason,
            n_hits_raw=n_raw,
            n_hits_used=len(candidates),
            best_hit_taxid=best.taxid,
            best_hit_name=self.taxonomy.name(best.taxid),
            best_bitscore=best.bitscore,
            best_pident=best.pident,
            best_evalue=best.evalue,
            best_qcov=best.query_coverage,
            read_len=read_len,
            read_sequence=sequence,
            best_subject_id=best.subject_id,
            best_subject_name=best.subject_name or "",
            best_aln_len=best.aln_len,
            best_qstart=best.qstart,
            best_qend=best.qend,
            best_sstart=best.sstart,
            best_send=best.send,
            best_slen=best.slen,
            second_path_taxid=sec,
            second_path_name=self.taxonomy.name(sec) if sec else "",
            second_path_posterior=sec_post,
            lca_taxid=lca,
            lca_name=self.taxonomy.name(lca),
            alignment_evidence_json=self._hit_details(candidates, scores, max_detail_hits),
            damage_ct_5p=ct_5p,
            damage_ga_3p=ga_3p,
            damage_score=dmg,
            damage_computable=dmg_computable,
            damage_ct_denom=dmg_ct_denom,
            damage_ga_denom=dmg_ga_denom,
            damage_log_lr=_dmg_llr,
            em_refined=int(em_refined),
            mean_hit_uniqueness=mean_uq,
            is_barcode_dominant=_is_bc,
            locus_type=best.locus_type,
            best_barcode_weight=best.barcode_weight,
        )

    def classify_groups(
        self,
        groups: Iterable[Tuple[str, List[Hit]]],
        sample_id: str,
        sequences: Optional[Dict[str, Any]] = None,
        emit_unaligned: bool = False,
    ) -> List[ReadAssignment]:
        """Classify pre-grouped (read_id, hits) pairs.

        `sequences` accepts either a legacy ``{read_id: seq}`` mapping or the
        collision-safe ``{read_id: [seq, ...]}`` shape produced by
        :func:`fillet.io.read_fasta_records_multi` -- see
        :func:`_normalize_sequence_pool`. Each group consumes the NEXT queued
        sequence for its read_id (FIFO, matching MAF/group encounter order),
        so several ART/gargammel-simulated physical reads that legitimately
        share one coordinate-derived read_id each get their own correct
        sequence instead of all silently sharing whichever one a plain dict
        happened to retain.

        emit_unaligned: when True, `sequences` is treated as the full
        preprocessed read population and is CONSUMED (each queued sequence
        popped as its read is classified) -- whatever remains queued after
        the group loop never appeared in `groups` at all (zero LAST
        alignment blocks) and is classified with an empty hit list too,
        giving it a real unclassified:no_alignment row instead of silently
        vanishing (read-fate ledger plan Part 3, Gap A). Do not reuse
        `sequences` after calling this with emit_unaligned=True. Requires
        `sequences` to actually be the full read population (e.g. from
        --query-fasta), not a partial dict, or unaligned reads outside it
        are still missed.
        """
        pool = _normalize_sequence_pool(sequences)
        if not emit_unaligned:
            return [
                self.classify_read(read_id, hits, sample_id=sample_id, sequence=_pop_next_sequence(pool, read_id))
                for read_id, hits in groups
            ]
        assignments = [
            self.classify_read(read_id, hits, sample_id=sample_id, sequence=_pop_next_sequence(pool, read_id))
            for read_id, hits in groups
        ]
        assignments.extend(
            self.classify_read(rid, [], sample_id=sample_id, sequence=seq)
            for rid, remaining in pool.items() for seq in remaining
        )
        pool.clear()
        if sequences is not None:
            sequences.clear()  # preserve the documented "consumed" contract on the CALLER's own dict
        return assignments

    def classify_groups_with_em(
        self,
        groups: Iterable[Tuple[str, List[Hit]]],
        sample_id: str,
        sequences: Optional[Dict[str, Any]] = None,
        em_iterations: int = 1,
        emit_unaligned: bool = False,
        udg_treatment: str = "none",
    ) -> List[ReadAssignment]:
        """Classify reads with optional sample-level EM support refinement.

        udg_treatment: "none"/"full"/"partial"/"unknown" (default "none"; "unknown" is
        a no-op here, identical to "none" -- see
        feature_udg_treatment_plan_2026-09-17.md decision 2). When "full", this sample
        is unconditionally marked ancient (added to ``self._ancient_samples``) before
        the first read is classified, bypassing the "auto" damage_mode's own
        measured-mean_damage_score threshold below entirely -- a full-UDG sample's real
        damage signal is chemically masked, so that auto-detector's premise ("low
        measured damage means probably modern") is specifically false for this case.
        No effect when ``self._damage_mode`` is explicitly "modern" (an explicit user
        override still wins -- see the ``is_ancient`` check in ``classify_read()``,
        which only consults ``self._ancient_samples`` under "auto").

        EM pass logic (1-2 iterations recommended):
        1. First-pass classification (streaming — one read at a time).
        2. Build a taxon support map from all first-pass posteriors.
        3. Re-classify only ambiguous reads (posterior < threshold or conflicted)
           using the support map as an additional prior.

        Memory model: only hits for ambiguous reads are retained between passes.
        High-confidence reads (posterior >= threshold and not conflicted) have
        their hits discarded immediately after first-pass classification, so
        memory usage scales with the fraction of ambiguous reads rather than
        total input size.  This makes EM safe for very large samples.

        `sequences` accepts either a legacy ``{read_id: seq}`` mapping or the
        collision-safe ``{read_id: [seq, ...]}`` shape produced by
        :func:`fillet.io.read_fasta_records_multi` -- see
        :func:`_normalize_sequence_pool`. Each read consumes the NEXT queued
        sequence for its read_id (FIFO), so several ART/gargammel-simulated
        physical reads sharing one coordinate-derived read_id each get their
        own correct sequence instead of all silently sharing one.

        emit_unaligned: when True, `sequences` is treated as the full
        preprocessed read population and is CONSUMED (each queued sequence
        popped as its read is classified) -- whatever remains queued after
        the first pass never appeared in `groups` at all (zero LAST alignment
        blocks) and is classified with an empty hit list too (status
        unclassified:no_alignment) instead of silently vanishing (read-fate
        ledger plan Part 3, Gap A). These reads are always unassigned (taxid
        "0"), so they are inert through EM support-building/re-classification/
        coherence-lift below -- added once, after the first pass, and left
        untouched by every later step. Do not reuse `sequences` after calling
        this with emit_unaligned=True.
        """
        pool = _normalize_sequence_pool(sequences)
        em_reclass_threshold = self._em_reclass_threshold

        # UDG-full override (feature_udg_treatment_plan_2026-09-17): pre-populate
        # _ancient_samples BEFORE any read is classified, so is_ancient in
        # classify_read() (candidate-hit widening) AND the "auto" measured-threshold
        # check below both already see this sample as ancient -- the latter's guard is
        # `sample_id not in self._ancient_samples`, so having already added it here
        # means that block is skipped entirely (never re-evaluated, never overwritten).
        # No-op for udg_treatment in {"none", "partial", "unknown"}.
        if udg_treatment == "full":
            self._ancient_samples.add(sample_id)

        if em_iterations <= 0:
            # Pure streaming — no EM, lowest possible memory footprint.
            assignments = self.classify_groups(
                groups, sample_id=sample_id, sequences=sequences, emit_unaligned=emit_unaligned,
            )
            return self._apply_rank_cap(assignments)

        # Streaming first pass: classify every read, retain hits only for reads
        # that might benefit from EM re-classification (ambiguous / conflicted).
        assignments: List[ReadAssignment] = []
        ambiguous_hits: Dict[str, List[Hit]] = {}

        for rid, hits in groups:
            seq = _pop_next_sequence(pool, rid)
            a = self.classify_read(rid, hits, sample_id=sample_id, sequence=seq)
            assignments.append(a)
            if (
                a.assigned_taxid != "0"
                and (a.posterior < em_reclass_threshold or "conflicted" in a.status)
            ):
                ambiguous_hits[rid] = hits
            # hits for high-confidence reads are discarded immediately

        if emit_unaligned:
            # `pool` now contains exactly the queued sequences that never
            # appeared in `groups` at all (one classify_read call per
            # remaining queued sequence, not per key, so N colliding-id
            # physical reads that all failed to align each still get their
            # own unclassified:no_alignment row).
            assignments.extend(
                self.classify_read(rid, [], sample_id=sample_id, sequence=seq)
                for rid, remaining in pool.items() for seq in remaining
            )
            pool.clear()
            if sequences is not None:
                sequences.clear()  # preserve the documented "consumed" contract on the CALLER's own dict

        # Damage-aware antiquity detection for "auto" mode.
        # Compute mean damage score across first-pass assigned reads; if the sample
        # is ancient (mean_damage > threshold), mark it so the EM pass uses
        # damage-corrected pident for re-classification.
        # udg_treatment=="full" already added sample_id to _ancient_samples above,
        # before the first pass even ran -- this measured-threshold check is skipped
        # entirely for such a sample (never re-evaluated, never overwritten), which is
        # the intended bypass: a full-UDG sample's real damage signal is masked, so
        # "measured mean_damage_score is low" is not evidence it's actually modern.
        if self._damage_mode == "auto" and sample_id not in self._ancient_samples:
            damage_vals = [a.damage_score for a in assignments if a.assigned_taxid != "0" and a.damage_computable]
            if damage_vals and (sum(damage_vals) / len(damage_vals)) > self._ancient_damage_threshold:
                self._ancient_samples.add(sample_id)

        for _iter in range(em_iterations):
            # Build sample support from all first-pass assignments.
            em_support: Dict[Tuple[str, str], float] = {}
            for a in assignments:
                if a.assigned_taxid == "0":
                    continue
                key: Tuple[str, str] = (sample_id, a.assigned_taxid)
                em_support[key] = em_support.get(key, 0.0) + a.posterior
                for anc in self.taxonomy.ancestors(a.assigned_taxid, include_self=False):
                    akey: Tuple[str, str] = (sample_id, anc)
                    em_support[akey] = em_support.get(akey, 0.0) + a.posterior * 0.5

            # Build per-taxon locus-type diversity from all first-pass assignments (only
            # when a barcode index is loaded) — mirrors em_support above, but tracks which
            # locus types ("rbcL", "genomic", ...) have contributed reads to each taxon, so
            # _apply_barcode_weights can fully relax the downweight for taxa with genuine
            # multi-locus corroboration.
            locus_diversity: Optional[Dict[Tuple[str, str], Set[str]]] = None
            if self._barcode_index is not None:
                locus_diversity = {}
                for a in assignments:
                    if a.assigned_taxid == "0":
                        continue
                    loc = a.locus_type or "genomic"
                    dkey: Tuple[str, str] = (sample_id, a.assigned_taxid)
                    locus_diversity.setdefault(dkey, set()).add(loc)
                    for anc in self.taxonomy.ancestors(a.assigned_taxid, include_self=False):
                        locus_diversity.setdefault((sample_id, anc), set()).add(loc)

            # Per-taxon damage-likelihood scoring [experimental, off by default]:
            # estimate this iteration's per-taxon damage rates from the CURRENT
            # assignments (before re-classification), fresh every iteration, matching
            # how em_support/locus_diversity above are handled. Wrapped in try/finally
            # so the stash can never leak into a later sample or a classify_read call
            # outside this loop (e.g. baiteval.py's direct use) -- this classifier
            # instance is reused across samples by cli.py's batch/pipeline callers.
            if self._taxon_damage_likelihood_weight > 0.0:
                self._taxon_damage_rates = self._estimate_taxon_damage_rates(assignments, sample_id)
            try:
                # Re-classify only the buffered ambiguous reads.
                new_assignments: List[ReadAssignment] = []
                for a in assignments:
                    hits = ambiguous_hits.get(a.read_id)
                    if hits is not None:
                        refined = self.classify_read(
                            a.read_id,
                            hits,
                            sample_id=sample_id,
                            # Reuse the exact sequence the first pass already
                            # resolved for THIS specific physical read (via
                            # `pool`, already consumed above) -- re-querying
                            # `sequences`/`pool` here would risk handing a
                            # colliding read_id's re-classification the WRONG
                            # queued sequence (the next one in FIFO order,
                            # not the one this read actually got).
                            sequence=a.read_sequence,
                            em_support=em_support,
                            em_refined=False,
                            locus_diversity=locus_diversity,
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
                self._taxon_damage_rates = None

            # Shrink the ambiguous buffer for subsequent iterations.
            if _iter < em_iterations - 1:
                ambiguous_hits = {
                    a.read_id: ambiguous_hits[a.read_id]
                    for a in assignments
                    if a.read_id in ambiguous_hits
                    and a.assigned_taxid != "0"
                    and (a.posterior < em_reclass_threshold or "conflicted" in a.status)
                }

        # Sample-coherence lift (optional, controlled by min_em_coherence_fraction).
        # After EM, reads assigned to taxa with very low direct assignment support
        # relative to the dominant taxon are lifted to their LCA with the dominant taxon.
        # Uses DIRECT posterior sums (not the EM-inflated ancestor em_support) to avoid
        # false positives from shared ancestors (e.g., squirrel support at Glires does
        # not protect Ochotona assignments from being lifted).
        if em_iterations > 0 and self._em_coherence_lift_fraction > 0:
            # Build a direct assignment support map: taxid → sum of posteriors.
            direct_support_map_lift: Dict[str, float] = {}
            for a in assignments:
                if a.assigned_taxid != "0":
                    direct_support_map_lift[a.assigned_taxid] = (
                        direct_support_map_lift.get(a.assigned_taxid, 0.0) + a.posterior
                    )

            if direct_support_map_lift:
                dom_lift_txid = max(direct_support_map_lift, key=lambda t: direct_support_map_lift[t])
                dom_lift_support = direct_support_map_lift[dom_lift_txid]
                lift_threshold = dom_lift_support * self._em_coherence_lift_fraction
                dom_lift_ancs: Set[str] = set(
                    self.taxonomy.ancestors(dom_lift_txid, include_self=True)
                )

                corrected: List[ReadAssignment] = []
                for a in assignments:
                    if a.assigned_taxid == "0":
                        corrected.append(a)
                        continue
                    # Compare DIRECT assignment support for this taxon vs threshold.
                    a_direct = direct_support_map_lift.get(a.assigned_taxid, 0.0)
                    if a_direct >= lift_threshold:
                        corrected.append(a)
                        continue
                    # Low support — find LCA of this taxon with the dominant taxon.
                    taxon_ancs_lift = self.taxonomy.ancestors(a.assigned_taxid, include_self=True)
                    # taxon_ancs_lift is root-first, leaf-last; walk leaf→root.
                    lca_lift = next(
                        (t for t in reversed(taxon_ancs_lift) if t in dom_lift_ancs), None
                    )
                    if lca_lift is None:
                        # No shared ancestor — set unclassified.
                        corrected.append(dc_replace(
                            a,
                            assigned_taxid="0",
                            assigned_name="unclassified",
                            assigned_rank="no rank",
                            status=a.status + ";em_coherence_lift:unclassified",
                        ))
                        continue
                    # Walk up from lca_lift to a named Linnean rank if needed.
                    lca_lift_rank = self.taxonomy.rank(lca_lift)
                    if _RANK_LEVEL.get(lca_lift_rank, -1) < 0:
                        cur = self.taxonomy.parent(lca_lift)
                        for _ in range(10):
                            if not cur or cur == lca_lift:
                                break
                            lvl = _RANK_LEVEL.get(self.taxonomy.rank(cur), -1)
                            if lvl >= 0:
                                lca_lift = cur
                                lca_lift_rank = self.taxonomy.rank(cur)
                                break
                            lca_lift = cur
                            cur = self.taxonomy.parent(cur)
                    # If the LCA is the same as the assigned taxon (assignment IS a shared
                    # broad ancestor), keep as-is to avoid lifting already-broad calls.
                    if lca_lift == a.assigned_taxid:
                        corrected.append(a)
                        continue
                    # If LCA is at or above the max-level threshold, set unclassified
                    # rather than polluting the report with very broad ancestor calls.
                    max_lca = self._em_coherence_max_lca_level
                    lca_level_val = _RANK_LEVEL.get(lca_lift_rank, -1)
                    if max_lca > 0 and lca_level_val >= max_lca:
                        corrected.append(dc_replace(
                            a,
                            assigned_taxid="0",
                            assigned_name="unclassified",
                            assigned_rank="no rank",
                            status=a.status + f";em_coherence_lift:unclassified(lca_too_broad:{self.taxonomy.name(lca_lift)})",
                        ))
                    else:
                        corrected.append(dc_replace(
                            a,
                            assigned_taxid=lca_lift,
                            assigned_name=self.taxonomy.name(lca_lift),
                            assigned_rank=lca_lift_rank,
                            status=a.status + f";em_coherence_lift:{a.assigned_name}->{self.taxonomy.name(lca_lift)}",
                        ))
                assignments = corrected

        return self._apply_rank_cap(assignments)

    def _apply_rank_cap(self, assignments: List[ReadAssignment]) -> List[ReadAssignment]:
        """Demote assignments above max_assignment_rank_level to unclassified.

        Clade / no-rank nodes are resolved by walking up to the nearest named
        Linnean ancestor before comparing against the cap level.
        """
        max_rank = self._max_assignment_rank_level
        if max_rank <= 0:
            return assignments
        capped: List[ReadAssignment] = []
        for a in assignments:
            if a.assigned_taxid == "0":
                capped.append(a)
                continue
            rank = self.taxonomy.rank(a.assigned_taxid)
            level = _RANK_LEVEL.get(rank, -1)
            if level < 0:
                cur = self.taxonomy.parent(a.assigned_taxid)
                for _ in range(25):
                    if not cur or cur == a.assigned_taxid:
                        level = 99
                        break
                    level = _RANK_LEVEL.get(self.taxonomy.rank(cur), -1)
                    if level >= 0:
                        break
                    cur = self.taxonomy.parent(cur)
            if level > max_rank:
                capped.append(dc_replace(
                    a,
                    assigned_taxid="0",
                    assigned_name="unclassified",
                    assigned_rank="no rank",
                    status=a.status + f";rank_cap:unclassified({a.assigned_name}@{rank})",
                ))
            else:
                capped.append(a)
        return capped


def _merge_intervals(intervals: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    if not intervals:
        return []
    intervals = sorted((min(a, b), max(a, b)) for a, b in intervals)
    merged = [intervals[0]]
    for a, b in intervals[1:]:
        la, lb = merged[-1]
        if a <= lb + 1:
            merged[-1] = (la, max(lb, b))
        else:
            merged.append((a, b))
    return merged


def _max_overlap(intervals: List[Tuple[int, int]]) -> int:
    events: List[Tuple[int, int]] = []
    for a, b in intervals:
        events.append((a, 1))
        events.append((b + 1, -1))
    depth = max_depth = 0
    for _pos, delta in sorted(events):
        depth += delta
        max_depth = max(max_depth, depth)
    return max_depth


def _gini(values: List[float]) -> float:
    """Gini coefficient (0=uniform, ~1=all concentrated).

    For coverage depth profiles: 0 means reads are evenly spread,
    ~1 means nearly all depth is at one position (stacking FP pattern).
    """
    n = len(values)
    if n == 0:
        return 0.0
    total = sum(values)
    if total == 0.0:
        return 0.0
    sorted_v = sorted(values)
    # Standard sorted-values formula (0-indexed i):
    # G = (2 * sum((i+1)*v_i)) / (n * total) - (n+1)/n
    weighted = sum((i + 1) * v for i, v in enumerate(sorted_v))
    return (2.0 * weighted) / (n * total) - (n + 1.0) / n


def _gini_sparse(nonzero_vals: List[float], n_total: int) -> float:
    """Gini from a sparse representation: nonzero_vals are the occupied-bin counts,
    n_total is the total number of bins (including zeros).

    Mathematically equivalent to _gini() on a zero-padded list but avoids
    materializing O(n_total) entries when n_total >> len(nonzero_vals).
    Zeros sort first and contribute 0 to the weighted sum, so only the
    non-zero values (sorted ascending) need to be enumerated, offset by n_zero.
    """
    if n_total == 0:
        return 0.0
    total = sum(nonzero_vals)
    if total == 0.0:
        return 0.0
    n_nonzero = len(nonzero_vals)
    n_zero = n_total - n_nonzero
    sorted_nz = sorted(nonzero_vals)
    # In the full sorted array, zeros occupy positions 0..(n_zero-1) (contributing 0),
    # then non-zero values occupy positions n_zero..(n_total-1).
    weighted = sum((n_zero + j + 1) * v for j, v in enumerate(sorted_nz))
    return (2.0 * weighted) / (n_total * total) - (n_total + 1.0) / n_total


def _composite_authenticity(
    row: "TaxonSummary",
    damage_weight: float = 1.0,
    udg_treatment: str = "none",
    udg_full_damage_weight: Optional[float] = None,
    udg_partial_damage_weight: Optional[float] = None,
) -> float:
    """Composite authenticity score (0-1, higher = more likely a genuine TP).

    Combines: posterior (LCA fit), coverage_gini (uniformity), stack_excess_score
    (reference-length-normalised stacking), breadth, damage, read count,
    mean_windows_per_ref (distinct genomic regions), and max_per_ref_ses.

    ``damage_weight`` scales the damage component (0.0–1.0). For short-reference
    kingdoms (fungi ITS, protist 18S) the damage signal is unreliable with <10 reads
    on a ~1 kb reference; set damage_weight≈0.3 and the freed weight shifts to breadth.

    ``udg_treatment`` ("none"/"full"/"partial"/"unknown", default "none"; "unknown" is
    handled IDENTICALLY to "none" -- deliberately zero scoring change, see
    feature_udg_treatment_plan_2026-09-17.md decision 2). UDG (uracil-DNA glycosylase)
    library prep chemically repairs the C->T/G->A deamination signal this function's
    damage term is built on, for reasons unrelated to authenticity:
    - "partial": real signal survives only at the terminal-most base, where the
      diluted 5-position ``mean_damage_score`` average would nearly zero it out. The
      damage term instead reads the taxon's existing peak, non-diluted
      ``max_terminus_ct_5p``/``max_terminus_ga_3p`` fields (same ct/ga-mean
      combination ``mean_damage_score`` itself uses, just applied to the peak rather
      than the diluted per-read value -- reuses already-computed data, no new math).
    - "full": signal is masked almost entirely, so a low damage_score is not evidence
      of anything. ``damage_weight`` is further scaled by ``udg_full_damage_weight``/
      ``udg_partial_damage_weight`` when that provisional config value has actually
      been set (``composite_damage_weight_udg_full``/``_udg_partial`` in
      default_config.toml -- both default to unset/None pending real SC-14/PHP-1
      validation data; when unset this is a no-op). The scaling is MULTIPLICATIVE
      against the incoming ``damage_weight`` (which may already carry an unrelated
      kingdom-based down-weight, e.g. fungi/eukaryota) rather than a replacement, so a
      taxon hit by both triggers ends up at least as conservatively weighted as either
      alone. The freed weight shifts onto ``breadth_ok`` via the same mechanism already
      used for the fungi/eukaryota case below.
    """
    import math

    # Anti-stacking: SES=1 → uniform (good), SES>>1 → stacked (bad).
    ses_ok = clamp(1.0 / max(row.stack_excess_score, 1.0))

    # Gini: 0=uniform (good), 1=stacked (bad).
    gini_ok = 1.0 - clamp(row.coverage_gini)

    # Breadth (0-1 already).
    breadth_ok = clamp(row.best_reference_breadth)

    # Posterior (0-1).
    post_ok = clamp(row.mean_posterior)

    # Damage — aDNA authenticity marker. udg_treatment=="partial": prefer the peak,
    # non-diluted terminus fields over the diluted mean_damage_score -- see docstring.
    if udg_treatment == "partial":
        dmg_ok = clamp((row.max_terminus_ct_5p + row.max_terminus_ga_3p) / 2.0)
    else:
        dmg_ok = clamp(row.mean_damage_score)

    # Statistical support: saturates at ~10 000 reads.
    reads_ok = clamp(math.log10(max(row.evidence_reads, 1)) / 4.0)

    # Distinct genomic regions per reference. Saturates at 100 windows/ref (log scale).
    # Stacking FPs land ~1 window/ref; genuine TPs cover 10-1000s of windows.
    windows_ok = clamp(math.log10(max(row.mean_windows_per_ref, 1.0)) / 2.0)

    # Per-reference SES: catches stacking diluted in global SES by many clean accessions.
    per_ref_ses_ok = clamp(1.0 / max(row.max_per_ref_ses, 1.0))

    # Damage weight scaling: freed weight (1 − damage_weight) × 0.15 shifts to breadth.
    # damage raised 0.07→0.15 (strong TP discriminant, AUROC=0.60); freed weight
    # shifts to breadth which is the top discriminant.
    _dmg_w = clamp(damage_weight)
    # UDG down-weight -- same "damage signal structurally unreliable" rationale as the
    # fungi/eukaryota short-reference case above, reusing the identical mechanism.
    # Multiplicative (not a replace) against the incoming damage_weight -- see
    # docstring. No-op (byte-for-byte identical output) whenever udg_treatment is
    # "none"/"unknown" (the default), and also a no-op for "full"/"partial" until the
    # corresponding config value is actually set (both default to None/unset).
    if udg_treatment == "full" and udg_full_damage_weight is not None:
        _dmg_w *= clamp(udg_full_damage_weight)
    elif udg_treatment == "partial" and udg_partial_damage_weight is not None:
        _dmg_w *= clamp(udg_partial_damage_weight)
    _breadth_w = 0.29 + 0.15 * (1.0 - _dmg_w)

    # Weighted sum. This weighting separates TP/FP taxa with AUROC 0.71 (vs. 0.54
    # for a uniform baseline); breadth + reads + damage are the top discriminants,
    # while posterior and SES are inversely correlated (FPs often have high
    # posterior/low SES from single-locus stacking).
    return clamp(
        0.04 * post_ok
        + 0.03 * windows_ok
        + 0.20 * gini_ok
        + 0.06 * ses_ok
        + _breadth_w * breadth_ok
        + 0.15 * _dmg_w * dmg_ok
        + 0.05 * per_ref_ses_ok
        + 0.18 * reads_ok
    )


_LENGTH_CUTOFFS: Tuple[int, ...] = (24, 30, 35, 40, 45, 50)


def _fragment_length_stats(lens: List[int]) -> Dict[str, object]:
    """Per-taxon fragment-length summary from a list of direct-read read_len values.

    Pure reporting: derived entirely from read_len already stored per read, never
    re-touches alignment/scoring inputs and never changes which taxa are output.
    """
    if not lens:
        return {
            "median_frag_len": 0.0, "min_frag_len": 0, "max_frag_len": 0,
            "frac_reads_24_30bp": 0.0, "short_fragment_only": False,
            "length_cutoff_survival": "{}",
        }
    srt = sorted(lens)
    n = len(srt)
    median = float(srt[n // 2]) if n % 2 else (srt[n // 2 - 1] + srt[n // 2]) / 2.0
    frac_short_band = sum(1 for L in lens if 24 <= L <= 30) / n
    survival = {str(c): sum(1 for L in lens if L >= c) for c in _LENGTH_CUTOFFS}
    return {
        "median_frag_len": median,
        "min_frag_len": int(srt[0]),
        "max_frag_len": int(srt[-1]),
        "frac_reads_24_30bp": frac_short_band,
        "short_fragment_only": frac_short_band >= 0.90,
        "length_cutoff_survival": json.dumps(survival, separators=(",", ":")),
    }


def _interval_stats(intervals_by_ref: Dict[str, List[Tuple[int, int, Optional[int]]]]) -> Tuple[int, float, float, int, int, float, int, float, int, int, int, float]:
    """Return n_refs, best_breadth, mean_breadth, max_stack, best_span, top_locus_fraction,
    evidence_reads, coverage_gini, max_50bp_bin, total_ref_length,
    n_covered_windows, max_per_ref_ses."""
    if not intervals_by_ref:
        return 0, 0.0, 0.0, 0, 0, 0.0, 0, 0.0, 0, 0, 0, 0.0
    breadths: List[float] = []
    max_stack = 0
    top_locus_fraction = 0.0
    total_intervals = sum(len(v) for v in intervals_by_ref.values())
    # Track span for the reference with the most reads (most likely to be diagnostic).
    best_span = 0
    best_span_ref_count = 0
    # Coverage-quality metrics — sparse representation for Gini.
    # Instead of materializing a zero-padded list (O(n_bins) per ref, up to 100K/ref),
    # accumulate only the non-zero bin counts and total bin count. _gini_sparse()
    # computes the identical Gini coefficient in O(k log k) where k = occupied bins.
    gini_nonzero: List[float] = []  # non-zero 50bp bin counts across all refs
    gini_n_total: int = 0           # total bin count (including uncovered bins)
    max_50bp_bin: int = 0
    total_ref_length: int = 0
    # Track which ref accessions have already contributed their slen to total_ref_length.
    _seen_ref_slens: Dict[str, int] = {}
    # Reference-relative stacking metrics.
    n_covered_windows: int = 0       # distinct (accession, 50bp-bin) pairs with ≥1 read
    per_ref_ses_vals: List[float] = []  # per-accession SES; max taken after loop
    for _ref, vals in intervals_by_ref.items():
        intervals = [(a, b) for a, b, _slen in vals]
        slens = [s for _a, _b, s in vals if s]
        slen = max(slens) if slens else None
        merged = _merge_intervals(intervals)
        covered = sum(b - a + 1 for a, b in merged)
        if slen:
            breadths.append(clamp(covered / max(1, slen)))
            # Accumulate reference length (once per accession).
            if _ref not in _seen_ref_slens:
                _seen_ref_slens[_ref] = slen
                total_ref_length += slen
        # If slen is unavailable, do not fake genome/reference breadth. The intervals
        # still contribute to stacking metrics, but breadth remains 0 and is flagged.
        max_stack = max(max_stack, _max_overlap(intervals))
        # Stacking proxy: many reads starting in the same 10 bp bin on the same reference.
        bins: Dict[int, int] = {}
        for a, _b in intervals:
            bins[a // 10] = bins.get(a // 10, 0) + 1
        if vals:
            top_locus_fraction = max(top_locus_fraction, max(bins.values()) / len(vals))
        # Span on this reference (requires no slen).
        if len(vals) >= best_span_ref_count:
            span = max(b for a, b in intervals) - min(a for a, b in intervals)
            if len(vals) > best_span_ref_count or span > best_span:
                best_span = span
                best_span_ref_count = len(vals)
        # 50bp-bin counts for Gini and SES computation.
        bins_50: Dict[int, int] = {}
        for a, _b in intervals:
            bins_50[a // 50] = bins_50.get(a // 50, 0) + 1
        ref_max_50 = max(bins_50.values()) if bins_50 else 0
        max_50bp_bin = max(max_50bp_bin, ref_max_50)
        if slen:
            n_bins = max(1, (slen + 49) // 50)
        else:
            # No slen — treat occupied bins as the full set (no zero-padding possible).
            n_bins = len(bins_50)
        gini_nonzero.extend(float(c) for c in bins_50.values())
        gini_n_total += n_bins
        # Reference-relative stacking metrics.
        n_covered_windows += len(bins_50)
        ref_n_reads = len(vals)
        if slen and ref_n_reads > 0:
            per_ref_ses_vals.append((ref_max_50 * slen) / (ref_n_reads * 50))
    best_b = max(breadths) if breadths else 0.0
    mean_b = sum(breadths) / len(breadths) if breadths else 0.0
    coverage_gini = _gini_sparse(gini_nonzero, gini_n_total)
    max_per_ref_ses = max(per_ref_ses_vals) if per_ref_ses_vals else 0.0
    return len(intervals_by_ref), best_b, mean_b, max_stack, best_span, top_locus_fraction, total_intervals, coverage_gini, max_50bp_bin, total_ref_length, n_covered_windows, max_per_ref_ses


def _stack_excluded_stats(
    intervals_by_ref: Dict[str, List[Tuple[int, int, Optional[int]]]],
    depth_multiplier: float = 5.0,
    min_abs_stack_depth: int = 3,
) -> Tuple[int, float, int]:
    """Return (non_stack_reads, best_stack_excluded_breadth, best_ref_length).

    For each reference accession that has a known length (slen):
    1. Build 50bp bin depths.
    2. Identify stacked bins: depth > depth_multiplier × mean_depth AND depth >= min_abs_stack_depth.
       The absolute floor prevents sparse coverage (1 read per bin on a long reference) from
       being classified as stacked relative to a near-zero mean.
    3. Count reads with ≥1 interval bin falling outside the stacked zone.
    4. Compute reference breadth after zeroing stacked positions.

    Returns metrics for the reference with the highest stack-excluded breadth.
    Returns (0, 0.0, 0) when no reference length is available.
    """
    if not intervals_by_ref:
        return 0, 0.0, 0

    total_non_stack: int = 0
    best_excl_breadth: float = 0.0
    best_ref_len: int = 0

    for _ref, vals in intervals_by_ref.items():
        intervals = [(a, b) for a, b, _slen in vals]
        slens = [s for _a, _b, s in vals if s]
        slen = max(slens) if slens else None
        if not intervals or not slen:
            continue

        # 50bp bin depth map for this reference.
        bins_50: Dict[int, int] = {}
        for a, b in intervals:
            for bk in range(a // 50, b // 50 + 1):
                bins_50[bk] = bins_50.get(bk, 0) + 1

        # Mean depth zero-padded to reference length.
        n_bins = max(1, (slen + 49) // 50)
        mean_depth = sum(bins_50.values()) / n_bins
        rel_threshold = depth_multiplier * max(mean_depth, 1e-9)
        stack_set: Set[int] = {
            bk for bk, cnt in bins_50.items()
            if cnt > rel_threshold and cnt >= min_abs_stack_depth
        }

        # Reads with ≥1 interval bin outside the stack zone.
        ref_non_stack = 0
        for a, b in intervals:
            if set(range(a // 50, b // 50 + 1)) - stack_set:
                ref_non_stack += 1
        total_non_stack += ref_non_stack

        # Stack-excluded breadth: walk each interval, keep only segments in non-stacked bins.
        clean: List[Tuple[int, int]] = []
        for a, b in intervals:
            cur = a
            while cur <= b:
                bk = cur // 50
                seg_end = min(b, (bk + 1) * 50 - 1)
                if bk not in stack_set:
                    clean.append((cur, seg_end))
                cur = seg_end + 1
        covered = sum(e - s + 1 for s, e in _merge_intervals(clean)) if clean else 0
        excl_breadth = clamp(covered / slen)
        if excl_breadth > best_excl_breadth or (
            excl_breadth == best_excl_breadth and slen > best_ref_len
        ):
            best_excl_breadth = excl_breadth
            best_ref_len = slen

    return total_non_stack, best_excl_breadth, best_ref_len


def summarize_assignments(
    taxonomy: Taxonomy,
    assignments: List[ReadAssignment],
    sample_roles: Optional[Dict[str, str]] = None,
    config: Optional[Dict] = None,
    contaminants: Optional["set[str]"] = None,
    regional_taxa: Optional[Dict[str, Dict[str, str]]] = None,
    palynology_taxa: Optional["set[str]"] = None,
    fossil_taxa: Optional["set[str]"] = None,
    sample_depths: Optional[Dict[str, int]] = None,
    fossil_taxa_by_sample: Optional[Dict[str, "set[str]"]] = None,
    fos_evidence_by_sample: Optional[Dict[str, "list[str]"]] = None,
    filter_removal_log: Optional[Dict[Tuple[str, str], str]] = None,
    organelle_index: Optional["object"] = None,
    plausibility_audit_log: Optional[List[Dict[str, Any]]] = None,
    coverage_density: Optional[Dict[str, Dict[str, float]]] = None,
    sample_udg_treatment: Optional[Dict[str, str]] = None,
) -> List[TaxonSummary]:
    """Aggregate per-read assignments into per-taxon summary rows.

    sample_udg_treatment: optional {sample_id: udg_treatment} mapping, same
    per-sample-dict convention as ``sample_roles``/``fossil_taxa_by_sample`` above.
    Values are one of "none"/"full"/"partial"/"unknown" (see
    feature_udg_treatment_plan_2026-09-17.md); any sample_id missing from this dict,
    or the dict itself being omitted, defaults to "none" -- zero behavior change.
    "unknown" is treated identically to "none" here (scoring-neutral by design; it
    only matters for reporting/GUI caveats elsewhere). Feeds
    ``_composite_authenticity()``'s ``udg_treatment`` argument below.

    organelle_index: optional ``io.OrganelleRefIndex`` (auto-discovered
    alongside a shared LAST DB, same pattern as ``barcode_index``/
    ``gene_locus_index``). When supplied, populates the reporting-only
    ``organelle_read_fraction``/``organelle_coverage_ratio``/
    ``organelle_locus_weight`` fields (see ``organelle_locus.py``). Left at
    their documented no-op defaults when omitted -- purely additive, no
    effect on any other field or on classification itself.

    filter_removal_log: optional output dict, populated in place. Maps
    (sample_id, taxid) -> filter_name for every taxon row removed by one of
    the hard taxon-level filters below, so callers (read_fate.py) can attribute
    reads that fed a since-deleted taxon back to the filter responsible,
    instead of those reads silently vanishing from any fate accounting.

    plausibility_audit_log: optional output list, populated in place with one
    dict per row whose ``organelle_gap_flag``/``eco_implausibility_flag``
    fired -- regardless of whether ``enable_organelle_gap_filter``/
    ``enable_eco_implausibility_filter`` are actually on, and regardless of
    whether the row survives the later ``min_composite_authenticity`` floor.
    This is the full audit trail of what was flagged/penalized: it must stay
    visible even when the gate that would act on it is off (the common case,
    both gates default off) or when the taxon gets removed entirely. Each
    dict has keys
    ``sample_id, taxid, name, plausibility_category, weight, composite_before,
    composite_after, suppressed``; ``composite_before`` is the base
    composite_authenticity before any gap/implausibility multiplier,
    ``composite_after`` is the real final value used for output (identical to
    ``composite_before`` when the relevant enable flag is off), and
    ``suppressed`` reflects whether the row was ultimately removed by any
    later hard filter (set after all filters below have run).

    coverage_density: optional, ``plausibility.read_coverage_density()``'s
    output -- per-taxa_group GBIF/palaeo occurrence density at native (tier-1)
    scale for the current run's region. When supplied, ``eco_checked``
    (below) additionally requires the taxon's own group -- via
    ``_taxon_eco_group()`` -- to be well-covered
    (``_eco_coverage_sufficient()``), not just its kingdom to be one of
    ``ECO_SUPPORT_CHECKED_KINGDOMS``. This closes the gap where a marine fish
    and a well-studied terrestrial mammal both read as equally "checked"
    today, even though GBIF's real coverage for the two can differ by orders
    of magnitude -- an absence for the thin group is a non-signal, not
    evidence of implausibility. Omitted/empty (the default, or any run
    against a plausibility.tsv generated without this data) leaves
    ``eco_checked`` as kingdom-only.
    """
    sample_roles = sample_roles or {}
    sample_udg_treatment = sample_udg_treatment or {}
    config = config or {}
    contaminants = contaminants or set()
    regional_taxa = regional_taxa or {}
    palynology_taxa = palynology_taxa or set()
    fossil_taxa = fossil_taxa or set()
    sample_depths = sample_depths or {}
    fossil_taxa_by_sample = fossil_taxa_by_sample or {}
    fos_evidence_by_sample = fos_evidence_by_sample or {}
    # Tally total reads per sample (all assignments, assigned + unassigned) for normalization.
    _total_reads_per_sample: Dict[str, int] = {}
    _assigned_wt_per_sample: Dict[str, float] = {}
    for a in assignments:
        _total_reads_per_sample[a.sample_id] = _total_reads_per_sample.get(a.sample_id, 0) + 1
        if a.assigned_taxid != "0":
            _assigned_wt_per_sample[a.sample_id] = _assigned_wt_per_sample.get(a.sample_id, 0.0) + a.posterior
    # direct_* track counts for reads assigned exactly to that taxid (not descendants).
    direct_hard: Dict[Tuple[str, str], int] = {}
    direct_wt: Dict[Tuple[str, str], float] = {}
    # Count of direct reads carrying conflicted_cross_clade flag (for direct_conflicted_fraction).
    direct_conf: Dict[Tuple[str, str], int] = {}
    # cum_* are propagated up to all ancestors in one pass — avoids descendants() traversal.
    cum_hard: Dict[Tuple[str, str], int] = {}
    cum_wt: Dict[Tuple[str, str], float] = {}
    # Running sum accumulators instead of lists — same mean/max result, O(1) memory per taxon.
    cum_post_sum: Dict[Tuple[str, str], float] = {}
    cum_conf: Dict[Tuple[str, str], int] = {}
    cum_dmg_sum: Dict[Tuple[str, str], float] = {}
    cum_dmg_cnt: Dict[Tuple[str, str], int] = {}
    cum_dmg_max: Dict[Tuple[str, str], float] = {}
    # Terminus-specific CT/GA accumulators (sum of per-read 5-pos-average rates).
    cum_ct_sum: Dict[Tuple[str, str], float] = {}
    cum_ga_sum: Dict[Tuple[str, str], float] = {}
    # Posterior-weighted sum of per-read mean_hit_uniqueness, for computing taxon-level mean.
    cum_uq_sum: Dict[Tuple[str, str], float] = {}
    # Sum of per-read best_pident, for computing mean_pident (always available,
    # unlike damage stats which need qseq/sseq -- accumulated for every read).
    cum_pident_sum: Dict[Tuple[str, str], float] = {}
    # Sum of per-read best_qcov, for mean_qcov (Identity spoke's coverage discount).
    cum_qcov_sum: Dict[Tuple[str, str], float] = {}
    # Sum of per-read entropy (bits), for mean_entropy (Robustness spoke).
    cum_entropy_sum: Dict[Tuple[str, str], float] = {}
    # Peak (not summed) per-read terminal damage rates, for max_terminus_ct_5p/ga_3p.
    cum_ct_max: Dict[Tuple[str, str], float] = {}
    cum_ga_max: Dict[Tuple[str, str], float] = {}
    # Count of direct reads where the best hit was a barcode locus (for barcode_fraction).
    direct_barcode: Dict[Tuple[str, str], int] = {}
    # Per-(sample,taxid) supporting-loci breakdown: label -> [n_reads, sum_weight] (for
    # locus_breakdown_json). Same "direct reads" scope as direct_barcode/direct_conf above.
    direct_locus: Dict[Tuple[str, str], Dict[str, List[float]]] = {}
    # Per-read read_len for directly-assigned reads (for fragment-length summary stats).
    direct_read_lens: Dict[Tuple[str, str], List[int]] = {}
    coverage: Dict[Tuple[str, str], Dict[str, List[Tuple[int, int, Optional[int]]]]] = {}

    for a in assignments:
        if a.assigned_taxid == "0":
            continue
        dkey = (a.sample_id, a.assigned_taxid)
        direct_hard[dkey] = direct_hard.get(dkey, 0) + 1
        direct_wt[dkey] = direct_wt.get(dkey, 0.0) + a.posterior
        if "conflicted_cross_clade" in a.status:
            direct_conf[dkey] = direct_conf.get(dkey, 0) + 1
        if a.is_barcode_dominant:
            direct_barcode[dkey] = direct_barcode.get(dkey, 0) + 1
        _label = _locus_report_label(a.locus_type)
        _bucket = direct_locus.setdefault(dkey, {}).setdefault(_label, [0.0, 0.0])
        _bucket[0] += 1
        _bucket[1] += a.best_barcode_weight
        if a.read_len is not None:
            direct_read_lens.setdefault(dkey, []).append(int(a.read_len))
        has_coords = a.best_subject_id and a.best_sstart is not None and a.best_send is not None
        if has_coords:
            interval: Tuple[int, int, Optional[int]] = (
                min(int(a.best_sstart), int(a.best_send)),
                max(int(a.best_sstart), int(a.best_send)),
                a.best_slen,
            )
        is_conflicted = "conflicted" in a.status
        # Include ALL reads where qseq was present (damage_computable=True), even when
        # damage_score=0.0. Excluding zero-damage reads creates selection bias: reads
        # where no C happened to fall at the 5' terminus get excluded, leaving only
        # those that had a C there — which inflates the mean on non-damaged samples.
        dmg_available = a.damage_computable
        # Coverage intervals tracked at the direct-assignment level only (not propagated to
        # ancestors), keeping memory O(reads) instead of O(reads × ancestor_depth).
        # Ancestor nodes derive coverage stats solely from directly-assigned reads; their
        # propagated read counts still appear in cum_hard/cum_wt as normal.
        if has_coords:
            coverage.setdefault(dkey, {}).setdefault(a.best_subject_id, []).append(interval)
        # Propagate to all ancestors (including self) in one ancestors() call.
        for anc in taxonomy.ancestors(a.assigned_taxid, include_self=True):
            akey = (a.sample_id, anc)
            cum_hard[akey] = cum_hard.get(akey, 0) + 1
            cum_wt[akey] = cum_wt.get(akey, 0.0) + a.posterior
            cum_post_sum[akey] = cum_post_sum.get(akey, 0.0) + a.posterior
            if is_conflicted:
                cum_conf[akey] = cum_conf.get(akey, 0) + 1
            if dmg_available:
                cum_dmg_sum[akey] = cum_dmg_sum.get(akey, 0.0) + a.damage_score
                cum_dmg_cnt[akey] = cum_dmg_cnt.get(akey, 0) + 1
                # Only let a read's damage_score pull up the taxon's reported peak
                # (max_damage_score) if BOTH terminal windows independently had
                # enough reference-C/reference-G observations to make their rates
                # meaningful. A rate from a denom of 1-2 is close to a coin flip
                # (e.g. 1/1 = "100% damage", 1/2 = "50% damage") -- validated
                # against real demo data that requiring only a combined/one-sided
                # minimum still let single-observation coin flips dominate
                # max_damage_score (0.5-0.75 on a genuinely undamaged simulated
                # sample); requiring BOTH sides independently >= the threshold
                # dropped that same sample's false peak to 0.333 from a single
                # rare coincidence (vs. 0.75 before, and vs. hundreds of reads
                # triggering the old unconditional max). mean_damage_score is
                # unaffected -- it's already correctly diluted by averaging over
                # many reads.
                if (a.damage_ct_denom >= _MIN_DAMAGE_PEAK_EVIDENCE
                        and a.damage_ga_denom >= _MIN_DAMAGE_PEAK_EVIDENCE):
                    d = a.damage_score
                    if d > cum_dmg_max.get(akey, 0.0):
                        cum_dmg_max[akey] = d
                cum_ct_sum[akey] = cum_ct_sum.get(akey, 0.0) + a.damage_ct_5p
                cum_ga_sum[akey] = cum_ga_sum.get(akey, 0.0) + a.damage_ga_3p
                if a.damage_ct_5p > cum_ct_max.get(akey, 0.0):
                    cum_ct_max[akey] = a.damage_ct_5p
                if a.damage_ga_3p > cum_ga_max.get(akey, 0.0):
                    cum_ga_max[akey] = a.damage_ga_3p
            cum_uq_sum[akey] = cum_uq_sum.get(akey, 0.0) + a.posterior * a.mean_hit_uniqueness
            cum_pident_sum[akey] = cum_pident_sum.get(akey, 0.0) + a.best_pident
            cum_qcov_sum[akey] = cum_qcov_sum.get(akey, 0.0) + (a.best_qcov or 0.0)
            cum_entropy_sum[akey] = cum_entropy_sum.get(akey, 0.0) + a.entropy

    rows: Dict[Tuple[str, str], TaxonSummary] = {}
    for (sample, taxid) in cum_hard:
        key = (sample, taxid)
        n_hard = cum_hard[key]
        post_sum = cum_post_sum.get(key, 0.0)
        dmg_cnt = cum_dmg_cnt.get(key, 0)
        n_refs, best_breadth, mean_breadth, max_stack, best_span, top_locus_frac, ev_reads, \
            cov_gini, max_50bp_bin, total_ref_len, n_cov_win, max_pref_ses = \
            _interval_stats(coverage.get(key, {}))
        _organelle_ratio = 1.0
        _organelle_read_frac = 0.0
        _organelle_weight = 1.0
        _organelle_min_ratio = 1.0
        _organelle_gap_weight = 1.0
        _organelle_gap_flag = False
        _eco_implausibility_weight = 1.0
        _eco_implausibility_flag = False
        _barcode_fraction = (
            direct_barcode.get(key, 0) / direct_hard[key]
            if direct_hard.get(key, 0) > 0 else 0.0
        )
        # Computed whenever regional_taxa is supplied, regardless of whether
        # organelle_index is also present -- eco_implausibility_weight below
        # needs this independent of organelle-specific evidence (its whole
        # point is to catch cases organelle_gap_weight structurally can't
        # reach, e.g. a taxon whose best-hit references are all partial-
        # genome deposits). Duplicates the fuller eco_support pass further
        # below (which also needs direct_hard_reads/composite_authenticity to
        # exist first) -- see that pass's comment for the ancestor-NAME
        # handling this shares (matching must include ancestor NAMES, not
        # just ancestor taxids and the row's own name, so a genus-only
        # plausibility entry can rescue a species-level descendant).
        _eco_support_early = False
        if regional_taxa:
            _anc_ids_early = taxonomy.ancestors(taxid, include_self=True)
            _anc_and_self_early = set(_anc_ids_early) | {taxonomy.name(a) for a in _anc_ids_early} | {taxonomy.name(taxid)}
            _eco_match_early = _eco_match_keys(taxid, taxonomy, _anc_and_self_early)
            _eco_support_early = _eco_support_from_regional(_eco_match_early, regional_taxa)
            from .organelle_locus import eco_implausibility_weight as _eco_impl, ECO_SUPPORT_CHECKED_KINGDOMS
            _eco_checked = _taxon_kingdom(taxid, taxonomy) in ECO_SUPPORT_CHECKED_KINGDOMS
            if _eco_checked and coverage_density:
                # A checked kingdom isn't enough on its own -- the
                # taxon's own finer group must also have dense-enough
                # GBIF/palaeo coverage in this region, or an absence from
                # regional_taxa is a sampling gap, not real evidence.
                _eco_checked = _eco_coverage_sufficient(
                    _taxon_eco_group(taxid, taxonomy), coverage_density,
                )
            _eco_implausibility_weight, _eco_implausibility_flag = _eco_impl(
                taxonomy.rank(taxid), eco_support=_eco_support_early, eco_checked=_eco_checked,
            )
        if organelle_index is not None:
            from .organelle_locus import (
                compute_organelle_coverage_stats,
                organelle_locus_weight as _oweight,
                organelle_gap_weight as _ogap,
            )
            _organelle_stats = compute_organelle_coverage_stats(coverage.get(key, {}), organelle_index)
            _organelle_ratio = _organelle_stats.coverage_ratio
            _organelle_read_frac = _organelle_stats.organelle_read_fraction
            _organelle_weight = _oweight(_organelle_stats)
            _organelle_min_ratio = _organelle_stats.min_accession_ratio
            _organelle_gap_weight, _organelle_gap_flag = _ogap(
                _organelle_stats, taxonomy.rank(taxid), n_refs, _barcode_fraction,
                eco_support=_eco_support_early,
            )
        mean_dmg = cum_dmg_sum.get(key, 0.0) / dmg_cnt if dmg_cnt > 0 else 0.0
        max_dmg = cum_dmg_max.get(key, 0.0)
        term_ct = cum_ct_sum.get(key, 0.0) / dmg_cnt if dmg_cnt > 0 else 0.0
        term_ga = cum_ga_sum.get(key, 0.0) / dmg_cnt if dmg_cnt > 0 else 0.0
        max_term_ct = cum_ct_max.get(key, 0.0)
        max_term_ga = cum_ga_max.get(key, 0.0)
        mean_pident = cum_pident_sum.get(key, 0.0) / n_hard if n_hard > 0 else 0.0
        mean_qcov = cum_qcov_sum.get(key, 0.0) / n_hard if n_hard > 0 else 0.0
        mean_entropy = cum_entropy_sum.get(key, 0.0) / n_hard if n_hard > 0 else 0.0
        _W = 50  # bin width for SES calculation
        _ses = (max_50bp_bin * total_ref_len) / (ev_reads * _W) if ev_reads > 0 and total_ref_len > 0 else 0.0
        rows[key] = TaxonSummary(
            taxid=taxid,
            name=taxonomy.name(taxid),
            rank=taxonomy.rank(taxid),
            sample_id=sample,
            direct_hard_reads=direct_hard.get(key, 0),
            direct_weighted_reads=direct_wt.get(key, 0.0),
            direct_conflicted_fraction=(
                direct_conf.get(key, 0) / direct_hard[key]
                if direct_hard.get(key, 0) > 0 else 0.0
            ),
            cumulative_hard_reads=cum_hard[key],
            cumulative_weighted_reads=cum_wt.get(key, 0.0),
            mean_posterior=post_sum / n_hard if n_hard > 0 else 0.0,
            conflicted_reads=cum_conf.get(key, 0),
            evidence_reads=ev_reads,
            unique_references=n_refs,
            best_reference_breadth=best_breadth,
            mean_reference_breadth=mean_breadth,
            best_reference_span=best_span,
            max_stack_depth=max_stack,
            top_locus_fraction=top_locus_frac,
            stack_concentration=max_stack / ev_reads if ev_reads > 0 else 0.0,
            coverage_gini=cov_gini,
            stack_excess_score=_ses,
            n_covered_windows=n_cov_win,
            mean_windows_per_ref=n_cov_win / max(1, n_refs),
            max_per_ref_ses=max_pref_ses,
            effective_ref_length=total_ref_len,
            mean_damage_score=mean_dmg,
            max_damage_score=max_dmg,
            terminus_ct_5p=term_ct,
            terminus_ga_3p=term_ga,
            max_terminus_ct_5p=max_term_ct,
            max_terminus_ga_3p=max_term_ga,
            mean_pident=mean_pident,
            mean_qcov=mean_qcov,
            mean_entropy=mean_entropy,
            mean_hit_uniqueness=cum_uq_sum.get(key, post_sum) / post_sum if post_sum > 0 else 1.0,
            barcode_fraction=_barcode_fraction,
            locus_breakdown_json=json.dumps(
                {
                    label: {"reads": int(cnt), "mean_weight": round(wsum / cnt, 4) if cnt else 0.0}
                    for label, (cnt, wsum) in direct_locus.get(key, {}).items()
                },
                sort_keys=True,
            ),
            **_fragment_length_stats(direct_read_lens.get(key, [])),
            organelle_read_fraction=_organelle_read_frac,
            organelle_coverage_ratio=_organelle_ratio,
            organelle_locus_weight=_organelle_weight,
            organelle_min_accession_ratio=_organelle_min_ratio,
            organelle_gap_weight=_organelle_gap_weight,
            organelle_gap_flag=_organelle_gap_flag,
            eco_implausibility_weight=_eco_implausibility_weight,
            eco_implausibility_flag=_eco_implausibility_flag,
        )

    summary_cfg = config.get("summary", {}) if config else {}
    damage_cfg = config.get("damage", {}) if config else {}
    # Pre-compute kingdom for each unique taxid in rows.  Used for:
    # (1) composite_authenticity damage weight scaling per kingdom, and
    # (2) stacking/SES filter gating (filters only safe for bacteria/archaea).
    _row_kingdoms: Dict[str, str] = {}
    for _, _tid in rows:
        if _tid not in _row_kingdoms:
            _row_kingdoms[_tid] = _taxon_kingdom(_tid, taxonomy)

    # Compute composite_authenticity for all rows (requires all other fields populated).
    # For short-reference kingdoms (fungi/ITS, protist/18S) the damage signal is unreliable
    # with few reads on a ~1 kb reference — down-weight damage and up-weight breadth instead.
    _composite_dmg_w_fungi = float(summary_cfg.get("composite_damage_weight_fungi", 1.0))
    # UDG down-weight config -- deliberately left unset (None) in default_config.toml
    # pending real SC-14/PHP-1 matched-pair validation data (feature_udg_treatment_plan
    # decision 1); a None here is a no-op inside _composite_authenticity(), NOT treated
    # as 0.0. Do not confuse an absent/None key with a validated "no down-weight" value.
    _udg_full_w_raw = damage_cfg.get("composite_damage_weight_udg_full")
    _composite_dmg_w_udg_full = float(_udg_full_w_raw) if _udg_full_w_raw is not None else None
    _udg_partial_w_raw = damage_cfg.get("composite_damage_weight_udg_partial")
    _composite_dmg_w_udg_partial = float(_udg_partial_w_raw) if _udg_partial_w_raw is not None else None
    # enable_organelle_gap_filter: EXPERIMENTAL, default off -- multiplies
    # composite_authenticity by organelle_gap_weight (see organelle_locus.py).
    # Only affects a row when organelle_gap_flag actually fired (all 4
    # signals agreed);
    # otherwise organelle_gap_weight is 1.0 and this is a no-op. Kept behind
    # this flag for a clean, reversible A/B against the current baseline
    # rather than silently changing composite_authenticity for everyone.
    _enable_organelle_gap = bool(summary_cfg.get("enable_organelle_gap_filter", False))
    if _enable_organelle_gap and not regional_taxa:
        import warnings
        warnings.warn(
            "enable_organelle_gap_filter is on but no regional_taxa (ecological "
            "plausibility) data was supplied, so eco_support is False for every "
            "taxon and the gate falls back to its original 4-signal design "
            "(rank/reference-count/barcode/coverage-ratio only). That design was "
            "found to wrongly suppress real ground-truth calls in taxonomically "
            "diverse (eukaryote-heavy) communities -- run 'fillet plausibility' "
            "to generate a regional-taxa table and pass it as --regional-taxa "
            "before relying on this filter. See organelle_locus.py's "
            "organelle_gap_weight() docstring for details.",
            stacklevel=2,
        )
    # enable_eco_implausibility_filter: EXPERIMENTAL, default off -- same
    # reversible-A/B posture as enable_organelle_gap_filter above. Multiplies
    # composite_authenticity by eco_implausibility_weight, independent of
    # organelle-specific evidence (see TaxonSummary.eco_implausibility_weight
    # and organelle_locus.eco_implausibility_weight's docstring). Only
    # affects a row when eco_implausibility_flag actually fired (species-rank,
    # eco_support confidently False, kingdom is one plausibility.py actually
    # checks); otherwise the weight is 1.0 and this is a no-op.
    _enable_eco_implausibility = bool(summary_cfg.get("enable_eco_implausibility_filter", False))
    _audit_pending: Dict[Tuple[str, str], Dict[str, Any]] = {}
    for (_sid, _tid), row in rows.items():
        _kdom = _row_kingdoms.get(_tid, "unknown")
        _dmg_w = _composite_dmg_w_fungi if _kdom in _SHORT_REF_KINGDOMS else 1.0
        # "unknown" is deliberately treated identically to "none" here (see
        # sample_udg_treatment docstring above) -- .get() default already covers both,
        # since neither string matches the "full"/"partial" branches inside
        # _composite_authenticity().
        _udg = sample_udg_treatment.get(_sid, "none")
        row.composite_authenticity = _composite_authenticity(
            row,
            damage_weight=_dmg_w,
            udg_treatment=_udg,
            udg_full_damage_weight=_composite_dmg_w_udg_full,
            udg_partial_damage_weight=_composite_dmg_w_udg_partial,
        )
        _composite_before = row.composite_authenticity
        if _enable_organelle_gap and row.organelle_gap_flag:
            row.composite_authenticity *= row.organelle_gap_weight
        if _enable_eco_implausibility and row.eco_implausibility_flag:
            row.composite_authenticity *= row.eco_implausibility_weight
        if plausibility_audit_log is not None and (row.organelle_gap_flag or row.eco_implausibility_flag):
            _category = (
                "organelle_gap_flag" if row.organelle_gap_flag else "eco_implausibility_flag"
            )
            _weight = (
                row.organelle_gap_weight if row.organelle_gap_flag else row.eco_implausibility_weight
            )
            _audit_pending[(_sid, _tid)] = {
                "sample_id": _sid,
                "taxid": _tid,
                "name": row.name,
                "plausibility_category": _category,
                "weight": _weight,
                "composite_before": _composite_before,
                "composite_after": row.composite_authenticity,
                "suppressed": False,
            }

    negative_samples = {s for s, role in sample_roles.items() if str(role).lower() in {"negative", "neg", "blank", "control_negative", "extraction_blank", "library_blank"}}
    neg_by_tax: Dict[str, float] = {}
    for (sample, taxid), row in rows.items():
        if sample in negative_samples:
            neg_by_tax[taxid] = neg_by_tax.get(taxid, 0.0) + row.cumulative_weighted_reads
    min_reads_flag = int(summary_cfg.get("min_cumulative_reads_for_confident_call", 3))
    min_breadth_flag = float(summary_cfg.get("min_best_reference_breadth_for_confident_call", 0.0))
    max_top_locus = float(summary_cfg.get("max_top_locus_fraction", 0.80))
    # Hard filter: remove taxa where stack_concentration >= threshold (conserved-locus FPs).
    # stack_concentration = max_stack_depth / evidence_reads. FP taxa from conserved mtDNA
    # positions have all reads at one site (stk ≈ 0.2–1.0), while genuine taxa with reads
    # spread across a genome have stk ≈ 0.004–0.02. Default 1.01 = disabled.
    max_stk_hard = float(summary_cfg.get("max_stack_concentration_filter", 1.01))
    if max_stk_hard <= 1.0:
        stacked_fp_keys = [
            k for k, row in rows.items()
            if row.stack_concentration >= max_stk_hard
            and row.cumulative_hard_reads >= min_reads_flag
            and _row_kingdoms.get(row.taxid, "unknown") in _STACKING_FILTER_KINGDOMS
        ]
        for k in stacked_fp_keys:
            if filter_removal_log is not None:
                filter_removal_log[k] = "max_stack_concentration_filter"
            del rows[k]
    # Hard filter: reference-relative stacking (default 0.0 = disabled for both).
    # min_mean_windows_per_ref: remove taxa whose reads don't cover multiple distinct
    #   50bp genomic windows per accession. Stacking FPs sit in 1-2 windows; genuine
    #   TPs with even a partial genome spread across many windows.
    # max_per_ref_ses_filter: per-accession SES cap. Global SES can be diluted when
    #   one stacked accession is outnumbered by many clean ones; per-ref SES catches it.
    min_win_per_ref = float(summary_cfg.get("min_mean_windows_per_ref", 0.0))
    max_pref_ses_hard = float(summary_cfg.get("max_per_ref_ses_filter", 0.0))
    if min_win_per_ref > 0.0 or max_pref_ses_hard > 0.0:
        ref_stacking_fp_keys = [
            k for k, row in rows.items()
            if row.cumulative_hard_reads >= min_reads_flag
            and row.evidence_reads > 0  # skip ancestor-only rows (dkey-only coverage gives ev=0)
            and _row_kingdoms.get(row.taxid, "unknown") in _STACKING_FILTER_KINGDOMS
            and (
                (min_win_per_ref > 0.0 and row.mean_windows_per_ref < min_win_per_ref)
                or (max_pref_ses_hard > 0.0 and row.max_per_ref_ses > max_pref_ses_hard)
            )
        ]
        for k in ref_stacking_fp_keys:
            if filter_removal_log is not None:
                filter_removal_log[k] = "min_mean_windows_per_ref_or_max_per_ref_ses_filter"
            del rows[k]
    # Soft rank promotion: instead of hard-removing low-windows taxa, zero their direct reads
    # so that reads float up to the nearest surviving ancestor via the cascade cleanup below.
    # The initial cumulative-propagation pass already counted these reads at all ancestors, so
    # ancestor cumulative counts are unchanged — only the direct attribution moves upward.
    # Evidence shows ~60-66% of affected reads land at a TP ancestor (e.g. Eukaryota), while
    # the remainder land at higher FP ancestors or vanish from the tree; no ground-truth taxa
    # are affected at threshold ≤ 1.5.  Default 0.0 = disabled.
    # Recommended value: 1.2 (catches clear single-window stacking without demoting Rodentia
    # and other genuine broad-LCA taxa that naturally sit in the 1.4-1.5 range).
    # Use min_mean_windows_per_ref (hard filter above) when you want complete removal instead.
    # CLI: --windows-rank-promote-threshold N
    win_promote_thresh = float(summary_cfg.get("windows_rank_promote_threshold", 0.0))
    if win_promote_thresh > 0.0:
        _WIN_PROMOTE_KINGDOMS = _STACKING_FILTER_KINGDOMS | _EUK_STACKING_KINGDOMS
        for k, row in rows.items():
            if (
                row.mean_windows_per_ref > 0.0
                and row.mean_windows_per_ref < win_promote_thresh
                and row.evidence_reads > 0      # skip ancestor-only passthrough nodes
                and row.direct_hard_reads >= min_reads_flag
                and _row_kingdoms.get(row.taxid, "unknown") in _WIN_PROMOTE_KINGDOMS
            ):
                row.direct_hard_reads = 0
                row.direct_weighted_reads = 0.0
                row.windows_capped = True
    # Global SES hard filter (standalone): remove taxa with stack_excess_score above threshold.
    # Use --ses-filter alone only when your TP organisms are well-represented across the whole
    # genome in NT; some genuine taxa (e.g. organisms with unusual NT coverage) can have high SES.
    # Suggested value: 2000 for most bacterial scenarios (TP max observed: ~1244, S. maltophilia).
    max_ses_hard = float(summary_cfg.get("max_stack_excess_score_filter", 0.0))
    if max_ses_hard > 0.0:
        ses_fp_keys = [
            k for k, row in rows.items()
            if row.cumulative_hard_reads >= min_reads_flag
            and row.stack_excess_score > max_ses_hard
            and _row_kingdoms.get(row.taxid, "unknown") in _STACKING_FILTER_KINGDOMS
        ]
        for k in ses_fp_keys:
            if filter_removal_log is not None:
                filter_removal_log[k] = "max_stack_excess_score_filter"
            del rows[k]
    # Hard filter: extreme stacking for eukaryotes (plants, animals, fungi, other eukaryota).
    # Plants/animals are excluded from the main _STACKING_FILTER_KINGDOMS because TP organelle
    # signals can look stacked when reads concentrate on conserved cp/mt gene positions, and the
    # per-ref SES for TP-ancestor nodes (Eukaryota, Metazoa, Boreoeutheria) can exceed typical
    # FP thresholds.  However, when both stk AND windows are simultaneously extreme (stk ≥ 0.93,
    # windows < 3 per ref), no genuine coverage breadth exists at all — this is only possible for
    # a cross-genus conserved-locus hit like Tresanthera condamineoides (stk=0.997, 2 refs,
    # 1.5 win).  Safe TP plants/animals always cover multiple distinct windows even on the most
    # conserved cp/mt gene positions (e.g. Ursus arctos, Hedera helix, Pinus, Vaccinium,
    # Calluna, Sambucus racemosa all survive this filter).
    # Default: 0.93 (on by default).  Disable with 0.0; tighten with a higher value.
    # NOTE: the original SES+windows filter was abandoned for mixed-kingdom because
    # TP-ancestor nodes (Boreoeutheria, Metazoa) had high SES+low windows.  This euk-stk
    # filter uses a different metric (stk, not SES) and a much stricter threshold, so the
    # risk is lower — but validate the false-negative rate on realistic simulated aDNA
    # data before treating this as fully calibrated.
    max_stk_euk = float(summary_cfg.get("max_stack_concentration_filter_eukaryotes", 0.93))
    max_win_euk = float(summary_cfg.get("max_stack_concentration_filter_eukaryotes_max_windows", 3.0))
    if max_stk_euk > 0.0:
        euk_stk_fp_keys = [
            k for k, row in rows.items()
            if row.stack_concentration >= max_stk_euk
            and (max_win_euk <= 0 or row.mean_windows_per_ref < max_win_euk)
            and row.cumulative_hard_reads >= min_reads_flag
            and _row_kingdoms.get(row.taxid, "unknown") in _EUK_STACKING_KINGDOMS
        ]
        for k in euk_stk_fp_keys:
            if filter_removal_log is not None:
                filter_removal_log[k] = "max_stack_concentration_filter_eukaryotes"
            del rows[k]
    # Hard filter: minimum unique references required for species-level calls.
    # A species assignment backed by a single reference accession has no cross-accession
    # corroboration and is easily caused by a cross-genus conserved sequence (e.g. wolf reads
    # uniquely mapping to the single Cuon alpinus accession in NT).  Demotes to parent by
    # deletion — reads re-aggregate at the parent during cumulative pass.
    # Default: 0 = disabled.  Recommended: 2 (require ≥ 2 distinct references).
    min_unique_refs_species = int(summary_cfg.get("min_unique_references_for_species", 0))
    _SPECIES_RANKS = {"species", "subspecies", "strain", "isolate", "varietas", "forma"}
    if min_unique_refs_species > 0:
        single_ref_fp_keys = [
            k for k, row in rows.items()
            if row.unique_references > 0  # 0 means no position data — skip
            and row.unique_references < min_unique_refs_species
            and row.rank in _SPECIES_RANKS
            and row.cumulative_hard_reads >= min_reads_flag
        ]
        for k in single_ref_fp_keys:
            if filter_removal_log is not None:
                filter_removal_log[k] = "min_unique_references_for_species"
            del rows[k]
    # Combined SES + low-windows filter (safer): remove taxa where reads are extremely stacked
    # (high SES) AND cover very few distinct genomic windows (low mean_windows_per_ref).
    # This combination is the fingerprint of conserved-locus cross-clade FPs (Laurasiatheria,
    # Actinopterygii, plant superclades).
    #
    # WARNING: UNSAFE when simulated/expected taxa include large-genome eukaryotes (animals,
    # plants). TP-ancestors of animals/plants also show SES > 40K AND windows < 15 because
    # reads from many species are assigned to high-level LCA nodes, each reference getting only
    # a few windows covered. E.g. Eukaryota (SES=1.2M, wins=14.4), Metazoa (SES=813K, wins=7.6),
    # Boreoeutheria (SES=917K, wins=6.8), Canis genus (SES=116K, wins=12.8) — all would be
    # wrongly removed. Only apply this filter for bacteria-only datasets where the windows/ref
    # cutoff reliably separates large-genome cross-clade FPs from genuine bacterial TP-ancestors.
    # Calibration for bac-only: --ses-combined-filter 40000 --ses-combined-max-windows 15.
    ses_combined_threshold = float(summary_cfg.get("ses_combined_filter", 0.0))
    ses_combined_max_windows = float(summary_cfg.get("ses_combined_max_windows_per_ref", 5.0))
    if ses_combined_threshold > 0.0:
        combined_ses_fp_keys = [
            k for k, row in rows.items()
            if row.cumulative_hard_reads >= min_reads_flag
            and row.stack_excess_score > ses_combined_threshold
            and row.mean_windows_per_ref < ses_combined_max_windows
            and _row_kingdoms.get(row.taxid, "unknown") in _STACKING_FILTER_KINGDOMS
        ]
        for k in combined_ses_fp_keys:
            if filter_removal_log is not None:
                filter_removal_log[k] = "ses_combined_filter"
            del rows[k]
    # Conflicted-read fraction filter: remove taxa where an overwhelming fraction of their
    # direct reads are flagged conflicted_cross_clade (hits span multiple orders/classes).
    # Signature of conserved-locus cross-species FPs — e.g. bison mt reads assigned to
    # Delphinidae because cetacean sequences dominate the hit list for conserved positions.
    # Applied ONLY at genus/species rank by default to avoid removing legitimate high-level
    # LCA nodes (family/order naturally accumulate cross-clade reads from ambiguous reads).
    # Enable with min_confident_read_fraction < 1.0 in [summary] or via CLI flag.
    # Safe default: disabled (1.0). Suggested value: 0.15 (keep if ≥15% of reads clean).
    min_conf_frac = float(summary_cfg.get("min_confident_read_fraction", 1.0))
    _low_rank_filter_ranks = {"species", "subspecies", "strain", "genus", "tribe", "subtribe"}
    if min_conf_frac < 1.0:
        conf_fp_keys = [
            k for k, row in rows.items()
            if row.direct_hard_reads >= min_reads_flag
            and row.rank in _low_rank_filter_ranks
            and row.direct_conflicted_fraction > (1.0 - min_conf_frac)
        ]
        for k in conf_fp_keys:
            if filter_removal_log is not None:
                filter_removal_log[k] = "min_confident_read_fraction"
            del rows[k]
    # Stack-exclusion robustness check: for each taxon showing meaningful stacking
    # (stack_concentration > 0.05), remove reads from stacked 50bp bins and test
    # whether the assignment still holds.  Kingdom-agnostic — safe for eukaryotes
    # because short references (organelle/barcode) are flagged rather than removed.
    # Disabled by default; enable with stack_exclusion_enabled=True in [summary].
    stack_excl_enabled = bool(summary_cfg.get("stack_exclusion_enabled", False))
    if stack_excl_enabled:
        stack_excl_min_ref = int(summary_cfg.get("stack_exclusion_min_ref_length", 1000))
        stack_excl_k = float(summary_cfg.get("stack_exclusion_depth_multiplier", 5.0))
        stack_excl_min_abs = int(summary_cfg.get("stack_exclusion_min_abs_stack_depth", 3))
        stack_excl_min_reads = int(summary_cfg.get("stack_exclusion_min_non_stack_reads", min_reads_flag))
        stack_excl_min_breadth = float(summary_cfg.get("stack_exclusion_min_non_stack_breadth", 0.02))
        stack_fp_keys = []
        for k, row in rows.items():
            if row.cumulative_hard_reads < min_reads_flag or row.evidence_reads == 0:
                continue
            cov = coverage.get(k, {})
            if not cov:
                continue
            ns_reads, ns_breadth, ref_len = _stack_excluded_stats(
                cov, depth_multiplier=stack_excl_k, min_abs_stack_depth=stack_excl_min_abs
            )
            row.non_stack_reads = ns_reads
            row.stack_excluded_breadth = ns_breadth
            row.best_ref_length = ref_len
            if ref_len < stack_excl_min_ref:
                # Reference too short to reliably detect within-locus stacking.
                row.stacking_status = "short_reference_unassessable"
                continue
            # Only engage when meaningful stacking is present: stk > 10% AND at least
            # min_abs_stack_depth reads concentrated at a single position.
            approx_max_stack = round(row.stack_concentration * max(row.evidence_reads, 1))
            if row.stack_concentration <= 0.10 or approx_max_stack < stack_excl_min_abs:
                continue
            # Robustness test: does sufficient non-stack evidence remain?
            if ns_reads >= stack_excl_min_reads and ns_breadth >= stack_excl_min_breadth:
                row.stacking_status = "stacking_present_but_supported"
            else:
                row.stacking_status = "stacking_fp"
                stack_fp_keys.append(k)
        for k in stack_fp_keys:
            if filter_removal_log is not None:
                filter_removal_log[k] = "stack_exclusion_robustness"
            del rows[k]
    # Per-kingdom minimum-reads filter for short-reference kingdoms (fungi ITS, protists).
    # Stacking/SES filters are disabled for these kingdoms, so a low-read hit has no
    # secondary quality gate.  min_reads_fungi defaults to the global min_reads when not set,
    # keeping the filter transparent unless explicitly enabled.
    min_reads_fungi = int(summary_cfg.get("min_reads_fungi", min_reads_flag))
    if min_reads_fungi > min_reads_flag:
        fungi_low_reads_keys = [
            k for k, row in rows.items()
            if _row_kingdoms.get(row.taxid, "unknown") in _SHORT_REF_KINGDOMS
            and row.cumulative_hard_reads < min_reads_fungi
        ]
        for k in fungi_low_reads_keys:
            if filter_removal_log is not None:
                filter_removal_log[k] = "min_reads_fungi"
            del rows[k]
    # Composite-authenticity hard filter: remove taxa below the minimum composite score.
    # composite_authenticity is a weighted combination of breadth, posterior, damage, and SES
    # (range 0–1). Low values indicate reads concentrated on conserved loci shared across many
    # taxa (e.g. plant cp gene families), which is the hallmark of cross-family FPs.
    # Only applied to taxa with cumulative_hard_reads >= min_reads_flag to protect low-read
    # but genuine detections (e.g. trace ancient DNA from rare species). Default 0.0 = disabled.
    # direct_hard_reads > 0 guard: skip pure ancestor/LCA-passthrough rows (direct_hard_reads == 0).
    # Such rows never accumulate their own direct coverage (best_reference_breadth,
    # mean_windows_per_ref, stack_excess_score, max_per_ref_ses all stay at their zero/absent
    # defaults) while cumulative_hard_reads is typically HIGH (it aggregates every descendant),
    # so they get no protection from the min_reads_flag exemption above and _composite_authenticity
    # mathematically floors at 0.31-0.50 regardless of real evidence quality.
    # Deliberately keyed on direct_hard_reads rather than evidence_reads: evidence_reads==0
    # does not always mean "ancestor row" -- a real direct detection (direct_hard_reads > 0)
    # can still have evidence_reads == 0 if its hits carry no usable subject coordinates
    # (missing best_sstart/best_send/best_subject_id, e.g. a malformed or coordinate-free hit
    # table), since coverage/evidence_reads is derived purely from those coordinates. Such a
    # row is a genuine detection, not an ancestor passthrough, and must not silently bypass this
    # filter the way a true ancestor row is meant to. The sibling stacking filters
    # (min_mean_windows_per_ref/max_per_ref_ses_filter, windows_rank_promote_threshold,
    # stack_exclusion_robustness) still guard on evidence_reads == 0 for their own coverage-shape
    # metrics (which are equally undefined without coordinates regardless of direct_hard_reads);
    # this hard filter is the one place a coordinate-free direct detection must still be checked.
    min_comp_hard = float(summary_cfg.get("min_composite_authenticity", 0.0))
    if min_comp_hard > 0.0:
        comp_low_keys = [
            k for k, row in rows.items()
            if row.composite_authenticity < min_comp_hard
            and row.cumulative_hard_reads >= min_reads_flag
            and row.direct_hard_reads > 0
        ]
        for k in comp_low_keys:
            if filter_removal_log is not None:
                filter_removal_log[k] = "min_composite_authenticity"
            del rows[k]
    # Name-based node suppression: remove NCBI taxonomy "bucket" nodes that are always noise.
    # Three categories:
    #   (1) "X (in: Y)" — NCBI's leftover-grouping notation for sequences not classified to a
    #       named species within clade Y; these are never the target taxon.
    #   (2) "environmental samples" — a meta-taxon for bulk environmental sequences; not informative.
    #   (3) "uncultured X" — uncharacterised isolates; uninformative at species level.
    # These nodes do not appear as ancestors of named species in NCBI taxonomy, so suppressing
    # them cannot create false negatives. Default True when enabled via mode profile.
    if bool(summary_cfg.get("suppress_unclassified_nodes", False)):
        _NCBI_BUCKET_NODES = frozenset({
            "unclassified sequences", "unclassified entries",
            "other sequences", "environmental samples",
            "artificial sequences", "synthetic constructs",
        })
        def _is_noise_node(name: str) -> bool:
            lname = name.lower()
            return (
                " (in: " in name
                or lname.startswith("environmental samples")
                or lname.startswith("uncultured ")
                or lname.startswith("unclassified sequences")
                or lname.startswith("unclassified entries")
                or lname in _NCBI_BUCKET_NODES
            )
        noise_keys = [k for k, row in rows.items() if _is_noise_node(row.name)]
        for k in noise_keys:
            if filter_removal_log is not None:
                filter_removal_log[k] = "suppress_unclassified_nodes"
            del rows[k]
    # Minimum direct-reads output filter: suppress taxa called with too few direct reads.
    # Passthrough ancestor nodes (direct_hard_reads == 0) are always kept — they provide
    # tree structure. Default 5 prevents 1-4-read noise/stacking artefacts from cluttering
    # the output. Set to 1 to disable. CLI: --min-direct-reads N
    min_direct_reads_out = int(summary_cfg.get("min_direct_reads_for_output", 5))
    if min_direct_reads_out > 1:
        low_direct_keys = [
            k for k, row in rows.items()
            if 0 < row.direct_hard_reads < min_direct_reads_out
        ]
        for k in low_direct_keys:
            if filter_removal_log is not None:
                filter_removal_log[k] = "min_direct_reads_for_output"
            del rows[k]
    # Cascade cleanup: after all hard filters, remove ancestor passthrough nodes that no
    # longer have any live descendants.  These arise when a species is removed by a hard
    # filter (e.g. euk stacking filter removes Tresanthera condamineoides) but the parent
    # genus node was already written into rows with cumulative reads from that species.
    # Without cleanup, the genus persists with dir=0 and an orphaned cumulative count that
    # points to reads that were just deemed FPs.  Only runs when any hard filter is active.
    # Must list EVERY filter above that can del rows[k] -- min_direct_reads_out defaulting
    # to 5 (>1) means this was almost always True in practice regardless, which is why four
    # filters (max_stack_concentration_filter, the reference-relative stacking pair, and
    # min_reads_fungi/suppress_unclassified_nodes) were missing from this list undetected:
    # a run that explicitly disables min_direct_reads_for_output (--min-direct-reads 1) while
    # relying on one of those four alone would silently skip cascade cleanup, leaving ghost
    # ancestor nodes with cumulative counts pointing at reads from taxa just deleted as FPs.
    _hard_filter_active = (
        max_stk_hard <= 1.0
        or (min_win_per_ref > 0.0 or max_pref_ses_hard > 0.0)
        or max_stk_euk > 0.0
        or min_unique_refs_species > 0
        or ses_combined_threshold > 0.0
        or min_conf_frac < 1.0
        or stack_excl_enabled
        or max_ses_hard > 0.0
        or min_comp_hard > 0.0
        or min_reads_fungi > min_reads_flag
        or bool(summary_cfg.get("suppress_unclassified_nodes", False))
        or min_direct_reads_out > 1
        or win_promote_thresh > 0.0
    )
    if _hard_filter_active:
        # Mark every ancestor of a still-live (dir > 0) node as needed.
        _needed_ancestors: set = set()
        for (_, taxid), row in rows.items():
            if row.direct_hard_reads > 0:
                t = taxonomy.parent(taxid)
                while t and t not in _needed_ancestors:
                    _needed_ancestors.add(t)
                    t = taxonomy.parent(t)
        _ghost_keys = [
            k for k, row in rows.items()
            if row.direct_hard_reads == 0
            and row.taxid not in _needed_ancestors
        ]
        for k in _ghost_keys:
            if filter_removal_log is not None:
                filter_removal_log[k] = "cascade_cleanup_orphaned_ancestor"
            del rows[k]
    phylo_factor = int(summary_cfg.get("incongruent_with_dominant_dominant_factor", 10))
    phylo_min = phylo_factor * min_reads_flag
    # A family must have >= this fraction of sample direct reads to be "dominant".
    # Prevents low-count off-target families from self-qualifying as dominant.
    incongruent_dominant_frac = float(summary_cfg.get("incongruent_dominant_fraction", 0.01))

    # Build per-sample set of "dominant" family-level ancestors (taxa with many reads).
    # Used to flag low-count taxa that are phylogenetically remote from the main signal.
    _FAM_RANKS = ["family", "superfamily"]
    _ORD_RANKS = ["order", "suborder", "infraorder", "superorder"]

    def _fam_or_ord(taxid: str) -> Optional[str]:
        fam = taxonomy.ranked_ancestor(taxid, _FAM_RANKS)
        return fam if fam else taxonomy.ranked_ancestor(taxid, _ORD_RANKS)

    # Per-sample total direct reads (for fraction-based dominant threshold).
    sample_direct_totals: Dict[str, int] = {}
    for (sample, _), row in rows.items():
        sample_direct_totals[sample] = sample_direct_totals.get(sample, 0) + row.direct_hard_reads

    dominant_clades: Dict[str, Set[str]] = {}  # sample_id → set of family/order taxids
    for (sample, taxid), row in rows.items():
        sample_total = sample_direct_totals.get(sample, 0)
        dom_threshold = max(float(phylo_min), incongruent_dominant_frac * sample_total)
        if (sample not in negative_samples
                and row.direct_hard_reads > 0
                and row.cumulative_hard_reads >= dom_threshold):
            clade = _fam_or_ord(taxid)
            if clade:
                dominant_clades.setdefault(sample, set()).add(clade)

    for row in rows.values():
        neg = neg_by_tax.get(row.taxid, 0.0)
        row.negative_weighted_reads = neg
        denom = row.cumulative_weighted_reads + neg
        row.blank_fraction = neg / denom if denom > 0 else 0.0
        flags = []
        if neg > 0 and row.sample_id not in negative_samples:
            flags.append("negative_control_overlap")
        if row.conflicted_reads > 0:
            flags.append("conflicted_reads_present")
        if row.cumulative_hard_reads < min_reads_flag:
            flags.append("low_read_support")
        if row.evidence_reads > 0 and row.unique_references > 0 and row.best_reference_breadth == 0:
            flags.append("no_reference_length_for_breadth")
        if min_breadth_flag and row.best_reference_breadth < min_breadth_flag and row.cumulative_hard_reads >= min_reads_flag:
            flags.append("low_reference_breadth")
        # stacked_locus_warning: fires when most reads pile on a single locus.
        # Uses stack_concentration (peak depth / total reads) rather than top_locus_fraction
        # because top_locus_fraction is per-reference and mis-fires on multi-reference taxa.
        if row.cumulative_hard_reads >= min_reads_flag and row.stack_concentration >= max_top_locus:
            flags.append("stacked_locus_warning")
        # high_ses_warning: fires when stack_excess_score is high relative to a typical TP.
        # SES > 2000 is the fingerprint of conserved-locus cross-clade FPs; TPs rarely exceed
        # ~1250 even for unevenly-covered organisms. Also fires for mean_windows_per_ref < 3
        # (fewer than 3 distinct genomic regions covered — consistent with conserved-locus hits).
        if row.cumulative_hard_reads >= min_reads_flag and (
            row.stack_excess_score > 2000.0
            or (row.mean_windows_per_ref > 0.0 and row.mean_windows_per_ref < 3.0)
        ):
            flags.append("high_ses_warning")
        # single_reference_species: species/subspecies call backed by only one reference accession.
        # One unique ref provides no cross-accession corroboration — easy to produce from a
        # cross-genus conserved sequence that happens to be the only accession for that taxon
        # (e.g. Cuon alpinus from wolf reads, Sambucus glauca from elderberry reads).
        # This is a WARNING flag only; the hard filter is min_unique_references_for_species.
        if (row.rank in _SPECIES_RANKS
                and row.unique_references == 1
                and row.direct_hard_reads > 0):
            flags.append("single_reference_species")
        # Flag taxa whose family is absent from the sample's dominant clades.
        if (row.sample_id not in negative_samples
                and row.direct_hard_reads > 0):
            dom = dominant_clades.get(row.sample_id, set())
            if dom:
                clade = _fam_or_ord(row.taxid)
                if clade and clade not in dom:
                    flags.append("incongruent_with_dominant")
        if contaminants and (row.taxid in contaminants or row.name in contaminants):
            flags.append("user_contaminant")
        if row.stacking_status == "stacking_present_but_supported":
            flags.append("stacking_present_but_supported")
        elif row.stacking_status == "short_reference_unassessable":
            flags.append("short_reference_unassessable")
        if row.windows_capped:
            flags.append("windows_rank_promoted")
        # short_fragment_only: informational resolution caveat only — does not affect
        # confidence_tier (deliberately excluded from that section's warn_flags set below)
        # or which taxa/read counts appear in the output.
        if row.short_fragment_only:
            flags.append("short_fragment_only")
        row.flags = ";".join(flags)

    # ── Normalization (Item 17) ──────────────────────────────────────────────
    for row in rows.values():
        # Use user-supplied depth if provided, else total reads seen in assignments.
        depth = sample_depths.get(row.sample_id) or _total_reads_per_sample.get(row.sample_id, 0)
        if depth > 0:
            row.reads_per_million = row.cumulative_hard_reads / depth * 1_000_000
            row.weighted_per_million = row.cumulative_weighted_reads / depth * 1_000_000
        total_wt = _assigned_wt_per_sample.get(row.sample_id, 0.0)
        if total_wt > 0:
            row.relative_abundance = row.cumulative_weighted_reads / total_wt

    # ── Multi-proxy authenticity tier (Item 3) ───────────────────────────────
    _auth_cfg = config.get("authenticity", {})
    _dmg_tier1 = float(_auth_cfg.get("damage_tier1", 0.05))
    _dmg_tier2 = float(_auth_cfg.get("damage_tier2", 0.02))
    _min_breadth = float(_auth_cfg.get("min_breadth", 0.05))
    _min_posterior = float(_auth_cfg.get("min_posterior", 0.75))
    _max_blank = float(_auth_cfg.get("max_blank_fraction", 0.10))
    _badges = {1: "★", 2: "●", 3: "◆", 4: "▲", 5: "○", 0: "✕"}
    _pch    = {1: 8,   2: 16,  3: 18,  4: 17,  5: 1,  0: 4}

    for row in rows.values():
        if row.sample_id in negative_samples:
            continue
        # Check eco/pal/fos support by taxid, name, or ancestors. regional_taxa/
        # palynology_taxa/fossil_taxa are keyed by NAME when the source table has no
        # taxid column (true for every hand-curated plausibility.tsv to date), so the
        # match set must include ancestor NAMES, not just ancestor taxids -- a
        # genus-only plausibility entry (e.g. "Callitris") previously could never
        # rescue a species-level descendant call ("Callitris rhomboidea") because only
        # the row's own name was added, never its ancestors' names. Confirmed live
        # against Australia-megafauna-45kya/Metadata/plausibility.tsv, which lists
        # "Callitris"/"Xanthorrhoea" genus rows only -- both real ground-truth species
        # calls were silently un-rescuable before this fix.
        _anc_ids = taxonomy.ancestors(row.taxid, include_self=True)
        anc_and_self = set(_anc_ids) | {taxonomy.name(a) for a in _anc_ids} | {row.name}
        # bool(X and ...) not "X and bool(...)": when regional_taxa/palynology_taxa/
        # fossil_taxa is falsy (the common case -- e.g. an empty set/dict when that
        # data source wasn't supplied to this run), a bare "X and bool(...)" short-
        # circuits to X ITSELF (e.g. a literal set()), not False -- these 3 fields
        # are documented/typed as bool and every downstream consumer (the XLSX
        # writer in particular) assumes that; a raw set()/dict() here previously
        # crashed write_supplementary_report()'s XLSX export ("Cannot convert
        # set() to Excel") and silently wrote the literal string "set()" into
        # taxon_summary.tsv's pal_support column for any run without a palynology
        # table (i.e. nearly every real run to date).
        row.eco_support = _eco_support_from_regional(_eco_match_keys(row.taxid, taxonomy, anc_and_self), regional_taxa)
        row.pal_support = bool(palynology_taxa and (anc_and_self & palynology_taxa))
        # Per-sample (site/age-resolved) fossil support takes priority over the batch-wide set
        _sample_fos = fossil_taxa_by_sample.get(row.sample_id) if fossil_taxa_by_sample else None
        if _sample_fos is not None:
            row.fos_support = bool(anc_and_self & _sample_fos)
            if row.fos_support:
                row.fos_evidence_text = "; ".join(fos_evidence_by_sample.get(row.sample_id, []))
        else:
            row.fos_support = bool(fossil_taxa and (anc_and_self & fossil_taxa))
        # Count independent positive evidence lines
        ev = [
            row.mean_damage_score >= _dmg_tier2,
            row.best_reference_breadth >= _min_breadth,
            row.mean_posterior >= _min_posterior,
            # Blank fraction only counts as positive evidence when negatives exist in the batch.
            bool(negative_samples) and row.blank_fraction <= _max_blank and row.sample_id not in negative_samples,
            bool(row.eco_support),
            bool(row.pal_support),
            bool(row.fos_support),
        ]
        n = sum(ev)
        row.n_support_lines = n
        flagged = "user_contaminant" in row.flags or row.blank_fraction > 0.5
        # Reuse the stacking warning flags already computed in the flags-assembly loop
        # above (stacked_locus_warning/high_ses_warning) rather than recomputing them
        # from stack_concentration/stack_excess_score/mean_windows_per_ref here. Without
        # this, a single-locus stacking FP with modest breadth/damage/posterior and
        # low blank-fraction could reach Tier 1 -- the GUI's highest-confidence badge --
        # even though these same flags (and the correlated low composite_authenticity)
        # independently mark it as a likely conserved-locus cross-clade false positive.
        _row_flag_set = set(row.flags.split(";")) if row.flags else set()
        has_stacking_warning = bool({"stacked_locus_warning", "high_ses_warning"} & _row_flag_set)
        if flagged:
            t = 0
        elif n >= 4 and row.mean_damage_score >= _dmg_tier1 and not has_stacking_warning:
            t = 1
        elif n >= 3 and row.mean_damage_score >= _dmg_tier2:
            t = 2
        elif n >= 2:
            t = 3
        elif n == 1:
            t = 4
        else:
            t = 5
        row.authenticity_tier      = t
        row.authenticity_badge     = _badges[t]
        row.authenticity_tier_pch  = _pch[t]

    # ── Confidence tier ──────────────────────────────────────────────────────────
    # Summarises evidence quality in a 3-level label visible to end users.
    # HIGH: well-supported detection with genome-wide spread.
    # MEDIUM: moderate support, passes basic quality checks.
    # LOW: marginal support; present in output but treat with caution.
    for row in rows.values():
        reads = row.cumulative_hard_reads
        stk = row.stack_concentration
        mwin = row.mean_windows_per_ref
        warn_flags = {"stacked_locus_warning", "high_ses_warning", "low_read_support"}
        has_warning = bool(warn_flags & set(row.flags.split(";")) if row.flags else set())
        no_aln = row.evidence_reads == 0  # ancestor-only rows with no direct alignments
        if (reads >= 10
                and stk < 0.05
                and (no_aln or mwin >= 5)
                and not has_warning):
            row.confidence_tier = "HIGH"
        elif (reads >= 3
              and stk < 0.15
              and (no_aln or mwin >= 2)):
            row.confidence_tier = "MEDIUM"
        else:
            row.confidence_tier = "LOW"

    # ── Child distribution (soft-call for LCA-collapsed nodes) ─────────────────
    # For each taxon, identify which direct taxonomy children appear in this sample's
    # output and compute their fractional share of the parent's cumulative reads.
    # Useful for interpreting nodes where cumulative >> direct (LCA-collapsed clades).
    for row in rows.values():
        if row.cumulative_weighted_reads <= 0:
            continue
        taxon_node = taxonomy.taxa.get(row.taxid)
        if taxon_node is None or not getattr(taxon_node, "children", None):
            continue
        child_weights: List[Tuple[str, str, float]] = []
        for child_tid in taxon_node.children:
            child_row = rows.get((row.sample_id, str(child_tid)))
            if child_row is not None and child_row.cumulative_weighted_reads > 0:
                child_weights.append(
                    (str(child_tid), child_row.name, child_row.cumulative_weighted_reads)
                )
        if not child_weights:
            continue
        child_weights.sort(key=lambda x: -x[2])
        top5 = child_weights[:5]
        denom = row.cumulative_weighted_reads
        dist = {tid: round(w / denom, 4) for tid, name, w in top5}
        top_tid, top_name, top_w = top5[0]
        row.top_child_taxid = top_tid
        row.top_child_name = top_name
        row.top_child_fraction = round(top_w / denom, 4)
        row.child_distribution = json.dumps(dist)

    if plausibility_audit_log is not None:
        for key, entry in _audit_pending.items():
            entry["suppressed"] = key not in rows
            plausibility_audit_log.append(entry)

    return sorted(rows.values(), key=lambda r: (r.sample_id, -r.cumulative_weighted_reads, r.name))


def assignments_to_rows(assignments: List[ReadAssignment]) -> List[Dict[str, object]]:
    return [asdict(a) for a in assignments]


def summaries_to_rows(summaries: List[TaxonSummary]) -> List[Dict[str, object]]:
    return [asdict(s) for s in summaries]


