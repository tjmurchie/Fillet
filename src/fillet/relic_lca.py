"""relic_lca — RELIC-LCA classifier core for ancient-DNA metagenomics.

RELIC-LCA (Read Evidence-weighted Likelihoods for Inferred Classification; the
shared wording lives in ``authenticity_spokes.RELIC_FULLNAME``; the "LCA" is the
lowest-common-ancestor resolver) assigns each aligned read a posterior probability distribution over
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

from collections import Counter, defaultdict
from dataclasses import dataclass, asdict, replace as dc_replace
from typing import Any, Dict, Iterable, Iterator, List, Optional, Tuple, Set
import json
import math

from .authenticity_spokes import _ENTROPY_RANK_CEILING
from .damage_recovery import FlankRecoverer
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
    # Current NCBI taxdumps no longer use "superkingdom": Bacteria/Archaea/
    # Eukaryota are "domain", virus top levels are "realm"/"subrealm", and the
    # two top-level containers are "cellular root"/"acellular root". Without
    # these, every walk-up from a domain-direct node ran off the top of the
    # tree instead of resolving to a real level. Same values as builddb.
    "domain": 27, "realm": 27, "subrealm": 26,
    "cellular root": 28, "acellular root": 28,
}

# Finer-grained rank table used ONLY by the short-read rank ceiling (a node's OWN rank;
# unranked "clade" / "no rank" nodes fall back to the nearest ranked ancestor's level). Extends
# _RANK_LEVEL with the intermediate ranks it omits, on the same scale (smaller = finer).
_CEILING_RANK_LEVEL: Dict[str, int] = dict(_RANK_LEVEL)
_CEILING_RANK_LEVEL.update({
    "strain": 1, "isolate": 1, "serotype": 1, "biotype": 1, "genotype": 1, "pathogroup": 1,
    "morph": 1, "forma specialis": 1, "subspecies": 2, "varietas": 2, "forma": 2,
    "species subgroup": 4, "species group": 5, "subgenus": 6, "section": 6, "subsection": 6,
    "series": 6, "tribe": 9, "subtribe": 8, "subfamily": 10, "superfamily": 12,
    "parvorder": 14, "infraorder": 14, "suborder": 15, "cohort": 18, "subcohort": 18,
    "infraclass": 19, "subclass": 19, "subphylum": 22, "subkingdom": 25,
})

# The top-level ranks above that only exist in current taxdumps. The genus/
# family bucket walks (_genus_ancestor/_family_ancestor) and the EM lineage-
# prior ceiling walk (_ceiling_bounded_ancestors) skip them: the buckets drive
# the default-on per-genus hit cap and the ceiling is on by default too, so
# letting ~80k domain- or realm-direct taxa (e.g. "uncultured bacterium") stop
# at "Bacteria"/"Riboviria" would silently change which hits survive the cap
# and how much EM prior those taxa receive.
_TOP_LEVEL_RANKS_NOT_BUCKETED = frozenset(
    {"domain", "realm", "subrealm", "cellular root", "acellular root"}
)

# NCBI taxdump's two placeholder rank strings for a genuinely UNranked node --
# "no rank" is the long-standing historical value; some newer taxdump snapshots
# use "clade" for what used to be "no rank" (e.g. Boreoeutheria/Eutheria/Glires
# vary between the two across snapshots). Used by RELIC-LCA holistic-fix
# Cluster 4 to scope its look-down fix precisely to genuinely unranked nodes --
# deliberately NOT triggered by a real, named rank that simply has no configured
# threshold (class/phylum/kingdom/tribe/subgenus/suborder/infraorder/superfamily),
# since several of those are pre-existing, deliberate scope boundaries elsewhere
# in this module (e.g. _apply_entropy_pullup's docstring: "the rank has no
# configured threshold, e.g. tribe/superorder -- those are left as-is").
_UNRANKED_RANK_STRINGS = {"no rank", "clade", ""}


def _is_unranked_rank(rank: str) -> bool:
    return (rank or "").strip().lower() in _UNRANKED_RANK_STRINGS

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

# Pooled terminal C>T / G>A rate at which composite_authenticity_v2's damage term
# saturates. 0.10 = the local-alignment (lastal -T 0) calibration (also the GUI
# Damage spoke's scale); whole-read alignment (lastal -T 1) reports ~4x higher pooled
# rates. [summary] composite_v2_damage_anchor_whole_read is applied instead for
# whole-read runs (see _composite_authenticity_v2 and
# cli._resolve_composite_v2_damage_anchor). Its default is ALSO 0.10 (= unchanged gate):
# re-anchoring to 0.40 was measured (2026-11, four simulated regions) to act exactly like
# a uniform ~0.59 v2 bar -- it removes the wrong high-level rows but also many correct
# ones and costs more lineage depth (TAS) than the targeted clauses
# (outside_best_hit_floor_above_genus_min_score_margin + min_composite_authenticity_v2_high_rank).
COMPOSITE_V2_DAMAGE_ANCHOR_DEFAULT = 0.10
COMPOSITE_V2_DAMAGE_ANCHOR_WHOLE_READ_DEFAULT = 0.10

# Ranks above order (named or unranked) -- the rows the composite's breadth/damage terms
# discriminate least, and where whole-read alignment's saturated damage term lets wrong
# plurality-collecting rows (Laurasiatheria, Pentapetalae, Petrosaviidae ...) pass the
# gate. Used by the optional min_composite_authenticity_v2_high_rank clause.
_HIGH_RANKS_ABOVE_ORDER = frozenset({
    "superorder", "class", "subclass", "infraclass", "superclass", "cohort", "subcohort",
    "clade", "no rank", "kingdom", "subkingdom", "superkingdom", "domain", "phylum",
    "subphylum", "superphylum", "cellular root", "acellular root", "realm", "subrealm",
})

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
    change.

    eco_support itself is now computed by :func:`_eco_support_from_regional`,
    which applies the same species-rank-only descendant expansion as an
    ordered lookup step; this set-valued helper is kept for callers that need
    the flat key set."""
    if taxonomy.rank(taxid) != "species":
        return base
    return base | {taxonomy.name(d) for d in taxonomy.descendants(taxid)}


# Regional-presence tiers a regional_taxa row can carry, most to least local.
# eco_support_min_tier ([summary] config) names the coarsest tier that still
# confers eco_support; the default admits native and nearby rows only.
ECO_SUPPORT_TIERS: Tuple[str, ...] = ("native", "nearby", "broad")
ECO_SUPPORT_MIN_TIER_DEFAULT = "nearby"

# Period names plausibility.py interpolates into "fossil_<period>[_nearby|_broad]"
# categories (its _AGE_TABLE). A fossil category naming any other period is
# unrecognised and therefore fails closed.
_FOSSIL_PERIOD_NAMES = frozenset({
    "holocene", "pleistocene", "pliocene", "neogene", "cenozoic", "mesozoic",
})

_CATEGORY_TIER_EXACT: Dict[str, str] = {
    "extant_in_region": "native",
    "extant_nearby_region": "nearby",
    "extant_broad_region": "broad",
    "fossil_native": "native",
    "fossil_nearby": "nearby",
    "fossil_broad": "broad",
}


def _regional_row_tier(row: Optional[Dict[str, str]]) -> str:
    """Classify one regional_taxa row into a presence tier.

    Returns one of:

    - ``"native"`` / ``"nearby"`` / ``"broad"`` -- supportive tiers, decided by
      ``plausibility_category`` (or ``category``):
      ``extant_in_region``, ``fossil_native`` and ``fossil_<period>`` are
      native; ``extant_nearby_region``, ``fossil_nearby`` and
      ``fossil_<period>_nearby`` are nearby; ``extant_broad_region``,
      ``fossil_broad`` and ``fossil_<period>_broad`` are broad. ``<period>``
      must be one of :data:`_FOSSIL_PERIOD_NAMES`.
    - ``"implausible"`` -- any category starting with ``implausible`` (e.g.
      ``implausible_fossil_range``, ``implausible_fossil_range_genus``,
      ``implausible_decoy_congener``): a curated or computed statement that
      the taxon does NOT belong in the region.
    - ``"neutral"`` -- categories starting with ``genus_only`` or ``neutral``
      (e.g. ``genus_only_neutral``): rows that carry no evidence either way.
    - ``"unknown"`` -- any other non-empty category, a missing row, or a
      legacy row (blank category) whose weight cell is unparseable,
      non-finite or below 1.0. Unknown never confers support (fails closed).

    A row with a blank/missing category is a legacy hand-curated entry
    (e.g. a site plausibility.tsv listing "Callitris" with only a weight):
    it counts as native when its weight is >= 1.0 or when it has no weight
    cell at all (listing the taxon is the curator's presence statement).
    """
    if row is None:
        return "unknown"
    cat = str(row.get("plausibility_category") or row.get("category") or "").strip().lower()
    if not cat:
        raw = next(
            (str(v).strip() for v in (row.get("weight"), row.get("prior"), row.get("regional_weight"))
             if v is not None and str(v).strip()),
            "",
        )
        if not raw:
            return "native"
        try:
            weight = float(raw)
        except (TypeError, ValueError):
            return "unknown"
        if not math.isfinite(weight) or weight < 1.0:
            return "unknown"
        return "native"
    if cat.startswith("implausible"):
        return "implausible"
    if cat.startswith("genus_only") or cat.startswith("neutral"):
        return "neutral"
    exact = _CATEGORY_TIER_EXACT.get(cat)
    if exact is not None:
        return exact
    if cat.startswith("fossil_"):
        rest = cat[len("fossil_"):]
        for suffix, tier in (("_nearby", "nearby"), ("_broad", "broad")):
            if rest.endswith(suffix):
                period = rest[: -len(suffix)]
                return tier if period in _FOSSIL_PERIOD_NAMES else "unknown"
        return "native" if rest in _FOSSIL_PERIOD_NAMES else "unknown"
    return "unknown"


# Kingdom labels a regional_taxa row may carry (GBIF / plausibility.py vocabulary and
# NCBI names) -> the NCBI lineage name a matching taxon must contain.
_ROW_KINGDOM_LINEAGE_NAME: Dict[str, str] = {
    "animalia": "Metazoa", "metazoa": "Metazoa",
    "plantae": "Viridiplantae", "viridiplantae": "Viridiplantae",
    "fungi": "Fungi",
    "bacteria": "Bacteria",
    "archaea": "Archaea",
}


def _regional_row_matches_taxon(row: Dict[str, str], taxid: str, taxonomy: "Taxonomy") -> bool:
    """Can *row*, found under the NAME of *taxid*, describe that taxon?

    regional_taxa is keyed by both taxid and name, and genus names are often shared by
    unrelated organisms (Morus: mulberry and gannet; Setaria: grass and nematode;
    Hystrix: porcupine and grass; Gordonia: plant and actinobacterium). A name match is
    accepted when:

    * the row's taxid is the same taxon (after NCBI merges); a row taxid that this
      taxonomy knows as a DIFFERENT taxon never matches;
    * otherwise (no taxid, or a taxid unknown to this taxonomy release) the row's
      kingdom, when it is a recognised label, must appear in the taxon's lineage, and
      when the kingdom is blank or unrecognised a recorded phylum must appear in the
      lineage. Rows with neither (hand-curated name lists) match as before.
    """
    row_tid = str(row.get("taxid") or row.get("tax_id") or "").strip()
    if row_tid and taxonomy.exists(row_tid):
        return taxonomy.lineage(row_tid) == taxonomy.lineage(taxid)
    kingdom = str(row.get("kingdom") or "").strip()
    phylum = str(row.get("phylum") or "").strip()
    if not kingdom and not phylum:
        return True
    names = {taxonomy.name(t) for t in taxonomy.lineage(taxid)}
    anchor = _ROW_KINGDOM_LINEAGE_NAME.get(kingdom.lower())
    if anchor:
        return anchor in names
    if phylum:
        return phylum in names
    return True


def _regional_lookup(
    regional_taxa: Dict[str, Dict[str, str]], taxid: str, taxonomy: "Taxonomy",
) -> Optional[Dict[str, str]]:
    """The regional_taxa row for *taxid*: by taxid first, then by scientific name if
    :func:`_regional_row_matches_taxon` accepts the named row."""
    row = regional_taxa.get(taxid)
    if row is not None:
        return row
    row = regional_taxa.get(taxonomy.name(taxid))
    if row is not None and _regional_row_matches_taxon(row, taxid, taxonomy):
        return row
    return None


def _normalise_eco_min_tier(value: object) -> str:
    """Validate an ``eco_support_min_tier`` config value.

    Accepts "native", "nearby" or "broad" (case-insensitive); None/blank
    gives the default (:data:`ECO_SUPPORT_MIN_TIER_DEFAULT`). Any other value
    warns and also falls back to the default rather than aborting a
    summarisation that runs after alignment."""
    if value is None or not str(value).strip():
        return ECO_SUPPORT_MIN_TIER_DEFAULT
    v = str(value).strip().lower()
    if v in ECO_SUPPORT_TIERS:
        return v
    import warnings
    warnings.warn(
        f"Unrecognised [summary] eco_support_min_tier {value!r}; expected one of "
        f"{', '.join(ECO_SUPPORT_TIERS)}. Using {ECO_SUPPORT_MIN_TIER_DEFAULT!r}.",
        stacklevel=2,
    )
    return ECO_SUPPORT_MIN_TIER_DEFAULT


def _regional_row_confirms(row: Optional[Dict[str, str]], min_tier: str = ECO_SUPPORT_MIN_TIER_DEFAULT) -> bool:
    """True iff *row*'s tier (see :func:`_regional_row_tier`) is a supportive
    tier at least as local as *min_tier*. Implausible, neutral and unknown
    rows never confirm."""
    tier = _regional_row_tier(row)
    if tier not in ECO_SUPPORT_TIERS:
        return False
    floor = min_tier if min_tier in ECO_SUPPORT_TIERS else ECO_SUPPORT_MIN_TIER_DEFAULT
    return ECO_SUPPORT_TIERS.index(tier) <= ECO_SUPPORT_TIERS.index(floor)


def _eco_support_from_regional(
    taxid: str,
    taxonomy: "Taxonomy",
    regional_taxa: Optional[Dict[str, Dict[str, str]]],
    min_tier: str = ECO_SUPPORT_MIN_TIER_DEFAULT,
) -> bool:
    """Boolean eco_support for *taxid*: does the regional_taxa table place this
    taxon in the region at tier *min_tier* or more local?

    Lookup is most-specific-first and the FIRST matching level decides:

    1. the taxon itself (taxid, then scientific name -- a name match must pass
       :func:`_regional_row_matches_taxon`, so a homonym's row is never used);
    2. for species-rank taxa only, its descendants as one block (taxids and
       names; see :func:`_eco_match_keys` for why) -- if any descendant row
       matches, the block decides: True iff at least one matched descendant
       row confirms;
    3. its ancestors from the parent up to and including the genus. Ranks
       above genus (family, order, class, ...) are never consulted, so a
       ``Mammalia`` or ``Bovidae`` row cannot confer support on a species.
       A lineage without a genus is matched on steps 1-2 only.

    Because the first matching level decides, a specific row that does not
    confirm (an ``implausible*`` species row, a broad-tier species row, a
    ``genus_only_neutral`` row, an unrecognised category) is never overridden
    by a supportive row for a coarser ancestor.

    io.read_regional_taxa() keeps implausible rows in the table because
    RelicLCAClassifier._regional_prior() uses their low weights; this
    function is where they are excluded from the boolean flag. ``pal_support``
    and ``fos_support`` use their own uncapped matching and are unaffected."""
    if not regional_taxa:
        return False
    taxid = str(taxid)

    def _first_row(t: str) -> Optional[Dict[str, str]]:
        return _regional_lookup(regional_taxa, t, taxonomy)

    row = _first_row(taxid)
    if row is not None:
        return _regional_row_confirms(row, min_tier)

    if taxonomy.rank(taxid) == "species":
        matched = False
        for d in taxonomy.descendants(taxid):
            if str(d) == taxid:
                continue
            drow = _first_row(str(d))
            if drow is None:
                continue
            matched = True
            if _regional_row_confirms(drow, min_tier):
                return True
        if matched:
            return False

    ancs = taxonomy.ancestors(taxid, include_self=False)  # root -> parent order
    genus_idx = next((i for i in range(len(ancs) - 1, -1, -1) if taxonomy.rank(ancs[i]) == "genus"), None)
    if genus_idx is None:
        return False
    for a in reversed(ancs[genus_idx:]):  # parent first, then coarser, down to the genus
        arow = _first_row(str(a))
        if arow is not None:
            return _regional_row_confirms(arow, min_tier)
    return False


PLAUS_REVIEW_VALUES: Tuple[str, ...] = (
    "domesticate_neutral", "gbif_palaeo_conflict", "few_observations", "pollen_capped",
    "age_dependent", "captive_prone_neutral", "implausible",
)


def plausibility_review_flag(row: Optional[Dict[str, str]]) -> str:
    """Review flag (one of :data:`PLAUS_REVIEW_VALUES` or "") for a regional_taxa row.

    Pure annotation: says which plausible-but-ambiguous treatment the table applied, so a
    researcher can review it. ``age_dependent`` is not derived here (it needs the sample
    age and the researcher's declarations; the review-sheet writer adds it)."""
    if not row:
        return ""
    cat = str(row.get("plausibility_category") or row.get("category") or "").strip().lower()
    src = str(row.get("plausibility_source") or "").strip().lower()
    if cat.startswith("implausible"):
        return "implausible"
    if cat == "neutral_captive_prone":
        return "captive_prone_neutral"
    if cat == "neutral_never_implausible" or cat.startswith("neutral_capped_"):
        return "domesticate_neutral"
    if cat == "neutral_gbif_palaeo_conflict" or src == "gbif+palaeo_conflict":
        return "gbif_palaeo_conflict"
    if cat == "neutral_gbif_few_observations":
        return "few_observations"
    if (cat.startswith("fossil_")
            and str(row.get("evidence_basis") or "").strip().lower() == "pollen"):
        return "pollen_capped"
    return ""


def _regional_deciding_row(
    taxid: str, taxonomy: "Taxonomy", regional_taxa: Optional[Dict[str, Dict[str, str]]],
    min_tier: str = ECO_SUPPORT_MIN_TIER_DEFAULT,
) -> Optional[Dict[str, str]]:
    """The regional_taxa row that decides eco_support for *taxid* (same most-specific-first
    order as :func:`_eco_support_from_regional`: the taxon, then -- species rank -- its
    descendants as a block (a confirming row preferred, judged at *min_tier*), then
    ancestors up to the genus)."""
    if not regional_taxa:
        return None
    taxid = str(taxid)
    row = _regional_lookup(regional_taxa, taxid, taxonomy)
    if row is not None:
        return row
    if taxonomy.rank(taxid) == "species":
        first = None
        for d in taxonomy.descendants(taxid):
            if str(d) == taxid:
                continue
            drow = _regional_lookup(regional_taxa, str(d), taxonomy)
            if drow is None:
                continue
            if _regional_row_confirms(drow, min_tier):
                return drow
            first = first or drow
        if first is not None:
            return first
    ancs = taxonomy.ancestors(taxid, include_self=False)
    genus_idx = next((i for i in range(len(ancs) - 1, -1, -1) if taxonomy.rank(ancs[i]) == "genus"), None)
    if genus_idx is None:
        return None
    for a in reversed(ancs[genus_idx:]):
        arow = _regional_lookup(regional_taxa, str(a), taxonomy)
        if arow is not None:
            return arow
    return None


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
    # Raw mismatch counts behind damage_ct_5p/damage_ga_3p (damage_ct_5p == damage_ct_count /
    # damage_ct_denom exactly). Stored directly rather than reconstructed via
    # round(rate * denom), which is fragile -- lets summarize_assignments pool counts
    # across reads (Σcount/Σdenom) instead of maxing/averaging per-read ratios.
    damage_ct_count: int = 0
    damage_ga_count: int = 0
    # Reference-C→T / reference-G→A counts and evidence from the aligned positions
    # immediately past the terminal window (see _terminal_and_interior_counts) --
    # deamination decays sharply within the first few terminal positions, so this is
    # not a damage signal, it's a live per-read estimate of background substitution
    # noise (sequencing error + reference divergence), used to self-calibrate each
    # taxon's own background rate instead of assuming one fixed constant for every
    # taxon regardless of how divergent its reference is.
    damage_ct_interior_count: int = 0
    damage_ct_interior_denom: int = 0
    damage_ga_interior_count: int = 0
    damage_ga_interior_denom: int = 0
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
    # blank-weighted reads / (blank + sample weighted reads): a count share.
    # Negative-control rows themselves get tier 5 / badge "○" / pch 1.
    blank_fraction: float = 0.0
    # Per-library-read rate of the taxon in the pooled blanks divided by its rate in
    # this sample (raw count ratio when a library size is unknown); 0.0 when there are
    # no blanks or the taxon is absent from them; capped at 1e9 so it stays finite.
    blank_rate_ratio: float = 0.0
    # True for rows of a negative-control sample; multi-sample tier roll-ups skip them.
    is_negative_control: bool = False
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
    # windows_ratio: observed distinct 50bp start-bins on measurable (known-slen)
    # references, divided by the expected count under a uniform-random occupancy
    # model with the same read/bin counts (organelle_locus.expected_occupied_bins)
    # -- scale-free in reference length by construction, unlike
    # mean_windows_per_ref above. ~1.0 = spread as expected under random
    # placement; well below 1.0 = reads concentrated into fewer distinct windows
    # than chance predicts (stacking). 0.0 when coverage_terms_available is False.
    windows_ratio: float = 0.0
    # depth_ratio: expected peak 50bp-bin depth under the same uniform-random
    # occupancy model (organelle_locus.expected_max_bin_depth), divided by the
    # OBSERVED peak depth -- worst case (minimum) across reference accessions,
    # mirroring max_per_ref_ses's per-accession dilution protection. ~1.0 = peak
    # depth matches chance; well below 1.0 = a real stacking hotspot on at least
    # one accession. Intended to replace stack_excess_score/max_per_ref_ses's
    # role in composite_authenticity_v2 with a single scale-free measure. 0.0
    # when coverage_terms_available is False.
    depth_ratio: float = 0.0
    # gini_occupied: Gini coefficient of 50bp-bin depth computed over OCCUPIED
    # bins only (no zero-padding for uncovered regions) -- unlike coverage_gini
    # above, which zero-pads to the full reference length and so is itself
    # partly a reference-length statistic. Answers "how evenly is depth spread
    # across the region this taxon actually has reads in", independent of how
    # much of the reference is uncovered.
    gini_occupied: float = 0.0
    # coverage_terms_available: True when at least one reference accession had
    # a known length (slen), i.e. windows_ratio/depth_ratio/best_reference_breadth
    # are real measurements rather than the 0.0 default. Lets a consumer (e.g.
    # composite_authenticity_v2) distinguish "measured and genuinely 0" from
    # "unmeasurable" without re-deriving the condition itself.
    coverage_terms_available: bool = False
    # Total length (bp) of all reference sequences for this taxon (sum of accession slens).
    effective_ref_length: int = 0
    # Composite authenticity score (0-1, higher = more likely genuine TP).
    composite_authenticity: float = 0.0
    # v2: scale-free, reference-length-independent recomputation (Cluster 2c) --
    # reporting-only until a future gate-cutover decision picks a default;
    # always persisted alongside v1 so an offline recalibration needs no extra
    # run. See pipeline_params["composite_version"] -- consumers must branch on
    # that explicit field, never on whether this field happens to be populated.
    composite_authenticity_v2: float = 0.0
    # composite_partial: True when one or more composite_authenticity_v2 terms
    # were unavailable (coverage_terms_available is False) and the remaining
    # weights were renormalised to compensate -- flags that this row's v2 score
    # rests on fewer independent signals than a fully-measured row.
    composite_partial: bool = False
    # aDNA damage summary. mean_damage_score is the mean of per-read
    # compute_read_damage scores, which count a terminus with no reference C/G as
    # a 0.0 rate (see compute_read_damage): it runs ~0.7x the pooled terminal rate
    # (terminus_ct_5p/ga_3p) on real data and the shortfall is GC-dependent, so
    # values are not comparable across taxa of different GC content.
    mean_damage_score: float = 0.0
    max_damage_score: float = 0.0
    # Terminus-specific deamination rates, pooled across every read reaching
    # this node: Σ(mismatch count)/Σ(reference-C or reference-G observations)
    # -- the maximum-likelihood rate for this terminus, NOT a mean of per-read
    # ratios (a mean of ratios weights a read with 1 observation the same as a
    # read with 5, and counts a read with 0 reference-C/G observations as a
    # 0.0 rate, both of which bias the average). These are the mapDamage-style
    # aDNA authenticity signal. For genuine aDNA:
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
    # Breadth-gated, attributed peak terminal deamination rate for this node's
    # subtree -- NOT a raw per-read max (see summarize_assignments' bottom-up
    # attribution pass). A descendant's pooled rate only counts toward this
    # value if it clears a background-noise significance test at a level
    # corrected for this node's own effective taxonomic breadth (see
    # damage_breadth_d2) -- a real signal from a narrow, coherent lineage
    # (damage_breadth_d2 ≈ 1) travels upward with full confidence; a broad,
    # heterogeneous pool of descendants (damage_breadth_d2 >> 1) requires
    # proportionally stronger evidence before contributing here. Empty
    # (0.0/no source) when no descendant/self rate clears that bar -- this is
    # a real "not confidently damaged" result, not missing data.
    max_terminus_ct_5p: float = 0.0
    max_terminus_ga_3p: float = 0.0
    # Effective number of independent lineages contributing reads to this node
    # (inverse-Simpson / Hill order 2 over immediate children's read counts,
    # own direct reads counted as one additional pseudo-child) -- 1.0 for a
    # pure pass-through chain, growing only when reads are genuinely spread
    # across comparably-sized independent branches. Drives both the
    # significance-test correction above and the GUI spoke's peak/mean blend.
    damage_breadth_d2: float = 1.0
    # Taxid/name of the node whose own pooled rate is the source of
    # max_terminus_ct_5p/ga_3p above (may be this row's own taxid, or a
    # descendant's) -- empty when no confidently-damaged rate exists anywhere
    # in this subtree.
    damage_peak_source_taxid: str = ""
    damage_peak_source_name: str = ""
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
    # Plurality-collector signature of the row's DIRECT reads (truth-free; from the per-read
    # fields production already writes). direct_lca_above_fraction: share of direct reads whose
    # candidate LCA (lca_taxid) lies strictly ABOVE this row, i.e. the walk chose this row by
    # plurality over candidates that this row excludes. direct_best_hit_outside_fraction: share
    # of direct reads whose single best raw alignment (best_hit_taxid) lies outside this row.
    # Both feed the optional plurality-collector / high-rank gate clauses (see
    # summarize_assignments: plurality_collector_* and min_composite_authenticity_v2_high_rank).
    direct_lca_above_fraction: float = 0.0
    direct_best_hit_outside_fraction: float = 0.0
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
    # RELIC-LCA holistic-fix Cluster 4, GUI parity: for a row whose OWN rank has
    # no directly-configured entropy-pullup ceiling (an unranked/"no rank"/"clade"
    # node, e.g. Boreoeutheria) walk DOWN the same top_child_taxid chain just
    # above -- the per-sample dominant-descendant lineage -- to the nearest rank
    # that DOES have one (authenticity_spokes._ENTROPY_RANK_CEILING), so the GUI's
    # Robustness spoke grades an unranked call against the same kind of resolved
    # rank the classifier itself now uses (see RelicLCAClassifier._lookdown_rank),
    # rather than the flat conservative default. "" (the default) means either this
    # row's own rank already has a ceiling, no descendant resolves one, or
    # unranked_threshold_lookdown_enabled was off for the run that produced this
    # row -- authenticity_spokes.metrics_to_values falls back to this row's own
    # `rank` field in every one of those cases, exactly the pre-Cluster-4 behavior.
    unranked_effective_rank: str = ""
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
    # plausibility_category / plausibility_review: ANNOTATION ONLY (no weight, tier or
    # eco_support depends on them). plausibility_category is the raw category of the
    # regional_taxa row that decides this taxon's eco_support (blank when none);
    # plausibility_review is one of PLAUS_REVIEW_VALUES (blank = nothing to review) and is
    # mirrored as a ``plaus_review:<value>`` token in ``flags``. See
    # :func:`plausibility_review_flag` and the plausibility_review.tsv sheet.
    plausibility_category: str = ""
    plausibility_review: str = ""
    # ---- DISPLAY-ONLY fields (spider chart redesign 2026-11; no gate reads them).
    # Appended at the END of the dataclass so the taxon_summary.tsv column order of
    # all pre-existing columns is unchanged (positional readers keep working).
    # Coarse (200-bin) coverage of the PRIMARY reference -- same definition as the
    # damage-page Reference Coverage panel (coarse_coverage.coarse_profile).
    # coarse_breadth_200 = fraction of bins with >=1 read; coarse_expected_200 =
    # fraction expected under uniform random placement of the same reads;
    # coarse_max_gap_200 = largest contiguous empty run / bins. Legacy rows:
    # coarse_terms_available False -> Coverage spoke uses the base-level formula.
    coarse_terms_available: bool = False
    coarse_breadth_200: float = 0.0
    coarse_expected_200: float = 0.0
    coarse_max_gap_200: float = 0.0
    coarse_n_reads: int = 0
    # terminus_ct_n/ga_n = reference C / G observations in the terminal windows
    # (the denominators of terminus_ct_5p/ga_3p); interior_ct_rate/ga_rate = the
    # pooled interior (background) substitution rates; mean_aligned_len = mean
    # aligned length of the reads reaching this node. Legacy files lack them
    # (0 / 0.0) and the display layer falls back to documented approximations.
    terminus_ct_n: int = 0
    terminus_ga_n: int = 0
    interior_ct_rate: float = 0.0
    interior_ga_rate: float = 0.0
    mean_aligned_len: float = 0.0
    # ---- DISPLAY-ONLY fields (RELIC C/A redesign v4, 2026-11-25; appended LAST, no gate
    # reads them; populated by authenticity_spokes.annotate_display_scores after all
    # gating). eco_checked: the taxon's kingdom/group was checked against the regional
    # table (False also for runs without a table). display_relic_C/A: NaN = N/A.
    eco_checked: bool = False
    display_relic_C: float = float("nan")
    display_relic_A: float = float("nan")
    display_relic_A_basis: str = ""
    display_relic_A_damage_state: str = ""
    display_relic_CA: float = float("nan")
    display_eco_context: str = ""
    # ---- DISPLAY-ONLY fields (evidence-tier recalibration W11, 2026-11-26; appended LAST;
    # nothing in classification or gating reads them; see evidence_tier.py).
    # tier_scheme: "c6" (default, T1..T6, flagged = 6) | "c5" | "legacy" (flagged = 0): the scheme that produced authenticity_tier.
    # tier_lines_met / tier_lines_assessable: evidence lines met / assessable for THIS taxon
    # (legacy scheme: n of 7 / 7). tier_lines_detail: per-line states, e.g. (c6)
    # "damage=met;coverage=unmet;posterior=met;reads=met;blank=na;robustness=met;identity=na;eco=na;damage_state=damaged;cap=3:damage_inconclusive".
    # authenticity_tier_legacy: what the pre-c5 definition would give (always stored, for comparison).
    tier_scheme: str = ""
    tier_lines_met: int = -1
    tier_lines_assessable: int = -1
    tier_lines_detail: str = ""
    authenticity_tier_legacy: int = -1
    # Assembly-tier inputs (W12 patch; display only): exact fraction of the PRIMARY reference's
    # bases covered at >=1x / >=3x by ALL directly-assigned reads, and that reference's length.
    # -1 = not computed (the assembly readiness display then falls back to scanning read payloads).
    coarse_cov_ge1: float = -1.0
    coarse_cov_ge3: float = -1.0
    coarse_ref_len: int = 0
    # T1 guard (W210; display only; appended LAST): '' = the guard did not fire; otherwise the reason this species-rank row was
    # capped from T1 to T2 (evidence_tier.apply_t1_guard). Reads, calls and every other output are unaffected.
    tier_guard_reason: str = ""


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
    # W23: the per-position reference-C / reference-G observation counts (denominators), so a display
    # can pool the first 5 positions (sum(count)/sum(denom)) and apply a minimum-observation rule
    # instead of quoting position 1 alone (0 under -T 0, ~1.5x the pooled rate under -T 1).
    return {"ct_5p": ct_rates, "ga_3p": ga_rates, "n_reads": n_reads,
            "ct_5p_n": list(ct_denoms), "ga_3p_n": list(ga_denoms)}


# Minimum terminal reference-C (or reference-G) observations EACH terminus needs,
# independently, before a read's damage_score is trusted to update a taxon's
# reported max_damage_score. See its use in the summary-aggregation loop.
_MIN_DAMAGE_PEAK_EVIDENCE = 3

# Number of aligned positions used to estimate each read's own background
# substitution rate (see _terminal_and_interior_counts). Deamination decays
# sharply within the first few terminal positions, so a mismatch rate measured
# far enough from the terminus is background noise, not damage signal.
_DAMAGE_INTERIOR_LEN = 10

# 1-indexed aligned position (from either terminus) where the interior/
# background window begins -- plan Section 4.2's parked decision, settled by
# direct measurement (RELIC-LCA holistic-fix, Cluster 3) against the real
# gargammel *_damage scenario MAF files under
# V0.9-Phase14/Yukon/RunData/{garg_up_damage,garg_up_bac_damage,
# garg_up_bac_euk_damage}, best-scoring hit per read (30,000 reads/scenario,
# hit_filters-passing), pooled C->T (5') / G->A (3') mismatch rate per
# position, vs. the undamaged garg_up control's true background rate
# (~0.0005-0.0015 at every position):
#
#   position   CT rate (3 damage scenarios)   vs. garg_up background (~0.001)
#   6 (old)    0.023 - 0.026                  ~20-25x elevated -- still deep
#                                              in the real decay curve
#   11         0.011 - 0.012                  ~10-11x elevated
#   16         0.008 - 0.009                  ~7-8x elevated (marginal further
#                                              gain over 11)
#
# Position 11 was chosen, not 16, for a second, structural reason beyond the
# diminishing numeric return: at this project's real min_aln_len=24 floor, a
# 5' interior window starting at 16 with the unchanged 10-position length
# (positions 16-25) almost entirely OVERLAPS the 3' terminal window (positions
# 20-24) for a read of exactly 24bp -- corrupting the "background, not damage
# signal" premise of the interior window for exactly the short-read population
# (gargammel's real 20-150bp lognormal fragment-length distribution, mode
# ~40bp) this whole engagement is centered on. Position 11's 5' interior
# window (11-20) only overlaps the 3' terminal window by a single position at
# the same 24bp floor, and not at all for reads at or above the distribution's
# ~30bp mode. Full measurement: /tmp/cluster3_validation/interior_window_measurement/report_v2.txt
# (real data, not synthetic -- see that script's own docstring for why an
# earlier, naive "pool every raw MAF hit" version of this measurement was
# discarded as unrepresentative).
#
# RE-DERIVED against RECOVERED-position data (RELIC-LCA holistic-fix, damage-recovery
# engagement, /tmp/cluster3_damage_recovery_implementation_log.md) -- the measurement
# above was against ALIGNED-ONLY position indices, where positions 1-3 were a
# structural zero (LAST's local alignment, lastal -T 0, cannot place a mismatch there --
# see fillet.damage_recovery's module docstring; under the default whole-read alignment,
# -T 1, this does not apply and terminal mismatches are kept) and the real terminal signal was pushed
# into positions 3-5 instead. Once soft-clip recovery is applied, "position 1" of the
# recovered/extended qseq/sseq genuinely IS the read's true 5'/3' terminus for every
# read (previously "aligned position 1" meant a DIFFERENT true read position depending
# on how much was clipped -- recovery also fixes that inconsistency as a side effect).
# Re-ran the same real-data methodology (best-bitscore hit per read, pooled Sigma-count/
# Sigma-denom C->T+G->A rate per position, ~14,500-14,800 reads x 3 damage scenarios
# from the START of garg_up_damage/garg_up_bac_damage/garg_up_bac_euk_damage's real
# production MAFs, blastdbcmd-recovered flanks against the real production NT BLAST DB)
# against the undamaged garg_up control's own recovered-position background rate
# (0.00055, pooled across all 25 positions, CT+GA, 117,142 observations):
#
#   position   combined CT+GA rate (3 damage scenarios, RECOVERED)   vs. background
#   1          0.1822                                                 333x elevated
#   4          0.0468                                                  86x elevated
#   6          0.0231                                                  42x elevated
#   8          0.0143                                                  26x elevated
#   10         0.0093                                                  17x elevated
#   11         0.0096                                                  17.5x elevated
#   13         0.0077                                                  14x elevated
#   16         0.0088                                                  16.1x elevated (noise -- see below)
#   20-25      0.0060-0.0072                                           11-13x elevated (plateau)
#
# Conclusion: recovery adds a large amount of real signal at positions 1-3 (previously
# invisible), but does NOT materially change WHERE the decay curve reaches its
# background-ish plateau -- because the vast majority of real clips are 1-3bp (see this
# engagement's clip-length histograms), recovery only extends columns within that short
# range; positions 6+ are overwhelmingly the SAME aligned columns as before, so their
# rates are close to (not identical to, but not qualitatively different from) the
# pre-recovery curve. The plateau still begins around position 10-13 in both curves.
# Position 11's elevation (17.5x) sits solidly past the steep initial decay and close to
# the eventual plateau (11-13x by position 20+), with only marginal further gain from
# pushing later (matching the original derivation's own "marginal further gain over 11"
# finding) -- and the SAME min_aln_len=24 short-read-overlap argument above is
# unaffected by recovery (recovery doesn't change min_aln_len or n_term). Positions
# 6-9 remain clearly too early to serve as "background" (26-42x elevated, still deep in
# real damage signal) -- using them would corrupt _shrunk_background_rate's estimate
# upward, making the significance test LESS sensitive, not more. **Net result: 11
# remains empirically well-supported after recovery -- this was verified by direct
# re-measurement against real recovered-position data, not assumed by inertia.** Full
# real-data validation log with methodology, real file paths, and the exact pooled
# counts behind the table above:
# /tmp/cluster3_damage_recovery_implementation_log.md (section "Interior-window
# re-derivation").
_DAMAGE_INTERIOR_START = 11

# Significance level for the "is this node's pooled damage rate confidently
# above background" test in summarize_assignments' breadth-gated peak pass,
# before the per-node Sidak correction for effective taxonomic breadth is
# applied (see _sidak_alpha).
_DAMAGE_PEAK_ALPHA = 0.01

# Fallback background substitution rate, used to REGULARIZE (not just replace)
# a node's self-calibrated interior-window rate -- see _shrunk_background_rate.
# Matches the modern/background rate already assumed elsewhere in this
# codebase (relic_lca_bayes.py's _MODERN_DAMAGE_RATE).
_DAMAGE_BACKGROUND_FALLBACK = 0.02

# Pseudo-observation strength for _shrunk_background_rate's shrinkage toward
# _DAMAGE_BACKGROUND_FALLBACK -- "how many background-consistent observations
# is the fallback rate worth trusting as, before real interior evidence
# should dominate it."
_DAMAGE_BACKGROUND_PSEUDO_N = 10.0


def _shrunk_background_rate(
    count: int, denom: int, fallback: float = _DAMAGE_BACKGROUND_FALLBACK,
    pseudo_n: float = _DAMAGE_BACKGROUND_PSEUDO_N,
) -> float:
    """Self-calibrated background rate, shrunk toward `fallback` at low N.

    A naive count/denom ratio is exactly 0.0 whenever a node's interior
    window happens to show zero mismatches -- entirely plausible at modest
    denom (e.g. 0/5) even for a taxon with a genuinely nonzero background
    rate. Feeding that exact-0.0 p0 into _exact_damage_pvalue makes even a
    SINGLE terminal mismatch "infinitely significant" (p=0.0), reintroducing
    -- via the background-rate estimate rather than the terminal count
    itself -- the same class of small-sample false-peak bug this whole
    mechanism exists to prevent. This is empirical-Bayes shrinkage toward
    `fallback` with `pseudo_n` pseudo-observations' worth of weight (same
    spirit as relic_lca_bayes.compute_dirichlet_ci's Dirichlet-prior
    shrinkage, just for a background rate instead of a taxon proportion):
    negligible effect once real interior evidence is abundant, but keeps p0
    from ever collapsing to exactly 0.0 (or 1.0) on thin evidence.
    """
    return (count + pseudo_n * fallback) / (denom + pseudo_n)


@dataclass
class DamageEvidence:
    """Raw terminal + interior mismatch counts behind one read's damage rates.

    Terminal fields mirror compute_read_damage/_terminal_evidence_counts exactly
    (same windows, same pairing) but carry the raw count alongside the
    denominator, so callers can pool Σcount/Σdenom across many reads (a
    consistent estimator) instead of maxing or averaging per-read ratios (which
    is not). Interior fields are the read's own background-rate control -- see
    _DAMAGE_INTERIOR_LEN.
    """

    ct_count: int = 0
    ct_denom: int = 0
    ga_count: int = 0
    ga_denom: int = 0
    interior_ct_count: int = 0
    interior_ct_denom: int = 0
    interior_ga_count: int = 0
    interior_ga_denom: int = 0


def _sidak_alpha(alpha: float, effective_breadth: float) -> float:
    """Family-wise-error-corrected significance level for a node's damage test.

    A node whose reads are pooled from many effectively-independent lineages
    (see _effective_breadth) is, in effect, the site of many simultaneous
    "is this lineage damaged" tests -- taking the best of many tests without
    correction inflates the false-positive rate exactly like uncorrected
    multiple hypothesis testing. Sidak's correction (exact for independent
    tests) tightens the required significance in proportion to that effective
    test count, so a narrow, coherent lineage (effective_breadth ~= 1) keeps
    the base rate, while a broad, heterogeneous pool needs proportionally
    stronger evidence before being called "confidently damaged".
    """
    n = max(effective_breadth, 1.0)
    return 1.0 - (1.0 - alpha) ** (1.0 / n)


def _exact_damage_pvalue(count: int, denom: int, p0: float) -> float:
    """One-sided exact binomial p-value: P(X >= count | n=denom, p=p0).

    Small, so a node's pooled rate is only called "confidently damaged" when
    this is < the (breadth-corrected) significance level -- i.e. when getting
    at least this many mismatches by chance under the background rate alone
    would be unlikely. Deliberately NOT a Jeffreys/Beta confidence-interval
    bound: that construction is anti-conservative at very small denom (e.g. a
    single count=1/denom=1 read clears a Jeffreys lower bound against a small
    p0 almost every time, which defeats the small-sample protection this test
    exists for -- an exact tail probability does not have that failure mode).
    Falls back to a stdlib exact tail sum (_binomial_upper_tail) when scipy is
    unavailable. A normal approximation is NOT an acceptable fallback here: at
    the small denominators this test exists to protect (1/1, 2/3, ...) it is
    anti-conservative by orders of magnitude.
    """
    if denom <= 0:
        return 1.0
    try:
        from scipy.stats import binom as binom_dist  # type: ignore
    except ImportError:
        return _binomial_upper_tail(count, denom, p0)
    return float(binom_dist.sf(count - 1, denom, p0))


def _binomial_upper_tail(count: float, denom: int, p0: float) -> float:
    """Exact P(X >= count) for X ~ Binomial(denom, p0), stdlib only.

    Mirrors scipy.stats.binom.sf(count - 1, denom, p0), including its edge
    cases (p0 outside [0, 1] or NaN -> NaN; degenerate p0 of 0 or 1 -> a 0/1
    step). Terms are generated by their successive ratio from one pmf value
    computed in log space, so neither large denom nor tiny p0 overflows. The
    sum always runs over the tail that does NOT contain the median: the upper
    tail directly when count lies above the mean (terms shrink monotonically
    away from count, so tiny p-values keep their relative precision rather than
    underflowing), otherwise 1 minus the lower tail (the answer is then >= ~0.5,
    so the subtraction cannot cancel catastrophically). Relative error vs scipy
    grows with denom (the log-space seed's rounding is amplified by its
    magnitude): ~1e-12 at denom 1e3, ~1e-9 at 2.5e5, ~1e-8 at a few million,
    ~4e-8 at 1e7 -- far below anything a significance threshold can resolve.
    """
    if denom <= 0:
        return 1.0
    if not (0.0 <= p0 <= 1.0):
        return float("nan")
    n = int(denom)
    k = math.floor(count)  # sf(count - 1) == P(X > count - 1) == P(X >= floor(count))
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    if p0 == 0.0:
        return 0.0
    if p0 == 1.0:
        return 1.0

    log_p = math.log(p0)
    log_q = math.log1p(-p0)
    odds = p0 / (1.0 - p0)

    def _log_pmf(j: int) -> float:
        return (
            math.lgamma(n + 1) - math.lgamma(j + 1) - math.lgamma(n - j + 1)
            + j * log_p + (n - j) * log_q
        )

    if k > n * p0:
        term = math.exp(_log_pmf(k))
        total = term
        j = k
        while j < n:
            term *= (n - j) / (j + 1) * odds
            j += 1
            total += term
            if term <= total * 1e-17:
                break
        return min(total, 1.0)

    j = k - 1
    term = math.exp(_log_pmf(j))
    lower = term
    while j > 0:
        term *= j / ((n - j + 1) * odds)
        j -= 1
        lower += term
        if term <= lower * 1e-17:
            break
    return max(0.0, 1.0 - lower)


def _effective_breadth(child_counts: List[int]) -> float:
    """Inverse-Simpson / Hill-order-2 effective number of contributing lineages.

    D2 = (Sum c_i)^2 / Sum(c_i^2) over immediate-child (including the node's
    own direct reads as one pseudo-child) read counts. Equals exactly 1.0 for
    a pure pass-through chain (all reads in one child, or one pseudo-child);
    grows only when reads are genuinely spread across comparably-sized
    branches -- unlike a raw distinct-child count, which a single stray read
    in a sister lineage would inflate.
    """
    total = sum(child_counts)
    if total <= 0:
        return 1.0
    sq = sum(c * c for c in child_counts)
    if sq <= 0:
        return 1.0
    return (total * total) / sq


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

    Known downward bias (left in place on purpose): a terminus with no reference
    C (5') or G (3') in its window scores 0.0 rather than "unmeasured", and
    combined_score averages both termini regardless. The bias is the probability
    of an unmeasurable terminus, so it depends on GC content (about -44% at GC 0.30,
    -14% at GC 0.65 in synthetic tests) and averages ~0.7x the pooled terminal rate
    on real data. Correcting it was measured to lift several near-threshold FP
    taxa over the v1 composite gate, since mean_damage_score feeds that gate.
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


def _terminal_and_interior_counts(
    qseq: str,
    sseq: str,
    n_term: int = 5,
    interior_len: int = _DAMAGE_INTERIOR_LEN,
    interior_start: int = _DAMAGE_INTERIOR_START,
) -> DamageEvidence:
    """Count terminal AND interior reference-C/reference-G observations + mismatches.

    Terminal windows/pairing exactly mirror compute_read_damage. Interior
    windows are *interior_len* aligned positions starting at the 1-indexed
    aligned position *interior_start* (counted in from that terminus) -- see
    DamageEvidence for why, and _DAMAGE_INTERIOR_START's own comment for the
    real-data measurement behind its default of 11 (not immediately after the
    terminal window, i.e. not n_term+1).
    """
    if not qseq or not sseq or len(qseq) != len(sseq):
        return DamageEvidence()
    q = qseq.upper()
    s = sseq.upper()
    pairs = [(qi, si) for qi, si in zip(q, s) if qi != '-' and si != '-']
    n = len(pairs)
    if n == 0:
        return DamageEvidence()

    # 0-indexed slice start for the 5' interior window, never earlier than the
    # terminal window's own end (guards a caller-supplied n_term >= interior_start
    # from producing an overlapping/negative-length interior window).
    interior_from = max(n_term, interior_start - 1)
    gap = interior_from - n_term  # extra positions skipped beyond the terminal window

    five_term = pairs[:n_term]
    five_interior = pairs[interior_from:interior_from + interior_len]
    three_term_start = max(0, n - n_term)
    three_term = pairs[three_term_start:]
    # Mirror the same gap from the 3' side: the interior window ends `gap`
    # positions before the 3' terminal window starts, then extends interior_len
    # positions further inward.
    three_interior_end = max(0, three_term_start - gap)
    three_interior_start = max(0, three_interior_end - interior_len)
    three_interior = pairs[three_interior_start:three_interior_end]

    def _ct_counts(window: List[Tuple[str, str]]) -> Tuple[int, int]:
        denom = sum(1 for _q, _s in window if _s == 'C')
        count = sum(1 for _q, _s in window if _s == 'C' and _q == 'T')
        return count, denom

    def _ga_counts(window: List[Tuple[str, str]]) -> Tuple[int, int]:
        denom = sum(1 for _q, _s in window if _s == 'G')
        count = sum(1 for _q, _s in window if _s == 'G' and _q == 'A')
        return count, denom

    ct_count, ct_denom = _ct_counts(five_term)
    ga_count, ga_denom = _ga_counts(three_term)
    int_ct_count, int_ct_denom = _ct_counts(five_interior)
    int_ga_count, int_ga_denom = _ga_counts(three_interior)
    return DamageEvidence(
        ct_count=ct_count, ct_denom=ct_denom,
        ga_count=ga_count, ga_denom=ga_denom,
        interior_ct_count=int_ct_count, interior_ct_denom=int_ct_denom,
        interior_ga_count=int_ga_count, interior_ga_denom=int_ga_denom,
    )


def _best_hit_damage(
    hits: List[Hit],
    n_term: int = 5,
    recoverer: Optional[FlankRecoverer] = None,
    read_sequence: str = "",
) -> Tuple[float, float, float, bool, DamageEvidence]:
    """Compute damage from the best hit that has qseq/sseq available.

    Returns (ct_5p, ga_3p, combined, computable, evidence) where computable=True
    means qseq was present and the rates are trustworthy (even if all zero), and
    evidence carries the raw terminal + interior counts (see DamageEvidence).

    When *recoverer* is not None and *read_sequence* is non-empty, feeds the
    RECOVERED (soft-clip-extended) qseq/sseq into compute_read_damage/
    _terminal_and_interior_counts instead of the aligned-only strings -- see
    fillet.damage_recovery's module docstring for why this is necessary (LAST's local
    alignment structurally censors terminal damage) and why it is safe (assessment-only,
    never touches candidate/score selection above this function). Falls back to
    aligned-only exactly as before whenever recovery isn't available/plausible for this
    hit (recoverer is None, no cached flank, length cap, or identity check) -- see
    fillet.damage_recovery.recover_columns.
    """
    for h in hits:
        if h.qseq and h.sseq:
            qseq, sseq = h.qseq, h.sseq
            if recoverer is not None and read_sequence:
                recovered = recoverer.recover(h, read_sequence)
                if recovered.changed:
                    qseq, sseq = recovered.qseq_ext, recovered.sseq_ext
            ct, ga, dmg = compute_read_damage(qseq, sseq, strand=h.sstrand or "plus", n_term=n_term)
            evidence = _terminal_and_interior_counts(qseq, sseq, n_term=n_term)
            return ct, ga, dmg, True, evidence
    return 0.0, 0.0, 0.0, False, DamageEvidence()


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


def _iter_read_batches(
    groups_iter: Iterator[Tuple[str, List[Hit]]],
    pool: Dict[str, List[str]],
    batch_size: int,
) -> Iterator[List[Tuple[str, List[Hit], str]]]:
    """Drain *groups_iter* into bounded-size ``(rid, hits, sequence)`` batches.

    Used ONLY when a FlankRecoverer is wired up, so its blastdbcmd lookups can be
    batched ("-entry_batch ... for performance rather than one blastdbcmd call per
    read") instead of firing one subprocess per read. Calls ``_pop_next_sequence(pool,
    rid)`` exactly once per group, in EXACTLY the same order a plain
    ``for rid, hits in groups_iter: seq = _pop_next_sequence(pool, rid)`` loop would --
    i.e. this only changes WHEN each read is subsequently classified (grouped into
    batches instead of one at a time), never the sequence-pool consumption order/
    values, which is what keeps every batched loop below reducible to its pre-existing
    per-read loop when recovery is disabled (see each call site's own comment).
    """
    batch: List[Tuple[str, List[Hit], str]] = []
    for rid, hits in groups_iter:
        seq = _pop_next_sequence(pool, rid)
        batch.append((rid, hits, seq))
        if len(batch) >= batch_size:
            yield batch
            batch = []
    if batch:
        yield batch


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
        flank_recoverer: Optional[FlankRecoverer] = None,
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
        # Post-hoc soft-clip recovery for damage ASSESSMENT ONLY (RELIC-LCA
        # holistic-fix, Cluster 3 -- see fillet.damage_recovery's module docstring).
        # None (default) is a provable no-op: every call site below that consults
        # this falls back to its pre-recovery behavior byte-for-byte when it's None,
        # so a caller that never constructs/passes a FlankRecoverer sees zero change.
        # Construction (blastdbcmd binary/db path resolution) is the CALLER's
        # responsibility (see cli.py) -- this classifier only ever consumes an
        # already-built instance, never constructs one itself.
        self._flank_recoverer = flank_recoverer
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
        # Keep at most this many hits per reference taxon before LCA scoring; 0 disables
        # the cap. Multiple hits from the same taxon (e.g. 14 human loci for one conserved
        # read) are not independent evidence — summing them creates NT-abundance bias.
        # The fallback of 1 below only applies when the key is absent: the shipped
        # default_config.toml sets max_hits_per_taxon = 0 (cap disabled).
        self._max_hits_per_taxon   = int(f.get("max_hits_per_taxon", 1))
        self._min_qcov             = float(f.get("min_qcov", 0.0))
        w = self.cfg.get("weights", {})
        self._w_bitscore   = float(w.get("bitscore", 1.0))
        self._w_qcov       = float(w.get("query_coverage", 0.85))
        self._w_identity   = float(w.get("identity", 0.65))
        self._w_aln_len    = float(w.get("alignment_length", 0.30))
        # read_length scales every hit of a read by the same factor (qlen is the read's
        # own length, identical across its hits), so it cancels when node support is
        # normalised and does not change which node is chosen or its posterior (beyond
        # floating-point rounding).
        self._w_read_len   = float(w.get("read_length", 0.20))
        self._w_regional   = float(w.get("regional_prior", 0.0))
        # Only applied via _database_prior, which is a no-op unless a reference_metadata
        # table is passed to this classifier; no CLI/pipeline entry point passes one.
        self._w_database   = float(w.get("database_weight", 0.0))
        self._w_em         = float(w.get("em_support", 0.30))
        # taxonomic_coherence only changes scores when a read's candidates span more
        # than one top-level lineage (e.g. Bacteria vs Eukaryota): coherence is the max
        # normalised support over a hit's ancestors below "cellular organisms", which is
        # 1.0 for every hit whenever all candidates share a domain.
        self._w_coherence  = float(w.get("taxonomic_coherence", 0.60))
        self._w_isolated   = float(w.get("isolated_hit_penalty", 0.45))
        # cross_clade_hit_penalty and cross_clade_rank_threshold are only read when
        # cross_clade_graduated = false (flat mode): a hit whose LCA with the plurality
        # winner is at a rank level strictly ABOVE the threshold gets the flat penalty.
        # The default graduated mode ignores both and uses _GRADUATED_FACTORS instead.
        self._cross_clade_penalty = float(w.get("cross_clade_hit_penalty", 0.25))
        self._cross_clade_rank_threshold = int(w.get("cross_clade_rank_threshold", 16))
        # Graduated cross-clade penalty: severity scales with phylogenetic distance.
        # True (default): use the factor table below instead of a single flat factor.
        # False: fall back to the original binary threshold + flat factor.
        self._cross_clade_graduated = bool(w.get("cross_clade_graduated", True))
        # Tie-symmetric cross-clade reference (see _score_hits): when several taxids tie
        # exactly for the plurality score, none of them suppresses the others. True
        # (default); False restores the single (score, taxid)-string-order winner.
        self._cross_clade_tie_symmetric = bool(w.get("cross_clade_tie_symmetric", True))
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
        # The genus soft-cap's tie-break (below) has always reused top_bitscore_frac --
        # the SAME threshold that already gates which hits reach `candidates` at all --
        # which makes its condition a mathematical tautology: every hit in `candidates`
        # already satisfies rank_score >= max_bits_overall * top_bitscore_frac, and
        # genus_best_bits[genus] <= max_bits_overall by definition (it's a max over a
        # subset of candidates), so rank_score(h) >= genus_best_bits[genus] *
        # top_bitscore_frac is guaranteed true for every candidate already -- this soft
        # cap has never actually excluded a single hit in any shipped run. Exposing it
        # as its own key (rather than fixing the tautology directly) makes future
        # activation possible without silently changing today's behavior. Defaults to
        # self._top_bitscore_frac (NOT a hardcoded 0.80) specifically so the tautology
        # -- and therefore today's real output -- is preserved byte-for-byte even when
        # a config overrides top_bitscore_fraction away from its own 0.80 default; a
        # hardcoded default here would silently start excluding/admitting hits
        # differently than today for any such config.
        self._genus_soft_cap_tbf_fraction = float(f.get("genus_soft_cap_tbf_fraction", self._top_bitscore_frac))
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
        # Cluster 7 Component A: within-genus concave evidence aggregation (RELIC-LCA
        # holistic-fix engagement, 2026-10-06 design pass; corrected 2026-10-06 -- see the
        # "correction pass" section of /tmp/cluster7_implementation_log.md for why). Acts on
        # per-hit `base` inside `_score_hits`, BEFORE base_by_taxid/lineage_support/
        # support_norm/coh_by_taxid/parent_share_by_taxid/ref_taxid are derived -- so it is
        # purely multiplicative on `base` and the node[root] == total invariant holds by
        # construction, unlike the family/subfamily node-rewrite dampening above (which can
        # only ever rebalance ACROSS genera at one named node, and is a structural no-op when
        # the redundancy is concentrated WITHIN a single genus -- e.g. one genus with ~12
        # named species each contributing their own full-weight hits against a monotypic
        # sister genus; no node-level rewrite can ever reach that). Within each genus
        # (`_genus_ancestor`), the taxid that is that genus's OWN top (greatest per-taxid max
        # base) always keeps x1.0, unconditionally. Every OTHER taxid in that genus keeps
        # x1.0 too, but ONLY if BOTH (a) it is within genus_evidence_tie_fraction of its own
        # genus's top AND (b) that genus's own top is itself within genus_evidence_tie_fraction
        # of the READ's global best (the max per-taxid base across every taxid on the read,
        # any genus, in- or out-of-scope) -- this is the compound, READ-scoped tie rule
        # (fable's prototype_mechanisms.py "D" arms -- the arm its own validation explicitly
        # recommended to ship; the within-genus-only variant, "B3", was explicitly found to
        # "blunt the fix"). Every taxid failing (a) or (b) gets x alpha. Accessions within one
        # taxid still SUM -- per-taxid max/winner-take-all was measured as a
        # richly-referenced-taxon regression and is explicitly rejected by the design. Default
        # alpha=0.25, kingdom-scoped the same way as the dampening above (animals only, the
        # scope it was validated in, so other kingdoms are scored as at alpha=1.0); alpha=1.0
        # is an exact no-op (the fast path below skips the whole block).
        self._genus_evidence_alpha = float(w.get("genus_evidence_alpha", 0.25))
        self._genus_evidence_tie_fraction = float(w.get("genus_evidence_tie_fraction", 0.03))
        _genus_evidence_kingdoms_raw = w.get("genus_evidence_kingdoms", ["animals"])
        self._genus_evidence_kingdoms = frozenset(_genus_evidence_kingdoms_raw)
        self._genus_evidence_enabled = self._genus_evidence_alpha < 1.0
        # Cross-kingdom guard (2026-10-07 investigation, additive -- default 0.0 is an exact
        # no-op, same discipline as every other Cluster 7 knob). Found via real Yukon
        # validation data: a short/low-complexity read can have MANY near-identical-quality
        # hits spanning several kingdoms at once (a conserved motif, not a single "ringer").
        # Scoping Q_read/read_best_base to in-kingdom-only (see _apply_genus_evidence_concavity
        # and _score_hits below) does not help here, because the in-kingdom-only competitive
        # field is often just as crowded as the unscoped one. This guard addresses it directly
        # at the source instead of through the shared total/support_norm denominator (which
        # this file's OWN family/subfamily diversity-dampening history already found unsafe to
        # touch across multiple ancestor ranks -- see _node_support's comment on the two
        # rejected designs): if any OUT-of-scope taxon's own best quality on this read is within
        # this fraction of an in-scope genus's own top, that genus's non-top siblings are left
        # fully unexempted from compression this read -- i.e. real cross-kingdom competition
        # suppresses Component A's compression for that genus entirely, falling back to the
        # already-validated, zero-risk alpha=1.0 behaviour for it, rather than attempting to
        # rebalance the shared denominator.
        self._genus_evidence_cross_kingdom_guard_fraction = float(
            w.get("genus_evidence_cross_kingdom_guard_fraction", 0.0)
        )
        # Cluster 7 Component B: quality-aware isolated-hit-penalty trigger (companion
        # fix). The shipped isolated_hit_penalty (weights.isolated_hit_penalty, applied in
        # _score_hits below) fires on a pure volume/mass-share test
        # (parent_share_by_taxid[t] < 0.25): on a volume-asymmetric read this multiplies
        # every true-lineage hit by the penalty factor simply for being outnumbered by a
        # volume-majority sibling genus, while every majority-genus hit keeps x1.0 -- a
        # volume signal masquerading as a quality signal. In "quality" mode a hit is
        # isolated iff nothing under its parent node has a per-taxid max base >=
        # isolated_penalty_quality_fraction * the read's own best base across all hits --
        # i.e. the penalty fires based on whether the parent subtree has ANY competitive
        # evidence, not on its raw mass share. Default "quality" (in genus_evidence_kingdoms
        # scope only; out-of-scope taxa always use the volume test); "volume" applies the
        # volume test to every taxon.
        self._isolated_penalty_mode = str(w.get("isolated_penalty_mode", "quality"))
        self._isolated_penalty_quality_fraction = float(w.get("isolated_penalty_quality_fraction", 0.90))
        # ref_taxid_mode: which taxid _score_hits treats as the cross-clade-penalty
        # reference -- see the full comment at its use site in _score_hits. Default
        # "max" (the single best hit picks the reference); "sum" (summed hit scores)
        # lets a reference-rich taxon out-vote the strongest individual hit.
        self._ref_taxid_mode = str(w.get("ref_taxid_mode", "max"))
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
        # Per-instance cache for genus-kingdom-in-scope lookups (populated lazily).
        if not hasattr(self, "_genus_kingdom_in_scope_cache"):
            self._genus_kingdom_in_scope_cache: Dict[str, bool] = {}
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
        # RELIC-LCA holistic-fix Cluster 4: see default_config.toml's own comment on
        # this key for the full mechanism/rationale. Default false = byte-identical
        # no-op (both _threshold_for_rank and _entropy_threshold_for_rank keep their
        # pre-Cluster-4 behavior when this is off).
        self._unranked_lookdown_enabled = bool(a.get("unranked_threshold_lookdown_enabled", True))
        # Cluster 4 refinement (post-review, 2026-10-05): see
        # _apply_entropy_pullup's own docstring for the mechanism this bounds.
        # CORRECTED 2026-10-05 (post independent Opus+Fable adversarial review):
        # default 2 does NOT comfortably cover the real mammal case -- in the
        # production taxdump Boreoeutheria->Eutheria->Theria->Mammalia is 3
        # consecutive unranked steps, one more than this budget, so the cap
        # truncates the real mammal pullup at Theria rather than reaching
        # Mammalia. 96.7% of Yukon's real reads whose call changed under this
        # refinement are exactly this mammal truncation, not a plant-specific
        # effect -- see _apply_entropy_pullup's docstring correction for the
        # full mechanism and the memory/CHANGELOG write-ups for read-level
        # evidence. Default stays 2 pending a cap-sweep (0/1/2/3) decision; this
        # comment previously claimed a false "comfortably covers mammals,
        # naturally doesn't affect them" rationale -- it did not.
        # Clamped to >=0 (2026-10-05, post adversarial review): a negative value
        # silently behaved as 0 (allow_rescue = used < max is immediately False
        # for any used>=0 when max<0) -- harmless but undocumented/surprising.
        self._unranked_lookdown_max_pullup_rescues = max(
            0, int(a.get("unranked_threshold_lookdown_max_pullup_rescues", 2))
        )
        # "Package B" assignment-stage calibration knobs (see default_config.toml
        # [assignment] for the measured effect). The convenience switch
        # assignment_package_b (default on) supplies the default for rules (a), (c)
        # and the (c) named-rank restriction; an explicitly set individual key always
        # wins. The entropy-ceiling ladder (b), its order cap and
        # entropy_pullup_cap_at_lca (d) are NOT implied by the switch: (b) helps in
        # some regions but creates a thin-reference regression in others, and (d)
        # only adds FPs (it buys rank depth), so both stay explicit opt-ins.
        _pkg_b = bool(a.get("assignment_package_b", True))
        self._rank_threshold_ladder = bool(a.get("unconfigured_rank_threshold_ladder", _pkg_b))
        self._rank_entropy_ceiling_ladder = bool(a.get("unconfigured_rank_entropy_ceiling", False))
        self._pullup_skip_single_genus = bool(a.get("entropy_pullup_skip_single_genus", _pkg_b))
        self._pullup_cap_at_lca = bool(a.get("entropy_pullup_cap_at_lca", False))
        # Restrictions on the Package B rules above; the order cap is default-off and
        # inert unless (b) is on, the named-rank restriction follows the switch and is
        # inert unless (c) is on.
        self._ladder_ceiling_cap_at_order = bool(a.get("entropy_ceiling_ladder_cap_at_order", False))
        self._skip_single_genus_named_only = bool(
            a.get("entropy_pullup_skip_single_genus_named_only", _pkg_b)
        )
        # Ladder tables, by builddb's full NCBI rank-level table: (level, value) for
        # every configured posterior threshold / entropy ceiling, finest first.
        from .builddb import _RANK_LEVEL as _FULL_RANK_LEVEL
        self._full_rank_level = _FULL_RANK_LEVEL
        self._threshold_ladder: List[Tuple[int, float]] = sorted(
            (_FULL_RANK_LEVEL[r.replace("_", " ")], v)
            for r, v in self._rank_thresholds.items()
            if r.replace("_", " ") in _FULL_RANK_LEVEL
        )
        self._entropy_ladder: List[Tuple[int, float]] = [
            (_FULL_RANK_LEVEL["species"], self._max_entropy_species),
            (_FULL_RANK_LEVEL["genus"], self._max_entropy_genus),
            (_FULL_RANK_LEVEL["family"], self._max_entropy_family),
            (_FULL_RANK_LEVEL["order"], self._max_entropy_order),
        ]
        # Floating-point tolerance for the walk's posterior-vs-threshold test. A node
        # holding all of a read's support has posterior 1.0 only up to rounding
        # (e.g. 0.9999999999999998), so when diversity boosts lift a threshold to
        # exactly 1.0 whether the walk enters it was decided by summation order.
        # Default 0.0 (exact comparison): a 1e-12 slack was measured to add a few
        # FPs (see default_config.toml), so it is opt-in.
        self._walk_posterior_tolerance = max(0.0, float(a.get("walk_posterior_tolerance", 0.0)))
        # A read whose evidence is a cross-clade plurality tie (see _score_hits) and
        # whose call therefore lands at root / a top-level container / a domain is
        # reported as unclassified (lca_too_broad) instead of as that node.
        self._cross_clade_tie_broad_unclassified = bool(
            a.get("cross_clade_tie_broad_unclassified", True)
        )
        # Raise a call to the LCA with the best raw hit's taxon when that hit lies
        # outside the called lineage and scores >= the best hit inside it (plus the
        # margin). Default on with a 5.0 bitscore margin: a margin of 0 cuts more FPs
        # but also deletes far more correct exact calls.
        self._outside_best_hit_floor = bool(a.get("outside_best_hit_floor", True))
        self._outside_best_hit_floor_margin = max(
            0.0, float(a.get("outside_best_hit_floor_min_score_margin", 5.0))
        )
        # Optional separate margin for calls ABOVE genus (rows that are not at or below a
        # genus). A negative value (default -1) means "use the general margin above". 0.0
        # makes the floor fire on exact ties for above-genus calls only, i.e. a high-level
        # call that excludes an equally good alignment is raised to the LCA of the call and
        # every tied outside hit, while species/genus calls keep the 5.0 margin (so the
        # exact-call cost measured for a global 0.0 does not apply). Measured 2026-11 on the
        # whole-read (lastal -T 1) benchmark as a post-hoc replay -- see default_config.toml.
        _abg_margin = float(a.get("outside_best_hit_floor_above_genus_min_score_margin", -1.0))
        self._outside_best_hit_floor_margin_above_genus = (
            self._outside_best_hit_floor_margin if _abg_margin < 0.0 else _abg_margin
        )
        self._call_above_genus_cache: Dict[str, bool] = {}
        # RELIC-LCA holistic-fix Cluster 5: EM lineage prior rank ceiling. The EM pass
        # (classify_groups_with_em, below) gives every ancestor of an assigned read --
        # including root -- a flat +0.5*posterior addition to its sample "support", and
        # _base_score takes the MAX over a hit's own ancestor chain when looking that
        # support up. Root's support is therefore 0.5x the WHOLE sample's posterior
        # mass, and since no single taxon holds >=50% of a real multi-organism sample,
        # root's constant dominates the max() for essentially every hit -- the prior
        # becomes a sample-wide multiplicative constant, identical across every
        # candidate for a read, with zero effect on which candidate wins -- unbounded,
        # it was never live in any multi-organism baseline this project produced.
        # Bounding the ancestor lookup (and the support-building walk, see
        # _build_em_support -- its docstring has the corrected, measured
        # explanation of the builder-bounding half specifically, which an earlier
        # version of this comment mischaracterized as a pure optimization) to
        # ranks AT OR BELOW this ceiling means support only becomes non-uniform --
        # and therefore only starts to matter -- exactly where a read's candidates
        # straddle different families/genera, the case the prior exists for.
        # The in-code fallback when the key is absent is "genus", the same value the
        # shipped default_config.toml sets, so the bounded prior is ON at defaults;
        # "" disables it (legacy, unbounded to root). Valid values: any real NCBI rank recognized by this module's
        # `_RANK_LEVEL` table (e.g. "genus", "family", "order", ...), not just
        # "genus"/"family" -- those two are simply the only ones this engagement
        # has validated real data against so far (see the family-still-pools-a-
        # speciose-family caveat below); an unrecognized/empty value is treated
        # the same as disabled, not an error, matching this module's existing
        # graceful-degradation style. See Cluster 5 of the RELIC-LCA holistic-fix
        # plan for the full mechanism/rationale -- note even a family-level
        # ceiling still substantially damps the effect for a speciose family
        # (support within one family can be in the thousands), it does not fully
        # restore a sharp prior; validate genus alongside family, not family alone.
        _em_ceiling_rank_raw = str(a.get("em_lineage_prior_rank_ceiling", "genus")).strip().lower()
        self._em_lineage_prior_ceiling_level: Optional[int] = (
            _RANK_LEVEL.get(_em_ceiling_rank_raw) if _em_ceiling_rank_raw else None
        )
        # Per-instance cache for ceiling-bounded ancestor lookups (populated lazily
        # during classification). Only consulted when the ceiling above is active.
        # Keyed on (ceiling_level, taxid), not taxid alone -- see
        # _ceiling_bounded_ancestors's own docstring for why.
        if not hasattr(self, "_em_ceiling_ancestor_cache"):
            self._em_ceiling_ancestor_cache: Dict[Tuple[Optional[int], str], List[str]] = {}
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
        # Placeholder-call lift (2026-11, default "off"): "unplaced" / "all"; see _lift_placeholder_calls.
        self._placeholder_lift = str(a.get("placeholder_lift", "off")).strip().lower()
        if self._placeholder_lift not in ("off", "unplaced", "all"):
            raise ValueError(f"[assignment] placeholder_lift must be off|unplaced|all, got {self._placeholder_lift!r}")
        # Containment guard (2026-11, default "off"): after the final call (and the
        # outside-best-hit lift), a call that is not an ancestor-or-equal of ANY taxon in the
        # read's tied top-hit set is raised to the nearest ancestor that contains one.
        # "above_genus" restricts it to calls above genus; "all" applies it to every call.
        self._containment_guard = str(a.get("containment_guard", "off")).strip().lower()
        if self._containment_guard not in ("off", "above_genus", "all"):
            raise ValueError(
                f"[assignment] containment_guard must be off|above_genus|all, got {self._containment_guard!r}")
        self._containment_guard_margin = max(0.0, float(a.get("containment_guard_score_margin", 5.0)))
        self._guard_above_genus_cache: Dict[str, bool] = {}
        # Short-read rank ceiling (2026-11, default off): reads shorter than N bp may not be
        # assigned finer than the given rank (the call is raised to the nearest ancestor at or
        # above that rank).
        self._short_read_ceiling_bp = int(a.get("short_read_rank_ceiling_bp", 0))
        if self._short_read_ceiling_bp < 0:
            raise ValueError("[assignment] short_read_rank_ceiling_bp must be >= 0")
        _sr_rank = str(a.get("short_read_max_resolution_rank", "")).strip().lower()
        self._short_read_ceiling_level: Optional[int] = None
        if _sr_rank:
            if _sr_rank not in _CEILING_RANK_LEVEL:
                raise ValueError(
                    f"[assignment] short_read_max_resolution_rank must be one of "
                    f"{sorted(_CEILING_RANK_LEVEL)}, got {_sr_rank!r}")
            self._short_read_ceiling_level = _CEILING_RANK_LEVEL[_sr_rank]
        if self._short_read_ceiling_bp > 0 and self._short_read_ceiling_level is None:
            raise ValueError(
                "[assignment] short_read_rank_ceiling_bp > 0 requires short_read_max_resolution_rank")
        # Hit-diversity boost: raise walk-tree thresholds when candidates span many classes.
        self._hit_diversity_alpha       = float(w.get("hit_diversity_alpha", 0.10))
        self._hit_diversity_min_classes = int(w.get("hit_diversity_min_classes", 1))
        # Per-read rank-promotion generalization of the mechanism above: same formula,
        # but keyed on the read's OWN candidate hits' genus/family/order-rank ancestor
        # spread (anc_map, recomputed fresh for every read) rather than class. The in-code
        # fallbacks are 0.0 (inert), but the shipped default_config.toml sets family and
        # order to 0.10 (live) and genus to 0.0 -- see [weights] there for rationale.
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
        # Compared against the sample's mean per-read damage_score. On LAST aligned-
        # only damage that mean spans ~0.0015 (undamaged simulations) to ~0.015-0.045
        # (damaged), so 0.05 sits above the measured range and "auto" behaves as
        # "modern" on such data; ~0.005 is the cut that separates them (see
        # default_config.toml). Re-derive it if damage recovery is enabled.
        self._ancient_damage_threshold  = float(d.get("ancient_damage_threshold", 0.05))
        # Bounded pre-pass antiquity probe (RELIC-LCA holistic-fix, Cluster 3): under
        # "auto" damage_mode, classify the first antiquity_probe_reads reads to decide
        # this sample's antiquity BEFORE the rest of the sample streams through, instead
        # of only after the ENTIRE first pass has already been scored non-damage-aware
        # (the old behaviour, still used verbatim when this is 0). This closes the real
        # half of the original audit finding that survives em_iterations defaulting to 1
        # (not 0, as the audit first assumed): pass 1 previously scored every read as
        # non-ancient until an entire full pass had already completed, so only reads
        # AFTER that point (in practice, only EM's re-classified ambiguous reads) ever
        # got damage-aware scoring at all -- see _run_bounded_antiquity_probe(). K=50,000
        # bounds the extra memory/CPU cost to a fixed prefix regardless of sample size
        # (the design both source models' cross-review converged on, "Opus's streaming
        # fix, generalised"); the probed reads are cheaply reclassified a second time
        # only if the sample actually flips ancient, and never buffers the full sample.
        # 0 disables the probe entirely, reverting byte-for-byte to the pre-fix
        # legacy behaviour (full first pass scored non-ancient, decide only afterward) --
        # kept as an explicit escape hatch, not because 0 is recommended.
        self._antiquity_probe_reads     = int(d.get("antiquity_probe_reads", 50_000))
        # Antiquity-probe REPRESENTATIVENESS fix (RELIC-LCA holistic-fix, damage-recovery
        # engagement -- a real, separate, compounding defect from soft-clip censoring,
        # found by the adversarial review: gargammel's batch output is not randomly
        # ordered, so a strict first-K prefix can be a low-damage subset of the sample
        # even once damage itself is measured correctly -- recovering the censored
        # signal does not fix a sampling-representativeness problem). 1 (default)
        # preserves the exact legacy "first K in stream order" selection byte-for-byte
        # (see _run_bounded_antiquity_probe -- the code path collapses to exactly
        # today's loop when this is 1, by construction, not just by empirical
        # coincidence). >1 scans a wider window (stride * antiquity_probe_reads reads,
        # still bounded, still a fixed multiple of the sample-size-independent K) and
        # uses every Nth one of those (still exactly K reads) to DECIDE antiquity --
        # spreading the decision's own sample across a wider span of the stream instead
        # of concentrating it in the very first K reads, without discarding or losing
        # any of the extra reads scanned along the way (they are simply classified in
        # their normal turn once the decision is made -- see _iter_read_batches /
        # _run_bounded_antiquity_probe). Left at the byte-identical default (1) here;
        # a non-default value is a real, validated improvement (see the holistic-fix
        # damage-recovery engagement's validation log) but changing is_ancient's
        # decision for borderline real samples is exactly the kind of behavior change
        # that should be an explicit, reviewed opt-in, not a silent default flip.
        self._antiquity_probe_stride    = max(1, int(d.get("antiquity_probe_stride", 1)))
        # _absolute_quality_factor bias fix (Cluster 3): when True and is_ancient, pass
        # the damage-ADJUSTED bitscore (see _damage_adjusted_bitscore) to
        # _absolute_quality_factor's bitscore-quality-band lookup instead of the hit's
        # raw bitscore. Without this, a damage-rescued read whose raw bitscore sits
        # below _BITSCORE_QUALITY_FLOOR (e.g. raw 40 -> damage-adjusted 56) still takes
        # the steep _BITSCORE_QUALITY_FLOOR_FACTOR penalty as if it were still raw-40,
        # while an undamaged competitor naturally scoring raw 52 (no adjustment applies
        # -- it is not damage-rescued) does NOT take that penalty: a systematic bias
        # against exactly the class of reads this pipeline exists to rescue. Only ever
        # touches is_ancient=True reads (never a sample the antiquity probe leaves
        # modern), so this cannot affect the "byte-identical for every non-ancient
        # sample" stop rule regardless of its own default. Default True: this is a
        # straightforward correctness fix for a mechanism whose intended effect (reward
        # damage-adjusted quality, not raw pre-adjustment quality) it currently inverts
        # -- unlike Clusters 4/5/8's new, previously-inert mechanisms, this does not ship
        # default-off, since leaving it off would mean the pass-1 probe above makes a
        # damage-rescued read damage-aware for candidate selection and pident, only for
        # this term to then apply the OLD, incorrect penalty anyway.
        self._damage_adjusted_quality_factor = bool(d.get("damage_adjusted_quality_factor", True))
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
        # markers (rbcL, matK, 16S rRNA, COI, etc.) in the BarcodeIndex.
        #
        # This is NOT the same as "a read with only barcode hits still gets classified but
        # at a higher rank" (an earlier, false characterization here, corrected 2026-09-24):
        # _base_score's bits_factor divides by max_bits, the RAW (unweighted) max bitscore
        # among this read's candidate hits -- so when EVERY candidate hit for a read shares
        # the same barcode_weight (the common "barcode-only" case: all hits are
        # barcode-classified, typically at the same locus), that weight is a UNIFORM
        # multiplicative constant across every hit's base score. _score_hits' support_norm
        # (and everything downstream: node_support, coherence, the LCA descent thresholds)
        # is built from RATIOS of base scores to their own sum -- a uniform constant cancels
        # exactly in that ratio. Net effect for a uniform-corroboration read: EXACT
        # algebraic no-op, not even a rank shift.
        #
        # The downweight DOES have a real, and currently uneven (a barcode_locus_weight
        # floor of 0.05 vs. ceiling of 0.5 is up to a ~10-20x swing depending on reference
        # length), effect whenever a read's candidate hits have MIXED corroboration status
        # (some barcode-classified, some not, or different loci at different size-scaled
        # weights) -- which is most real reads, since a read rarely aligns exclusively to
        # barcode-only references. There the per-hit weights are no longer uniform, so they
        # no longer cancel out of support_norm's ratio, and CAN shift which taxon/rank wins.
        #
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
        # A locus type only counts toward barcode_multi_locus_min_types above if at
        # least this many reads support it -- prevents a single stray read at a
        # second locus type from fully relaxing the downweight on the same footing
        # as genuine multi-read corroboration from that type. Default 1 (any read
        # at all counts, same as a bare Set[str] membership check) is a byte-
        # identical no-op; only takes effect when explicitly raised above 1.
        self._barcode_multi_locus_min_reads_per_type = int(w.get("barcode_multi_locus_min_reads_per_type", 1))

    # ── Graduated cross-clade factor table ────────────────────────────────────
    # Keys are the *inclusive upper bound* of lca_level for that band.
    # Reads: "lca_level ≤ key → return this factor".
    _GRADUATED_FACTORS: List[Tuple[int, float]] = [
        # The LCA's level is that of its nearest RANKED ancestor (unranked clades and
        # unlisted ranks such as subfamily/infraorder walk up), so e.g. bovid-vs-cervid
        # (LCA Pecora, infraorder) resolves to order.
        (11, 1.00),   # LCA ≤ family: same family — no penalty
        (16, 0.60),   # LCA at order: cross-family within an order (e.g. dolphin vs bovid)
        (20, 0.25),   # LCA at superorder/class: cross-order within a class (e.g. Rodentia vs
                      # Lagomorpha, bat vs squirrel, bovid vs canid)
        (23, 0.08),   # LCA at superclass/phylum: cross-class within a phylum (mammal vs bird,
                      # reptile or fish — KEY CASE)
        (99, 0.02),   # LCA at kingdom or above: cross-phylum, cross-kingdom, cross-domain
                      # (mammal vs insect, animal vs plant, eukaryote vs bacterium)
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
            anc_rank = self.taxonomy.rank(anc)
            if anc_rank in _TOP_LEVEL_RANKS_NOT_BUCKETED:
                continue
            lvl = _RANK_LEVEL.get(anc_rank, -1)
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
            anc_rank = self.taxonomy.rank(anc)
            if anc_rank in _TOP_LEVEL_RANKS_NOT_BUCKETED:
                continue
            lvl = _RANK_LEVEL.get(anc_rank, -1)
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

    def _build_em_support(
        self, assignments: List["ReadAssignment"], sample_id: str
    ) -> Dict[Tuple[str, str], float]:
        """Build sample-level EM lineage support from first-pass assignments, for
        the Cluster 5 prior consumed by ``_base_score``. Each assignment
        contributes its full posterior directly to its own taxid, plus a
        half-weighted contribution to each ancestor up to (and including) the
        configured rank ceiling (``em_lineage_prior_rank_ceiling`` / `self.
        _em_lineage_prior_ceiling_level`) -- or to every ancestor up to root when
        the ceiling is disabled (default), identical to pre-Cluster-5 behavior.

        **This bounding is a second, deliberate behavior change, not merely an
        efficiency tweak** (an earlier version of this comment claimed it "avoids
        wastefully building support for ranks the lookup will never consult" --
        that is false, confirmed by direct measurement during Cluster 5's
        adversarial review, corrected here): a candidate hit whose OWN taxid is
        already at or above the ceiling has a bounded `_ceiling_bounded_ancestors`
        lookup chain of exactly itself (nothing to climb past its own already-
        satisfied ceiling), so `_base_score` genuinely DOES still try to consult
        support at that exact node. But because THIS method's own ancestor walk
        for every descendant assignment also stops at the ceiling and never
        continues past it, that node can only ever accumulate support from a read
        DIRECTLY assigned to it -- never from the aggregate signal of its more-
        specific, possibly heavily-flooded descendants. Net effect: candidates at
        or above the ceiling are structurally starved of the EM prior's benefit
        relative to candidates at or below it, which is exactly the specificity
        bias the real-data validation measures (see Cluster 5 of the RELIC-LCA
        holistic-fix plan/memory) -- intentional and validated, just previously
        mis-described as a pure optimization.

        Extracted as its own method (pure refactor out of `classify_groups_with_em`,
        no behavior change versus the inline loop it replaced) specifically so this
        half of the mechanism is independently unit-testable rather than only
        reachable through the full EM pipeline -- see
        TestCluster5EmLineagePriorCeiling.test_build_em_support_bounds_ancestor_contribution_to_ceiling
        in tests/test_relic_lca.py, added because the pre-existing end-to-end test
        could not actually distinguish a bounded builder from an unbounded one (its
        candidates are all below the ceiling, where bounded and unbounded walks
        reach the same stopping point regardless)."""
        em_support: Dict[Tuple[str, str], float] = {}
        for a in assignments:
            if a.assigned_taxid == "0":
                continue
            key: Tuple[str, str] = (sample_id, a.assigned_taxid)
            em_support[key] = em_support.get(key, 0.0) + a.posterior
            _anc_iter = (
                self._ceiling_bounded_ancestors(a.assigned_taxid, include_self=False)
                if self._em_lineage_prior_ceiling_level is not None
                else self.taxonomy.ancestors(a.assigned_taxid, include_self=False)
            )
            for anc in _anc_iter:
                akey: Tuple[str, str] = (sample_id, anc)
                em_support[akey] = em_support.get(akey, 0.0) + a.posterior * 0.5
        return em_support

    def _ceiling_bounded_ancestors(self, taxid: str, include_self: bool = True) -> List[str]:
        """Ancestors of *taxid* (leaf-first order: *taxid* itself, then parent,
        grandparent, ... up through the first ancestor at/above
        ``self._em_lineage_prior_ceiling_level``), truncated there -- used by the
        Cluster 5 EM lineage prior to stop support from silently accumulating all
        the way to root (see the ceiling's own config comment for the mechanism).
        Unlike :meth:`_genus_ancestor`/:meth:`_family_ancestor`, which collapse to
        a single node, this keeps the WHOLE in-ceiling chain -- the EM prior takes
        a max() over it, not a single lookup. Mirrors their same leaf->root walk
        and ``_RANK_LEVEL.get(rank, -1)`` threshold (unranked/unlisted ranks never
        satisfy the ceiling, so the walk continues past them, same as those two).
        Only call this when ``self._em_lineage_prior_ceiling_level is not None`` --
        it does not fall back to unbounded behavior itself. Per-instance cached on
        the self-included form, keyed on ``(ceiling_level, taxid)`` rather than
        ``taxid`` alone -- deliberately, not an oversight: ``_em_lineage_prior_
        ceiling_level`` is fixed per-instance at ``__init__`` under this
        classifier's own normal usage, so a plain-taxid key would be harmless in
        practice, but keying on the level too makes this safe even if something
        ever mutates the level on a live instance between calls (confirmed real
        risk by Opus's adversarial review, fixed here rather than left as a
        documented footgun). The self-excluded form is derived by slicing (the
        walk always appends *taxid* first, so index 0 is always *taxid* when the
        result is non-empty)."""
        ceiling_level = self._em_lineage_prior_ceiling_level
        cache_key = (ceiling_level, taxid)
        cached = self._em_ceiling_ancestor_cache.get(cache_key)
        if cached is None:
            ancs = self.taxonomy.ancestors(taxid, include_self=True)  # root → leaf order
            out: List[str] = []
            for anc in reversed(ancs):  # leaf → root
                out.append(anc)
                anc_rank = self.taxonomy.rank(anc)
                if anc_rank in _TOP_LEVEL_RANKS_NOT_BUCKETED:
                    continue  # same legacy walk as _genus_ancestor; see that set's comment
                lvl = _RANK_LEVEL.get(anc_rank, -1)
                if lvl >= ceiling_level:
                    break
            self._em_ceiling_ancestor_cache[cache_key] = out
            cached = out
        if include_self:
            return cached
        return cached[1:] if cached else cached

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
        taxid or scientific name (both are checked; a name match is only used
        when the row can describe this taxon -- same taxid, or a consistent
        kingdom/phylum -- so a homonym such as the plant genus Morus never
        weights a gannet hit, see :func:`_regional_row_matches_taxon`).

        Match order is most-specific-first (self, then successively coarser
        ancestors down to genus; taxid before name at each level) rather than
        an unordered set -- when a lineage has conflicting regional_taxa rows
        at two ranks (e.g. both a species-level and a genus-level entry with
        different weights), the first match found must be deterministic and
        must be the most specific one, not whichever a hash-set iteration
        happens to visit first.

        A matched row whose weight is missing, blank, unparseable or non-finite
        is neutral (1.0), the same fail-safe default as :meth:`_database_prior`
        -- a malformed cell must never silently become a boost. A row whose
        plausibility_category marks it implausible (a curator's decoy/confusor
        flag) is never boosted above 1.0 whatever its weight cell says."""
        if not self.regional_taxa:
            return 1.0
        genus_taxid = self._genus_ancestor(h.taxid)
        ancs = self.taxonomy.ancestors(h.taxid, include_self=True)  # root → leaf order
        # _genus_ancestor() falls back to the nearest COARSER ranked ancestor when the
        # lineage has no genus; matching up to that ancestor would leak a family/
        # order row onto the species, so such a taxon is matched on itself only.
        genus_is_real = (
            genus_taxid == h.taxid
            or _RANK_LEVEL.get(self.taxonomy.rank(genus_taxid), -1) <= _RANK_LEVEL["genus"]
        )
        if genus_taxid in ancs and genus_is_real:
            capped = ancs[ancs.index(genus_taxid):]  # genus → ... → self
        else:
            capped = [h.taxid]
        for taxid in reversed(capped):  # self first, then coarser ancestors down to genus
            row = self._regional_row_for(taxid)
            if row is None:
                continue
            raw = next(
                (str(v).strip() for v in (row.get("weight"), row.get("prior"), row.get("regional_weight"))
                 if v is not None and str(v).strip()),
                "",
            )
            try:
                weight = float(raw)
            except (TypeError, ValueError):
                return 1.0
            if not math.isfinite(weight):
                return 1.0
            weight = max(0.05, weight)
            category = str(row.get("plausibility_category") or row.get("category") or "")
            if category.strip().lower().startswith("implausible"):
                weight = min(weight, 1.0)
            return weight
        return 1.0

    def _regional_row_for(self, taxid: str) -> Optional[Dict[str, str]]:
        """regional_taxa row of one lineage taxon (taxid first, then a homonym-safe name
        match, see :func:`_regional_lookup`); memoised per taxid for the current table."""
        holder = self.__dict__.get("_regional_row_cache")
        if holder is None or holder[0] is not self.regional_taxa or holder[2] != len(self.regional_taxa):
            holder = (self.regional_taxa, {}, len(self.regional_taxa))
            self.__dict__["_regional_row_cache"] = holder
        cache = holder[1]
        if taxid in cache:
            return cache[taxid]
        row = _regional_lookup(self.regional_taxa, taxid, self.taxonomy)
        cache[taxid] = row
        return row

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
        locus_diversity: Optional[Dict[Tuple[str, str], Dict[str, int]]] = None,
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
                type_counts = locus_diversity.get((sample_id, h.taxid))
                if type_counts:
                    qualifying_types = sum(
                        1 for n in type_counts.values()
                        if n >= self._barcode_multi_locus_min_reads_per_type
                    )
                    if qualifying_types >= min_types:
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
        genus/family/order tiers are at alpha=0.0 (their in-code fallback). The shipped
        default_config.toml sets family and order to 0.10, so those two tiers are live by
        default; genus stays 0.0 (see [weights] there). The family/order tiers use the same rank-group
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
        # Cluster 3 fix: feed the quality-band lookup the damage-ADJUSTED bitscore for
        # an ancient sample's reads (same bitscore _candidate_hits already uses to widen
        # the candidate set for is_ancient=True -- see _damage_adjusted_bitscore), not
        # the raw pre-adjustment bitscore. Without this, a damage-rescued hit whose raw
        # bitscore sits below _BITSCORE_QUALITY_FLOOR still eats the steep
        # _BITSCORE_QUALITY_FLOOR_FACTOR penalty even though its pident just above was
        # already damage-corrected -- the two terms would disagree about whether this
        # hit's quality reflects raw or damage-corrected evidence. Guarded by
        # _damage_adjusted_quality_factor (default True) and, structurally, by
        # is_ancient itself: a sample the antiquity probe never flags ancient always has
        # is_ancient=False here, so this branch cannot touch it regardless of the flag.
        _quality_bitscore = (
            self._damage_adjusted_bitscore(h)
            if (is_ancient and self._damage_adjusted_quality_factor)
            else h.bitscore
        )
        score *= self._absolute_quality_factor(pident, qcov, _quality_bitscore)
        if self._w_regional:
            score *= self._regional_prior(h) ** self._w_regional
        if self._w_database:
            score *= self._database_prior(h) ** self._w_database
        # EM prior: multiply by sample-level support for this taxon (normalized)
        if em_support and sample_id and self._w_em > 0:
            # Cluster 5: when a rank ceiling is configured, use the independently
            # bounded ancestor chain for THIS lookup specifically, not anc_cache --
            # anc_cache/anc_map is a shared, unbounded precompute reused by other
            # scoring/propagation logic unrelated to the EM prior (see _score_hits),
            # so truncating it here would silently bound those other uses too. When
            # the ceiling is disabled (em_lineage_prior_rank_ceiling = ""; the shipped
            # config sets "genus"), this branch is never taken.
            if self._em_lineage_prior_ceiling_level is not None:
                ancs = self._ceiling_bounded_ancestors(h.taxid, include_self=True)
            else:
                ancs = anc_cache[h.taxid] if anc_cache else self.taxonomy.ancestors(h.taxid, include_self=True)
            lineage_support = max(
                (em_support.get((sample_id, anc), 0.0) for anc in ancs),
                default=0.0,
            )
            # Soft prior: 1.0 at zero support, growing as log(1 + support) to damp
            # runaway feedback on already dominant taxa. Not bounded above: 2.0 at
            # support ~54, ~3.3 at support 10,000 (before the em_support exponent).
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
                # Soft tie-break: admit hits tied with the genus best even past the hard cap.
                # Uses genus_soft_cap_tbf_fraction (own, independently-configurable
                # threshold; defaults to top_bitscore_frac's own value -- see its
                # definition above for why this is currently a tautology).
                within_genus_tbf = (
                    self._genus_soft_cap_tbf
                    and rank_score[id(h)] >= genus_best_bits[genus] * self._genus_soft_cap_tbf_fraction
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

    def _genus_evidence_in_scope(self, genus_taxid: str) -> bool:
        """Return True if *genus_taxid*'s kingdom is in genus_evidence_kingdoms (cached).

        Mirrors :meth:`_family_in_cap_scope` exactly, one rank deeper.
        """
        cached = self._genus_kingdom_in_scope_cache.get(genus_taxid)
        if cached is not None:
            return cached
        result = _taxon_kingdom(genus_taxid, self.taxonomy) in self._genus_evidence_kingdoms
        self._genus_kingdom_in_scope_cache[genus_taxid] = result
        return result

    def _apply_genus_evidence_concavity(self, hits: List[Hit], base: List[float]) -> List[float]:
        """Cluster 7 Component A: within-genus concave evidence aggregation.

        Called from :meth:`_score_hits` immediately after per-hit ``base`` scores are
        computed and BEFORE any summation (``base_by_taxid``/``lineage_support``/
        ``support_norm``/``coh_by_taxid``/``parent_share_by_taxid``/``ref_taxid``) is
        derived from them. Only ever called when ``self._genus_evidence_enabled`` is
        True (``genus_evidence_alpha < 1.0``, the default 0.25 included) -- callers must
        check that first; at alpha=1.0 this method is never invoked at all (exact no-op
        fast path).

        Per read:
            q_t    = max base[h] over hits of taxid t                (per-taxid quality)
            q*_G   = max q_t over taxids t sharing a genus G (`_genus_ancestor`), i.e.
                     the quality of genus G's OWN top taxid
            Q_read = max q_t over EVERY taxid on the read, any genus, in- or
                     out-of-scope (the read's global best)
            f_t  = 1.0    if t IS its genus's own top taxid (q_t == q*_G, ties broken
                          by taxid string -- see below), UNCONDITIONALLY
                 = 1.0    elif genus_evidence_tie_fraction > 0
                          and q_t  >= (1 - genus_evidence_tie_fraction) * q*_G
                          and q*_G >= (1 - genus_evidence_tie_fraction) * Q_read
                 = alpha  otherwise
            base[h] *= f_{taxid(h)}  for every hit h

        This is the COMPOUND, READ-scoped tie rule: a non-top sibling taxid only
        keeps full weight if it is BOTH (a) near-tied with its OWN genus's top AND
        (b) that genus's own top is itself near-tied with the READ's global best
        across every genus on the read. A within-genus-only rule (checking (a)
        alone) lets two near-tied-but-both-clearly-inferior siblings in a genus that
        isn't even competitive on this read both keep full weight merely for
        agreeing with each other -- validated against fable's
        prototype_mechanisms.py "D" arms (`proto_group_tie_scope="read"`, the arm
        its own validation explicitly recommended to ship) versus the simpler
        within-genus-only "B3" arms (`proto_group_tie_scope="group"`), which that
        validation found "blunts the fix". A taxid that IS its own genus's top
        always keeps f_t = 1.0 with NO read-competitiveness gate -- only non-top
        near-tied siblings are subject to condition (b).

        Ties within a genus (multiple taxids sharing the same maximal q_t) are
        broken by taxid string (`(q_t, taxid)` comparison), matching the validated
        prototype exactly -- only the resulting (quality, taxid)-maximal pair is
        "the genus's own top"; any other taxid with an equal q_t is a near-tied
        SIBLING, not automatically exempt, and is subject to the compound gate like
        any other non-top taxid.

        Within a single taxid, accessions still sum in full (this method never
        touches that) -- only the number of distinct, clearly-inferior sibling
        TAXIDS within the same genus is compressed. Never drops evidence: alpha > 0
        is the only validated/recommended range (alpha == 0 would zero out
        non-tied siblings entirely, which is exactly the discard-shaped regression
        class this design explicitly avoids).

        Only taxa whose genus kingdom is in ``genus_evidence_kingdoms`` are touched
        (``_genus_evidence_in_scope``); every other hit implicitly keeps f_t = 1.0.
        Q_read (the read's global best) is restricted to genera in kingdom scope --
        NOT computed over every taxid on the read regardless of kingdom, unlike the
        originally validated prototype. An out-of-scope "ringer" hit (e.g. a spurious
        plant/bacterial alignment on an otherwise clean animal read) must never be able
        to inflate Q_read, because that would make an in-scope genus's own top look
        "less competitive" than it really is among its actual peers and trigger
        compression it shouldn't -- which then also lowers `total` in `_score_hits`
        and mechanically inflates the out-of-scope ringer's own `support_norm`, even
        though the ringer's own `base` was never touched. This was found to cause real
        cross-kingdom miscalls (e.g. a rodent read pushed to a specific wrong plant
        call) during Cluster 7 validation and is covered by
        TestCluster7GenusEvidenceKingdomScope's cross-kingdom-ringer regression test.

        Returns a NEW list (input ``base`` is not mutated in place) so that
        ``node[root] == total`` continues to hold by construction: `total` is computed
        from this same returned list immediately afterwards in `_score_hits`, and every
        downstream node value is a plain sum over it.
        """
        alpha = self._genus_evidence_alpha
        tie_fraction = self._genus_evidence_tie_fraction

        # Per-taxid max base (q_t) -- one pass over hits.
        q_by_taxid: Dict[str, float] = {}
        for i, h in enumerate(hits):
            t = h.taxid
            bv = base[i]
            prev = q_by_taxid.get(t)
            if prev is None or bv > prev:
                q_by_taxid[t] = bv

        # Group per-taxid q_t by genus, tracking each genus's own top (q_t, taxid)
        # pair -- ties broken by taxid string, matching the validated prototype's
        # `(key[t], t) > cur` comparison exactly.
        genus_of_taxid: Dict[str, str] = {}
        group_top: Dict[str, Tuple[float, str]] = {}
        for t, qt in q_by_taxid.items():
            g = self._genus_ancestor(t)
            genus_of_taxid[t] = g
            cur = group_top.get(g)
            if cur is None or (qt, t) > cur:
                group_top[g] = (qt, t)

        # Q_read: the read's own global best quality, restricted to genera whose
        # kingdom is in scope -- an out-of-kingdom genus's own top must not count as
        # part of "the read's competitive field" for the purposes of this gate (see
        # the docstring above). Equivalently the max over in-scope per-genus tops.
        read_best_q = max(
            (qt for g, (qt, _) in group_top.items() if self._genus_evidence_in_scope(g)),
            default=0.0,
        )

        # Cross-kingdom guard (additive, default 0.0 = exact no-op -- see this method's own
        # config-site comment in __init__ for the real validation finding behind it). The
        # read's best quality among OUT-of-scope taxa only -- if this is competitive with an
        # in-scope genus's own top, that genus's siblings are left fully unexempted below,
        # regardless of what the tie-rule would otherwise have decided.
        guard_fraction = self._genus_evidence_cross_kingdom_guard_fraction
        out_of_scope_best_q = 0.0
        if guard_fraction > 0.0:
            out_of_scope_best_q = max(
                (qt for t, qt in q_by_taxid.items() if not self._genus_evidence_in_scope(genus_of_taxid[t])),
                default=0.0,
            )

        # Only taxids that end up with f_t = alpha are recorded; every taxid absent
        # from this dict implicitly keeps f_t = 1.0 (genus's own top, a read-scoped
        # near-tie, cross-kingdom-contested, or out of kingdom scope).
        dampened_taxids: Dict[str, float] = {}
        for t, qt in q_by_taxid.items():
            g = genus_of_taxid[t]
            if not self._genus_evidence_in_scope(g):
                continue
            gbest, gbest_taxid = group_top[g]
            if gbest <= 0:
                continue
            if t == gbest_taxid:
                continue  # t IS its genus's own top taxid -- never compressed
            if guard_fraction > 0.0 and out_of_scope_best_q >= guard_fraction * gbest:
                continue  # a real out-of-kingdom competitor exists for this genus on this
                          # read -- don't compress any of its siblings this read
            if (
                tie_fraction > 0.0
                and qt >= (1.0 - tie_fraction) * gbest
                and gbest >= (1.0 - tie_fraction) * read_best_q
            ):
                continue  # near-tied within its genus AND that genus is itself
                          # competitive with the read's global best
            dampened_taxids[t] = alpha

        if not dampened_taxids:
            return base
        return [
            base[i] * dampened_taxids[h.taxid] if h.taxid in dampened_taxids else base[i]
            for i, h in enumerate(hits)
        ]

    def _score_hits(self, hits: List[Hit], em_support: Optional[Dict[Tuple[str, str], float]] = None, sample_id: str = "", is_ancient: bool = False, tie_out: Optional[List[str]] = None) -> Tuple[List[float], Dict[str, List[str]]]:
        # *tie_out*, when given, receives the plurality-tied taxids if they span clades
        # (see the tie-symmetric block below); untouched otherwise.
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
        # Cluster 7 Component A: within-genus concave evidence aggregation. Must run
        # here -- after base scores are computed, before ANYTHING below derives from
        # them (base_by_taxid, lineage_support, support_norm, coh_by_taxid,
        # parent_share_by_taxid, ref_taxid all propagate from `base`) -- so the
        # compression is inherited by every downstream node without any node-level
        # rewrite, and `total` below is computed from the same (possibly reweighted)
        # list, preserving node[root] == total by construction. Exact no-op at
        # alpha=1.0 (fast path: skip the call entirely).
        if self._genus_evidence_enabled:
            base = self._apply_genus_evidence_concavity(hits, base)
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
        # Cluster 7 Component B: quality-aware isolated-hit-penalty trigger. "volume"
        # mode is the original test (parent_share_by_taxid[t] < 0.25, computed
        # unconditionally above as it always has been). The default "quality" mode
        # instead asks whether anything under the hit's parent node is COMPETITIVE with
        # the read's own best hit, regardless of how much of the parent's mass share it
        # holds -- needs a per-node best-base map, the same cost class as
        # lineage_support above (one extra pass, max instead of sum). Kingdom-scoped via
        # `_genus_evidence_in_scope` below, same `genus_evidence_kingdoms` gate Component A
        # uses -- a taxid outside scope (e.g. bacterial) always falls back to the volume
        # trigger regardless of `isolated_penalty_mode`, so quality mode never changes
        # behaviour outside its intended target population.
        isolated_quality_mode = self._isolated_penalty_mode == "quality"
        node_best_base: Dict[str, float] = {}
        read_best_base = 0.0
        if isolated_quality_mode:
            # Restricted to taxids in kingdom scope, matching the `isolated_by_taxid`
            # gate below (`self._genus_evidence_in_scope(taxid)`) -- an out-of-kingdom
            # "ringer" hit must not be able to inflate read_best_base/node_best_base,
            # since that raises isolated_quality_threshold for every in-scope taxid
            # being checked against a competitor that was never actually in its real
            # taxonomic competitive field. Same cross-kingdom-coupling class of bug as
            # Component A's Q_read scoping above.
            q_by_taxid_isolated: Dict[str, float] = {}
            for i, h in enumerate(hits):
                t = h.taxid
                if not self._genus_evidence_in_scope(t):
                    continue
                bv = base[i]
                prev = q_by_taxid_isolated.get(t)
                if prev is None or bv > prev:
                    q_by_taxid_isolated[t] = bv
            read_best_base = max(q_by_taxid_isolated.values()) if q_by_taxid_isolated else 0.0
            for taxid, qt in q_by_taxid_isolated.items():
                for anc in anc_map[taxid]:
                    prev = node_best_base.get(anc)
                    if prev is None or qt > prev:
                        node_best_base[anc] = qt
        isolated_quality_threshold = self._isolated_penalty_quality_fraction * read_best_base
        isolated_by_taxid: Dict[str, bool] = {}
        for taxid, ancs in anc_map.items():
            informative = ancs[2:] if len(ancs) > 2 else ancs
            coh_by_taxid[taxid] = max([support_norm.get(a, 0.0) for a in informative]) if informative else 1.0
            parent = self.taxonomy.parent(taxid)
            parent_share_by_taxid[taxid] = support_norm.get(parent, 0.0) if parent else 1.0
            if isolated_quality_mode and self._genus_evidence_in_scope(taxid):
                parent_best = node_best_base.get(parent, 0.0) if parent else read_best_base
                isolated_by_taxid[taxid] = parent_best < isolated_quality_threshold
            else:
                isolated_by_taxid[taxid] = parent_share_by_taxid[taxid] < 0.25
        multi_hit = len(hits) > 1
        penalty_factor = max(0.05, 1.0 - isolated_penalty)

        # Cross-clade suppression: hits whose LCA with the plurality-winner taxid is at or
        # above the cross_clade_rank_threshold receive a graduated suppression factor.
        # Using the plurality winner (highest total base score) rather than the single
        # best-bitscore hit avoids penalising e.g. bovids when the single best hit is a
        # dolphin at marginally higher bitscore. NOTE this protection comes from
        # `_base_score` itself already weighting identity heavily (confirmed empirically
        # on TestBovidClusterBeatsIsolatedDolphin's own fixture: the dolphin hit has the
        # highest raw BITSCORE of the three candidates, 193 vs bovids' 190/188, but the
        # LOWEST computed `base` score, 0.18 vs 0.74/0.79, because its pident is lower) --
        # NOT from summing multiple hits of the same taxid (that fixture has exactly one
        # hit per taxid, so sum and max are identical there). See `ref_taxid_mode` below.
        #
        # Graduated mode: factor steps down with the LCA's rank level (see _GRADUATED_FACTORS):
        #   LCA ≤ family (11)            → 1.00 (same family, no penalty)
        #   LCA at order (16)            → 0.60 (mild: cross-family within an order)
        #   LCA at superorder/class (20) → 0.25 (moderate: cross-order, e.g. rodent vs rabbit)
        #   LCA at superclass/phylum (23)→ 0.08 (strong: cross-class, e.g. mammal vs bird/fish)
        #   above                        → 0.02 (near-zero: cross-phylum and beyond)
        # Tie-break explicitly on (score, taxid) -- an epsilon-sized score tie between
        # two candidate taxids previously fell through to dict/list insertion order
        # (whichever hit LAST happened to report first for this read), silently picking
        # a different "reference" taxid -- and therefore a different ref_anc_set/LCA --
        # for numerically-identical input, which can swing cross_clade_weight_by_taxid
        # by orders of magnitude for every OTHER candidate on this read (a near-tie is
        # exactly where the graduated cross-clade penalty's rank cutoffs are most
        # sensitive to which taxid wins).
        #
        # ref_taxid_mode "sum" (the original behaviour): plurality winner by SUMMED
        # per-taxid base across all its hits. "max" (default): plurality winner by
        # each taxid's own SINGLE BEST hit instead -- a 2026-10-13
        # dual Opus+Fable adversarial finding (Cluster 7 follow-up) that "sum" lets a
        # taxon with many redundant reference accessions at a conserved locus out-vote a
        # true, reference-SPARSE taxon that has the single strongest individual hit (the
        # same reference-density-asymmetry theme as the Cluster 6/7 composite-score and
        # genus-evidence-alpha findings) -- implicated in both specific flagship
        # cross-kingdom miscalls (Yukon Pentapetalae, Ontario Trichoderma) and the
        # broader thin-reference FP pattern found on Patagonia's endemic flora/Mylodon.
        # Empirically confirmed "max" does NOT regress the bovid-vs-dolphin protection
        # above (see this block's own comment) before being added as an option.
        if self._ref_taxid_mode == "max":
            max_base_by_taxid: Dict[str, float] = {}
            for i, h in enumerate(hits):
                t = h.taxid
                bv = base[i]
                prev = max_base_by_taxid.get(t)
                if prev is None or bv > prev:
                    max_base_by_taxid[t] = bv
            plurality_by_taxid = max_base_by_taxid
        else:
            plurality_by_taxid = base_by_taxid
        ref_taxid = max(plurality_by_taxid, key=lambda t: (plurality_by_taxid[t], t))

        def _factor_vs_ref(ancs: List[str], ref_anc_set: frozenset) -> float:
            # LCA = deepest ancestor shared with the reference (ancs is root-first, leaf-last)
            lca_txid = next((t for t in reversed(ancs) if t in ref_anc_set), None)
            if lca_txid is None:
                return self._graduated_cross_clade_factor(99)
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
            return self._graduated_cross_clade_factor(lca_level)

        # Tie-symmetric reference: when several taxids tie for the plurality score, the
        # (score, taxid) tie-break above is a string comparison on taxid, not evidence.
        # Letting that arbitrary winner suppress the other tied candidates (x0.08 for a
        # mammal-vs-bird tie, x0.02 cross-domain) turns a 50/50 read into a ~0.93-0.98
        # "posterior" for whichever side's taxid sorts higher. Instead, every tied taxid
        # keeps factor 1.0 and every other taxid gets the MOST LENIENT factor over the
        # tied references, so the walk sees the real ambiguity and stops at their LCA.
        # Exact no-op when there is no tie. With nothing suppressed, an all-way tie (a
        # conserved locus shared by many references) would otherwise let the walk follow
        # how many references each clade has, not which clade is right -- so when the
        # tied taxids span clades (would have suppressed each other) they are reported
        # through *tie_out* and classify_read stops the walk at the read's candidate LCA.
        tied_refs = [ref_taxid]
        if self._cross_clade_tie_symmetric:
            top = plurality_by_taxid[ref_taxid]
            tol = 1e-9 * abs(top)
            tied_refs = sorted(t for t, v in plurality_by_taxid.items() if top - v <= tol)
        cross_clade_weight_by_taxid: Dict[str, float] = {}
        if len(tied_refs) == 1:
            ref_anc_set: frozenset = frozenset(anc_map[ref_taxid])
            for taxid, ancs in anc_map.items():
                if taxid == ref_taxid:
                    cross_clade_weight_by_taxid[taxid] = 1.0
                    continue
                cross_clade_weight_by_taxid[taxid] = _factor_vs_ref(ancs, ref_anc_set)
        else:
            tied_set = set(tied_refs)
            tied_anc_sets = [frozenset(anc_map[t]) for t in tied_refs]
            for taxid, ancs in anc_map.items():
                if taxid in tied_set:
                    cross_clade_weight_by_taxid[taxid] = 1.0
                    continue
                cross_clade_weight_by_taxid[taxid] = max(
                    _factor_vs_ref(ancs, s) for s in tied_anc_sets
                )
            if tie_out is not None:
                ref_anc_set = frozenset(anc_map[ref_taxid])
                if any(_factor_vs_ref(anc_map[t], ref_anc_set) < 1.0 for t in tied_refs if t != ref_taxid):
                    tie_out.extend(tied_refs)

        scores: List[float] = []
        for i, h in enumerate(hits):
            coh = coh_by_taxid[h.taxid]
            score = base[i] * ((0.5 + 0.5 * coh) ** coherence_w)
            if isolated_by_taxid[h.taxid] and multi_hit:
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

    def _lookdown_rank(
        self, taxid: str, node_support: Dict[str, float], threshold_map: Dict[str, float],
    ) -> Optional[str]:
        """RELIC-LCA holistic-fix Cluster 4: walk DOWN the max-support child chain
        from *taxid* -- at each step picking the child with the greatest
        node_support, the identical selection ``_walk_tree`` itself uses to choose
        a read's next descent step -- until reaching a rank present in
        *threshold_map*. Returns that rank's key (already ``" " -> "_"``
        normalised), or None if the chain runs out (no supported children left,
        or a defensive cycle guard fires) before finding one.

        This is a look-DOWN, not a look-UP to the nearest ranked ancestor. Both
        models' cross-review found the look-up alternative provably fails on its
        own headline example: the configured threshold maps here only cover
        species/genus/family/order/superorder, so walking UP from an unranked
        node like Boreoeutheria reaches Mammalia (class, not configured in
        either map) and falls back to the exact same loose default this fix
        exists to remove. Looking down instead finds whatever ranked node the
        evidence in THIS candidate distribution is actually converging toward,
        and grades entry into the unranked ancestor by that node's real
        strictness.
        """
        cur = taxid
        seen: Set[str] = {cur}
        for _ in range(40):  # taxonomy depth never remotely approaches this bound
            node = self.taxonomy.taxa.get(cur)
            children = [c for c in node.children if node_support.get(c, 0.0) > 0] if node else []
            if not children:
                return None
            cur = max(children, key=lambda c: (node_support.get(c, 0.0), c))
            if cur in seen:
                return None  # defensive: never loop on a taxonomy cycle
            seen.add(cur)
            rank_key = self.taxonomy.rank(cur).replace(" ", "_")
            if rank_key in threshold_map:
                return rank_key
        return None

    def _threshold_for_rank(
        self,
        rank: str,
        taxid: Optional[str] = None,
        node_support: Optional[Dict[str, float]] = None,
    ) -> float:
        rank_key = rank.replace(" ", "_")
        if rank_key in self._rank_thresholds:
            return self._rank_thresholds[rank_key]
        # Scoped to genuinely UNranked nodes only (see _is_unranked_rank) -- a real,
        # named rank that simply has no configured threshold (class/phylum/tribe/
        # subgenus/etc) keeps its pre-Cluster-4 flat-default fallback unchanged,
        # exactly as before this fix existed.
        if (
            self._unranked_lookdown_enabled
            and taxid is not None
            and node_support is not None
            and _is_unranked_rank(rank)
        ):
            resolved = self._lookdown_rank(taxid, node_support, self._rank_thresholds)
            if resolved is not None:
                return self._rank_thresholds[resolved]
        if self._rank_threshold_ladder:
            # Named ranks strictly between species and order with no configured
            # threshold (subgenus/section/species group, subtribe/tribe/subfamily,
            # superfamily/infraorder/suborder) take the nearest FINER configured
            # rank's threshold, so e.g. a tribe is never easier to enter than the
            # genus beneath it. Infraspecific ranks and everything above order keep
            # the flat min_node_posterior.
            level = self._full_rank_level.get(rank)
            if (
                level is not None
                and self._full_rank_level["species"] < level < self._full_rank_level["order"]
            ):
                finer = [v for lvl, v in self._threshold_ladder if lvl <= level]
                if finer:
                    return finer[-1]
        return self._min_node_posterior

    def _walk_tree(self, node_support: Dict[str, float], total: float, diversity_boosts: Optional[Dict[str, float]] = None, floor_taxid: Optional[str] = None) -> Tuple[str, float, str, float, str]:
        # *floor_taxid*: the walk may only descend along this node's own lineage and
        # stops on reaching it (used for cross-clade plurality ties: the call may stop
        # above the floor but never resolve below or beside it).
        margin_min = self._min_posterior_margin
        diversity_boosts = diversity_boosts or {}
        floor_lineage = (
            frozenset(self.taxonomy.ancestors(floor_taxid, include_self=True)) if floor_taxid else None
        )
        root = self.taxonomy.root_taxid if self.taxonomy.root_taxid in self.taxonomy.taxa else next(iter(self.taxonomy.taxa))
        cur = root
        reason_bits: List[str] = []
        while True:
            if floor_lineage is not None and cur == floor_taxid:
                reason_bits.append(f"stopped at cross-clade tie LCA {self.taxonomy.name(cur)}")
                break
            children = [c for c in self.taxonomy.taxa.get(cur).children if node_support.get(c, 0.0) > 0] if cur in self.taxonomy.taxa else []
            if not children:
                break
            ranked = sorted(children, key=lambda c: node_support.get(c, 0.0), reverse=True)
            best = ranked[0]
            best_post = node_support.get(best, 0.0) / total if total else 0.0
            second = ranked[1] if len(ranked) > 1 else ""
            second_post = node_support.get(second, 0.0) / total if second and total else 0.0
            margin = best_post - second_post
            thresh = self._threshold_for_rank(
                self.taxonomy.rank(best), taxid=best, node_support=node_support,
            ) + self._diversity_boost_for_rank(best, diversity_boosts)
            if floor_lineage is not None and best not in floor_lineage:
                reason_bits.append(
                    f"stopped above {self.taxonomy.name(best)}: off the cross-clade tie LCA "
                    f"{self.taxonomy.name(floor_taxid)}"
                )
                break
            if best_post + self._walk_posterior_tolerance >= thresh and margin >= margin_min:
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

    _CALL_SPECIES_OR_GENUS_RANKS = frozenset({
        "species", "subspecies", "strain", "isolate", "varietas", "forma",
        "species group", "species subgroup", "genus", "subgenus",
    })

    def _call_is_above_genus(self, taxid: str) -> bool:
        """True when *taxid* is neither at nor below a genus (same test as the composite
        gate's v2 side in summarize_assignments). Only evaluated when the above-genus
        outside-best-hit margin differs from the general one."""
        if self._outside_best_hit_floor_margin_above_genus == self._outside_best_hit_floor_margin:
            return False
        cached = self._call_above_genus_cache.get(taxid)
        if cached is None:
            if self.taxonomy.rank(taxid) in self._CALL_SPECIES_OR_GENUS_RANKS:
                cached = False
            else:
                cached = not any(
                    self.taxonomy.rank(anc) == "genus"
                    for anc in self.taxonomy.ancestors(taxid, include_self=True)
                )
            self._call_above_genus_cache[taxid] = cached
        return cached

    def _guard_call_is_above_genus(self, taxid: str) -> bool:
        """Same test as _call_is_above_genus but unconditional (the containment guard's own
        above_genus mode must not depend on the outside-best-hit margins)."""
        cached = self._guard_above_genus_cache.get(taxid)
        if cached is None:
            if self.taxonomy.rank(taxid) in self._CALL_SPECIES_OR_GENUS_RANKS:
                cached = False
            else:
                cached = not any(
                    self.taxonomy.rank(anc) == "genus"
                    for anc in self.taxonomy.ancestors(taxid, include_self=True)
                )
            self._guard_above_genus_cache[taxid] = cached
        return cached

    def _containment_guard_target(
        self, assigned: str, candidates: List[Hit], anc_map: Dict[str, Any],
    ) -> Optional[str]:
        """Containment guard. The tied top-hit set is every candidate hit whose bitscore is within
        containment_guard_score_margin of the best candidate bitscore (margin inclusive; ties at
        the best score always belong to it). If *assigned* is an ancestor-or-equal of at least
        one taxon in that set it is contained and None is returned (no change). Otherwise the
        nearest ancestor of *assigned* that is an ancestor-or-equal of at least one top-hit taxon
        is returned (the minimal raise that makes the call consistent with the best evidence;
        deliberately NOT the LCA of the top-hit taxa, which can sit below / beside the call and
        would hand back a MORE specific call than the one being corrected). When no ancestor
        qualifies the root is returned (the caller maps root / domain-level to unclassified).
        No candidates -> None. In "above_genus" mode calls at or below genus are left alone."""
        if not candidates:
            return None
        if self._containment_guard == "above_genus" and not self._guard_call_is_above_genus(assigned):
            return None
        best = max(h.bitscore for h in candidates)
        floor = best - self._containment_guard_margin - 1e-9
        top_taxa = {h.taxid for h in candidates if h.bitscore >= floor and h.taxid not in ("", "0")}
        if not top_taxa:
            return None
        top_anc: Set[str] = set()
        for t in top_taxa:
            a = anc_map.get(t)
            if not a:
                a = self.taxonomy.ancestors(t, include_self=True)
            top_anc.update(a)
        if assigned in top_anc:
            return None
        for anc in reversed(self.taxonomy.ancestors(assigned, include_self=False)):
            if anc in top_anc:
                return anc
        return self.taxonomy.root_taxid

    def _ceiling_level_of(self, taxid: str) -> int:
        """Level of a node on the _CEILING_RANK_LEVEL scale: its own rank when tabulated,
        otherwise (clade / no rank / unknown) the nearest ranked ancestor's level; a node with
        no ranked ancestor counts as 99 (broader than any ceiling)."""
        lvl = _CEILING_RANK_LEVEL.get(self.taxonomy.rank(taxid))
        if lvl is not None:
            return lvl
        for anc in reversed(self.taxonomy.ancestors(taxid, include_self=False)):
            lvl = _CEILING_RANK_LEVEL.get(self.taxonomy.rank(anc))
            if lvl is not None:
                return lvl
        return 99

    def _short_read_ceiling_target(self, assigned: str) -> Optional[str]:
        """Nearest ancestor-or-equal of *assigned* whose level is at or above the configured
        short-read ceiling (None when the call already is, or no ceiling is configured)."""
        ceil = self._short_read_ceiling_level
        if ceil is None or self._ceiling_level_of(assigned) >= ceil:
            return None
        for anc in reversed(self.taxonomy.ancestors(assigned, include_self=False)):
            if self._ceiling_level_of(anc) >= ceil:
                return anc
        return self.taxonomy.root_taxid

    def _second_path_info(self, taxid: str, node_support: Dict[str, float], total: float) -> Tuple[str, float]:
        """Return (runner-up sibling taxid, its posterior) for *taxid*'s parent node."""
        parent = self.taxonomy.parent(taxid)
        siblings = [c for c in self.taxonomy.taxa.get(parent, self.taxonomy.taxa.get(taxid)).children
                    if c != taxid and node_support.get(c, 0.0) > 0] if parent in self.taxonomy.taxa else []
        if not siblings:
            return "", 0.0
        # Tie-break explicitly on (support, taxid) -- see ref_taxid's identical fix
        # above; a support tie between two siblings previously fell through to
        # taxonomy.children's insertion order (arbitrary, not a real preference).
        sec = max(siblings, key=lambda c: (node_support.get(c, 0.0), c))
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
        self,
        rank: str,
        read_len: Optional[float] = None,
        taxid: Optional[str] = None,
        node_support: Optional[Dict[str, float]] = None,
        allow_unranked_lookdown: bool = True,
    ) -> Optional[float]:
        entropy_map = {
            "species": self._max_entropy_species,
            "genus": self._max_entropy_genus,
            "family": self._max_entropy_family,
            "order": self._max_entropy_order,
        }
        base = entropy_map.get(rank)
        if base is None:
            # RELIC-LCA holistic-fix Cluster 4: previously this unconditionally
            # returned None here, which _apply_entropy_pullup treats as "stop --
            # nothing more to check" -- so a call that lands on, or gets pulled up
            # into, an unranked node (e.g. Boreoeutheria) could never be pulled up
            # any further, no matter how high its entropy. When enabled, resolve a
            # substitute ceiling the same way _threshold_for_rank resolves the
            # posterior threshold: look DOWN the max-support child chain from
            # *taxid* to the nearest rank with a real configured ceiling.
            # Scoped to genuinely unranked nodes only -- see _threshold_for_rank's
            # identical comment. A real, named rank with no configured entropy
            # ceiling (tribe/superorder/etc) is a pre-existing, deliberate pullup
            # exemption (see this method's own docstring below) and stays
            # untouched by Cluster 4.
            #
            # Post-review refinement (2026-10-05): *allow_unranked_lookdown*, set
            # by _apply_entropy_pullup once its own rescue budget
            # (unranked_threshold_lookdown_max_pullup_rescues) is exhausted. The
            # lookdown always resolves to whatever real rank is nearest among
            # *taxid*'s own descendants, which for a long run of unranked
            # ancestors (e.g. plant clades with no ranked stop before class) can
            # keep finding the same loose rank's ceiling at every step, letting
            # entropy pullup cascade all the way to class. Bounding the number of
            # rescues (not the lookdown walk itself, which stays a single-shot
            # per-call primitive used identically by the still-unbounded
            # posterior-descent gate in _threshold_for_rank) fixes this without
            # touching the descent-gating mechanism at all.
            # CORRECTED 2026-10-05 (post independent Opus+Fable adversarial
            # review): this budget is CUMULATIVE per walk (never resets when the
            # walk passes a ranked node), not a true "consecutive" counter, and
            # it is NOT mammal-safe at the default of 2 -- the real
            # Boreoeutheria->Eutheria->Theria->Mammalia chain is 3 consecutive
            # unranked steps and the cap genuinely truncates it at Theria. See
            # _apply_entropy_pullup's docstring for the full correction.
            if (
                self._unranked_lookdown_enabled
                and allow_unranked_lookdown
                and taxid is not None
                and node_support is not None
                and _is_unranked_rank(rank)
            ):
                resolved = self._lookdown_rank(taxid, node_support, entropy_map)
                if resolved is not None:
                    base = entropy_map[resolved]
            elif self._rank_entropy_ceiling_ladder and not _is_unranked_rank(rank):
                # A named rank at or below order with no configured ceiling (e.g.
                # tribe, subfamily, subgenus, suborder, subspecies) takes the
                # ceiling of the nearest COARSER configured rank instead of
                # stopping the pullup. Above order still stops, as before.
                level = self._full_rank_level.get(rank)
                if level is not None:
                    coarser = [v for lvl, v in self._entropy_ladder if lvl >= level]
                    if coarser:
                        base = coarser[0]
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
        self,
        assigned: str,
        rank: str,
        ent: float,
        read_len: Optional[float] = None,
        node_support: Optional[Dict[str, float]] = None,
        candidate_lca: Optional[str] = None,
    ) -> Tuple[str, str, bool]:
        """Pull the call up to the parent rank when the accepted rank's own hit-
        distribution entropy exceeds its threshold (repeating until the new
        rank's threshold clears, or the rank has no configured threshold, e.g.
        tribe/superorder -- those are left as-is, matching the pre-existing
        per-rank threshold set used by the (formerly cosmetic) high_entropy_*
        status tags -- UNLESS unranked_threshold_lookdown_enabled resolves a
        substitute ceiling for an unranked node, or unconfigured_rank_entropy_ceiling
        gives a named rank at or below order (tribe, subfamily, subgenus, ...) the
        nearest coarser configured ceiling; see _entropy_threshold_for_rank).

        *candidate_lca*, with entropy_pullup_cap_at_lca on, stops the walk once it
        reaches the candidates' own LCA (or is already above it).

        Rationale: high entropy at a rank means the read's evidence is spread
        thinly across multiple sibling taxa at that rank (e.g. several
        congeneric species/genera scoring similarly) -- confidently naming one
        specific sibling is less defensible than reporting the shared ancestor
        both/all of them agree on.

        *read_len*, when length_pullup_alpha > 0, continuously tightens each
        rank's threshold for shorter reads (see _length_pullup_factor) -- a
        no-op at the default alpha=0.0.

        *node_support*, when supplied and unranked_threshold_lookdown_enabled is
        on, lets an unranked current position (assigned there originally by
        _walk_tree, or reached by a previous iteration of this same loop) resolve
        a real entropy ceiling via the Cluster 4 look-down instead of unconditionally
        stopping the walk -- see _entropy_threshold_for_rank's own docstring.

        Post-review refinement (2026-10-05): the look-down rescue is only honoured
        for the first *unranked_threshold_lookdown_max_pullup_rescues* (default 2)
        unranked ranks visited by this one walk. Once that budget is used up, a
        still-unranked rank is treated exactly as it was before Cluster 4 existed
        (nothing to check, stop here) rather than resolving yet another substitute
        ceiling -- this is what prevents a long run of unranked ancestors (plant
        lineages, which can have 6+ in a row with no ranked stop before class)
        from cascading the walk all the way to class.

        CORRECTED 2026-10-05 (post independent Opus+Fable adversarial review, both
        landed CONFIRMED WITH CAVEATS -- see the engagement's memory/CHANGELOG for
        full detail): two claims in the original version of this paragraph were
        wrong. (1) *unranked_rescues_used* is CUMULATIVE per walk, not a true
        consecutive-run counter -- it never resets when the walk passes a ranked
        node. (2) The real mammal chain is NOT "essentially unaffected" by the
        default cap of 2: in the production taxdump, Boreoeutheria -> Eutheria ->
        Theria -> Mammalia is 3 consecutive unranked steps, one more than the
        default budget, so the cap truncates this real chain at Theria. Read-level
        re-derivation found 96.7% of Yukon's reads whose call changed under this
        refinement are exactly this mammal truncation -- the dominant real-data
        effect of this refinement on Yukon is on mammals, not plants, contrary to
        the framing this docstring originally gave. Scope is also rank-agnostic,
        not mammal/plant-specific -- confirmed via a real Ontario bacterial read
        where the cap cut off a pullup entered from family rank. None of the
        validated TP_exact/FP/TAS numbers changed; only this mechanism narrative
        was wrong, and is corrected here rather than silently rewritten.
        """
        original = assigned
        seen: Set[str] = set()
        unranked_rescues_used = 0
        max_rescues = self._unranked_lookdown_max_pullup_rescues
        lca_cap_lineage = (
            frozenset(self.taxonomy.ancestors(candidate_lca, include_self=True))
            if self._pullup_cap_at_lca and candidate_lca else None
        )
        ladder_capped = (
            self._rank_entropy_ceiling_ladder
            and self._ladder_ceiling_cap_at_order
            and rank not in ("species", "genus", "family", "order")
            and not _is_unranked_rank(rank)
        )
        while True:
            allow_rescue = unranked_rescues_used < max_rescues
            thresh = self._entropy_threshold_for_rank(
                rank, read_len, taxid=assigned, node_support=node_support,
                allow_unranked_lookdown=allow_rescue,
            )
            if thresh is None or ent <= thresh:
                break
            if _is_unranked_rank(rank) and allow_rescue:
                # thresh was only non-None here because the rescue fired (an
                # unranked rank has no direct entropy_map entry) -- count it
                # against the budget for the next iteration.
                unranked_rescues_used += 1
            if assigned in seen:
                break  # defensive: never loop on a taxonomy cycle
            seen.add(assigned)
            if lca_cap_lineage is not None and assigned in lca_cap_lineage:
                # entropy_pullup_cap_at_lca: never climb above the candidates' own
                # LCA -- once there, every candidate is already covered.
                break
            parent = self.taxonomy.parent(assigned)
            if not parent or parent == assigned:
                break
            if ladder_capped:
                # A walk that only started because the ladder gave an unconfigured
                # rank a ceiling stops at order: carrying it further up through
                # unranked clades piles former tribe/subfamily calls onto broad
                # nodes, which then become the landing spot for every read the
                # authenticity gate later lifts.
                _plvl = self._full_rank_level.get(self.taxonomy.rank(parent))
                if _plvl is None or _plvl > self._full_rank_level["order"]:
                    break
            assigned = parent
            rank = self.taxonomy.rank(assigned)
        return assigned, rank, assigned != original

    # Ranks at or above family are considered "discordant" for chimera detection.
    # Spelled out by name (not a _RANK_LEVEL threshold) because _RANK_LEVEL omits
    # intermediate ranks such as subphylum/infraorder/superfamily, and a threshold
    # walk through those would also wrongly lift a tribe/subfamily LCA to family.
    _DISCORDANT_RANKS: Set[str] = {
        "family", "superfamily", "parvorder", "infraorder", "suborder", "order",
        "superorder", "subcohort", "cohort", "infraclass", "subclass", "class",
        "superclass", "subphylum", "phylum", "superphylum", "subkingdom",
        "kingdom", "superkingdom", "domain", "subrealm", "realm",
        "cellular root", "acellular root", "root",
    }

    def _discordant_lca_rank(self, lca: str) -> Optional[str]:
        """Return the rank label that makes *lca* discordant, or None.

        Unranked LCAs ("no rank"/"clade", e.g. Boreoeutheria for human vs bear)
        are resolved by walking up through unranked ancestors only, to the
        first named rank -- a named sub-family rank (tribe, subfamily) is
        deliberately NOT walked past, so a within-family disagreement is never
        lifted to "family". An LCA with no named ancestor at all (root, or a
        root-level container) is maximally discordant; an LCA that is not in
        the taxonomy (no common lineage could be computed) is not evidence of
        anything and is never flagged.
        """
        lineage = self.taxonomy.ancestors(lca, include_self=True)
        if not lineage:
            return None
        for anc in reversed(lineage):
            anc_rank = self.taxonomy.rank(anc)
            if _is_unranked_rank(anc_rank):
                continue
            return anc_rank if anc_rank in self._DISCORDANT_RANKS else None
        return self.taxonomy.rank(lca)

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
                lca_rank = self._discordant_lca_rank(lca)
                if lca_rank is None:
                    continue  # same genus/species level disagreement, not a chimera
                name_a = self.taxonomy.name(ha.taxid)
                name_b = self.taxonomy.name(hb.taxid)
                return f"chimeric_segments:{a0}-{a1}({name_a})/{b0}-{b1}({name_b})@{lca_rank}"
        return None

    def _hit_details(
        self, hits: List[Hit], scores: List[float], max_hits: int, read_sequence: str = "",
    ) -> str:
        total = sum(scores) or 1.0
        rows = []
        for i, h in enumerate(hits[:max_hits]):
            interval = h.subject_interval
            # Per-hit damage if qseq/sseq available. Prefers the RECOVERED (soft-clip
            # extended) columns when a FlankRecoverer is wired up and recovery actually
            # applied for this hit -- see fillet.damage_recovery. qseq/sseq below remain
            # the original ALIGNED-ONLY strings unchanged (never used for scoring, but
            # some downstream consumers read them directly, so they must stay stable);
            # the recovered pair is stored separately as qseq_ext/sseq_ext, ONLY when
            # recovery actually extended something, so old .fillet files and any reader
            # that doesn't know about the new keys degrade to exactly today's behavior.
            ct, ga, dmg = (0.0, 0.0, 0.0)
            qseq_ext: Optional[str] = None
            sseq_ext: Optional[str] = None
            if h.qseq and h.sseq:
                q, s = h.qseq, h.sseq
                if self._flank_recoverer is not None and read_sequence:
                    recovered = self._flank_recoverer.recover(h, read_sequence)
                    if recovered.changed:
                        q, s = recovered.qseq_ext, recovered.sseq_ext
                        qseq_ext, sseq_ext = q, s
                ct, ga, dmg = compute_read_damage(q, s, strand=h.sstrand or "plus")
            row = {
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
                "query_strand": h.query_strand or "",
                "qseq": h.qseq or "",
                "sseq": h.sseq or "",
                "btop": h.btop or "",
                "subject_interval": list(interval) if interval else None,
                "hit_weight": scores[i],
                "hit_posterior": scores[i] / total,
                "damage_ct_5p": round(ct, 4),
                "damage_ga_3p": round(ga, 4),
                "damage_score": round(dmg, 4),
            }
            if qseq_ext is not None:
                row["qseq_ext"] = qseq_ext
                row["sseq_ext"] = sseq_ext
            rows.append(row)
        return json.dumps(rows, ensure_ascii=False, separators=(",", ":"))

    def _prior_free_cross_clade_tie(self, hits: List[Hit], sample_id: str) -> List[str]:
        """The tied taxids if *hits*, scored exactly as classify_read scores them but
        WITHOUT the EM lineage prior, have a cross-clade plurality tie (see
        _score_hits); empty list otherwise."""
        is_ancient = (
            self._damage_mode == "ancient"
            or (self._damage_mode == "auto" and sample_id in self._ancient_samples)
        )
        candidates = self._candidate_hits(hits, is_ancient=is_ancient)
        if not candidates:
            return []
        candidates.sort(key=lambda h: h.bitscore, reverse=True)
        tie: List[str] = []
        self._score_hits(candidates, sample_id=sample_id, is_ancient=is_ancient, tie_out=tie)
        return tie

    def classify_read(
        self,
        read_id: str,
        hits: List[Hit],
        sample_id: str = "sample",
        sequence: str = "",
        em_support: Optional[Dict[Tuple[str, str], float]] = None,
        em_refined: bool = False,
        locus_diversity: Optional[Dict[Tuple[str, str], Dict[str, int]]] = None,
        force_tie_floor: bool = False,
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
        cross_clade_tie: List[str] = []
        scores, anc_map = self._score_hits(candidates, em_support=em_support, sample_id=sample_id, is_ancient=is_ancient, tie_out=cross_clade_tie)
        node_support, total = self._node_support(candidates, scores, anc_map=anc_map)
        diversity_boosts = self._compute_diversity_boosts(anc_map)
        # A cross-clade plurality tie has no evidence for either side, so the read gets a
        # plain LCA call: it may not resolve below the LCA of ALL its candidate taxa
        # (only reported when tie-symmetric is on). Flooring at the tied taxids' own LCA
        # is not enough: when every tied taxon sits on one side (e.g. several eudicots
        # tied above a true magnoliid's slightly weaker hits), un-suppressing them lets
        # that side win, and their LCA is itself off the true lineage.
        # *force_tie_floor* carries a tie found on the read's prior-free evidence into
        # EM re-classification, where the EM lineage prior would otherwise break it in
        # favour of whichever side already has more sample support.
        tie_floor = (
            self.taxonomy.lca(list(anc_map)) if (cross_clade_tie or force_tie_floor) else None
        )
        if tie_floor is not None:
            assigned, post, sec, sec_post, reason = self._walk_tree(
                node_support, total, diversity_boosts=diversity_boosts, floor_taxid=tie_floor,
            )
        else:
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
        skip_pullup = False
        if self._pullup_skip_single_genus:
            # entropy_pullup_skip_single_genus: when every candidate shares one genus
            # the spread is within-genus diversity, not cross-clade ambiguity -- the
            # global species-pooled entropy would otherwise park unanimous reads
            # several ranks above their genus.
            _genera = {self.taxonomy.ranked_ancestor(t, ["genus"]) for t in unique_taxids}
            skip_pullup = len(_genera) == 1 and None not in _genera
            if skip_pullup and self._skip_single_genus_named_only and _is_unranked_rank(rank):
                # An unranked clade call is one the read's evidence only partly
                # supports (posterior < 1); keeping it is where the skip's wrong
                # finer calls come from, while named-rank stops are safe to keep.
                skip_pullup = False
        if self._entropy_pullup_enabled and not skip_pullup:
            assigned, rank, pulled_up = self._apply_entropy_pullup(
                assigned, rank, ent, read_len, node_support=node_support,
                candidate_lca=lca if lca != "0" else None,
            )
            if pulled_up:
                post = node_support.get(assigned, 0.0) / total if total else 0.0
                sec, sec_post = self._second_path_info(assigned, node_support, total)
                status += f";entropy_pullup:{original_rank}->{rank}"
        if (
            tie_floor is not None
            and self._cross_clade_tie_broad_unclassified
            and (
                assigned == self.taxonomy.root_taxid
                or _RANK_LEVEL.get(self.taxonomy.rank(assigned), -1) >= _RANK_LEVEL["domain"]
            )
        ):
            # A cross-clade tie resolved only at root / a top-level container / a
            # domain carries no usable taxonomic information: report it through
            # the same lca_too_broad route as the EM coherence lift, so read-fate,
            # the viewer's unclassified branch and summaries count it there.
            status += f";cross_clade_tie:unclassified(lca_too_broad:{self.taxonomy.name(assigned)})"
            assigned = "0"
            rank = "no rank"
        if self._outside_best_hit_floor and assigned not in ("0", ""):
            # Uniqueness weights and summed per-taxon scores can let the weighted
            # winner sit in a lineage that does not contain the read's strongest raw
            # alignment. When the best hit outside the call scores at least as well
            # as the best hit inside it (plus the configured margin), the call is
            # not supported over the outside taxon: raise it to their LCA.
            _in_best = None
            _out_best = None
            _out_scores: Dict[str, float] = {}
            for h in candidates:
                if assigned in anc_map.get(h.taxid, ()):
                    if _in_best is None or h.bitscore > _in_best:
                        _in_best = h.bitscore
                else:
                    if h.bitscore > _out_scores.get(h.taxid, float("-inf")):
                        _out_scores[h.taxid] = h.bitscore
                    if _out_best is None or h.bitscore > _out_best:
                        _out_best = h.bitscore
            _floor_margin = (
                self._outside_best_hit_floor_margin_above_genus
                if self._call_is_above_genus(assigned)
                else self._outside_best_hit_floor_margin
            )
            if (
                _out_best is not None
                and (_in_best is None or _out_best + 1e-9 >= _in_best + _floor_margin)
            ):
                # Every outside taxon tied for the best outside score takes part, so the
                # result does not depend on hit order.
                _tied_out = sorted(t for t, sc in _out_scores.items() if sc >= _out_best - 1e-9)
                _floor_node = self.taxonomy.lca([assigned] + _tied_out) or self.taxonomy.root_taxid
                if _floor_node != assigned:
                    assigned = _floor_node
                    rank = self.taxonomy.rank(assigned)
                    post = node_support.get(assigned, 0.0) / total if total else 0.0
                    sec, sec_post = self._second_path_info(assigned, node_support, total)
                    if (
                        assigned == self.taxonomy.root_taxid
                        or _RANK_LEVEL.get(rank, -1) >= _RANK_LEVEL["domain"]
                    ):
                        status += f";outside_best_hit_floor:unclassified(lca_too_broad:{self.taxonomy.name(assigned)})"
                        assigned = "0"
                        rank = "no rank"
                    else:
                        status += f";outside_best_hit_floor:{self.taxonomy.name(assigned)}"
        # Containment guard / short-read ceiling (both default off). Raise-only relabels applied
        # after the final call and the outside-best-hit lift; posterior / entropy / evidence
        # and every composite gate input stay as they were. classify_read is the single place
        # the hit set is available, so both classify_groups_with_em return paths are covered
        # (first-pass streaming and EM re-classification both go through here; the later
        # coherence / placeholder lifts and the rank cap only move a call UP or to unclassified,
        # which cannot break containment).
        if self._containment_guard != "off" and assigned not in ("0", ""):
            _g_node = self._containment_guard_target(assigned, candidates, anc_map)
            if _g_node is not None and _g_node != assigned:
                _g_old = self.taxonomy.name(assigned)
                assigned = _g_node
                rank = self.taxonomy.rank(assigned)
                post = node_support.get(assigned, 0.0) / total if total else 0.0
                sec, sec_post = self._second_path_info(assigned, node_support, total)
                if (
                    assigned == self.taxonomy.root_taxid
                    or _RANK_LEVEL.get(rank, -1) >= _RANK_LEVEL["domain"]
                ):
                    status += f";containment_guard:unclassified(lca_too_broad:{self.taxonomy.name(assigned)})"
                    assigned = "0"
                    rank = "no rank"
                else:
                    status += f";containment_guard:{_g_old}->{self.taxonomy.name(assigned)}"
        if (
            self._short_read_ceiling_bp > 0
            and read_len < self._short_read_ceiling_bp
            and assigned not in ("0", "")
        ):
            _s_node = self._short_read_ceiling_target(assigned)
            if _s_node is not None and _s_node != assigned:
                _s_old = self.taxonomy.name(assigned)
                assigned = _s_node
                rank = self.taxonomy.rank(assigned)
                post = node_support.get(assigned, 0.0) / total if total else 0.0
                sec, sec_post = self._second_path_info(assigned, node_support, total)
                if (
                    assigned == self.taxonomy.root_taxid
                    or _RANK_LEVEL.get(rank, -1) >= _RANK_LEVEL["domain"]
                ):
                    status += f";short_read_ceiling:unclassified(lca_too_broad:{self.taxonomy.name(assigned)})"
                    assigned = "0"
                    rank = "no rank"
                else:
                    status += f";short_read_ceiling:{_s_old}->{self.taxonomy.name(assigned)}"
        chimera_tag = self._detect_chimeric_segments(candidates)
        if chimera_tag:
            status += f";{chimera_tag}"
        if em_refined:
            status += ";em_refined"
        # Compute aDNA damage from best-scoring hit that has qseq/sseq
        damage_n_term = self._damage_n_term
        ct_5p, ga_3p, dmg, dmg_computable, dmg_evidence = _best_hit_damage(
            candidates, n_term=damage_n_term,
            recoverer=self._flank_recoverer, read_sequence=sequence,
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
            assigned_name="unclassified" if assigned == "0" else self.taxonomy.name(assigned),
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
            alignment_evidence_json=self._hit_details(candidates, scores, max_detail_hits, read_sequence=sequence),
            damage_ct_5p=ct_5p,
            damage_ga_3p=ga_3p,
            damage_score=dmg,
            damage_computable=dmg_computable,
            damage_ct_denom=dmg_evidence.ct_denom,
            damage_ga_denom=dmg_evidence.ga_denom,
            damage_ct_count=dmg_evidence.ct_count,
            damage_ga_count=dmg_evidence.ga_count,
            damage_ct_interior_count=dmg_evidence.interior_ct_count,
            damage_ct_interior_denom=dmg_evidence.interior_ct_denom,
            damage_ga_interior_count=dmg_evidence.interior_ga_count,
            damage_ga_interior_denom=dmg_evidence.interior_ga_denom,
            damage_log_lr=_dmg_llr,
            em_refined=int(em_refined),
            mean_hit_uniqueness=mean_uq,
            is_barcode_dominant=_is_bc,
            locus_type=best.locus_type,
            best_barcode_weight=best.barcode_weight,
        )

    # ------------------------------------------------------------------
    # W77: per-sample antiquity-decision RECORD (output only).  Nothing below ever
    # feeds back into classification: the recorders only read values the decision
    # code already computed, never alter control flow, and swallow their own errors.
    # See fillet.antiquity_record for the record layout.
    # ------------------------------------------------------------------
    def antiquity_decisions(self) -> Dict[str, Dict[str, Any]]:
        """Copy of the per-sample antiquity decisions made so far:
        ``{sample_id: {"mode": "ancient"|"modern", "method": ..., "probe_mean": ..., ...}}``
        (see :mod:`fillet.antiquity_record`).  Descriptive only."""
        return {sid: dict(r) for sid, r in getattr(self, "_antiquity_decisions", {}).items()}

    def _antiq_store(self, sample_id: str, rec: Dict[str, Any]) -> None:
        try:
            if not hasattr(self, "_antiquity_decisions"):
                self._antiquity_decisions: Dict[str, Dict[str, Any]] = {}
            from .antiquity_record import normalize
            self._antiquity_decisions[sample_id] = normalize(rec)
        except Exception:  # pragma: no cover - recording must never affect a run
            pass

    def _antiq_record_forced(self, sample_id: str) -> None:
        """damage_mode explicitly 'ancient'/'modern': the decision is the setting itself."""
        if self._damage_mode in ("ancient", "modern"):
            self._antiq_store(sample_id, {
                "mode": self._damage_mode, "method": f"forced:{self._damage_mode}",
                "damage_mode_setting": self._damage_mode, "threshold": self._ancient_damage_threshold,
            })

    def _antiq_record_udg_full(self, sample_id: str) -> None:
        if self._damage_mode == "auto":
            self._antiq_store(sample_id, {
                "mode": "ancient", "method": "udg:full",
                "damage_mode_setting": self._damage_mode, "threshold": self._ancient_damage_threshold,
            })

    def _antiq_record_probe(
        self, sample_id: str, damage_vals: List[float], n_scanned: int, n_selected: int, ancient: bool,
    ) -> None:
        try:
            from .antiquity_record import mean_or_none
            pm = mean_or_none(damage_vals)
            self._antiq_store(sample_id, {
                "mode": "ancient" if ancient else "modern",
                "method": ("probe" if ancient else
                           ("probe:below-threshold" if damage_vals else "probe:no-computable-reads")),
                "damage_mode_setting": self._damage_mode, "threshold": self._ancient_damage_threshold,
                "probe_mean": pm, "probe_computable_reads": len(damage_vals),
                "probe_scanned_reads": n_scanned, "probe_selected_reads": n_selected,
                "probe_stride": self._antiquity_probe_stride,
            })
        except Exception:  # pragma: no cover
            pass

    def _antiq_record_whole_sample(
        self, sample_id: str, damage_vals: List[float], n_reads: int, flipped: bool,
    ) -> None:
        """The whole-first-pass check (the 'safety net' after the probe, or the only decision when the
        probe is disabled): add its numbers to this sample's record, upgrading it to ancient when it flipped."""
        try:
            from .antiquity_record import mean_or_none
            wm = mean_or_none(damage_vals)
            rec = dict(getattr(self, "_antiquity_decisions", {}).get(sample_id) or {})
            if not rec.get("method", "").startswith("probe"):
                # no probe ran for this sample (probe disabled / legacy path): this IS the decision
                rec = {"damage_mode_setting": self._damage_mode, "threshold": self._ancient_damage_threshold}
                rec["method"] = "first-pass" if flipped else "first-pass:below-threshold"
            elif flipped:
                rec["method"] = "whole-sample"
            rec["mode"] = "ancient" if flipped else "modern"
            rec["whole_sample_mean"] = wm
            rec["whole_sample_computable_reads"] = len(damage_vals)
            rec["whole_sample_reads"] = n_reads
            self._antiq_store(sample_id, rec)
        except Exception:  # pragma: no cover
            pass

    def _run_bounded_antiquity_probe(
        self,
        groups_iter: Iterator[Tuple[str, List[Hit]]],
        pool: Dict[str, List[str]],
        sample_id: str,
    ) -> Tuple[bool, List[Tuple[str, List[Hit]]], List[ReadAssignment]]:
        """Bounded pre-pass antiquity probe (RELIC-LCA holistic-fix, Cluster 3).

        Classifies up to ``self._antiquity_probe_reads`` (K, default 50,000) reads
        pulled from the FRONT of *groups_iter* to decide this sample's antiquity
        under "auto" damage_mode -- WITHOUT ever buffering the whole sample in
        memory. If the probe's mean damage score crosses
        ``self._ancient_damage_threshold``, ``sample_id`` is added to
        ``self._ancient_samples`` and the K probed reads are reclassified a
        SECOND time, now that ``classify_read()``'s own ``is_ancient`` check
        resolves True for this sample. This makes pass 1 damage-aware for every
        read in the sample -- not just reads processed after antiquity was
        incidentally established by a full first pass, which is what the
        pre-Cluster-3 code did (see the legacy fallback in
        :meth:`classify_groups_with_em`, preserved verbatim for
        ``antiquity_probe_reads=0``). Memory cost is bounded by K, not sample
        size, by design (the cross-review's synthesis of both source models'
        proposals, described as "Opus's streaming fix, generalised").

        No-op when ``self._damage_mode != "auto"``, the sample is already known
        ancient (e.g. ``udg_treatment="full"`` pre-population already added it to
        ``self._ancient_samples``), or the probe is disabled
        (``self._antiquity_probe_reads <= 0``) -- returns ``(False, [], [])``
        immediately, consuming NOTHING from *groups_iter*, so a caller's own
        remainder loop then behaves exactly like the legacy pre-Cluster-3
        streaming path in every one of those cases. Note this alone is NOT what
        makes the cluster's stop rule ("every sample the probe never flags
        ancient must be byte-identical") true in the case that matters most --
        this probe's OWN view is a bounded PREFIX, and real gargammel batch data
        is not always randomly ordered (see
        :meth:`classify_groups_with_em`'s whole-sample safety net, which this
        probe's decision alone does not replace). What this method alone
        guarantees is narrower and still real: a sample that is genuinely
        undamaged throughout (so neither this probe's prefix mean NOR any
        later portion of the stream would ever cross
        ``self._ancient_damage_threshold``) is untouched by this method for
        every read, and is_ancient never differs from what pre-Cluster-3 code
        would have computed for it.

        Returns ``(probe_ran, items, assignments)``: ``items[i] == (rid, hits)``
        is the RAW (rid, hits) pair that produced ``assignments[i]`` -- callers
        that also need an EM ambiguous-read buffer from the probed reads (see
        :meth:`classify_groups_with_em`) use ``items`` for that; callers that
        don't (:meth:`classify_groups`) only need ``assignments``. ``probe_ran``
        is True iff the probe actually executed (even if it consumed zero reads
        because *groups_iter* was already exhausted) -- callers use this, not
        ``bool(items)``, to distinguish "probe disabled/not applicable" from
        "probe ran over an empty remainder", which would otherwise look
        identical from ``items`` alone.

        Two independent extensions layered on top of the original design, both
        no-ops at their byte-identical defaults:

        1. **Damage-recovery batching** (``self._flank_recoverer``): when set, every
           scanned read's flanks are prefetched in ONE batched blastdbcmd call before
           any of them are classified, so `classify_read`'s own damage computation
           (via `_best_hit_damage`) sees recovered (soft-clip-extended) columns instead
           of aligned-only ones for every probe read, not just reads reached later in
           the sample. `None` (default) skips this entirely.

        2. **Antiquity-probe representativeness** (``self._antiquity_probe_stride``,
           default 1): a real, separate defect the adversarial review found --
           gargammel's batch output is not randomly ordered, so a strict first-K
           prefix can itself be an unrepresentative (e.g. low-damage) subset of the
           sample even once damage is measured correctly; recovering the censored
           signal (extension 1 above) does not fix a sampling-representativeness
           problem. At stride>1, this method scans a WIDER window
           (``stride * antiquity_probe_reads`` reads, still a bounded, fixed multiple
           of K, never the whole sample) but only uses every Nth scanned read (still
           exactly up to K of them) to DECIDE antiquity -- spreading the decision
           across a wider span of the stream instead of concentrating it in the very
           first K. No read scanned along the way is discarded or lost: every
           non-selected read is still classified in its normal turn (informed by
           whatever antiquity decision the strided subset produced), so total
           classify_read cost for a full sample is unchanged (each read classified
           once, or twice only if the decision flips) -- only the antiquity DECISION's
           own sample changes. At stride=1 (default), ``range(0, len(scanned), 1)``
           selects every scanned read, so this reduces STRUCTURALLY (not just
           empirically) to exactly the original single-pass-then-maybe-reclassify
           loop -- same classify_read calls, same order, same reclassification
           condition.
        """
        probe_needed = (
            self._damage_mode == "auto"
            and sample_id not in self._ancient_samples
            and self._antiquity_probe_reads > 0
        )
        if not probe_needed:
            return False, [], []
        limit = self._antiquity_probe_reads
        stride = self._antiquity_probe_stride
        scan_limit = limit * stride
        scanned: List[Tuple[str, List[Hit], str]] = []
        for rid, hits in groups_iter:
            seq = _pop_next_sequence(pool, rid)
            scanned.append((rid, hits, seq))
            if len(scanned) >= scan_limit:
                break

        if self._flank_recoverer is not None:
            self._flank_recoverer.prefetch_batch(scanned)

        # The strided subset used to DECIDE antiquity -- see extension 2 above.
        # At stride=1 this is every scanned index, in order.
        selected_idx = list(range(0, len(scanned), stride))[:limit]
        selected_set = set(selected_idx)
        decision_assignments: List[ReadAssignment] = [
            self.classify_read(scanned[idx][0], scanned[idx][1], sample_id=sample_id, sequence=scanned[idx][2])
            for idx in selected_idx
        ]
        damage_vals = [
            a.damage_score for a in decision_assignments
            if a.assigned_taxid != "0" and a.damage_computable
        ]
        _probe_flips = bool(
            damage_vals and (sum(damage_vals) / len(damage_vals)) > self._ancient_damage_threshold
        )
        self._antiq_record_probe(sample_id, damage_vals, len(scanned), len(selected_idx), _probe_flips)  # W77: record only
        if damage_vals and (sum(damage_vals) / len(damage_vals)) > self._ancient_damage_threshold:
            self._ancient_samples.add(sample_id)
            # Re-classify exactly the probed (strided-selected) reads -- classify_read()'s
            # own is_ancient check now resolves True for this sample, so this second
            # pass is damage-aware (candidate widening, damage-corrected pident,
            # and the _absolute_quality_factor fix above) for every one of these
            # reads, not just reads seen from here on.
            decision_assignments = [
                self.classify_read(scanned[idx][0], scanned[idx][1], sample_id=sample_id, sequence=scanned[idx][2])
                for idx in selected_idx
            ]

        # Assemble the full, order-preserving assignments list for EVERY scanned read:
        # the strided-selected reads already have their (possibly reclassified)
        # assignment above; every other scanned read is classified now, once, with
        # whatever antiquity decision was just made -- never discarded, never double-
        # counted. At stride=1, selected_set covers every index, so this loop is a
        # no-op and `assignments` is exactly `decision_assignments` in order.
        assignments: List[Optional[ReadAssignment]] = [None] * len(scanned)
        for i, idx in enumerate(selected_idx):
            assignments[idx] = decision_assignments[i]
        for idx, (rid, hits, seq) in enumerate(scanned):
            if idx in selected_set:
                continue
            assignments[idx] = self.classify_read(rid, hits, sample_id=sample_id, sequence=seq)

        items = [(rid, hits) for rid, hits, _seq in scanned]
        return True, items, [a for a in assignments if a is not None]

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

        Runs the SAME bounded pre-pass antiquity probe as
        :meth:`classify_groups_with_em` (Cluster 3) over the front of `groups`
        before streaming the remainder -- this is literally what
        ``em_iterations=0`` (pure streaming) delegates to, so without this,
        "no EM" would ALSO mean "no pass-1 damage-aware scoring at all" under
        "auto" damage_mode. A no-op (see _run_bounded_antiquity_probe) when
        damage_mode != "auto", the sample is already known ancient, or the
        probe is disabled.
        """
        pool = _normalize_sequence_pool(sequences)
        groups_iter = iter(groups)
        self._antiq_record_forced(sample_id)  # W77: record only (damage_mode ancient/modern)
        _probe_ran, _probe_items, probe_assignments = self._run_bounded_antiquity_probe(
            groups_iter, pool, sample_id,
        )
        assignments = list(probe_assignments)
        if self._flank_recoverer is not None:
            # Batch the remainder through the SAME flank-recovery prefetch used by the
            # probe above -- one blastdbcmd call per batch, not per read. This branch
            # is intentionally NEVER taken when no FlankRecoverer is configured (the
            # default): the `else` below is byte-for-byte the original generator
            # expression, so disabling recovery is a structural no-op, not just an
            # empirically-hoped-for one.
            for batch in _iter_read_batches(groups_iter, pool, self._flank_recoverer.batch_size):
                self._flank_recoverer.prefetch_batch(batch)
                assignments.extend(
                    self.classify_read(read_id, hits, sample_id=sample_id, sequence=seq)
                    for read_id, hits, seq in batch
                )
        else:
            assignments.extend(
                self.classify_read(read_id, hits, sample_id=sample_id, sequence=_pop_next_sequence(pool, read_id))
                for read_id, hits in groups_iter
            )
        if emit_unaligned:
            assignments.extend(
                self.classify_read(rid, [], sample_id=sample_id, sequence=seq)
                for rid, remaining in pool.items() for seq in remaining
            )
            pool.clear()
            if sequences is not None:
                sequences.clear()  # preserve the documented "consumed" contract on the CALLER's own dict
        # Whole-sample antiquity flag, cheap (just a mean over already-computed
        # damage_score values, no re-buffering/re-classification) -- see the identical
        # safety net in classify_groups_with_em for the real-data regression this
        # closes (gargammel's non-randomly-ordered batch output can leave the bounded
        # probe's own prefix unrepresentative of the whole sample's damage rate).
        # Unlike classify_groups_with_em, this path has no second (EM) pass to benefit
        # from a late-discovered flag within THIS call -- it only keeps
        # self._ancient_samples state consistent for any later call reusing this
        # classifier instance/sample_id. The bounded probe above remains the only
        # mechanism that can make THIS call's own output pass-1 damage-aware.
        if self._damage_mode == "auto" and sample_id not in self._ancient_samples:
            damage_vals = [a.damage_score for a in assignments if a.assigned_taxid != "0" and a.damage_computable]
            self._antiq_record_whole_sample(
                sample_id, damage_vals, len(assignments),
                bool(damage_vals and (sum(damage_vals) / len(damage_vals)) > self._ancient_damage_threshold),
            )  # W77: record only
            if damage_vals and (sum(damage_vals) / len(damage_vals)) > self._ancient_damage_threshold:
                self._ancient_samples.add(sample_id)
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
        1. First-pass classification (streaming — one read at a time). Under "auto"
           damage_mode, this pass begins with the bounded antiquity probe (Cluster 3,
           see :meth:`_run_bounded_antiquity_probe`) -- so is_ancient is already
           resolved for this sample before most of pass 1 even runs, not decided only
           after it finishes.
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
        self._antiq_record_forced(sample_id)  # W77: record only (damage_mode ancient/modern)
        if udg_treatment == "full":
            self._ancient_samples.add(sample_id)
            self._antiq_record_udg_full(sample_id)  # W77: record only

        if em_iterations <= 0:
            # Pure streaming — no EM, lowest possible memory footprint.
            assignments = self.classify_groups(
                groups, sample_id=sample_id, sequences=sequences, emit_unaligned=emit_unaligned,
            )
            return self._apply_rank_cap(self._lift_placeholder_calls(assignments))

        # Streaming first pass: classify every read, retain hits only for reads
        # that might benefit from EM re-classification (ambiguous / conflicted).
        assignments: List[ReadAssignment] = []
        # Keyed by the read's index in `assignments` (its first-pass stream
        # ordinal), NOT by read_id: physical reads sharing one read_id (routine
        # for ART/gargammel-simulated data) must each be re-classified with their
        # OWN hits. Every later step rebuilds `assignments` 1:1 in the same order,
        # so the index stays valid for the whole function.
        ambiguous_hits: Dict[int, List[Hit]] = {}
        groups_iter = iter(groups)

        # Bounded pre-pass antiquity probe (Cluster 3): decide antiquity from (at
        # most) the first antiquity_probe_reads reads instead of only after this
        # ENTIRE first pass has already scored every read non-damage-aware -- see
        # _run_bounded_antiquity_probe's own docstring for the full rationale. Its
        # returned probe_ran flag is intentionally NOT used to gate the whole-sample
        # safety net further below (see that block's own comment for the real-data
        # regression that requires the safety net to run unconditionally) -- kept
        # here only because _run_bounded_antiquity_probe's contract returns it.
        _probe_ran, probe_items, probe_assignments = self._run_bounded_antiquity_probe(
            groups_iter, pool, sample_id,
        )
        for (rid, hits), a in zip(probe_items, probe_assignments):
            assignments.append(a)
            if (
                a.assigned_taxid != "0"
                and (a.posterior < em_reclass_threshold or "conflicted" in a.status)
            ):
                ambiguous_hits[len(assignments) - 1] = hits

        # Streaming remainder: if the probe above flipped this sample ancient,
        # is_ancient already resolves True for every read from here on
        # (classify_read() consults self._ancient_samples directly) -- this is
        # what makes pass 1 damage-aware for the WHOLE sample, not just reads
        # processed after a full first pass had already finished scoring
        # everything non-ancient (the bug this closes).
        #
        # When a FlankRecoverer is configured, the remainder is drained in
        # bounded-size batches so its blastdbcmd lookups stay batched (one call per
        # batch, not per read) -- see _iter_read_batches. The `else` branch below is
        # byte-for-byte the original per-read loop, so leaving self._flank_recoverer
        # unset (the default) makes this a structural, not just empirical, no-op.
        if self._flank_recoverer is not None:
            for batch in _iter_read_batches(groups_iter, pool, self._flank_recoverer.batch_size):
                self._flank_recoverer.prefetch_batch(batch)
                for rid, hits, seq in batch:
                    a = self.classify_read(rid, hits, sample_id=sample_id, sequence=seq)
                    assignments.append(a)
                    if (
                        a.assigned_taxid != "0"
                        and (a.posterior < em_reclass_threshold or "conflicted" in a.status)
                    ):
                        ambiguous_hits[len(assignments) - 1] = hits
                    # hits for high-confidence reads are discarded immediately
        else:
            for rid, hits in groups_iter:
                seq = _pop_next_sequence(pool, rid)
                a = self.classify_read(rid, hits, sample_id=sample_id, sequence=seq)
                assignments.append(a)
                if (
                    a.assigned_taxid != "0"
                    and (a.posterior < em_reclass_threshold or "conflicted" in a.status)
                ):
                    ambiguous_hits[len(assignments) - 1] = hits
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

        # Whole-sample antiquity safety net for "auto" mode -- ALWAYS runs when the
        # sample isn't already known ancient (regardless of whether the bounded probe
        # above ran and regardless of what it decided). This is deliberately NOT
        # gated on "probe didn't run" -- real-data validation against a real gargammel
        # Yukon scenario (garg_up_damage) surfaced a genuine gap in an earlier version
        # of this fix that WAS gated that way: gargammel's batch output is not
        # randomly ordered -- reads from a low-damage source can dominate the FIRST
        # antiquity_probe_reads (50,000) entries while damage is concentrated later in
        # the stream, so the bounded probe's own mean can sit below the WHOLE sample's
        # mean (stored garg_up_damage output: first 50k reads 0.0255 vs whole run
        # 0.0366 -- both below the 0.05 default threshold with aligned-only (local-alignment) damage, so
        # on that data the outcome happens not to differ; an earlier "33.2% whole-
        # sample mean" figure is not reproducible from the stored output).
        # Pre-Cluster-3 code never had this failure mode, because it
        # always computed the mean over the ENTIRE first pass, never a prefix. Without
        # this safety net, the probe's own narrower view could make a sample LESS
        # damage-aware than pre-Cluster-3 code, not just "not more" -- a real
        # regression, not a no-op. Computes mean damage score across the WHOLE first
        # pass (probe reads + remainder, both already in `assignments`) exactly as the
        # pre-Cluster-3 code did. Reads already classified/reclassified above are NOT
        # retroactively rescored here (that would require buffering hits for the whole
        # sample, defeating the bounded-memory design) -- this only sets
        # self._ancient_samples so the EM loop just below (which reclassifies ambiguous
        # reads exactly like pre-Cluster-3 code did) sees the correct antiquity state,
        # guaranteeing this path is never worse than pre-Cluster-3 behaviour even when
        # the probe's own early read window happens to be unrepresentative.
        if self._damage_mode == "auto" and sample_id not in self._ancient_samples:
            damage_vals = [a.damage_score for a in assignments if a.assigned_taxid != "0" and a.damage_computable]
            self._antiq_record_whole_sample(
                sample_id, damage_vals, len(assignments),
                bool(damage_vals and (sum(damage_vals) / len(damage_vals)) > self._ancient_damage_threshold),
            )  # W77: record only
            if damage_vals and (sum(damage_vals) / len(damage_vals)) > self._ancient_damage_threshold:
                self._ancient_samples.add(sample_id)

        if self._flank_recoverer is not None and ambiguous_hits:
            # Re-prime the recoverer's cache for exactly the (bounded) set of
            # ambiguous reads the EM loop below is about to re-classify -- the
            # streaming-pass prefetches above are batch-local (each batch's cache is
            # replaced by the next, to keep memory bounded across a whole sample), so
            # without this, an ambiguous read from any batch but the LAST would be a
            # cache miss here and silently fall back to aligned-only for its EM-
            # refined damage recomputation. `ambiguous_hits` is already the same
            # bounded working set EM re-classification itself uses, so this adds no
            # new unbounded-memory risk.
            self._flank_recoverer.prefetch_batch([
                (a.read_id, ambiguous_hits[i], a.read_sequence)
                for i, a in enumerate(assignments) if i in ambiguous_hits
            ])

        # Buffered reads whose OWN (EM-prior-free) evidence is a cross-clade plurality
        # tie keep the tie's LCA floor through every EM re-classification: the lineage
        # prior multiplies the tied taxa by unequal sample support, which would break
        # the tie and hand the read to the sample-dense side (density voting).
        # Computed once, before EM mutates any per-hit weights.
        tie_floored: Set[int] = set()
        if em_iterations > 0 and self._cross_clade_tie_symmetric:
            tie_floored = {
                i for i, hits in ambiguous_hits.items()
                if self._prior_free_cross_clade_tie(hits, sample_id)
            }

        for _iter in range(em_iterations):
            em_support = self._build_em_support(assignments, sample_id)

            # Build per-taxon locus-type diversity from all first-pass assignments (only
            # when a barcode index is loaded) — mirrors em_support above, but tracks which
            # locus types ("rbcL", "genomic", ...) have contributed reads to each taxon (and
            # how many reads each type contributed, so _apply_barcode_weights can apply
            # barcode_multi_locus_min_reads_per_type), so _apply_barcode_weights can fully
            # relax the downweight for taxa with genuine multi-locus corroboration.
            locus_diversity: Optional[Dict[Tuple[str, str], Dict[str, int]]] = None
            if self._barcode_index is not None:
                locus_diversity = {}
                for a in assignments:
                    if a.assigned_taxid == "0":
                        continue
                    loc = a.locus_type or "genomic"
                    dkey: Tuple[str, str] = (sample_id, a.assigned_taxid)
                    _counts = locus_diversity.setdefault(dkey, {})
                    _counts[loc] = _counts.get(loc, 0) + 1
                    for anc in self.taxonomy.ancestors(a.assigned_taxid, include_self=False):
                        _anc_counts = locus_diversity.setdefault((sample_id, anc), {})
                        _anc_counts[loc] = _anc_counts.get(loc, 0) + 1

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
                for i, a in enumerate(assignments):
                    hits = ambiguous_hits.get(i)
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
                self._taxon_damage_rates = None

            # Shrink the ambiguous buffer for subsequent iterations.
            if _iter < em_iterations - 1:
                ambiguous_hits = {
                    i: ambiguous_hits[i]
                    for i, a in enumerate(assignments)
                    if i in ambiguous_hits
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
                # Tie-break explicitly on (support, taxid) -- see ref_taxid's identical
                # fix above. Unlike ref_taxid (per-read), a tie here previously chose
                # an arbitrary dict-insertion-order "dominant" taxon for the WHOLE
                # sample's coherence-lift pass, which can change which reads across the
                # entire sample get lifted to a different LCA.
                dom_lift_txid = max(direct_support_map_lift, key=lambda t: (direct_support_map_lift[t], t))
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
                    # Walk up from lca_lift to a named Linnean rank if needed. When the
                    # lineage has none (an LCA at root or a root-level container), the
                    # LCA keeps its own node and rank label and counts as level 99, so
                    # the max-level guard below demotes it instead of lifting the read
                    # to root under a rank label belonging to a different node.
                    ranked_lift, lca_level_val = self._nearest_ranked_ancestor(lca_lift)
                    if ranked_lift is not None:
                        lca_lift = ranked_lift
                    lca_lift_rank = self.taxonomy.rank(lca_lift)
                    # If the LCA is the same as the assigned taxon (assignment IS a shared
                    # broad ancestor), keep as-is to avoid lifting already-broad calls.
                    if lca_lift == a.assigned_taxid:
                        corrected.append(a)
                        continue
                    # If LCA is at or above the max-level threshold, set unclassified
                    # rather than polluting the report with very broad ancestor calls.
                    max_lca = self._em_coherence_max_lca_level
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

        return self._apply_rank_cap(self._lift_placeholder_calls(assignments))

    def _lift_placeholder_calls(self, assignments: List[ReadAssignment]) -> List[ReadAssignment]:
        """Lift calls on NCBI placeholder nodes ('X sp. ...', children of 'unclassified X') to the
        nearest non-placeholder ancestor. Pure relabel at the end of classification (after
        EM / UniqWeight / coherence lifts, before the rank cap and summaries); posterior,
        entropy and evidence are untouched. A call with no non-placeholder ancestor is kept.
        Modes: off (default, no-op); all (every placeholder call); unplaced (only when the
        lift target is above genus, i.e. the placeholder has no genus placement -- leaves
        'Genus sp. strain' calls alone)."""
        mode = self._placeholder_lift
        if mode == "off":
            return assignments
        tax = self.taxonomy
        out: List[ReadAssignment] = []
        for a in assignments:
            if a.assigned_taxid == "0" or not tax.is_placeholder(a.assigned_taxid):
                out.append(a)
                continue
            tgt = tax.nearest_non_placeholder_ancestor(a.assigned_taxid)
            if tgt is None:
                out.append(a)
                continue
            if mode == "unplaced":
                _, lvl = self._nearest_ranked_ancestor(tgt)
                if lvl <= _RANK_LEVEL["genus"]:
                    out.append(a)
                    continue
            out.append(dc_replace(
                a, assigned_taxid=tgt, assigned_name=tax.name(tgt), assigned_rank=tax.rank(tgt),
                status=a.status + f";placeholder_lift:{a.assigned_name}->{tax.name(tgt)}"))
        return out

    def _nearest_ranked_ancestor(self, taxid: str) -> Tuple[Optional[str], int]:
        """Return (node, level) for the nearest node at or above *taxid* whose
        rank has a _RANK_LEVEL entry, walking leaf->root over the full lineage.

        A lineage with no levelled rank anywhere up to the root (root itself,
        or root-direct containers such as "unclassified sequences"/"other
        sequences" -- and, on older taxdumps, "cellular organisms") resolves to
        (None, 99): such a node is broader than any rank cap or LCA-level
        threshold, so callers treat it as too broad rather than as unranked.
        """
        for anc in reversed(self.taxonomy.ancestors(taxid, include_self=True)):
            lvl = _RANK_LEVEL.get(self.taxonomy.rank(anc), -1)
            if lvl >= 0:
                return anc, lvl
        return None, 99

    def _apply_rank_cap(self, assignments: List[ReadAssignment]) -> List[ReadAssignment]:
        """Demote assignments above max_assignment_rank_level to unclassified.

        Clade / no-rank nodes are resolved by walking up to the nearest named
        Linnean ancestor before comparing against the cap level; a node with no
        such ancestor (root-level containers) is always demoted.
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
            _, level = self._nearest_ranked_ancestor(a.assigned_taxid)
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
      damage term instead reads ``terminus_ct_5p``/``terminus_ga_3p`` -- the pooled
      (Σmismatch/Σreference-C-or-G-observations) terminal rate, still concentrated
      at the terminal-most base like ``mean_damage_score``'s 5-position window, but
      not diluted by counting zero-reference-C/G reads as a 0.0 rate the way a mean
      of per-read ratios would be.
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

    # Damage — aDNA authenticity marker. udg_treatment=="partial": prefer the
    # pooled, non-diluted-by-averaging-with-zero-observation-reads terminus
    # fields over mean_damage_score -- see docstring. Deliberately uses the
    # pooled rate (terminus_ct_5p/ga_3p), NOT the breadth-gated attributed peak
    # (max_terminus_ct_5p/ga_3p) -- this is the one place damage feeds a real
    # classification-affecting filter (min_composite_authenticity below), so it
    # should use the more conservative, already-consistent-in-N estimator, not
    # a peak (even a corrected one).
    if udg_treatment == "partial":
        dmg_ok = clamp((row.terminus_ct_5p + row.terminus_ga_3p) / 2.0)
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
    # The damage term's 0.15 budget is mostly unrealised: dmg_ok is the raw
    # mean_damage_score (~0.03-0.05 on real LAST data), so the term adds a near-
    # constant +0.004 to +0.007 (~2-3% of its budget) and works as an offset, not a
    # discriminant (species-level AUROC ~0.60 among candidates reaching the gate).
    # Left raw on purpose: rescaling it to use its full weight was measured to admit
    # 59-242 extra species FPs over 4 validation regions for +13-27 TPs.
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
    # for a uniform baseline); breadth + reads are the top discriminants (damage
    # contributes only the near-constant offset described above), while posterior
    # and SES are inversely correlated (FPs often have high posterior/low SES from
    # single-locus stacking).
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


def _composite_authenticity_v2(
    row: "TaxonSummary",
    damage_weight: float = 1.0,
    udg_treatment: str = "none",
    udg_full_damage_weight: Optional[float] = None,
    udg_partial_damage_weight: Optional[float] = None,
    damage_anchor: float = COMPOSITE_V2_DAMAGE_ANCHOR_DEFAULT,
) -> Tuple[float, bool]:
    """Scale-free recomputation of composite_authenticity (Cluster 2c) --
    reporting-only (``TaxonSummary.composite_authenticity_v2`` /
    ``composite_partial``; see ``pipeline_params["composite_version"]``, which
    every consumer must branch on explicitly rather than on whether this field
    happens to be populated). Differs from ``_composite_authenticity`` (v1) in
    three ways:

    1. The three reference-length-scaled anti-stacking terms (``ses_ok``,
       ``per_ref_ses_ok``, ``windows_ok``) and the zero-padded ``gini_ok`` are
       replaced by their scale-free counterparts computed in
       ``_interval_stats`` (``depth_ratio`` — a single term subsuming both
       ``ses_ok``/``per_ref_ses_ok``; ``windows_ratio``; ``gini_occupied``).
       When no reference accession had a known length
       (``coverage_terms_available`` is False), these terms plus ``breadth_ok``
       (equally unmeasurable without a slen) are DROPPED from the weighted sum
       and the remaining weights renormalised (``composite_partial=True``),
       instead of defaulting to a perfect 1.0/0.0 score the way v1's
       ``ses_ok``/``per_ref_ses_ok``/``gini_ok`` do when their inputs are all
       zero (a real v1 defect: an unmeasurable row scores those terms as ideal
       rather than "unknown").
    2. Damage uses the same pooled-terminus-rate / 0.10 anchor
       ``authenticity_spokes.metrics_to_values`` already uses for the GUI's
       Damage spoke, for every ``udg_treatment`` value, with the same
       ``mean_damage_score / 0.05`` fallback the spoke uses when no terminus
       data exists at all -- v1 used two different, unanchored scales (plain
       ``mean_damage_score`` for "none"/"full", plain terminus rate for
       "partial"), so the composite and the spoke disagreed about what "fully
       damaged" looks like.
    3. The "freed damage weight shifts to breadth" transfer is removed --
       breadth's weight is a fixed 0.29 regardless of ``damage_weight``/UDG
       down-weighting, so lowering the damage weight for a kingdom (e.g.
       ``composite_damage_weight_fungi=0.3``) no longer mechanically *raises*
       scores for undamaged high-breadth taxa in that kingdom (v1's documented
       bug) -- the weight simply goes unfilled instead of being reassigned.

    v2.1 (Cluster 6 design-pass fixes, both independently found by dual Opus+
    Fable review, neither present in the original v2): point 3 above describes
    the FIX for v1's transfer bug, but as first written it introduced a related
    problem of its own -- "the weight simply goes unfilled" meant the damage
    term's 0.15 weight slot stayed in the implied sum-to-1.0 denominator even
    when ``_dmg_w`` (trust in the damage signal, after UDG/kingdom down-
    weighting) was heavily reduced, silently under-scoring every row in that
    regime rather than properly redistributing. Any row scored with incomplete
    damage trust (missing qseq/sseq, full-UDG treatment, a down-weighted
    kingdom) lost 35-50% more taxa to the filter than v1 did in the same
    scenario on real 4-region data -- a real portability regression, not
    hypothetical. v2.1 generalises the SAME drop-and-renormalise pattern this
    function already uses for ``coverage_terms_available=False`` to the damage
    term too: every term's weight is scaled by how much it should actually be
    trusted (1.0 for always-available terms, ``_dmg_w`` for damage, 0 for the
    four coverage-dependent terms when unavailable), and the final score
    divides by whatever weight actually applied instead of assuming a fixed
    1.0 total. Separately, ``gini_occupied`` has a degenerate case: exactly one
    occupied 50bp bin trivially gives a Gini coefficient of 0 (nothing to be
    unequal against), which the raw ``1.0 - gini_occupied`` formula scores as a
    perfect 1.0 -- indistinguishable from genuinely even coverage across many
    bins, when it is actually the signature of a single-locus PCR-stacking
    artifact (confirmed on real data: a 500-read pure single-locus stack scored
    v1 ~0.16, correctly removed, but un-guarded v2 ~0.41, wrongly kept at a
    0.40 floor). v2.1 scores that specific degenerate case (``n_covered_windows
    <= 1``) as 0.0 instead.

    The reads term deliberately stays on ``evidence_reads``, not
    ``direct_hard_reads`` -- see the plan's "reads term" note; switching that
    is a separate, explicitly-validated future step, not part of this cutover.

    Returns ``(score, composite_partial)`` -- ``composite_partial`` is True
    whenever ANY term's weight was scaled below 1.0 (coverage unavailable
    and/or damage trust reduced), not just the coverage-unavailable case.
    """
    post_ok = clamp(row.mean_posterior)
    reads_ok = clamp(math.log10(max(row.evidence_reads, 1)) / 4.0)

    # ``damage_anchor`` is the pooled terminal C>T / G>A rate at which the damage
    # term saturates (dmg_ok = 1.0). The 0.10 default was calibrated on LOCAL
    # LAST alignments (lastal -T 0), which clip most terminal mismatches so a
    # heavily damaged library pools at ~0.02-0.04. Whole-read alignment
    # (lastal -T 1, the default since the T1 change) reports the true terminal
    # rates (~0.10-0.16 in damaged libraries), which saturate this term for
    # EVERY taxon row and turn it into a flat +0.15 x weight offset instead of a
    # discriminant -- measured as +0.09 on every above-genus row's v2 in the
    # four-region benchmark, enough to lift wrong high-level rows (e.g.
    # Laurasiatheria carrying Mylodon reads) over the 0.50 gate. The anchor is
    # therefore configurable ([summary] composite_v2_damage_anchor, and
    # composite_v2_damage_anchor_whole_read which cmd_classify applies for
    # whole-read runs); the mean_damage_score fallback below keeps its 2:1
    # ratio to the terminus anchor (0.05 for 0.10).
    _anchor = float(damage_anchor) if damage_anchor and damage_anchor > 0 else COMPOSITE_V2_DAMAGE_ANCHOR_DEFAULT
    mean_ct = row.terminus_ct_5p
    mean_ga = row.terminus_ga_3p
    if mean_ct > 0 or mean_ga > 0:
        dmg_ok = clamp((mean_ct + mean_ga) / 2.0 / _anchor)
    else:
        dmg_ok = clamp(row.mean_damage_score / (_anchor / 2.0))
    _dmg_w = clamp(damage_weight)
    if udg_treatment == "full" and udg_full_damage_weight is not None:
        _dmg_w *= clamp(udg_full_damage_weight)
    elif udg_treatment == "partial" and udg_partial_damage_weight is not None:
        _dmg_w *= clamp(udg_partial_damage_weight)

    # (nominal_weight, term_value, trust_scale) -- always-available terms carry
    # trust_scale=1.0; damage's trust_scale is _dmg_w itself (already the
    # "how much should this be believed" signal computed above).
    weighted_terms = [
        (0.04, post_ok, 1.0),
        (0.15, dmg_ok, _dmg_w),
        (0.18, reads_ok, 1.0),
    ]
    if row.coverage_terms_available:
        gini_term = 0.0 if row.n_covered_windows <= 1 else 1.0 - clamp(row.gini_occupied)
        # Fixed nominal weight vector (sums to 1.0 when every term applies):
        # 0.04 + 0.03 + 0.20 + 0.11 + 0.29 + 0.15 + 0.18. depth_term absorbs
        # v1's combined ses_ok (0.06) + per_ref_ses_ok (0.05) = 0.11 weight.
        weighted_terms.extend([
            (0.03, clamp(row.windows_ratio), 1.0),
            (0.20, gini_term, 1.0),
            (0.11, clamp(row.depth_ratio), 1.0),
            (0.29, clamp(row.best_reference_breadth), 1.0),
        ])
    effective_total = sum(w * t for w, _, t in weighted_terms)
    score = (
        clamp(sum(w * t * v for w, v, t in weighted_terms) / effective_total)
        if effective_total > 0
        else 0.0
    )
    partial = (not row.coverage_terms_available) or _dmg_w < 1.0
    return score, partial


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


from .coarse_coverage import coarse_stats_from_intervals, primary_cumulative_from_intervals  # noqa: E402


def _interval_stats(intervals_by_ref: Dict[str, List[Tuple[int, int, Optional[int]]]]) -> Tuple[int, float, float, int, int, float, int, float, int, int, int, float, float, float, float, bool]:
    """Return n_refs, best_breadth, mean_breadth, max_stack, best_span, top_locus_fraction,
    evidence_reads, coverage_gini, max_50bp_bin, total_ref_length,
    n_covered_windows, max_per_ref_ses, windows_ratio, depth_ratio, gini_occupied,
    coverage_terms_available."""
    from .organelle_locus import expected_occupied_bins as _expected_occ_bins, expected_max_bin_depth as _expected_max_depth
    if not intervals_by_ref:
        return 0, 0.0, 0.0, 0, 0, 0.0, 0, 0.0, 0, 0, 0, 0.0, 0.0, 0.0, 0.0, False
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
    # Scale-free counterparts (Cluster 2c) -- only accumulated over references
    # with a known slen, since expected_occupied_bins/expected_max_bin_depth
    # both need a real bin count to compare against.
    _measurable_windows: int = 0
    _expected_windows_sum: float = 0.0
    depth_ratio_vals: List[float] = []  # per-accession expected/observed peak depth; min taken after loop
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
        ref_n_reads = len(vals)
        if slen:
            n_bins = max(1, (slen + 49) // 50)
        else:
            # No slen — treat occupied bins as the full set (no zero-padding possible).
            n_bins = len(bins_50)
        gini_nonzero.extend(float(c) for c in bins_50.values())
        gini_n_total += n_bins
        # Reference-relative stacking metrics.
        n_covered_windows += len(bins_50)
        if slen and ref_n_reads > 0:
            per_ref_ses_vals.append((ref_max_50 * slen) / (ref_n_reads * 50))
            # Scale-free counterparts -- only meaningful when n_bins is a real
            # reference-length-derived bin count, not the "occupied bins as the
            # full set" fallback above.
            _measurable_windows += len(bins_50)
            _expected_windows_sum += _expected_occ_bins(ref_n_reads, n_bins)
            if ref_max_50 > 0:
                depth_ratio_vals.append(
                    clamp(_expected_max_depth(ref_n_reads, n_bins) / ref_max_50)
                )
    best_b = max(breadths) if breadths else 0.0
    mean_b = sum(breadths) / len(breadths) if breadths else 0.0
    coverage_gini = _gini_sparse(gini_nonzero, gini_n_total)
    max_per_ref_ses = max(per_ref_ses_vals) if per_ref_ses_vals else 0.0
    coverage_terms_available = bool(breadths)
    windows_ratio = (
        clamp(_measurable_windows / _expected_windows_sum, 0.0, 10.0)
        if _expected_windows_sum > 0 else 0.0
    )
    depth_ratio = min(depth_ratio_vals) if depth_ratio_vals else 0.0
    # Gini over occupied bins only (no zero-padding) -- reuses the same
    # gini_nonzero accumulation as coverage_gini above, but with n_total set to
    # the occupied-bin count itself rather than the full (zero-padded) bin
    # count, so it needs no slen and is available whenever any bins were seen.
    gini_occupied = _gini_sparse(gini_nonzero, len(gini_nonzero))
    return (
        len(intervals_by_ref), best_b, mean_b, max_stack, best_span, top_locus_fraction,
        total_intervals, coverage_gini, max_50bp_bin, total_ref_length, n_covered_windows,
        max_per_ref_ses, windows_ratio, depth_ratio, gini_occupied, coverage_terms_available,
    )


def _stack_excluded_stats(
    intervals_by_ref: Dict[str, List[Tuple[int, int, Optional[int]]]],
    depth_multiplier: float = 5.0,
    min_abs_stack_depth: int = 3,
) -> Tuple[int, float, int]:
    """Return (non_stack_reads, best_stack_excluded_breadth, best_ref_length).

    For each reference accession that has a known length (slen):
    1. Build 50bp bin depths, keyed by each interval's START position only --
       matching `_interval_stats()`'s `bins_50` convention and
       `organelle_locus._occupied_bins()` exactly (a read's bin identity is
       its start position, not every bin its span crosses).
    2. Identify stacked bins: depth > depth_multiplier × mean_depth AND depth >= min_abs_stack_depth.
       The absolute floor prevents sparse coverage (1 read per bin on a long reference) from
       being classified as stacked relative to a near-zero mean.
    3. Count reads whose start bin is not in the stacked set.
    4. Compute reference breadth from the full intervals of those non-stacked reads.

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

        # 50bp bin depth map for this reference -- start-bin only.
        bins_50: Dict[int, int] = {}
        for a, _b in intervals:
            bins_50[a // 50] = bins_50.get(a // 50, 0) + 1

        # Mean depth zero-padded to reference length.
        n_bins = max(1, (slen + 49) // 50)
        mean_depth = sum(bins_50.values()) / n_bins
        rel_threshold = depth_multiplier * max(mean_depth, 1e-9)
        stack_set: Set[int] = {
            bk for bk, cnt in bins_50.items()
            if cnt > rel_threshold and cnt >= min_abs_stack_depth
        }

        # Reads whose start bin is not stacked, and their full intervals for breadth.
        ref_non_stack = 0
        clean: List[Tuple[int, int]] = []
        for a, b in intervals:
            if (a // 50) not in stack_set:
                ref_non_stack += 1
                clean.append((a, b))
        total_non_stack += ref_non_stack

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
    # eco_support_min_tier: coarsest regional_taxa tier (native < nearby <
    # broad) that confers eco_support; default "nearby". See
    # _eco_support_from_regional().
    _eco_min_tier = _normalise_eco_min_tier(
        (config.get("summary") or {}).get("eco_support_min_tier")
    )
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
    # Plurality-collector counters over direct reads (see TaxonSummary.direct_lca_above_fraction):
    # reads whose candidate LCA lies strictly above the assigned row, and reads whose best raw hit
    # lies outside the assigned row.
    direct_lca_above: Dict[Tuple[str, str], int] = {}
    direct_best_out: Dict[Tuple[str, str], int] = {}
    # cum_* are propagated up to all ancestors in one pass — avoids descendants() traversal.
    cum_hard: Dict[Tuple[str, str], int] = {}
    cum_wt: Dict[Tuple[str, str], float] = {}
    # Running sum accumulators instead of lists — same mean/max result, O(1) memory per taxon.
    cum_post_sum: Dict[Tuple[str, str], float] = {}
    cum_conf: Dict[Tuple[str, str], int] = {}
    cum_dmg_sum: Dict[Tuple[str, str], float] = {}
    cum_dmg_cnt: Dict[Tuple[str, str], int] = {}
    cum_dmg_max: Dict[Tuple[str, str], float] = {}
    # Terminus-specific CT/GA accumulators -- pooled counts (Σcount/Σdenom is the
    # maximum-likelihood rate: a consistent estimator, unlike a mean of per-read
    # ratios or a max of per-read ratios, both of which are biased/inconsistent
    # in the number of pooled reads -- see the breadth-gated peak pass below).
    cum_ct_count: Dict[Tuple[str, str], int] = {}
    cum_ct_denom: Dict[Tuple[str, str], int] = {}
    cum_ga_count: Dict[Tuple[str, str], int] = {}
    cum_ga_denom: Dict[Tuple[str, str], int] = {}
    # Interior-window (background-rate control) pooled counts -- see
    # DamageEvidence/_terminal_and_interior_counts.
    cum_ct_interior_count: Dict[Tuple[str, str], int] = {}
    cum_ct_interior_denom: Dict[Tuple[str, str], int] = {}
    cum_ga_interior_count: Dict[Tuple[str, str], int] = {}
    cum_ga_interior_denom: Dict[Tuple[str, str], int] = {}
    # Posterior-weighted sum of per-read mean_hit_uniqueness, for computing taxon-level mean.
    cum_uq_sum: Dict[Tuple[str, str], float] = {}
    # Sum of per-read best_pident, for computing mean_pident (always available,
    # unlike damage stats which need qseq/sseq -- accumulated for every read).
    cum_pident_sum: Dict[Tuple[str, str], float] = {}
    cum_alen_sum: Dict[Tuple[str, str], float] = {}  # display-only (mean_aligned_len)
    # Sum of per-read best_qcov, for mean_qcov (Identity spoke's coverage discount).
    cum_qcov_sum: Dict[Tuple[str, str], float] = {}
    # Sum of per-read entropy (bits), for mean_entropy (Robustness spoke).
    cum_entropy_sum: Dict[Tuple[str, str], float] = {}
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
        _own_lineage = taxonomy.ancestors(a.assigned_taxid, include_self=True)
        _lca = a.lca_taxid
        if _lca and _lca != "0" and _lca != a.assigned_taxid and _lca in _own_lineage:
            direct_lca_above[dkey] = direct_lca_above.get(dkey, 0) + 1
        _bh = a.best_hit_taxid
        if _bh and _bh != "0" and a.assigned_taxid not in taxonomy.lineage(_bh):
            direct_best_out[dkey] = direct_best_out.get(dkey, 0) + 1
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
                # Pooled counts, not a mean or max of per-read ratios: Σcount/Σdenom
                # is the maximum-likelihood rate and does not inflate as more reads
                # are pooled (unlike a max, which is anti-conservative in N -- see
                # the breadth-gated attribution pass after this loop, which is where
                # max_terminus_ct_5p/ga_3p actually get derived from these sums).
                cum_ct_count[akey] = cum_ct_count.get(akey, 0) + a.damage_ct_count
                cum_ct_denom[akey] = cum_ct_denom.get(akey, 0) + a.damage_ct_denom
                cum_ga_count[akey] = cum_ga_count.get(akey, 0) + a.damage_ga_count
                cum_ga_denom[akey] = cum_ga_denom.get(akey, 0) + a.damage_ga_denom
                # Interior-window (background-rate control) pooled the same way.
                cum_ct_interior_count[akey] = (
                    cum_ct_interior_count.get(akey, 0) + a.damage_ct_interior_count
                )
                cum_ct_interior_denom[akey] = (
                    cum_ct_interior_denom.get(akey, 0) + a.damage_ct_interior_denom
                )
                cum_ga_interior_count[akey] = (
                    cum_ga_interior_count.get(akey, 0) + a.damage_ga_interior_count
                )
                cum_ga_interior_denom[akey] = (
                    cum_ga_interior_denom.get(akey, 0) + a.damage_ga_interior_denom
                )
            cum_uq_sum[akey] = cum_uq_sum.get(akey, 0.0) + a.posterior * a.mean_hit_uniqueness
            cum_pident_sum[akey] = cum_pident_sum.get(akey, 0.0) + a.best_pident
            cum_alen_sum[akey] = cum_alen_sum.get(akey, 0.0) + float(a.best_aln_len or 0)
            cum_qcov_sum[akey] = cum_qcov_sum.get(akey, 0.0) + (a.best_qcov or 0.0)
            cum_entropy_sum[akey] = cum_entropy_sum.get(akey, 0.0) + a.entropy

    rows: Dict[Tuple[str, str], TaxonSummary] = {}
    for (sample, taxid) in cum_hard:
        key = (sample, taxid)
        n_hard = cum_hard[key]
        post_sum = cum_post_sum.get(key, 0.0)
        dmg_cnt = cum_dmg_cnt.get(key, 0)
        n_refs, best_breadth, mean_breadth, max_stack, best_span, top_locus_frac, ev_reads, \
            cov_gini, max_50bp_bin, total_ref_len, n_cov_win, max_pref_ses, \
            windows_ratio, depth_ratio, gini_occupied, coverage_terms_available = \
            _interval_stats(coverage.get(key, {}))
        coarse_avail, coarse_b, coarse_e, coarse_gap, coarse_n = \
            coarse_stats_from_intervals(coverage.get(key, {}))
        _pc_cum = primary_cumulative_from_intervals(coverage.get(key, {}))
        cov_ge1, cov_ge3, cov_ref_len = _pc_cum if _pc_cum is not None else (-1.0, -1.0, 0)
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
        # plausibility entry can rescue a species-level descendant). Matching
        # is most-specific-first and capped at genus; see
        # _eco_support_from_regional().
        _eco_support_early = False
        _eco_checked = False   # display only (eco_checked field); set below when a table is supplied
        if regional_taxa:
            _eco_support_early = _eco_support_from_regional(taxid, taxonomy, regional_taxa, _eco_min_tier)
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
        _ct_d = cum_ct_denom.get(key, 0)
        _ga_d = cum_ga_denom.get(key, 0)
        term_ct = cum_ct_count.get(key, 0) / _ct_d if _ct_d > 0 else 0.0
        term_ga = cum_ga_count.get(key, 0) / _ga_d if _ga_d > 0 else 0.0
        # max_terminus_ct_5p/ga_3p (breadth-gated, attributed peak) and
        # damage_breadth_d2/damage_peak_source_* are filled in below, after this
        # per-taxid loop -- they need every row's pooled rate already computed
        # (above) plus a bottom-up walk over children, which this single
        # per-read-driven loop can't do in one pass (a node's children may not
        # have been visited/finalized yet when this row is first built).
        max_term_ct = 0.0
        max_term_ga = 0.0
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
            direct_lca_above_fraction=(
                direct_lca_above.get(key, 0) / direct_hard[key]
                if direct_hard.get(key, 0) > 0 else 0.0
            ),
            direct_best_hit_outside_fraction=(
                direct_best_out.get(key, 0) / direct_hard[key]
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
            windows_ratio=windows_ratio,
            depth_ratio=depth_ratio,
            gini_occupied=gini_occupied,
            coverage_terms_available=coverage_terms_available,
            coarse_terms_available=coarse_avail,
            coarse_breadth_200=coarse_b,
            coarse_expected_200=coarse_e,
            coarse_max_gap_200=coarse_gap,
            coarse_cov_ge1=cov_ge1,
            coarse_cov_ge3=cov_ge3,
            coarse_ref_len=cov_ref_len,
            coarse_n_reads=coarse_n,
            effective_ref_length=total_ref_len,
            mean_damage_score=mean_dmg,
            max_damage_score=max_dmg,
            terminus_ct_5p=term_ct,
            terminus_ga_3p=term_ga,
            terminus_ct_n=_ct_d,
            terminus_ga_n=_ga_d,
            interior_ct_rate=(cum_ct_interior_count.get(key, 0) / cum_ct_interior_denom[key]
                              if cum_ct_interior_denom.get(key, 0) > 0 else 0.0),
            interior_ga_rate=(cum_ga_interior_count.get(key, 0) / cum_ga_interior_denom[key]
                              if cum_ga_interior_denom.get(key, 0) > 0 else 0.0),
            mean_aligned_len=cum_alen_sum.get(key, 0.0) / n_hard if n_hard > 0 else 0.0,
            eco_checked=bool(_eco_checked),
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

    # Breadth-gated, attributed peak damage rates (max_terminus_ct_5p/ga_3p) and
    # damage_breadth_d2 -- a second, bottom-up pass over the rows just built,
    # since a node's attributed peak depends on its children's already-computed
    # peaks (the single per-read-driven loop above interleaves every taxon's
    # updates in read order and can't guarantee a node's children are finalized
    # before the node itself is). Processed per-sample, deepest-first, via the
    # taxonomy's own sort_deepest_first() so every child is visited before its
    # parent.
    _taxids_by_sample: Dict[str, List[str]] = {}
    for (_s, _t) in rows:
        _taxids_by_sample.setdefault(_s, []).append(_t)

    def _pooled_confident(skey: Tuple[str, str], alpha: float) -> Tuple[bool, bool]:
        # A terminus counts as confidently damaged only with at least
        # _MIN_DAMAGE_PEAK_EVIDENCE observations (the same floor max_damage_score
        # uses) AND an exact binomial excess over the node's own interior background
        # at *alpha*. Without the floor a single 1/1 C->T observation is a "100%" peak.
        cd, gd = cum_ct_denom.get(skey, 0), cum_ga_denom.get(skey, 0)
        okc = cd >= _MIN_DAMAGE_PEAK_EVIDENCE and _exact_damage_pvalue(
            cum_ct_count.get(skey, 0), cd,
            _shrunk_background_rate(cum_ct_interior_count.get(skey, 0), cum_ct_interior_denom.get(skey, 0)),
        ) < alpha
        okg = gd >= _MIN_DAMAGE_PEAK_EVIDENCE and _exact_damage_pvalue(
            cum_ga_count.get(skey, 0), gd,
            _shrunk_background_rate(cum_ga_interior_count.get(skey, 0), cum_ga_interior_denom.get(skey, 0)),
        ) < alpha
        return okc, okg

    for _sample, _taxids in _taxids_by_sample.items():
        for _tid in taxonomy.sort_deepest_first(_taxids):
            _key = (_sample, _tid)
            _row = rows[_key]
            _own_taxon = taxonomy.taxa.get(_tid)
            _children = _own_taxon.children if _own_taxon is not None else []
            _child_counts = [cum_hard.get((_sample, c), 0) for c in _children]
            _child_counts.append(direct_hard.get(_key, 0))
            _d2 = _effective_breadth(_child_counts)
            _row.damage_breadth_d2 = _d2
            _alpha = _sidak_alpha(_DAMAGE_PEAK_ALPHA, _d2)

            _ct_d = cum_ct_denom.get(_key, 0)
            _ga_d = cum_ga_denom.get(_key, 0)
            _ct_confident, _ga_confident = _pooled_confident(_key, _alpha)

            # best: (combined, ct_rate, ga_rate, source_taxid, source_name) or None.
            best: Optional[Tuple[float, float, float, str, str]] = None
            if _ct_confident or _ga_confident:
                # Each component is only reported if ITS OWN test cleared the
                # bar -- CT and GA are independent statistics (see docstring),
                # so an unconfident terminus must contribute 0.0, not its raw
                # (untested-as-real) pooled value, even when the OTHER
                # terminus at this same node is confidently damaged.
                _own_ct = (
                    cum_ct_count.get(_key, 0) / _ct_d if _ct_confident and _ct_d > 0 else 0.0
                )
                _own_ga = (
                    cum_ga_count.get(_key, 0) / _ga_d if _ga_confident and _ga_d > 0 else 0.0
                )
                best = ((_own_ct + _own_ga) / 2.0, _own_ct, _own_ga, _tid, _row.name)
            for _c in _children:
                _crow = rows.get((_sample, _c))
                if _crow is None or not _crow.damage_peak_source_taxid:
                    continue
                # A child's peak passed the CHILD's Sidak alpha; this node's own breadth
                # (d2) sets its own, usually stricter, alpha, so the source must be
                # re-tested at THIS node's alpha before the peak is inherited.
                _rc, _rg = _pooled_confident((_sample, _crow.damage_peak_source_taxid), _alpha)
                _cct = _crow.max_terminus_ct_5p if _rc else 0.0
                _cga = _crow.max_terminus_ga_3p if _rg else 0.0
                if _cct == 0.0 and _cga == 0.0:
                    continue
                _child_combined = (_cct + _cga) / 2.0
                if best is None or _child_combined > best[0]:
                    best = (
                        _child_combined, _cct, _cga,
                        _crow.damage_peak_source_taxid, _crow.damage_peak_source_name,
                    )
            if best is not None:
                _, _best_ct, _best_ga, _best_src_taxid, _best_src_name = best
                _row.max_terminus_ct_5p = _best_ct
                _row.max_terminus_ga_3p = _best_ga
                _row.damage_peak_source_taxid = _best_src_taxid
                _row.damage_peak_source_name = _best_src_name

    summary_cfg = config.get("summary", {}) if config else {}
    damage_cfg = config.get("damage", {}) if config else {}
    assignment_cfg = config.get("assignment", {}) if config else {}
    _unranked_lookdown_enabled = bool(
        assignment_cfg.get("unranked_threshold_lookdown_enabled", True)
    )
    # GUI/classifier parity (fixed 2026-10-06): the classifier's own look-down walk
    # (RelicLCAClassifier._apply_entropy_pullup) stops once
    # unranked_threshold_lookdown_max_pullup_rescues consecutive-unranked resolutions
    # are used up. The GUI-facing descent below must honour the SAME budget -- until
    # this fix, it walked past that budget (bounded only by a generous 40-step safety
    # cap), so a read whose live classification call stopped at (say) Theria could
    # still show a GUI Robustness-spoke rank several steps further down than the
    # classifier ever actually reached. Same clamp as RelicLCAClassifier.__init__.
    _unranked_lookdown_max_pullup_rescues = max(
        0, int(assignment_cfg.get("unranked_threshold_lookdown_max_pullup_rescues", 2))
    )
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
    # Pooled-terminus-rate anchor of the v2 damage term (see _composite_authenticity_v2):
    # cmd_classify resolves it per alignment mode (local vs whole-read LAST) from
    # [summary] composite_v2_damage_anchor / composite_v2_damage_anchor_whole_read.
    _composite_v2_anchor = float(summary_cfg.get("composite_v2_damage_anchor", COMPOSITE_V2_DAMAGE_ANCHOR_DEFAULT))
    if not _composite_v2_anchor > 0.0:
        _composite_v2_anchor = COMPOSITE_V2_DAMAGE_ANCHOR_DEFAULT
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
        # v2 (Cluster 2c) -- reporting-only, computed from the same pre-
        # organelle-gap/eco-implausibility-multiplier row state as v1's
        # _composite_before below, so a future v1-vs-v2 comparison isn't
        # confounded by those separate, off-by-default experimental filters.
        row.composite_authenticity_v2, row.composite_partial = _composite_authenticity_v2(
            row,
            damage_weight=_dmg_w,
            udg_treatment=_udg,
            udg_full_damage_weight=_composite_dmg_w_udg_full,
            udg_partial_damage_weight=_composite_dmg_w_udg_partial,
            damage_anchor=_composite_v2_anchor,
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
    # Roll-up sink knobs (2026-11, default OFF; see [summary] in default_config.toml):
    #  evidence_filters_min_direct_reads = N > 0 (V1): the stack/SES/coverage evidence filters below judge a row
    #    only if it had >= N DIRECT reads before windows_rank_promote_threshold zeroes them. Their evidence
    #    (stack_concentration, windows/ref, SES) is computed from direct reads only, but the min-reads guard
    #    (cumulative_hard_reads >= min_reads_flag) counts every descendant read, so a row with 0-2 direct reads
    #    and thousands of aggregate reads is judged on a coin flip of a handful of reads (stk = 2/2 = 1.0) and
    #    its survival decides whether it is a roll-up sink for the whole subtree. N=1 exempts only rows that
    #    never had direct reads; N=min_reads (3) makes the direct-read count the guard.
    #  rollup_to_direct_evidence_only (V2): see the block after the cascade cleanup.
    _ev_min_direct = int(summary_cfg.get("evidence_filters_min_direct_reads", 0))
    _rollup_direct_only = bool(summary_cfg.get("rollup_to_direct_evidence_only", False))
    _pre_direct_n: Dict[Tuple[str, str], int] = (
        {k: row.direct_hard_reads for k, row in rows.items()}
        if (_ev_min_direct > 0 or _rollup_direct_only) else {}
    )
    _pre_filter_direct: Set[Tuple[str, str]] = {k for k, n in _pre_direct_n.items() if n > 0}

    #  evidence_filters_skip_zero_direct_rows (V1 literal): the same filters skip every row whose CURRENT direct_hard_reads
    #    is 0 at the moment the filter runs (pure aggregates AND windows-capped rows, whose direct reads were zeroed
    #    by windows_rank_promote_threshold), so a zero-direct row is a roll-up sink consistently.
    _ev_skip_zero = bool(summary_cfg.get("evidence_filters_skip_zero_direct_rows", False))

    def _evidence_judged(k: Tuple[str, str]) -> bool:
        """False when V1 is on and row *k* is exempt: fewer than evidence_filters_min_direct_reads direct reads
        before windows promotion, or (skip_zero) zero direct reads right now."""
        if _ev_skip_zero:
            _r = rows.get(k)
            if _r is not None and _r.direct_hard_reads == 0:
                return False
        return _ev_min_direct <= 0 or _pre_direct_n.get(k, 0) >= _ev_min_direct

    max_stk_hard = float(summary_cfg.get("max_stack_concentration_filter", 1.01))
    if max_stk_hard <= 1.0:
        stacked_fp_keys = [
            k for k, row in rows.items()
            if _evidence_judged(k)
            and row.stack_concentration >= max_stk_hard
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
            if _evidence_judged(k)
            and row.cumulative_hard_reads >= min_reads_flag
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
    # are affected at threshold ≤ 1.5.  Default 1.2 (promoted from a long-validated production
    # override, see CHANGELOG): catches clear single-window stacking without demoting Rodentia
    # and other genuine broad-LCA taxa that naturally sit in the 1.4-1.5 range.
    # Use min_mean_windows_per_ref (hard filter above) when you want complete removal instead.
    # Pass 0 (CLI: --windows-rank-promote-threshold 0, or set to 0.0 in a --config TOML's
    # [summary] section) to fully restore the old disabled behavior.
    win_promote_thresh = float(summary_cfg.get("windows_rank_promote_threshold", 1.2))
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
            if _evidence_judged(k)
            and row.cumulative_hard_reads >= min_reads_flag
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
            if _evidence_judged(k)
            and row.stack_concentration >= max_stk_euk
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
            if _evidence_judged(k)
            and row.cumulative_hard_reads >= min_reads_flag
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
            if not _evidence_judged(k):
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
    # composite_version: default "hybrid_above_genus" with v2 thresholds 0.50 (internal) /
    # 0.35 (leaf), the configuration every end-to-end validation figure was measured with
    # (see the block below). "1" is v1 only, the behaviour this filter originally had.
    # "hybrid" is an opt-in
    # Cluster 6 follow-up: dual Opus+Fable adversarial verification of the composite-v2
    # cutover found v1 and v2 are each blind to DIFFERENT real taxa (not a strict ordering --
    # e.g. v1 alone drops Rhizobium leguminosarum, v2 alone drops Megaloceros giganteus/
    # Panthera leo atrox), and that a combined OR rule (remove if EITHER formula says to)
    # Pareto-beats v1-alone on both taxon-count and (simulated) read-level FP metrics in
    # every region tested -- see orchestrate_relic_lca_holistic_fix_2026-09-23.md's Cluster 6
    # verification blocks for the full numeric case. NOT validated against a real (non-
    # simulated) production run yet, hence still opt-in/default-off pending that check.
    composite_version = str(summary_cfg.get("composite_version", "hybrid_above_genus"))
    min_comp_hard = float(summary_cfg.get("min_composite_authenticity", 0.0))
    min_comp_v2 = float(summary_cfg.get("min_composite_authenticity_v2", 0.50))

    # Composite-gate eligibility. A row is judged only if it has direct reads of its
    # own -- except, when windows_capped_composite_gate is on, a windows-capped row
    # (direct reads zeroed by windows_rank_promote_threshold) that is either an
    # unranked clade (not the root) or carries less than
    # windows_capped_composite_min_support_fraction of its sample's classified reads.
    # On such broad internal rows the windows cap is incidental (about one read per
    # accession), so without this they escape the gate entirely; named-rank capped
    # rows with real support stay passthrough rungs, so no family/order is lost.
    capped_gate = bool(summary_cfg.get("windows_capped_composite_gate", True))
    capped_unranked = bool(summary_cfg.get("windows_capped_composite_unranked", True))
    capped_min_frac = float(summary_cfg.get("windows_capped_composite_min_support_fraction", 0.001))
    # Per-sample classified-read total = the root's cumulative count, taken from
    # the pre-filter accumulator so earlier row deletions cannot shrink it.
    _sample_classified: Dict[str, int] = {}
    if capped_gate:
        for (_sid, _), _cnt in cum_hard.items():
            if _cnt > _sample_classified.get(_sid, 0):
                _sample_classified[_sid] = _cnt

    def _composite_eligible(row: "TaxonSummary") -> bool:
        if row.direct_hard_reads > 0:
            return True
        if not (capped_gate and row.windows_capped):
            return False
        if (
            capped_unranked
            and row.taxid != taxonomy.root_taxid
            and taxonomy.rank(row.taxid) in ("clade", "no rank")
        ):
            return True
        return row.cumulative_hard_reads < capped_min_frac * _sample_classified.get(row.sample_id, 0)

    def _cancel_orphaning_removals(sample_id: str, removed_sets: List[Set[str]]) -> None:
        # No-orphan guard, shared by every composite-filter mode: cancel ANY pending
        # removal (in place, across every set in removed_sets) that would leave its
        # reads with NO surviving ancestor row at all to roll up to. Low composite scores
        # are structural, not evidential, at the top of the tree (root/cellular
        # organisms/domain rows aggregate everything and have no breadth of their own),
        # so without this every mode can delete the whole root->domain chain and leave
        # the remaining rows with no ancestor row. A single root-first pass is
        # sufficient and correct: every ancestor is strictly shallower than its
        # descendant, so each node's ancestors are already finalised (kept or restored)
        # by the time that node is visited -- no fixed-point iteration needed. (A
        # fixed-point version over-cancels whole chains: snapshotting the removed-set
        # once per outer pass hides a discard made mid-pass from nodes visited later in
        # that same pass, spuriously restoring more than one node per genuinely-
        # surviving ancestor.)
        candidates: Set[str] = set()
        for removed in removed_sets:
            candidates |= removed
        for taxid in sorted(candidates, key=lambda t: len(taxonomy.ancestors(t, include_self=True))):
            ancestor_rows = [
                a for a in taxonomy.ancestors(taxid, include_self=True)[:-1]
                if (sample_id, a) in rows
            ]
            if not ancestor_rows or all(
                any(a in removed for removed in removed_sets) for a in ancestor_rows
            ):
                for removed in removed_sets:
                    removed.discard(taxid)

    if composite_version == "hybrid_above_genus" and min_comp_v2 > 0.0:
        # "Mechanism A", 2026-10-13 Cluster 6 follow-up (Tyler: "the FP in patagonia is a
        # concern... there must be a solution... all regions [should have] less than 1%
        # FP"). The plain "hybrid" mode above (v1<thresh OR v2<thresh, no rank restriction)
        # was found to measurably cut FPs but by DESTROYING specific, correctly-identified
        # real species outright (e.g. Megaloceros giganteus, Trichoderma reesei) -- real
        # TAS cost in every region tested. An EARLIER same-session attempt at rank-
        # restriction (gating v2 to fire ONLY at species/genus rank) made this WORSE, not
        # better: the real-species casualties ARE species-rank, so that restriction
        # protected nothing, while discarding ~94% of the real FP benefit (which comes from
        # ancestral/internal-node cleanup, not species-level correction). This mode is the
        # CORRECT inversion: v2's threshold fires ONLY ABOVE genus rank, never at species/
        # genus itself -- species/genus-rank calls are governed by v1 exactly as today.
        # This makes it IMPOSSIBLE for this mode to destroy a real species call by
        # construction (v2 never evaluates a species/genus-rank row at all), not just
        # empirically rare -- dual Opus+Fable validation found TP_exact literally
        # unchanged (delta=0) and zero species destroyed at every threshold tested
        # (0.30-0.70) in all 4 regions, with a real FP reduction comparable to or better
        # than the unrestricted "hybrid" mode above, and (unlike that mode) passing a
        # leave-one-region-out generalisation check 4/4, not 1/4.
        #
        # "Above genus" is determined by LINEAGE, not a rank-string match against the row's
        # own `rank` field -- found to perform strictly better than a naive string check,
        # since it correctly protects unranked/clade nodes that sit taxonomically at-or-
        # below genus (e.g. an informal "species group" clade with no Linnean rank string)
        # that a plain `rank in {"species", "genus", ...}` check would miss and wrongly
        # expose to v2.
        _SPECIES_OR_GENUS_RANKS = {
            "species", "subspecies", "strain", "isolate", "varietas", "forma",
            "species group", "species subgroup", "genus", "subgenus",
        }
        _at_or_below_genus_cache: Dict[str, bool] = {}
        def _at_or_below_genus(taxid: str) -> bool:
            cached = _at_or_below_genus_cache.get(taxid)
            if cached is not None:
                return cached
            if taxonomy.rank(taxid) in _SPECIES_OR_GENUS_RANKS:
                result = True
            else:
                # Lineage fallback: an unranked node still counts as protected if a real
                # genus-rank node exists anywhere in its own ancestor chain (including
                # itself) -- i.e. it sits below a genus, even without its own rank string
                # saying so.
                result = any(taxonomy.rank(anc) == "genus" for anc in taxonomy.ancestors(taxid, include_self=True))
            _at_or_below_genus_cache[taxid] = result
            return result

        # "Last-survivor" (leaf) guard, 2026-10-14 Cluster 6 follow-up (Tyler: "the cost
        # is too high... do the re-sweep, and see about whether a safety net is also
        # worthwhile"). T=0.50 alone (above) was found by a second dual Opus+Fable review
        # to make real, ground-truth-present FAMILY/ORDER/TRIBE-level detections
        # unreportable: every such casualty had the SAME shape -- its species/genus were
        # already removed by v1 long before this block runs, so the above-genus node v2
        # then deletes was the LAST surviving node in that whole lineage, not merely one
        # internal rung of it. Two independent, fresh design passes (dispatched after
        # Tyler's decision), using independently-built offline cascade simulators
        # cross-validated against each other and against real production output,
        # converged on the SAME fix from different starting points and even the same
        # fitted threshold: a node may only be deleted via v2 at the full
        # min_composite_authenticity_v2 bar if it still has a LIVE descendant (deleting
        # it then only coarsens that node's own reads -- every ancestor clade stays
        # reportable through the surviving descendant, by construction, not empirically).
        # A node with NO live descendant -- the last survivor of its lineage, where
        # deletion would make the whole clade unreportable -- is instead held to the
        # separate, stricter min_composite_authenticity_v2_leaf bar. Both passes also
        # independently tested rank-string/rank-level floors first and found them
        # unable to work at all (every real casualty resolves to the same effective
        # rank tier regardless of its own literal rank, so no rank cutoff separates
        # "protects nothing relevant" from "disables the mechanism"); this structural,
        # descendant-based test is what actually works.
        #
        # Defaults to 0.35 (the validated pairing with an internal threshold of 0.50)
        # when unset, but never above min_comp_v2: a caller that lowers only the internal
        # threshold must not end up holding last-survivor nodes to a STRICTER bar than
        # internal ones, which would invert the guard's purpose.
        min_comp_v2_leaf = float(
            summary_cfg.get("min_composite_authenticity_v2_leaf", min(0.35, min_comp_v2))
        )

        # ---- Targeted clauses (2026-11, whole-read FP_moderate engagement; all default OFF
        # unless default_config.toml sets them). Under whole-read LAST the composite's
        # damage term saturates and a handful of high-level rows that COLLECT PLURALITY
        # CALLS (reads whose candidate set spans beyond the row, decided by majority
        # among equally good hits -- e.g. Laurasiatheria carrying Mylodon reads next to
        # hundreds of bat references) pass the 0.50 bar. A uniform higher bar costs
        # far more depth on legitimate rows than it saves (validated: A1 0.58/0.60), so
        # the stricter bar is applied only where the plurality signature is present:
        #  (1) min_composite_authenticity_v2_high_rank: v2 bar for INTERNAL rows whose
        #      rank is above order (superorder/class/subclass/clade/phylum/...) AND whose
        #      direct reads are plurality calls (direct_lca_above_fraction >=
        #      composite_high_rank_min_lca_above_fraction); LCA-call / pull-up rows
        #      (Eutheria, Mammalia, Magnoliopsida ...) keep the production bar.
        #  (2) plurality_collector_*: an above-genus row of ANY rank with at least
        #      plurality_collector_min_direct_reads direct reads, direct_lca_above_fraction
        #      >= plurality_collector_min_lca_above_fraction and
        #      direct_best_hit_outside_fraction >= plurality_collector_min_best_hit_outside_fraction
        #      is removed (its reads roll up to the surviving ancestor); e.g. Bambusoideae
        #      carrying Festuca reads, Laurasiatheria carrying Mylodon reads.
        # (A species-level 'shadow row' clause -- remove a species/genus row whose reads' best
        # hits sit on a detected sister species -- was tested in the same engagement and
        # REJECTED: it never fired on its one target ('Camelidae sp. PDM-2021', whose outside
        # best hits are on an undetected alpaca subspecies) and it deleted true subspecies
        # rows (Castor fiber subsp. birulai, 850 exact reads) whose best hits are their own
        # parent species. Species/genus rows stay v1-only, as before.)
        # Validation numbers: variants/targeted/TARGETED_GATE_REPORT.md (FinalV1_T1_Rerun_2026-11).
        high_rank_bar = float(summary_cfg.get("min_composite_authenticity_v2_high_rank", 0.0))
        high_rank_plur_frac = float(summary_cfg.get("composite_high_rank_min_lca_above_fraction", 0.25))
        plur_min_reads = int(summary_cfg.get("plurality_collector_min_direct_reads", 0))
        plur_min_lca_above = float(summary_cfg.get("plurality_collector_min_lca_above_fraction", 0.5))
        plur_min_best_out = float(summary_cfg.get("plurality_collector_min_best_hit_outside_fraction", 0.10))
        extra_reason: Dict[Tuple[str, str], str] = {}

        v1_low_by_key: Dict[Tuple[str, str], bool] = {}
        live_after_v1_by_sample: Dict[str, Set[str]] = defaultdict(set)
        for k, row in rows.items():
            if not (row.cumulative_hard_reads >= min_reads_flag and _composite_eligible(row)):
                continue
            v1_low = row.composite_authenticity < min_comp_hard
            v1_low_by_key[k] = v1_low
            if not v1_low:
                live_after_v1_by_sample[k[0]].add(k[1])

        # Per-sample: every node that has at least one PROPER descendant still alive
        # after v1 (dir>0, v1-surviving) -- computed once from the v1-only live set,
        # independent of any v2 decision, so a single pass suffices (no circularity).
        has_live_descendant_by_sample: Dict[str, Set[str]] = {}
        for sample_id, live_set in live_after_v1_by_sample.items():
            has_desc: Set[str] = set()
            for live_taxid in live_set:
                has_desc.update(taxonomy.ancestors(live_taxid, include_self=True)[:-1])
            has_live_descendant_by_sample[sample_id] = has_desc

        v1_removed_by_sample: Dict[str, Set[str]] = defaultdict(set)
        for (sample_id, taxid), low in v1_low_by_key.items():
            if low:
                v1_removed_by_sample[sample_id].add(taxid)

        v2_removed_by_sample: Dict[str, Set[str]] = defaultdict(set)
        for k, row in rows.items():
            if v1_low_by_key.get(k, True):
                continue  # not eligible, or already removed by v1 -- v2 side is moot
            sample_id, taxid = k
            if _at_or_below_genus(taxid):
                continue  # species/genus-rank: v2 never applies, by construction
            is_leaf = taxid not in has_live_descendant_by_sample.get(sample_id, set())
            threshold = min_comp_v2_leaf if is_leaf else min_comp_v2
            if (
                plur_min_reads > 0
                and row.direct_hard_reads >= plur_min_reads
                and row.direct_lca_above_fraction >= plur_min_lca_above
                and row.direct_best_hit_outside_fraction >= plur_min_best_out
            ):
                v2_removed_by_sample[sample_id].add(taxid)
                extra_reason[k] = "plurality_collector"
                continue
            if (
                not is_leaf
                and high_rank_bar > min_comp_v2
                and row.rank in _HIGH_RANKS_ABOVE_ORDER
                and row.direct_lca_above_fraction >= high_rank_plur_frac
            ):
                threshold = high_rank_bar
            if row.composite_authenticity_v2 < threshold:
                v2_removed_by_sample[sample_id].add(taxid)
                if threshold == high_rank_bar and row.composite_authenticity_v2 >= min_comp_v2:
                    extra_reason[k] = "min_composite_authenticity_v2_high_rank"

        # No-orphan guard over BOTH sides (the v1 side alone can delete the whole
        # root->domain chain).
        all_sample_ids = set(v1_removed_by_sample) | set(v2_removed_by_sample)
        for sample_id in all_sample_ids:
            _cancel_orphaning_removals(
                sample_id, [v1_removed_by_sample[sample_id], v2_removed_by_sample[sample_id]]
            )

        comp_low: Dict[str, str] = {}
        for k, row in rows.items():
            if not (row.cumulative_hard_reads >= min_reads_flag and _composite_eligible(row)):
                continue
            sample_id, taxid = k
            v1_low = taxid in v1_removed_by_sample.get(sample_id, ())
            v2_low = taxid in v2_removed_by_sample.get(sample_id, ())
            if v1_low and v2_low:
                comp_low[k] = "min_composite_authenticity_hybrid_both"
            elif v1_low:
                comp_low[k] = extra_reason.get(k, "min_composite_authenticity_hybrid_v1")
            elif v2_low:
                is_leaf = taxid not in has_live_descendant_by_sample.get(sample_id, set())
                comp_low[k] = extra_reason.get(
                    k,
                    "min_composite_authenticity_hybrid_v2_above_genus_leaf" if is_leaf
                    else "min_composite_authenticity_hybrid_v2_above_genus",
                )
        for k, reason in comp_low.items():
            if filter_removal_log is not None:
                filter_removal_log[k] = reason
            del rows[k]
    elif composite_version == "hybrid" and min_comp_v2 > 0.0:
        # Distinct reason strings per which side of the OR actually fired (found
        # missing during Cluster 6's final review: both branches previously logged
        # the identical "min_composite_authenticity" string, making it impossible to
        # tell from filter_removal_log alone whether v1, v2, or both triggered a
        # given removal -- real analysis work this session had to re-derive this
        # indirectly from the raw composite scores instead of reading it directly).
        comp_low: Dict[str, str] = {}
        for k, row in rows.items():
            if not (row.cumulative_hard_reads >= min_reads_flag and _composite_eligible(row)):
                continue
            v1_low = row.composite_authenticity < min_comp_hard
            v2_low = row.composite_authenticity_v2 < min_comp_v2
            if v1_low and v2_low:
                comp_low[k] = "min_composite_authenticity_hybrid_both"
            elif v1_low:
                comp_low[k] = "min_composite_authenticity_hybrid_v1"
            elif v2_low:
                comp_low[k] = "min_composite_authenticity_hybrid_v2"
        hybrid_removed_by_sample: Dict[str, Set[str]] = defaultdict(set)
        for sample_id, taxid in comp_low:
            hybrid_removed_by_sample[sample_id].add(taxid)
        for sample_id, removed in hybrid_removed_by_sample.items():
            _cancel_orphaning_removals(sample_id, [removed])
        comp_low = {
            k: reason for k, reason in comp_low.items()
            if k[1] in hybrid_removed_by_sample[k[0]]
        }
        for k, reason in comp_low.items():
            if filter_removal_log is not None:
                filter_removal_log[k] = reason
            del rows[k]
    elif min_comp_hard > 0.0:
        comp_low_keys = [
            k for k, row in rows.items()
            if row.composite_authenticity < min_comp_hard
            and row.cumulative_hard_reads >= min_reads_flag
            and _composite_eligible(row)
        ]
        v1_removed_by_sample: Dict[str, Set[str]] = defaultdict(set)
        for sample_id, taxid in comp_low_keys:
            v1_removed_by_sample[sample_id].add(taxid)
        for sample_id, removed in v1_removed_by_sample.items():
            _cancel_orphaning_removals(sample_id, [removed])
        comp_low_keys = [k for k in comp_low_keys if k[1] in v1_removed_by_sample[k[0]]]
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
    # min_comp_v2's hybrid/hybrid_above_genus branches are the same class of gap, found by
    # independent adversarial review (2026-10-13): with min_composite_authenticity=0.0 the
    # v2 side can still del rows[k] on its own, so it must be listed here too.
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
        or (composite_version in ("hybrid", "hybrid_above_genus") and min_comp_v2 > 0.0)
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
                # A ghost whose direct reads were zeroed by windows_rank_promote_threshold
                # (windows_capped) is really being removed BY that soft filter -- it just
                # takes effect one step later, once this cleanup pass notices it has no
                # live descendant to justify keeping it as a passthrough node. Logging it
                # as "cascade_cleanup_orphaned_ancestor" (the genuine case: a genus node
                # orphaned because an UNRELATED filter removed its only child species)
                # would hide the real reason from anyone reading filter_removal_log.
                filter_removal_log[k] = (
                    "windows_rank_promote_threshold" if rows[k].windows_capped
                    else "cascade_cleanup_orphaned_ancestor"
                )
            del rows[k]
    # V2 roll-up target rule (rollup_to_direct_evidence_only, default OFF). The reads of a removed taxon
    # that had direct reads normally roll to its NEAREST surviving ancestor row. That row can be a pure
    # passthrough (no direct reads of its own: an aggregate/windows-capped row kept alive by a knife-edge
    # filter decision), and then tens of thousands of reads become that row's calls although nothing in
    # the data speaks for it. With this knob the target is the nearest surviving ancestor THAT HAS DIRECT
    # READS; the passthrough rows skipped on the way are removed (logged 'rollup_no_direct_evidence') so
    # the per-read resolution (read_fate.resolve_final_read_taxa, which only consults the removal log)
    # follows the same rule. Only passthrough rows that would actually receive rolled-up reads are removed;
    # if no ancestor of a removed taxon has direct reads the nearest survivor stays the target (unchanged).
    if _rollup_direct_only:
        _anchored = {k for k, row in rows.items() if row.direct_hard_reads > 0}
        _sinks: Set[Tuple[str, str]] = set()
        for _dk in _pre_filter_direct - set(rows):
            _sid, _tid = _dk
            _passed: List[Tuple[str, str]] = []
            _found = False
            for _anc in reversed(taxonomy.ancestors(_tid, include_self=False)):
                _ak = (_sid, _anc)
                if _ak not in rows:
                    continue
                if _ak in _anchored:
                    _found = True
                    break
                _passed.append(_ak)
            if _found:
                _sinks.update(_passed)
        for _sk in _sinks:
            if filter_removal_log is not None:
                filter_removal_log[_sk] = "rollup_no_direct_evidence"
            del rows[_sk]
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

    # blank_rate_ratio compares per-library-read rates so a shallow blank that is heavily
    # enriched per sequenced read is not mistaken for "clean" by the count-based
    # blank_fraction. Library size per sample is the same denominator used for
    # reads_per_million (user-supplied depth, else every read seen in that sample's
    # assignments); the blank side is pooled across all negative samples. If either
    # depth is unknown the ratio falls back to raw counts.
    _RATIO_CAP = 1e9
    _neg_depth_total = sum(
        (sample_depths.get(s) or _total_reads_per_sample.get(s, 0)) for s in negative_samples
    )
    for row in rows.values():
        neg = neg_by_tax.get(row.taxid, 0.0)
        row.negative_weighted_reads = neg
        row.is_negative_control = row.sample_id in negative_samples
        _row_depth = sample_depths.get(row.sample_id) or _total_reads_per_sample.get(row.sample_id, 0)
        denom = row.cumulative_weighted_reads + neg
        row.blank_fraction = neg / denom if denom > 0 else 0.0
        if neg > 0 and _neg_depth_total > 0 and _row_depth > 0:
            _neg_rate = neg / _neg_depth_total
            _row_rate = row.cumulative_weighted_reads / _row_depth
        else:
            _neg_rate = neg
            _row_rate = row.cumulative_weighted_reads
        if neg > 0 and negative_samples:
            row.blank_rate_ratio = (
                min(_neg_rate / _row_rate, _RATIO_CAP) if _row_rate > 0 else _RATIO_CAP
            )
        else:
            row.blank_rate_ratio = 0.0
        flags = []
        if neg > 0 and row.sample_id not in negative_samples:
            flags.append("negative_control_overlap")
        if row.conflicted_reads > 0:
            flags.append("conflicted_reads_present")
        if row.cumulative_hard_reads < min_reads_flag:
            flags.append("low_read_support")
        if row.evidence_reads > 0 and row.unique_references > 0 and row.best_reference_breadth == 0:
            flags.append("no_reference_length_for_breadth")
        # no_coordinate_evidence: a direct-bearing row (this taxon's OWN reads, not just
        # rolled-up descendant coverage) with ZERO alignment interval/coordinate data at
        # all -- e.g. its reads lacked qseq/sseq/sstart/send in the source BLAST output.
        # confidence_tier below caps these rows at MEDIUM: their apparent
        # stack_concentration==0.0 is a forced default from a zero-denominator division
        # (see TaxonSummary construction), not a real "uniformly spread" measurement, so
        # it must not be allowed to satisfy HIGH's stk<0.05 requirement.
        if row.direct_hard_reads > 0 and row.evidence_reads == 0:
            flags.append("no_coordinate_evidence")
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
    _ratio_reject = float(summary_cfg.get("blank_rate_ratio_reject", 3.0))
    _ratio_min_blank = float(summary_cfg.get("blank_rate_ratio_min_blank_reads", 3.0))
    _badges = {1: "★", 2: "●", 3: "◆", 4: "▲", 5: "○", 0: "✕"}
    _pch    = {1: 8,   2: 16,  3: 18,  4: 17,  5: 1,  0: 4}

    for row in rows.values():
        if row.sample_id in negative_samples:
            # Blank rows are not detections to be graded: give them the neutral
            # weakest-evidence tier (5) with its documented badge/symbol rather than the
            # dataclass defaults, which read as tier 0 "rejected" with an undocumented pch.
            row.authenticity_tier = 5
            row.authenticity_badge = _badges[5]
            row.authenticity_tier_pch = _pch[5]
            row.authenticity_tier_legacy = 5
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
        # eco_support itself does not use anc_and_self: it is looked up
        # most-specific-first and capped at genus, so a Mammalia/Bovidae row
        # cannot confer it (see _eco_support_from_regional()).
        row.eco_support = _eco_support_from_regional(row.taxid, taxonomy, regional_taxa, _eco_min_tier)
        # Annotation only (nothing below reads these two fields).
        if regional_taxa:
            _deciding = _regional_deciding_row(row.taxid, taxonomy, regional_taxa, _eco_min_tier)
            if _deciding is not None:
                row.plausibility_category = str(
                    _deciding.get("plausibility_category") or _deciding.get("category") or "")
                row.plausibility_review = plausibility_review_flag(_deciding)
                if row.plausibility_review:
                    row.flags = (row.flags + ";" if row.flags else "") + \
                        f"plaus_review:{row.plausibility_review}"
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
        flagged = (
            "user_contaminant" in row.flags
            or row.blank_fraction > 0.5
            or (
                _ratio_reject > 0
                and row.negative_weighted_reads >= _ratio_min_blank
                and row.blank_rate_ratio >= _ratio_reject
            )
        )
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
        # Evidence-tier recalibration (W11): the legacy tier is always kept for comparison;
        # when [authenticity] tier_scheme = "c5" (default) the display post-pass at the end
        # of this function (evidence_tier.annotate_evidence_tiers) replaces the tier fields.
        row.authenticity_tier_legacy = t
        row.tier_scheme = "legacy"
        row.tier_lines_met = n
        row.tier_lines_assessable = 7

    # ── Confidence tier ──────────────────────────────────────────────────────────
    # Summarises evidence quality in a 3-level label visible to end users.
    # HIGH: well-supported detection with genome-wide spread.
    # MEDIUM: moderate support, passes basic quality checks.
    # LOW: marginal support; present in output but treat with caution.
    #
    # Three structurally distinct "can't really measure this the normal way" rows
    # get special handling instead of (or in addition to) running the same rules
    # as a fully-measured row (Cluster 2d, round 2 fix):
    #   - an ANCESTOR-ONLY row (direct_hard_reads==0 AND evidence_reads==0, a true
    #     LCA-collapsed pass-through node with no coverage data of its own at
    #     all -- already exempt from the composite_authenticity gate, since its
    #     own defect is the tier label, not the score) inherits the best tier
    #     among its direct-bearing descendants rather than being scored itself;
    #   - a COORDINATE-FREE DIRECT row (direct_hard_reads>0 but evidence_reads==0,
    #     flagged no_coordinate_evidence above) is capped at MEDIUM, since its
    #     stack_concentration==0.0 is a forced zero-denominator default that would
    #     otherwise trivially satisfy HIGH's stk<0.05 check with no real measurement
    #     behind it;
    #   - a WINDOWS-CAPPED row (windows_capped==True: direct_hard_reads was
    #     zeroed by windows_rank_promote_threshold, but evidence_reads > 0 --
    #     it DOES have real coverage/stacking measurements of its own, it just
    #     no longer counts as "direct" for read-attribution purposes) is scored
    #     directly by the normal rules below, using its own honest
    #     cumulative_hard_reads/stack_concentration/mean_windows_per_ref/flags,
    #     and must NOT fall into the ancestor-only inheritance pass -- that pass
    #     is keyed on direct_hard_reads==0 alone, and would otherwise launder a
    #     row the pipeline's own SES/stacking detector just flagged as a likely
    #     stacking false positive (flags carry stacked_locus_warning/
    #     high_ses_warning/windows_rank_promoted) UP to its best descendant's
    #     tier -- confirmed on real data (taxid 337726, Xerinae, in a gargammel
    #     validation file): LOW under the honest direct scoring below is
    #     inverted to HIGH by naively treating windows_capped==True the same as
    #     a genuine ancestor-only row. No new tier string is introduced for any
    #     of the three cases.
    _TIER_RANK = {"HIGH": 2, "MEDIUM": 1, "LOW": 0}
    for key, row in rows.items():
        if row.direct_hard_reads == 0 and not row.windows_capped:
            # True ancestor-only rows get their tier from the inheritance pass
            # below. windows_capped rows fall through to real scoring, since
            # they carry genuine evidence_reads/coverage measurements despite
            # direct_hard_reads having been zeroed by rank promotion.
            continue
        reads = row.cumulative_hard_reads
        stk = row.stack_concentration
        mwin = row.mean_windows_per_ref
        warn_flags = {"stacked_locus_warning", "high_ses_warning", "low_read_support"}
        has_warning = bool(warn_flags & set(row.flags.split(";")) if row.flags else set())
        no_coord = row.evidence_reads == 0
        if (reads >= 10
                and stk < 0.05
                and mwin >= 5
                and not has_warning
                and not no_coord):
            row.confidence_tier = "HIGH"
        elif (reads >= 3
              and stk < 0.15
              and (no_coord or mwin >= 2)):
            row.confidence_tier = "MEDIUM"
        else:
            row.confidence_tier = "LOW"
    # Ancestor-only rows (direct_hard_reads==0 and NOT windows_capped -- see the
    # gate above) inherit the best (HIGH > MEDIUM > LOW) tier among their
    # direct-bearing DESCENDANTS -- searched via a memoized recursive walk of the
    # full TAXONOMY tree (not just rows.keys()), because a hard filter can delete
    # an intermediate taxon's row ENTIRELY (e.g. max_stack_concentration_filter_*
    # judging its own thin direct evidence as a stacking FP) while its own
    # cumulative-rollup descendants remain very much alive and well-supported.
    # Walking only `_node.children` and checking rows.get(child) directly stops
    # dead at a deleted intermediate taxon and never finds a HIGH-tier species
    # several ranks further down through it. Bypasses that same gap without
    # ever recursing the full taxonomy tree: see the O(rows x depth) forward
    # propagation below, which walks each ROW's own real ancestor chain (a
    # taxid with no row of its own is simply skipped as a chain hop -- its
    # own further ancestors are still reached, so it contributes nothing
    # itself but doesn't block anything below it either).
    #
    # Also handles a direct-bearing intermediate rank with genuinely thin
    # evidence of its own (e.g. a handful of reads LCA-called directly to a
    # genus, tier LOW) sitting directly above a well-supported species several
    # ranks further down: that node's own DISPLAYED tier stays its honest LOW
    # self-assessment (never silently upgraded by a strong descendant), but its
    # own ancestors still see past it to the real HIGH evidence below.
    #
    # A row with no direct-bearing descendant anywhere in its subtree falls back
    # to LOW.
    #
    # Performance (round-2 fix): the ORIGINAL implementation memoized a
    # recursive walk over `taxonomy.taxa[tid].children` starting from every
    # ancestor-only row -- since root/cellular-organisms are ancestor-only in
    # every real sample, this always walked the FULL unpruned NCBI taxonomy
    # (2.84M nodes in the shipped taxdb), independently measured by two
    # adversarial reviewers at ~1.5-3.8s and ~0.2-0.2GB PER SAMPLE. The
    # rewrite below is O(rows x taxonomy_depth) instead: for every
    # direct-bearing row (direct_hard_reads > 0 -- matches the ORIGINAL
    # function's own "does this row contribute its tier upward" check
    # unchanged; a windows_capped row has direct_hard_reads == 0 and is
    # itself scored directly above, so it neither needs nor offers
    # inheritance here, same as before this rewrite), walk its real
    # taxonomy.ancestors() chain (memoized internally by
    # Taxonomy._lineage_cache, so a shared-prefix chain is amortized further)
    # and record its tier as a candidate for every real ancestor along that
    # chain -- including ancestors that have no row of their own (a
    # hard-filtered-away gap taxon), exactly matching the old recursive
    # walk's gap-bypass semantics. Bounded by the rows actually present in
    # this sample (tens to low thousands) times real taxonomic depth (~40),
    # not the full reference taxonomy -- verified to produce byte-identical
    # confidence_tier/tier_inherited assignments to the old recursive walk on
    # real data (see round-2 fix log).
    for _sample in {_s for (_s, _t) in rows}:
        _sample_taxids = [t for (_s, t) in rows if _s == _sample]
        _best_seen: Dict[str, str] = {}
        for _tid in _sample_taxids:
            _row = rows[(_sample, _tid)]
            if _row.direct_hard_reads == 0:
                continue
            _tier = _row.confidence_tier
            for _anc in taxonomy.ancestors(_tid, include_self=False):
                _cur = _best_seen.get(_anc)
                if _cur is None or _TIER_RANK[_tier] > _TIER_RANK[_cur]:
                    _best_seen[_anc] = _tier

        for _tid in _sample_taxids:
            _row = rows[(_sample, _tid)]
            if _row.direct_hard_reads == 0 and not _row.windows_capped:
                _best = _best_seen.get(_tid)
                _row.confidence_tier = _best if _best is not None else "LOW"
                if _best is not None:
                    _row.flags = f"{_row.flags};tier_inherited" if _row.flags else "tier_inherited"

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

    # ── Unranked-node entropy-ceiling look-down, GUI parity (Cluster 4) ────────
    # Only when the same flag that gates the classifier's own look-down is on.
    # Walks DOWN the top_child_taxid chain just populated above (the per-sample
    # dominant-descendant lineage, an aggregate analogue of the live per-read
    # node_support chain RelicLCAClassifier._lookdown_rank walks) to the nearest
    # rank present in authenticity_spokes._ENTROPY_RANK_CEILING, for every row
    # whose own rank has no entry there. See TaxonSummary.unranked_effective_rank
    # for the full field contract.
    if _unranked_lookdown_enabled:
        for row in rows.values():
            # Scoped to genuinely UNranked rows only (mirrors
            # RelicLCAClassifier._is_unranked_rank's identical gate) -- a real,
            # named rank simply absent from _ENTROPY_RANK_CEILING (e.g.
            # superorder, which is NOT one of its keys) is a pre-existing,
            # deliberate scope boundary elsewhere in this module and stays at its
            # flat default here too, untouched by Cluster 4.
            if not _is_unranked_rank(row.rank):
                continue
            cur_tid = row.taxid
            seen_tids: Set[str] = {cur_tid}
            # Rescue budget, same semantics/clamp as
            # RelicLCAClassifier._apply_entropy_pullup's unranked_rescues_used:
            # cumulative per walk, never reset, counts every unranked node passed
            # through before a ranked-ceiling entry is found. Once exhausted, stop
            # WITHOUT setting unranked_effective_rank -- matches the classifier's
            # own "nothing left to check, stop here" fallback when its budget runs
            # out, so the GUI can never show a rank the live call never reached.
            unranked_rescues_used = 0
            for _ in range(40):  # taxonomy depth never remotely approaches this bound
                if unranked_rescues_used >= _unranked_lookdown_max_pullup_rescues:
                    break
                cur_row = rows.get((row.sample_id, cur_tid))
                nxt = cur_row.top_child_taxid if cur_row else ""
                if not nxt or nxt in seen_tids:
                    break
                seen_tids.add(nxt)
                nxt_row = rows.get((row.sample_id, nxt))
                nxt_rank_key = (
                    nxt_row.rank if nxt_row is not None else taxonomy.rank(nxt)
                ).strip().lower().replace(" ", "_")
                if nxt_rank_key in _ENTROPY_RANK_CEILING:
                    row.unranked_effective_rank = nxt_rank_key
                    break
                unranked_rescues_used += 1
                cur_tid = nxt

    if plausibility_audit_log is not None:
        for key, entry in _audit_pending.items():
            entry["suppressed"] = key not in rows
            plausibility_audit_log.append(entry)

    _final_rows = sorted(rows.values(), key=lambda r: (r.sample_id, -r.cumulative_weighted_reads, r.name))
    # Evidence tier scheme (display + output selection only; nothing above reads the tier).
    # Best-effort context here (alignment mode unknown at this point -> whole-read assumed);
    # cli.cmd_classify re-applies the same function with the run's real alignment mode.
    from .evidence_tier import annotate_evidence_tiers as _annotate_tiers, tier_scheme_from_config as _tier_scheme
    if _tier_scheme(config) != "legacy":
        _annotate_tiers(_final_rows, config=config, negative_samples=negative_samples,
                        sample_udg_treatment=sample_udg_treatment,
                        regional_provided=bool(regional_taxa), taxonomy=taxonomy)
    return _final_rows


def assignments_to_rows(assignments: List[ReadAssignment]) -> List[Dict[str, object]]:
    return [asdict(a) for a in assignments]


def summaries_to_rows(summaries: List[TaxonSummary]) -> List[Dict[str, object]]:
    return [asdict(s) for s in summaries]


