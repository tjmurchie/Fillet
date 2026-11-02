"""Organelle-reference coverage-deficit metric.

Motivation: a whole mitochondrial/plastid genome is a single, non-recombining,
maternally-inherited molecule -- but the existing stack metrics
(``coverage_gini``, ``stack_concentration``, ``n_covered_windows`` in
relic_lca.py) all treat "breadth across this reference's length" the same way
regardless of whether that reference is a small organelle genome or a
multi-gigabase nuclear chromosome with thousands of independent loci.

FIRST DESIGN (superseded, kept only in git history): count distinct hit-position
CLUSTERS via coordinate gap-merging, on the theory that more separate clusters
means more independent corroborating evidence. Found to be BACKWARDS when
tested against a real FP magnet vs. true positive pair (Dasycercus cristicauda
vs. Vombatus ursinus, both from Australia): a taxon with abundant genuine
coverage densely fills its whole reference with essentially no internal gaps,
so it merges into ONE giant cluster; a thin false-positive magnet restricted to
a couple of conserved motifs produces multiple small, well-separated clusters
purely because of how little of the reference it actually covers. Cluster
*count* alone does not discriminate -- it can invert.

CURRENT DESIGN: a coverage-deficit ratio, comparing OBSERVED breadth (in 50bp
bins, same convention already used by ``_interval_stats()`` in relic_lca.py) to
the breadth EXPECTED under a uniform-random placement of this taxon's own read
count. This normalizes for read-count directly (a taxon with 100 reads and one
with 100,000 reads are each judged against what THEIR OWN read count would
achieve by chance), instead of using the same fixed threshold for every taxon
regardless of how much evidence it has: for N reads landing independently and
uniformly at random into n_bins bins, the expected number of occupied bins is
``n_bins * (1 - exp(-N / n_bins))`` (the standard occupancy/"coupon collector"
approximation). A taxon whose reads are concentrated onto far fewer distinct
positions than this predicts is a strong, statistically-grounded signal of
conserved-locus-driven false-positive concentration (real content only at a few
narrow, cross-taxon-conserved motifs, near-zero everywhere else on the
molecule) rather than a genuine, if shallow, random sample of a truly present
organelle genome.

Example (Australia):
  Dasycercus cristicauda (known FP magnet): 1,209 reads / 342 bins ->
    expected ~332 occupied bins, observed 63 -> ratio 0.19 (correctly LOW).
  Vombatus ursinus (true positive, its own real mitogenome): 144,139 reads /
    340 bins -> expected ~340, observed ~339 -> ratio 0.997 (correctly HIGH).

Deliberately a REPORTING-ONLY metric for now (added to ``TaxonSummary`` but not
folded into ``composite_authenticity`` or any live per-read weighting) --
pending further validation against known TP/FP examples across more regions
before deciding how (or whether) to gate on it.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

from .io import _bare_accession

# 50bp bins, matching relic_lca.py's _interval_stats()/coverage_gini convention
# exactly, so this metric's "expected vs observed occupied bins" is directly
# comparable to (and reuses the same discretization as) the existing stack
# metrics -- not a new, incompatible granularity.
DEFAULT_BIN_WIDTH = 50

# Candidate weighting parameters below are explicitly NOT tuned against real
# data beyond the two motivating examples above -- placeholders pending fuller
# validation. floor mirrors the existing single-barcode-locus downweight
# (barcode_weight default 0.05): even a maximally-suspicious ratio (0.0)
# shouldn't be treated as literal zero evidence, matching how a known barcode
# locus is downweighted, not deleted.
DEFAULT_WEIGHT_FLOOR = 0.05


@dataclass
class OrganelleCoverageStats:
    """Per-taxon summary of how observed coverage of its organelle
    reference(s) compares to what a uniform-random placement of the same read
    count would produce -- computed purely from alignment coordinates + the
    reference's own length (no gene-name dependency, no cross-accession
    coordinate reconciliation needed -- see module docstring)."""

    organelle_reads: int = 0
    total_reads: int = 0
    # Read-count-weighted average of the per-accession observed/expected
    # occupied-bin ratio, across all of this taxon's organelle-tier reference
    # accessions. 1.0 (or the natural ceiling, since observed can exceed the
    # naive expectation under a real non-uniform-but-genuine distribution) =
    # coverage looks like a plausible random sample of the whole reference;
    # well below 1.0 = coverage is concentrated onto far fewer distinct
    # positions than chance predicts for this many reads.
    coverage_ratio: float = 1.0
    # accession -> (observed_bins, expected_bins, n_reads) for diagnostics.
    per_accession: Dict[str, Tuple[int, float, int]] = field(default_factory=dict)

    @property
    def organelle_read_fraction(self) -> float:
        return self.organelle_reads / self.total_reads if self.total_reads > 0 else 0.0

    @property
    def min_accession_ratio(self) -> float:
        """The WORST (lowest observed/expected) ratio among this taxon's
        organelle-reference accessions, as opposed to ``coverage_ratio``'s
        read-count-weighted average across them. A taxon with one dominant
        well-covered accession and one thin/patchy one can have a high
        weighted-average ratio that hides the patchy accession entirely --
        surfaced here for diagnostics, not currently used by any weight/gate
        calculation."""
        ratios = [o / e for (o, e, _n) in self.per_accession.values() if e > 0]
        return min(ratios) if ratios else self.coverage_ratio


def expected_occupied_bins(n_reads: int, n_bins: int) -> float:
    """Expected number of DISTINCT occupied bins if *n_reads* items land
    independently and uniformly at random into *n_bins* bins (standard
    occupancy-problem approximation: ``n_bins * (1 - exp(-n_reads / n_bins))``).
    """
    if n_bins <= 0 or n_reads <= 0:
        return 0.0
    x = n_reads / n_bins
    if x > 50:  # exp(-50) is negligible -- avoids relying on float precision
        return float(n_bins)
    return n_bins * (1 - math.exp(-x))


def _occupied_bins(intervals: List[Tuple[int, int]], bin_width: int) -> int:
    """Count distinct occupied bins, keyed by each interval's START position
    (matching relic_lca.py's ``_interval_stats()`` bins_50 convention exactly
    -- a read's bin identity is its start position, not its full span)."""
    return len({start // bin_width for start, _end in intervals})


def expected_max_bin_depth(n_reads: int, n_bins: int) -> float:
    """Expected value of the MAXIMUM per-bin count if *n_reads* items land
    independently and uniformly at random into *n_bins* bins (extreme-value
    approximation to the classic "balls into bins" maximum load).

    Uses the normal approximation to the Poisson tail: each bin's count is
    approximately Poisson(lambda) with lambda = n_reads / n_bins, and for
    n_bins i.i.d. draws the expected maximum concentrates near
    ``lambda + sqrt(2 * lambda * ln(n_bins))`` (the point where
    ``n_bins * P(X > lambda + t) ~= 1``). This is a coarse approximation for
    small lambda / small n_bins (the true discrete maximum is then dominated
    by boundary effects the continuous tail bound doesn't capture) -- accepted
    here because this feeds a reporting-only scale-free ratio
    (``relic_lca.py``'s ``depth_ratio``), not a hard classification threshold.
    """
    if n_bins <= 0 or n_reads <= 0:
        return 0.0
    if n_bins <= 1:
        return float(n_reads)
    lam = n_reads / n_bins
    return lam + math.sqrt(max(0.0, 2.0 * lam * math.log(n_bins)))


def compute_organelle_coverage_stats(
    coverage_for_taxon: Dict[str, List[Tuple[int, int, Optional[int]]]],
    organelle_index: Optional["object"],
    bin_width: int = DEFAULT_BIN_WIDTH,
) -> OrganelleCoverageStats:
    """Compute the organelle coverage-deficit stats for one taxon.

    *coverage_for_taxon*: ``{accession: [(start, end, slen_or_None), ...]}`` --
    the exact shape ``relic_lca.py``'s ``coverage[key]`` dict already
    accumulates for the existing ``_interval_stats()`` breadth/gini metrics
    (reused here, no new accumulation pass needed).
    *organelle_index*: an ``io.OrganelleRefIndex`` (or ``None`` -- returns a
    safe no-op result, since this is always safe to call even when no
    organelle sidecar exists for this DB).
    """
    total_reads = sum(len(v) for v in coverage_for_taxon.values())
    stats = OrganelleCoverageStats(total_reads=total_reads)
    if organelle_index is None:
        return stats

    weighted_ratio_sum = 0.0
    weighted_reads = 0
    for raw_accession, vals in coverage_for_taxon.items():
        # coverage_for_taxon is keyed by the hit's raw subject_id, which carries
        # the ">accession|taxid:NNN" header suffix -- but OrganelleRefIndex (like
        # BarcodeIndex) is keyed by the bare accession. MUST strip here or every
        # lookup misses and this metric silently no-ops on every real run (see
        # io._bare_accession's docstring; this is the same class of bug that hit
        # UniqWeight's index lookups).
        accession = _bare_accession(raw_accession)
        if not organelle_index.is_organelle(accession):
            continue
        n_reads = len(vals)
        stats.organelle_reads += n_reads
        ref_length = organelle_index.reference_length(accession) or None
        hit_slens = [s for _a, _b, s in vals if s]
        if hit_slens:
            ref_length = max(hit_slens)
        if not ref_length:
            # Can't compute an occupancy expectation without a reference
            # length -- skip this accession's contribution to the ratio
            # rather than guessing (still counted in organelle_reads above).
            continue
        n_bins = max(1, -(-ref_length // bin_width))  # ceil division
        observed = _occupied_bins([(a, b) for a, b, _s in vals], bin_width)
        expected = expected_occupied_bins(n_reads, n_bins)
        ratio = min(1.0, observed / expected) if expected > 0 else 1.0
        stats.per_accession[accession] = (observed, expected, n_reads)
        weighted_ratio_sum += ratio * n_reads
        weighted_reads += n_reads

    if weighted_reads > 0:
        stats.coverage_ratio = weighted_ratio_sum / weighted_reads
    return stats


# Multi-signal gate defaults, chosen against real ground-truth read
# categorizations (`*.simulation_reads.tsv` from `fillet score-simulation`)
# across Yukon/Patagonia/Australia test regions. The raw coverage_ratio ALONE
# (see ``organelle_locus_weight`` below) correlates with read depth more than
# with TP/FP status -- e.g. Yukon's own ground-truth ancestor chain
# (Sciuromorpha/Sciuridae, both 100% TP-derived reads) scores as low as the
# Australia FP magnet Dasycercus cristicauda. These 4 conditions, requiring
# ALL to agree, are the tightest combination that still catches every known
# real FP in this dataset (Dasycercus cristicauda AND Camelus dromedarius, a
# Patagonia FP where the true simulated camelid is Lama guanicoe/Vicugna
# vicugna) with ZERO false suppression of any real ground-truth call across
# all 3 regions' full simulated read sets (~1.58M ground-truth-labeled reads
# total):
#   - rank restricted to species/subspecies: an ancestor-rank LCA call
#     (family/order/clade/etc.) is already an honest admission of
#     uncertainty, not a specific misleading claim -- this alone protects
#     Yukon's Sciuridae/Sciuromorpha (real TP-derived, low ratio) and every
#     analogous broad clade call (Boreoeutheria, fabids, malvids, lamiids)
#     across all 3 regions.
#   - unique_references <= 5: protects genuinely well-referenced species
#     (Panthera onca has 10 refs, ratio 0.438 -- would be falsely flagged by
#     ratio/rank alone at a 0.5 threshold) while still reaching the real FPs
#     (Dasycercus: 3 refs, Camelus dromedarius: 2 refs).
#   - barcode_fraction < 0.6: distinguishes "not yet recognized by the
#     barcode/gene-naming system" (the actual naming gap this metric targets)
#     from "already correctly downweighted via barcode" (Nothofagus
#     antarctica, Empetrum rubrum -- both real Patagonia ground truth with
#     barcode_fraction == 1.0 -- would double-penalize a taxon the barcode
#     system already handles).
#   - coverage_ratio < 0.5: the actual coverage-deficit signal, only
#     evaluated among candidates that already passed the 3 gates above.
DEFAULT_MAX_REFERENCES = 5
DEFAULT_BARCODE_THRESHOLD = 0.6
DEFAULT_RATIO_THRESHOLD = 0.5
_SPECIES_LEVEL_RANKS = {"species", "subspecies"}

# Kingdoms plausibility.py actually generates GBIF/palaeo data for -- fungi is
# technically supported but not requested by default (taxa_groups defaults to
# ["animals","plants"] there) and known-sparse even when requested; every
# other kingdom (bacteria/archaea/viruses/algae/chromista/protists) is hard-
# skipped by plausibility.py's own _SKIP set. eco_support is FALSE BY
# CONSTRUCTION for those, never because the taxon was checked and found
# implausible -- so a direct eco-implausibility downweight must not fire for
# them (see eco_implausibility_weight's eco_checked parameter).
ECO_SUPPORT_CHECKED_KINGDOMS = frozenset({"animals", "plants"})
# Not zeroed, matching every other floor/weight in this module -- a
# moderate, not maximal, downweight: eco_support is one strong signal, not
# proof, and composite_authenticity/other filters still apply on top.
DEFAULT_ECO_IMPLAUSIBILITY_WEIGHT = 0.5


def organelle_gap_weight(
    stats: OrganelleCoverageStats,
    rank: str,
    unique_references: int,
    barcode_fraction: float,
    eco_support: bool = False,
    ratio_threshold: float = DEFAULT_RATIO_THRESHOLD,
    max_references: int = DEFAULT_MAX_REFERENCES,
    barcode_threshold: float = DEFAULT_BARCODE_THRESHOLD,
    floor: float = DEFAULT_WEIGHT_FLOOR,
) -> Tuple[float, bool]:
    """Multi-signal-gated candidate weight (STILL NOT applied to any live
    score) -- the redesign that addresses the raw ``coverage_ratio``'s
    depth confound (see module-level comment above and
    ``organelle_locus_weight`` below). Requires ALL of rank, reference
    count, barcode recognition, coverage ratio, AND ecological implausibility
    to independently agree before applying any downweight; if any one signal
    looks legitimate, the taxon is left untouched at 1.0. This directly
    guards against false negatives (suppressing a real call) relative to
    gating on ``coverage_ratio`` alone: a single noisy/confounded metric
    can't act by itself, so a truly present taxon only needs ONE of its five
    signals to look normal to stay fully trusted.

    *eco_support*: the SAME ``TaxonSummary.eco_support`` flag already
    computed from GBIF/palaeo regional-taxa data (``plausibility.py``) --
    True means this taxon (or an ancestor) is independently confirmed
    present in this sample's region/period. The original 4-signal gate
    (rank/references/barcode/ratio) alone wrongly suppresses several real
    ground-truth detections (e.g. Bison priscus, Dicrostonyx groenlandicus,
    Carex gibba) because those 4 signals all overlap between "genuinely rare
    real species" and "conserved-locus FP magnet" -- eco_support does NOT:
    across real taxa checked in Yukon/Patagonia/Australia, every confirmed
    ground truth taxon has eco_support=True and every confirmed FP has
    eco_support=False, a clean separation none of the other 4 signals
    achieve alone. Defaults to False (no regional-taxa data supplied) so
    existing callers without a plausibility table see unchanged behavior --
    this is strictly a narrowing addition, never a way to newly flag
    something the original 4 conditions wouldn't have.

    Returns ``(weight, gate_fired)`` -- ``gate_fired`` is ``False`` (weight
    always 1.0) whenever any gate condition isn't met, so callers/tests can
    distinguish "no organelle evidence" from "evidence present but the gap
    signature wasn't matched" without inspecting floating-point equality.
    """
    if stats.organelle_reads == 0:
        return 1.0, False
    if eco_support:
        return 1.0, False
    if rank not in _SPECIES_LEVEL_RANKS:
        return 1.0, False
    if unique_references > max_references:
        return 1.0, False
    if barcode_fraction >= barcode_threshold:
        return 1.0, False
    if stats.coverage_ratio >= ratio_threshold:
        return 1.0, False
    return max(floor, min(1.0, stats.coverage_ratio)), True


def eco_implausibility_weight(
    rank: str,
    eco_support: bool,
    eco_checked: bool,
    weight: float = DEFAULT_ECO_IMPLAUSIBILITY_WEIGHT,
) -> Tuple[float, bool]:
    """Direct ecological-implausibility downweight, independent of reference
    thinness/coverage entirely -- a separate, simpler mechanism from
    ``organelle_gap_weight`` above.

    Motivating case: *Bos gaurus* (gaur) absorbing *Bison priscus* (steppe
    bison) reads in real Yukon aDNA data. These two lineages have a real,
    documented hybridization/introgression history, so their sequences are
    genuinely similar at many loci -- no reference-count or coverage-based
    signal can separate them: Bos gaurus can have 5 references and
    best_reference_breadth=0.77, which looks perfectly healthy by every
    existing metric (composite_authenticity=0.49,
    direct_conflicted_fraction~0.02). Its best-hit references are also
    mostly partial-genome GenBank deposits (Tier 5 "gbl", not Tier 1
    organelle), so ``organelle_gap_weight`` above can't even evaluate it
    (requires ``organelle_reads > 0``).

    eco_support correctly separates this exact pair: Bison priscus
    eco_support=True (real Pleistocene Beringian fauna), Bos gaurus
    eco_support=False (Southeast Asian species, no business in Yukon) --
    but eco_support was previously wired only as an EXEMPTION inside
    organelle_gap_weight (True bypasses that gate; False never itself
    penalizes anything). This function makes eco_support an active, direct
    downweight input instead, decoupled from reference evidence entirely.

    *eco_checked*: True only when this taxon's KINGDOM has real ecological-
    plausibility data coverage at all (see ``ECO_SUPPORT_CHECKED_KINGDOMS``
    above -- animals/plants; plausibility.py's own ``_SKIP`` set hard-
    excludes bacteria/archaea/viruses/algae/chromista, and fungi isn't
    requested by default even though technically supported). Without this
    gate, every never-checked taxon in an unsupported kingdom would look
    identical to a checked-and-implausible one (both eco_support=False) and
    get penalized for a data-coverage gap, not a real implausibility finding
    -- exactly the over-suppression risk that motivated adding this
    parameter rather than gating on eco_support alone.

    Returns ``(weight, gate_fired)`` matching organelle_gap_weight's
    convention. Weight is a moderate, not maximal, downweight (default 0.5,
    not floored to near-zero like the coverage-deficit gate) -- this is one
    strong signal among several composite_authenticity inputs, not proof.
    """
    if not eco_checked:
        return 1.0, False
    if eco_support:
        return 1.0, False
    if rank not in _SPECIES_LEVEL_RANKS:
        return 1.0, False
    return weight, True


def organelle_locus_weight(
    stats: OrganelleCoverageStats,
    floor: float = DEFAULT_WEIGHT_FLOOR,
) -> float:
    """Candidate (NOT yet applied to any live score) weight in [floor, 1] for
    how much a taxon's organelle-reference evidence should be trusted, based
    on how its observed coverage compares to a uniform-random-placement
    expectation for its own read count.

    WARNING: correlates with READ DEPTH more than with TP/FP status on its
    own -- e.g. a real ground-truth ancestor-rank call can score as low as a
    genuine FP magnet at comparable read counts. Kept here for
    reporting/diagnostic comparison; prefer ``organelle_gap_weight`` for
    anything resembling a live decision.

    Returns 1.0 (no adjustment at all) when the taxon has no organelle-tier
    reference hits, so this is always safe to compute and report even before
    a validated threshold/formula is agreed -- purely informational until
    wired into an actual filter.
    """
    if stats.organelle_reads == 0:
        return 1.0
    return max(floor, min(1.0, stats.coverage_ratio))
