"""Ground-truth parsing and severity-graded scoring for ``--simulation`` mode.

ART/gargammel-simulated reads embed their true source reference accession
directly in the read header (``<accession>:<strand>:<start>:<end>:<frag>/<mate>``,
e.g. ``NC_059785.1:-:10590:10641:51e-2/1``). This module:

1. Recovers each read's true source taxon by parsing that header and resolving
   the accession to a taxid via the same NT accession index UniqWeight already
   uses (:mod:`fillet.builddb`'s ``build_nt_accession_index``/
   ``load_nt_accession_index``) — see :func:`build_ground_truth_from_reads`.
2. Grades Fillet's own per-read call against that known truth using the same
   lineage-distance math already validated in
   ``Comparisons/alpha-comparisons/taxonomic_accuracy_score.py``, generalized
   from "closest of a whole scenario's simulated taxa" to "the read's own
   single known true taxon" — see :func:`categorize_call`.
3. Buckets every call into one of 7 severity categories (the unified scheme
   from ``project_fp_categorization_revision.md``): TP-exact, TP-conservative
   (true taxon is below species rank and the call correctly stops at its
   parent species -- functionally a true positive, kept as its own bucket
   rather than folded into TP-exact or pTP), near-TP, pTP (conservative
   ancestor), FP-moderate, FP-severe, or unclassified.

No Qt dependency — fully testable without a display, matching the pattern
already used by community_engine.py.
"""
from __future__ import annotations

import csv
import gzip
import re
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Dict, FrozenSet, Iterable, Iterator, List, Optional, Sequence, Set, Tuple

from .io import open_text
from .taxonomy import AmbiguousNameError, Taxonomy


# ── Category vocabulary ─────────────────────────────────────────────────────

class SimCategory(str, Enum):
    """Severity-graded outcome of one read's call vs. its known true source.

    Ordered roughly best-to-worst; string values match the vocabulary in
    ``project_fp_categorization_revision.md`` so output files read the same
    as that plan's own language.
    """

    TP_EXACT = "TP_exact"
    # True taxon is below species rank (subspecies/strain/serotype/etc.) and
    # Fillet's call correctly resolves to its immediate parent species --
    # functionally a true positive (the organism was correctly identified;
    # nothing below species rank is realistically resolvable from short aDNA
    # reads anyway), but kept distinct from TP_EXACT/PTP for reporting
    # granularity (Tyler, 2026-07-15).
    TP_CONSERVATIVE = "TP_conservative"
    NEAR_TP = "near_TP"
    PTP = "pTP"
    FP_MODERATE = "FP_moderate"
    FP_SEVERE = "FP_severe"
    UNCLASSIFIED = "unclassified"
    # A read correctly recognized as a PCR duplicate and dropped before
    # classification ever had a chance to run on it -- a good outcome, not a
    # lost simulated read. Distinct from UNCLASSIFIED, which means the read
    # DID reach classification (or was never a duplicate) but got no confident
    # call. Only produced when the caller supplies dedup_dropped_ids to
    # score_reads()/score_simulation(); without it, dedup-dropped reads fall
    # into UNCLASSIFIED same as before (backward compatible).
    TN = "TN"


# Categories that should read as "green" (correct) in the GUI colour mode —
# exposed here so tree_graphics.py/main_window.py don't have to duplicate the
# TP/ancestor grouping logic when they add the "Simulation" colour-by mode.
TP_LIKE_CATEGORIES = frozenset({SimCategory.TP_EXACT, SimCategory.TP_CONSERVATIVE, SimCategory.PTP})

_NEAR_TP_RANKS = frozenset({"genus", "subgenus", "species group", "species subgroup"})
# Ranks between genus and class in NCBI's actual taxonomy -- not just the 3
# classic Linnean names. A sister-branch call whose LCA lands on one of these
# (e.g. two sloth genera sharing suborder Folivora, or two bovid/cervid genera
# sharing subfamily/infraorder ranks) is a comparably close relationship to a
# family/order-rank LCA and was previously mis-bucketed all the way down to
# FP_SEVERE purely because its LCA's rank string wasn't one of the 3 exact
# names checked -- confirmed via a live audit of Phase 10 data: Mylodon
# darwinii vs Bradypus (LCA=Folivora, rank=suborder) scored continuous
# recall=0.89/tas=0.81 (a clearly "moderate" result) yet was bucketed
# FP_SEVERE, the worst category, purely from this gap. See
# project_fp_categorization_revision.md / the 2026-07-16 Phase 10 FP audit.
_MODERATE_RANKS = frozenset({
    "family", "order", "class",
    "subfamily", "superfamily", "tribe", "subtribe",
    "suborder", "infraorder", "superorder", "parvorder",
    "subclass", "infraclass", "superclass", "cohort", "subcohort",
})
# Everything else (phylum/kingdom/domain/superkingdom, or no shared rank at
# all) is FP_SEVERE. Unranked "clade"/"no rank" LCAs are handled separately
# in categorize_call() via _UNRANKED_MODERATE_TAS_FLOOR below -- no single
# rank-name-allowlist addition can cover them, since the SAME "clade" string
# spans everything from a several-order botanical subclade ("fabids") to a
# near-kingdom-scale split ("Eutheria"/"Mesangiospermae").

# Calibration anchor for unranked "clade"/"no rank" LCA calls in
# categorize_call(): the median tas of real sister-branch calls whose LCA is
# the current broadest-accepted _MODERATE_RANKS tier ("class"), from a live
# audit against Patagonia + Australia Phase 11 simulation data (n=2,249).
# An unranked-LCA call scoring at or above this is graded no more harshly
# than a currently-accepted class-rank call scoring the same -- confirmed via
# that same audit that unranked-LCA reads had a HIGHER median tas (0.562,
# n=31,214+362) than the "class" tier itself (0.200), proof the two were
# miscalibrated relative to each other, not merely under-covered by a
# missing rank name. 2026-07-30 finding.
_UNRANKED_MODERATE_TAS_FLOOR = 0.20


# ── Known taxonomic-equivalence groups ──────────────────────────────────────
# Some pairs of NCBI taxa should NOT be graded by raw lineage distance at all,
# even though today's _NEAR_TP_RANKS/_MODERATE_RANKS rules above are the right
# default for everything else. Two distinct kinds of case populate the table
# below -- both are checked through the SAME mechanism (one lookup, one code
# path in categorize_call()), but every entry must carry an explicit
# ``reason_category`` tag so the two concepts are never conflated in code,
# config, or reporting:
#
# - REASON_TAXONOMIC_INSTABILITY: real, ongoing disagreement in the current
#   literature about whether two named NCBI taxa are the same organism -- an
#   unmerged genus split, a formal NCBI "incertae sedis" quarantine
#   placement, etc. NCBI's graph may not even place the two nodes near each
#   other (different genera/families), but that distance reflects a stale or
#   unresolved NAMING problem, not a real classifier mistake.
# - REASON_ACCEPTED_SISTER_SPECIES: both taxa are ordinary, stable,
#   unambiguous NCBI nodes -- no synonym flag, no incertae-sedis placement,
#   nothing wrong with the taxonomy itself. They just look alike enough at
#   the sequence level (shared conserved loci, incomplete lineage sorting,
#   recent divergence) that cross-calls between them are expected and
#   shouldn't be punished at full severity. Do NOT relabel an entry of this
#   kind as REASON_TAXONOMIC_INSTABILITY just because it lives in the same
#   table -- the two are factually different situations.
#
# This lives as a plain in-code tuple (matching the _NEAR_TP_RANKS/
# _MODERATE_RANKS pattern above and the codebase's stdlib-only philosophy)
# rather than an external TSV/JSON: the list is short, each entry needs a
# researched, citable justification that belongs in a code comment right next
# to the data (not a bare row in a spreadsheet), and it's edited by
# developers doing taxonomy research, not by non-developer curators -- there
# is no concrete reason yet to pay the extra indirection of a file format,
# loader, and schema. Revisit as a data file only if this list grows into the
# dozens/hundreds or needs to be edited by someone without repo access.
REASON_TAXONOMIC_INSTABILITY = "taxonomic_instability"
REASON_ACCEPTED_SISTER_SPECIES = "accepted_sister_species_similarity"
_REASON_CATEGORIES = frozenset({REASON_TAXONOMIC_INSTABILITY, REASON_ACCEPTED_SISTER_SPECIES})


@dataclass(frozen=True)
class TaxonomicEquivalence:
    """One group of taxa whose cross-calls are graded by ``relaxed_category``
    instead of raw NCBI-lineage rank distance.

    ``members`` should list whichever rank actually carries the ambiguity
    (a genus taxid for a genus-level split, a species taxid for a species-
    complex/incertae-sedis case, etc.) -- matching in ``categorize_call()``
    walks each side's FULL ancestor lineage, so a call landing on a
    descendant (e.g. a named strain under a listed genus) still matches even
    though its own taxid isn't listed here.

    A cross-call between two DIFFERENT members of the same group is graded
    as ``relaxed_category`` outright, replacing whatever the raw rank-distance
    rule would have produced (which may be FP_severe, since taxonomic-
    instability pairs often don't share a low-rank LCA at all).
    """

    members: FrozenSet[str]
    reason_category: str
    reason: str
    relaxed_category: SimCategory

    def __post_init__(self) -> None:
        if self.reason_category not in _REASON_CATEGORIES:
            raise ValueError(
                f"unknown reason_category {self.reason_category!r}; must be one of "
                f"{sorted(_REASON_CATEGORIES)}"
            )
        if len(self.members) < 2:
            raise ValueError("a TaxonomicEquivalence needs at least 2 members to be meaningful")


TAXONOMIC_EQUIVALENCES: Tuple[TaxonomicEquivalence, ...] = (
    TaxonomicEquivalence(
        members=frozenset({"77021", "244599"}),  # genus Cylindrospermopsis / genus Raphidiopsis
        reason_category=REASON_TAXONOMIC_INSTABILITY,
        reason=(
            "genus reclassification, not yet reflected in NCBI merge -- many "
            "former Cylindrospermopsis raciborskii strains have been "
            "reclassified to Raphidiopsis in current cyanobacteria literature, "
            "but NCBI taxonomy has not merged the two genus nodes (both "
            "independently valid `scientific name` entries in names.dmp, "
            "neither flagged as a synonym of the other; confirmed via nodes.dmp "
            "both are rank=genus siblings under family Aphanizomenonaceae, "
            "taxid 1892259)."
        ),
        relaxed_category=SimCategory.NEAR_TP,
    ),
    TaxonomicEquivalence(
        members=frozenset({"1542494", "9796", "1114792"}),  # E. lambei / E. caballus / E. ferus
        reason_category=REASON_TAXONOMIC_INSTABILITY,
        reason=(
            "NCBI incertae sedis placement -- unresolved species complex. "
            "Confirmed via nodes.dmp: Equus lambei's (taxid 1542494) parent is "
            "taxid 1225529, named `Equus incertae sedis` (rank \"no rank\") -- a "
            "formal NCBI quarantine placement for genuinely unresolved "
            "taxonomic status -- whereas E. caballus (9796) and E. ferus "
            "(1114792) attach directly to genus Equus (9789) as ordinary "
            "species. Ancient/subfossil equid sequences are commonly deposited "
            "in NT under the modern species name (caballus) rather than lambei "
            "even when they may represent lambei-like populations."
        ),
        relaxed_category=SimCategory.NEAR_TP,
    ),
    TaxonomicEquivalence(
        members=frozenset({"9999", "37591"}),  # Urocitellus parryii / U. richardsonii
        reason_category=REASON_ACCEPTED_SISTER_SPECIES,
        reason=(
            "accepted sister-species similarity (see "
            "feedback_urocitellus_richardsonii.md), NOT a taxonomic-instability "
            "case -- confirmed both are ordinary, stable species nodes sharing "
            "genus parent Urocitellus (taxid 1141645), with no synonym or "
            "incertae-sedis flag anywhere in NCBI taxonomy. Cross-hits between "
            "the two are expected, accepted, real biological sister-species "
            "similarity, not a naming/classification problem -- do not "
            "conflate with the REASON_TAXONOMIC_INSTABILITY entries above."
        ),
        relaxed_category=SimCategory.NEAR_TP,
    ),
)


def _match_taxonomic_equivalence(
    true_taxid: str,
    called_taxid: str,
    true_lineage: Set[str],
    called_lineage: Set[str],
) -> Optional[TaxonomicEquivalence]:
    """Return the first equivalence group covering *true_taxid* vs *called_taxid*.

    Matches via each side's full ancestor lineage (not just the bare taxid),
    so a call landing on a descendant of a listed member (e.g. a species
    under a listed genus) still matches. Only fires when the two sides land
    on DIFFERENT members of the same group -- a call landing on the true
    taxon itself, or on its own descendant/ancestor within the same member,
    is already handled correctly upstream and doesn't need relaxing.
    """
    if true_taxid == called_taxid:
        return None
    for equivalence in TAXONOMIC_EQUIVALENCES:
        true_hit = equivalence.members & true_lineage
        called_hit = equivalence.members & called_lineage
        if true_hit and called_hit and true_hit != called_hit:
            return equivalence
    return None


# ── Read-header ground-truth parsing ────────────────────────────────────────

# ART/gargammel convention: "<accession>:<strand>:<start>:<end>:<frag_id>/<mate>".
# The accession itself may contain internal dots (version suffix, e.g. "NC_059785.1")
# but never a colon, so "everything before the first colon" is unambiguous.
_ACCESSION_RE = re.compile(r"^([^:\s]+):")


def parse_accession_from_read_id(read_id: str) -> Optional[str]:
    """Extract the source accession from an ART/gargammel-style read ID.

    Returns ``None`` if *read_id* doesn't match this convention (e.g. real,
    non-simulated data, or a different simulator's header format) — callers
    must not treat a ``None`` as "resolved to no taxon", it means "this read
    ID carries no recoverable ground truth at all".
    """
    m = _ACCESSION_RE.match(read_id)
    return m.group(1) if m else None


def _detect_seq_format(path: str | Path) -> str:
    with open_text(path) as fh:
        first = fh.readline()
    if first.startswith(">"):
        return "fasta"
    if first.startswith("@"):
        return "fastq"
    raise ValueError(
        f"{path}: not a recognized FASTA/FASTQ file (first line: {first[:80]!r})"
    )


def iter_read_ids(path: str | Path) -> Iterator[str]:
    """Yield each read's ID (first whitespace-delimited header token) from a
    FASTA or FASTQ file (gzip-transparent, auto-detected format).

    Streams line-by-line rather than loading records into memory — simulated
    input files can be many millions of reads.
    """
    fmt = _detect_seq_format(path)
    with open_text(path) as fh:
        if fmt == "fasta":
            for line in fh:
                if line.startswith(">"):
                    yield line[1:].rstrip("\n").split()[0]
        else:
            for i, line in enumerate(fh):
                if i % 4 == 0:
                    if not line.startswith("@"):
                        raise ValueError(
                            f"{path}: expected a FASTQ header at record {i // 4} "
                            f"but got: {line[:80]!r} — file may be truncated or malformed"
                        )
                    yield line[1:].rstrip("\n").split()[0]


def resolve_accessions_to_taxid(
    accessions: Iterable[str],
    nt_accession_index_path: str | Path,
) -> Dict[str, str]:
    """Resolve reference accessions to their NCBI taxid via the NT accession
    index (the same gzip TSV ``accession\\ttaxid\\tlength\\ttitle`` format
    UniqWeight's reference lookups already use).

    Streams the index (it can have tens of millions of rows) rather than
    loading it fully into memory, and stops as soon as every requested
    accession is resolved. Tries an exact match first, then a version-stripped
    ("NC_059785" vs "NC_059785.1") fallback, since simulated-read headers and
    the index don't always agree on whether a version suffix is present.
    """
    wanted = {a for a in accessions if a}
    if not wanted:
        return {}
    wanted_bare = {a.split(".", 1)[0]: a for a in wanted}
    resolved: Dict[str, str] = {}

    with gzip.open(str(nt_accession_index_path), "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            acc, _, rest = line.partition("\t")
            if not acc:
                continue
            orig = None
            if acc in wanted:
                orig = acc
            else:
                bare = acc.split(".", 1)[0]
                orig = wanted_bare.get(bare)
            if orig is not None and orig not in resolved:
                taxid, _, _ = rest.partition("\t")
                if taxid:
                    resolved[orig] = taxid
                    wanted.discard(orig)
            if not wanted:
                break
    return resolved


# ── Ground-truth manifest (offline, index-independent resolution) ──────────

# Header aliases (matched case-insensitively) recognized when auto-detecting
# a ground-truth manifest's columns. The "accession"/"spp"/"taxid" literal
# names match an existing real-world manifest (a simulation panel's own
# provenance CSV) with no reformatting required.
_MANIFEST_ACCESSION_ALIASES = frozenset({
    "accession", "acc", "accession.version", "accver", "sequence_id", "seqid", "seq_id",
})
_MANIFEST_TAXID_ALIASES = frozenset({
    "taxid", "tax_id", "taxonomy_id", "ncbi_taxid", "taxonid",
})
_MANIFEST_SPECIES_ALIASES = frozenset({
    "spp", "species", "name", "scientific_name", "sci_name", "organism", "taxon", "taxon_name",
})


@dataclass
class GroundTruthManifest:
    """A loaded ground-truth manifest: per-accession (taxid, species_name)
    pairs, dual-keyed by full and version-stripped accession (mirrors
    resolve_accessions_to_taxid's own version-tolerant matching)."""
    entries: Dict[str, Tuple[Optional[str], Optional[str]]] = field(default_factory=dict)


def load_ground_truth_manifest(path: str | Path) -> GroundTruthManifest:
    """Load a ground-truth manifest (CSV or TSV) mapping simulated-read
    accessions to their true taxid and/or species name -- an offline,
    index-independent alternative to nt_accession_index.tsv.gz for when a
    simulation's original reference accessions have since fallen out of the
    current NT snapshot (e.g. WGS-contig accessions fetched directly from
    NCBI at simulation-build time, before the reference database was last
    refreshed). Column names are matched case-insensitively against a small
    alias set, so e.g. a CSV with literal headers "accession,spp,taxid" is
    read as-is with no reformatting.

    Fails loud (ValueError) on: no accession column found; more than one
    column matching the same role (ambiguous header); neither a taxid nor a
    species-name column found; a row with no accession value; a row with an
    accession but neither a taxid nor a species name.
    """
    path = Path(path)
    with open_text(path) as fh:
        text = fh.read()
    if not text.strip():
        raise ValueError(f"{path}: empty ground-truth manifest file")
    lines = text.splitlines()
    # A ".csv"-named file with tab-delimited content (or the reverse) is
    # sniffed from the header line rather than trusted blindly from the
    # extension alone.
    delimiter = "\t" if path.suffix.lower() in (".tsv", ".tab") else ","
    if "\t" in lines[0] and delimiter == ",":
        delimiter = "\t"
    reader = csv.DictReader(lines, delimiter=delimiter)
    if not reader.fieldnames:
        raise ValueError(f"{path}: no header row found")

    def _find_role(aliases: frozenset) -> Optional[str]:
        matches = [h for h in reader.fieldnames if h.strip().lower() in aliases]
        if len(matches) > 1:
            raise ValueError(
                f"{path}: ambiguous header -- columns {matches} all match the same role"
            )
        return matches[0] if matches else None

    acc_col = _find_role(_MANIFEST_ACCESSION_ALIASES)
    if acc_col is None:
        raise ValueError(
            f"{path}: no accession column found (looked for one of "
            f"{sorted(_MANIFEST_ACCESSION_ALIASES)} in header {reader.fieldnames})"
        )
    taxid_col = _find_role(_MANIFEST_TAXID_ALIASES)
    species_col = _find_role(_MANIFEST_SPECIES_ALIASES)
    if taxid_col is None and species_col is None:
        raise ValueError(
            f"{path}: neither a taxid nor a species-name column found in header "
            f"{reader.fieldnames} -- need at least one to resolve ground truth"
        )

    manifest = GroundTruthManifest()
    for lineno, row in enumerate(reader, start=2):  # header is line 1
        acc = (row.get(acc_col) or "").strip()
        if not acc:
            raise ValueError(f"{path}:{lineno}: row has no accession value")
        taxid = (row.get(taxid_col) or "").strip() if taxid_col else ""
        species = (row.get(species_col) or "").strip() if species_col else ""
        if not taxid and not species:
            raise ValueError(
                f"{path}:{lineno}: accession {acc!r} has neither a taxid nor a "
                f"species name -- cannot resolve ground truth for this row"
            )
        pair = (taxid or None, species or None)
        manifest.entries[acc] = pair
        manifest.entries.setdefault(acc.split(".", 1)[0], pair)
    return manifest


def resolve_accessions_via_manifest(
    accessions: Iterable[str],
    manifest: GroundTruthManifest,
    taxonomy: Optional[Taxonomy] = None,
) -> Dict[str, str]:
    """Resolve accessions to taxids via a loaded ground-truth manifest.

    For each accession: use the manifest's own taxid directly if present
    (and, when *taxonomy* is supplied, still a real taxid in it -- guards
    against a manifest taxid merged/deleted in a newer taxonomy dump); else
    fall back to resolving the manifest's species name via
    ``Taxonomy.name_to_taxid()`` (requires *taxonomy*). An accession absent
    from the manifest, or one that can't be resolved either way, is simply
    omitted from the result (same contract as ``resolve_accessions_to_taxid``).

    Ambiguous species-name matches are collected across the whole call and
    raised together as one ``ValueError`` at the end (not on the first hit),
    so a large manifest reports every problem name at once.
    """
    resolved: Dict[str, str] = {}
    ambiguous: Dict[str, List[str]] = {}
    for acc in accessions:
        pair = manifest.entries.get(acc) or manifest.entries.get(acc.split(".", 1)[0])
        if pair is None:
            continue
        taxid, species = pair
        if taxid and (taxonomy is None or taxonomy.exists(taxid)):
            resolved[acc] = taxid
            continue
        if species and taxonomy is not None:
            try:
                name_taxid = taxonomy.name_to_taxid(species)
            except AmbiguousNameError as exc:
                ambiguous[species] = exc.candidate_taxids
                continue
            if name_taxid:
                resolved[acc] = name_taxid
    if ambiguous:
        details = "; ".join(f"{name!r} -> {cands}" for name, cands in sorted(ambiguous.items()))
        raise ValueError(
            f"ground-truth manifest: {len(ambiguous)} species name(s) resolved "
            f"ambiguously via taxonomy and could not be used: {details}"
        )
    return resolved


def _ground_truth_from_read_accessions(
    read_accessions: Dict[str, str],
    nt_accession_index_path: Optional[str | Path],
    min_resolution_fraction: float,
    source_desc: str,
    manifest_path: Optional[str | Path] = None,
    taxonomy: Optional[Taxonomy] = None,
) -> Dict[str, str]:
    """Shared resolve + fail-loud-check step for both ground-truth builders below.

    Tries the NT accession index first (fast, exact match for still-current
    accessions), then resolves any remaining unresolved accessions via a
    ground-truth manifest if one is supplied, and checks the resolution
    threshold against the union of both. At least one of
    *nt_accession_index_path*/*manifest_path* must be given.
    """
    if not read_accessions:
        raise ValueError(
            f"{source_desc}: no read headers matched the ART/gargammel simulated-read "
            f"header convention ('<accession>:<strand>:<start>:<end>:.../<mate>') — "
            f"--simulation mode requires reads simulated in this format."
        )
    if not nt_accession_index_path and not manifest_path:
        raise ValueError(
            f"{source_desc}: no ground-truth resolution source supplied -- need at "
            f"least one of an NT accession index or a ground-truth manifest."
        )

    unique_accessions = set(read_accessions.values())
    acc_to_taxid: Dict[str, str] = {}
    sources_tried: List[str] = []
    if nt_accession_index_path:
        acc_to_taxid.update(resolve_accessions_to_taxid(unique_accessions, nt_accession_index_path))
        sources_tried.append(f"NT index ({nt_accession_index_path})")
    if manifest_path:
        remaining = unique_accessions - set(acc_to_taxid)
        if remaining:
            manifest = load_ground_truth_manifest(manifest_path)
            acc_to_taxid.update(resolve_accessions_via_manifest(remaining, manifest, taxonomy))
        sources_tried.append(f"manifest ({manifest_path})")

    resolved_fraction = len(acc_to_taxid) / len(unique_accessions)
    if resolved_fraction < min_resolution_fraction:
        raise ValueError(
            f"{source_desc}: only {len(acc_to_taxid)}/{len(unique_accessions)} "
            f"({resolved_fraction:.0%}) of read-header accessions resolved to a taxid "
            f"via {' + '.join(sources_tried)} — refusing to build ground truth from a "
            f"mostly-unresolved accession set. Check the accession index/manifest is "
            f"current and covers these references."
        )

    return {
        read_id: acc_to_taxid[acc]
        for read_id, acc in read_accessions.items()
        if acc in acc_to_taxid
    }


def build_ground_truth_from_reads(
    query_path: str | Path,
    nt_accession_index_path: Optional[str | Path] = None,
    min_resolution_fraction: float = 0.5,
    manifest_path: Optional[str | Path] = None,
    taxonomy: Optional[Taxonomy] = None,
) -> Dict[str, str]:
    """Parse every read ID in *query_path* (a FASTA/FASTQ file) and resolve it
    to a true taxid.

    Returns ``{read_id: true_taxid}``. Use this when ground truth is needed
    for reads that never reached classification at all (e.g. PCR-duplicate
    removal) -- it re-reads the original input file rather than relying on
    already-classified read IDs. If every read of interest already has a
    classification outcome, prefer :func:`build_ground_truth_from_read_ids`
    instead, which needs no extra file I/O.

    Raises ``ValueError`` (fails loud, not silent — matching this project's
    own hard-won UniqWeight lesson: a ground-truth/weighting feature that
    silently produces near-empty or wrong data is worse than one that refuses
    to run) if no header matches the ART/gargammel accession convention at
    all, if neither *nt_accession_index_path* nor *manifest_path* is given,
    or if fewer than *min_resolution_fraction* of the accessions found
    resolve to a taxid via whichever source(s) are supplied.
    """
    read_accessions: Dict[str, str] = {}
    for read_id in iter_read_ids(query_path):
        acc = parse_accession_from_read_id(read_id)
        if acc:
            read_accessions[read_id] = acc
    return _ground_truth_from_read_accessions(
        read_accessions, nt_accession_index_path, min_resolution_fraction, str(query_path),
        manifest_path=manifest_path, taxonomy=taxonomy,
    )


def build_ground_truth_from_read_ids(
    read_ids: Iterable[str],
    nt_accession_index_path: Optional[str | Path] = None,
    min_resolution_fraction: float = 0.5,
    manifest_path: Optional[str | Path] = None,
    taxonomy: Optional[Taxonomy] = None,
) -> Dict[str, str]:
    """Resolve ground truth directly from already-known read IDs (e.g. the
    ``read_id`` field of Fillet's own ``ReadAssignment`` records), with no
    file I/O.

    A simulated read's ID is preserved verbatim from its original FASTQ/FASTA
    header all the way through preprocessing, alignment, and classification
    (confirmed: ``fastq_to_fasta``'s header parsing keeps the first
    whitespace-delimited token unchanged) — so once reads are already loaded
    for classification, there is no need to re-read the original input file
    just to recover ground truth. This is the entry point ``--simulation``
    mode uses inline during a normal pipeline run; :func:`build_ground_truth_from_reads`
    (file-based) is for scoring reads that never reached classification at all.

    *manifest_path*/*taxonomy*: optional ground-truth manifest fallback (see
    :func:`load_ground_truth_manifest`) for accessions the NT index doesn't
    cover. At least one of *nt_accession_index_path*/*manifest_path* must be
    given.
    """
    read_accessions: Dict[str, str] = {}
    for read_id in read_ids:
        acc = parse_accession_from_read_id(read_id)
        if acc:
            read_accessions[read_id] = acc
    return _ground_truth_from_read_accessions(
        read_accessions, nt_accession_index_path, min_resolution_fraction, "read IDs",
        manifest_path=manifest_path, taxonomy=taxonomy,
    )


def load_dedup_dropped_ids(path: str | Path) -> Set[str]:
    """Load the set of read IDs dropped during PCR-duplicate removal.

    Reads ``preprocess_reads()``'s ``{prefix}.dedup_dropped.txt`` (written
    whenever ``track_dropped_reads=True``) -- one read ID per line, no header,
    no reason column (dedup is the only reason this particular file exists
    for). Used by ``--simulation`` to grade these reads as true negatives
    (correctly-recognized duplicates) rather than lumping them in with
    genuinely lost reads -- see :class:`SimCategory`'s ``TN`` member.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"dedup-dropped-reads file not found: {path}")
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        return {line.strip() for line in fh if line.strip()}


# ── Per-read categorization / scoring ───────────────────────────────────────

@dataclass
class ReadScore:
    read_id: str
    true_taxid: Optional[str]
    called_taxid: Optional[str]
    category: SimCategory
    lineage_recall: float
    lineage_divergence: float
    tas: float


def categorize_call(
    true_taxid: Optional[str],
    called_taxid: Optional[str],
    taxonomy: Taxonomy,
) -> Tuple[SimCategory, float, float, float]:
    """Grade one read's classification call against its known true source taxon.

    Returns ``(category, lineage_recall, lineage_divergence, tas)``.

    ``lineage_recall``/``lineage_divergence``/``tas`` are the continuous
    per-read analogue of ``taxonomic_accuracy_score.py``'s ``compute_tas``
    (recall = shared lineage depth / true depth; divergence = wrong-branch
    depth / called depth; TAS = recall - divergence), specialized to a single
    known true taxon per read rather than "closest of a whole scenario's
    simulated taxa" — this is *more* precise, not an approximation, since a
    simulated read's true source is actually known here.

    Note on one deliberate edge case: if *called_taxid* is a MORE specific
    descendant of *true_taxid* (e.g. true is a species, called is one of its
    named strains), this is graded TP_EXACT even though ``lineage_divergence``
    is nonzero (the formula measures "how many called-taxon ranks lie past
    the shared lineage", which is inherently >0 for a strain-level call on a
    species-level truth) — the categorical grade and the continuous score are
    reporting two different things and can legitimately disagree here.
    """
    if called_taxid in (None, "0", "") or not taxonomy.exists(called_taxid):
        return SimCategory.UNCLASSIFIED, 0.0, 0.0, 0.0
    if true_taxid is None or not taxonomy.exists(true_taxid):
        return SimCategory.UNCLASSIFIED, 0.0, 0.0, 0.0

    true_lin = taxonomy.lineage(true_taxid)
    called_lin = taxonomy.lineage(called_taxid)
    true_set = set(true_lin)
    called_set = set(called_lin)

    shared_n = sum(1 for x in called_lin if x in true_set)
    recall = shared_n / len(true_lin) if true_lin else 0.0
    divergence = (len(called_lin) - shared_n) / max(len(called_lin), 1)
    tas = recall - divergence

    # Known taxonomic-instability / accepted-sister-species pairs (see
    # TAXONOMIC_EQUIVALENCES above) are graded outright by their configured
    # relaxed_category, BEFORE any of the ordinary ancestor/rank-distance
    # bucketing below runs -- some of these pairs don't even share a
    # low-rank LCA (e.g. an unmerged genus split), so letting the raw
    # lineage-distance logic see them first would misgrade them every time.
    equivalence = _match_taxonomic_equivalence(true_taxid, called_taxid, true_set, called_set)
    if equivalence is not None:
        return equivalence.relaxed_category, recall, divergence, tas

    if called_taxid == true_taxid:
        return SimCategory.TP_EXACT, recall, divergence, tas

    if true_taxid in called_set:
        # called is a MORE specific descendant of true (e.g. an exact strain) --
        # still the right organism, just resolved deeper than the ground truth.
        return SimCategory.TP_EXACT, recall, divergence, tas

    if called_taxid in true_set:
        # called stopped short of the true rank -- a conservative "called-up" call.
        r = taxonomy.rank(called_taxid)
        if r == "species":
            # true_taxid is below species rank (subspecies/strain/etc.) and the
            # call correctly resolved to its parent species -- the organism was
            # identified correctly, so this is graded as its own TP-adjacent
            # bucket rather than PTP (which otherwise also covers calls that
            # stop meaningfully short, e.g. at family/order).
            category = SimCategory.TP_CONSERVATIVE
        elif r in _NEAR_TP_RANKS:
            category = SimCategory.NEAR_TP
        else:
            category = SimCategory.PTP
        return category, recall, divergence, tas

    # Sister branch: neither is an ancestor of the other. Grade by how close
    # the nearest common ancestor is.
    lca_taxid = taxonomy.lca([true_taxid, called_taxid])
    lca_rank = taxonomy.rank(lca_taxid) if lca_taxid else "no rank"
    if lca_rank == "species":
        # true_taxid and called_taxid are two different subspecies/varieties/
        # strains of the SAME species (e.g. Alnus alnobetula subsp.
        # maximowiczii vs subsp. alnobetula) -- confirmed via a live Phase 10
        # audit to previously fall all the way to FP_SEVERE despite scoring
        # recall=0.95/tas=0.91 continuously, since "species" wasn't in either
        # rank set. Graded NEAR_TP: the organism's species was identified
        # correctly, only the infraspecific rank disagrees.
        category = SimCategory.NEAR_TP
    elif lca_rank in _NEAR_TP_RANKS:
        category = SimCategory.NEAR_TP
    elif lca_rank in _MODERATE_RANKS:
        category = SimCategory.FP_MODERATE
    elif lca_rank in ("clade", "no rank") and tas >= _UNRANKED_MODERATE_TAS_FLOOR:
        # NCBI's unranked "clade"/"no rank" nodes span WILDLY different real
        # taxonomic distances -- a live audit (2026-07-30) found reads whose
        # LCA lands on "fabids" (a rosid subclade spanning several orders,
        # comparable in scope to a superorder) scoring as well as reads whose
        # LCA is a genuine near-kingdom-scale split ("Eutheria"/
        # "Mesangiospermae"), lumped identically into FP_SEVERE purely
        # because neither has a classic Linnean rank NAME -- no fixed-name
        # allowlist addition can fix this without ALSO wrongly promoting the
        # vast clades, since the same "clade" string covers both. Confirmed
        # via real Phase 11 data (Patagonia+Australia, n=31,214+362 unranked
        # sister-branch FP_severe reads): unranked-LCA reads had HIGHER
        # median tas (0.562) than the already-accepted "class" moderate tier
        # (0.200) -- proof the two were miscalibrated relative to each other,
        # not merely under-covered. Rather than add more rank-name strings
        # (which don't distinguish "fabids" from "Eutheria" -- both are
        # unranked), this uses the ALREADY-COMPUTED per-read tas directly,
        # calibrated to "class"'s own median/mean (0.20/0.23) as the floor:
        # an unranked-LCA call is graded no more harshly than a
        # currently-accepted class-rank call scoring the same. Below the
        # floor (e.g. "Bacteria"/"cellular organisms"-level splits, mean
        # tas -0.31 to -0.67) stays FP_SEVERE, unchanged.
        category = SimCategory.FP_MODERATE
    else:
        category = SimCategory.FP_SEVERE
    return category, recall, divergence, tas


def score_reads(
    ground_truth: Dict[str, str],
    called_taxids: Dict[str, Optional[str]],
    taxonomy: Taxonomy,
    dedup_dropped_ids: Optional[Set[str]] = None,
) -> List[ReadScore]:
    """Score every read in *ground_truth* against its call in *called_taxids*.

    A read present in *ground_truth* but absent from *called_taxids* (never
    made it into ``read_assignments.tsv`` at all -- e.g. dropped before
    classification, such as by PCR-duplicate removal) is scored as
    ``UNCLASSIFIED`` with ``called_taxid=None``, distinct from a read that
    reached classification but got no confident call (``assigned_taxid="0"``).

    If *dedup_dropped_ids* is given (see :func:`load_dedup_dropped_ids`), a
    read that would otherwise score ``UNCLASSIFIED`` because it never reached
    classification is instead scored ``TN`` when its read_id is in that set --
    a correctly-recognized PCR duplicate, not a lost read. Omit it (the
    default) to get the original UNCLASSIFIED-only behavior.
    """
    scores: List[ReadScore] = []
    for read_id, true_taxid in ground_truth.items():
        called_taxid = called_taxids.get(read_id)
        category, recall, divergence, tas = categorize_call(true_taxid, called_taxid, taxonomy)
        if (category == SimCategory.UNCLASSIFIED and called_taxid is None
                and dedup_dropped_ids and read_id in dedup_dropped_ids):
            category = SimCategory.TN
        scores.append(ReadScore(
            read_id=read_id,
            true_taxid=true_taxid,
            called_taxid=called_taxid,
            category=category,
            lineage_recall=recall,
            lineage_divergence=divergence,
            tas=tas,
        ))
    return scores


def load_called_taxids_from_read_assignments(tsv_path: str | Path) -> Dict[str, Optional[str]]:
    """Load ``{read_id: assigned_taxid}`` from a Fillet ``*.read_assignments.tsv``.

    Reads the real per-sample export (``relic_lca.assignments_to_rows()`` via
    ``write_tsv`` in metagenome.py) -- columns are the ``ReadAssignment``
    dataclass field names, so the assigned-taxid column is ``assigned_taxid``,
    not ``taxid``.
    """
    tsv_path = Path(tsv_path)
    if not tsv_path.exists():
        raise FileNotFoundError(f"read_assignments.tsv not found: {tsv_path}")
    out: Dict[str, Optional[str]] = {}
    with open(tsv_path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            out[row["read_id"]] = row.get("assigned_taxid") or None
    return out


def load_called_taxids_from_fillet_db(
    db_path: str | Path,
    sample_id: Optional[str] = None,
) -> Dict[str, Optional[str]]:
    """Load ``{read_id: assigned_taxid}`` directly from a ``.fillet`` SQLite
    file's ``read_assignment`` table (works even after the raw
    ``*.read_assignments.tsv`` sidecar has been cleaned up/compressed away).

    A ``.fillet`` file may be a raw SQLite file or a Phase-B zip container
    (see ``viewer_sqlite.py``) -- handled the same way ``cmd_export_unassigned``
    already does, via ``_detect_fillet_fmt``/``_extract_db_from_zip``.
    """
    import sqlite3

    from .viewer_sqlite import _detect_fillet_fmt, _extract_db_from_zip

    db_path = str(db_path)
    if not Path(db_path).exists():
        raise FileNotFoundError(f".fillet database not found: {db_path}")

    zip_cleanup = None
    sqlite_path = db_path
    if _detect_fillet_fmt(db_path) == "zip":
        sqlite_path, zip_cleanup = _extract_db_from_zip(db_path)

    out: Dict[str, Optional[str]] = {}
    try:
        con = sqlite3.connect(sqlite_path)
        try:
            sql = "SELECT read_id, assigned_taxid FROM read_assignment"
            params: List[str] = []
            if sample_id is not None:
                sql += " WHERE sample_id = ?"
                params.append(sample_id)
            for read_id, assigned_taxid in con.execute(sql, params):
                out[read_id] = assigned_taxid or None
        finally:
            con.close()
    finally:
        if zip_cleanup is not None:
            zip_cleanup()
    return out


# ── Orchestration ────────────────────────────────────────────────────────────

@dataclass
class SimulationScoringResult:
    scores: List[ReadScore]
    taxon_summaries: Dict[str, TaxonSimSummary]
    n_ground_truth_reads: int
    n_scored_reads: int


def score_simulation(
    ground_truth: Dict[str, str],
    called_taxids: Dict[str, Optional[str]],
    taxonomy: Taxonomy,
    dedup_dropped_ids: Optional[Set[str]] = None,
) -> SimulationScoringResult:
    """The single entry point both the standalone ``fillet score-simulation``
    command and the inline ``--simulation`` pipeline hook call: score every
    ground-truth read and roll the scores up per true taxon.

    See :func:`score_reads` for *dedup_dropped_ids* (true-negative accounting).
    """
    scores = score_reads(ground_truth, called_taxids, taxonomy, dedup_dropped_ids=dedup_dropped_ids)
    taxon_summaries = summarize_by_true_taxon(scores, taxonomy)
    return SimulationScoringResult(
        scores=scores,
        taxon_summaries=taxon_summaries,
        n_ground_truth_reads=len(ground_truth),
        n_scored_reads=len(scores),
    )


# ── Per-taxon aggregation ───────────────────────────────────────────────────

@dataclass
class TaxonSimSummary:
    """Per-simulated-taxon rollup of its reads' categorized outcomes."""

    taxid: str
    name: str = ""
    n_simulated: int = 0
    n_TP_exact: int = 0
    n_TP_conservative: int = 0
    n_near_TP: int = 0
    n_pTP: int = 0
    n_FP_moderate: int = 0
    n_FP_severe: int = 0
    n_unclassified: int = 0
    n_TN: int = 0              # correctly-recognized PCR duplicates, not lost reads
    mean_tas: float = 0.0
    recall: float = 0.0        # fraction of ELIGIBLE reads (n_simulated - n_TN) NOT unclassified
    divergence: float = 0.0    # read-weighted mean lineage_divergence

    _CATEGORY_FIELD = {
        SimCategory.TP_EXACT: "n_TP_exact",
        SimCategory.TP_CONSERVATIVE: "n_TP_conservative",
        SimCategory.NEAR_TP: "n_near_TP",
        SimCategory.PTP: "n_pTP",
        SimCategory.FP_MODERATE: "n_FP_moderate",
        SimCategory.FP_SEVERE: "n_FP_severe",
        SimCategory.UNCLASSIFIED: "n_unclassified",
        SimCategory.TN: "n_TN",
    }


def summarize_by_true_taxon(
    scores: Sequence[ReadScore],
    taxonomy: Optional[Taxonomy] = None,
) -> Dict[str, TaxonSimSummary]:
    """Roll per-read scores up into one :class:`TaxonSimSummary` per true taxon.

    This is the "out of N reads for organism X, how many were TP vs. FP and
    why" breakdown -- directly answers which simulated organisms are most
    FP-prone.
    """
    by_taxon: Dict[str, TaxonSimSummary] = {}
    tas_sums: Dict[str, float] = {}
    divergence_sums: Dict[str, float] = {}

    for s in scores:
        if s.true_taxid is None:
            continue
        summary = by_taxon.setdefault(s.true_taxid, TaxonSimSummary(taxid=s.true_taxid))
        if taxonomy is not None and not summary.name:
            summary.name = taxonomy.name(s.true_taxid)
        summary.n_simulated += 1
        field_name = TaxonSimSummary._CATEGORY_FIELD[s.category]
        setattr(summary, field_name, getattr(summary, field_name) + 1)
        tas_sums[s.true_taxid] = tas_sums.get(s.true_taxid, 0.0) + s.tas
        divergence_sums[s.true_taxid] = divergence_sums.get(s.true_taxid, 0.0) + s.lineage_divergence

    for taxid, summary in by_taxon.items():
        n = summary.n_simulated
        if n:
            summary.mean_tas = tas_sums[taxid] / n
            summary.divergence = divergence_sums[taxid] / n
            # Recall is measured over ELIGIBLE reads only -- a correctly-recognized
            # PCR duplicate (TN) was never a real classification opportunity, so it
            # shouldn't count against recall the way a genuine loss does. When
            # n_TN is 0 (the default, no dedup_dropped_ids supplied) this reduces
            # to the original (n - n_unclassified) / n formula exactly.
            eligible = n - summary.n_TN
            summary.recall = (eligible - summary.n_unclassified) / eligible if eligible > 0 else 0.0
    return by_taxon


def read_scores_to_rows(scores: Sequence[ReadScore]) -> List[Dict[str, object]]:
    return [
        {
            "read_id": s.read_id,
            "true_taxid": s.true_taxid or "",
            "called_taxid": s.called_taxid or "",
            "category": s.category.value,
            "lineage_recall": f"{s.lineage_recall:.6g}",
            "lineage_divergence": f"{s.lineage_divergence:.6g}",
            "tas": f"{s.tas:.6g}",
        }
        for s in scores
    ]


def taxon_summaries_to_rows(summaries: Dict[str, TaxonSimSummary]) -> List[Dict[str, object]]:
    rows = []
    for summary in summaries.values():
        rows.append({
            "taxid": summary.taxid,
            "name": summary.name,
            "n_simulated": summary.n_simulated,
            "n_TP_exact": summary.n_TP_exact,
            "n_TP_conservative": summary.n_TP_conservative,
            "n_near_TP": summary.n_near_TP,
            "n_pTP": summary.n_pTP,
            "n_FP_moderate": summary.n_FP_moderate,
            "n_FP_severe": summary.n_FP_severe,
            "n_unclassified": summary.n_unclassified,
            "n_TN": summary.n_TN,
            "recall": f"{summary.recall:.6g}",
            "divergence": f"{summary.divergence:.6g}",
            "mean_tas": f"{summary.mean_tas:.6g}",
        })
    rows.sort(key=lambda r: (-r["n_simulated"], r["taxid"]))
    return rows


# ── Simulation-variable metadata (Phase F) ─────────────────────────────────
# Optional descriptive context for a simulated run -- damage/fragment-length
# parameters, sequencing read length, simulated age, etc. Carried through into
# the .fillet database and GUI as informational context alongside the scores
# above; never read by categorize_call()/score_reads()/score_simulation() --
# it has zero effect on scoring.

SIMULATION_METADATA_FIELDS: Dict[str, str] = {
    # Structured half of Phase F: keys matching gargammel's own CLI parameter
    # names 1:1 where applicable, so values can be copied straight out of a
    # gargammel command line. Any key NOT in this dict is still accepted,
    # stored, and displayed verbatim by parse_simulation_metadata_file() below
    # (the free-form half of Phase F's "support both" decision) -- it just
    # doesn't get one of these friendly labels in reports/GUI.
    "sim_tool": "Simulation tool",
    "damage_nick": "Damage: nick rate (deamSim -damage arg 1)",
    "damage_lambda": "Damage: overhang decay λ (deamSim -damage arg 2)",
    "damage_dsdeam": "Damage: double-strand deamination rate (deamSim -damage arg 3)",
    "damage_ssdeam": "Damage: single-strand deamination rate (deamSim -damage arg 4)",
    "frag_length_dist": "Fragment length distribution (fixed/lognormal)",
    "frag_length_fixed": "Fragment length, fixed bp (fragSim -l)",
    "frag_length_min": "Fragment length min bp (fragSim -m)",
    "frag_length_max": "Fragment length max bp (fragSim -M)",
    "frag_length_loc": "Fragment length lognormal loc (fragSim --loc)",
    "frag_length_scale": "Fragment length lognormal scale (fragSim --scale)",
    "read_length": "Sequencing read length bp (adptSim/art_illumina -l)",
    "sim_age_bp": "Simulated age (years BP)",
}


def parse_simulation_metadata_file(path: str | Path) -> Dict[str, str]:
    """Parse an optional --simulation-metadata file.

    Format: 2-column TSV, one ``key<TAB>value`` pair per line. Blank lines and
    lines starting with ``#`` are ignored. Any key is accepted -- keys in
    SIMULATION_METADATA_FIELDS get a friendly label in reports/GUI, any other
    key is still stored and displayed verbatim (the free-form escape hatch).

    Raises FileNotFoundError if *path* doesn't exist, or ValueError on a
    malformed line -- fails loud rather than silently dropping a value, per
    this project's established ground-truth/metadata convention.
    """
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Simulation metadata file not found: {p}")
    result: Dict[str, str] = {}
    with open_text(str(p)) as fh:
        for lineno, raw in enumerate(fh, start=1):
            line = raw.rstrip("\n").rstrip("\r")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = line.split("\t", 1)
            if len(parts) != 2:
                raise ValueError(f"{p}:{lineno}: expected 'key<TAB>value', got: {raw!r}")
            key, value = parts[0].strip(), parts[1].strip()
            if not key:
                raise ValueError(f"{p}:{lineno}: empty key")
            result[key] = value
    return result


def simulation_metadata_to_rows(metadata: Dict[str, str]) -> List[Dict[str, str]]:
    """Flatten a simulation-metadata dict into TSV-writable rows, sorted with
    recognized (structured) keys first, alphabetically within each group."""
    def _sort_key(key: str) -> Tuple[bool, str]:
        return (key not in SIMULATION_METADATA_FIELDS, key)
    return [
        {"key": key, "label": SIMULATION_METADATA_FIELDS.get(key, key), "value": metadata[key]}
        for key in sorted(metadata.keys(), key=_sort_key)
    ]
