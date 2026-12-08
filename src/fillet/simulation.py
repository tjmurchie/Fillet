"""Ground-truth parsing and severity-graded scoring for ``--simulation`` mode.

ART/gargammel-simulated reads embed their true source reference accession
directly in the read header (``<accession>:<strand>:<start>:<end>:<frag>/<mate>``,
e.g. ``NC_059785.1:-:10590:10641:51e-2/1``). This module:

1. Recovers each read's true source taxon by parsing that header and resolving
   the accession to a taxid via the same NT accession index UniqWeight already
   uses (:mod:`fillet.builddb`'s ``build_nt_accession_index``/
   ``load_nt_accession_index``) — see :func:`build_ground_truth_from_reads`.
2. Grades Fillet's own per-read call against that known truth using the same
   lineage-distance math of the Taxonomic Accuracy Score (TAS) benchmark, generalized
   from "closest of a whole scenario's simulated taxa" to "the read's own
   single known true taxon" — see :func:`categorize_call`.
3. Buckets every call into one of 7 severity categories: TP-exact,
   TP-conservative (true taxon is below species rank and the call correctly
   stops at its parent species -- functionally a true positive, kept as its
   own bucket rather than folded into TP-exact or pTP), near-TP, pTP
   (conservative ancestor), FP-moderate, FP-severe, or unclassified.

No Qt dependency — fully testable without a display, matching the pattern
already used by community_engine.py.
"""
from __future__ import annotations

import csv
import gzip
import re
import sys
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Callable, Dict, FrozenSet, Iterable, Iterator, List, Optional, Sequence, Set, Tuple

from .io import open_text
from .taxonomy import AmbiguousNameError, Taxonomy


# ── Category vocabulary ─────────────────────────────────────────────────────

class SimCategory(str, Enum):
    """Severity-graded outcome of one read's call vs. its known true source.

    Ordered roughly best-to-worst.
    """

    TP_EXACT = "TP_exact"
    # True taxon is below species rank (subspecies/strain/serotype/etc.) and
    # Fillet's call correctly resolves to its immediate parent species --
    # functionally a true positive (the organism was correctly identified;
    # nothing below species rank is realistically resolvable from short aDNA
    # reads anyway), but kept distinct from TP_EXACT/PTP for reporting
    # granularity.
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
# family/order-rank LCA: Mylodon darwinii vs Bradypus (LCA=Folivora,
# rank=suborder) scores continuous recall=0.89/tas=0.81 (a clearly "moderate"
# result), so it must not be bucketed all the way down to FP_SEVERE, the worst
# category, just because its LCA's rank string isn't one of the 3 classic
# Linnean names.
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

# ── FP call-specificity axis (orthogonal to the distance ladder above) ─────
# _MODERATE_RANKS/_NEAR_TP_RANKS above grade a wrong call by how far its LCA
# with the truth is -- they say nothing about whether the CALL ITSELF makes a
# specific organism claim. A wrong species call ("Canis lupus") and a wrong
# ancestral call ("Carnivora") at the identical LCA distance are graded
# identically today (both FP_moderate/FP_severe), but only the first one could
# mislead someone into thinking a specific organism was present -- the second
# is too vague to carry any ecological claim at all. fp_specificity() (below)
# adds this second axis without changing categorize_call()'s existing
# category/distance logic at all.
#
# Anything NOT in this set (species, subspecies, genus, subgenus, "species
# group"/"species subgroup", and the many narrower infraspecific rank strings
# NCBI uses, e.g. "varietas"/"forma"/"strain"/"serotype"/"biotype") is treated
# as a specific, actionable claim. Only the broad/ancestral side needs an
# explicit allowlist -- the narrow side is too varied to enumerate exhaustively,
# same reasoning _MODERATE_RANKS/_NEAR_TP_RANKS already use.
_ANCESTRAL_RANKS = frozenset({
    "family", "subfamily", "superfamily", "tribe", "subtribe",
    "order", "suborder", "infraorder", "superorder", "parvorder",
    "class", "subclass", "infraclass", "superclass", "cohort", "subcohort",
    "phylum", "subphylum", "superphylum",
    "kingdom", "subkingdom", "superkingdom", "domain",
    "no rank", "clade",
})


def fp_specificity(category: "SimCategory", called_taxid: Optional[str],
                    taxonomy: Taxonomy) -> Optional[str]:
    """Classify an FP_moderate/FP_severe call as ``"species"`` (called_taxid's
    own rank is genus-or-more-specific -- a concrete organism claim) or
    ``"ancestral"`` (family-rank-or-broader, or unranked/clade -- no specific
    claim). Returns ``None`` for every other category, where the distinction
    doesn't apply (TP-like/near-TP/pTP calls aren't wrong-branch FPs at all;
    unclassified/TN made no call to grade).

    Purely additive: does not change categorize_call()'s category/recall/
    divergence/tas at all -- callers that only care about the existing
    severity ladder need not call this.
    """
    if category not in (SimCategory.FP_MODERATE, SimCategory.FP_SEVERE):
        return None
    if called_taxid in (None, "0", "") or not taxonomy.exists(called_taxid):
        return None
    return "ancestral" if taxonomy.rank(called_taxid) in _ANCESTRAL_RANKS else "species"


# Calibration anchor for unranked "clade"/"no rank" LCA calls in
# categorize_call(): the median tas of real sister-branch calls whose LCA is
# the current broadest-accepted _MODERATE_RANKS tier ("class"). An
# unranked-LCA call scoring at or above this is graded no more harshly than a
# currently-accepted class-rank call scoring the same. Unranked-LCA reads can
# have a HIGHER median tas (0.562) than the "class" tier itself (0.200),
# proof the two would otherwise be miscalibrated relative to each other, not
# merely under-covered by a missing rank name.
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
            "accepted sister-species similarity, NOT a taxonomic-instability "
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


class UnresolvedTruthError(ValueError):
    """Raised in strict mode (``--simulation-strict`` / ``--strict``) when any
    reference accession/species could not be resolved to a true taxid -- the
    reads of such accessions would otherwise be excluded from scoring."""


def _warn(msg: str) -> None:
    print(f"[Fillet] WARNING: {msg}", file=sys.stderr)


def _norm_acc(acc: str) -> str:
    """Canonical accession key: version suffix and RefSeq ``NZ_`` prefix
    stripped. Manifests/read headers often say ``NZ_CP060822.1`` while the NT
    accession index lists the same record as ``CP060822.1`` (or vice versa)."""
    bare = acc.strip().split(".", 1)[0]
    return bare[3:] if bare.startswith("NZ_") else bare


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
    accession is resolved. Tries an exact match first, then a normalised
    ("NC_059785" vs "NC_059785.1", and "NZ_CP060822.1" vs "CP060822.1" --
    see :func:`_norm_acc`) fallback, since simulated-read headers and the
    index don't always agree on the version suffix or the RefSeq ``NZ_`` prefix.
    """
    wanted = {a for a in accessions if a}
    if not wanted:
        return {}
    wanted_norm: Dict[str, List[str]] = {}
    for a in wanted:
        wanted_norm.setdefault(_norm_acc(a), []).append(a)
    resolved: Dict[str, str] = {}

    with gzip.open(str(nt_accession_index_path), "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            acc, _, rest = line.partition("\t")
            if not acc:
                continue
            origs = [acc] if acc in wanted else wanted_norm.get(_norm_acc(acc), [])
            for orig in origs:
                if orig not in resolved:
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
    # Accessions exactly as written in the manifest, in file order (used by
    # preflight_ground_truth to check every row without the dual keys above).
    accessions: List[str] = field(default_factory=list)
    # Human-readable descriptions of accessions listed more than once with
    # CONFLICTING truth (different taxid, or different species when neither row
    # has a taxid). Empty for a clean manifest. The later row still wins in
    # ``entries`` (historic behaviour) but is now reported, never silent.
    conflicts: List[str] = field(default_factory=list)

    def lookup(self, acc: str) -> Optional[Tuple[Optional[str], Optional[str]]]:
        """Entry for *acc*: exact, then version-stripped, then NZ_/version-normalised."""
        return (
            self.entries.get(acc)
            or self.entries.get(acc.split(".", 1)[0])
            or self.entries.get(_norm_acc(acc))
        )


def _fmt_pair(pair: Tuple[Optional[str], Optional[str]]) -> str:
    taxid, species = pair
    bits = []
    if taxid:
        bits.append(f"taxid {taxid}")
    if species:
        bits.append(f"species {species!r}")
    return ", ".join(bits) or "(nothing)"


def _manifest_pairs_conflict(
    a: Tuple[Optional[str], Optional[str]], b: Tuple[Optional[str], Optional[str]],
) -> bool:
    """True when two manifest rows for the same accession disagree about the truth:
    different taxids, or (neither row has a taxid) different species names. A row
    with a taxid vs a row with only a species name cannot be compared offline and
    is not flagged; exact repeats are harmless and not flagged."""
    if a[0] and b[0]:
        return str(a[0]).strip() != str(b[0]).strip()
    if not a[0] and not b[0] and a[1] and b[1]:
        return a[1].strip().casefold() != b[1].strip().casefold()
    return False


_WARNED_MANIFEST_CONFLICTS: Set[Tuple[str, int, int]] = set()


def _warn_manifest_conflicts(path: Path, conflicts: List[str]) -> None:
    """Loud WARNING (once per manifest file version: scoring reloads the manifest
    for every library) listing the conflicting duplicate rows."""
    try:
        st = path.stat()
        key = (str(path.resolve()), st.st_size, st.st_mtime_ns)
    except OSError:
        key = (str(path), 0, 0)
    if key in _WARNED_MANIFEST_CONFLICTS:
        return
    _WARNED_MANIFEST_CONFLICTS.add(key)
    shown = "\n  ".join(conflicts[:20])
    more = f"\n  ... +{len(conflicts) - 20} more" if len(conflicts) > 20 else ""
    _warn(f"{path}: {len(conflicts)} accession(s) listed more than once with CONFLICTING "
          f"truth; the LATER row silently used to win and still does, so check which is "
          f"right (--simulation-strict makes this an error at preflight):\n  {shown}{more}")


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
    seen_rows: Dict[str, Tuple[int, Tuple[Optional[str], Optional[str]]]] = {}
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
        if acc in seen_rows:
            prev_line, prev_pair = seen_rows[acc]
            if _manifest_pairs_conflict(prev_pair, pair):
                manifest.conflicts.append(
                    f"accession {acc!r}: line {prev_line} says {_fmt_pair(prev_pair)} but "
                    f"line {lineno} says {_fmt_pair(pair)} (line {lineno} is used)"
                )
        else:
            seen_rows[acc] = (lineno, pair)
        manifest.entries[acc] = pair
        manifest.entries.setdefault(acc.split(".", 1)[0], pair)
        manifest.entries.setdefault(_norm_acc(acc), pair)
        manifest.accessions.append(acc)
    if manifest.conflicts:
        _warn_manifest_conflicts(path, manifest.conflicts)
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
    warned: Set[Tuple[str, str]] = set()  # one warning per distinct (kind, value), not per accession

    def _warn_once(kind: str, value: str, msg: str) -> None:
        if (kind, value) not in warned:
            warned.add((kind, value))
            _warn(msg)

    def _by_name(species: str) -> Optional[str]:
        """Scientific name first, then (lazily loaded) synonyms/common names."""
        assert taxonomy is not None
        hit = taxonomy.name_to_taxid(species)
        if hit is None:
            taxonomy.with_synonyms()
            hit = taxonomy.name_to_taxid(species)
        return hit

    for acc in accessions:
        pair = manifest.lookup(acc)
        if pair is None:
            continue
        taxid, species = pair
        if taxid:
            if taxonomy is None:
                resolved[acc] = taxid
                continue
            if taxonomy.exists(taxid):
                # A merged-away taxid still "exists" via merged.dmp; return the
                # CURRENT taxid so it compares equal to the taxids calls carry.
                cur = taxonomy._resolve(str(taxid))
                if cur != str(taxid):
                    _warn_once("merged", str(taxid),
                               f"ground-truth manifest taxid {taxid} ({acc}) was merged into "
                               f"{cur} ({taxonomy.name(cur)}) in the current taxonomy -- using {cur}.")
                resolved[acc] = cur
                continue
            why = "deleted (delnodes.dmp)" if taxonomy.is_deleted(taxid) else "absent"
            _warn_once("badtaxid", str(taxid),
                       f"ground-truth manifest taxid {taxid} ({acc}) is {why} in the current "
                       f"taxonomy" + (f" -- falling back to species name {species!r}." if species else "."))
        if species and taxonomy is not None:
            try:
                name_taxid = _by_name(species)
            except AmbiguousNameError as exc:
                ambiguous[species] = exc.candidate_taxids
                continue
            if name_taxid:
                cur_name = taxonomy.name(name_taxid)
                if cur_name.strip().lower() != species.strip().lower():
                    _warn_once("synonym", species,
                               f"ground-truth species {species!r} ({acc}) is not a current scientific "
                               f"name; resolved via synonym to {cur_name!r} (taxid {name_taxid}).")
                resolved[acc] = name_taxid
    if ambiguous:
        details = "; ".join(f"{name!r} -> {cands}" for name, cands in sorted(ambiguous.items()))
        raise ValueError(
            f"ground-truth manifest: {len(ambiguous)} species name(s) resolved "
            f"ambiguously via taxonomy and could not be used: {details}"
        )
    return resolved


def _unresolved_reason(
    acc: str,
    manifest: Optional[GroundTruthManifest],
    taxonomy: Optional[Taxonomy],
    manifest_given: bool,
) -> str:
    """Short human-readable reason an accession stayed unresolved."""
    pair = manifest.lookup(acc) if manifest is not None else None
    if pair is None:
        return ("not in NT index and absent from the manifest" if manifest_given
                else "not in NT index (no manifest supplied)")
    taxid, species = pair
    if taxonomy is None:
        return "manifest entry present but no taxonomy loaded to resolve it"
    parts: List[str] = []
    if taxid:
        parts.append(f"taxid {taxid} " + ("deleted in taxonomy (delnodes.dmp)"
                                          if taxonomy.is_deleted(taxid) else "not in taxonomy"))
    if species:
        parts.append(f"species name {species!r} not found in taxonomy (scientific names or synonyms)")
    return "; ".join(parts) or "manifest entry has no usable taxid or name"


def preflight_ground_truth(
    manifest_path: str | Path,
    nt_accession_index_path: Optional[str | Path],
    taxonomy: Optional[Taxonomy],
    strict: bool = False,
    source_desc: str = "ground-truth manifest",
) -> Dict[str, str]:
    """Run-start check (before any compute): every accession/species listed in
    the ground-truth manifest must resolve to a taxid, via the manifest itself
    (taxid column preferred, then species name incl. synonyms/merged taxids)
    or, failing that, the NT accession index.

    Returns ``{accession: reason}`` for the unresolvable ones (empty = clean),
    after printing a loud WARNING to stderr. With *strict*, raises
    :class:`UnresolvedTruthError` instead of returning a non-empty result.
    """
    manifest = load_ground_truth_manifest(manifest_path)
    if strict and manifest.conflicts:
        raise UnresolvedTruthError(
            f"{source_desc}: {len(manifest.conflicts)} accession(s) listed more than once with "
            f"conflicting truth: " + "; ".join(manifest.conflicts[:20])
            + (f"; ... +{len(manifest.conflicts) - 20} more" if len(manifest.conflicts) > 20 else "")
        )
    accs = list(dict.fromkeys(manifest.accessions))
    try:
        resolved = resolve_accessions_via_manifest(accs, manifest, taxonomy)
    except ValueError as exc:  # ambiguous species names
        if strict:
            raise UnresolvedTruthError(f"{source_desc}: {exc}") from exc
        _warn(f"{source_desc}: {exc}")
        resolved = {}
    remaining = {a for a in accs if a not in resolved}
    if remaining and nt_accession_index_path:
        resolved.update(resolve_accessions_to_taxid(remaining, nt_accession_index_path))
    unresolved = {
        a: _unresolved_reason(a, manifest, taxonomy, True) for a in accs if a not in resolved
    }
    if unresolved:
        shown = "; ".join(f"{a} ({r})" for a, r in list(unresolved.items())[:20])
        more = f"; ... +{len(unresolved) - 20} more" if len(unresolved) > 20 else ""
        msg = (f"{source_desc} PREFLIGHT: {len(unresolved)}/{len(accs)} manifest accession(s) "
               f"do not resolve to a taxid; their simulated reads would be excluded from "
               f"scoring: {shown}{more}. Add a 'taxid' column to the manifest to fix this.")
        _warn(msg)
        if strict:
            raise UnresolvedTruthError(msg)
    return unresolved


def resolve_accession_set(
    accessions: Set[str],
    nt_accession_index_path: Optional[str | Path],
    min_resolution_fraction: float,
    source_desc: str,
    manifest_path: Optional[str | Path] = None,
    taxonomy: Optional[Taxonomy] = None,
    strict: bool = False,
    unresolved_out: Optional[Dict[str, str]] = None,
) -> Dict[str, str]:
    """Resolve a bare set of reference accessions to taxids, with the same
    fail-loud checks ``_ground_truth_from_read_accessions`` has always done
    (that function is now a thin wrapper around this one).

    Extracted as its own accession-set-first entry point so that BOTH the
    original ``{read_id: accession}``-dict-based ground-truth builders below
    AND the row-preserving path (:func:`score_simulation_from_read_rows`,
    which only ever needs "which taxid does THIS accession resolve to", never
    a read_id-keyed dict) share one resolution/fail-loud/min-resolution-
    fraction implementation rather than each maintaining its own copy.

    Tries the NT accession index first (fast, exact match for still-current
    accessions), then resolves any remaining unresolved accessions via a
    ground-truth manifest if one is supplied, and checks the resolution
    threshold against the union of both. At least one of
    *nt_accession_index_path*/*manifest_path* must be given.

    Raises ``ValueError`` if *accessions* is empty, if neither resolution
    source is given, or if fewer than *min_resolution_fraction* of
    *accessions* resolve.

    Accessions that stay unresolved are never silent: a WARNING naming each
    (with the reason) goes to stderr, and *unresolved_out*, if given, is
    filled with ``{accession: reason}``. With *strict*, any unresolved
    accession raises :class:`UnresolvedTruthError` instead of proceeding.
    """
    if not accessions:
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

    acc_to_taxid: Dict[str, str] = {}
    sources_tried: List[str] = []
    manifest: Optional[GroundTruthManifest] = None
    if nt_accession_index_path:
        acc_to_taxid.update(resolve_accessions_to_taxid(accessions, nt_accession_index_path))
        sources_tried.append(f"NT index ({nt_accession_index_path})")
    if manifest_path:
        remaining = accessions - set(acc_to_taxid)
        if remaining:
            manifest = load_ground_truth_manifest(manifest_path)
            acc_to_taxid.update(resolve_accessions_via_manifest(remaining, manifest, taxonomy))
        sources_tried.append(f"manifest ({manifest_path})")

    unresolved = sorted(accessions - set(acc_to_taxid))
    if unresolved:
        reasons = {a: _unresolved_reason(a, manifest, taxonomy, bool(manifest_path)) for a in unresolved}
        if unresolved_out is not None:
            unresolved_out.update(reasons)
        shown = "; ".join(f"{a} ({reasons[a]})" for a in unresolved[:20])
        more = f"; ... +{len(unresolved) - 20} more" if len(unresolved) > 20 else ""
        _warn(
            f"{source_desc}: {len(unresolved)}/{len(accessions)} reference accession(s) could NOT "
            f"be resolved to a taxid and their reads will be EXCLUDED from scoring "
            f"(see the unresolved_truth table): {shown}{more}. Fix: add a 'taxid' column "
            f"to the ground-truth manifest, or use a current NT index/taxonomy."
        )
        if strict:
            raise UnresolvedTruthError(
                f"{source_desc}: strict mode: {len(unresolved)} unresolved reference "
                f"accession(s): {shown}{more}"
            )

    resolved_fraction = len(acc_to_taxid) / len(accessions)
    if resolved_fraction < min_resolution_fraction:
        raise ValueError(
            f"{source_desc}: only {len(acc_to_taxid)}/{len(accessions)} "
            f"({resolved_fraction:.0%}) of read-header accessions resolved to a taxid "
            f"via {' + '.join(sources_tried)} — refusing to build ground truth from a "
            f"mostly-unresolved accession set. Check the accession index/manifest is "
            f"current and covers these references."
        )
    return acc_to_taxid


def _ground_truth_from_read_accessions(
    read_accessions: Dict[str, str],
    nt_accession_index_path: Optional[str | Path],
    min_resolution_fraction: float,
    source_desc: str,
    manifest_path: Optional[str | Path] = None,
    taxonomy: Optional[Taxonomy] = None,
) -> Dict[str, str]:
    """Shared resolve + fail-loud-check step for both ground-truth builders below.

    NOTE: this collapses to (at most) one ground-truth entry per DISTINCT
    ``read_id`` key, by construction of the ``{read_id: accession}`` dict
    *read_accessions* itself -- fine for the dict-based builders below (a
    read_id's true taxon is fully determined by its embedded accession alone,
    so no information is lost collapsing accession lookups), but NOT safe to
    reuse for scoring directly: high-read-depth ART/gargammel simulations can
    legitimately emit the SAME read_id string for many distinct physical
    reads (independently-resampled sequencing errors at the same simulated
    fragment position), and building a ``{read_id: called_taxid}`` dict
    elsewhere from such data collapses those reads too, silently dropping
    every physical read but one from scoring. See
    :func:`score_simulation_from_read_rows` for the row-preserving
    alternative that never builds a read_id-keyed dict at all.
    """
    unique_accessions = set(read_accessions.values())
    acc_to_taxid = resolve_accession_set(
        unique_accessions, nt_accession_index_path, min_resolution_fraction, source_desc,
        manifest_path=manifest_path, taxonomy=taxonomy,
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


def iter_dedup_dropped_ids(path: str | Path) -> Iterator[str]:
    """Stream read IDs from a ``{prefix}.dedup_dropped.txt`` file, one per
    line, IN FILE ORDER, without deduplicating.

    Companion to :func:`load_dedup_dropped_ids` (which collapses the same
    file into a ``Set[str]``, fine for a pure membership test but not for
    counting): if two distinct physical reads legitimately share the same
    ART/gargammel-collided read_id (see :func:`parse_accession_from_read_id`'s
    module docstring) and BOTH happen to be dropped as PCR duplicates, each
    occurrence is still its own true-negative read and must be counted
    separately -- see :func:`score_dedup_dropped_as_tn`.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"dedup-dropped-reads file not found: {path}")
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if line:
                yield line


def load_dedup_dropped_ids(path: str | Path) -> Set[str]:
    """Load the set of read IDs dropped during PCR-duplicate removal.

    Reads ``preprocess_reads()``'s ``{prefix}.dedup_dropped.txt`` (written
    whenever ``track_dropped_reads=True``) -- one read ID per line, no header,
    no reason column (dedup is the only reason this particular file exists
    for). Used by ``--simulation`` to grade these reads as true negatives
    (correctly-recognized duplicates) rather than lumping them in with
    genuinely lost reads -- see :class:`SimCategory`'s ``TN`` member.

    Collapses to one entry per distinct ID -- fine for the membership test
    ``score_reads()`` uses it for, but see :func:`iter_dedup_dropped_ids`/
    :func:`score_dedup_dropped_as_tn` if you need every dropped occurrence
    counted rather than just checking set membership.
    """
    return set(iter_dedup_dropped_ids(path))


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
    # "species"/"ancestral" for FP_moderate/FP_severe reads, else None -- see
    # fp_specificity() above. Optional field, defaults to None so existing
    # keyword-arg ReadScore(...) construction call sites don't need to change.
    fp_specificity: Optional[str] = None
    # The SAME read_key this physical read was (or will be) given in the
    # `read_assignment` table, when the caller has one available -- lets
    # viewer_sqlite.py's simulation_truth writer reuse it verbatim instead of
    # recomputing an independent positional index (see that module's
    # _write_simulation_tables() for why: two independently-enumerated
    # INSERT loops over lists that can differ in length/order -- e.g.
    # score_simulation_from_read_rows() filters out rows with no resolvable
    # ground truth, write_viewer_sqlite()'s read_assignment loop does not --
    # silently produced non-matching read_key values for the same physical
    # read across the two tables). None for populations with no corresponding
    # read_assignment row to match at all (e.g. score_dedup_dropped_as_tn's
    # PCR-duplicate reads, dropped before classification ever ran).
    source_key: Optional[str] = None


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
        # maximowiczii vs subsp. alnobetula) -- this must not fall all the way
        # to FP_SEVERE despite scoring recall=0.95/tas=0.91 continuously, just
        # because "species" wasn't in either rank set. Graded NEAR_TP: the
        # organism's species was identified correctly, only the infraspecific
        # rank disagrees.
        category = SimCategory.NEAR_TP
    elif lca_rank in _NEAR_TP_RANKS:
        category = SimCategory.NEAR_TP
    elif lca_rank in _MODERATE_RANKS:
        category = SimCategory.FP_MODERATE
    elif lca_rank in ("clade", "no rank") and tas >= _UNRANKED_MODERATE_TAS_FLOOR:
        # NCBI's unranked "clade"/"no rank" nodes span WILDLY different real
        # taxonomic distances -- reads whose LCA lands on "fabids" (a rosid
        # subclade spanning several orders, comparable in scope to a
        # superorder) can score as well as reads whose LCA is a genuine
        # near-kingdom-scale split ("Eutheria"/"Mesangiospermae"), so lumping
        # them identically into FP_SEVERE purely because neither has a
        # classic Linnean rank NAME would be wrong -- no fixed-name allowlist
        # addition can fix this without ALSO wrongly promoting the vast
        # clades, since the same "clade" string covers both. Unranked-LCA
        # reads can have a HIGHER median tas (0.562) than the already-accepted
        # "class" moderate tier (0.200), proof the two would otherwise be
        # miscalibrated relative to each other, not merely under-covered.
        # Rather than add more rank-name strings (which don't distinguish
        # "fabids" from "Eutheria" -- both are unranked), this uses the
        # ALREADY-COMPUTED per-read tas directly, calibrated to "class"'s own
        # median/mean (0.20/0.23) as the floor: an unranked-LCA call is graded
        # no more harshly than a currently-accepted class-rank call scoring
        # the same. Below the floor (e.g. "Bacteria"/"cellular
        # organisms"-level splits, mean tas -0.31 to -0.67) stays FP_SEVERE,
        # unchanged.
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

    CAVEAT: both *ground_truth* and *called_taxids* are ``{read_id: ...}``
    dicts, so this function can only ever score (at most) one read per
    DISTINCT read_id string -- correct for real (non-simulated) data, where
    read_id is unique per read, but high-read-depth ART/gargammel simulations
    can legitimately emit the same read_id for many distinct physical reads
    (see :func:`parse_accession_from_read_id`'s module docstring), and any
    dict built from such data upstream has already silently collapsed those
    duplicates before this function ever sees them. `fillet score-simulation`
    and the inline ``--simulation`` pipeline hook use
    :func:`score_simulation_from_read_rows` instead, which never builds a
    read_id-keyed dict and so scores every physical read. This function
    remains correct and is kept for real (non-colliding) data and for the
    unit tests that exercise categorize_call/aggregation in isolation.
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
            fp_specificity=fp_specificity(category, called_taxid, taxonomy),
        ))
    return scores


def iter_read_assignment_pairs(tsv_path: str | Path) -> Iterator[Tuple[str, Optional[str]]]:
    """Stream ``(read_id, assigned_taxid)`` once per ROW of a Fillet
    ``*.read_assignments.tsv``, in file order, without deduplicating.

    Companion to :func:`load_called_taxids_from_read_assignments` (which
    collapses the same file into a ``{read_id: assigned_taxid}`` dict): use
    this when multiple physical reads may legitimately share a read_id (see
    :func:`parse_accession_from_read_id`'s module docstring) and every row
    needs to be seen, e.g. :func:`score_simulation_from_read_rows`. O(1)
    memory -- suitable for tens-of-millions-of-row files.
    """
    tsv_path = Path(tsv_path)
    if not tsv_path.exists():
        raise FileNotFoundError(f"read_assignments.tsv not found: {tsv_path}")
    with open(tsv_path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            yield row["read_id"], (row.get("assigned_taxid") or None)


def load_called_taxids_from_read_assignments(tsv_path: str | Path) -> Dict[str, Optional[str]]:
    """Load ``{read_id: assigned_taxid}`` from a Fillet ``*.read_assignments.tsv``.

    Reads the real per-sample export (``relic_lca.assignments_to_rows()`` via
    ``write_tsv`` in metagenome.py) -- columns are the ``ReadAssignment``
    dataclass field names, so the assigned-taxid column is ``assigned_taxid``,
    not ``taxid``.

    Collapses to (at most) one entry per distinct read_id -- see
    :func:`iter_read_assignment_pairs` if the file may contain more than one
    physical read under the same read_id and every row needs to be scored.
    """
    return dict(iter_read_assignment_pairs(tsv_path))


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

    Collapses to (at most) one entry per distinct read_id -- see
    :func:`iter_fillet_db_read_pairs` if the ``read_assignment`` table may
    contain more than one physical read under the same read_id (possible for
    high-read-depth ART/gargammel simulations, see
    :func:`parse_accession_from_read_id`'s module docstring) and every row
    needs to be scored.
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


def iter_fillet_db_read_pairs(
    sqlite_path: str | Path,
    sample_id: Optional[str] = None,
) -> Iterator[Tuple[str, Optional[str], str]]:
    """Stream ``(read_id, assigned_taxid, read_key)`` once per ROW of an
    ALREADY-resolved raw SQLite ``.fillet`` file's ``read_assignment`` table.

    Unlike :func:`load_called_taxids_from_fillet_db`, *sqlite_path* must
    already be a plain SQLite file, NOT a zip-container ``.fillet`` -- a
    caller holding a zip container should extract it once via
    ``viewer_sqlite._extract_db_from_zip`` and pass the extracted path here.
    This is deliberate: a row-preserving 2-pass scorer (see
    :func:`score_simulation_from_read_rows`) needs to iterate this twice,
    and re-extracting a zip container on every pass would be wasteful I/O
    for no benefit -- extract once, stream many times.

    The third element is ``read_assignment``'s own real ``read_key`` for this
    exact row -- retrofitting simulation results into this SAME database
    (:func:`~fillet.viewer_sqlite.write_simulation_results_to_db`) reuses it
    verbatim as ``simulation_truth.read_key``, guaranteeing a match by
    construction rather than recomputing an independent index that could
    silently diverge (see :attr:`ReadScore.source_key`'s docstring).

    Does not deduplicate by read_id -- see
    :func:`load_called_taxids_from_fillet_db` if a collapsed random-access
    dict is what's actually wanted.
    """
    import sqlite3

    sql = "SELECT read_id, assigned_taxid, read_key FROM read_assignment"
    params: List[str] = []
    if sample_id is not None:
        sql += " WHERE sample_id = ?"
        params.append(sample_id)
    con = sqlite3.connect(str(sqlite_path))
    try:
        for read_id, assigned_taxid, read_key in con.execute(sql, params):
            yield read_id, (assigned_taxid or None), read_key
    finally:
        con.close()


# ── Orchestration ────────────────────────────────────────────────────────────

@dataclass
class SimulationScoringResult:
    scores: List[ReadScore]
    taxon_summaries: Dict[str, TaxonSimSummary]
    n_ground_truth_reads: int
    n_scored_reads: int
    # Collision-magnitude diagnostics -- only meaningfully populated by the
    # row-preserving path (score_simulation_from_read_rows()); left at their
    # defaults (0) for the original dict-based score_simulation(), which
    # never sees more than one row per distinct read_id to begin with (any
    # collision already happened silently, upstream, before it was called).
    n_rows: int = 0
    n_distinct_read_ids: int = 0
    n_duplicate_id_rows: int = 0
    # Only meaningfully populated when score_simulation_from_read_rows() was
    # given query_fasta_path -- count of distinct ground-truth taxa that had
    # at least one truly-simulated read (resolved via the query FASTA) but
    # zero scored rows, i.e. every one of their reads failed to align and
    # they'd otherwise be silently absent from taxon_summaries altogether.
    n_ground_truth_taxa_with_zero_rows: int = 0
    # The "unresolved_truth" table: one row per reference accession whose true
    # taxid could not be resolved, with the number of read rows / input reads /
    # dedup-dropped reads that were therefore EXCLUDED from scoring. Never
    # silent: empty list means every accession resolved.
    unresolved_truth: List[Dict[str, object]] = field(default_factory=list)
    n_unresolved_rows: int = 0          # scored-row population excluded for an unresolved accession
    n_rows_no_accession: int = 0        # rows whose read_id carries no accession at all


UNRESOLVED_TRUTH_FIELDS = ["accession", "reason", "n_rows", "n_input_reads", "n_dedup_dropped"]


def score_simulation(
    ground_truth: Dict[str, str],
    called_taxids: Dict[str, Optional[str]],
    taxonomy: Taxonomy,
    dedup_dropped_ids: Optional[Set[str]] = None,
) -> SimulationScoringResult:
    """Score every ground-truth read and roll the scores up per true taxon,
    from a pair of already-built ``{read_id: ...}`` dicts.

    NOT used by `fillet score-simulation`/the inline ``--simulation`` pipeline
    hook as of the read-ID-collision fix -- both real dicts collapse (at
    most) one entry per distinct read_id, which silently drops every extra
    physical read sharing an ID under high-read-depth ART/gargammel
    simulation (see :func:`score_reads`'s docstring). Those two real callers
    now use :func:`score_simulation_from_read_rows` instead. This function
    remains correct for real (non-colliding) read_ids and is kept for the
    unit-test suite and any future caller building small, known-non-colliding
    dicts directly.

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


def score_dedup_dropped_as_tn(
    dropped_id_provider: Callable[[], Iterator[str]],
    taxonomy: Taxonomy,
    nt_accession_index_path: Optional[str | Path] = None,
    min_resolution_fraction: float = 0.5,
    manifest_path: Optional[str | Path] = None,
    source_desc: str = "dedup-dropped reads",
    strict: bool = False,
    unresolved_counts: Optional[Dict[str, int]] = None,
) -> Tuple[List[ReadScore], int, int]:
    """Score reads dropped during PCR-duplicate removal as ``TN`` (correctly-
    recognized duplicates, not lost reads) -- the row-preserving analogue of
    resolving ``load_dedup_dropped_ids()`` into ground truth and letting
    :func:`score_reads` grade it as ``TN``.

    These reads never reach ``read_assignments.tsv`` at all (dropped before
    classification ever ran), so they have no ``called_taxid`` to speak of --
    every resolved read is graded ``TN`` outright, with the same all-zero
    ``lineage_recall``/``lineage_divergence``/``tas`` triple
    ``categorize_call(true_taxid, None, taxonomy)`` would have produced (its
    first branch returns immediately on ``called_taxid is None``, before ever
    looking at *true_taxid*, so there is no taxonomy-existence check to
    replicate here either).

    *dropped_id_provider* is a zero-argument callable returning a FRESH
    iterator of read IDs each time it's called (e.g.
    ``lambda: iter_dedup_dropped_ids(path)``) -- called twice, once to
    collect the accession set, once to build scores, so the whole dropped-ID
    population never needs to be held in memory at once. Every occurrence of
    a given ID is scored as its own read (not collapsed), matching
    :func:`score_simulation_from_read_rows`'s row-preserving contract.

    Returns ``(scores, n_rows, n_distinct_ids)``. Raises ``ValueError``/
    ``FileNotFoundError`` the same way :func:`resolve_accession_set` does
    (empty/unresolvable accession set, no resolution source, missing file) --
    callers decide for themselves whether that should abort the whole run or
    just skip true-negative accounting (existing callers differ on this; see
    ``cli.py``'s two ``--simulation`` entry points).
    """
    accessions: Set[str] = set()
    seen_ids: Set[str] = set()
    n_rows = 0
    for read_id in dropped_id_provider():
        n_rows += 1
        seen_ids.add(read_id)
        acc = parse_accession_from_read_id(read_id)
        if acc:
            accessions.add(acc)
    n_distinct = len(seen_ids)

    acc_to_taxid = resolve_accession_set(
        accessions, nt_accession_index_path, min_resolution_fraction, source_desc,
        manifest_path=manifest_path, taxonomy=taxonomy, strict=strict,
    )

    scores: List[ReadScore] = []
    for read_id in dropped_id_provider():
        acc = parse_accession_from_read_id(read_id)
        true_taxid = acc_to_taxid.get(acc) if acc else None
        if true_taxid is None:
            if acc and unresolved_counts is not None:
                unresolved_counts[acc] = unresolved_counts.get(acc, 0) + 1
            continue
        scores.append(ReadScore(
            read_id=read_id, true_taxid=true_taxid, called_taxid=None,
            category=SimCategory.TN, lineage_recall=0.0, lineage_divergence=0.0, tas=0.0,
        ))
    return scores, n_rows, n_distinct


def score_simulation_from_read_rows(
    pairs_provider: Callable[[], Iterator[Tuple[str, Optional[str]]]],
    taxonomy: Taxonomy,
    nt_accession_index_path: Optional[str | Path] = None,
    min_resolution_fraction: float = 0.5,
    manifest_path: Optional[str | Path] = None,
    source_desc: str = "read rows",
    extra_scores: Optional[Sequence[ReadScore]] = None,
    query_fasta_path: Optional[str | Path] = None,
    strict: bool = False,
    dedup_unresolved_counts: Optional[Dict[str, int]] = None,
) -> SimulationScoringResult:
    """Score every ROW of a real classification output directly, without
    ever building a ``{read_id: ...}`` dict for ground truth or for called
    taxids -- the fix for high-read-depth ART/gargammel simulations, where
    the SAME read_id string is legitimately emitted for many distinct
    physical reads (independently-resampled sequencing errors at the same
    simulated fragment position; confirmed on real Phase 13 Yukon data: one
    read_id appeared 9 times in the deduplicated FASTA, all 9 genuinely
    different sequences). :func:`score_simulation`/:func:`score_reads` build
    exactly such dicts and silently keep only one representative read per
    colliding ID -- on ``garg_up`` (single organism, highest read depth
    relative to genome size) that collapsed 86,016 physical reads down to
    32,741 distinct IDs, an ~62% silent undercount of every category
    (TP/FP/unclassified alike), not just an error-rate distortion.

    This works instead because every read sharing a given ID string shares
    the identical embedded source accession BY CONSTRUCTION (the ID literally
    starts with the accession -- see :func:`parse_accession_from_read_id`),
    so there is no need to disambiguate which physical read owns which
    ground truth: resolve accession -> taxid ONCE (a small map, one entry per
    DISTINCT accession, not per read), then apply it to every row
    independently. Each row already carries its own call
    (``assigned_taxid``) right next to its own read_id -- nothing to
    mis-pair, and no assumption that two independently-generated files (e.g.
    a query FASTA and a MAF alignment) share the same row order, which does
    NOT hold in this codebase (RELIC-LCA/LAST's parallel chunking reorders
    reads relative to the original FASTA -- see the read-fate ledger work).

    *pairs_provider* is a zero-argument callable returning a FRESH iterator
    of ``(read_id, assigned_taxid)`` pairs, or ``(read_id, assigned_taxid,
    source_key)`` triples, each time it's called (e.g.
    ``lambda: iter_read_assignment_pairs(tsv_path)`` or
    ``lambda: iter_fillet_db_read_pairs(sqlite_path, sample_id)``) -- called
    exactly twice (once to collect the accession set, once to score), so the
    full row population never needs to be held in memory at once even for
    tens-of-millions-of-row inputs. For an already-in-memory sequence (e.g.
    the inline ``--simulation`` pipeline hook's own ``assignments`` list),
    a trivial generator expression works fine as the provider -- iterating an
    in-memory list twice is cheap. The optional third element, when present,
    is carried straight through to each :class:`ReadScore`'s ``source_key``
    -- pass the SAME ``read_key`` (or an equivalent stable per-physical-read
    identifier) this row will get/already has in ``read_assignment`` so
    viewer_sqlite.py's simulation_truth writer can reuse it verbatim; omit it
    (plain 2-tuples) when there is no corresponding read_assignment row to
    match (e.g. score_dedup_dropped_as_tn's PCR-duplicate population).

    A row whose read_id doesn't match the ART/gargammel accession convention,
    or whose accession doesn't resolve to a taxid, is excluded from
    ``.scores`` entirely -- same "no known truth, don't score it" contract
    :func:`_ground_truth_from_read_accessions` has always had -- BUT never
    silently: each unresolved accession is reported in the result's
    ``unresolved_truth`` rows (rows / input reads / dedup-dropped reads
    excluded), ``n_unresolved_rows``/``n_rows_no_accession`` carry the totals,
    and a loud WARNING is printed to stderr. With *strict*, any unresolved
    accession raises :class:`UnresolvedTruthError`. *dedup_unresolved_counts*
    is the ``unresolved_counts`` dict filled by :func:`score_dedup_dropped_as_tn`.

    *extra_scores*, if given, is appended to the main population before
    per-taxon aggregation -- used to fold in dedup-dropped-as-TN scores from
    :func:`score_dedup_dropped_as_tn` so both populations land in the same
    :class:`SimulationScoringResult`/:class:`TaxonSimSummary` rollup.

    The returned result's ``n_rows``/``n_distinct_read_ids``/
    ``n_duplicate_id_rows`` make the collision magnitude visible (never
    silent) -- ``n_duplicate_id_rows`` counts ROWS beyond the first for each
    read_id, not the number of colliding read_id groups.

    *query_fasta_path*, if given, must be the POST-dedup query FASTA/FASTQ --
    the file actually fed to alignment (e.g. ``<sample>.dedup.fasta``), NOT
    gargammel/ART's raw pre-dedup output. PCR-duplicate reads are removed
    during dedup, before this file is written, so counting from the raw file
    instead would inflate every taxon's true-input count by its own duplicate
    burden and badly under-report recall_of_input/mean_tas_of_input -- see
    :func:`apply_input_read_counts`'s own docstring for the exact reasoning.
    Read once via :func:`iter_read_ids` to count the TRUE number of reads that
    reached alignment per taxon, independent of whether each one ever produced
    an assignment row.
    A row only exists here (in *pairs_provider*'s population) for a read with
    at least one LAST alignment block; a read with zero blocks is invisible to
    every metric above unless this is supplied. When given, this also folds
    those same read headers' accessions into the SAME accession-resolution
    pass as *pairs_provider*'s own accessions (not a separate resolution),
    so a taxon whose reads 100% failed to align still gets a resolvable true
    taxid and a real (all-zero-scored) row in ``taxon_summaries`` instead of
    being completely absent -- see :func:`apply_input_read_counts`.
    """
    accessions: Set[str] = set()
    seen_ids: Set[str] = set()
    n_rows = 0
    for _pair in pairs_provider():
        read_id = _pair[0]
        n_rows += 1
        seen_ids.add(read_id)
        acc = parse_accession_from_read_id(read_id)
        if acc:
            accessions.add(acc)
    n_distinct_ids = len(seen_ids)
    pairs_accessions = set(accessions)  # snapshot before query-fasta accessions are folded in

    # Collected eagerly (not streamed) so the accession-resolution pass below
    # sees every input-read accession too, including ones with zero rows in
    # pairs_provider(). Input files here are per-sample simulated read sets
    # (not the multi-GB NT database), so holding one accession string per
    # input read in memory is the same order of magnitude as *seen_ids* above.
    input_read_accessions: Optional[List[Optional[str]]] = None
    if query_fasta_path is not None:
        input_read_accessions = []
        for read_id in iter_read_ids(query_fasta_path):
            acc = parse_accession_from_read_id(read_id)
            input_read_accessions.append(acc)
            if acc:
                accessions.add(acc)

    unresolved_reasons: Dict[str, str] = {}
    try:
        acc_to_taxid = resolve_accession_set(
            accessions, nt_accession_index_path, min_resolution_fraction, source_desc,
            manifest_path=manifest_path, taxonomy=taxonomy,
            strict=strict, unresolved_out=unresolved_reasons,
        )
    except UnresolvedTruthError:
        raise
    except ValueError:
        if input_read_accessions is None or accessions == pairs_accessions:
            raise
        # The query FASTA's own accessions include every input read, not just
        # ones that produced a scored row -- a genuinely never-aligned read
        # can carry an accession no resolution source has ever heard of, and
        # that's a real property of the never-aligned population, not a sign
        # the run's ground truth is broken. Retry against just the accessions
        # the scored rows themselves carry (the pre-existing, always-worked
        # behavior) before giving up -- a resolution-fraction failure caused
        # ONLY by folding in the never-aligned population must not abort
        # scoring that would otherwise have succeeded.
        unresolved_reasons = {}
        acc_to_taxid = resolve_accession_set(
            pairs_accessions, nt_accession_index_path, min_resolution_fraction, source_desc,
            manifest_path=manifest_path, taxonomy=taxonomy,
            strict=strict, unresolved_out=unresolved_reasons,
        )
        print(
            f"[Fillet] WARNING: {source_desc}: the query FASTA's own read accessions "
            f"pushed the combined resolution fraction below {min_resolution_fraction:.0%} "
            f"-- proceeding with ground truth resolved from scored rows only; the "
            f"never-aligned-taxa/zero-row accounting this pass would have added is "
            f"skipped for this run.",
            file=sys.stderr,
        )
        input_read_accessions = None

    scores: List[ReadScore] = []
    unresolved_row_counts: Dict[str, int] = {}
    n_rows_no_accession = 0
    for _pair in pairs_provider():
        read_id, called_taxid = _pair[0], _pair[1]
        source_key = _pair[2] if len(_pair) > 2 else None
        acc = parse_accession_from_read_id(read_id)
        true_taxid = acc_to_taxid.get(acc) if acc else None
        if true_taxid is None:
            if acc:
                unresolved_row_counts[acc] = unresolved_row_counts.get(acc, 0) + 1
            else:
                n_rows_no_accession += 1
            continue
        category, recall, divergence, tas = categorize_call(true_taxid, called_taxid, taxonomy)
        scores.append(ReadScore(
            read_id=read_id, true_taxid=true_taxid, called_taxid=called_taxid,
            category=category, lineage_recall=recall, lineage_divergence=divergence, tas=tas,
            fp_specificity=fp_specificity(category, called_taxid, taxonomy),
            source_key=source_key,
        ))

    if extra_scores:
        scores.extend(extra_scores)

    taxon_summaries = summarize_by_true_taxon(scores, taxonomy)

    n_zero_row_taxa = 0
    unresolved_input_counts: Dict[str, int] = {}
    if input_read_accessions is not None:
        n_input_by_taxid: Dict[str, int] = {}
        for acc in input_read_accessions:
            t = acc_to_taxid.get(acc) if acc else None
            if t is None:
                if acc:
                    unresolved_input_counts[acc] = unresolved_input_counts.get(acc, 0) + 1
                continue
            n_input_by_taxid[t] = n_input_by_taxid.get(t, 0) + 1
        n_zero_row_taxa = sum(
            1 for t in n_input_by_taxid if taxon_summaries.get(t, TaxonSimSummary(taxid=t)).n_simulated == 0
        )
        apply_input_read_counts(taxon_summaries, n_input_by_taxid, taxonomy)

    dedup_counts = dedup_unresolved_counts or {}
    unresolved_truth: List[Dict[str, object]] = []
    for acc in sorted(set(unresolved_row_counts) | set(unresolved_input_counts) | set(dedup_counts)):
        unresolved_truth.append({
            "accession": acc,
            "reason": unresolved_reasons.get(acc, "unresolved"),
            "n_rows": unresolved_row_counts.get(acc, 0),
            "n_input_reads": unresolved_input_counts.get(acc, 0),
            "n_dedup_dropped": dedup_counts.get(acc, 0),
        })
    n_unresolved_rows = sum(unresolved_row_counts.values())
    if unresolved_truth:
        worst = max(unresolved_truth, key=lambda r: (r["n_rows"], r["n_input_reads"]))
        _warn(
            f"{source_desc}: {n_unresolved_rows}/{n_rows} read row(s) "
            f"({(n_unresolved_rows / n_rows if n_rows else 0.0):.2%}) were EXCLUDED from scoring because "
            f"{len(unresolved_truth)} reference accession(s) have no resolvable true taxid "
            f"(largest: {worst['accession']} -- {worst['n_rows']} row(s), "
            f"{worst['n_input_reads']} input read(s)). Summaries computed WITHOUT these "
            f"taxa are biased; see the unresolved_truth table."
        )

    return SimulationScoringResult(
        scores=scores,
        taxon_summaries=taxon_summaries,
        n_ground_truth_reads=len(scores),
        n_scored_reads=len(scores),
        n_rows=n_rows,
        n_distinct_read_ids=n_distinct_ids,
        n_duplicate_id_rows=max(n_rows - n_distinct_ids, 0),
        n_ground_truth_taxa_with_zero_rows=n_zero_row_taxa,
        unresolved_truth=unresolved_truth,
        n_unresolved_rows=n_unresolved_rows,
        n_rows_no_accession=n_rows_no_accession,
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
    # Sub-splits of n_FP_moderate/n_FP_severe by fp_specificity() (see above) --
    # n_FP_moderate_species + n_FP_moderate_ancestral == n_FP_moderate always,
    # same for severe. Purely additive: the two totals above are untouched by
    # this split and mean exactly what they meant before it existed.
    n_FP_moderate_species: int = 0
    n_FP_moderate_ancestral: int = 0
    n_FP_severe_species: int = 0
    n_FP_severe_ancestral: int = 0
    n_unclassified: int = 0
    n_TN: int = 0              # correctly-recognized PCR duplicates, not lost reads
    mean_tas: float = 0.0
    # fraction of ELIGIBLE reads (n_simulated - n_TN) that got ANY call at all, right or
    # wrong ("classification rate") -- NOT the same concept as README.md's benchmark-table
    # "Recall" column (read-weighted mean lineage_recall, i.e. correctness of the calls
    # made); see the GUI's "Recall" column/header tooltips in gui/simulation_panel.py for
    # the in-app disclosure of this same distinction. Do not conflate the two.
    recall: float = 0.0
    divergence: float = 0.0    # read-weighted mean lineage_divergence

    # True-input-denominator fields, populated only when a query FASTA/FASTQ was
    # supplied (score_simulation_from_read_rows(query_fasta_path=...)) -- otherwise
    # left at their zero defaults and ignored by every consumer. `n_simulated` above
    # is really "reads that produced an assignment row" (a read with zero LAST
    # alignment blocks never reaches read_assignment at all), so on data with a real
    # never-aligned fraction, `recall`/`mean_tas` above are computed over a smaller,
    # silently-biased population than "every read gargammel actually simulated for
    # this taxon". These fields restate the same concepts over the TRUE input count.
    n_input_reads: int = 0
    n_never_aligned: int = 0   # n_input_reads - n_simulated, clamped to >= 0
    recall_of_input: float = 0.0
    mean_tas_of_input: float = 0.0  # == TAS-FN in README.md's existing convention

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
        if s.fp_specificity is not None:
            sub_field = f"{field_name}_{s.fp_specificity}"
            setattr(summary, sub_field, getattr(summary, sub_field) + 1)
        tas_sums[s.true_taxid] = tas_sums.get(s.true_taxid, 0.0) + s.tas
        divergence_sums[s.true_taxid] = divergence_sums.get(s.true_taxid, 0.0) + s.lineage_divergence

    for taxid, summary in by_taxon.items():
        n = summary.n_simulated
        if n:
            # mean_tas/divergence/recall are all measured over ELIGIBLE reads only --
            # a correctly-recognized PCR duplicate (TN) was never a real classification
            # opportunity (score_dedup_dropped_as_tn gives it a hardcoded tas=0.0/
            # divergence=0.0), so it shouldn't drag these metrics toward 0 the way a
            # genuine miss/miscall would. When n_TN is 0 (the default, no
            # dedup_dropped_ids supplied) eligible == n and this reduces to the
            # original formulas exactly.
            eligible = n - summary.n_TN
            summary.mean_tas = tas_sums[taxid] / eligible if eligible > 0 else 0.0
            summary.divergence = divergence_sums[taxid] / eligible if eligible > 0 else 0.0
            summary.recall = (eligible - summary.n_unclassified) / eligible if eligible > 0 else 0.0
    return by_taxon


def apply_input_read_counts(
    taxon_summaries: Dict[str, TaxonSimSummary],
    n_input_by_taxid: Dict[str, int],
    taxonomy: Optional[Taxonomy] = None,
) -> None:
    """Fold true per-taxon INPUT read counts (from a query FASTA/FASTQ, counted
    independently of whether each read ever produced an assignment row) into
    already-built *taxon_summaries*, populating the ``n_input_reads``/
    ``n_never_aligned``/``recall_of_input``/``mean_tas_of_input`` fields.

    A taxid present in *n_input_by_taxid* but absent from *taxon_summaries*
    (every one of its reads failed to align, so :func:`summarize_by_true_taxon`
    never saw a single score for it) gets a brand-new all-zero summary row
    created here -- this is precisely the "ground-truth taxon with zero rows"
    case: without this, such a taxon doesn't just under-report recall, it's
    invisible from the output entirely, not even countable as a false negative.

    Must be called AFTER any true-negative (dedup-dropped-as-TN) scores are
    already folded into *taxon_summaries* -- e.g. by passing them as
    :func:`score_simulation_from_read_rows`'s own ``extra_scores`` parameter
    rather than appending them and rebuilding ``taxon_summaries`` afterward,
    which would silently discard everything this function populates.

    *n_input_reads* counts every read in the query FASTA/FASTQ that was
    actually fed to alignment -- i.e. the POST-dedup population. True-negative
    (PCR-duplicate) reads are removed from a sample DURING dedup, before that
    FASTA is ever written, so they are never part of *n_input_reads* to begin
    with -- ``n_TN`` and *n_input_reads* count two disjoint populations, and
    ``n_TN`` must not be subtracted from *n_input_reads* (that population
    was never inflated by TN reads in the first place). The population that
    genuinely had an opportunity to align is exactly *n_input_reads* itself;
    of the reads that DID align, ``n_simulated - n_TN`` were real alignment
    attempts (``n_simulated`` also includes any folded-in TN scores, each of
    which never reached alignment at all).

    ``tas_sum``/``divergence_sum`` per taxon aren't retained by
    :func:`summarize_by_true_taxon` (it only returns the already-divided
    means), so they're reconstructed here as ``mean * eligible_scored`` --
    exact, since Python floats keep full precision until formatted for
    display (``taxon_summaries_to_rows()`` is the only place that rounds).
    For a taxon with zero scored reads, ``eligible_scored`` is 0 and the
    reconstructed sum is correctly 0 too, so no special-casing is needed.
    """
    for taxid, n_input in n_input_by_taxid.items():
        summary = taxon_summaries.setdefault(taxid, TaxonSimSummary(taxid=taxid))
        if taxonomy is not None and not summary.name:
            summary.name = taxonomy.name(taxid)
        summary.n_input_reads = n_input

    for summary in taxon_summaries.values():
        if not summary.n_input_reads:
            continue
        eligible_scored = max(summary.n_simulated - summary.n_TN, 0)
        summary.n_never_aligned = max(summary.n_input_reads - eligible_scored, 0)
        eligible_input = summary.n_input_reads
        if eligible_input <= 0:
            continue
        tas_sum = summary.mean_tas * eligible_scored
        summary.recall_of_input = (
            (eligible_input - summary.n_unclassified - summary.n_never_aligned) / eligible_input
        )
        summary.mean_tas_of_input = tas_sum / eligible_input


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
            "fp_specificity": s.fp_specificity or "",
            # Internal only -- consumed by viewer_sqlite.py's simulation_truth
            # writer to build a read_key that actually matches read_assignment
            # (see ReadScore.source_key's docstring). Not part of any TSV
            # writer's explicit fieldnames list, so write_tsv()'s
            # extrasaction="ignore" silently drops it from *.simulation_reads.tsv
            # -- deliberate, this key has no meaning outside this one process.
            "source_key": s.source_key,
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
            "n_FP_moderate_species": summary.n_FP_moderate_species,
            "n_FP_moderate_ancestral": summary.n_FP_moderate_ancestral,
            "n_FP_severe_species": summary.n_FP_severe_species,
            "n_FP_severe_ancestral": summary.n_FP_severe_ancestral,
            "n_unclassified": summary.n_unclassified,
            "n_TN": summary.n_TN,
            "recall": f"{summary.recall:.6g}",
            "divergence": f"{summary.divergence:.6g}",
            "mean_tas": f"{summary.mean_tas:.6g}",
            # 0/0.0 (not a blank string) when no query FASTA was supplied at scoring
            # time -- unambiguous because n_input_reads == 0 is itself the "not
            # populated" signal every consumer must already check before trusting
            # recall_of_input/mean_tas_of_input (same convention as n_TN == 0 meaning
            # "no dedup-dropped accounting done" elsewhere in this module).
            "n_input_reads": summary.n_input_reads,
            "n_never_aligned": summary.n_never_aligned,
            "recall_of_input": f"{summary.recall_of_input:.6g}",
            "mean_tas_of_input": f"{summary.mean_tas_of_input:.6g}",
        })
    rows.sort(key=lambda r: (-r["n_simulated"], r["taxid"]))
    return rows


# ── Called-here tallies (GUI node colouring) ───────────────────────────────
# The per-true-taxon summary above answers "what happened to reads that truly
# came from taxon X". The GUI tree instead colours each node by the outcome of
# the simulated reads that were CALLED AT that node, which needs the same
# per-read (true, called) grading regrouped by CALLED taxid. TN (dropped
# duplicate) and unclassified reads have no called node, so they never appear
# here -- they stay in the per-true-taxon summary only.

CALLED_TALLY_CATEGORIES: Tuple[str, ...] = (
    "TP_exact", "TP_conservative", "pTP", "near_TP", "FP_moderate", "FP_severe",
)  # best-to-worst; also the tie-break order for the dominant category

# A node is painted a flat colour when its dominant called-here category holds
# at least this share of its called simulated reads; below it, the node is
# "mixed" and the GUI shows a pie of the category proportions.
CALLED_PURE_THRESHOLD = 0.95


def called_here_category(category: str, called_is_ancestor_of_true: bool) -> str:
    """Category of a read AT the node it was called to.

    ``categorize_call`` grades relative to the TRUE species, so a call that
    stopped at the true taxon's genus is stored as ``near_TP`` ("right genus,
    wrong species"). Seen from the genus node that call is simply a correct
    ancestor call, so a ``near_TP`` whose called taxon is an ancestor of the
    truth is reported as ``pTP`` here. A ``near_TP`` from a sister-species call
    stays ``near_TP``; every other category is unchanged.
    """
    if category == "near_TP" and called_is_ancestor_of_true:
        return "pTP"
    return category


def called_tally_rows(read_rows: Iterable[Dict[str, object]]) -> List[Dict[str, object]]:
    """Group per-read score rows (``read_scores_to_rows`` shape) into
    ``{called_taxid, true_taxid, category, n}`` tallies, skipping TN/
    unclassified reads and any read without a called taxid."""
    counts: Dict[Tuple[str, str, str], int] = {}
    wanted = set(CALLED_TALLY_CATEGORIES)
    for r in read_rows:
        cat = str(r.get("category") or "")
        called = str(r.get("called_taxid") or "")
        if cat not in wanted or called in ("", "0"):
            continue
        key = (called, str(r.get("true_taxid") or ""), cat)
        counts[key] = counts.get(key, 0) + 1
    return [
        {"called_taxid": c, "true_taxid": t, "category": cat, "n": n}
        for (c, t, cat), n in sorted(counts.items())
    ]


def dominant_called_category(tally: Dict[str, int]) -> Tuple[Optional[str], float]:
    """``(category, share)`` of the largest called-here bucket (ties resolved
    best-to-worst), or ``(None, 0.0)`` for an empty tally."""
    total = sum(int(v) for v in tally.values())
    if total <= 0:
        return None, 0.0
    best, best_n = None, 0
    for cat in CALLED_TALLY_CATEGORIES:
        n = int(tally.get(cat, 0))
        if n > best_n:
            best, best_n = cat, n
    return best, best_n / total


# ── Simulation-variable metadata ────────────────────────────────────────────
# Optional descriptive context for a simulated run -- damage/fragment-length
# parameters, sequencing read length, simulated age, etc. Carried through into
# the .fillet database and GUI as informational context alongside the scores
# above; never read by categorize_call()/score_reads()/score_simulation() --
# it has zero effect on scoring.

SIMULATION_METADATA_FIELDS: Dict[str, str] = {
    # Structured half of this metadata scheme: keys matching gargammel's own
    # CLI parameter names 1:1 where applicable, so values can be copied
    # straight out of a gargammel command line. Any key NOT in this dict is
    # still accepted, stored, and displayed verbatim by
    # parse_simulation_metadata_file() below (the free-form half of this
    # "support both" design) -- it just doesn't get one of these friendly
    # labels in reports/GUI.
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
