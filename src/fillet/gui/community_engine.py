"""Fillet Community Analysis Engine — statistics and data helpers.

All computation is pure Python/numpy/scipy; no Qt dependencies here so this
module is fully testable without a display.

Public API:
    CommunityScope     — dataclass describing which taxa to include
    SampleGroupRegistry — manages sample groupings from metadata
    build_kingdom_map  — walk tree and record each taxon's kingdom lineage
    build_scoped_matrix — DIRECT-read count matrix of the in-scope taxa (disjoint partition of the reads)
    build_scoped_matrix_ex — same, plus the explicit out-of-scope tally (ScopedMatrix)
    find_blank_samples — negative-control / blank sample detection (shared with Analysis mode)
    compute_distance   — distance matrix from a count matrix
    alpha_diversity    — vector of per-sample diversity values
    rarefaction_curve  — per-sample rarefaction for one alpha metric
    run_nmds           — NMDS ordination (non-metric MDS)
    run_pcoa           — PCoA ordination
    run_permanova      — PERMANOVA (Anderson 2001)
    run_anosim         — ANOSIM (Clarke 1993)
    run_betadisper     — multivariate dispersion test (Anderson 2006)
    run_simper         — SIMPER contribution analysis
    species_scores     — taxon-ordination correlations for biplots
    run_envfit         — fit continuous metadata onto ordination coordinates
"""
from __future__ import annotations

import collections
import dataclasses
import hashlib
import math
from typing import Dict, List, Optional, Tuple, Any

import numpy as np

from .. import user_tier as _user_tier
from .evidence_filter import clean_basis, clean_max_tier, clean_min_reads, node_passes_evidence

# ── Rank sets for filtering ────────────────────────────────────────────────────

_RANK_SETS: Dict[str, set] = {
    "all":          set(),   # empty = no filter (all ranks pass)
    "class_below":  {"class", "order", "family", "genus", "species", "subspecies",
                     "varietas", "forma", "strain"},
    "order_below":  {"order", "family", "genus", "species", "subspecies",
                     "varietas", "forma", "strain"},
    "family_below": {"family", "genus", "species", "subspecies",
                     "varietas", "forma", "strain"},
    "genus_below":  {"genus", "species", "subspecies", "varietas", "forma", "strain"},
    "species":      {"species", "subspecies", "varietas", "forma", "strain"},
}

# ── Kingdom filter catalogue ───────────────────────────────────────────────────
#
# Every taxon carries a set of clade tags (see build_kingdom_map): "Bacteria", "Archaea", "Eukaryota", "Viruses",
# "Metazoa", "Viridiplantae", "Fungi", "Vertebrata", "Chordata", "Tunicata", "Cephalochordata".  The tags come from the
# node's taxid (authoritative) or, for the top-level clade ranks only, its name, and are inherited by every descendant.
# This does not depend on the RANK NAME NCBI uses (the 2026-06-11 dump ranks Bacteria / Archaea / Eukaryota "domain",
# Viruses "acellular root" and Vertebrata "clade"; older dumps said "superkingdom").
#
# Each entry: label -> (tags_any, tags_none).  A taxon passes when it carries ANY tag of tags_any (or tags_any is
# None) and NONE of tags_none.
_KINGDOM_FILTER_DEFS: Dict[str, Tuple[Optional[Tuple[str, ...]], Tuple[str, ...]]] = {
    "All organisms":          (None, ()),
    "Bacteria":               (("Bacteria",), ()),
    "Archaea":                (("Archaea",), ()),
    "Prokaryotes":            (("Bacteria", "Archaea"), ()),
    "Eukaryotes":             (("Eukaryota",), ()),
    "Animals (Metazoa)":      (("Metazoa",), ()),
    "Vertebrates":            (("Vertebrata",), ()),
    "Plants (Viridiplantae)": (("Viridiplantae",), ()),
    "Fungi":                  (("Fungi",), ()),
    # Protists = Eukaryota that are not animals, plants or fungi (NCBI has no Protozoa / Chromista kingdoms).
    "Protists":               (("Eukaryota",), ("Metazoa", "Viridiplantae", "Fungi")),
    "Viruses":                (("Viruses",), ()),
}
KINGDOM_FILTER_LABELS = list(_KINGDOM_FILTER_DEFS.keys())

# taxid -> clade tag (authoritative)
_CLADE_TAXIDS: Dict[str, str] = {
    "2": "Bacteria", "2157": "Archaea", "2759": "Eukaryota", "10239": "Viruses",
    "33208": "Metazoa", "33090": "Viridiplantae", "4751": "Fungi",
    "7742": "Vertebrata", "89593": "Vertebrata",     # Vertebrata, Craniata
    "7711": "Chordata", "7712": "Tunicata", "7735": "Cephalochordata",
}
# name -> clade tag, used only when the taxid is not in the table and the rank is a top-level clade rank
_CLADE_NAMES: Dict[str, str] = {
    "bacteria": "Bacteria", "archaea": "Archaea", "eukaryota": "Eukaryota", "viruses": "Viruses",
    "riboviria": "Viruses", "duplodnaviria": "Viruses", "monodnaviria": "Viruses", "varidnaviria": "Viruses",
    "ribozyviria": "Viruses", "adnaviria": "Viruses",
    "metazoa": "Metazoa", "animalia": "Metazoa", "viridiplantae": "Viridiplantae", "fungi": "Fungi",
    "vertebrata": "Vertebrata", "craniata": "Vertebrata", "chordata": "Chordata", "tunicata": "Tunicata",
    "urochordata": "Tunicata", "cephalochordata": "Cephalochordata",
}
_CLADE_NAME_RANKS = {"superkingdom", "domain", "kingdom", "realm", "acellular root", "clade", "phylum", "subphylum",
                     "no rank", "", "subkingdom", "superphylum", "infrakingdom"}
# ranks that open the top level of the tree of life (the old code only knew "superkingdom")
_TOP_LEVEL_RANKS = {"superkingdom", "domain", "acellular root", "realm"}

# ── Authentication filter catalogue ───────────────────────────────────────────

AUTH_FILTER_LABELS = [
    "All assigned",
    "Supported (Tier 1–3)",
    "High confidence (Tier 1–2)",
    "Strictest (Tier 1 only)",
    "Composite ≥ 0.4",
    "Composite ≥ 0.6",
    "Damage confirmed (≥0.05)",
    "Plausible (eco_support)",
]

# ── Rank filter labels ─────────────────────────────────────────────────────────

RANK_FILTER_LABELS: Dict[str, str] = {
    "all":          "All ranks",
    "class_below":  "Class and below",
    "order_below":  "Order and below",
    "family_below": "Family and below",
    "genus_below":  "Genus and below",
    "species":      "Species only",
}

# ── Distance metric catalogue ──────────────────────────────────────────────────

DISTANCE_METRICS = [
    "Bray-Curtis",
    "Horn-Morisita (sedaDNA)",
    "Pearson (sedaDNA)",
    "Jaccard",
    "Aitchison (CLR)",
    "Hellinger",
]

SEDADNA_DEFAULT_METRIC = "Horn-Morisita (sedaDNA)"

# ── Alpha diversity metric catalogue ──────────────────────────────────────────

ALPHA_METRICS = [
    "Shannon H′",
    "Simpson 1-D",
    "Pielou J′ (evenness)",
    "Chao1 ⚠",
    "ACE",
    "Fisher alpha",
    "Good's coverage",
    "Observed richness",
]


# ─────────────────────────────────────────────────────────────────────────────
# CommunityScope
# ─────────────────────────────────────────────────────────────────────────────

@dataclasses.dataclass
class CommunityScope:
    """Defines which taxa are included in the community analysis matrix.

    Attributes
    ----------
    kingdom_filter:
        One of the keys in KINGDOM_FILTER_LABELS. Default "All organisms".
    rank_filter:
        One of the keys in RANK_FILTER_LABELS. Default "genus_below".
    auth_filter:
        One of the values in AUTH_FILTER_LABELS. Default "Supported (Tier 1–3)".
    min_reads:
        Minimum reads a taxon must have, summed over the samples that are
        analysed (the ticked, non-blank samples) -- NOT per sample. The basis
        is ``min_reads_basis``: "direct" (default) counts the reads assigned
        to the taxon itself, "cumulative" the taxon plus everything below it.
        Default 1.
    sedadna_mode:
        When True, changes default distance metric to Horn-Morisita.
    leaf_priority:
        Kept for backward compatibility; ignored. The matrix is always built
        from direct reads, which are a disjoint partition of the classified
        reads, so no read can be counted twice whatever ranks sit between an
        included parent and an included child.
    name:
        Optional preset name for display.
    max_tier:
        Weakest evidence tier admitted (1..6). ``None`` derives it from
        ``auth_filter`` ("Supported" = 3, "High confidence" = 2, "Strictest"
        = 1, everything else 6). T6 (flagged, user-marked or tier 0 of old
        files) is NEVER admitted, whatever else is chosen.
    min_reads_basis:
        "direct" (default) or "cumulative" (see min_reads).
    assign_to_ancestor:
        False (default): the direct reads of a node that is out of scope are
        tallied as out-of-scope reads. True: they are rolled up to the nearest
        INCLUDED ancestor. Reads of T6 / user-T6 taxa are never rolled up.
    """
    kingdom_filter: str = "All organisms"
    rank_filter: str = "genus_below"
    auth_filter: str = "Supported (Tier 1–3)"
    min_reads: int = 1
    sedadna_mode: bool = True
    leaf_priority: bool = True
    name: str = ""
    max_tier: Optional[int] = None
    min_reads_basis: str = "direct"
    assign_to_ancestor: bool = False

    @property
    def default_distance_metric(self) -> str:
        return SEDADNA_DEFAULT_METRIC if self.sedadna_mode else "Bray-Curtis"

    @property
    def effective_max_tier(self) -> int:
        """Weakest tier admitted (explicit ``max_tier`` or the one implied by ``auth_filter``)."""
        if self.max_tier is not None:
            return clean_max_tier(self.max_tier)
        return _AUTH_MAX_TIER.get(self.auth_filter, 6)


#: auth_filter label -> weakest tier admitted
_AUTH_MAX_TIER: Dict[str, int] = {
    "Supported (Tier 1–3)": 3,
    "High confidence (Tier 1–2)": 2,
    "Strictest (Tier 1 only)": 1,
}


def combine_with_evidence_filter(scope: "CommunityScope", evidence_state: Optional[tuple]) -> "CommunityScope":
    """Scope that also obeys the toolbar's evidence filter ``(max_tier, min_reads, basis)`` (None = no toolbar filter).

    The stricter (smaller) tier limit of the two applies; when the toolbar sets a minimum read count it replaces the
    panel's own (and brings its direct / cumulative basis)."""
    if not evidence_state:
        return scope
    mt, mr, bs = evidence_state
    out = dataclasses.replace(scope)
    out.max_tier = min(scope.effective_max_tier, clean_max_tier(mt))
    if clean_min_reads(mr) > 0:
        out.min_reads = clean_min_reads(mr)
        out.min_reads_basis = clean_basis(bs)
    return out


# Preset scope configurations
SCOPE_PRESETS: List[Dict[str, Any]] = [
    {
        "name": "Default (genus+, authenticated)",
        "kingdom_filter": "All organisms",
        "rank_filter": "genus_below",
        "auth_filter": "Supported (Tier 1–3)",
        "min_reads": 1,
        "sedadna_mode": True,
    },
    {
        "name": "Soil bacteria (family+, auth≥0.4)",
        "kingdom_filter": "Bacteria",
        "rank_filter": "family_below",
        "auth_filter": "Composite ≥ 0.4",
        "min_reads": 2,
        "sedadna_mode": True,
    },
    {
        "name": "Megafauna (Animals, species, tier 1-2)",
        "kingdom_filter": "Animals (Metazoa)",
        "rank_filter": "species",
        "auth_filter": "High confidence (Tier 1–2)",
        "min_reads": 3,
        "sedadna_mode": True,
    },
    {
        "name": "Vascular plants (order+, authenticated)",
        "kingdom_filter": "Plants (Viridiplantae)",
        "rank_filter": "order_below",
        "auth_filter": "Supported (Tier 1–3)",
        "min_reads": 2,
        "sedadna_mode": True,
    },
    {
        "name": "Eukaryotes (family+, high confidence)",
        "kingdom_filter": "Eukaryotes",
        "rank_filter": "family_below",
        "auth_filter": "High confidence (Tier 1–2)",
        "min_reads": 2,
        "sedadna_mode": True,
    },
    {
        "name": "All organisms, species, strictest",
        "kingdom_filter": "All organisms",
        "rank_filter": "species",
        "auth_filter": "Strictest (Tier 1 only)",
        "min_reads": 5,
        "sedadna_mode": True,
    },
]


# ─────────────────────────────────────────────────────────────────────────────
# SampleGroupRegistry
# ─────────────────────────────────────────────────────────────────────────────

class SampleGroupRegistry:
    """Manages user-defined and metadata-derived sample groupings.

    Groups are used for coloring/shaping ordination plots and for statistical
    tests (PERMANOVA, ANOSIM, SIMPER).
    """

    # Default palette for groups
    _DEFAULT_COLORS = [
        "#4e79a7", "#f28e2b", "#e15759", "#76b7b2", "#59a14f",
        "#edc948", "#b07aa1", "#ff9da7", "#9c755f", "#bab0ac",
        "#17becf", "#bcbd22", "#d62728", "#9467bd", "#8c564b",
    ]
    _DEFAULT_SHAPES = ["o", "s", "^", "D", "v", "P", "*", "h", "X", "<", ">", "p", "8"]

    # Metadata fields recognized for grouping
    META_FIELDS = [
        "site_name",
        "batch_id",
        "library_type",
        "control_type",
        "sample_age_type",
        "platform",
        "sample_id",
        "age_BP_bin",   # derived: quantile-binned age
    ]

    def __init__(self) -> None:
        self._samples: List[str] = []
        self._metadata: Dict[str, Dict[str, Any]] = {}  # sample_id → metadata dict
        self._manual_groups: Dict[str, List[str]] = {}  # group_name → [sample_ids]
        self._colors: Dict[str, str] = {}   # group_name → hex
        self._shapes: Dict[str, str] = {}   # group_name → marker

    def load_metadata(self, metadata: Dict[str, Dict[str, Any]]) -> None:
        """Set per-sample metadata dict (library_id → {age_BP, site_name, ...})."""
        self._metadata = dict(metadata)

    def set_samples(self, samples: List[str]) -> None:
        self._samples = list(samples)

    def available_group_fields(self) -> List[str]:
        """Return metadata fields that have at least two distinct values."""
        available = []
        for field in self.META_FIELDS:
            vals = {(self._metadata.get(s) or {}).get(field) for s in self._samples}
            vals.discard(None)
            vals.discard("")
            if len(vals) >= 2:
                available.append(field)
        return available

    def get_grouping(self, field: str) -> Dict[str, str]:
        """Return {sample_id: group_label} for a metadata field.

        If field is "manual", uses the manually defined groups.
        For numeric fields (age_BP), bins into quartiles.
        """
        if field == "manual":
            result = {}
            for g, sids in self._manual_groups.items():
                for sid in sids:
                    result[sid] = g
            # Ungrouped samples → "Other"
            for sid in self._samples:
                if sid not in result:
                    result[sid] = "Other"
            return result

        if field == "age_BP_bin":
            return self._age_bins()

        result = {}
        for sid in self._samples:
            val = (self._metadata.get(sid) or {}).get(field)
            result[sid] = str(val) if val is not None and val != "" else "Unknown"
        return result

    def _age_bins(self) -> Dict[str, str]:
        ages = {}
        for sid in self._samples:
            v = (self._metadata.get(sid) or {}).get("age_BP")
            try:
                ages[sid] = float(v)
            except (TypeError, ValueError):
                ages[sid] = None
        vals = [v for v in ages.values() if v is not None]
        if len(vals) < 4:
            return {s: "Unknown" if ages[s] is None else "All" for s in self._samples}
        q1, q2, q3 = np.percentile(vals, [25, 50, 75])
        labels = []
        for sid in self._samples:
            v = ages.get(sid)
            if v is None:
                labels.append((sid, "Unknown"))
            elif v <= q1:
                labels.append((sid, f"Recent (≤{int(q1)} BP)"))
            elif v <= q2:
                labels.append((sid, f"Young ({int(q1)}–{int(q2)} BP)"))
            elif v <= q3:
                labels.append((sid, f"Mid ({int(q2)}–{int(q3)} BP)"))
            else:
                labels.append((sid, f"Old (>{int(q3)} BP)"))
        return dict(labels)

    def set_manual_groups(self, groups: Dict[str, List[str]]) -> None:
        self._manual_groups = dict(groups)

    def get_continuous_metadata(self, field: str) -> Optional[List[float]]:
        """Return ordered list of float values for continuous metadata (e.g. age_BP).

        Returns None if field not available or not numeric.
        Order matches self._samples.
        """
        result = []
        for sid in self._samples:
            v = (self._metadata.get(sid) or {}).get(field)
            try:
                result.append(float(v))
            except (TypeError, ValueError):
                return None  # any missing value: bail out
        return result

    def group_colors(self, grouping: Dict[str, str]) -> Dict[str, str]:
        """Return {group_label: hex_color} for all groups in grouping."""
        labels = sorted(set(grouping.values()))
        return {
            g: (self._colors.get(g) or self._DEFAULT_COLORS[i % len(self._DEFAULT_COLORS)])
            for i, g in enumerate(labels)
        }

    def group_shapes(self, grouping: Dict[str, str]) -> Dict[str, str]:
        """Return {group_label: marker} for all groups."""
        labels = sorted(set(grouping.values()))
        return {
            g: (self._shapes.get(g) or self._DEFAULT_SHAPES[i % len(self._DEFAULT_SHAPES)])
            for i, g in enumerate(labels)
        }

    def set_group_color(self, group: str, color: str) -> None:
        self._colors[group] = color

    def set_group_shape(self, group: str, shape: str) -> None:
        self._shapes[group] = shape


# ─────────────────────────────────────────────────────────────────────────────
# Kingdom lineage mapping
# ─────────────────────────────────────────────────────────────────────────────

def build_kingdom_map(tree_data: Optional[dict]) -> Dict[str, Dict[str, Any]]:
    """Walk the full tree (with internal nodes) and return a dict
    taxid -> {superkingdom, kingdom, phylum, clades} for each node.

    ``superkingdom`` is the name of the top-level clade (rank superkingdom, domain, realm or acellular root: the
    2026-06-11 NCBI dump says "domain" for Bacteria / Archaea / Eukaryota and "acellular root" for Viruses); ``kingdom``
    and ``phylum`` are the nearest kingdom / phylum ancestors; ``clades`` is the frozenset of clade tags the taxon sits
    in (see ``_KINGDOM_FILTER_DEFS``), inherited by every descendant. Unknown levels are empty strings.
    """
    result: Dict[str, Dict[str, Any]] = {}
    if tree_data is None:
        return result
    empty: frozenset = frozenset()
    stack = [(tree_data, "", "", "", empty)]
    while stack:
        node, sk, k, ph, clades = stack.pop()
        rank = (node.get("rank") or "").lower()
        name = node.get("name") or ""
        taxid = str(node.get("taxid", ""))
        if rank in _TOP_LEVEL_RANKS:
            # a realm below an acellular root (Riboviria below Viruses) must not replace the top-level name
            if not (rank == "realm" and sk):
                sk = name
                k = ""
                ph = ""
        elif rank == "kingdom":
            k = name
            ph = ""
        elif rank == "phylum":
            ph = name
        tag = _CLADE_TAXIDS.get(taxid)
        if tag is None and rank in _CLADE_NAME_RANKS:
            tag = _CLADE_NAMES.get(name.strip().lower())
        if tag is not None and tag not in clades:
            clades = clades | {tag}
        result[taxid] = {"superkingdom": sk, "kingdom": k, "phylum": ph, "clades": clades}
        for child in node.get("children") or []:
            stack.append((child, sk, k, ph, clades))
    return result


# ─────────────────────────────────────────────────────────────────────────────
# Scope filtering helpers
# ─────────────────────────────────────────────────────────────────────────────

def _node_auth_tier(node: dict) -> Optional[int]:
    """EFFECTIVE tier of a node (the user's T6 marks, applied to the in-memory tree by user_tier, are already in it)."""
    t = _user_tier.effective_tier(node.get("metrics"))
    return None if t is None else int(t)


def _is_t6(tier: Optional[int]) -> bool:
    """T6 = flagged / blank-associated / user-marked; tier 0 in files made by older versions means the same."""
    return tier is not None and int(tier) in (0, 6)


def _node_composite(node: dict) -> float:
    v = (node.get("metrics") or {}).get("composite_authenticity")
    try:
        return float(v)
    except (TypeError, ValueError):
        return 0.0


def _node_damage(node: dict) -> float:
    v = (node.get("metrics") or {}).get("mean_damage_score")
    try:
        return float(v)
    except (TypeError, ValueError):
        return 0.0


def _node_hard_reads(node: dict) -> int:
    v = (node.get("metrics") or {}).get("hard_reads")
    try:
        return int(v)
    except (TypeError, ValueError):
        return 0


def _node_direct_hard_reads(node: dict) -> int:
    v = (node.get("metrics") or {}).get("direct_hard_reads")
    try:
        return int(v)
    except (TypeError, ValueError):
        return 0


def _node_eco_support(node: dict) -> bool:
    v = (node.get("metrics") or {}).get("eco_support")
    return bool(v)


def _passes_auth(node: dict, auth_filter: str, max_tier: Optional[int] = None) -> bool:
    """Evidence rule of one taxon for an ``auth_filter`` label (and, optionally, an explicit weakest tier).

    T6 (flagged, user-marked, or tier 0 of older files) NEVER passes, whichever label is chosen: Composite, Damage and
    Plausible are extra conditions on top of the tier rule, not ways around it. Tier rules use the effective tier and the
    evidence filter's semantics (a taxon with no tier at all is not hidden by the tier limit)."""
    tier = _node_auth_tier(node)
    if _is_t6(tier):
        return False
    mt = max_tier if max_tier is not None else _AUTH_MAX_TIER.get(auth_filter, 6)
    if not node_passes_evidence(tier, 0, 0, max_tier=mt, min_reads=0):
        return False
    if auth_filter == "Composite ≥ 0.4":
        return _node_composite(node) >= 0.4
    if auth_filter == "Composite ≥ 0.6":
        return _node_composite(node) >= 0.6
    if auth_filter == "Damage confirmed (≥0.05)":
        return _node_damage(node) >= 0.05
    if auth_filter == "Plausible (eco_support)":
        return _node_eco_support(node)
    return True


def _passes_kingdom(taxid: str, kingdom_filter: str,
                    kmap: Dict[str, Dict[str, Any]]) -> bool:
    if kingdom_filter == "All organisms":
        return True
    fdef = _KINGDOM_FILTER_DEFS.get(kingdom_filter)
    if fdef is None:
        return True
    any_of, none_of = fdef
    if any_of is None:
        return True
    clades = (kmap.get(taxid) or {}).get("clades") or frozenset()
    if not any(t in clades for t in any_of):
        # pruned trees may lack the Vertebrata clade node: chordates that are not tunicates / lancelets count
        if kingdom_filter == "Vertebrates":
            return ("Chordata" in clades and "Tunicata" not in clades and "Cephalochordata" not in clades)
        return False
    if any(t in clades for t in none_of):
        return False
    if kingdom_filter == "Protists" and taxid == "2759":
        return False          # the Eukaryota node itself is not a protist
    return True


def _passes_rank(node: dict, rank_filter: str) -> bool:
    rank_set = _RANK_SETS.get(rank_filter, set())
    if not rank_set:  # "all" — no filter
        return True
    rank = (node.get("rank") or "").lower().replace(" ", "")
    return rank in rank_set


def _walk_tree_all(node: dict, out: list) -> None:
    out.append(node)
    for child in node.get("children") or []:
        _walk_tree_all(child, out)


def find_blank_samples(nodes: List[dict], samples: List[str]) -> set:
    """Samples flagged as negative controls / blanks (``is_negative_control`` on any taxon's per-sample metrics).

    Shared by Analysis mode (``AnalysisPanel._find_blank_samples``) and Community mode, so both agree on what a blank is."""
    want = set(samples)
    found: set = set()
    for n in nodes:
        by_s = (n.get("metrics") or {}).get("by_sample") or {}
        for sid, sm in by_s.items():
            if sid in want and sid not in found and (sm or {}).get("is_negative_control"):
                found.add(sid)
        if len(found) == len(want):
            break
    return found


@dataclasses.dataclass
class ScopedMatrix:
    """Result of :func:`build_scoped_matrix_ex`.

    ``matrix`` rows are taxa, columns ``samples``; every cell is a count of DIRECT reads. For every sample the invariant is
    ``matrix[:, j].sum() + out_of_scope[j] == total_direct[j]`` (equality: nothing is counted twice or lost).
    ``flagged`` (reads of T6 / user-T6 taxa) and ``rolled`` (reads moved to an included ancestor) are parts of
    ``out_of_scope`` and of ``matrix`` respectively, reported for the status line."""
    labels: List[str]
    matrix: np.ndarray
    nodes: List[dict]
    samples: List[str]
    out_of_scope: np.ndarray
    flagged: np.ndarray
    rolled: np.ndarray
    total_direct: np.ndarray

    def in_scope_reads(self) -> int:
        return int(self.matrix.sum())

    def out_of_scope_reads(self) -> int:
        return int(self.out_of_scope.sum())

    def total_reads(self) -> int:
        return int(self.total_direct.sum())


def _direct_vector(node: dict, samples: List[str]) -> np.ndarray:
    """Per-sample DIRECT read counts of a node (reads assigned to the taxon itself).

    Files without ``direct_hard_reads`` fall back to cumulative minus the children's cumulative reads."""
    by_s = (node.get("metrics") or {}).get("by_sample") or {}
    out = np.zeros(len(samples), dtype=np.int64)
    kids = [c for c in (node.get("children") or []) if c.get("rank") != "virtual" and not c.get("is_virtual_node")]
    for j, sid in enumerate(samples):
        e = by_s.get(sid) or {}
        v = e.get("direct_hard_reads")
        try:
            out[j] = int(v)
            continue
        except (TypeError, ValueError):
            pass
        try:
            cum = int(e.get("hard_reads"))
        except (TypeError, ValueError):
            continue
        sub = 0
        for c in kids:
            ce_ = ((c.get("metrics") or {}).get("by_sample") or {}).get(sid) or {}
            try:
                sub += int(ce_.get("hard_reads"))
            except (TypeError, ValueError):
                pass
        out[j] = max(0, cum - sub)
    return out


def _cumulative_vector(node: dict, samples: List[str]) -> np.ndarray:
    by_s = (node.get("metrics") or {}).get("by_sample") or {}
    out = np.zeros(len(samples), dtype=np.int64)
    for j, sid in enumerate(samples):
        try:
            out[j] = int((by_s.get(sid) or {}).get("hard_reads"))
        except (TypeError, ValueError):
            pass
    return out


def build_scoped_matrix_ex(
    tree_data: Optional[dict],
    samples: List[str],
    scope: CommunityScope,
    kingdom_map: Optional[Dict[str, Dict[str, Any]]] = None,
) -> ScopedMatrix:
    """Build the taxa x samples DIRECT-read matrix of the in-scope taxa, with an explicit out-of-scope tally.

    Direct reads (reads assigned to a taxon itself) are a disjoint partition of the classified reads, so a taxon's row
    never contains the reads of any descendant, whatever ranks lie between included nodes (subfamily, subgenus, clade, no
    rank, ...). A node is IN scope when its rank, kingdom, effective evidence tier (T6 never), extra authenticity
    condition and read count (over ``samples`` only, direct or cumulative per ``scope.min_reads_basis``) all pass. The
    direct reads of every other node are tallied as out of scope, or, with ``scope.assign_to_ancestor``, rolled up to the
    nearest included ancestor -- except the reads of T6 / user-T6 taxa, which are never rolled up into anything."""
    samples = list(samples)
    n_s = len(samples)
    if tree_data is None or not samples:
        z = np.zeros(n_s, dtype=np.int64)
        return ScopedMatrix([], np.zeros((0, n_s), dtype=np.int64), [], samples, z.copy(), z.copy(), z.copy(), z.copy())
    if kingdom_map is None:
        kingdom_map = build_kingdom_map(tree_data)

    mt = scope.effective_max_tier
    min_reads = clean_min_reads(scope.min_reads)
    basis = clean_basis(scope.min_reads_basis)

    rows_direct: List[np.ndarray] = []
    row_nodes: List[dict] = []
    row_has_child: List[bool] = []
    out_of_scope = np.zeros(n_s, dtype=np.int64)
    flagged = np.zeros(n_s, dtype=np.int64)
    rolled = np.zeros(n_s, dtype=np.int64)
    total = np.zeros(n_s, dtype=np.int64)

    stack: List[Tuple[dict, Optional[int]]] = [(tree_data, None)]
    while stack:
        node, anc = stack.pop()
        if node.get("rank") == "virtual" or node.get("is_virtual_node"):
            continue                       # the virtual Unclassified branch holds no classified reads
        taxid = str(node.get("taxid", ""))
        direct = _direct_vector(node, samples)
        total += direct
        tier = _node_auth_tier(node)
        t6 = _is_t6(tier)
        include = (
            taxid not in ("1", "")
            and _passes_rank(node, scope.rank_filter)
            and _passes_kingdom(taxid, scope.kingdom_filter, kingdom_map)
            and not t6
            and _passes_auth(node, scope.auth_filter, max_tier=mt)
            and node_passes_evidence(
                tier, int(direct.sum()), int(_cumulative_vector(node, samples).sum()) if basis == "cumulative" else 0,
                max_tier=6, min_reads=min_reads, basis=basis)
        )
        here = anc
        if include:
            here = len(rows_direct)
            rows_direct.append(direct.copy())
            row_nodes.append(node)
            row_has_child.append(False)
            if anc is not None:
                row_has_child[anc] = True
        elif t6:
            out_of_scope += direct
            flagged += direct
        elif scope.assign_to_ancestor and anc is not None:
            rows_direct[anc] += direct
            rolled += direct
        else:
            out_of_scope += direct
        for child in reversed(node.get("children") or []):
            stack.append((child, here))     # reversed: rows come out in depth-first, top-down order

    if not rows_direct:
        return ScopedMatrix([], np.zeros((0, n_s), dtype=np.int64), [], samples, out_of_scope, flagged, rolled, total)

    mat = np.vstack(rows_direct)
    labels: List[str] = []
    for node, has_child in zip(row_nodes, row_has_child):
        label = node.get("name") or str(node.get("taxid", "?"))
        if has_child:
            rank = (node.get("rank") or "").lower()
            label = (f"{label} (unresolved below {rank})" if rank not in ("", "no rank", "clade")
                     else f"{label} (direct reads)")
        labels.append(label)

    keep = mat.sum(axis=1) > 0
    if not keep.all():
        # reads of a dropped row are zero by construction, so the partition invariant is unaffected
        mat = mat[keep]
        labels = [l for l, k in zip(labels, keep) if k]
        row_nodes = [n for n, k in zip(row_nodes, keep) if k]
    return ScopedMatrix(labels, mat.astype(np.int64), row_nodes, samples, out_of_scope, flagged, rolled, total)


def build_scoped_matrix(
    tree_data: Optional[dict],
    samples: List[str],
    scope: CommunityScope,
    kingdom_map: Optional[Dict[str, Dict[str, Any]]] = None,
) -> Tuple[List[str], np.ndarray, List[dict]]:
    """Filter tree nodes by scope and build a taxa × samples DIRECT-read count matrix.

    See :func:`build_scoped_matrix_ex` (which also returns the out-of-scope tally) for the semantics.

    Returns
    -------
    taxa_labels : List[str]
        Display names for each taxon (row).
    matrix : np.ndarray
        Shape (n_taxa, n_samples), dtype int64. Row = taxon, col = sample.
    nodes : List[dict]
        The filtered node dicts corresponding to each row.
    """
    sm = build_scoped_matrix_ex(tree_data, samples, scope, kingdom_map)
    return sm.labels, sm.matrix, sm.nodes


# ─────────────────────────────────────────────────────────────────────────────
# Distance metrics
# ─────────────────────────────────────────────────────────────────────────────

def _bray_curtis_d(mat: np.ndarray) -> np.ndarray:
    n = mat.shape[1]
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            s = np.abs(mat[:, i].astype(float) - mat[:, j].astype(float)).sum()
            t = (mat[:, i] + mat[:, j]).astype(float).sum()
            d = s / t if t > 0 else 0.0
            D[i, j] = D[j, i] = d
    return D


def _jaccard_d(mat: np.ndarray) -> np.ndarray:
    p = (mat > 0).astype(float)
    n = p.shape[1]
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            u = ((p[:, i] + p[:, j]) > 0).sum()
            s = ((p[:, i] > 0) & (p[:, j] > 0)).sum()
            D[i, j] = D[j, i] = (1 - s / u) if u > 0 else 0.0
    return D


def _aitchison_d(mat: np.ndarray) -> np.ndarray:
    pseudo = mat.astype(float) + 0.5
    totals = pseudo.sum(axis=0, keepdims=True)
    totals[totals == 0] = 1
    props = pseudo / totals
    log_p = np.log(props)
    clr = log_p - log_p.mean(axis=0, keepdims=True)
    n = clr.shape[1]
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            d = np.sqrt(((clr[:, i] - clr[:, j]) ** 2).sum())
            D[i, j] = D[j, i] = d
    return D


def _hellinger_d(mat: np.ndarray) -> np.ndarray:
    totals = mat.sum(axis=0, keepdims=True).astype(float)
    totals[totals == 0] = 1
    h = np.sqrt(mat.astype(float) / totals)
    n = h.shape[1]
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            # vegan's "hellinger" distance divided by sqrt(2), so the range is [0, 1] like the other metrics
            d = np.sqrt(((h[:, i] - h[:, j]) ** 2).sum()) / math.sqrt(2)
            D[i, j] = D[j, i] = d
    return D


def _horn_d(mat: np.ndarray) -> np.ndarray:
    """Horn-Morisita distance. Recommended for sedaDNA (robust to unequal depth)."""
    n = mat.shape[1]
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            pi = mat[:, i].astype(float)
            pj = mat[:, j].astype(float)
            si = pi.sum()
            sj = pj.sum()
            if si == 0 or sj == 0:
                # empty vs non-empty: maximal; empty vs empty: identical (the same convention as Bray-Curtis,
                # Jaccard and Hellinger, so a sample with no reads in scope behaves the same under every metric)
                D[i, j] = D[j, i] = 0.0 if (si == 0 and sj == 0) else 1.0
                continue
            pi = pi / si
            pj = pj / sj
            num = 2.0 * (pi * pj).sum()
            denom = (pi ** 2).sum() + (pj ** 2).sum()
            overlap = num / denom if denom > 0 else 0.0
            D[i, j] = D[j, i] = 1.0 - overlap
    return D


def _pearson_d(mat: np.ndarray) -> np.ndarray:
    """Pearson correlation dissimilarity (1 - r of the proportion profiles). Good sedaDNA alternative to Bray-Curtis.

    r is undefined for a profile with no variance (an empty sample, or equal proportions of every taxon): such a pair
    is given the maximal distance 1.0 (r = 0), unless the two profiles are identical (distance 0). Never NaN, so the
    ordination downstream cannot be broken by it."""
    totals = mat.sum(axis=0, keepdims=True).astype(float)
    totals[totals == 0] = 1
    props = (mat.astype(float) / totals).T                 # samples x taxa
    n = props.shape[0]
    D = np.zeros((n, n))
    centred = props - props.mean(axis=1, keepdims=True)
    norms = np.sqrt((centred ** 2).sum(axis=1))
    flat = norms < 1e-12
    for i in range(n):
        for j in range(i + 1, n):
            if flat[i] or flat[j]:
                d = 0.0 if np.allclose(props[i], props[j], rtol=0, atol=1e-12) else 1.0
            else:
                d = 1.0 - float(centred[i] @ centred[j]) / (norms[i] * norms[j])
            D[i, j] = D[j, i] = min(max(d, 0.0), 2.0)
    return D


def compute_distance(mat: np.ndarray, metric: str) -> np.ndarray:
    """Compute pairwise distance matrix from a taxa × samples count matrix."""
    if metric == "Bray-Curtis":
        return _bray_curtis_d(mat)
    if metric in ("Horn-Morisita (sedaDNA)", "Horn"):
        return _horn_d(mat)
    if metric in ("Pearson (sedaDNA)", "Pearson"):
        return _pearson_d(mat)
    if metric == "Jaccard":
        return _jaccard_d(mat)
    if metric in ("Aitchison (CLR)", "Aitchison"):
        return _aitchison_d(mat)
    if metric == "Hellinger":
        return _hellinger_d(mat)
    return _bray_curtis_d(mat)


# ── small results cache (the four plot slots and the stats bar all ask for the same distances / curves) ──────────

_CACHE_SIZE = 16
_CACHE: "collections.OrderedDict[tuple, Any]" = collections.OrderedDict()


def matrix_key(mat: np.ndarray) -> tuple:
    """Hashable identity of a count matrix (shape + content digest)."""
    a = np.ascontiguousarray(mat)
    return (a.shape, str(a.dtype), hashlib.blake2b(a.tobytes(), digest_size=16).hexdigest())


def _cache_get(key: tuple):
    if key in _CACHE:
        _CACHE.move_to_end(key)
        return _CACHE[key]
    return None


def _cache_put(key: tuple, value: Any) -> None:
    _CACHE[key] = value
    _CACHE.move_to_end(key)
    while len(_CACHE) > _CACHE_SIZE:
        _CACHE.popitem(last=False)


def clear_cache() -> None:
    _CACHE.clear()


def compute_distance_cached(mat: np.ndarray, metric: str) -> np.ndarray:
    """:func:`compute_distance` memoised on (metric, matrix content). The returned array must not be modified."""
    key = ("dist", metric, matrix_key(mat))
    hit = _cache_get(key)
    if hit is None:
        hit = compute_distance(mat, metric)
        hit.setflags(write=False)
        _cache_put(key, hit)
    return hit


# ─────────────────────────────────────────────────────────────────────────────
# Alpha diversity
# ─────────────────────────────────────────────────────────────────────────────

def _shannon(col: np.ndarray) -> float:
    p = col[col > 0].astype(float)
    p = p / p.sum()
    return float(-np.sum(p * np.log(p + 1e-300)))


def _simpson(col: np.ndarray) -> float:
    p = col[col > 0].astype(float)
    p = p / p.sum()
    return float(1 - np.sum(p ** 2))


def _pielou(col: np.ndarray) -> float:
    s = (col > 0).sum()
    if s <= 1:
        return 0.0
    h = _shannon(col)
    return h / math.log(s)


def _chao1(col: np.ndarray) -> float:
    c = col[col > 0]
    s_obs = len(c)
    f1 = int((c == 1).sum())
    f2 = int((c == 2).sum())
    if f2 > 0:
        return float(s_obs + f1 * f1 / (2.0 * f2))
    elif f1 > 0:
        return float(s_obs + f1 * (f1 - 1) / 2.0)
    return float(s_obs)


def _ace(col: np.ndarray) -> float:
    c = col[col > 0]
    rare = c[c <= 10]
    abund = c[c > 10]
    if len(rare) == 0:
        return float(len(c))
    n_rare = float(rare.sum())
    f1 = float((rare == 1).sum())
    c_ace = max(1.0 - f1 / n_rare, 1e-6) if n_rare > 0 else 1.0
    # squared CV of rare species
    if n_rare > 1 and c_ace > 0:
        inner = sum(float(i) * (i - 1) * float((rare == i).sum())
                    for i in range(2, 11))
        gamma2 = max(0.0, len(rare) * inner / (c_ace * n_rare * (n_rare - 1)) - 1.0)
    else:
        gamma2 = 0.0
    s_ace = len(abund) + len(rare) / c_ace + f1 * gamma2 / c_ace
    return float(max(s_ace, len(c)))


def _goods(col: np.ndarray) -> float:
    c = col[col > 0]
    n = float(c.sum())
    if n == 0:
        return 0.0
    f1 = float((c == 1).sum())
    return float(1.0 - f1 / n)


def _fisher_alpha(col: np.ndarray) -> float:
    c = col[col > 0]
    n = float(c.sum())
    s = float(len(c))
    if n == 0 or s == 0:
        return 0.0
    # Solve S = a * ln(1 + n/a) via Newton-Raphson
    a = max(s / math.log(1.0 + n / max(s, 1.0)), 0.01)
    for _ in range(200):
        fa = a * math.log(1.0 + n / a) - s
        dfa = math.log(1.0 + n / a) - n / (a + n)
        if abs(dfa) < 1e-12:
            break
        a = a - fa / dfa
        if a <= 0:
            a = 0.01
    return float(max(a, 0.0))


def _observed(col: np.ndarray) -> float:
    return float((col > 0).sum())


_ALPHA_FN = {
    "Shannon H′":            _shannon,
    "Simpson 1-D":           _simpson,
    "Pielou J′ (evenness)":  _pielou,
    "Chao1 ⚠":              _chao1,
    "ACE":                   _ace,
    "Fisher alpha":          _fisher_alpha,
    "Good's coverage":       _goods,
    "Observed richness":     _observed,
}


def alpha_diversity(mat: np.ndarray, metric: str) -> np.ndarray:
    """Return a 1-D array of diversity values, one per column (sample).

    A sample with no reads in scope (all-zero column) has NO defined diversity: every index is NaN for it, except
    "Observed richness" (0). Callers drop such samples with a notice (see :func:`empty_sample_mask`) rather than plot a
    made-up value (the old Simpson of an empty sample was the maximum, 1.0)."""
    fn = _ALPHA_FN.get(metric, _shannon)
    out = np.empty(mat.shape[1], dtype=float)
    for j in range(mat.shape[1]):
        col = mat[:, j]
        if not (col > 0).any():
            out[j] = 0.0 if fn is _observed else float("nan")
        else:
            out[j] = fn(col)
    return out


def empty_sample_mask(mat: np.ndarray) -> np.ndarray:
    """Boolean array, True for every sample (column) with no reads in scope."""
    if mat.size == 0:
        return np.zeros(mat.shape[1] if mat.ndim == 2 else 0, dtype=bool)
    return ~(mat > 0).any(axis=0)


def _expected_richness_many(total: int, counts: np.ndarray, depths) -> np.ndarray:
    """Vectorised Hurlbert expected richness at several depths at once (see :func:`_expected_richness`).

    Species with the same count contribute identically, so the work is (distinct counts) x (depths) log-gamma
    evaluations, not (species) x (depths): 10 000 taxa need a few hundred, not 260 000."""
    from scipy.special import gammaln

    depths = np.asarray(depths, dtype=np.int64)
    out = np.zeros(len(depths), dtype=float)
    counts = np.asarray(counts, dtype=np.int64)
    counts = counts[counts > 0]
    s_obs = float(len(counts))
    if s_obs == 0:
        return out
    uniq, mult = np.unique(counts, return_counts=True)
    d = np.minimum(depths, total)
    log_base = gammaln(total + 1.0) - gammaln(total - d + 1.0)                       # (D,)
    rem = (total - uniq).astype(float)[:, None]                                       # (U, 1)
    dd = d.astype(float)[None, :]                                                     # (1, D)
    valid = rem >= dd                                                                 # species surely present otherwise
    with np.errstate(invalid="ignore"):
        log_ratio = gammaln(rem + 1.0) - gammaln(np.where(valid, rem - dd, 0.0) + 1.0) - log_base[None, :]
    absent = np.where(valid, np.exp(log_ratio), 0.0)                                  # (U, D)
    out = s_obs - (mult[:, None] * absent).sum(axis=0)
    out = np.where(d <= 0, 0.0, out)
    out = np.where(d >= total, s_obs, out)
    return out


def _expected_richness(total: int, counts: np.ndarray, d: int) -> float:
    """Hurlbert's (1971) analytical expected species richness in a random
    sample of size d drawn without replacement from a community of `total`
    individuals with per-species counts `counts` (nonzero counts only):

        E[S(d)] = S - sum_i [C(N - n_i, d) / C(N, d)]

    i.e. total species minus, for each species, the probability that NONE
    of its n_i individuals land in the sample. Exact and deterministic --
    matches R's vegan::rarefy -- so a rarefaction curve at a given depth
    always returns the identical value, not a fresh random subsample.
    """
    if d <= 0:
        return 0.0
    return float(_expected_richness_many(total, counts, [d])[0])


def rarefaction_curve(
    col: np.ndarray,
    steps: int = 20,
    rng: Optional[np.random.Generator] = None,
) -> Tuple[List[int], List[float]]:
    """Rarefaction curve for one sample column. Returns (depths, richness).

    Uses Hurlbert's (1971) analytical expected-richness formula rather than
    a single random subsampling draw per depth -- the previous single-draw
    approach added avoidable stochastic jaggedness to a curve otherwise
    presented as smooth/deterministic (repeated calls at the same depth
    could return different richness values purely from sampling noise).
    `rng` is accepted for backward compatibility with existing callers but
    no longer used -- the analytical formula has no randomness to seed.
    """
    total = int(col.sum())
    if total == 0:
        return [0], [0.0]
    depths_f = [i * total / steps for i in range(steps + 1)]
    depths = sorted(set(int(x) for x in depths_f))
    counts = np.asarray(col, dtype=np.int64)
    richness = _expected_richness_many(total, counts[counts > 0], depths)
    return depths, [float(v) for v in richness]


def rarefaction_curves(mat: np.ndarray, steps: int = 25) -> List[Tuple[List[int], List[float]]]:
    """:func:`rarefaction_curve` of every column, memoised on the matrix content (a redraw of an unchanged matrix is free)."""
    key = ("rare", int(steps), matrix_key(mat))
    hit = _cache_get(key)
    if hit is None:
        hit = [rarefaction_curve(mat[:, j], steps=steps) for j in range(mat.shape[1])]
        _cache_put(key, hit)
    return hit


def rarefaction_plateau(depths: List[int], richness: List[float]) -> bool:
    """Return True if the curve has reached a plateau (slope < 0.5 sp/100 reads)."""
    if len(depths) < 4:
        return False
    # Estimate slope in final 10% of depth range
    cutoff = depths[-1] * 0.90
    late_idx = [i for i, d in enumerate(depths) if d >= cutoff]
    if len(late_idx) < 2:
        return False
    d1, r1 = depths[late_idx[0]], richness[late_idx[0]]
    d2, r2 = depths[late_idx[-1]], richness[late_idx[-1]]
    if d2 == d1:
        return True
    slope = (r2 - r1) / ((d2 - d1) / 100.0)
    return abs(slope) < 0.5


# ─────────────────────────────────────────────────────────────────────────────
# Ordination
# ─────────────────────────────────────────────────────────────────────────────

def run_pcoa(D: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Principal Coordinates Analysis on a distance matrix.

    Returns
    -------
    coords : np.ndarray  shape (n, n_positive_eigenvalues)
    var_explained : np.ndarray  proportion of variance per axis
    """
    n = D.shape[0]
    if n < 3:
        return np.zeros((n, 2)), np.array([0.5, 0.5])
    D2 = D ** 2
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ D2 @ J
    vals, vecs = np.linalg.eigh(B)
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:, order]
    pos = vals > 1e-10
    vals_p, vecs_p = vals[pos], vecs[:, pos]
    if vals_p.sum() == 0:
        return np.zeros((n, 2)), np.array([0.5, 0.5])
    coords = vecs_p * np.sqrt(vals_p)
    var_exp = vals_p / vals_p.sum()
    return coords, var_exp


#: Kruskal stress-1 bands (Clarke 1993): < 0.05 excellent, < 0.10 good, < 0.20 acceptable (usable with care), above: poor.
NMDS_STRESS_BANDS = ((0.05, "excellent"), (0.10, "good"), (0.20, "acceptable"))
#: fixed seed of the random starts, so the same distances always give the same ordination
NMDS_SEED = 42


def nmds_stress_band(stress: Optional[float]) -> str:
    """'excellent' / 'good' / 'acceptable' / 'poor' for a Kruskal stress-1 value ('' when there is no stress)."""
    if stress is None or not np.isfinite(stress):
        return ""
    for limit, name in NMDS_STRESS_BANDS:
        if stress < limit:
            return name
    return "poor"


def nmds_available() -> bool:
    """True when scikit-learn (its SMACOF solver) can be imported."""
    try:
        from sklearn.manifold import smacof  # noqa: F401
        return True
    except ImportError:
        return False


def _isotonic_increasing(y: np.ndarray) -> np.ndarray:
    """Monotone non-decreasing least-squares fit (pool adjacent violators)."""
    try:
        from scipy.optimize import isotonic_regression      # scipy >= 1.12
        return np.asarray(isotonic_regression(y, increasing=True).x, dtype=float)
    except ImportError:
        pass
    vals: List[float] = []
    wts: List[int] = []
    for v in np.asarray(y, dtype=float):
        vals.append(float(v))
        wts.append(1)
        while len(vals) > 1 and vals[-2] > vals[-1]:
            w = wts[-2] + wts[-1]
            vals[-2] = (vals[-2] * wts[-2] + vals[-1] * wts[-1]) / w
            wts[-2] = w
            vals.pop()
            wts.pop()
    return np.repeat(vals, wts)


def kruskal_stress1(D: np.ndarray, coords: np.ndarray) -> float:
    """Kruskal's stress-1 of an ordination: sqrt(sum (d - dhat)^2 / sum d^2), where d are the ordination distances and
    dhat the monotone (isotonic) regression of d on the original dissimilarities (non-metric fit). 0 = perfect rank
    agreement; the usual 0.05 / 0.10 / 0.20 bands apply (:func:`nmds_stress_band`). Independent of any library's
    normalisation, so it is the same number whichever scikit-learn version produced the configuration."""
    from scipy.spatial.distance import pdist

    D = np.asarray(D, dtype=float)
    iu = np.triu_indices(D.shape[0], k=1)
    diss = D[iu]
    dist = pdist(np.asarray(coords, dtype=float))
    order = np.argsort(diss, kind="stable")
    dhat = np.empty_like(dist)
    dhat[order] = _isotonic_increasing(dist[order])
    denom = float((dist ** 2).sum())
    if denom <= 0:
        return float("nan")
    return float(math.sqrt(((dist - dhat) ** 2).sum() / denom))


def run_nmds_ex(
    D: np.ndarray,
    n_components: int = 2,
    n_init: int = 20,
    max_iter: int = 300,
    seed: int = NMDS_SEED,
) -> Dict[str, Any]:
    """Non-metric MDS (SMACOF on the precomputed dissimilarities) with a PCoA start plus ``n_init`` seeded random starts;
    the configuration with the lowest Kruskal stress-1 wins. Deterministic for a given ``seed``.

    Returns a dict: ``coords`` (n x n_components, centred, rotated to principal axes), ``stress`` (Kruskal stress-1, or
    None), ``method`` ("smacof", "pcoa-fallback" when scikit-learn is missing, or "degenerate" when there is nothing to
    ordinate: fewer than 3 samples or all distances zero), ``n_starts``, ``seed`` and ``message`` (what to tell the user
    when the result is not a real NMDS, else "")."""
    D = np.array(D, dtype=float)
    n = D.shape[0]
    if n < 3 or not np.isfinite(D).all() or float(D.max()) <= 0:
        return {"coords": np.zeros((n, n_components)), "stress": None, "method": "degenerate", "n_starts": 0,
                "seed": seed, "message": "NMDS needs at least 3 samples with non-identical communities."}
    pc, _ = run_pcoa(D)
    if pc.shape[1] >= n_components:
        start = pc[:, :n_components].copy()
    else:
        start = np.zeros((n, n_components))
        start[:, :pc.shape[1]] = pc
    try:
        from sklearn.manifold import smacof
    except ImportError:
        return {"coords": start, "stress": None, "method": "pcoa-fallback", "n_starts": 0, "seed": seed,
                "message": "scikit-learn is not installed: showing PCoA axes, not a true NMDS (no stress)."}

    rng = np.random.default_rng(seed)
    scale = float(np.sqrt((start ** 2).sum() / max(n, 1))) or float(D.mean()) or 1.0
    inits = [start] + [rng.standard_normal((n, n_components)) * scale for _ in range(max(int(n_init), 0))]
    best = None
    for init in inits:
        X = smacof(D, metric=False, n_components=n_components, init=init, n_init=1,
                   max_iter=max_iter, random_state=int(seed))[0]
        s1 = kruskal_stress1(D, X)
        if np.isfinite(s1) and (best is None or s1 < best[0]):
            best = (s1, X)
    if best is None:
        return {"coords": start, "stress": None, "method": "degenerate", "n_starts": len(inits), "seed": seed,
                "message": "NMDS did not converge to a usable configuration."}
    s1, X = best
    X = X - X.mean(axis=0, keepdims=True)
    # principal-axis rotation: a stable orientation (NMDS axes are arbitrary)
    _u, _s, vt = np.linalg.svd(X, full_matrices=False)
    X = X @ vt.T
    return {"coords": X, "stress": float(s1), "method": "smacof", "n_starts": len(inits), "seed": seed, "message": ""}


def run_nmds(
    D: np.ndarray,
    n_components: int = 2,
    n_init: int = 20,
    max_iter: int = 300,
) -> Tuple[np.ndarray, Optional[float]]:
    """Non-metric MDS ordination (see :func:`run_nmds_ex`).

    Returns (coords, stress). ``stress`` is Kruskal's stress-1 (< 0.05 excellent, < 0.10 good, < 0.20 acceptable) or
    None when no real NMDS was computed (scikit-learn missing -> the coords are a PCoA fallback; fewer than 3 samples):
    callers must not treat None as a stress of 0."""
    r = run_nmds_ex(D, n_components=n_components, n_init=n_init, max_iter=max_iter)
    return r["coords"], r["stress"]


def run_nmds_cached(D: np.ndarray, n_components: int = 2, n_init: int = 20) -> Dict[str, Any]:
    """:func:`run_nmds_ex` memoised on the distance matrix content (a redraw of an unchanged ordination is free)."""
    key = ("nmds", int(n_components), int(n_init), matrix_key(np.asarray(D)))
    hit = _cache_get(key)
    if hit is None:
        hit = run_nmds_ex(D, n_components=n_components, n_init=n_init)
        _cache_put(key, hit)
    return hit


# ─────────────────────────────────────────────────────────────────────────────
# Beta diversity statistics
# ─────────────────────────────────────────────────────────────────────────────

def _group_codes(groups: List[str]) -> Tuple[np.ndarray, List[str]]:
    uniq = sorted(set(groups))
    lookup = {g: i for i, g in enumerate(uniq)}
    return np.array([lookup[g] for g in groups], dtype=np.int64), uniq


def run_permanova(
    D: np.ndarray,
    groups: List[str],
    n_perm: int = 999,
    seed: int = 42,
) -> Dict[str, Any]:
    """PERMANOVA (Anderson 2001). Tests centroid differences between groups.

    Returns dict with keys: F, R2, p, n_perm, n_groups, n_samples (plus ``perfect_separation``).
    Perfectly separated groups (no within-group dissimilarity at all, e.g. identical replicates in two distinct
    communities) give F = inf and R2 = 1; the p-value is then the share of permutations that separate the groups just as
    perfectly (it cannot be smaller than that: with 3 + 3 samples it is 0.1)."""
    rng = np.random.default_rng(seed)
    n = len(groups)
    codes, unique_groups = _group_codes(list(groups))
    n_groups = len(unique_groups)
    if n_groups < 2 or n < 4 or n - n_groups <= 0:
        return {"F": 0.0, "R2": 0.0, "p": 1.0, "n_perm": n_perm,
                "n_groups": n_groups, "n_samples": n, "perfect_separation": False}

    D2 = (np.asarray(D, dtype=float) ** 2)
    SS_T = D2.sum() / (2 * n)
    df_a = n_groups - 1
    df_w = n - n_groups
    tol = 1e-12 * max(SS_T, 1e-300)

    def _f_stat(code: np.ndarray) -> Tuple[float, float]:
        H = np.zeros((n, n_groups))
        H[np.arange(n), code] = 1.0
        sizes = H.sum(axis=0)
        block = np.einsum("ik,ij,jk->k", H, D2, H)         # sum of squared distances inside each group (ordered pairs)
        SS_W = float((block / (2.0 * np.maximum(sizes, 1.0))).sum())
        SS_A = SS_T - SS_W
        if SS_T <= 0:
            return 0.0, 0.0
        if SS_W <= tol:
            return float("inf"), 1.0
        F = (SS_A / df_a) / (SS_W / df_w)
        return float(F), float(SS_A / SS_T)

    F_obs, R2_obs = _f_stat(codes)
    count = 0
    cut = F_obs if not np.isfinite(F_obs) else F_obs * (1.0 - 1e-10)
    for _ in range(n_perm):
        F_p, _ = _f_stat(codes[rng.permutation(n)])
        if F_p >= cut:
            count += 1

    p = (count + 1) / (n_perm + 1)
    return {"F": F_obs, "R2": R2_obs, "p": p, "n_perm": n_perm, "n_groups": n_groups, "n_samples": n,
            "perfect_separation": bool(np.isinf(F_obs))}


def run_anosim(
    D: np.ndarray,
    groups: List[str],
    n_perm: int = 999,
    seed: int = 42,
) -> Dict[str, Any]:
    """ANOSIM (Clarke 1993). R statistic ranges −1 to 1; >0.25 is meaningful.

    The dissimilarities are ranked with tied values sharing their AVERAGE rank (as vegan::anosim does); presence /
    absence data and sparse communities are full of ties."""
    from scipy.stats import rankdata

    rng = np.random.default_rng(seed)
    n = len(groups)
    codes, unique_groups = _group_codes(list(groups))
    if len(unique_groups) < 2:
        return {"R": 0.0, "p": 1.0, "n_perm": n_perm}

    iu, ju = np.triu_indices(n, k=1)
    ranks = rankdata(np.asarray(D, dtype=float)[iu, ju], method="average")
    M = n * (n - 1) / 4.0

    def _R(code: np.ndarray) -> float:
        same = code[iu] == code[ju]
        if not same.any() or same.all():
            return 0.0
        return (float(ranks[~same].mean()) - float(ranks[same].mean())) / M

    R_obs = _R(codes)
    count = sum(1 for _ in range(n_perm) if _R(codes[rng.permutation(n)]) >= R_obs - 1e-12)
    p = (count + 1) / (n_perm + 1)
    return {"R": R_obs, "p": p, "n_perm": n_perm}


def run_betadisper(
    D: np.ndarray,
    groups: List[str],
) -> Optional[Dict[str, Any]]:
    """Multivariate dispersion test (Anderson 2006), following vegan::betadisper + anova.

    Tests whether groups differ in within-group spread, not just centroids.
    A significant result (p < 0.05) means PERMANOVA results are ambiguous.

    Every point's distance to its group centroid is computed in the full PCoA space (all axes, as vegan does), with the
    negative-eigenvalue axes SUBTRACTED from the squared distance (z = sign(d+^2 - d-^2) sqrt|d+^2 - d-^2|) rather than
    dropped. The test is then a one-way ANOVA (F test) of those distances among the groups -- NOT Levene's test, which
    asks whether the variance of the distances differs and can call a 5x difference in spread "homogeneous".

    Returns {F, p, group_dispersions (mean distance to centroid per group), df, distances} or None when the test
    cannot be run (fewer than 2 groups, or no replication)."""
    from scipy import stats as scipy_stats

    D = np.asarray(D, dtype=float)
    n = D.shape[0]
    codes, unique_groups = _group_codes(list(groups))
    k = len(unique_groups)
    if k < 2 or n - k <= 0:
        return None

    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ (D ** 2) @ J
    vals, vecs = np.linalg.eigh(B)
    cut = 1e-10 * max(float(np.abs(vals).max()), 1e-300)
    pos = vals > cut
    neg = vals < -cut
    if not pos.any():
        return None
    X_pos = vecs[:, pos] * np.sqrt(vals[pos])
    X_neg = vecs[:, neg] * np.sqrt(-vals[neg]) if neg.any() else np.zeros((n, 0))

    def _sq_dist_to_centroid(X: np.ndarray) -> np.ndarray:
        out = np.zeros(n)
        if X.shape[1] == 0:
            return out
        for gi in range(k):
            idx = np.where(codes == gi)[0]
            out[idx] = ((X[idx] - X[idx].mean(axis=0)) ** 2).sum(axis=1)
        return out

    diff = _sq_dist_to_centroid(X_pos) - _sq_dist_to_centroid(X_neg)
    z = np.sign(diff) * np.sqrt(np.abs(diff))

    means = {g: float(z[codes == gi].mean()) for gi, g in enumerate(unique_groups)}
    grand = float(z.mean())
    ss_b = sum(float((codes == gi).sum()) * (means[g] - grand) ** 2 for gi, g in enumerate(unique_groups))
    ss_w = float(sum(((z[codes == gi] - means[g]) ** 2).sum() for gi, g in enumerate(unique_groups)))
    df_b, df_w = k - 1, n - k
    if ss_w <= 1e-300:
        F, p = (float("inf"), 0.0) if ss_b > 0 else (0.0, 1.0)
    else:
        F = (ss_b / df_b) / (ss_w / df_w)
        p = float(scipy_stats.f.sf(F, df_b, df_w))
    return {"F": float(F), "p": float(p), "group_dispersions": means, "df": (df_b, df_w),
            "distances": z.tolist()}


def run_simper(
    mat: np.ndarray,
    taxa_labels: List[str],
    groups: List[str],
    top_n: int = 20,
) -> Dict[Tuple[str, str], List[Dict[str, Any]]]:
    """SIMPER — taxon contributions to between-group Bray-Curtis dissimilarity.

    Returns dict of (group1, group2) → list of {taxon, avg_contrib, pct, ratio}.
    """
    unique_groups = sorted(set(groups))
    results = {}
    for gi, g1 in enumerate(unique_groups):
        for g2 in unique_groups[gi + 1:]:
            idx1 = [j for j, x in enumerate(groups) if x == g1]
            idx2 = [j for j, x in enumerate(groups) if x == g2]
            if not idx1 or not idx2:
                continue

            m1 = mat[:, idx1].astype(float)
            m2 = mat[:, idx2].astype(float)
            t1 = m1.sum(axis=0, keepdims=True)
            t2 = m2.sum(axis=0, keepdims=True)
            t1[t1 == 0] = 1
            t2[t2 == 0] = 1
            p1 = m1 / t1
            p2 = m2 / t2

            entries = []
            for ti in range(mat.shape[0]):
                vals = [abs(p1[ti, a] - p2[ti, b])
                        for a in range(len(idx1))
                        for b in range(len(idx2))]
                avg = float(np.mean(vals))
                sd = float(np.std(vals))
                entries.append({"taxon": taxa_labels[ti], "avg": avg, "sd": sd})

            total = sum(e["avg"] for e in entries)
            for e in entries:
                e["pct"] = e["avg"] / total * 100 if total > 0 else 0.0
                e["ratio"] = e["avg"] / e["sd"] if e["sd"] > 0 else 0.0

            entries.sort(key=lambda x: -x["avg"])
            results[(g1, g2)] = entries[:top_n]
    return results


# ─────────────────────────────────────────────────────────────────────────────
# Biplot species scores
# ─────────────────────────────────────────────────────────────────────────────

def species_scores(
    mat: np.ndarray,
    coords: np.ndarray,
    taxa_labels: List[str],
    n_arrows: int = 9,
) -> List[Dict[str, Any]]:
    """Correlate each taxon with ordination axes for biplot arrows.

    Returns list of {label, row_idx, r1, r2, r2_total} for the top n_arrows
    taxa. `row_idx` is each taxon's row position in `mat`/`taxa_labels` --
    callers needing to look up other index-parallel data (e.g. a taxid from
    a parallel `nodes` list) should use this rather than re-deriving the row
    via `taxa_labels.index(label)`, since taxon display names are not
    guaranteed unique (real NCBI homonyms exist) and `.index()` would
    silently return the WRONG taxon's row for a duplicate name.
    """
    from scipy import stats as scipy_stats

    totals = mat.sum(axis=0, keepdims=True).astype(float)
    totals[totals == 0] = 1
    props = mat.astype(float) / totals

    if coords.shape[1] < 2 or props.shape[1] < 3:
        return []

    scores = []
    for i, label in enumerate(taxa_labels):
        row = props[i]
        try:
            r1, _ = scipy_stats.pearsonr(row, coords[:, 0])
            r2, _ = scipy_stats.pearsonr(row, coords[:, 1])
        except Exception:
            r1, r2 = 0.0, 0.0
        scores.append({"label": label, "row_idx": i, "r1": float(r1), "r2": float(r2),
                       "r2_total": r1 ** 2 + r2 ** 2})

    scores.sort(key=lambda x: -x["r2_total"])
    return scores[:n_arrows]


# ─────────────────────────────────────────────────────────────────────────────
# Environmental variable fitting
# ─────────────────────────────────────────────────────────────────────────────

def run_envfit(
    coords: np.ndarray,
    env_values: List[float],
    label: str = "var",
    n_perm: int = 999,
    seed: int = 42,
) -> Dict[str, Any]:
    """Fit a continuous environmental variable onto ordination coordinates.

    Returns dict with r1, r2, r2_total, p, vec (normalized direction), label.
    """
    from scipy import stats as scipy_stats

    rng = np.random.default_rng(seed)
    env = np.array(env_values, dtype=float)
    if len(env) < 3 or coords.shape[1] < 2:
        return {"r1": 0, "r2": 0, "r2_total": 0, "p": 1.0, "vec": [0, 0], "label": label}

    try:
        r1, _ = scipy_stats.pearsonr(env, coords[:, 0])
        r2, _ = scipy_stats.pearsonr(env, coords[:, 1])
    except Exception:
        return {"r1": 0, "r2": 0, "r2_total": 0, "p": 1.0, "vec": [0, 0], "label": label}

    r2_obs = r1 ** 2 + r2 ** 2
    count = 0
    for _ in range(n_perm):
        perm = rng.permutation(len(env))
        try:
            pr1, _ = scipy_stats.pearsonr(env[perm], coords[:, 0])
            pr2, _ = scipy_stats.pearsonr(env[perm], coords[:, 1])
        except Exception:
            continue
        if (pr1 ** 2 + pr2 ** 2) >= r2_obs:
            count += 1
    p = (count + 1) / (n_perm + 1)

    vec = np.array([r1, r2])
    norm = np.linalg.norm(vec)
    if norm > 0:
        vec = vec / norm * math.sqrt(r2_obs)

    return {"r1": float(r1), "r2": float(r2), "r2_total": float(r2_obs),
            "p": float(p), "vec": vec.tolist(), "label": label}


# ─────────────────────────────────────────────────────────────────────────────
# Significance testing for alpha diversity
# ─────────────────────────────────────────────────────────────────────────────

def compact_letter_display(
    groups: List[str],
    pairwise: Dict[Tuple[str, str], float],
    alpha: float = 0.05,
) -> Dict[str, str]:
    """Compact letter display by the insert-absorb algorithm (Piepho 2004).

    Groups that share a letter are NOT significantly different (adjusted p >= alpha); groups with no letter in common
    are. Start with one column holding every group; for each significantly different pair, split every column that
    holds both groups into two (one without each); absorb columns contained in another. Each surviving column is a
    letter. The chain A~B, B~C, A!=C therefore gives A = "a", B = "ab", C = "b" (the old display gave all three "a")."""
    groups = list(groups)
    columns: List[set] = [set(groups)]
    for i, g1 in enumerate(groups):
        for g2 in groups[i + 1:]:
            p = pairwise.get((g1, g2), pairwise.get((g2, g1), 1.0))
            if not (p < alpha):
                continue
            new_cols: List[set] = []
            for col in columns:
                if g1 in col and g2 in col:
                    new_cols.append(col - {g2})
                    new_cols.append(col - {g1})
                else:
                    new_cols.append(col)
            # absorb: drop empty columns and columns that are a subset of another (keep the first of equal ones)
            kept: List[set] = []
            for ci, col in enumerate(new_cols):
                if not col:
                    continue
                absorbed = any((col < other) or (col == other and oi < ci)
                               for oi, other in enumerate(new_cols) if oi != ci)
                if not absorbed:
                    kept.append(col)
            columns = kept
    order = {g: i for i, g in enumerate(groups)}
    columns.sort(key=lambda c: (min(order[g] for g in c), sorted(order[g] for g in c)))
    chars = "abcdefghijklmnopqrstuvwxyz"
    letters: Dict[str, str] = {g: "" for g in groups}
    for ci, col in enumerate(columns):
        ch = chars[ci] if ci < len(chars) else chars[ci % len(chars)].upper()
        for g in col:
            letters[g] += ch
    return letters


def alpha_significance(
    values_by_group: Dict[str, List[float]],
) -> Dict[str, Any]:
    """Kruskal-Wallis + pairwise Mann-Whitney U (Benjamini-Hochberg corrected)
    for alpha diversity group differences.

    NOT Dunn's test: Dunn's test computes pairwise z-statistics from the
    single pooled rank sums of the overall Kruskal-Wallis ranking, whereas
    this re-ranks each pair independently via Mann-Whitney U -- a different
    test with different p-values in general, even though both are common,
    valid Kruskal-Wallis post-hoc choices.

    Returns dict with: H, p_kw, pairwise (dict of (g1,g2)->p_adjusted), letters.
    """
    from scipy import stats as scipy_stats

    # undefined values (NaN: samples with no reads in scope) are not observations
    values_by_group = {g: [float(v) for v in vals if np.isfinite(v)] for g, vals in values_by_group.items()}
    groups = sorted(values_by_group.keys())
    if len(groups) < 2:
        return {"H": 0.0, "p_kw": 1.0, "pairwise": {}, "letters": {}}

    all_vals = [values_by_group[g] for g in groups]
    if any(len(v) < 2 for v in all_vals):
        return {"H": 0.0, "p_kw": 1.0, "pairwise": {}, "letters": {}}

    try:
        H, p_kw = scipy_stats.kruskal(*all_vals)
    except Exception:
        return {"H": 0.0, "p_kw": 1.0, "pairwise": {}, "letters": {}}

    # Pairwise Mann-Whitney U (NOT Dunn's test -- see docstring above) with
    # Benjamini-Hochberg correction
    pairs = [(groups[i], groups[j])
             for i in range(len(groups)) for j in range(i + 1, len(groups))]
    raw_p = []
    for g1, g2 in pairs:
        v1, v2 = values_by_group[g1], values_by_group[g2]
        try:
            _, p = scipy_stats.mannwhitneyu(v1, v2, alternative="two-sided")
        except Exception:
            p = 1.0
        raw_p.append(p)

    # Benjamini-Hochberg correction, including the required monotonicity
    # (cumulative-minimum) step: without it, adjusted p-values are not
    # guaranteed non-decreasing in rank, which can flip a significance
    # conclusion (e.g. raw p=[0.01,0.04,0.045] with n=3 previously gave
    # adj_p=[0.03,0.06,0.045] -- non-monotonic, and the middle pair would
    # be reported "ns" at alpha=0.05 when the correct BH result, [0.03,
    # 0.045,0.045], is significant).
    n = len(raw_p)
    order = np.argsort(raw_p)
    sorted_p = np.asarray(raw_p, dtype=float)[order]
    adj_sorted = np.array([sorted_p[k] * n / (k + 1) for k in range(n)], dtype=float)
    for k in range(n - 2, -1, -1):
        adj_sorted[k] = min(adj_sorted[k], adj_sorted[k + 1])
    adj_sorted = np.minimum(adj_sorted, 1.0)
    adj_p = np.empty(n, dtype=float)
    adj_p[order] = adj_sorted

    pairwise = {pairs[i]: float(adj_p[i]) for i in range(n)}

    letters = compact_letter_display(groups, pairwise, alpha=0.05)

    return {"H": float(H), "p_kw": float(p_kw), "pairwise": pairwise, "letters": letters}
