"""Fillet Community Analysis Engine — statistics and data helpers.

All computation is pure Python/numpy/scipy; no Qt dependencies here so this
module is fully testable without a display.

Public API:
    CommunityScope     — dataclass describing which taxa to include
    SampleGroupRegistry — manages sample groupings from metadata
    build_kingdom_map  — walk tree and record each taxon's kingdom lineage
    build_scoped_matrix — filter and aggregate tree nodes into a count matrix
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

import dataclasses
import math
from typing import Dict, List, Optional, Tuple, Any

import numpy as np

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

# Each entry: label → (field, values_or_none)
#   field = "superkingdom" | "kingdom" | None (no filter)
#   values = string | list[string] | None
_KINGDOM_FILTER_DEFS: Dict[str, Tuple[Optional[str], Optional[Any]]] = {
    "All organisms":        (None,            None),
    "Bacteria":             ("superkingdom",  "Bacteria"),
    "Archaea":              ("superkingdom",  "Archaea"),
    "Prokaryotes":          ("superkingdom",  ["Bacteria", "Archaea"]),
    "Eukaryotes":           ("superkingdom",  "Eukaryota"),
    "Animals (Metazoa)":    ("kingdom",       ["Metazoa", "Animalia"]),
    "Vertebrates":          ("phylum_parent", ["Chordata"]),
    "Plants (Viridiplantae)": ("kingdom",     ["Viridiplantae"]),
    "Fungi":                ("kingdom",       ["Fungi"]),
    "Protists":             ("kingdom",       ["Protozoa", "Chromista"]),
    "Viruses":              ("superkingdom",  ["Viruses", "Riboviria"]),
}
KINGDOM_FILTER_LABELS = list(_KINGDOM_FILTER_DEFS.keys())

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
        Minimum direct reads (hard_reads) a taxon must have to be included.
        This is a CUMULATIVE total across every loaded sample (hard_reads is
        cumulative_hard_reads, already rolled up cross-sample), NOT a
        per-sample minimum -- a taxon with 1 read in each of 5 samples
        passes a min_reads=5 filter. Default 1.
    sedadna_mode:
        When True, changes default distance metric to Horn-Morisita.
    leaf_priority:
        When True (default), suppress parent-rank taxa that have child taxa
        present (avoids double-counting genus when species are reported).
    name:
        Optional preset name for display.
    """
    kingdom_filter: str = "All organisms"
    rank_filter: str = "genus_below"
    auth_filter: str = "Supported (Tier 1–3)"
    min_reads: int = 1
    sedadna_mode: bool = True
    leaf_priority: bool = True
    name: str = ""

    @property
    def default_distance_metric(self) -> str:
        return SEDADNA_DEFAULT_METRIC if self.sedadna_mode else "Bray-Curtis"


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

def build_kingdom_map(tree_data: Optional[dict]) -> Dict[str, Dict[str, str]]:
    """Walk the full tree (with internal nodes) and return a dict
    taxid → {superkingdom, kingdom, phylum} for each node.

    Unknown levels are stored as empty strings.
    """
    result: Dict[str, Dict[str, str]] = {}
    if tree_data is None:
        return result

    def _walk(node: dict, sk: str, k: str, ph: str) -> None:
        rank = (node.get("rank") or "").lower()
        name = node.get("name") or ""
        taxid = str(node.get("taxid", ""))
        if rank == "superkingdom":
            sk = name
            k = ""
            ph = ""
        elif rank == "kingdom":
            k = name
            ph = ""
        elif rank == "phylum":
            ph = name
        result[taxid] = {"superkingdom": sk, "kingdom": k, "phylum": ph}
        for child in node.get("children") or []:
            _walk(child, sk, k, ph)

    _walk(tree_data, "", "", "")
    return result


# ─────────────────────────────────────────────────────────────────────────────
# Scope filtering helpers
# ─────────────────────────────────────────────────────────────────────────────

def _node_auth_tier(node: dict) -> Optional[int]:
    t = (node.get("metrics") or {}).get("authenticity_tier")
    try:
        return int(t)
    except (TypeError, ValueError):
        return None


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


def _passes_auth(node: dict, auth_filter: str) -> bool:
    if auth_filter == "All assigned":
        return True
    tier = _node_auth_tier(node)
    # Flagged (tier 6 under scheme c6, tier 0 in older files) is assigned specifically to flagged contaminants /
    # high-blank-fraction taxa (relic_lca.py) -- it is NOT "better than tier
    # 1" numerically-lower-is-better sense the other tiers use, so every
    # named filter below except "All assigned" must explicitly exclude it,
    # not just check `tier <= N` (0 <= 3 and 0 <= 2 both evaluate True).
    if auth_filter == "Supported (Tier 1–3)":
        return tier is not None and 1 <= tier <= 3
    if auth_filter == "High confidence (Tier 1–2)":
        return tier is not None and 1 <= tier <= 2
    if auth_filter == "Strictest (Tier 1 only)":
        return tier is not None and tier == 1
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
                    kmap: Dict[str, Dict[str, str]]) -> bool:
    if kingdom_filter == "All organisms":
        return True
    fdef = _KINGDOM_FILTER_DEFS.get(kingdom_filter)
    if fdef is None:
        return True
    field, values = fdef
    if field is None:
        return True
    info = kmap.get(taxid) or {}
    node_val = info.get(field, "")
    if isinstance(values, list):
        return node_val in values
    return node_val == values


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


def build_scoped_matrix(
    tree_data: Optional[dict],
    samples: List[str],
    scope: CommunityScope,
    kingdom_map: Optional[Dict[str, Dict[str, str]]] = None,
) -> Tuple[List[str], np.ndarray, List[dict]]:
    """Filter tree nodes by scope and build a taxa × samples count matrix.

    Returns
    -------
    taxa_labels : List[str]
        Display names for each taxon (row).
    matrix : np.ndarray
        Shape (n_taxa, n_samples), dtype int64. Row = taxon, col = sample.
    nodes : List[dict]
        The filtered node dicts corresponding to each row.
    """
    if tree_data is None or not samples:
        return [], np.zeros((0, 0), dtype=np.int64), []

    if kingdom_map is None:
        kingdom_map = build_kingdom_map(tree_data)

    # Collect all nodes (including internal)
    all_nodes: List[dict] = []
    _walk_tree_all(tree_data, all_nodes)

    # First pass: identify which taxids pass all filters (ignoring leaf_priority)
    passing: List[dict] = []
    passing_tids: set = set()
    for node in all_nodes:
        taxid = str(node.get("taxid", ""))
        if taxid in ("1", ""):  # skip root
            continue
        if node.get("rank") == "virtual":
            continue
        if not _passes_rank(node, scope.rank_filter):
            continue
        if not _passes_kingdom(taxid, scope.kingdom_filter, kingdom_map):
            continue
        if not _passes_auth(node, scope.auth_filter):
            continue
        reads = _node_hard_reads(node)
        if reads < scope.min_reads:
            continue
        passing.append(node)
        passing_tids.add(taxid)

    # Leaf-priority: suppress parent taxa whose children are already in the set --
    # UNLESS the parent itself has real direct-to-this-rank reads (reads that
    # resolved no further than this rank -- distinct from, and never counted by,
    # its children's own direct reads). Dropping those entirely silently loses
    # real read counts from rarefaction/alpha-diversity totals for any
    # mixed-resolution lineage. A suppressed parent WITH direct reads is kept as
    # a separate row using ONLY its direct count (never the cumulative rollup,
    # which would double-count its already-included children).
    direct_only_tids: set = set()
    if scope.leaf_priority and passing:
        has_passing_child: set = set()
        for node in all_nodes:
            for child in node.get("children") or []:
                ctid = str(child.get("taxid", ""))
                if ctid in passing_tids:
                    has_passing_child.add(str(node.get("taxid", "")))
        kept: List[dict] = []
        for n in passing:
            tid = str(n.get("taxid", ""))
            if tid not in has_passing_child:
                kept.append(n)
                continue
            if _node_direct_hard_reads(n) > 0:
                direct_only_tids.add(tid)
                kept.append(n)
        passing = kept

    if not passing:
        return [], np.zeros((0, len(samples)), dtype=np.int64), []

    # Build matrix
    taxa_labels = []
    for n in passing:
        label = n.get("name") or str(n.get("taxid", "?"))
        if str(n.get("taxid", "")) in direct_only_tids:
            label = f"{label} (unresolved to species)"
        taxa_labels.append(label)

    mat = np.zeros((len(passing), len(samples)), dtype=np.int64)
    for i, node in enumerate(passing):
        tid = str(node.get("taxid", ""))
        by_s = (node.get("metrics") or {}).get("by_sample") or {}
        field = "direct_hard_reads" if tid in direct_only_tids else "hard_reads"
        for j, sid in enumerate(samples):
            v = (by_s.get(sid) or {}).get(field)
            try:
                mat[i, j] = int(v)
            except (TypeError, ValueError):
                mat[i, j] = 0

    # Drop taxa that are all-zero after filtering
    row_sums = mat.sum(axis=1)
    keep = row_sums > 0
    passing = [n for n, k in zip(passing, keep) if k]
    taxa_labels = [l for l, k in zip(taxa_labels, keep) if k]
    mat = mat[keep]

    return taxa_labels, mat, passing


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
                D[i, j] = D[j, i] = 1.0
                continue
            pi = pi / si
            pj = pj / sj
            num = 2.0 * (pi * pj).sum()
            denom = (pi ** 2).sum() + (pj ** 2).sum()
            overlap = num / denom if denom > 0 else 0.0
            D[i, j] = D[j, i] = 1.0 - overlap
    return D


def _pearson_d(mat: np.ndarray) -> np.ndarray:
    """Pearson correlation dissimilarity. Good sedaDNA alternative to Bray-Curtis."""
    from scipy.spatial.distance import pdist, squareform
    totals = mat.sum(axis=0, keepdims=True).astype(float)
    totals[totals == 0] = 1
    props = mat.astype(float) / totals
    D = squareform(pdist(props.T, metric="correlation"))
    D = np.clip(D, 0, None)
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
    """Return a 1-D array of diversity values, one per column (sample)."""
    fn = _ALPHA_FN.get(metric, _shannon)
    return np.array([fn(mat[:, j]) for j in range(mat.shape[1])])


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
    d = min(d, total)
    if d == total:
        return float(len(counts))
    # log C(N, d) minus the common d! term (cancels against each species'
    # own C(N - n_i, d), which shares the same d! denominator).
    log_base = math.lgamma(total + 1) - math.lgamma(total - d + 1)
    expected_absent = 0.0
    for n_i in counts:
        n_i = int(n_i)
        if total - n_i < d:
            continue  # C(N - n_i, d) = 0 -- species i is guaranteed present at this depth
        log_ratio = (math.lgamma(total - n_i + 1) - math.lgamma(total - n_i - d + 1)) - log_base
        expected_absent += math.exp(log_ratio)
    return float(len(counts)) - expected_absent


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
    counts = col.astype(np.int64)
    counts_nonzero = counts[counts > 0]
    richness = [_expected_richness(total, counts_nonzero, d) for d in depths]
    return depths, richness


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


def run_nmds(
    D: np.ndarray,
    n_components: int = 2,
    n_init: int = 20,
    max_iter: int = 300,
) -> Tuple[np.ndarray, Optional[float]]:
    """Non-metric MDS ordination.

    Returns (coords, stress). Stress < 0.10 is good; < 0.20 is acceptable.
    stress is None when scikit-learn is unavailable: the returned coords are
    then a PCoA fallback, not a true non-metric MDS solution, and there is no
    real stress value to report — callers must not treat None as a stress of 0.
    """
    try:
        from sklearn.manifold import MDS
    except ImportError:
        # Fall back to PCoA if sklearn missing. None (not 0.0) signals that no
        # real NMDS stress was computed, so callers can't mistake this for a
        # perfect-fit NMDS solution.
        coords, _ = run_pcoa(D)
        return coords[:, :n_components] if coords.shape[1] >= n_components else coords, None

    n = D.shape[0]
    if n < 3:
        return np.zeros((n, n_components)), 0.0

    mds = MDS(
        n_components=n_components,
        metric=False,
        dissimilarity="precomputed",
        n_init=n_init,
        max_iter=max_iter,
        random_state=42,
        normalized_stress=False,
    )
    coords = mds.fit_transform(D)
    stress = float(mds.stress_)
    return coords, stress


# ─────────────────────────────────────────────────────────────────────────────
# Beta diversity statistics
# ─────────────────────────────────────────────────────────────────────────────

def run_permanova(
    D: np.ndarray,
    groups: List[str],
    n_perm: int = 999,
    seed: int = 42,
) -> Dict[str, Any]:
    """PERMANOVA (Anderson 2001). Tests centroid differences between groups.

    Returns dict with keys: F, R2, p, n_perm, n_groups, n_samples.
    """
    rng = np.random.default_rng(seed)
    n = len(groups)
    unique_groups = sorted(set(groups))
    n_groups = len(unique_groups)
    if n_groups < 2 or n < 4:
        return {"F": 0.0, "R2": 0.0, "p": 1.0, "n_perm": n_perm,
                "n_groups": n_groups, "n_samples": n}

    D2 = (D ** 2).astype(float)

    def _f_stat(g: List[str]) -> Tuple[float, float]:
        SS_T = D2.sum() / (2 * n)
        SS_W = 0.0
        for grp in unique_groups:
            idx = [i for i, x in enumerate(g) if x == grp]
            if len(idx) < 2:
                continue
            sub = D2[np.ix_(idx, idx)]
            SS_W += sub.sum() / (2 * len(idx))
        SS_A = SS_T - SS_W
        df_a = n_groups - 1
        df_w = n - n_groups
        if SS_W <= 0 or df_w <= 0:
            return 0.0, 0.0
        F = (SS_A / df_a) / (SS_W / df_w)
        R2 = SS_A / SS_T if SS_T > 0 else 0.0
        return float(F), float(R2)

    F_obs, R2_obs = _f_stat(groups)
    garr = np.array(groups)
    count = 0
    for _ in range(n_perm):
        perm = rng.permutation(n)
        F_p, _ = _f_stat(garr[perm].tolist())
        if F_p >= F_obs:
            count += 1

    p = (count + 1) / (n_perm + 1)
    return {"F": F_obs, "R2": R2_obs, "p": p,
            "n_perm": n_perm, "n_groups": n_groups, "n_samples": n}


def run_anosim(
    D: np.ndarray,
    groups: List[str],
    n_perm: int = 999,
    seed: int = 42,
) -> Dict[str, Any]:
    """ANOSIM (Clarke 1993). R statistic ranges −1 to 1; >0.25 is meaningful."""
    rng = np.random.default_rng(seed)
    n = len(groups)
    unique_groups = sorted(set(groups))
    if len(unique_groups) < 2:
        return {"R": 0.0, "p": 1.0, "n_perm": n_perm}

    # Rank the upper-triangle distances
    upper = [(i, j) for i in range(n) for j in range(i + 1, n)]
    d_vals = np.array([D[i, j] for i, j in upper])
    ranks = np.argsort(np.argsort(d_vals)) + 1.0

    rank_mat = np.zeros((n, n))
    for k, (i, j) in enumerate(upper):
        rank_mat[i, j] = rank_mat[j, i] = ranks[k]

    def _R(g: List[str]) -> float:
        w, b = [], []
        for i in range(n):
            for j in range(i + 1, n):
                (w if g[i] == g[j] else b).append(rank_mat[i, j])
        if not w or not b:
            return 0.0
        M = n * (n - 1) / 4.0
        return (float(np.mean(b)) - float(np.mean(w))) / M

    R_obs = _R(groups)
    garr = np.array(groups)
    count = sum(1 for _ in range(n_perm) if _R(garr[rng.permutation(n)].tolist()) >= R_obs)
    p = (count + 1) / (n_perm + 1)
    return {"R": R_obs, "p": p, "n_perm": n_perm}


def run_betadisper(
    D: np.ndarray,
    groups: List[str],
) -> Optional[Dict[str, Any]]:
    """Multivariate dispersion test (Anderson 2006).

    Tests whether groups differ in within-group spread, not just centroids.
    A significant result (p < 0.05) means PERMANOVA results are ambiguous.

    Distance-to-centroid is computed over ALL positive-eigenvalue PCoA axes
    (matching R's vegan::betadisper default), not just the first 2 -- a
    two-axis truncation here would only be a display convenience, and using
    it for the actual statistical test can hide a real dispersion difference
    that shows up mainly on a lower-variance-but-real axis (confirmed: a
    synthetic case where 2 axes gives p=0.32 "no difference" while the true,
    all-axes result is p<0.0001 "highly significant" -- see
    tests/test_community_engine.py's regression test for this function).
    """
    from scipy import stats as scipy_stats

    unique_groups = sorted(set(groups))
    if len(unique_groups) < 2:
        return None

    coords, _ = run_pcoa(D)
    if coords.shape[1] < 2:
        return None

    dispersions: Dict[str, np.ndarray] = {}
    for g in unique_groups:
        idx = [i for i, x in enumerate(groups) if x == g]
        if len(idx) < 2:
            continue
        gc = coords[idx, :]
        centroid = gc.mean(axis=0)
        dists = np.sqrt(((gc - centroid) ** 2).sum(axis=1))
        dispersions[g] = dists

    if len(dispersions) < 2:
        return None

    groups_data = [dispersions[g] for g in unique_groups if g in dispersions]
    try:
        F, p = scipy_stats.levene(*groups_data)
    except Exception:
        return None

    means = {g: float(np.mean(dispersions[g])) for g in dispersions}
    return {"F": float(F), "p": float(p), "group_dispersions": means}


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

    # Compact letter display (simple: group together if p_adj >= 0.05)
    sig_thresh = 0.05
    letters: Dict[str, str] = {}
    letter_id = 0
    assigned: Dict[str, set] = {g: set() for g in groups}
    letter_chars = "abcdefghijklmnopqrstuvwxyz"
    for g in groups:
        new_letter = True
        for prev_g in groups[:groups.index(g)]:
            pair = (prev_g, g) if (prev_g, g) in pairwise else (g, prev_g)
            if pairwise.get(pair, 1.0) >= sig_thresh:
                # Not significantly different → share a letter
                shared = assigned[prev_g]
                assigned[g].update(shared)
                new_letter = False
                break
        if new_letter or not assigned[g]:
            if letter_id < len(letter_chars):
                assigned[g].add(letter_chars[letter_id])
                letter_id += 1
        letters[g] = "".join(sorted(assigned[g]))

    return {"H": float(H), "p_kw": float(p_kw), "pairwise": pairwise, "letters": letters}
