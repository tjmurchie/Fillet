"""Fillet analysis & visualization panel — comprehensive chart suite.

Includes MEGAN-style charts, aDNA-specific plots, and ordination analyses.
All charts respond to tree/list selection (auto mode) or a custom taxa/sample
checklist with drag-reorder (evolutionary order by default, MetaMerge-style).
"""
from __future__ import annotations

import logging as _logging
import math
import os
from collections import defaultdict
from typing import Dict, List, Optional, Tuple

_gui_log = _logging.getLogger("fillet.gui.actions")

from qtpy.QtWidgets import (
    QWidget, QHBoxLayout, QVBoxLayout, QSplitter,
    QListWidget, QListWidgetItem, QLabel, QLineEdit,
    QPushButton, QComboBox, QCheckBox, QSpinBox, QDoubleSpinBox,
    QFileDialog, QSizePolicy, QFrame, QTabWidget,
    QAbstractItemView,
)
from qtpy.QtCore import Qt, QSize, Signal
from qtpy.QtGui import QColor, QPixmap, QIcon

from .. import tier_overlay as _to

def _color_swatch_icon(color: QColor, size: int = 12) -> QIcon:
    """Return a solid-color square QIcon for use in list items."""
    pm = QPixmap(size, size)
    pm.fill(color)
    return QIcon(pm)


# ─── Chart registry ──────────────────────────────────────────────────────────
# (name, category, short description)
_CHARTS: List[Tuple[str, str, str]] = [
    ("Heatmap",             "Composition",  "Taxa × samples read count (MetaMerge-style stepped colormap)"),
    ("Stacked Bar",         "Composition",  "Sample compositions stacked by taxon"),
    ("Bubble Plot",         "Composition",  "Taxa vs samples grid; bubble area ∝ read count"),
    ("Bar Chart",           "Composition",  "Read counts per taxon for selected taxa"),
    ("Pie Chart",           "Composition",  "Proportional composition for a chosen sample"),
    ("Rank Abundance",      "Composition",  "Log-rank vs log-reads (Whittaker dominance plot)"),
    ("PCoA",                "Ordination (exploratory)",   "Principal Coordinates Analysis (Bray-Curtis / Jaccard) of raw read counts; not for inference"),
    ("PCA",                 "Ordination (exploratory)",   "Principal Component Analysis of the taxa × samples read-count matrix; not for inference"),
    ("Alpha Diversity",     "Diversity (exploratory)",    "Shannon H′, Simpson 1-D, observed richness per sample (raw read counts; not for inference)"),
    ("Rarefaction Curves",  "Diversity (exploratory)",    "Expected richness vs sequencing depth (analytic rarefaction of raw read counts)"),
    ("Sample Correlation",  "Correlation (exploratory)",  "Pearson/Spearman pairwise heatmap between samples (raw read counts)"),
    ("Scatter Plot",        "Correlation",  "Any two metrics (X vs Y) across selected taxa"),
    ("Box / Violin",        "Distribution", "Distribution of a metric across taxa, grouped by sample"),
    ("Damage vs Reads",     "aDNA",         "Reads (X) vs mean per-read damage score (Y)"),
    ("Damage vs Breadth",   "aDNA",         "Breadth of coverage (X) vs mean per-read damage score (Y)"),
    ("Tier Summary",        "aDNA",         "Bar chart of evidence tier counts across samples"),
    ("Sample Damage",       "aDNA",         "Per-sample damage-score violin/box"),
]
_CHART_NAMES = [c[0] for c in _CHARTS]

# MetaMerge-derived palettes
_COUNT_CMAP_COLORS = [
    "#f4efcf", "#dbe8a4", "#b8df8a", "#7fcdbb",
    "#41b6c4", "#2c7fb8", "#253494", "#1a237e", "#0d164d",
]

# Named taxa color palettes (name → list of hex colors, cycled as needed)
_TAXA_PALETTES: Dict[str, List[str]] = {
    "Tier (evidence)": [],  # sentinel — means "use tier colors" (default)
    "Tableau 10": [
        "#4e79a7", "#f28e2b", "#e15759", "#76b7b2", "#59a14f",
        "#edc948", "#b07aa1", "#ff9da7", "#9c755f", "#bab0ac",
    ],
    "Pastel": [
        "#aec6cf", "#ffb347", "#b5ead7", "#ffdac1", "#c7ceea",
        "#e2f0cb", "#ff9aa2", "#f8b500", "#b5b9ff", "#ffd1dc",
    ],
    "Bold Contrast": [
        "#e6194b", "#3cb44b", "#ffe119", "#4363d8", "#f58231",
        "#911eb4", "#42d4f4", "#f032e6", "#bfef45", "#fabed4",
    ],
    "Blue → Yellow": [
        "#08306b", "#08519c", "#2171b5", "#4292c6", "#6baed6",
        "#9ecae1", "#c6dbef", "#ffffb2", "#fed976", "#feb24c",
        "#fd8d3c", "#f03b20", "#bd0026",
    ],
    "Viridis": [
        "#440154", "#482777", "#3f4a8a", "#31678e", "#26838f",
        "#1f9d8a", "#6cce5a", "#b6de2b", "#fee825",
    ],
    "Greys": [
        "#f7f7f7", "#d9d9d9", "#bdbdbd", "#969696",
        "#737373", "#525252", "#252525",
    ],
    "Ocean Blue": [
        "#003f5c", "#2f4b7c", "#665191", "#a05195", "#d45087",
        "#f95d6a", "#ff7c43", "#ffa600",
    ],
    "Earth Tones": [
        "#8b4513", "#a0522d", "#cd853f", "#daa520", "#b8860b",
        "#6b8e23", "#556b2f", "#8fbc8f", "#2e8b57", "#3cb371",
    ],

    # ── Small groups (2-5 taxa, maximally distinct) ──
    "2-Color: Red-Blue": ["#e63946", "#457b9d"],
    "3-Color: Traffic": ["#e63946", "#f4a261", "#2a9d8f"],
    "4-Color: Metro": ["#264653", "#2a9d8f", "#e9c46a", "#e76f51"],
    "5-Color: Vibrant": ["#e63946", "#f4a261", "#2a9d8f", "#457b9d", "#6a4c93"],

    # ── Medium groups (6-12 taxa) ──
    "6-Color: Nature": ["#606c38", "#dda15e", "#bc6c25", "#283618", "#fefae0", "#8ecae6"],
    "8-Color: Set1": ["#e41a1c", "#377eb8", "#4daf4a", "#984ea3", "#ff7f00", "#a65628", "#f781bf", "#999999"],
    "8-Color: Dark2": ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666"],
    "10-Color: Paired": ["#a6cee3", "#1f78b4", "#b2df8a", "#33a02c", "#fb9a99", "#e31a1c", "#fdbf6f", "#ff7f00", "#cab2d6", "#6a3d9a"],
    "12-Color: Set3": ["#8dd3c7", "#ffffb3", "#bebada", "#fb8072", "#80b1d3", "#fdb462", "#b3de69", "#fccde5", "#d9d9d9", "#bc80bd", "#ccebc5", "#ffed6f"],

    # ── Larger groups (13-25 taxa) ──
    "20-Color: HighD Qualitative": ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf", "#aec7e8", "#ffbb78", "#98df8a", "#ff9896", "#c5b0d5", "#c49c94", "#f7b6d2", "#c7c7c7", "#dbdb8d", "#9edae5"],
    "25-Color: Alphabet (partial)": ["#f0a3ff", "#0075dc", "#993f00", "#4c005c", "#191919", "#005c31", "#2bce48", "#ffcc99", "#808080", "#94ffb5", "#8f7c00", "#9dcc00", "#c20088", "#003380", "#ffa405", "#ffa8bb", "#426600", "#ff0010", "#5ef1f2", "#00998f", "#e0ff66", "#740aff", "#990000", "#ff5005", "#ffff80"],

    # ── Sequential (gradient from light to dark, good for ordered taxa) ──
    "Blues Seq": ["#deebf7", "#9ecae1", "#4292c6", "#2171b5", "#084594"],
    "Greens Seq": ["#e5f5e0", "#a1d99b", "#41ab5d", "#238b45", "#005a32"],
    "Reds Seq": ["#fee0d2", "#fc9272", "#fb6a4a", "#de2d26", "#a50f15"],
    "Purple-Blue Seq": ["#f1eef6", "#bdc9e1", "#74a9cf", "#2b8cbe", "#045a8d"],
    "Yellow-Brown Seq": ["#ffffd4", "#fed98e", "#fe9929", "#d95f0e", "#993404"],

    # ── Diverging (for showing contrast between two extremes) ──
    "Red-Blue Div": ["#b2182b", "#ef8a62", "#fddbc7", "#d1e5f0", "#67a9cf", "#2166ac"],
    "Purple-Green Div": ["#762a83", "#9970ab", "#c2a5cf", "#a6dba0", "#5aae61", "#1b7837"],
    "Brown-Teal Div": ["#8c510a", "#d8b365", "#f6e8c3", "#c7eae5", "#5ab4ac", "#01665e"],

    # ── Special purpose ──
    "Colorblind Safe": ["#0072b2", "#e69f00", "#009e73", "#cc79a7", "#56b4e9", "#d55e00", "#f0e442", "#000000"],
    "Print Friendly": ["#000000", "#e41a1c", "#377eb8", "#4daf4a", "#ff7f00"],
    "Warm Tones": ["#f94144", "#f3722c", "#f8961e", "#f9c74f", "#90be6d", "#43aa8b", "#577590"],
    "Cool Tones": ["#03045e", "#0077b6", "#00b4d8", "#90e0ef", "#caf0f8"],
    "Neon": ["#ff0066", "#00ff99", "#0099ff", "#ff9900", "#cc00ff", "#00ffcc", "#ffcc00"],
    "Muted Pastels": ["#a8dadc", "#e9c46a", "#f4a261", "#e76f51", "#264653", "#2a9d8f"],
    "Forest": ["#344e41", "#3a5a40", "#588157", "#a3b18a", "#dad7cd"],
    "Sunset": ["#ff595e", "#ff924c", "#ffca3a", "#6a4c93", "#1982c4", "#8ac926"],
    "Ocean Depth": ["#03045e", "#023e8a", "#0077b6", "#0096c7", "#00b4d8", "#48cae4", "#90e0ef"],

    # ── Maximum distinct (40 colors from matplotlib tab20 + tab20b) ──
    "40-Color Max Distinct": [
        "#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c", "#98df8a", "#d62728", "#ff9896",
        "#9467bd", "#c5b0d5", "#8c564b", "#c49c94", "#e377c2", "#f7b6d2", "#7f7f7f", "#c7c7c7",
        "#bcbd22", "#dbdb8d", "#17becf", "#9edae5",
        "#393b79", "#637939", "#8c6d31", "#843c39", "#7b4173", "#5254a3", "#8ca252", "#bd9e39",
        "#ad494a", "#a55194", "#6b6ecf", "#b5cf6b", "#e7ba52", "#d6616b", "#ce6dbd", "#9c9ede",
        "#cedb9c", "#e7cb94", "#e7969c", "#de9ed6",
    ],
}
# W172: default colours for charts whose marks are told apart by colour (Pie slices, Stacked Bar segments) when the
# palette is the "Tier (evidence)" sentinel: 20 distinct colours (the tier stays visible as the symbol in the label).
_CATEGORICAL_DEFAULT = _TAXA_PALETTES["20-Color: HighD Qualitative"]
_CATEGORICAL_CHARTS = frozenset({"Pie Chart", "Stacked Bar"})
_DAMAGE_CMAP_COLORS = [
    "#eeeeee", "#fff7bc", "#fec44f", "#fe9929", "#cc4c02", "#662506",
]

# Evidence tier shapes & colors (c6: T1 = every assessable evidence line met ... T5 none met, T6 = flagged; an old
# tier 0 is shown as T6, see _node_tier)
from ..tier_symbols import TEXT_GLYPHS as _TIER_TEXT_GLYPHS   # MetaMerge shape set: hexagon, pentagon, square, diamond, triangle, X
_TIER_SHAPES = {t: _TIER_TEXT_GLYPHS[t] for t in (1, 2, 3, 4, 5, 6)}
from ..tier_symbols import tier_hex_map as _tier_hex_map, UNGRADED as _TIER_UNGRADED  # noqa: E402

_TIER_COLORS = _tier_hex_map()   # unified T1-T6 palette (tier_symbols.py); same as tree node fill, badge, spider chip
_TIER_LABELS = {
    1: "T1 all lines met", 2: "T2 at most one unmet", 3: "T3 at most two unmet",
    4: "T4 some met", 5: "T5 none met", 6: "T6 flagged",
}

# Dark matplotlib style
_DARK_STYLE = {
    "figure.facecolor":  "#0d1220",
    "axes.facecolor":    "#131a28",
    "axes.edgecolor":    "#2c3a4a",
    "axes.labelcolor":   "#e6edf3",
    "axes.titlecolor":   "#e6edf3",
    "xtick.color":       "#e6edf3",
    "ytick.color":       "#e6edf3",
    "text.color":        "#e6edf3",
    "grid.color":        "#2c3a4a",
    "grid.linewidth":    0.5,
    "figure.dpi":        96,
}


def _cell_text_color(mappable, value) -> str:
    """Black or white in-cell text, chosen from the luminance of the colour the cell is drawn in."""
    from ..export_theme import text_color_on_cell
    try:
        return text_color_on_cell(mappable.cmap(mappable.norm(float(value))))
    except Exception:
        return "black"


# ─── Data helpers ─────────────────────────────────────────────────────────────

_KINGDOM_RANKS = {"kingdom", "superkingdom", "domain"}

# Community Analysis tab is DETACHED for v1 (audit 2026-11-26: taxon-table
# builder / filters give wrong results on real data).  All code is retained
# (community_panel.py, community_engine.py); only the tab entry point is gated.
# Developers can re-enable with FILLET_ENABLE_COMMUNITY=1 or by setting this
# flag to True.
COMMUNITY_ANALYSIS_ENABLED = False


def community_analysis_enabled() -> bool:
    """True when the Community Analysis tab should be shown."""
    import os as _os
    if COMMUNITY_ANALYSIS_ENABLED:
        return True
    return _os.environ.get("FILLET_ENABLE_COMMUNITY", "").strip().lower() in (
        "1", "true", "yes", "on")


def _walk_tree(node: dict, out: list, include_internal: bool = False,
                _kingdom: Optional[str] = None, _anc: tuple = ()) -> None:
    """Flatten the tree into `out`, tagging each node with `_inferred_kingdom`:
    the name of the nearest ancestor (or self) whose rank is kingdom/
    superkingdom/domain (e.g. Bacteria, Archaea, Viruses, Eukaryota is too
    broad on its own -- most Eukaryota-rank children resolve to a more
    specific kingdom like Metazoa/Viridiplantae/Fungi further down, which
    this correctly picks up since a deeper match overrides an inherited one).
    Not an NCBI-authoritative kingdom assignment (some lineages have no clean
    single kingdom-rank ancestor, e.g. some protist/incertae-sedis groups) --
    good enough for a coarse UI filter, not a taxonomic claim.

    W172: each node is also tagged with `_ancestors` (taxids of its ancestors, root first), used to detect a
    selection that holds an ancestor together with one of its descendants (their clade reads would be double-counted)."""
    rank = (node.get("rank") or "").lower()
    if rank in _KINGDOM_RANKS:
        _kingdom = node.get("name") or _kingdom
    node["_inferred_kingdom"] = _kingdom
    node["_ancestors"] = _anc
    children = node.get("children") or []
    if not children:
        out.append(node)
    else:
        if include_internal:
            out.append(node)
        child_anc = _anc + (str(node.get("taxid", "")),)
        for c in children:
            _walk_tree(c, out, include_internal, _kingdom, child_anc)


def _node_reads(node: dict) -> int:
    """Clade reads over ALL samples (node + descendants; blanks included). Only used for the taxa-list label and the
    'hide 0 reads' filter; every chart uses :func:`_node_reads_selected` (the ticked samples only)."""
    return int((node.get("metrics") or {}).get("hard_reads") or 0)


# W172: the two ways a node's reads can be counted.  "clade" = the node plus everything below it (what the tree shows;
# selecting a genus or family aggregates its subtree); "direct" = only the reads LCA-assigned exactly at the node (a
# disjoint partition of the classified reads: safe to sum, compare or use for diversity).
READS_CLADE = "clade"
READS_DIRECT = "direct"

# Charts that treat the taxa as a partition of the reads (proportions, diversity, ordination).  If the selection holds an
# ancestor together with one of its descendants, clade counts would count the same read twice, so these charts fall
# back to direct counts (and say so on the figure).
_PARTITION_CHARTS = frozenset({
    "Stacked Bar", "Pie Chart", "Rank Abundance", "PCoA", "PCA", "Alpha Diversity", "Rarefaction Curves",
    "Sample Correlation",
})
# The diversity / ordination / correlation charts: honest labelling (they share the problems that got Community mode
# detached for 1.1.0).
_DIVERSITY_CHARTS = frozenset({"PCoA", "PCA", "Alpha Diversity", "Rarefaction Curves", "Sample Correlation"})
def _fmt2(v: float) -> str:
    """Two decimals, never '-0.00' (Shannon of a one-taxon sample is -0.0; tiny negative r)."""
    s = f"{v:.2f}"
    return "0.00" if s == "-0.00" else s


_EXPLORATORY_NOTE = ("Exploratory: raw read counts (not rarefied, no library-size correction); not for statistical "
                     "inference.")
# AN5: these charts are computed over the SELECTED taxa only, so e.g. "Observed" is the richness of the selection
_SELECTED_TAXA_NOTE = "Computed over the selected taxa only (not all taxa in the samples)."


class NothingToPlotError(ValueError):
    """Raised by the export paths when the current selection leaves nothing to draw (instead of writing a blank image)."""


def _sample_reads(sm: dict, mode: str = READS_CLADE) -> int:
    """One sample's read count for a node under *mode* (direct falls back to the clade count for files that lack the key)."""
    sm = sm or {}
    if mode == READS_DIRECT:
        v = sm.get("direct_hard_reads")
        if v is None:
            v = sm.get("hard_reads")
    else:
        v = sm.get("hard_reads")
    return int(v or 0)


_NO_SUFFIX_RANKS = frozenset({"", "species", "no rank", "strain", "subspecies", "clade", "virtual", "root"})


def _node_label(node: dict) -> str:
    """Display name: the taxon name, with the rank appended for ranks above species ("Lactobacillaceae (family)")."""
    name = node.get("name") or str(node.get("taxid", "?"))
    rank = (node.get("rank") or "").strip()
    if rank.lower() in _NO_SUFFIX_RANKS:
        return name
    return f"{name} ({rank})"


def _has_ancestor_overlap(nodes: List[dict]) -> bool:
    """True when one selected node is an ancestor of another selected node."""
    ids = {str(n.get("taxid", "")) for n in nodes}
    for n in nodes:
        if ids.intersection(n.get("_ancestors") or ()):
            return True
    return False


def _node_reads_selected(node: dict, samples: List[str], mode: str = READS_CLADE) -> int:
    """Reads of *node* summed over the ticked *samples* only (the same numbers the matrix charts and the R export use)."""
    by_s = (node.get("metrics") or {}).get("by_sample") or {}
    return sum(_sample_reads(by_s.get(sid), mode) for sid in samples)


def _sel_weighted(node: dict, samples: List[str], mode: str, getter, fallback) -> float:
    """Reads-weighted mean of getter(per-sample metrics) over the ticked samples that hold reads of the node.
    No per-sample breakdown at all -> *fallback()* (the node-level value); reads in none of the ticked samples -> 0."""
    by_s = (node.get("metrics") or {}).get("by_sample") or {}
    if not by_s:
        return float(fallback())
    num = den = 0.0
    for sid in samples:
        sm = by_s.get(sid)
        if not sm:
            continue
        w = _sample_reads(sm, mode)
        if w <= 0:
            continue
        num += float(getter(sm) or 0) * w
        den += w
    return num / den if den > 0 else 0.0


def _node_damage_selected(node: dict, samples: List[str], mode: str = READS_CLADE) -> float:
    return _sel_weighted(node, samples, mode, lambda sm: sm.get("mean_damage_score"), lambda: _node_damage(node))


def _node_breadth_selected(node: dict, samples: List[str], mode: str = READS_CLADE) -> float:
    return _sel_weighted(node, samples, mode,
                         lambda sm: sm.get("best_reference_breadth") or sm.get("breadth_of_coverage"),
                         lambda: _node_breadth(node))


def _node_posterior_selected(node: dict, samples: List[str], mode: str = READS_CLADE) -> float:
    return _sel_weighted(node, samples, mode, _posterior_of, lambda: _node_posterior(node))


def _node_damage(node: dict) -> float:
    m = node.get("metrics") or {}
    # W44: one shared definition (own value, else hard_reads-weighted over NON-BLANK samples), not an unweighted mean.
    from ..authenticity_spokes import node_mean_damage_score
    return node_mean_damage_score(m)


def _weighted_nonblank_mean(by_s: dict, getter) -> float:
    """W44: hard_reads-weighted mean of getter(sample_metrics) over non-blank samples (all samples if every one is a
    blank control); falls back to a plain mean over that pool when no sample carries hard_reads."""
    items = [(sm or {}) for sm in by_s.values()]
    use = [sm for sm in items if not sm.get("is_negative_control")] or items
    if not use:
        return 0.0
    vals = [(float(getter(sm) or 0), float(sm.get("hard_reads") or sm.get("cumulative_hard_reads") or 0)) for sm in use]
    tw = sum(w for _, w in vals)
    if tw > 0:
        return sum(v * w for v, w in vals) / tw
    return sum(v for v, _ in vals) / len(vals)


def _node_breadth(node: dict) -> float:
    # best_reference_breadth is the real TaxonSummary/metrics_json field
    # (relic_lca.py); breadth_of_coverage is a legacy/no-producer key kept only
    # as a fallback for consistency with auth_panel.py's own
    # best_reference_breadth-then-breadth_of_coverage lookup order.
    m = node.get("metrics") or {}
    b = float(m.get("best_reference_breadth") or m.get("breadth_of_coverage") or 0)
    if b == 0:
        by_s = m.get("by_sample") or {}
        b = _weighted_nonblank_mean(
            by_s, lambda sm: sm.get("best_reference_breadth") or sm.get("breadth_of_coverage") or 0)
    return b


from ..figure_export import heatmap_label  # noqa: E402  (W34: shared row-label shortener)


def _node_tier(node: dict) -> Optional[int]:
    t = (node.get("metrics") or {}).get("authenticity_tier")
    if t is None:
        return None
    # W24: flagged is tier 6 under scheme c6 and tier 0 in files made with c5 / legacy; the charts have ONE flagged
    # class (T6), so an old tier 0 is plotted as T6 (same meaning, same colour).
    return 6 if int(t) == 0 else int(t)


def _posterior_of(m: dict) -> float:
    """W172: the real key is mean_posterior (viewer_sqlite writes it; nothing ever wrote posterior_probability, which
    made every posterior in this panel 0). posterior_probability is kept only as a legacy fallback."""
    v = m.get("mean_posterior")
    if v is None:
        v = m.get("posterior_probability")
    return float(v or 0)


def _node_posterior(node: dict) -> float:
    return _posterior_of(node.get("metrics") or {})


def _node_by_sample(node: dict, samples: List[str], mode: str = READS_CLADE) -> Dict[str, int]:
    m = node.get("metrics") or {}
    by_s = m.get("by_sample") or {}
    return {sid: _sample_reads(by_s.get(sid), mode) for sid in samples}


def _node_damage_by_sample(node: dict, samples: List[str]) -> Dict[str, float]:
    """Per-sample mean_damage_score -- needed (in addition to _node_by_sample's
    per-sample reads) so a reproducible-code export can faithfully reproduce
    the "Sample Damage" chart, which plots each sample's OWN damage
    distribution rather than the taxon-level aggregate _node_damage() returns."""
    m = node.get("metrics") or {}
    by_s = m.get("by_sample") or {}
    return {sid: float((by_s.get(sid) or {}).get("mean_damage_score") or 0) for sid in samples}


def _drop_virtual_nodes(nodes: List[dict]) -> List[dict]:
    """Filter out virtual/pseudo-taxon nodes (__unclassified__ etc.) for chart
    types that fundamentally need a real per-sample breakdown.

    2026-10 audit finding: viewer_sqlite._build_virtual_nodes() emits
    virtual-node metrics with NO by_sample key at all, so _node_by_sample()
    always returns 0 for every sample -- a virtual node with, say, 500,000
    real "no hits" reads silently showed as 0 in the Heatmap/PCoA/any other
    chart built from _build_matrix(), while Bar/Pie/Rank-Abundance (which
    read the node's top-level hard_reads directly, not by_sample) correctly
    showed the real total -- the SAME data disagreeing by orders of
    magnitude depending only on which chart type was selected. A fabricated
    per-sample split would be worse (inventing data this bucket doesn't
    actually have), so these chart types simply exclude virtual nodes
    rather than showing a misleading 0."""
    return [n for n in nodes if not n.get("is_virtual_node")]


def _is_user_t6(node: dict) -> bool:
    """True when the user marked this taxon T6 in the viewer (the exported ``tier`` is then the effective tier)."""
    try:
        from .. import user_tier as _ut
        return _ut.is_user_set(node.get("metrics"))
    except Exception:
        return False


def _top_n_order(mat, max_t: int) -> List[int]:
    """Row indices of the *max_t* rows with the most reads (summed over the columns), most abundant first; ties keep
    list order. All rows when there are no more than *max_t*."""
    import numpy as np
    totals = np.asarray(mat, dtype=float).sum(axis=1) if len(mat) else np.zeros(0)
    order = sorted(range(len(totals)), key=lambda i: (-totals[i], i))
    return order[:max_t]


def _build_matrix(nodes: List[dict], samples: List[str], mode: str = READS_CLADE):
    import numpy as np
    names = [_node_label(n) for n in nodes]
    mat = np.zeros((len(nodes), len(samples)), dtype=np.int64)
    for i, node in enumerate(nodes):
        by_s = _node_by_sample(node, samples, mode)
        for j, sid in enumerate(samples):
            mat[i, j] = by_s.get(sid, 0)
    return names, mat


def _bray_curtis(mat):
    import numpy as np
    n = mat.shape[1]
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            s = abs(mat[:, i] - mat[:, j]).sum()
            t = (mat[:, i] + mat[:, j]).sum()
            d = s / t if t > 0 else 0.0
            D[i, j] = D[j, i] = d
    return D


def _jaccard(mat):
    import numpy as np
    p = (mat > 0).astype(float)
    n = p.shape[1]
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            u = ((p[:, i] + p[:, j]) > 0).sum()
            s = ((p[:, i] > 0) & (p[:, j] > 0)).sum()
            D[i, j] = D[j, i] = (1 - s / u) if u > 0 else 0.0
    return D


def _pcoa(D):
    import numpy as np
    n = D.shape[0]
    D2 = D ** 2
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ D2 @ J
    vals, vecs = np.linalg.eigh(B)
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:, order]
    pos_mask = vals > 0
    vals_pos = vals[pos_mask]
    vecs_pos = vecs[:, pos_mask]
    coords = vecs_pos * np.sqrt(vals_pos)
    var_exp = vals_pos / vals_pos.sum() if vals_pos.sum() > 0 else vals_pos
    return coords, var_exp


def _shannon(col):
    """Shannon H'. NaN (undefined) for a sample with no reads."""
    import numpy as np
    p = col[col > 0]
    if p.size == 0:
        return float("nan")
    p = p / p.sum()
    return float(-np.sum(p * np.log(p)))


def _simpson(col):
    """Simpson 1-D. NaN (undefined) for a sample with no reads -- it used to return 1.0, the MAXIMUM diversity."""
    import numpy as np
    p = col[col > 0]
    if p.size == 0:
        return float("nan")
    p = p / p.sum()
    return float(1 - np.sum(p ** 2))


def _chao1(col):
    col = col[col > 0]
    s_obs = len(col)
    singletons = (col == 1).sum()
    doubletons = (col == 2).sum()
    if doubletons > 0:
        return float(s_obs + singletons ** 2 / (2 * doubletons))
    elif singletons > 0:
        return float(s_obs + singletons * (singletons - 1) / 2)
    return float(s_obs)


def _rarefaction_expected(col, steps: int = 20):
    """Expected richness at ``steps + 1`` evenly spaced depths: Hurlbert's analytic expectation
    ``E[S_n] = sum_i (1 - C(N - N_i, n) / C(N, n))`` (the exact limit of averaging infinitely many random subsamples),
    computed with lgamma over the DISTINCT read counts.  Deterministic, monotone, and O(distinct counts x steps) -- no
    per-read pool, so it is instant even for tens of millions of reads (the old code built a Python list of every read,
    redrew 20 random subsamples per sample on the GUI thread and gave a seed-dependent, non-monotone curve).
    Returns (depths, richness)."""
    from collections import Counter
    counts = [int(c) for c in col if c > 0]
    total = sum(counts)
    if total == 0:
        return [0], [0.0]
    depths = list(dict.fromkeys(int(i * total // steps) for i in range(steps + 1)))
    by_count = Counter(counts)
    lg_total = math.lgamma(total + 1)
    richness: List[float] = []
    for d in depths:
        if d <= 0:
            richness.append(0.0)
            continue
        lg_nd = math.lgamma(total - d + 1)
        s = 0.0
        for c, k in by_count.items():
            if total - c >= d:
                s += k * (1.0 - math.exp(math.lgamma(total - c + 1) + lg_nd
                                         - math.lgamma(total - c - d + 1) - lg_total))
            else:
                s += k
        richness.append(s)
    return depths, richness


def _rarefaction_once(col, steps: int = 20, rng=None):
    total = int(col.sum())
    if total == 0:
        return [0], [0]
    depths = list(dict.fromkeys(int(x) for x in
                                [i * total // steps for i in range(steps + 1)]))
    richness = []
    col_int = col.astype(int)
    pool = []
    for idx, cnt in enumerate(col_int):
        pool.extend([idx] * int(cnt))
    pool_arr = __import__("numpy").array(pool, dtype=int)
    if rng is None:
        rng = __import__("numpy").random.default_rng(42)
    for d in depths:
        if d == 0:
            richness.append(0)
            continue
        sub = rng.choice(pool_arr, size=min(d, len(pool_arr)), replace=False)
        richness.append(int(__import__("numpy").unique(sub).size))
    return depths, richness


# ─── Reproducible R (ggplot2) code export ────────────────────────────────────
# Each chart type gets a real, runnable R script (not a Python stub that only
# faithfully reproduces Stacked Bar) -- every template below was executed via
# a real `Rscript` against synthetic data during development and confirmed to
# produce a plot.png with no errors/warnings before being wired in here.

def _r_string(s: str) -> str:
    """Double-quoted R string literal with backslash/quote escaping."""
    return '"' + str(s).replace("\\", "\\\\").replace('"', '\\"') + '"'


def _r_char_vec(items: List[str]) -> str:
    return "c(" + ", ".join(_r_string(x) for x in items) + ")"


def _r_named_color_vec(d: Dict[int, str]) -> str:
    """Named R vector keyed by backtick-quoted integer literals, e.g.
    c(`1`="#F5C400", `2`="#D9DEE4", ...) (tier_symbols palette) -- matches how tier_color_for() in
    the generated preamble looks keys up via as.character(tier)."""
    parts = [f"`{k}`={_r_string(v)}" for k, v in sorted(d.items())]
    return "c(" + ", ".join(parts) + ")"


# Scatter Plot's X/Y metric combo values ("reads","damage","breadth","tier",
# "posterior") -> the data.csv/R `df` column each maps to. "reads" resolves to
# a column the R preamble computes itself (rowSums(mat) over the samples in
# THIS export), not the CSV's own reads_total -- the exported script may cover
# a different sample subset than reads_total was aggregated over.
_R_METRIC_COL_MAP: Dict[str, str] = {
    "reads": "reads_total_calc", "damage": "damage", "breadth": "breadth",
    "posterior": "mean_posterior", "tier": "tier",
}


def _node_breadth_by_sample(node: dict, samples: List[str]) -> Dict[str, float]:
    """Per-sample best-reference breadth (the Box/Violin 'breadth' metric needs each sample's OWN value)."""
    by_s = (node.get("metrics") or {}).get("by_sample") or {}
    out = {}
    for sid in samples:
        sm = by_s.get(sid) or {}
        out[sid] = float(sm.get("best_reference_breadth") or sm.get("breadth_of_coverage") or 0)
    return out


def _build_export_rows(nodes: List[dict], samples: List[str],
                       color_fn=None, mode: str = READS_CLADE) -> Tuple[List[str], List[list]]:
    """Shared by _export_csv() and _export_reproducible() -- one row per
    active node: taxon-level aggregates plus per-sample reads_<sid>,
    dmg_<sid> and brd_<sid> columns (the latter two needed for the
    "Sample Damage" and Box/Violin charts' R export to use each sample's OWN
    values rather than the taxon-level aggregate).

    W172: every number is computed over the TICKED samples only and with the same reads *mode* the charts use, so the
    CSV / R script equal what is on screen: reads_total = the sum of the reads_<sid> columns; damage / breadth /
    mean_posterior are reads-weighted over the ticked samples that hold reads of the taxon.

    Virtual nodes are omitted: they have no per-sample breakdown, so their
    reads_<sid> columns would all be 0 next to a non-zero reads_total."""
    nodes = _drop_virtual_nodes(nodes)
    _, mat = _build_matrix(nodes, samples, mode)
    header = (
        ["taxon", "taxid", "rank", "tier", "user_t6", "damage", "breadth", "mean_posterior", "reads_total"]
        + [f"reads_{sid}" for sid in samples]
        + [f"dmg_{sid}" for sid in samples]
        + [f"brd_{sid}" for sid in samples]
    )
    if color_fn is not None:
        header = header + ["taxon_color"]   # W34: the colour the viewer draws this taxon in
    rows = []
    for i, n in enumerate(nodes):
        t = _node_tier(n)
        dmg_by_sample = _node_damage_by_sample(n, samples)
        brd_by_sample = _node_breadth_by_sample(n, samples)
        row = [
            _node_label(n), n.get("taxid", ""), n.get("rank", ""),
            t if t is not None else "", 1 if _is_user_t6(n) else 0, _node_damage_selected(n, samples, mode),
            _node_breadth_selected(n, samples, mode),
            _node_posterior_selected(n, samples, mode), int(mat[i].sum()),
        ] + list(mat[i]) + [dmg_by_sample.get(sid, 0.0) for sid in samples] \
          + [brd_by_sample.get(sid, 0.0) for sid in samples]
        if color_fn is not None:
            row.append(color_fn(n, i))
        rows.append(row)
    return header, rows


_R_PREAMBLE_TEMPLATE = '''\
#!/usr/bin/env Rscript
# Reproducible plot script generated by Fillet GUI.
# Chart: __CHART_TITLE__
#
# Requirements: ggplot2 (install.packages("ggplot2") if missing)
# Usage: Rscript plot.R   (run from the same directory as data.csv)

suppressMessages(library(ggplot2))

# Page colour: white by default (publication); set dark <- TRUE for the dark-page variant.
dark <- __DARK_BOOL__
samples <- __SAMPLES_VEC__
tier_colors <- __TIER_COLORS_VEC__
sample_colors <- __SAMPLE_COLORS_VEC__
tier_labels <- __TIER_LABELS_VEC__
count_cmap <- __COUNT_CMAP_VEC__
global_scale <- __GLOBAL_SCALE__   # "Linear" | "Log" | "Sqrt" (the on-screen Scale option)

if (dark) {
  ink <- "#e6edf3"; page <- "#0d1220"; grid_col <- "#2c3a4a"
} else {
  ink <- "#111111"; page <- "#ffffff"; grid_col <- "#cccccc"
}
fillet_wrap_caption <- function(txt, width = 95) paste(strwrap(txt, width = width), collapse = "\\n")   # long captions are clipped otherwise
fillet_theme <- function() {
  theme_minimal() +
    theme(plot.background = element_rect(fill = page, colour = NA),
          panel.background = element_rect(fill = page, colour = NA),
          text = element_text(colour = ink), axis.text = element_text(colour = ink),
          plot.title = element_text(colour = ink), legend.text = element_text(colour = ink),
          legend.title = element_text(colour = ink),
          panel.grid = element_line(colour = grid_col))
}

# Data: the FINAL gated per-taxon summary as shown in the Fillet viewer (see README.txt for provenance)
df <- read.csv("data.csv", stringsAsFactors = FALSE, check.names = FALSE)
reads_cols <- paste0("reads_", samples)
mat <- as.matrix(df[, reads_cols, drop = FALSE])
mode(mat) <- "numeric"
rownames(mat) <- df$taxon
if (is.null(df$taxon_color)) df$taxon_color <- NA_character_
if (!length(sample_colors)) {
  sample_colors <- setNames(scales::hue_pal()(length(samples)), samples)
}
scale_counts <- function(x) {
  if (global_scale == "Log") log1p(x) else if (global_scale == "Sqrt") sqrt(x) else x
}
scale_label <- function(what) {
  if (global_scale == "Log") paste0("log(", what, " + 1)") else if (global_scale == "Sqrt") paste0("sqrt(", what, ")") else what
}

tier_color_for <- function(t) {
  key <- as.character(t)
  if (is.na(t) || !(key %in% names(tier_colors))) return("#9aa5b1")
  unname(tier_colors[[key]])
}
df$tier_color <- vapply(df$tier, tier_color_for, character(1))
# taxon -> on-screen colour (per-taxon override / palette / tier colour, as drawn in the viewer)
df$taxon_color <- ifelse(is.na(df$taxon_color) | df$taxon_color == "", df$tier_color, df$taxon_color)
taxon_cols <- setNames(df$taxon_color, df$taxon)
taxon_cols <- taxon_cols[!duplicated(names(taxon_cols))]

dmg_cols <- paste0("dmg_", samples)
dmg_mat <- as.matrix(df[, dmg_cols, drop = FALSE])
mode(dmg_mat) <- "numeric"
brd_cols <- paste0("brd_", samples)
brd_mat <- as.matrix(df[, brd_cols, drop = FALSE])
mode(brd_mat) <- "numeric"

'''

_R_TRAILER_TEMPLATE = '''
ggsave("plot.png", plot = p, width = __FIG_W__, height = __FIG_H__, dpi = 300, bg = page)
ggsave("plot.svg", plot = p, width = __FIG_W__, height = __FIG_H__, bg = page)
cat("Saved plot.png and plot.svg\\n")
'''

# Chart-body templates. Tokens (__UPPER_SNAKE__) are substituted per-export;
# everything else assumes the preamble's df/mat/samples/tier_colors/dmg_mat.
_R_CHART_BODIES: Dict[str, str] = {
    "Heatmap": '''\
use_log <- __HM_LOG__          # on-screen "Scale: Log" (the global Scale option also applies)
normalize <- __HM_NORM__       # on-screen "Normalise" (per-sample column maximum)
annotate_cells <- __HM_ANNOT__
tier_strip <- __HM_TIER__
hm <- mat
if (use_log && global_scale == "Linear") hm <- log1p(hm) else hm <- scale_counts(hm)
if (normalize) { cm <- apply(hm, 2, max); cm[cm == 0] <- 1; hm <- sweep(hm, 2, cm, "/") }
fill_name <- if (normalize) "normalised" else if (use_log || global_scale == "Log") "log(reads+1)" else if (global_scale == "Sqrt") "sqrt(reads)" else "reads"
n_tax <- nrow(mat); n_smp <- length(samples)
fs <- __HM_FS__                 # on-screen font size (Settings); labels fs-1, title fs+1, cell values max(4, fs-4)
show_legend <- __HM_LEGEND__
fig_h <- __FIG_H__
# Row labels: shortened to 32 characters with an ellipsis (as in the viewer), coloured by tier
# (white page: tier colours darkened to contrast >= 4.5 on white, exactly as the viewer's Light export does)
elide <- function(x, limit = 32) ifelse(nchar(x) > limit, paste0(sub("\\\\s+$", "", substr(x, 1, limit - 1)), "\\u2026"), x)
tax_lab <- elide(rownames(mat))
label_tier_cols <- if (dark) __HM_LABEL_DARK__ else __HM_LABEL_LIGHT__
lab_cols <- vapply(df$tier, function(t) {
  k <- as.character(t)
  if (is.na(t) || !(k %in% names(label_tier_cols))) ink else unname(label_tier_cols[[k]])
}, character(1))
# Colour scale: the viewer's colormap interpolated in RGB (matplotlib), 256 steps
ramp256 <- colorRampPalette(count_cmap, space = "rgb")(256)
lum <- function(col) {
  v <- as.numeric(col2rgb(col)) / 255
  lin <- ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4)
  sum(c(0.2126, 0.7152, 0.0722) * lin)
}
long <- do.call(rbind, lapply(seq_len(n_tax), function(i) {
  data.frame(row = i, xpos = seq_len(n_smp), value = as.numeric(hm[i, ]), reads = as.numeric(mat[i, ]),
             panel = "heat", stringsAsFactors = FALSE)
}))
long$y <- factor(long$row, levels = rev(seq_len(n_tax)))        # first taxon on top, as in the viewer
long$panel <- factor(long$panel, levels = c("Tier", "heat"))
vmin <- min(long$value); vmax <- max(long$value)
frac <- if (vmax > vmin) (long$value - vmin) / (vmax - vmin) else rep(0, nrow(long))
long$txt_col <- vapply(ramp256[pmin(floor(frac * 256), 255) + 1], function(cl) if (lum(cl) > 0.4) "black" else "white", character(1))
long$lbl <- format(long$reads, scientific = FALSE, trim = TRUE, big.mark = "")
sw <- 0.028 * n_smp   # tier strip width (fraction of the heatmap width, as in the viewer)
p <- ggplot() +
  geom_tile(data = long, aes(x = xpos, y = y, fill = value), colour = NA) +
  scale_fill_gradientn(colours = ramp256, name = fill_name) +
  scale_y_discrete(labels = rev(tax_lab), expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0),
                     breaks = function(lim) if (lim[1] < 0) numeric(0) else seq_len(n_smp),
                     labels = function(b) if (length(b)) samples[round(b)] else character(0)) +
  geom_rect(data = data.frame(xmin = 0.5, xmax = n_smp + 0.5, ymin = 0.5, ymax = n_tax + 0.5,
                              panel = factor("heat", levels = c("Tier", "heat"))),
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = NA, colour = if (dark) "#2c3a4a" else "#333333", linewidth = 0.75) +
  labs(title = "Read-count heatmap", x = NULL, y = NULL) +
  fillet_theme() +
  theme(plot.title = element_text(size = fs + 1, hjust = if (tier_strip) (sw / n_smp + 0.5) / (sw / n_smp + 1) else 0.5,
                                  margin = margin(b = 3)),
        plot.title.position = "panel",
        plot.margin = margin(12, 12, 12, 12, "pt"),
        axis.text.y = suppressWarnings(element_text(size = fs - 1, colour = rev(lab_cols), margin = margin(r = 3))),
        axis.text.x = element_text(size = fs - 1, angle = 35, hjust = 1, vjust = 1, colour = ink),
        axis.ticks.x = element_line(colour = ink, linewidth = 0.4),
        axis.ticks.length.x = unit(3.5, "pt"),
        axis.ticks.y = element_blank(),
        panel.grid = element_blank(), panel.spacing.x = unit(2, "pt"),
        strip.background = element_blank(), strip.clip = "off",
        strip.text =element_text(size = fs - 2, colour = ink, margin = margin(b = 3)),
        legend.title = element_text(size = fs, angle = 90, hjust = 0.5, colour = ink),
        legend.title.position = "right",
        legend.text = element_text(size = 10, colour = ink),
        legend.key.width = unit(0.12, "in"), legend.key.height = unit(0.1 * fig_h, "in"),   # colour bars are drawn 5x the key height: 0.5 x figure height
        legend.frame = element_rect(colour = if (dark) "#2c3a4a" else "#333333", fill = NA, linewidth = 0.4),
        legend.ticks = element_line(colour = ink, linewidth = 0.4))
if (!show_legend) p <- p + guides(fill = "none")
if (annotate_cells && n_tax <= 25 && n_smp <= 12) {
  p <- p + geom_text(data = long, aes(x = xpos, y = y, label = lbl), colour = long$txt_col,
                     size = max(4, fs - 4) / ggplot2::.pt)
}
if (tier_strip) {
  # tier colour strip directly left of the heatmap (row 1 at the top), taxon labels to its left, "Tier" above it
  strip_df <- data.frame(xpos = -sw / 2, y = factor(seq_len(n_tax), levels = rev(seq_len(n_tax))),
                         panel = factor("Tier", levels = c("Tier", "heat")))
  p <- p +
    geom_tile(data = strip_df, aes(x = xpos, y = y), width = sw, height = 1, fill = df$tier_color, colour = NA) +
    facet_grid(. ~ panel, scales = "free_x", space = "free_x", labeller = as_labeller(c(Tier = "Tier", heat = "")))
}
''',
    "Stacked Bar": '''\
max_taxa <- __SB_MAX__           # the viewer shows the TOP N taxa by reads; the rest are pooled as "Other"
proportional <- __SB_PROP__
tot <- rowSums(mat)
keep <- order(-tot, seq_len(nrow(mat)))[seq_len(min(nrow(mat), max_taxa))]
sm <- mat[keep, , drop = FALSE]
if (nrow(mat) > length(keep)) {
  other <- colSums(mat) - colSums(sm)
  sm <- rbind(sm, other)
  rownames(sm)[nrow(sm)] <- paste0("Other (", nrow(mat) - length(keep), " taxa)")
  taxon_cols[[rownames(sm)[nrow(sm)]]] <- "#8a96a3"
}
if (proportional) {
  cs <- colSums(mat); cs[cs == 0] <- 1
  sm <- sweep(sm, 2, cs, "/") * 100
} else if (global_scale == "Sqrt") {
  sm <- sqrt(sm)
}
long <- do.call(rbind, lapply(seq_len(nrow(sm)), function(i) {
  data.frame(taxon = rownames(sm)[i], sample = samples, reads = as.numeric(sm[i, ]),
             stringsAsFactors = FALSE)
}))
long$taxon <- factor(long$taxon, levels = rev(rownames(sm)))   # first taxon at the bottom of the stack
long$sample <- factor(long$sample, levels = samples)
y_lab <- if (proportional) "%" else if (global_scale == "Sqrt") "sqrt(Reads)" else "Reads"
p <- ggplot(long, aes(x = sample, y = reads, fill = taxon)) +
  geom_col(color = if (dark) "#0d1220" else "#ffffff", linewidth = 0.2, alpha = 0.92) +
  scale_fill_manual(values = taxon_cols, breaks = rownames(sm), name = NULL) +
  labs(title = "Taxonomic composition — stacked bar", x = NULL, y = y_lab) +
  fillet_theme() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
if (!proportional && global_scale == "Log") p <- p + scale_y_log10()
''',
    "Bubble Plot": '''\
long <- do.call(rbind, lapply(seq_len(nrow(mat)), function(i) {
  data.frame(taxon = rownames(mat)[i], sample = samples, reads = as.numeric(mat[i, ]),
             stringsAsFactors = FALSE)
}))
long <- long[long$reads > 0, ]
by_tier <- __BB_TIER__          # on-screen "Colour by tier" (else one colour per sample)
use_log <- __BB_LOG__
long$size_val <- if (use_log || global_scale == "Log") log1p(long$reads) else if (global_scale == "Sqrt") sqrt(long$reads) else long$reads
long$taxon <- factor(long$taxon, levels = rev(rownames(mat)))
long$sample <- factor(long$sample, levels = samples)
long$col <- if (by_tier) taxon_cols[as.character(long$taxon)] else sample_colors[as.character(long$sample)]
p <- ggplot(long, aes(x = sample, y = taxon, size = size_val, color = col)) +
  geom_point(alpha = 0.7) +
  scale_color_identity() +
  scale_size_area(max_size = 14, name = scale_label("Reads")) +
  labs(title = "Bubble plot — read counts", x = NULL, y = NULL) +
  fillet_theme() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
''',
    "Bar Chart": '''\
sort_mode <- __BAR_SORT__       # "List order" | "By reads" | "Alphabetical"
use_log <- __BAR_LOG__
df$reads_total_calc <- rowSums(mat)
ord <- if (sort_mode == "By reads") order(-df$reads_total_calc) else if (sort_mode == "Alphabetical") order(df$taxon) else seq_len(nrow(df))
df_sorted <- df[ord, ][seq_len(min(nrow(df), 40)), ]     # the viewer shows at most 40 bars
df_sorted$taxon <- factor(df_sorted$taxon, levels = rev(unique(df_sorted$taxon)))   # first bar on top
df_sorted$val <- if (use_log) df_sorted$reads_total_calc else if (global_scale == "Sqrt") sqrt(df_sorted$reads_total_calc) else df_sorted$reads_total_calc
p <- ggplot(df_sorted, aes(x = taxon, y = val, fill = taxon_color)) +
  geom_col() +
  scale_fill_identity() +
  coord_flip() +
  labs(title = "Read counts per taxon", x = NULL, y = if (global_scale == "Sqrt" && !use_log) "sqrt(Reads)" else "Reads") +
  fillet_theme()
if (use_log || global_scale == "Log") p <- p + scale_y_log10()
''',
    "Pie Chart": '''\
pie_col <- __PIE_COL__
df$reads_total_calc <- rowSums(mat)
pie_df <- df[df[[pie_col]] > 0, c("taxon", pie_col)]
names(pie_df)[2] <- "value"
pie_df <- pie_df[order(-pie_df$value), ]
MAX_SLICES <- __PIE_MAX__
if (nrow(pie_df) > MAX_SLICES) {
  top <- pie_df[1:(MAX_SLICES - 1), ]
  other <- data.frame(taxon = "Other", value = sum(pie_df$value[MAX_SLICES:nrow(pie_df)]))
  pie_df <- rbind(top, other)
}
pie_cols <- c(taxon_cols, Other = count_cmap[1])
pie_df$taxon <- factor(pie_df$taxon, levels = pie_df$taxon)
pie_df$pct <- pie_df$value / sum(pie_df$value) * 100
p <- ggplot(pie_df, aes(x = "", y = value, fill = taxon)) +
  geom_col(width = 1, color = page, linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), position = position_stack(vjust = 0.5), size = 2.6,
            colour = "#1a1a1a") +
  scale_fill_manual(values = pie_cols, breaks = levels(pie_df$taxon), name = NULL) +
  coord_polar(theta = "y") +
  labs(title = if (pie_col == "reads_total_calc") "Composition (ticked samples merged)" else paste0("Composition — ", sub("^reads_", "", pie_col)),
       fill = NULL, x = NULL, y = NULL) +
  fillet_theme() + theme(axis.text = element_blank(), panel.grid = element_blank())
''',
    "Rank Abundance": '''\
df$reads_total_calc <- rowSums(mat)
ra <- sort(df$reads_total_calc[df$reads_total_calc > 0], decreasing = TRUE)
ra_df <- data.frame(rank = seq_along(ra), reads = ra)
p <- ggplot(ra_df, aes(x = rank, y = reads)) +
  geom_point(color = "#3498e0") +
  geom_line(color = "#3498e0", alpha = 0.6) +
  scale_x_log10() +
  labs(title = "Rank-abundance (Whittaker) plot", x = "Rank (log)", y = if (__RA_LOG__) "Reads (log)" else "Reads") +
  fillet_theme()
if (__RA_LOG__) p <- p + scale_y_log10()
''',
    "PCoA": '''\
dist_method <- __DIST_METHOD__
n <- ncol(mat)
if (n < 3) {
  cat("PCoA requires >= 3 samples -- only", n, "present in this export. Skipping plot.\\n")
  quit(save = "no", status = 0)
}
D <- matrix(0, n, n)
for (i in seq_len(n)) {
  for (j in seq_len(n)) {
    if (i == j) next
    if (dist_method == "jaccard") {
      pi_ <- mat[, i] > 0; pj_ <- mat[, j] > 0
      u <- sum(pi_ | pj_); s <- sum(pi_ & pj_)
      D[i, j] <- if (u > 0) 1 - s / u else 0
    } else {
      s <- sum(abs(mat[, i] - mat[, j])); tt <- sum(mat[, i] + mat[, j])
      D[i, j] <- if (tt > 0) s / tt else 0
    }
  }
}
rownames(D) <- colnames(D) <- samples
mds <- cmdscale(as.dist(D), k = min(2, n - 1), eig = TRUE)
coords <- as.data.frame(mds$points)
if (ncol(coords) < 2) coords$V2 <- 0
names(coords)[1:2] <- c("PC1", "PC2")
coords$sample <- samples
var_exp <- mds$eig / sum(mds$eig[mds$eig > 0]) * 100   # positive-eigenvalue denominator, as in the viewer
p <- ggplot(coords, aes(x = PC1, y = PC2, color = sample, label = sample)) +
  geom_point(size = 4) +
  geom_text(vjust = -1, size = 3, show.legend = FALSE) +
  scale_color_manual(values = sample_colors) +
  labs(title = paste0("PCoA — ", ifelse(dist_method == "jaccard", "Jaccard", "Bray-Curtis")),
       x = sprintf("PC1 (%.1f%%)", var_exp[1]),
       y = sprintf("PC2 (%.1f%%)", if (length(var_exp) > 1) var_exp[2] else 0),
       caption = fillet_wrap_caption("Exploratory: raw read counts (not rarefied, no library-size correction); not for statistical inference. Computed over the selected taxa only.")) +
  fillet_theme()
''',
    "PCA": '''\
X <- t(mat)
if (nrow(X) < 2) {
  cat("PCA requires >= 2 samples -- only", nrow(X), "present in this export. Skipping plot.\\n")
  quit(save = "no", status = 0)
}
Xc <- scale(X, center = TRUE, scale = FALSE)
col_sd <- apply(X, 2, sd)
col_sd[col_sd == 0] <- 1
Xs <- sweep(Xc, 2, col_sd, "/")
sv <- svd(Xs)
var_exp <- (sv$d^2) / sum(sv$d^2) * 100
scores <- as.data.frame(sweep(sv$u, 2, sv$d, "*")[, 1:min(2, ncol(sv$u)), drop = FALSE])   # PC scores U*S, as in the viewer
if (ncol(scores) < 2) scores$V2 <- 0
names(scores)[1:2] <- c("PC1", "PC2")
scores$sample <- samples
p <- ggplot(scores, aes(x = PC1, y = PC2, color = sample, label = sample)) +
  geom_point(size = 4) +
  geom_text(vjust = -1, size = 3, show.legend = FALSE) +
  scale_color_manual(values = sample_colors) +
  labs(title = "PCA — taxa × samples matrix",
       x = sprintf("PC1 (%.1f%%)", var_exp[1]),
       y = sprintf("PC2 (%.1f%%)", if (length(var_exp) > 1) var_exp[2] else 0),
       caption = fillet_wrap_caption("Exploratory: raw read counts (not rarefied, no library-size correction); not for statistical inference. Computed over the selected taxa only.")) +
  fillet_theme()
''',
    "Alpha Diversity": '''\
metric_name <- __ALPHA_METRIC__
shannon <- function(col) { p <- col[col > 0]; if (length(p) == 0) return(NA_real_); p <- p / sum(p); -sum(p * log(p)) }
simpson <- function(col) { p <- col[col > 0]; if (length(p) == 0) return(NA_real_); p <- p / sum(p); 1 - sum(p^2) }
chao1 <- function(col) {
  col <- col[col > 0]
  s_obs <- length(col)
  singletons <- sum(col == 1); doubletons <- sum(col == 2)
  if (doubletons > 0) return(s_obs + singletons^2 / (2 * doubletons))
  if (singletons > 0) return(s_obs + singletons * (singletons - 1) / 2)
  s_obs
}
metric_fn <- switch(metric_name,
  "Shannon H'" = shannon, "Simpson 1-D" = simpson, "Chao1" = chao1,
  "Observed" = function(col) sum(col > 0), shannon)
values <- apply(mat, 2, metric_fn)
div_df <- data.frame(sample = factor(samples, levels = samples), value = values)
div_df$label <- ifelse(is.na(div_df$value), "no reads", sub("^-0[.]00$", "0.00", sprintf("%.2f", div_df$value)))   # never "-0.00"
p <- ggplot(div_df, aes(x = sample, y = value, fill = sample)) +
  geom_col(show.legend = FALSE, na.rm = TRUE) +
  geom_text(aes(label = label), vjust = -0.3, size = 3, colour = ink, na.rm = TRUE) +
  scale_fill_manual(values = sample_colors) +
  labs(title = paste0("Alpha diversity — ", metric_name), x = NULL, y = metric_name,
       caption = fillet_wrap_caption("Exploratory: raw read counts (not rarefied, no library-size correction); not for statistical inference. Computed over the selected taxa only.")) +
  fillet_theme() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
''',
    "Rarefaction Curves": '''\
# Expected richness (Hurlbert's analytic expectation of random subsampling): deterministic, no seed.
rarefy_curve <- function(col, steps = 20) {
  cnt <- col[col > 0]
  total <- sum(cnt)
  if (total == 0) return(data.frame(depth = 0, richness = 0))
  depths <- ((0:steps) * total) %/% steps
  depths <- unique(depths)
  richness <- sapply(depths, function(d) {
    if (d <= 0) return(0)
    ok <- (total - cnt) >= d
    r <- rep(1, length(cnt))
    r[ok] <- 1 - exp(lgamma(total - cnt[ok] + 1) + lgamma(total - d + 1) - lgamma(total - cnt[ok] - d + 1) - lgamma(total + 1))
    sum(r)
  })
  data.frame(depth = depths, richness = richness)
}
curves <- do.call(rbind, lapply(seq_along(samples), function(j) {
  cbind(rarefy_curve(mat[, j]), sample = samples[j])
}))
p <- ggplot(curves, aes(x = depth, y = richness, color = sample)) +
  geom_line() + geom_point(size = 1) +
  scale_color_manual(values = sample_colors) +
  labs(title = "Rarefaction curves", x = "Sequencing depth (reads)", y = "Expected taxa (analytic)",
       caption = fillet_wrap_caption("Exploratory: raw read counts (not rarefied, no library-size correction); not for statistical inference. Computed over the selected taxa only.")) +
  fillet_theme()
''',
    "Sample Correlation": '''\
method <- __CORR_METHOD__
R <- cor(mat, method = method)
long <- expand.grid(sample_x = samples, sample_y = samples, stringsAsFactors = FALSE)
long$r <- as.vector(R)
long$sample_x <- factor(long$sample_x, levels = samples)
long$sample_y <- factor(long$sample_y, levels = rev(samples))
p <- ggplot(long, aes(x = sample_x, y = sample_y, fill = r)) +
  geom_tile(color = "grey20") +
  geom_text(aes(label = ifelse(is.na(r), "n/a", sub("^-0[.]00$", "0.00", sprintf("%.2f", r)))), size = 3) +
  scale_fill_gradient2(low = "#e03838", mid = "#1c2536", high = "#50b840",
                       midpoint = 0, limits = c(-1, 1), name = "r") +
  labs(title = paste0(tools::toTitleCase(method), " correlation — samples"), x = NULL, y = NULL,
       caption = fillet_wrap_caption("Exploratory: raw read counts (not rarefied, no library-size correction); not for statistical inference. Computed over the selected taxa only.")) +
  fillet_theme() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
''',
    "Scatter Plot": '''\
x_col <- __X_COL__
y_col <- __Y_COL__
df$reads_total_calc <- rowSums(mat)
df <- df[df$reads_total_calc > 0, , drop = FALSE]     # taxa with no reads in the ticked samples are not plotted
p <- ggplot(df, aes(x = .data[[x_col]], y = .data[[y_col]], color = tier_color, label = taxon)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_identity() +
  geom_text(vjust = -1, size = 2.5, show.legend = FALSE) +
  labs(title = paste0("Scatter: ", x_col, " vs ", y_col), x = x_col, y = y_col) +
  fillet_theme()
''',
    "Box / Violin": '''\
plot_type <- __BOX_TYPE__
metric <- __BOX_METRIC__
df$reads_total_calc <- rowSums(mat)
if (metric == "reads") {
  long <- do.call(rbind, lapply(seq_along(samples), function(j) {
    vals <- mat[, j]; vals <- vals[vals > 0]
    if (length(vals) == 0) vals <- 0
    data.frame(sample = samples[j], value = vals)
  }))
} else {
  # damage / breadth: each sample's OWN value, for the taxa that have reads in that sample (a 0 is data)
  src <- if (metric == "damage") dmg_mat else brd_mat
  long <- do.call(rbind, lapply(seq_along(samples), function(j) {
    vals <- src[mat[, j] > 0, j]
    if (length(vals) == 0) return(NULL)
    data.frame(sample = samples[j], value = vals)
  }))
}
long$sample <- factor(long$sample, levels = samples)
p <- ggplot(long, aes(x = sample, y = value, fill = sample))
if (plot_type == "Violin") {
  p <- p + geom_violin(show.legend = FALSE)
} else {
  p <- p + geom_boxplot(show.legend = FALSE)
}
p <- p + scale_fill_manual(values = sample_colors) +
  labs(title = paste0(plot_type, " — ", metric, " distribution per sample"), x = NULL, y = metric) +
  fillet_theme() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
''',
    "Damage vs Reads": '''\
df$reads_total_calc <- rowSums(mat)
df <- df[df$reads_total_calc > 0, , drop = FALSE]
p <- ggplot(df, aes(x = reads_total_calc, y = damage, color = tier_color, label = taxon)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_identity() +
  scale_x_continuous(trans = scales::pseudo_log_trans(base = 10)) +
  geom_hline(yintercept = median(df$damage), linetype = "dashed", color = "#7890a0") +
  labs(title = "Damage vs reads — authenticity fingerprint", x = "Reads (symlog)",
       y = "Mean per-read damage score (diluted)",
       subtitle = sprintf("dashed line = median of the plotted taxa (%.3f); no fixed value separates genuine from modern DNA", median(df$damage))) +
  fillet_theme()
''',
    "Damage vs Breadth": '''\
df$reads_total_calc <- rowSums(mat)
df <- df[df$reads_total_calc > 0, , drop = FALSE]
p <- ggplot(df, aes(x = breadth, y = damage, color = tier_color, size = reads_total_calc, label = taxon)) +
  geom_point(alpha = 0.8) +
  scale_color_identity() +
  scale_size_continuous(range = c(2, 10), name = "Reads") +
  labs(title = "Damage vs breadth of coverage", x = "Breadth of coverage (best reference)",
       y = "Mean per-read damage score (diluted)") +
  fillet_theme()
''',
    "Tier Summary": '''\
stacked <- __STACKED_BOOL__
tier_levels <- names(tier_colors)
if (stacked && length(samples) > 1) {
  rows <- list()
  for (sid in samples) {
    for (t in tier_levels) {
      cnt <- sum(as.character(df$tier) == t & df[[paste0("reads_", sid)]] > 0, na.rm = TRUE)
      rows[[length(rows) + 1]] <- data.frame(sample = sid, tier = t, count = cnt)
    }
  }
  long <- do.call(rbind, rows)
  long$sample <- factor(long$sample, levels = samples)
  long$tier <- factor(long$tier, levels = tier_levels)
  p <- ggplot(long, aes(x = sample, y = count, fill = tier)) +
    geom_col() +
    scale_fill_manual(values = tier_colors[tier_levels], labels = tier_labels[tier_levels]) +
    labs(title = "Evidence tier counts per sample", x = NULL, y = "Number of taxa") +
    fillet_theme() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
} else {
  has_reads <- rowSums(mat) > 0
  counts <- sapply(tier_levels, function(t) sum(as.character(df$tier) == t & has_reads, na.rm = TRUE))
  tsum <- data.frame(tier = factor(tier_levels, levels = tier_levels), count = counts)
  p <- ggplot(tsum, aes(x = tier, y = count, fill = tier)) +
    geom_col(show.legend = FALSE) +
    scale_fill_manual(values = tier_colors[tier_levels], labels = tier_labels[tier_levels]) +
    labs(title = "Evidence tier counts", x = NULL, y = "Number of taxa") +
    fillet_theme()
}
''',
    "Sample Damage": '''\
plot_type <- __SDMG_TYPE__
long <- do.call(rbind, lapply(seq_along(samples), function(j) {
  vals <- dmg_mat[mat[, j] > 0, j]      # taxa with reads in this sample; a 0 is data
  if (length(vals) == 0) return(NULL)
  data.frame(sample = samples[j], value = vals)
}))
long$sample <- factor(long$sample, levels = samples)
p <- ggplot(long, aes(x = sample, y = value, fill = sample))
if (plot_type == "Violin") {
  p <- p + geom_violin(show.legend = FALSE)
} else {
  p <- p + geom_boxplot(show.legend = FALSE)
}
p <- p + scale_fill_manual(values = sample_colors) +
  geom_hline(yintercept = median(long$value), linetype = "dashed", color = "#7890a0") +
  labs(title = "Per-sample damage-score distribution", x = NULL, y = "Mean per-read damage score (diluted)",
       subtitle = sprintf("dashed line = median over all plotted taxa (%.3f)", median(long$value))) +
  fillet_theme() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
''',
}


def _heatmap_label_colors(theme: str) -> Dict[int, str]:
    """Tier -> colour of the heatmap row label as the viewer's Export theme draws it (same rule as
    export_theme.apply_export_theme: tier hue kept, lightness moved until WCAG contrast >= 4.5 on the page)."""
    import matplotlib.colors as mc
    from ..export_theme import THEMES, normalise_theme, luminance, ensure_contrast
    t = THEMES[normalise_theme(theme)]
    bg = mc.to_rgb(t["fig_bg"])
    dark_target = luminance(bg) < 0.5
    out: Dict[int, str] = {}
    for tier, col in _TIER_COLORS.items():
        rgb = mc.to_rgb(col)
        chrome = (luminance(rgb) > 0.6) if not dark_target else (luminance(rgb) < 0.15)
        out[tier] = t["fg"] if chrome else mc.to_hex(ensure_contrast(rgb, bg))
    return out


def _rbool(v: object) -> str:
    return "TRUE" if v else "FALSE"


def _build_r_script(chart: str, opts: Dict[str, object], samples: List[str],
                     tier_colors: Dict[int, str], fig_w: float = 8.0, fig_h: float = 5.0,
                     sample_colors: Optional[Dict[str, str]] = None, dark: bool = False) -> str:
    """Assemble a complete, standalone R script for *chart* -- preamble (data
    loading/prep, shared by every chart type) + this chart's body (a real
    ggplot2 snippet, individually verified via `Rscript` during development)
    + a trailer that saves plot.png/plot.svg. Falls back to Stacked Bar's
    body for any chart name not in _R_CHART_BODIES (should not happen given
    _CHART_NAMES is exhaustive, but never silently emit an empty script)."""
    preamble = (
        _R_PREAMBLE_TEMPLATE
        .replace("__CHART_TITLE__", chart)
        .replace("__SAMPLES_VEC__", _r_char_vec(samples))
        .replace("__TIER_COLORS_VEC__", _r_named_color_vec(tier_colors))
        .replace("__TIER_LABELS_VEC__", _r_named_color_vec({k: v for k, v in _TIER_LABELS.items()}))
        .replace("__DARK_BOOL__", _rbool(dark))
        .replace("__SAMPLE_COLORS_VEC__",
                 ("c(" + ", ".join(f"{_r_string(s)}={_r_string(c)}" for s, c in (sample_colors or {}).items()
                                   if s in samples) + ")") if sample_colors else "character(0)")
        .replace("__COUNT_CMAP_VEC__", _r_char_vec(_COUNT_CMAP_COLORS))
        .replace("__GLOBAL_SCALE__", _r_string(opts.get("global_scale", "Linear")))
    )
    body = _R_CHART_BODIES.get(chart, _R_CHART_BODIES["Stacked Bar"])
    body = (
        body
        .replace("__HM_LOG__", _rbool(opts.get("log_scale", False)))
        .replace("__HM_NORM__", _rbool(opts.get("normalize", False)))
        .replace("__HM_ANNOT__", _rbool(opts.get("annotate", False)))
        .replace("__HM_TIER__", _rbool(opts.get("tier_strip", True)))
        .replace("__HM_FS__", str(int(opts.get("font_size", 9))))
        .replace("__HM_LEGEND__", _rbool(opts.get("show_legend", True)))
        .replace("__HM_LABEL_LIGHT__", _r_named_color_vec(_heatmap_label_colors("light")))
        .replace("__HM_LABEL_DARK__", _r_named_color_vec(_heatmap_label_colors("dark")))
        .replace("__FIG_H__", str(fig_h))
        .replace("__SB_MAX__", str(int(opts.get("sb_max", 15))))
        .replace("__SB_PROP__", _rbool(opts.get("sb_prop", False)))
        .replace("__BB_TIER__", _rbool(opts.get("bb_tier", True)))
        .replace("__BB_LOG__", _rbool(opts.get("bb_log", False)))
        .replace("__BAR_SORT__", _r_string(opts.get("bar_sort", "List order")))
        .replace("__BAR_LOG__", _rbool(opts.get("bar_log", False)))
        .replace("__PIE_MAX__", str(int(opts.get("pie_max", 12))))
        .replace("__RA_LOG__", _rbool(opts.get("ra_log", True)))
        .replace("__PIE_COL__", _r_string(opts.get("pie_col", "reads_total_calc")))
        .replace("__DIST_METHOD__", _r_string(opts.get("dist_method", "bray")))
        .replace("__ALPHA_METRIC__", _r_string(opts.get("alpha_metric", "Shannon H'")))
        .replace("__CORR_METHOD__", _r_string(opts.get("corr_method", "pearson")))
        .replace("__X_COL__", _r_string(opts.get("x_col", "reads_total_calc")))
        .replace("__Y_COL__", _r_string(opts.get("y_col", "damage")))
        .replace("__BOX_TYPE__", _r_string(opts.get("box_type", "Box")))
        .replace("__BOX_METRIC__", _r_string(opts.get("box_metric", "reads")))
        .replace("__STACKED_BOOL__", "TRUE" if opts.get("stacked") else "FALSE")
        .replace("__SDMG_TYPE__", _r_string(opts.get("sdmg_type", "Box")))
    )
    trailer = (
        _R_TRAILER_TEMPLATE
        .replace("__FIG_W__", str(fig_w))
        .replace("__FIG_H__", str(fig_h))
    )
    return preamble + body + trailer


# ─── UI helpers ───────────────────────────────────────────────────────────────

def _lbl(text: str) -> QLabel:
    l = QLabel(text)
    l.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
    return l


def _vsep() -> QFrame:
    """Thin option-bar divider: 1 px, theme-coloured (palette mid), fixed height, so it can never look like a white
    handle sitting on the edge of the combo box before it."""
    f = QFrame()
    f.setFrameShape(QFrame.NoFrame)
    f.setFixedSize(1, 20)
    f.setStyleSheet("QFrame { background: palette(mid); border: none; }")
    f.setProperty("flowSeparator", True)
    return f


def _scroll_ss(bg: str) -> str:
    """Chart scroll area: flat background plus slim, theme-coloured scroll bars (the default light bars looked like stray
    white bars beside a fixed-size chart)."""
    return (f"QScrollArea {{ border: none; background: {bg}; }} "
            f"QScrollBar:vertical {{ background: {bg}; width: 10px; margin: 0; }} "
            f"QScrollBar:horizontal {{ background: {bg}; height: 10px; margin: 0; }} "
            "QScrollBar::handle:vertical { background: palette(mid); min-height: 24px; border-radius: 4px; margin: 1px; } "
            "QScrollBar::handle:horizontal { background: palette(mid); min-width: 24px; border-radius: 4px; margin: 1px; } "
            "QScrollBar::add-line, QScrollBar::sub-line { width: 0; height: 0; border: none; background: none; } "
            "QScrollBar::add-page, QScrollBar::sub-page { background: none; }")


# ─── _TaxaSelector ────────────────────────────────────────────────────────────

class _TaxaSelector(QWidget):
    """Taxa checklist with search filter, MetaMerge-style tier badges, drag reorder."""

    changed = Signal()
    # Emitted when user picks a palette: (palette_name,)
    palette_changed = Signal(str)
    # Emitted when user sets taxon colour: ([taxid, ...], hex_color)
    color_set = Signal(list, str)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._original_order: List[dict] = []
        self._auto_taxids: List[str] = []
        self._mode = "auto"
        self._search_text: str = ""
        self._kingdom_filter: str = "__all__"
        self._build_ui()

    def _build_ui(self) -> None:
        lay = QVBoxLayout(self)
        lay.setContentsMargins(2, 2, 2, 2)
        lay.setSpacing(3)

        # Mode selector
        self._mode_combo = QComboBox()
        self._mode_combo.addItem("Auto (from tree selection)", "auto")
        self._mode_combo.addItem("Custom checklist", "custom")
        self._mode_combo.setFixedHeight(22)
        self._mode_combo.setToolTip(
            "Auto: chart reflects tree/list selection (nothing plotted until you\n"
            "  select taxa in the tree, or check some below).\n"
            "Custom: chart uses whichever taxa are checked in this list, in list order."
        )
        self._mode_combo.currentIndexChanged.connect(self._on_mode_changed)
        lay.addWidget(self._mode_combo)

        # Search
        self._search = QLineEdit()
        self._search.setPlaceholderText("🔍 Filter taxa…")
        self._search.setFixedHeight(22)
        self._search.textChanged.connect(self._on_search)
        lay.addWidget(self._search)

        # Kingdom + zero-read filters (2026-09-22: with hundreds/thousands of
        # taxa in a dataset, most of which have no supported reads and show
        # greyed-out, finding the handful that actually matter meant scrolling
        # through a wall of noise -- these two filters cut that down.)
        filt_row = QHBoxLayout()
        filt_row.setSpacing(3)
        kingdom_lbl = QLabel("Kingdom:")
        kingdom_lbl.setStyleSheet("color: #7890a0; font-size: 8pt;")
        filt_row.addWidget(kingdom_lbl)
        self._kingdom_combo = QComboBox()
        self._kingdom_combo.setFixedHeight(20)
        self._kingdom_combo.addItem("All", "__all__")
        self._kingdom_combo.setToolTip(
            "Show only taxa under this kingdom/superkingdom/domain (inferred "
            "from each taxon's own lineage in this file -- not a fixed list, "
            "only kingdoms actually present in this dataset are offered)."
        )
        self._kingdom_combo.currentIndexChanged.connect(self._on_kingdom_filter_changed)
        filt_row.addWidget(self._kingdom_combo, 1)
        lay.addLayout(filt_row)

        self._hide_zero_reads_chk = QCheckBox("Hide unsupported (0 reads) taxa")
        self._hide_zero_reads_chk.setChecked(True)
        self._hide_zero_reads_chk.setStyleSheet("font-size: 8pt;")
        self._hide_zero_reads_chk.setToolTip(
            "Most taxa in a large dataset have zero confirmed reads and show "
            "greyed-out here -- checked by default so the list only shows taxa "
            "with something to actually plot. Uncheck to see everything."
        )
        self._hide_zero_reads_chk.toggled.connect(self._on_hide_zero_changed)
        lay.addWidget(self._hide_zero_reads_chk)

        # List — drag-reorder + multi-select enabled
        self._list = QListWidget()
        self._list.setDragDropMode(QAbstractItemView.InternalMove)
        self._list.setDefaultDropAction(Qt.MoveAction)
        self._list.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self._list.setUniformItemSizes(True)
        self._list.setToolTip(
            "Drag rows to reorder. Check/uncheck to include/exclude.\n"
            "Click to select, Ctrl+click for multi-select. Double-click to set colour."
        )
        self._list.itemChanged.connect(self._on_item_changed)
        self._list.model().rowsMoved.connect(lambda *_: self.changed.emit())
        self._list.itemDoubleClicked.connect(self._on_double_click)
        lay.addWidget(self._list, 1)

        # Palette row
        palette_row = QHBoxLayout()
        palette_row.setSpacing(3)
        self._palette_combo = QComboBox()
        self._palette_combo.setFixedHeight(22)
        for name in _TAXA_PALETTES:
            self._palette_combo.addItem(name)
        self._palette_combo.setToolTip(
            "Choose a colour palette for taxa in charts.\n"
            "'Tier (evidence)' colours by evidence tier (default; a yes/no tally of evidence lines, not an authenticity verdict).\n"
            "Other palettes cycle through distinct colours per taxon."
        )
        palette_row.addWidget(self._palette_combo)
        btn_apply_pal = QPushButton("Apply")
        btn_apply_pal.setFixedHeight(20)
        btn_apply_pal.setFixedWidth(40)
        btn_apply_pal.setToolTip("Apply selected palette to all taxa (clears per-taxon overrides)")
        btn_apply_pal.clicked.connect(self._on_apply_palette)
        palette_row.addWidget(btn_apply_pal)
        btn_set_color = QPushButton("Set Color")
        btn_set_color.setFixedHeight(20)
        btn_set_color.setToolTip(
            "Set a custom colour for selected taxa.\n"
            "Select one or more taxa in the list above, then click this button."
        )
        btn_set_color.clicked.connect(self._on_set_color)
        palette_row.addWidget(btn_set_color)
        lay.addLayout(palette_row)

        # Buttons
        btn_row = QHBoxLayout()
        btn_row.setSpacing(3)
        for label, tip, fn in [
            ("All",  "Check all visible taxa", self._select_all),
            ("None", "Uncheck all visible taxa", self._select_none),
            ("↕ Evo", "Reset to evolutionary (tree traversal) order", self._reset_order),
        ]:
            btn = QPushButton(label)
            btn.setFixedHeight(20)
            btn.setToolTip(tip)
            btn.clicked.connect(fn)
            btn_row.addWidget(btn)
        lay.addLayout(btn_row)

    # ── Event handlers ────────────────────────────────────────────────────────

    def _on_mode_changed(self) -> None:
        self._mode = self._mode_combo.currentData()
        self._sync_auto_checks()
        self.changed.emit()

    def _on_apply_palette(self) -> None:
        self.palette_changed.emit(self._palette_combo.currentText())

    def _on_set_color(self) -> None:
        taxids = self._selected_taxids()
        if not taxids:
            return
        from qtpy.QtWidgets import QColorDialog
        c = QColorDialog.getColor(QColor("#3498e0"), self, "Set Taxon Colour")
        if c.isValid():
            self.color_set.emit(taxids, c.name())

    def _on_double_click(self, item) -> None:
        taxid = item.data(Qt.UserRole)
        if taxid:
            from qtpy.QtWidgets import QColorDialog
            c = QColorDialog.getColor(QColor("#3498e0"), self, "Set Taxon Colour")
            if c.isValid():
                self.color_set.emit([taxid], c.name())

    def _selected_taxids(self) -> List[str]:
        return [
            item.data(Qt.UserRole)
            for item in self._list.selectedItems()
            if item.data(Qt.UserRole)
        ]

    def _on_search(self, text: str) -> None:
        self._search_text = text.lower().strip()
        self._apply_filters()

    def _on_kingdom_filter_changed(self) -> None:
        self._kingdom_filter = self._kingdom_combo.currentData()
        _gui_log.info("Analyze: taxa kingdom filter → %s", self._kingdom_filter)
        self._apply_filters()

    def _on_hide_zero_changed(self, checked: bool) -> None:
        _gui_log.info("Analyze: hide-unsupported-taxa filter → %s", checked)
        self._apply_filters()

    def _apply_filters(self) -> None:
        """Single source of truth for which rows are visible: composes the
        search text, kingdom, and hide-zero-reads filters together (each one
        narrows the list further, they're not mutually exclusive modes)."""
        hide_zero = self._hide_zero_reads_chk.isChecked()
        for i in range(self._list.count()):
            item = self._list.item(i)
            if not item:
                continue
            meta = item.data(Qt.UserRole + 1) or {}
            name = (meta.get("name") or "").lower()
            reads = int(meta.get("reads") or 0)
            kingdom = ((meta.get("node") or {}).get("_inferred_kingdom")) or "Unclassified"
            hidden = False
            if self._search_text and self._search_text not in name:
                hidden = True
            if hide_zero and reads <= 0:
                hidden = True
            if self._kingdom_filter != "__all__" and kingdom != self._kingdom_filter:
                hidden = True
            item.setHidden(hidden)

    def _rebuild_kingdom_combo(self, nodes: List[dict]) -> None:
        """Repopulate the kingdom combo's choices from what's actually present
        in this dataset (not a fixed guessed list), preserving the current
        selection if it's still a valid choice."""
        kingdoms = sorted({
            (node.get("_inferred_kingdom") or "Unclassified") for node in nodes
        })
        prev = self._kingdom_filter
        self._kingdom_combo.blockSignals(True)
        self._kingdom_combo.clear()
        self._kingdom_combo.addItem("All", "__all__")
        for k in kingdoms:
            self._kingdom_combo.addItem(k, k)
        idx = self._kingdom_combo.findData(prev)
        self._kingdom_combo.setCurrentIndex(idx if idx >= 0 else 0)
        self._kingdom_filter = self._kingdom_combo.currentData()
        self._kingdom_combo.blockSignals(False)

    def _on_item_changed(self, _item) -> None:
        # Auto-switch to custom checklist mode when user explicitly ticks/unticks a taxon
        if self._mode_combo.currentData() == "auto":
            self._mode_combo.blockSignals(True)
            self._mode_combo.setCurrentIndex(1)   # "Custom checklist"
            self._mode_combo.blockSignals(False)
            self._mode = "custom"
        checked = self._checked_set()
        _gui_log.info(
            "Analyze: taxa selection changed → %d taxon/taxa checked (mode=%s)",
            len(checked), self._mode,
        )
        self.changed.emit()

    def _select_all(self) -> None:
        self._list.blockSignals(True)
        for i in range(self._list.count()):
            item = self._list.item(i)
            if item and not item.isHidden():
                item.setCheckState(Qt.Checked)
        self._list.blockSignals(False)
        self.changed.emit()

    def _select_none(self) -> None:
        self._list.blockSignals(True)
        for i in range(self._list.count()):
            item = self._list.item(i)
            if item and not item.isHidden():
                item.setCheckState(Qt.Unchecked)
        self._list.blockSignals(False)
        self.changed.emit()

    def _reset_order(self) -> None:
        """Restore evolutionary (depth-first tree traversal) order."""
        checked = self._checked_set()
        self._populate_list(self._original_order, checked)
        self.changed.emit()

    # ── Data management ───────────────────────────────────────────────────────

    def populate(self, nodes: List[dict]) -> None:
        # W172: the five virtual "Unclassified & Excluded" rows (No alignments, EM demoted, LCA too broad, Rank-capped,
        # Contaminants) are read fates, not taxa: never listed, never ticked by "All", never plotted.  (The Read Fate
        # tab shows them.)
        nodes = _drop_virtual_nodes(nodes)
        self._original_order = list(nodes)
        self._populate_list(nodes, None)

    def _populate_list(self, nodes: List[dict], checked_tids: Optional[set]) -> None:
        self._rebuild_kingdom_combo(nodes)
        self._list.blockSignals(True)
        self._list.clear()
        for node in nodes:
            taxid = str(node.get("taxid", ""))
            name = node.get("name") or taxid
            tier = _node_tier(node)
            damage = _node_damage(node)
            reads = _node_reads(node)
            posterior = _node_posterior(node)

            color_hex = _TIER_COLORS.get(tier, _TIER_UNGRADED) if tier is not None else _TIER_UNGRADED

            # Format: "Name (rank)  1,234r  d=0.08  p=0.92"  (reads = clade reads over all samples)
            reads_s = f"{reads:,}" if reads else "0"
            label = f"{_node_label(node)[:40]}  {reads_s}r"
            if damage > 0:
                label += f"  d={damage:.2f}"
            if posterior > 0:
                label += f"  p={posterior:.2f}"

            item = QListWidgetItem(label)
            item.setData(Qt.UserRole, taxid)
            item.setData(Qt.UserRole + 1, {
                "name": name, "taxid": taxid, "tier": tier,
                "damage": damage, "reads": reads, "node": node,
            })
            item.setIcon(_color_swatch_icon(QColor(color_hex)))
            item.setFlags(item.flags() | Qt.ItemIsUserCheckable | Qt.ItemIsDragEnabled)
            item.setForeground(QColor(color_hex))

            # Start UNCHECKED by default (checked_tids is None) rather than
            # checking every taxon -- with hundreds/thousands of taxa, "all
            # checked" plus picking a chart type used to try to render
            # everything at once and lag the app massively (2026-07-23). The
            # panel seeds real checks from the tree's current selection via
            # set_auto_taxids()/_sync_auto_checks() right after populate().
            check = Qt.Checked if (checked_tids and taxid in checked_tids) else Qt.Unchecked
            item.setCheckState(check)
            self._list.addItem(item)
        self._list.blockSignals(False)
        self._apply_filters()

    def set_auto_taxids(self, taxids: List[str]) -> None:
        self._auto_taxids = [str(t) for t in taxids]
        if self._mode == "auto":
            self._sync_auto_checks()
            self.changed.emit()

    def _sync_auto_checks(self) -> None:
        """In auto mode, check exactly the tree-selected taxa. An empty tree
        selection means NOTHING is checked (not "check everything") -- with
        hundreds/thousands of taxa in a dataset, silently selecting all of
        them made choosing a chart type lag the app massively rendering
        every taxon at once (2026-07-23). The chart area shows a
        "select taxa" placeholder instead of rendering when nothing is checked."""
        if self._mode != "auto":
            return
        tid_set = set(self._auto_taxids)
        self._list.blockSignals(True)
        for i in range(self._list.count()):
            item = self._list.item(i)
            if item:
                tid = item.data(Qt.UserRole)
                item.setCheckState(Qt.Checked if tid in tid_set else Qt.Unchecked)
        self._list.blockSignals(False)

    def _checked_set(self) -> set:
        s = set()
        for i in range(self._list.count()):
            item = self._list.item(i)
            if item and item.checkState() == Qt.Checked:
                s.add(item.data(Qt.UserRole))
        return s

    def update_taxon_colors(self, taxid_to_color: Dict[str, str]) -> None:
        """Update list item icon colors when palette/overrides change."""
        self._list.blockSignals(True)
        for i in range(self._list.count()):
            item = self._list.item(i)
            if item is None:
                continue
            tid = item.data(Qt.UserRole)
            if tid and tid in taxid_to_color:
                c = QColor(taxid_to_color[tid])
                item.setIcon(_color_swatch_icon(c))
                item.setForeground(c)
        self._list.blockSignals(False)

    # ── Public API ────────────────────────────────────────────────────────────

    def get_active_nodes(self) -> List[dict]:
        """Return nodes for chart rendering, in current list order.

        An empty tree selection in "auto" mode returns [] (nothing to plot),
        not every taxon in the file -- see _sync_auto_checks() for why
        rendering everything by default was a real performance hazard.
        """
        if self._mode == "auto":
            if not self._auto_taxids:
                return []
            tid_set = set(self._auto_taxids)
            return [n for n in self._original_order
                    if str(n.get("taxid", "")) in tid_set]

        # Custom: checked items in current (possibly reordered) list order
        result = []
        for i in range(self._list.count()):
            item = self._list.item(i)
            if item and item.checkState() == Qt.Checked:
                d = item.data(Qt.UserRole + 1) or {}
                node = d.get("node")
                if node is not None:
                    result.append(node)
        return result

    def get_mode(self) -> str:
        return self._mode


# ─── _SampleSelector ──────────────────────────────────────────────────────────

class _SampleSelector(QWidget):
    """Sample checklist with color badges and drag reorder."""

    changed = Signal()

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._original_order: List[str] = []
        self._colors: Dict[str, QColor] = {}
        self._blanks: set = set()
        self._build_ui()

    def _build_ui(self) -> None:
        lay = QVBoxLayout(self)
        lay.setContentsMargins(2, 2, 2, 2)
        lay.setSpacing(3)

        self._list = QListWidget()
        self._list.setDragDropMode(QAbstractItemView.InternalMove)
        self._list.setDefaultDropAction(Qt.MoveAction)
        self._list.setSelectionMode(QAbstractItemView.SingleSelection)
        self._list.setUniformItemSizes(True)
        self._list.setToolTip("Drag rows to reorder samples in charts. Check/uncheck to include/exclude.")
        self._list.itemChanged.connect(self._on_item_changed)
        self._list.model().rowsMoved.connect(lambda *_: self.changed.emit())
        lay.addWidget(self._list, 1)

        btn_row = QHBoxLayout()
        btn_row.setSpacing(3)
        for label, tip, fn in [
            ("All",  "Check all samples", self._select_all),
            ("None", "Uncheck all samples", self._select_none),
            ("↕ Reset", "Restore original sample order", self._reset_order),
        ]:
            btn = QPushButton(label)
            btn.setFixedHeight(20)
            btn.setToolTip(tip)
            btn.clicked.connect(fn)
            btn_row.addWidget(btn)
        lay.addLayout(btn_row)

    def _on_item_changed(self, _item) -> None:
        checked = [
            self._list.item(i).text()
            for i in range(self._list.count())
            if self._list.item(i) and self._list.item(i).checkState() == Qt.Checked
        ]
        _gui_log.info(
            "Analyze: sample selection changed → %d sample(s) checked", len(checked),
        )
        self.changed.emit()

    def _select_all(self) -> None:
        self._list.blockSignals(True)
        for i in range(self._list.count()):
            item = self._list.item(i)
            if item:
                item.setCheckState(Qt.Checked)
        self._list.blockSignals(False)
        self.changed.emit()

    def _select_none(self) -> None:
        self._list.blockSignals(True)
        for i in range(self._list.count()):
            item = self._list.item(i)
            if item:
                item.setCheckState(Qt.Unchecked)
        self._list.blockSignals(False)
        self.changed.emit()

    def _reset_order(self) -> None:
        checked = self._checked_set()
        self._populate_list(self._original_order, checked)
        self.changed.emit()

    def populate(
        self,
        samples: List[str],
        colors: Dict[str, QColor],
        active_samples: Optional[List[str]] = None,
        blanks: Optional[set] = None,
        exact: bool = False,
    ) -> None:
        """*blanks*: the negative-control / blank samples. They carry a "[blank]" badge and start UNTICKED (so a
        blank-heavy contaminant cannot lead a composition chart); tick them to include them. If every sample is a
        blank they all start ticked (nothing else to plot).  *exact*: *active_samples* is the user's own tick set
        (kept as given, a ticked blank stays ticked)."""
        first_time = not self._original_order
        self._original_order = list(samples)
        self._colors = dict(colors)
        self._blanks = {str(b) for b in (blanks or ())} & set(samples)
        if active_samples is not None:
            keep = set(active_samples)
            if not exact and keep - self._blanks:
                keep -= self._blanks
        elif not first_time:
            keep = self._checked_set()
        else:
            keep = None
        self._populate_list(samples, keep)

    def _populate_list(self, samples: List[str], checked_set: Optional[set]) -> None:
        self._list.blockSignals(True)
        self._list.clear()
        blanks = getattr(self, "_blanks", set())
        all_blank = bool(samples) and all(s in blanks for s in samples)
        for sid in samples:
            c = self._colors.get(sid, QColor("#3498e0"))
            item = QListWidgetItem(f"{sid}  [blank]" if sid in blanks else sid)
            item.setData(Qt.UserRole, sid)
            if sid in blanks:
                item.setToolTip("Negative control / blank sample: unticked by default so its reads are not counted "
                                "as sample content. Tick it to include it.")
            item.setIcon(_color_swatch_icon(c))
            item.setFlags(item.flags() | Qt.ItemIsUserCheckable | Qt.ItemIsDragEnabled)
            if checked_set is None:
                on = (sid not in blanks) or all_blank
            else:
                on = sid in checked_set
            check = Qt.Checked if on else Qt.Unchecked
            item.setCheckState(check)
            self._list.addItem(item)
        self._list.blockSignals(False)

    def _checked_set(self) -> set:
        s = set()
        for i in range(self._list.count()):
            item = self._list.item(i)
            if item and item.checkState() == Qt.Checked:
                s.add(item.data(Qt.UserRole))
        return s

    def get_active_samples(self) -> List[str]:
        result = []
        for i in range(self._list.count()):
            item = self._list.item(i)
            if item and item.checkState() == Qt.Checked:
                result.append(item.data(Qt.UserRole))
        return result


# ─── AnalysisPanel ─────────────────────────────────────────────────────────────

class AnalysisPanel(QWidget):
    """Comprehensive analysis & visualization panel.

    Call ``set_data()`` after loading a DB and ``set_selection()`` when tree
    node selection changes.
    """

    # Forwarded from whichever child tab (Assembly Candidates, Read Fate,
    # Simulation) is currently running a background load, so MainWindow can
    # drive the shared status-bar loading indicator without needing to know
    # about this panel's internal tab structure.
    load_started = Signal()
    load_finished = Signal()

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._tree_data: Optional[dict] = None
        self._all_samples: List[str] = []
        self._sample_colors: Dict[str, QColor] = {}
        self._all_nodes: List[dict] = []
        self._current_chart: str = _CHART_NAMES[0]
        self._canvas = None
        self._scroll_area = None
        self._fig = None
        # Per-taxon color overrides (taxid str → hex color str); empty = use palette/tier
        self._taxa_colors: Dict[str, str] = {}
        self._active_palette: str = "Tier (evidence)"
        # Global options (apply to all charts)
        self._global_show_labels = True
        self._global_show_legend = True
        self._global_scale = "Linear"      # "Linear", "Log", "Sqrt"
        self._global_font_size = 9
        self._global_show_support = True   # tier symbols on/off
        self._global_fig_w: float = 8.0
        self._global_fig_h: float = 5.0
        self._pub_mode: bool = False   # True while rendering a throw-away export figure
        self._export_theme_active: Optional[str] = None   # 'light'/'dark' while a throw-away export renders
        # Tier-symbol overlay on the charts (default OFF; settings keys analysis/tier_overlay/*)
        self._overlay_settings = None          # QSettings-like; None = QSettings("TackleBox", "Fillet") on first use
        self._overlay_opts = self._load_overlay_options()
        # W172: how reads are counted. _reads_pref is the user's choice (global bar); _reads_mode is the EFFECTIVE mode
        # of the chart being drawn/exported (a partition chart falls back to direct when the selection holds an ancestor
        # together with a descendant). _chart_notes: one-line notes drawn under the figure.
        self._reads_pref: str = READS_CLADE
        self._reads_mode: str = READS_CLADE
        self._chart_notes: List[str] = []
        self._blank_samples: set = set()
        self._evidence_state_provider = None   # AN3: set by the main window; only used to record the filter in exports
        self._build_ui()

    # ── Public API ────────────────────────────────────────────────────────────

    def set_data(
        self,
        tree_data: Optional[dict],
        samples: List[str],
        sample_colors: Dict[str, QColor],
        active_samples: Optional[List[str]] = None,
        keep_ticks: bool = False,
    ) -> None:
        """*keep_ticks*: a refresh of the same file (e.g. after a user-T6 mark): keep the samples the user has
        ticked in this panel (a ticked blank stays ticked) instead of re-deriving them from the toolbar."""
        exact = False
        if keep_ticks and self._sample_sel._list.count() and set(samples) == set(self._all_samples):
            active_samples = [s for s in samples if s in self._sample_sel._checked_set()]
            exact = True
        self._tree_data = tree_data
        self._all_samples = list(samples)
        self._sample_colors = dict(sample_colors)
        self._all_nodes = []
        if tree_data:
            # W172: ALL ranks (leaves AND internal genus / family / ... nodes): reads LCA-assigned at a higher rank are
            # real classified reads (40% of NZsub's), and a tree selection of an internal node must plot something.
            _walk_tree(tree_data, self._all_nodes, include_internal=True)
        self._blank_samples = self._find_blank_samples(self._all_nodes, self._all_samples)
        self._taxa_sel.populate(self._all_nodes)
        self._sample_sel.populate(self._all_samples, self._sample_colors, active_samples=active_samples,
                                  blanks=self._blank_samples, exact=exact)
        self._rebuild_pie_sample_combo()
        # Re-apply active palette after populate (populate always uses tier colors).
        if self._active_palette != "Tier (evidence)" or self._taxa_colors:
            color_map = self._rebuild_taxon_color_map()
            if self._active_palette != "Tier (evidence)":
                self._taxa_colors.clear()
                self._taxa_colors.update(color_map)
            self._taxa_sel.update_taxon_colors(color_map)
        self._refresh_chart()
        # Forward to Community Analysis tab
        if getattr(self, "_community_panel", None) is not None:
            self._community_panel.set_data(tree_data, samples, sample_colors, active_samples)
        # Forward samples to db-aware panels (db_path forwarded separately via set_db_path)
        if getattr(self, "_assembly_panel", None) is not None:
            self._assembly_panel.set_data(tree_data, samples, sample_colors, active_samples)
        if getattr(self, "_read_fate_panel", None) is not None:
            self._read_fate_panel.set_data(tree_data, samples, sample_colors, active_samples)
        if getattr(self, "_plausibility_audit_panel", None) is not None:
            self._plausibility_audit_panel.set_data(tree_data, samples, sample_colors, active_samples)
        if getattr(self, "_simulation_panel", None) is not None:
            self._simulation_panel.set_data(tree_data, samples, sample_colors, active_samples)

    @staticmethod
    def _find_blank_samples(nodes: List[dict], samples: List[str]) -> set:
        """Samples flagged as negative controls / blanks (is_negative_control on any taxon's per-sample metrics).
        One implementation, shared with Community mode (community_engine.find_blank_samples)."""
        from .community_engine import find_blank_samples
        return find_blank_samples(nodes, samples)

    def set_evidence_filter(self, max_tier: int = 6, min_reads: int = 0, basis: str = "direct") -> None:
        """The main window's evidence-tier / read-count filter changed. Only Community mode follows it (Analysis mode
        ignores the toolbar filter and says so in its banner)."""
        if getattr(self, "_community_panel", None) is not None:
            self._community_panel.set_evidence_filter(max_tier, min_reads, basis)

    def refresh_user_marks(self) -> None:
        """User T6 marks changed (already applied to the shared in-memory tree): let Community mode rebuild."""
        if getattr(self, "_community_panel", None) is not None:
            self._community_panel.refresh_user_marks()

    def set_db_path(self, db_path: str) -> None:
        """Forward db_path to panels that query the SQLite database directly."""
        self._export_db_path = db_path   # W34: recorded in the reproducible-code README (provenance)
        if getattr(self, "_assembly_panel", None) is not None:
            self._assembly_panel.set_db_path(db_path)
        if getattr(self, "_read_fate_panel", None) is not None:
            self._read_fate_panel.set_db_path(db_path)
        if getattr(self, "_plausibility_audit_panel", None) is not None:
            self._plausibility_audit_panel.set_db_path(db_path)
        if getattr(self, "_community_panel", None) is not None:
            self._community_panel.set_db_path(db_path)
        if getattr(self, "_simulation_panel", None) is not None:
            self._simulation_panel.set_db_path(db_path)

    def set_selection(self, taxids: List[str]) -> None:
        self._taxa_sel.set_auto_taxids(taxids)

    def select_chart(self, name: str) -> None:
        """Select a chart by name and render it."""
        for i in range(self._chart_list.count()):
            item = self._chart_list.item(i)
            if item and item.data(Qt.UserRole) == name:
                self._chart_list.setCurrentItem(item)
                return

    # ── Export theme (W28): every export defaults to a white page ─────────────

    def export_theme(self) -> str:
        """The export theme ('light' default | 'dark'), persisted in QSettings 'export/theme'."""
        from ..export_theme import get_export_theme
        return get_export_theme()

    def _renderer_for(self, name: str):
        return {
            "Heatmap":            self._render_heatmap,
            "Stacked Bar":        self._render_stacked_bar,
            "Bubble Plot":        self._render_bubble,
            "Bar Chart":          self._render_bar,
            "Pie Chart":          self._render_pie,
            "Rank Abundance":     self._render_rank_abundance,
            "PCoA":               self._render_pcoa,
            "PCA":                self._render_pca,
            "Alpha Diversity":    self._render_alpha,
            "Rarefaction Curves": self._render_rarefaction,
            "Sample Correlation": self._render_sample_corr,
            "Scatter Plot":       self._render_scatter,
            "Box / Violin":       self._render_box_violin,
            "Damage vs Reads":    self._render_dmg_reads,
            "Damage vs Breadth":  self._render_dmg_breadth,
            "Tier Summary":       self._render_tier_summary,
            "Sample Damage":      self._render_sample_damage,
        }.get(name)

    def _render_export_figure(self, theme: Optional[str] = None, *, w: Optional[float] = None,
                              h: Optional[float] = None, font_size: Optional[int] = None,
                              extra_rc: Optional[dict] = None, axes_bg: Optional[str] = None):
        """Render the CURRENT chart into a throw-away Figure on the export theme (white by default) and
        return it.  The on-screen figure, canvas and rcParams are untouched."""
        import matplotlib
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from ..export_theme import rc_for, apply_export_theme, normalise_theme, get_export_theme
        from ..figure_export import apply_vector_defaults, VECTOR_RC
        apply_vector_defaults()  # Type 42 / <text> fonts, vector colorbars: Illustrator-editable
        theme = normalise_theme(theme) if theme else get_export_theme()
        rc = dict(rc_for(theme))
        rc.update(VECTOR_RC)
        if font_size:
            rc.update({"font.size": font_size, "axes.titlesize": font_size + 1, "axes.labelsize": font_size,
                       "xtick.labelsize": font_size - 1, "ytick.labelsize": font_size - 1,
                       "legend.fontsize": font_size - 1})
        rc.update(extra_rc or {})
        w = w or self._global_fig_w
        h = h or self._global_fig_h
        saved = (self._fig, self._canvas, self._pub_mode, self._global_font_size, self._export_theme_active)
        try:
            with matplotlib.rc_context(rc):
                fig = Figure(figsize=(w, h), facecolor=rc["figure.facecolor"])
                canvas = FigureCanvasAgg(fig)
                self._fig, self._canvas = fig, canvas
                self._pub_mode = True
                self._export_theme_active = theme
                if font_size:
                    self._global_font_size = font_size
                nodes, samples, sample_colors = self._get_active()
                renderer = self._renderer_for(self._current_chart)
                if not nodes or not samples:
                    # W172: never write a blank image and call it a success
                    raise NothingToPlotError(self._nothing_reason(nodes, samples))
                self._prepare_render(self._current_chart, nodes, samples)
                if renderer:
                    try:
                        renderer(nodes, samples, sample_colors)
                    except Exception as exc:
                        ax = fig.add_subplot(111)
                        ax.text(0.5, 0.5, f"Render error:\n{exc}", ha="center", va="center",
                                transform=ax.transAxes, color="#880000", fontsize=9)
                        ax.set_axis_off()
                if not fig.get_axes():
                    raise NothingToPlotError(
                        f"nothing to plot for '{self._current_chart}' with the current selection "
                        "(e.g. no reads in the ticked samples)")
                if axes_bg:
                    for ax in fig.get_axes():
                        ax.set_facecolor(axes_bg)
                self._draw_notes(fig)
                canvas.draw()
                apply_export_theme(fig, theme)
                if axes_bg:
                    for ax in fig.get_axes():
                        ax.set_facecolor(axes_bg)
        finally:
            (self._fig, self._canvas, self._pub_mode, self._global_font_size,
             self._export_theme_active) = saved
        return fig

    def _save_export(self, path, theme: Optional[str] = None, *, dpi: int = 150, **render_kw) -> None:
        """Render the current chart on the export theme and write it (PNG/SVG/PDF/EPS by extension)."""
        from ..export_theme import THEMES, normalise_theme, get_export_theme
        theme = normalise_theme(theme) if theme else get_export_theme()
        fig = self._render_export_figure(theme, **render_kw)
        fmt = str(path).lower().rsplit(".", 1)[-1] if "." in str(path) else "png"
        fig.savefig(path, format=fmt, dpi=dpi, bbox_inches="tight",
                    facecolor=THEMES[theme]["fig_bg"], edgecolor="none")

    def export_all_charts(self, folder: str, theme: Optional[str] = None) -> List[Tuple[str, str]]:
        """Render and save all charts as PNG files to *folder* (export theme: white by default).

        W44: failures are no longer swallowed: each is logged and collected; the list of
        (chart name, error text) is returned so the caller can show ONE summary message."""
        import os
        current = self._current_chart
        failures: List[Tuple[str, str]] = []
        nothing: List[Tuple[str, str]] = []
        try:
            for name in _CHART_NAMES:
                self._current_chart = name
                fname = name.lower().replace(" ", "_").replace("/", "_") + ".png"
                try:
                    self._save_export(os.path.join(folder, fname), theme, dpi=150)
                except NothingToPlotError as exc:
                    # W172: nothing drawn -> nothing written (no blank PNG) and it is reported, not counted as success
                    _gui_log.info("export_all_charts: %r skipped: %s", name, exc)
                    nothing.append((name, str(exc)))
                except Exception as exc:
                    _gui_log.warning("export_all_charts: %r failed: %s", name, exc, exc_info=True)
                    failures.append((name, f"{type(exc).__name__}: {exc}"))
        finally:
            self._current_chart = current
        if nothing and len(nothing) == len(_CHART_NAMES) and len({r for _, r in nothing}) == 1:
            failures.append(("All charts", f"nothing to plot, no file written: {nothing[0][1]}"))
        else:
            failures.extend((n, f"nothing to plot, no file written: {r}") for n, r in nothing)
        return failures

    def _tell_nothing_to_plot(self, exc) -> None:
        """Tell the user an export was skipped because there is nothing to draw (W172: no blank files)."""
        _gui_log.info("Analyze: export skipped: %s", exc)
        from qtpy.QtWidgets import QMessageBox
        QMessageBox.information(self, "Nothing to plot", f"Nothing was exported: {exc}.")

    def copy_to_clipboard(self, theme: Optional[str] = None) -> None:
        """Copy the current chart to the system clipboard as a PNG image (export theme: white by default)."""
        if self._fig is None:
            return
        import io
        buf = io.BytesIO()
        from ..export_theme import THEMES, normalise_theme, get_export_theme
        th = normalise_theme(theme) if theme else get_export_theme()
        try:
            fig = self._render_export_figure(th)
        except NothingToPlotError as exc:
            self._tell_nothing_to_plot(exc)
            return
        fig.savefig(buf, format="png", dpi=150, bbox_inches="tight",
                    facecolor=THEMES[th]["fig_bg"], edgecolor="none")
        buf.seek(0)
        from qtpy.QtGui import QImage
        from qtpy.QtWidgets import QApplication
        img = QImage.fromData(buf.read())
        QApplication.clipboard().setImage(img)

    # ── UI construction ───────────────────────────────────────────────────────

    def _build_ui(self) -> None:
        # Root: tab widget — Exploratory (original charts) + Community Analysis
        outer_lay = QVBoxLayout(self)
        outer_lay.setContentsMargins(0, 0, 0, 0)
        outer_lay.setSpacing(0)
        self._main_tabs = QTabWidget()
        outer_lay.addWidget(self._main_tabs)

        # ── Exploratory tab ───────────────────────────────────────────────────
        _explore_w = QWidget()
        root = QHBoxLayout(_explore_w)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(0)

        outer_splitter = QSplitter(Qt.Horizontal)
        root.addWidget(outer_splitter)

        # ── Left panel ────────────────────────────────────────────────────────
        left = QWidget()
        left.setMinimumWidth(220)
        left.setMaximumWidth(300)
        left_lay = QVBoxLayout(left)
        left_lay.setContentsMargins(4, 4, 4, 4)
        left_lay.setSpacing(4)

        inner_splitter = QSplitter(Qt.Vertical)

        # Top: chart type list
        chart_w = QWidget()
        cw_lay = QVBoxLayout(chart_w)
        cw_lay.setContentsMargins(0, 0, 0, 0)
        cw_lay.setSpacing(2)
        cw_lay.addWidget(_lbl("Chart type"))

        self._chart_list = QListWidget()
        self._chart_list.setFocusPolicy(Qt.StrongFocus)
        current_cat = None
        for name, cat, desc in _CHARTS:
            if cat != current_cat:
                current_cat = cat
                hdr = QListWidgetItem(f"── {cat} ──")
                hdr.setFlags(Qt.NoItemFlags)
                hdr.setForeground(QColor("#7890a0"))
                f = hdr.font(); f.setPointSize(8); hdr.setFont(f)
                self._chart_list.addItem(hdr)
            item = QListWidgetItem(f"  {name}")
            item.setData(Qt.UserRole, name)
            item.setToolTip(desc)
            self._chart_list.addItem(item)
        self._chart_list.currentItemChanged.connect(self._on_chart_selected)
        cw_lay.addWidget(self._chart_list, 1)

        # Bottom: Taxa / Samples selector tabs
        self._sel_tabs = QTabWidget()
        self._sel_tabs.setTabPosition(QTabWidget.South)

        self._taxa_sel = _TaxaSelector()
        self._taxa_sel.changed.connect(self._refresh_chart)
        self._taxa_sel.palette_changed.connect(self.apply_palette)
        self._taxa_sel.color_set.connect(self._on_taxa_color_set)
        self._sel_tabs.addTab(self._taxa_sel, "Taxa")

        self._sample_sel = _SampleSelector()
        self._sample_sel.changed.connect(self._refresh_chart)
        self._sel_tabs.addTab(self._sample_sel, "Samples")

        inner_splitter.addWidget(chart_w)
        inner_splitter.addWidget(self._sel_tabs)
        inner_splitter.setSizes([220, 260])

        left_lay.addWidget(inner_splitter, 1)

        # ── Right panel ───────────────────────────────────────────────────────
        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.setSpacing(0)

        # Global options bar — always visible above per-chart options
        # a wrapping row: at a narrow panel width the controls move to a second line instead of being squeezed
        # below their text width ("Labe", "Lege", "Redra")
        from .launch_wizard.widgets.flow_layout import FlowLayout
        global_bar = QWidget()
        gl = FlowLayout(global_bar, h_spacing=6, v_spacing=2)
        gl.setContentsMargins(6, 2, 6, 2)

        self._gl_labels = QCheckBox("Labels")
        self._gl_labels.setChecked(True)
        self._gl_labels.setToolTip("Show/hide data labels on all charts")
        self._gl_labels.stateChanged.connect(self._on_global_changed)
        gl.addWidget(self._gl_labels)

        gl.addWidget(_vsep())

        self._gl_legend = QCheckBox("Legend")
        self._gl_legend.setChecked(True)
        self._gl_legend.setToolTip("Show/hide legend on all charts")
        self._gl_legend.stateChanged.connect(self._on_global_changed)
        gl.addWidget(self._gl_legend)

        gl.addWidget(_vsep())

        self._gl_support = QCheckBox("Tier symbols")
        self._gl_support.setChecked(True)
        self._gl_support.setToolTip("Show/hide tier (support) symbols on charts")
        self._gl_support.stateChanged.connect(self._on_global_changed)
        gl.addWidget(self._gl_support)

        gl.addWidget(_vsep())

        # each "label + control" is one flow item, so a wrap never strands a label away from its control
        def _grp(*ws):
            host = QWidget()
            h = QHBoxLayout(host)
            h.setContentsMargins(0, 0, 0, 0)
            h.setSpacing(4)
            for w_ in ws:
                h.addWidget(w_)
            return host

        _scale_lbl = _lbl("Scale:")
        self._gl_scale = QComboBox()
        self._gl_scale.addItems(["Linear", "Log", "Sqrt"])
        self._gl_scale.setFixedHeight(24)
        self._gl_scale.setFixedWidth(86)
        self._gl_scale.setToolTip("Y-axis (or data) scaling applied to all charts")
        self._gl_scale.currentTextChanged.connect(self._on_global_changed)
        gl.addWidget(_grp(_scale_lbl, self._gl_scale))

        gl.addWidget(_vsep())

        _reads_lbl = _lbl("Reads:")
        self._gl_reads = QComboBox()
        self._gl_reads.addItem("Clade", READS_CLADE)
        self._gl_reads.addItem("Direct", READS_DIRECT)
        self._gl_reads.setFixedHeight(24)
        self._gl_reads.setFixedWidth(86)
        from .explainer_widgets import set_short_tip
        set_short_tip(self._gl_reads, "reads_mode")
        self._gl_reads.currentIndexChanged.connect(self._on_global_changed)
        gl.addWidget(_grp(_reads_lbl, self._gl_reads))

        gl.addWidget(_vsep())

        _font_lbl = _lbl("Font:")
        btn_font_m = QPushButton("−")
        btn_font_m.setFixedSize(22, 22)
        btn_font_m.setToolTip("Decrease font size")
        btn_font_m.clicked.connect(lambda: self._change_font_size(-1))

        self._gl_font_lbl = QLabel("9")
        self._gl_font_lbl.setAlignment(Qt.AlignCenter)
        self._gl_font_lbl.setFixedWidth(24)

        btn_font_p = QPushButton("+")
        btn_font_p.setFixedSize(22, 22)
        btn_font_p.setToolTip("Increase font size")
        btn_font_p.clicked.connect(lambda: self._change_font_size(1))
        gl.addWidget(_grp(_font_lbl, btn_font_m, self._gl_font_lbl, btn_font_p))

        gl.addWidget(_vsep())

        _w_lbl = _lbl("W:")
        self._gl_fig_w_spin = QDoubleSpinBox()
        self._gl_fig_w_spin.setRange(2.0, 40.0)
        self._gl_fig_w_spin.setSingleStep(0.5)
        self._gl_fig_w_spin.setDecimals(1)
        self._gl_fig_w_spin.setValue(self._global_fig_w)
        self._gl_fig_w_spin.setSuffix(" in")
        self._gl_fig_w_spin.setFixedWidth(84)
        self._gl_fig_w_spin.setFixedHeight(24)
        self._gl_fig_w_spin.setToolTip(
            "Chart width in inches. Changes on-screen size and is used for PNG/SVG/PDF export."
        )
        self._gl_fig_w_spin.valueChanged.connect(self._apply_fig_size)
        gl.addWidget(_grp(_w_lbl, self._gl_fig_w_spin))

        _h_lbl = _lbl("H:")
        self._gl_fig_h_spin = QDoubleSpinBox()
        self._gl_fig_h_spin.setRange(2.0, 40.0)
        self._gl_fig_h_spin.setSingleStep(0.5)
        self._gl_fig_h_spin.setDecimals(1)
        self._gl_fig_h_spin.setValue(self._global_fig_h)
        self._gl_fig_h_spin.setSuffix(" in")
        self._gl_fig_h_spin.setFixedWidth(84)
        self._gl_fig_h_spin.setFixedHeight(24)
        self._gl_fig_h_spin.setToolTip(
            "Chart height in inches. Changes on-screen size and is used for PNG/SVG/PDF export."
        )
        self._gl_fig_h_spin.valueChanged.connect(self._apply_fig_size)
        btn_reset_sz = QPushButton("↺")
        btn_reset_sz.setFixedSize(22, 22)
        btn_reset_sz.setToolTip("Reset chart to auto-fill the panel width")
        btn_reset_sz.clicked.connect(self._reset_fig_size)
        gl.addWidget(_grp(_h_lbl, self._gl_fig_h_spin, btn_reset_sz))

        gl.addWidget(_vsep())

        btn_redraw = QPushButton("↺ Redraw")
        btn_redraw.setFixedHeight(26)
        btn_redraw.setToolTip("Redraw the current chart with the current settings")
        btn_redraw.clicked.connect(self._refresh_chart)
        gl.addWidget(btn_redraw)

        gl.addWidget(_vsep())

        btn_chart_colours = QPushButton("Chart Colours...")
        btn_chart_colours.setFixedHeight(26)
        btn_chart_colours.setToolTip(
            "Open the chart colour editor.\n"
            "Customise background, axes, grid, text, and figure colours.\n"
            "Full colour picker with wheel, HSV/RGB sliders, hex input and alpha."
        )
        btn_chart_colours.clicked.connect(self._show_chart_colours)
        gl.addWidget(btn_chart_colours)

        gl.addWidget(_vsep())

        btn_pub = QPushButton("Pub Export…")
        btn_pub.setFixedHeight(26)
        btn_pub.setToolTip(
            "Export chart in publication-quality light theme.\n"
            "Renders a clean white-background version suitable for journal submission.\n"
            "Supports SVG, PDF, EPS (vector — Illustrator-ready) and high-DPI PNG."
        )
        btn_pub.clicked.connect(self._show_pub_export_dialog)
        gl.addWidget(btn_pub)

        gl.addStretch()
        rl.addWidget(global_bar)

        # Tier-symbol overlay bar (default OFF; options persisted under analysis/tier_overlay/*)
        rl.addWidget(self._build_overlay_bar())

        # Options bar (rebuilt per-chart)
        self._opts_bar = QWidget()
        self._opts_layout = FlowLayout(self._opts_bar, h_spacing=8, v_spacing=2)   # wraps instead of overlapping
        self._opts_layout.setContentsMargins(6, 4, 6, 4)
        self._opts_bar.setMinimumHeight(38)
        rl.addWidget(self._opts_bar)

        # Canvas container
        self._canvas_container = QWidget()
        self._canvas_container.setStyleSheet("background: #0d1220;")
        self._canvas_layout = QVBoxLayout(self._canvas_container)
        self._canvas_layout.setContentsMargins(0, 0, 0, 0)
        self._canvas_layout.setSpacing(0)
        rl.addWidget(self._canvas_container, 1)

        # Export bar
        export_bar = QWidget()
        export_bar.setFixedHeight(34)
        eb = QHBoxLayout(export_bar)
        eb.setContentsMargins(6, 2, 6, 2)
        eb.setSpacing(6)
        eb.addStretch()
        from ..export_theme import make_export_theme_combo
        self._export_theme_combo = make_export_theme_combo()
        eb.addWidget(self._export_theme_combo)
        for label, fmt, tip in [
            ("PNG", "png", "Export chart as PNG image"),
            ("SVG", "svg", "Export chart as SVG vector image"),
            ("CSV", "csv", "Export chart data as CSV spreadsheet"),
            ("Clip", "clip", "Copy chart to clipboard"),
        ]:
            btn = QPushButton(label)
            btn.setFixedHeight(26)
            btn.setFixedWidth(46)
            btn.setToolTip(tip)
            btn.clicked.connect(lambda checked, f=fmt: self._export(f))
            eb.addWidget(btn)
        btn_code = QPushButton("Code")
        btn_code.setFixedHeight(26)
        btn_code.setFixedWidth(46)
        btn_code.setToolTip(
            "Export reproducible R (ggplot2) code + data CSV as a ZIP archive.\n"
            "Includes a plot.R script, data.csv with the chart data and a README.txt.\n"
            "Suitable for journal supplementary materials."
        )
        btn_code.clicked.connect(self._export_reproducible)
        eb.addWidget(btn_code)
        rl.addWidget(export_bar)

        outer_splitter.addWidget(left)
        outer_splitter.addWidget(right)
        outer_splitter.setStretchFactor(0, 0)
        outer_splitter.setStretchFactor(1, 1)
        outer_splitter.setSizes([240, 800])
        self._main_tabs.addTab(_explore_w, "Exploratory")

        # ── Community Analysis tab ────────────────────────────────────────────
        self._community_panel = None
        if not community_analysis_enabled():
            pass   # detached for v1: no tab, no eager per-load computation
        else:
          try:
            from .community_panel import CommunityAnalysisPanel
            self._community_panel = CommunityAnalysisPanel()
            self._main_tabs.addTab(self._community_panel, "Community Analysis")
          except Exception as _ce:
            from qtpy.QtWidgets import QLabel as _QL
            _ph = _QL(f"Community Analysis unavailable:\n{_ce}")
            _ph.setAlignment(Qt.AlignCenter)
            self._community_panel = None
            self._main_tabs.addTab(_ph, "Community Analysis")

        # ── Assembly Candidates tab ───────────────────────────────────────────
        try:
            from .assembly_panel import AssemblyPanel
            self._assembly_panel = AssemblyPanel()
            self._assembly_panel.load_started.connect(self.load_started)
            self._assembly_panel.load_finished.connect(self.load_finished)
            self._main_tabs.addTab(self._assembly_panel, "Assembly Candidates")
        except Exception as _ae:
            from qtpy.QtWidgets import QLabel as _QL
            _ph = _QL(f"Assembly Candidates unavailable:\n{_ae}")
            _ph.setAlignment(Qt.AlignCenter)
            self._assembly_panel = None
            self._main_tabs.addTab(_ph, "Assembly Candidates")

        # ── Read Fate tab ─────────────────────────────────────────────────────
        try:
            from .read_fate_panel import ReadFatePanel
            self._read_fate_panel = ReadFatePanel()
            self._read_fate_panel.load_started.connect(self.load_started)
            self._read_fate_panel.load_finished.connect(self.load_finished)
            self._main_tabs.addTab(self._read_fate_panel, "Read Fate")
        except Exception as _re:
            from qtpy.QtWidgets import QLabel as _QL
            _ph = _QL(f"Read Fate unavailable:\n{_re}")
            _ph.setAlignment(Qt.AlignCenter)
            self._read_fate_panel = None
            self._main_tabs.addTab(_ph, "Read Fate")

        # ── Plausibility Audit tab ────────────────────────────────────────────
        try:
            from .plausibility_audit_panel import PlausibilityAuditPanel
            self._plausibility_audit_panel = PlausibilityAuditPanel()
            self._plausibility_audit_panel.load_started.connect(self.load_started)
            self._plausibility_audit_panel.load_finished.connect(self.load_finished)
            self._main_tabs.addTab(self._plausibility_audit_panel, "Plausibility Audit")
        except Exception as _pe:
            from qtpy.QtWidgets import QLabel as _QL
            _ph = _QL(f"Plausibility Audit unavailable:\n{_pe}")
            _ph.setAlignment(Qt.AlignCenter)
            self._plausibility_audit_panel = None
            self._main_tabs.addTab(_ph, "Plausibility Audit")

        # ── Simulation tab ────────────────────────────────────────────────────
        try:
            from .simulation_panel import SimulationBreakdownPanel
            self._simulation_panel = SimulationBreakdownPanel()
            self._simulation_panel.load_started.connect(self.load_started)
            self._simulation_panel.load_finished.connect(self.load_finished)
            self._main_tabs.addTab(self._simulation_panel, "Simulation")
        except Exception as _se:
            from qtpy.QtWidgets import QLabel as _QL
            _ph = _QL(f"Simulation unavailable:\n{_se}")
            _ph.setAlignment(Qt.AlignCenter)
            self._simulation_panel = None
            self._main_tabs.addTab(_ph, "Simulation")

        # Select first chart
        for i in range(self._chart_list.count()):
            item = self._chart_list.item(i)
            if item and item.data(Qt.UserRole):
                self._chart_list.setCurrentItem(item)
                break

    def _init_canvas(self) -> None:
        if self._canvas is not None:
            return
        style = self._screen_style()   # kept per-panel: NEVER written to the global rcParams (no leak)
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import (
            FigureCanvasQTAgg as FigureCanvas,
            NavigationToolbar2QT as NavToolbar,
        )
        fig_bg = style.get("figure.facecolor", "#0d1220")
        self._canvas_container.setStyleSheet(f"background: {fig_bg};")   # follows the app theme
        # figsize here is just an initial hint — the canvas fills the widget via
        # Qt's resizeEvent, so this only matters for the very first paint.
        self._fig = Figure(figsize=(self._global_fig_w, self._global_fig_h))
        self._fig.set_facecolor(fig_bg)
        self._canvas = FigureCanvas(self._fig)
        # autoFillBackground + palette: Qt fills the widget background before
        # matplotlib paints, ensuring no stale pixels show outside the figure area.
        from qtpy.QtGui import QPalette as _QPalette
        pal = self._canvas.palette()
        pal.setColor(_QPalette.Window, QColor(fig_bg))
        self._canvas.setPalette(pal)
        self._canvas.setAutoFillBackground(True)
        # Also set stylesheet as belt-and-suspenders for environments that ignore palette
        self._canvas.setStyleSheet(f"background: {fig_bg};")
        self._canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        self._nav = NavToolbar(self._canvas, self._canvas_container)
        self._nav.setIconSize(QSize(16, 16))
        # Wrap in scroll area so W/H spinners can resize canvas without artifacts
        from qtpy.QtWidgets import QScrollArea as _QSA
        self._scroll_area = _QSA()
        self._scroll_area.setWidgetResizable(True)   # auto-fill viewport by default
        self._scroll_area.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self._scroll_area.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self._scroll_area.setStyleSheet(_scroll_ss(fig_bg))
        self._scroll_area.setAlignment(Qt.AlignHCenter | Qt.AlignTop)   # a fixed-size chart sits centred, not in the corner
        self._scroll_area.setWidget(self._canvas)
        self._canvas_layout.addWidget(self._nav)
        self._canvas_layout.addWidget(self._scroll_area, 1)

    def _screen_style(self) -> dict:
        """On-screen chart rcParams: _DARK_STYLE as the base, recoloured from the live app theme (C_* palette,
        so Light themes get a light chart), then the user's Colours-dialog overrides.  Applied with
        ``matplotlib.rc_context`` around chart creation only -- never to the global rcParams."""
        style = dict(_DARK_STYLE)
        try:
            from .main_window import C_BG, C_PANEL, C_BORDER, C_TEXT
            style.update({
                "figure.facecolor": C_BG.name(), "axes.facecolor": C_PANEL.name(),
                "axes.edgecolor": C_BORDER.name(), "grid.color": C_BORDER.name(),
                "axes.labelcolor": C_TEXT.name(), "axes.titlecolor": C_TEXT.name(),
                "xtick.color": C_TEXT.name(), "ytick.color": C_TEXT.name(), "text.color": C_TEXT.name(),
            })
        except Exception:
            pass
        try:
            # only the colours the user EXPLICITLY saved in the Colours dialog override the theme-derived
            # style (get_chart_rcparams() fills every key with the dark default, which would defeat the theme)
            from fillet.gui.colours_dialog import _load_saved
            saved = _load_saved() or {}
            for key, rc_keys in (
                ("chart_bg", ("figure.facecolor",)), ("chart_axes_bg", ("axes.facecolor",)),
                ("chart_edge", ("axes.edgecolor",)), ("chart_grid", ("grid.color",)),
                ("chart_text", ("axes.labelcolor", "axes.titlecolor", "xtick.color", "ytick.color", "text.color")),
            ):
                if saved.get(key):
                    for rk in rc_keys:
                        style[rk] = saved[key]
        except Exception:
            pass
        return style

    def _screen_is_light(self) -> bool:
        import matplotlib.colors as mc
        from ..export_theme import luminance
        try:
            return luminance(mc.to_rgb(self._screen_style()["figure.facecolor"])) > 0.5
        except Exception:
            return False

    def update_chart_colours(self) -> None:
        """Re-apply saved chart colour overrides and redraw (called after Colours dialog)."""
        style = self._screen_style()
        if self._fig is not None:
            bg = style.get("figure.facecolor", "#0d1220")
            axes_bg = style.get("axes.facecolor", "#131a28")
            self._fig.set_facecolor(bg)
            for ax in self._fig.get_axes():
                ax.set_facecolor(axes_bg)
            self._canvas_container.setStyleSheet(f"background: {bg};")
            if self._canvas is not None:   # widget surround follows the theme too
                from qtpy.QtGui import QPalette as _QPalette
                pal = self._canvas.palette()
                pal.setColor(_QPalette.Window, QColor(bg))
                self._canvas.setPalette(pal)
                self._canvas.setStyleSheet(f"background: {bg};")
                if self._scroll_area is not None:
                    self._scroll_area.setStyleSheet(_scroll_ss(bg))
        self._refresh_chart()

    def _show_chart_colours(self) -> None:
        """Open the Colours dialog pre-focused on Chart Style."""
        try:
            from .colours_dialog import ColoursDialog
            dlg = ColoursDialog(self)
            dlg.applied.connect(self.update_chart_colours)
            dlg._cat_list.setCurrentRow(2)
            dlg.exec()
        except Exception as exc:
            from qtpy.QtWidgets import QMessageBox
            QMessageBox.warning(self, "Colours", str(exc))

    def _show_pub_export_dialog(self) -> None:
        """Open publication-quality export dialog."""
        from qtpy.QtWidgets import (
            QDialog, QVBoxLayout, QFormLayout, QDoubleSpinBox, QSpinBox, QComboBox, QDialogButtonBox,
            QFileDialog, QLabel,
        )
        dlg = QDialog(self)
        dlg.setWindowTitle("Publication Export")
        dlg.setMinimumWidth(340)
        vlay = QVBoxLayout(dlg)

        info = QLabel(
            "Renders the current chart with a white/light background suitable\n"
            "for journal submission. SVG and PDF are vector (Illustrator-ready)."
        )
        info.setWordWrap(True)
        vlay.addWidget(info)

        form = QFormLayout()
        w_spin = QDoubleSpinBox()
        w_spin.setRange(2.0, 40.0)
        w_spin.setValue(self._global_fig_w)
        w_spin.setSuffix(" in")
        w_spin.setDecimals(1)
        form.addRow("Width:", w_spin)

        h_spin = QDoubleSpinBox()
        h_spin.setRange(1.0, 30.0)
        h_spin.setValue(self._global_fig_h)
        h_spin.setSuffix(" in")
        h_spin.setDecimals(1)
        form.addRow("Height:", h_spin)

        dpi_spin = QSpinBox()
        dpi_spin.setRange(72, 600)
        dpi_spin.setValue(300)
        dpi_spin.setSuffix(" DPI")
        form.addRow("Resolution:", dpi_spin)

        fmt_combo = QComboBox()
        fmt_combo.addItems(["SVG (vector)", "PDF (vector)", "EPS (vector)", "PNG (raster)"])
        form.addRow("Format:", fmt_combo)

        theme_combo = QComboBox()
        theme_combo.addItems(["White (journal standard)", "Light grey axes", "Minimal"])
        form.addRow("Axes style:", theme_combo)

        page_combo = QComboBox()
        page_combo.addItems(["Light (white page, default)", "Dark (navy page)"])
        page_combo.setCurrentIndex(1 if self.export_theme() == "dark" else 0)
        page_combo.setToolTip("Background of ALL exported figures (remembered; also set in the chart "
                              "toolbar 'Export theme' menu).")
        form.addRow("Export theme:", page_combo)

        font_spin = QSpinBox()
        font_spin.setRange(6, 20)
        font_spin.setValue(max(8, self._global_font_size))
        form.addRow("Font size:", font_spin)

        vlay.addLayout(form)

        btns = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        btns.button(QDialogButtonBox.Ok).setText("Choose file & export…")
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        vlay.addWidget(btns)

        if dlg.exec() != QDialog.Accepted:
            return

        fmt_text = fmt_combo.currentText()
        if "SVG" in fmt_text:
            ext, filt = "svg", "SVG vector (*.svg)"
        elif "PDF" in fmt_text:
            ext, filt = "pdf", "PDF vector (*.pdf)"
        elif "EPS" in fmt_text:
            ext, filt = "eps", "EPS vector (*.eps)"
        else:
            ext, filt = "png", "PNG image (*.png)"

        path, _ = QFileDialog.getSaveFileName(
            self, "Save publication figure",
            f"fillet_{self._current_chart.replace(' ', '_').lower()}.{ext}",
            f"{filt};;All files (*)",
        )
        if not path:
            return

        from ..export_theme import set_export_theme
        page = set_export_theme("dark" if page_combo.currentIndex() == 1 else "light")
        self._pub_export(
            path, ext,
            w=w_spin.value(), h=h_spin.value(),
            dpi=dpi_spin.value(),
            theme=theme_combo.currentIndex(),
            font_size=font_spin.value(),
            page=page,
        )

    def _pub_export(self, path: str, fmt: str, *, w: float, h: float,
                    dpi: int, theme: int, font_size: int, page: Optional[str] = None) -> None:
        """Render the current chart on the export theme (``page``: 'light' = white default | 'dark') with the
        chosen axes style (``theme`` index: 0 white, 1 light-grey axes, 2 minimal) and save it."""
        from ..export_theme import THEMES, normalise_theme, get_export_theme
        page = normalise_theme(page) if page else get_export_theme()
        light = page == "light"
        axes_bg = None
        if light and theme == 1:
            axes_bg = "#f5f5f5"
        spine_color = ("#333333" if theme < 2 else "#999999") if light else THEMES["dark"]["spine"]
        extra = {
            "axes.grid": False,
            "axes.edgecolor": spine_color,
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Helvetica Neue", "Arial", "Liberation Sans"],
        }
        try:
            fig = self._render_export_figure(page, w=w, h=h, font_size=font_size, extra_rc=extra, axes_bg=axes_bg)
        except NothingToPlotError as exc:
            self._tell_nothing_to_plot(exc)
            return
        for ax in fig.get_axes():
            for sp in ax.spines.values():
                sp.set_color(spine_color)
        fig.savefig(path, format=fmt, dpi=dpi, bbox_inches="tight",
                    facecolor=THEMES[page]["fig_bg"], edgecolor="none")

        from qtpy.QtWidgets import QMessageBox
        QMessageBox.information(self, "Pub Export", f"Saved to:\n{path}")

    # ── Taxa colour helpers ───────────────────────────────────────────────────

    def _taxa_color_for(self, node: dict, index: int, categorical: bool = False) -> str:
        """Return hex color for a taxon node.

        Priority: per-taxon override → active palette → tier color. *categorical* (Pie, Stacked Bar: charts whose
        marks must be told apart one from another) replaces the tier-colour fallback by a distinct-colours palette
        (W172: all the T1 slices of a pie used to be the same green); the tier is still shown by the symbol in the label.
        """
        taxid = str(node.get("taxid", ""))
        if taxid in self._taxa_colors:
            return self._taxa_colors[taxid]
        palette_name = self._active_palette
        palette = _TAXA_PALETTES.get(palette_name, [])
        if palette:
            return palette[index % len(palette)]
        if categorical:
            return _CATEGORICAL_DEFAULT[index % len(_CATEGORICAL_DEFAULT)]
        # "Tier (evidence)" sentinel — fall back to tier color
        t = _node_tier(node)
        if t is not None:
            return _TIER_COLORS.get(t, _COUNT_CMAP_COLORS[index % len(_COUNT_CMAP_COLORS)])
        return _COUNT_CMAP_COLORS[index % len(_COUNT_CMAP_COLORS)]

    def set_taxon_color(self, taxid: str, color_hex: str) -> None:
        """Set a per-taxon color override and redraw."""
        self._taxa_colors[taxid] = color_hex
        self._refresh_chart()

    def _rebuild_taxon_color_map(self) -> Dict[str, str]:
        """Build {taxid: hex_color} for all nodes using current palette/overrides."""
        result = {}
        for i, node in enumerate(self._all_nodes):
            tid = str(node.get("taxid", ""))
            result[tid] = self._taxa_color_for(node, i)
        return result

    def _on_taxa_color_set(self, taxids: list, color_hex: str) -> None:
        for tid in taxids:
            self._taxa_colors[tid] = color_hex
        self._taxa_sel.update_taxon_colors(self._rebuild_taxon_color_map())
        self._refresh_chart()

    def apply_palette(self, palette_name: str) -> None:
        """Apply a named palette and clear per-taxon overrides."""
        self._active_palette = palette_name
        self._taxa_colors.clear()
        color_map = self._rebuild_taxon_color_map()
        # Pre-store colors keyed by taxid so chart + checklist use identical
        # assignments regardless of which subset/order get_active_nodes() returns.
        if palette_name != "Tier (evidence)":
            self._taxa_colors.update(color_map)
        self._taxa_sel.update_taxon_colors(color_map)
        self._refresh_chart()

    def _open_taxon_color_dialog(self, taxids: List[str], current_hex: str = "#3498e0") -> None:
        """Open a QColorDialog to set colour for one or more taxids."""
        from qtpy.QtWidgets import QColorDialog
        init = QColor(current_hex)
        c = QColorDialog.getColor(init, self, "Set Taxon Colour")
        if c.isValid():
            for tid in taxids:
                self._taxa_colors[tid] = c.name()
            self._refresh_chart()

    # ── Options bar builders ──────────────────────────────────────────────────

    def _clear_opts(self) -> None:
        dead = []
        while self._opts_layout.count():
            item = self._opts_layout.takeAt(0)
            if item.widget():
                dead.append(item.widget())
                item.widget().deleteLater()
        # W34: drop the Python attributes that still point at the widgets just scheduled for deletion
        # (self._pcoa_dist etc.): every reader uses getattr(self, name, None), so a stale reference to a
        # deleted C++ object ("wrapped C/C++ object ... has been deleted") can no longer be read.
        if dead:
            ids = {id(w) for w in dead}
            for name in [k for k, v in vars(self).items() if id(v) in ids]:
                setattr(self, name, None)

    def _build_opts_heatmap(self) -> None:
        self._clear_opts()
        self._opts_layout.addWidget(_lbl("Scale:"))
        self._hm_scale = QComboBox()
        self._hm_scale.addItems(["Linear", "Log"])
        self._hm_scale.setFixedHeight(24)
        self._hm_scale.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._hm_scale)
        self._opts_layout.addWidget(_vsep())
        self._hm_norm = QCheckBox("Normalize")
        self._hm_norm.setToolTip("Scale each sample column to 0–1")
        self._hm_norm.stateChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._hm_norm)
        self._opts_layout.addWidget(_vsep())
        self._hm_annot = QCheckBox("Values")
        self._hm_annot.stateChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._hm_annot)
        self._opts_layout.addWidget(_vsep())
        self._hm_tier = QCheckBox("Tier strip")
        self._hm_tier.setToolTip("Show tier (support) colour strip on left of heatmap")
        self._hm_tier.setChecked(True)
        self._hm_tier.stateChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._hm_tier)
        self._opts_layout.addStretch()

    def _build_opts_stacked_bar(self) -> None:
        self._clear_opts()
        self._sb_norm = QCheckBox("Proportional")
        self._sb_norm.setToolTip("Show proportions (0–100%) instead of raw counts")
        self._sb_norm.stateChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._sb_norm)
        self._opts_layout.addWidget(_vsep())
        self._opts_layout.addWidget(_lbl("Max taxa:"))
        self._sb_max = QSpinBox()
        self._sb_max.setRange(3, 60)
        self._sb_max.setValue(15)
        self._sb_max.setFixedHeight(24)
        self._sb_max.valueChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._sb_max)
        self._opts_layout.addStretch()

    def _build_opts_bubble(self) -> None:
        self._clear_opts()
        self._bb_log = QCheckBox("Log scale")
        self._bb_log.stateChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._bb_log)
        self._opts_layout.addWidget(_vsep())
        self._bb_color_tier = QCheckBox("Colour by tier")
        self._bb_color_tier.setChecked(True)
        self._bb_color_tier.stateChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._bb_color_tier)
        self._opts_layout.addStretch()

    def _build_opts_bar(self) -> None:
        self._clear_opts()
        self._bar_log = QCheckBox("Log scale")
        self._bar_log.stateChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._bar_log)
        self._opts_layout.addWidget(_vsep())
        self._opts_layout.addWidget(_lbl("Colour:"))
        self._bar_color = QComboBox()
        self._bar_color.addItems(["By tier", "By reads"])
        self._bar_color.setFixedHeight(24)
        self._bar_color.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._bar_color)
        self._opts_layout.addWidget(_vsep())
        self._opts_layout.addWidget(_lbl("Sort:"))
        self._bar_sort = QComboBox()
        self._bar_sort.addItems(["List order", "By reads", "Alphabetical"])
        self._bar_sort.setFixedHeight(24)
        self._bar_sort.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._bar_sort)
        self._opts_layout.addStretch()

    def _build_opts_pie(self) -> None:
        self._clear_opts()
        self._opts_layout.addWidget(_lbl("Sample:"))
        self._pie_sample = QComboBox()
        self._pie_sample.setFixedHeight(24)
        self._pie_sample.addItem("All ticked samples", "__all__")
        for sid in self._all_samples:
            self._pie_sample.addItem(sid, sid)
        self._pie_sample.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._pie_sample)
        self._opts_layout.addWidget(_vsep())
        self._opts_layout.addWidget(_lbl("Max slices:"))
        self._pie_max = QSpinBox()
        self._pie_max.setRange(3, 30)
        self._pie_max.setValue(12)
        self._pie_max.setFixedHeight(24)
        self._pie_max.valueChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._pie_max)
        self._opts_layout.addStretch()

    def _build_opts_rank_abundance(self) -> None:
        self._clear_opts()
        self._ra_log = QCheckBox("Log reads")
        self._ra_log.setChecked(True)
        self._ra_log.stateChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._ra_log)
        self._opts_layout.addStretch()

    def _build_opts_pcoa(self) -> None:
        self._clear_opts()
        self._opts_layout.addWidget(_lbl("Distance:"))
        self._pcoa_dist = QComboBox()
        self._pcoa_dist.addItems(["Bray-Curtis", "Jaccard"])
        self._pcoa_dist.setFixedHeight(24)
        self._pcoa_dist.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._pcoa_dist)
        self._opts_layout.addWidget(_vsep())
        self._pcoa_labels = QCheckBox("Labels")
        self._pcoa_labels.setChecked(True)
        self._pcoa_labels.stateChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._pcoa_labels)
        self._opts_layout.addStretch()

    def _build_opts_pca(self) -> None:
        self._clear_opts()
        self._pca_labels = QCheckBox("Labels")
        self._pca_labels.setChecked(True)
        self._pca_labels.stateChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._pca_labels)
        self._opts_layout.addStretch()

    def _build_opts_alpha(self) -> None:
        self._clear_opts()
        self._opts_layout.addWidget(_lbl("Metric:"))
        self._alpha_metric = QComboBox()
        # W172: no Chao1 -- it estimates unseen taxa from singletons / doubletons, which are meaningless for read counts
        # that have already passed Fillet's minimum-read gating.
        self._alpha_metric.addItems(["Shannon H′", "Simpson 1-D", "Observed"])
        self._alpha_metric.setFixedHeight(24)
        self._alpha_metric.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._alpha_metric)
        self._opts_layout.addStretch()

    def _build_opts_rarefaction(self) -> None:
        self._clear_opts()
        self._opts_layout.addWidget(_lbl("Steps:"))
        self._rare_steps = QSpinBox()
        self._rare_steps.setRange(5, 50)
        self._rare_steps.setValue(20)
        self._rare_steps.setFixedHeight(24)
        self._rare_steps.valueChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._rare_steps)
        self._opts_layout.addStretch()

    def _build_opts_sample_corr(self) -> None:
        self._clear_opts()
        self._opts_layout.addWidget(_lbl("Method:"))
        self._corr_method = QComboBox()
        self._corr_method.addItems(["Pearson", "Spearman"])
        self._corr_method.setFixedHeight(24)
        self._corr_method.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._corr_method)
        self._opts_layout.addWidget(_vsep())
        self._corr_annot = QCheckBox("Values")
        self._corr_annot.setChecked(True)
        self._corr_annot.stateChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._corr_annot)
        self._opts_layout.addStretch()

    def _build_opts_scatter(self) -> None:
        _metrics = ["reads", "damage", "breadth", "tier", "posterior"]
        self._clear_opts()
        self._opts_layout.addWidget(_lbl("X:"))
        self._sc_x = QComboBox()
        self._sc_x.addItems(_metrics)
        self._sc_x.setCurrentText("reads")
        self._sc_x.setFixedHeight(24)
        self._sc_x.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._sc_x)
        self._opts_layout.addWidget(_lbl("Y:"))
        self._sc_y = QComboBox()
        self._sc_y.addItems(_metrics)
        self._sc_y.setCurrentText("damage")
        self._sc_y.setFixedHeight(24)
        self._sc_y.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._sc_y)
        self._opts_layout.addWidget(_vsep())
        self._sc_color = QComboBox()
        self._sc_color.addItems(["Colour by tier", "Colour by reads"])
        self._sc_color.setFixedHeight(24)
        self._sc_color.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._sc_color)
        self._opts_layout.addWidget(_vsep())
        self._sc_labels = QCheckBox("Labels")
        self._sc_labels.stateChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._sc_labels)
        self._opts_layout.addStretch()

    def _build_opts_box(self) -> None:
        self._clear_opts()
        self._opts_layout.addWidget(_lbl("Type:"))
        self._box_type = QComboBox()
        self._box_type.addItems(["Box", "Violin"])
        self._box_type.setFixedHeight(24)
        self._box_type.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._box_type)
        self._opts_layout.addWidget(_lbl("Metric:"))
        self._box_metric = QComboBox()
        self._box_metric.addItems(["reads", "damage", "breadth"])
        self._box_metric.setFixedHeight(24)
        self._box_metric.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._box_metric)
        self._opts_layout.addStretch()

    def _build_opts_dmg_reads(self) -> None:
        self._clear_opts()
        self._opts_layout.addWidget(_lbl("Colour:"))
        self._dmr_color = QComboBox()
        self._dmr_color.addItems(["By tier", "By damage"])
        self._dmr_color.setFixedHeight(24)
        self._dmr_color.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._dmr_color)
        self._opts_layout.addWidget(_vsep())
        self._opts_layout.addWidget(_lbl("Label top:"))
        self._dmr_top = QSpinBox()
        self._dmr_top.setRange(0, 30)
        self._dmr_top.setValue(10)
        self._dmr_top.setFixedHeight(24)
        self._dmr_top.valueChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._dmr_top)
        self._opts_layout.addStretch()

    def _build_opts_dmg_breadth(self) -> None:
        self._clear_opts()
        self._opts_layout.addWidget(_lbl("Colour:"))
        self._dmb_color = QComboBox()
        self._dmb_color.addItems(["By tier", "By damage"])
        self._dmb_color.setFixedHeight(24)
        self._dmb_color.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._dmb_color)
        self._opts_layout.addWidget(_vsep())
        self._dmb_labels = QCheckBox("Label top 10")
        self._dmb_labels.setChecked(True)
        self._dmb_labels.stateChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._dmb_labels)
        self._opts_layout.addStretch()

    def _build_opts_tier(self) -> None:
        self._clear_opts()
        self._tier_stacked = QCheckBox("Stack by sample")
        self._tier_stacked.stateChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._tier_stacked)
        self._opts_layout.addStretch()

    def _build_opts_sample_damage(self) -> None:
        self._clear_opts()
        self._opts_layout.addWidget(_lbl("Type:"))
        self._sdmg_type = QComboBox()
        self._sdmg_type.addItems(["Violin", "Box"])
        self._sdmg_type.setFixedHeight(24)
        self._sdmg_type.currentTextChanged.connect(self._refresh_chart)
        self._opts_layout.addWidget(self._sdmg_type)
        self._opts_layout.addStretch()

    _opts_builders = {
        "Heatmap":            _build_opts_heatmap,
        "Stacked Bar":        _build_opts_stacked_bar,
        "Bubble Plot":        _build_opts_bubble,
        "Bar Chart":          _build_opts_bar,
        "Pie Chart":          _build_opts_pie,
        "Rank Abundance":     _build_opts_rank_abundance,
        "PCoA":               _build_opts_pcoa,
        "PCA":                _build_opts_pca,
        "Alpha Diversity":    _build_opts_alpha,
        "Rarefaction Curves": _build_opts_rarefaction,
        "Sample Correlation": _build_opts_sample_corr,
        "Scatter Plot":       _build_opts_scatter,
        "Box / Violin":       _build_opts_box,
        "Damage vs Reads":    _build_opts_dmg_reads,
        "Damage vs Breadth":  _build_opts_dmg_breadth,
        "Tier Summary":       _build_opts_tier,
        "Sample Damage":      _build_opts_sample_damage,
    }

    # ── Event handlers ────────────────────────────────────────────────────────

    def _on_chart_selected(self, current, _previous) -> None:
        if current is None:
            return
        name = current.data(Qt.UserRole)
        if not name:
            return
        self._current_chart = name
        _gui_log.info("Analyze: switching to view: %s", name)
        builder = self._opts_builders.get(name)
        if builder:
            builder(self)
        self._refresh_chart()

    def _rebuild_pie_sample_combo(self) -> None:
        """Refresh pie sample combo when samples change (if pie opts are visible)."""
        if getattr(self, "_pie_sample", None) is None:
            return
        try:
            cur = self._pie_sample.currentData()
        except RuntimeError:      # widget already deleted (chart switched)
            self._pie_sample = None
            return
        self._pie_sample.blockSignals(True)
        self._pie_sample.clear()
        self._pie_sample.addItem("All ticked samples", "__all__")
        for sid in self._all_samples:
            self._pie_sample.addItem(sid, sid)
        idx = self._pie_sample.findData(cur)
        if idx >= 0:
            self._pie_sample.setCurrentIndex(idx)
        self._pie_sample.blockSignals(False)

    # ── Tier-symbol overlay ───────────────────────────────────────────────────

    def show_evidence_heatmap(self) -> None:
        """Analysis > Quick chart > Evidence heatmap: the Heatmap chart with a number in every cell and the tier symbols
        switched on (this session only; the saved overlay choice is not changed)."""
        if self._taxa_sel.get_mode() == "auto" and not self._taxa_sel._auto_taxids:
            # nothing selected in the tree: show the 25 taxa with the most reads instead of an empty chart
            # (W172: ranked by the reads assigned AT each taxon in the ticked samples, so a domain / phylum that merely
            # sums its descendants does not crowd the list)
            smp = self._sample_sel.get_active_samples()
            pool = [n for n in _drop_virtual_nodes(self._all_nodes)
                    if _node_tier(n) is not None and _node_reads_selected(n, smp, READS_DIRECT) > 0]
            pool.sort(key=lambda n: _node_reads_selected(n, smp, READS_DIRECT), reverse=True)
            self._taxa_sel.set_auto_taxids([str(n.get("taxid")) for n in pool[:25]])
        self.select_chart("Heatmap")
        for name in ("_hm_annot", "_hm_tier"):
            w = getattr(self, name, None)
            if w is not None:
                w.setChecked(True)
        o = self._overlay_opts
        self._overlay_opts = o.with_(enabled=True)
        self._sync_overlay_controls()
        self._refresh_chart()

    def export_evidence_heatmap(self, out_prefix: str, **kw) -> Dict[str, str]:
        """Write the publication evidence heatmap (PDF, SVG, PNG, TSV) of the open .fillet file; see
        :mod:`fillet.evidence_heatmap`. Raises ValueError when no file is open."""
        from .. import evidence_heatmap as _eh
        path = getattr(self, "_export_db_path", None)
        if not path:
            raise ValueError("no .fillet file is open")
        return _eh.make_evidence_heatmap([path], out_prefix, **self._heatmap_export_kwargs(kw))

    def _heatmap_export_kwargs(self, kw: Dict[str, object]) -> Dict[str, object]:
        """AN4: the file-based heatmap follows the Samples list (the ticked samples; blanks are unticked by default, and
        the engine leaves blank columns out unless a blank is ticked / ``include_controls`` is given)."""
        out = dict(kw)
        if "samples" not in out:
            try:
                ticked = list(self._sample_sel.get_active_samples())
            except Exception:
                ticked = []
            if ticked:
                out["samples"] = ticked
        return out

    def export_evidence_heatmap_async(self, out_prefix: str, callback, **kw) -> None:
        """Same as :meth:`export_evidence_heatmap`, but the read-table scan and the drawing run on a worker thread so the
        window stays responsive. ``callback(paths, error)`` is called on the GUI thread (``error`` is a plain message or
        None); it is not called when this panel was destroyed meanwhile. Raises ValueError when no file is open."""
        from .. import evidence_heatmap as _eh
        from .launch_wizard.workers import TaskRunner
        path = getattr(self, "_export_db_path", None)
        if not path:
            raise ValueError("no .fillet file is open")
        runner = getattr(self, "_eh_runner", None)
        if runner is None:
            runner = self._eh_runner = TaskRunner(self)

        kw = self._heatmap_export_kwargs(kw)

        def work():
            return _eh.make_evidence_heatmap([path], out_prefix, **kw)

        runner.submit("evidence_heatmap", work, callback)

    def _overlay_qsettings(self):
        if self._overlay_settings is None:
            try:
                from qtpy.QtCore import QSettings
                self._overlay_settings = QSettings("TackleBox", "Fillet")
            except Exception:
                return None
        return self._overlay_settings

    def _load_overlay_options(self) -> "_to.OverlayOptions":
        s = self._overlay_qsettings()
        return _to.OverlayOptions.from_settings(s) if s is not None else _to.OverlayOptions()

    def _save_overlay_options(self) -> None:
        s = self._overlay_qsettings()
        if s is not None:
            try:
                self._overlay_opts.to_settings(s)
            except Exception:
                pass

    def overlay_options(self) -> "_to.OverlayOptions":
        return self._overlay_opts

    def set_overlay_options(self, opts: "_to.OverlayOptions", *, persist: bool = True) -> None:
        """Apply (and by default persist) overlay options; updates the controls and redraws the chart."""
        self._overlay_opts = opts.clean()
        self._sync_overlay_controls()
        if persist:
            self._save_overlay_options()
        self._refresh_chart()

    def _build_overlay_bar(self) -> QWidget:
        bar = QWidget()
        bar.setFixedHeight(32)
        lay = QHBoxLayout(bar)
        lay.setContentsMargins(6, 2, 6, 2)
        lay.setSpacing(6)
        o = self._overlay_opts
        self._ov_on = QCheckBox("Tier symbols on chart")
        self._ov_on.setToolTip(
            "Draw a small evidence-tier symbol (hexagon = T1 ... X = flagged) on each taxon or taxon x sample mark.\n"
            "Works on: " + ", ".join(_to.OVERLAY_CHARTS) + ". Off by default.")
        self._ov_on.setChecked(o.enabled)
        self._ov_on.toggled.connect(self._on_overlay_changed)
        lay.addWidget(self._ov_on)
        lay.addWidget(_vsep())
        lay.addWidget(_lbl("Size:"))
        self._ov_size = QSpinBox()
        self._ov_size.setRange(_to.SIZE_MIN, _to.SIZE_MAX)
        self._ov_size.setSuffix(" pt")
        self._ov_size.setValue(o.size)
        self._ov_size.setFixedHeight(24)
        self._ov_size.setToolTip("Width of each tier symbol in points")
        self._ov_size.valueChanged.connect(self._on_overlay_changed)
        lay.addWidget(self._ov_size)
        lay.addWidget(_lbl("Intensity:"))
        self._ov_int = QSpinBox()
        self._ov_int.setRange(_to.INTENSITY_MIN, _to.INTENSITY_MAX)
        self._ov_int.setSuffix(" %")
        self._ov_int.setValue(o.intensity)
        self._ov_int.setFixedHeight(24)
        self._ov_int.setToolTip("Opacity of the symbols: lower values let the cell colour show through")
        self._ov_int.valueChanged.connect(self._on_overlay_changed)
        lay.addWidget(self._ov_int)
        self._ov_outline = QCheckBox("Outline")
        self._ov_outline.setChecked(o.outline)
        self._ov_outline.setToolTip("Black outline around the filled symbols (the flagged X has none)")
        self._ov_outline.toggled.connect(self._on_overlay_changed)
        lay.addWidget(self._ov_outline)
        lay.addWidget(_vsep())
        lay.addWidget(_lbl("Tiers:"))
        self._ov_tier_boxes: Dict[int, QCheckBox] = {}
        for t in _to.ALL_TIERS:
            cb = QCheckBox(f"T{t}")
            cb.setChecked(t in o.tiers)
            cb.setToolTip(f"Show the symbol for tier {t}")
            cb.toggled.connect(self._on_overlay_changed)
            self._ov_tier_boxes[t] = cb
            lay.addWidget(cb)
        lay.addStretch()
        self._sync_overlay_controls()
        return bar

    def _sync_overlay_controls(self) -> None:
        """Push self._overlay_opts into the widgets without emitting change signals."""
        o = self._overlay_opts
        widgets = [self._ov_on, self._ov_size, self._ov_int, self._ov_outline] + list(self._ov_tier_boxes.values())
        for w in widgets:
            w.blockSignals(True)
        self._ov_on.setChecked(o.enabled)
        self._ov_size.setValue(o.size)
        self._ov_int.setValue(o.intensity)
        self._ov_outline.setChecked(o.outline)
        for t, cb in self._ov_tier_boxes.items():
            cb.setChecked(t in o.tiers)
        for w in widgets:
            w.blockSignals(False)
        for w in [self._ov_size, self._ov_int, self._ov_outline] + list(self._ov_tier_boxes.values()):
            w.setEnabled(o.enabled)

    def _on_overlay_changed(self, *_args) -> None:
        self._overlay_opts = _to.OverlayOptions(
            self._ov_on.isChecked(), self._ov_size.value(), self._ov_int.value(), self._ov_outline.isChecked(),
            frozenset(t for t, cb in self._ov_tier_boxes.items() if cb.isChecked())).clean()
        self._sync_overlay_controls()
        self._save_overlay_options()
        self._refresh_chart()

    def _overlay_active(self) -> bool:  # on/off toggle
        return bool(self._overlay_opts.enabled)

    def _overlay_cells(self, ax, nodes, samples, mat, *, y_down: bool) -> None:
        if not self._overlay_active():
            return
        o = self._overlay_opts
        _to.draw_marks(ax, _to.cell_marks(nodes, samples, mat, o, y_down=y_down), o)
        _to.draw_key(ax, o, fontsize=max(5, self._global_font_size - 2))

    def _overlay_rows(self, ax, nodes) -> None:
        if not self._overlay_active():
            return
        o = self._overlay_opts
        _to.widen_for_row_marks(ax, o, self._fig.get_figwidth() * 72.0 * 0.6)
        _to.draw_marks(ax, _to.row_marks(nodes, o), o)
        _to.draw_key(ax, o, fontsize=max(5, self._global_font_size - 2))

    def _overlay_points(self, ax, nodes, xs, ys) -> None:
        if not self._overlay_active():
            return
        o = self._overlay_opts
        _to.draw_marks(ax, _to.point_marks(nodes, xs, ys, o), o)
        _to.draw_key(ax, o, fontsize=max(5, self._global_font_size - 2))

    def _on_global_changed(self) -> None:
        """Called when any global option changes; updates instance vars and redraws."""
        self._global_show_labels = self._gl_labels.isChecked()
        self._global_show_legend = self._gl_legend.isChecked()
        self._global_show_support = self._gl_support.isChecked()
        self._global_scale = self._gl_scale.currentText()
        self._reads_pref = self._gl_reads.currentData() or READS_CLADE
        self._refresh_chart()

    def _change_font_size(self, delta: int) -> None:
        """Increase/decrease global font size by delta."""
        self._global_font_size = max(6, min(18, self._global_font_size + delta))
        self._gl_font_lbl.setText(str(self._global_font_size))
        self._refresh_chart()

    def _apply_fig_size(self) -> None:
        """Resize the on-screen canvas to the W/H spinner values and redraw.

        Also used as the export size for PNG/SVG/PDF.
        """
        self._global_fig_w = self._gl_fig_w_spin.value()
        self._global_fig_h = self._gl_fig_h_spin.value()
        if self._canvas is not None and self._fig is not None:
            dpi = self._fig.dpi
            w_px = int(self._global_fig_w * dpi)
            h_px = int(self._global_fig_h * dpi)
            if hasattr(self, "_scroll_area") and self._scroll_area is not None:
                self._scroll_area.setWidgetResizable(False)
                self._canvas.setMinimumSize(w_px, h_px)
                self._canvas.setMaximumSize(w_px, h_px)
        self._refresh_chart()

    def _reset_fig_size(self) -> None:
        """Reset canvas to auto-fill (undo explicit W/H sizing)."""
        if hasattr(self, "_scroll_area") and self._scroll_area is not None:
            self._scroll_area.setWidgetResizable(True)
            if self._canvas is not None:
                from qtpy.QtWidgets import QSizePolicy as _SP
                self._canvas.setMinimumSize(0, 0)
                self._canvas.setMaximumSize(16777215, 16777215)
                self._canvas.setSizePolicy(_SP.Expanding, _SP.Expanding)
        self._refresh_chart()

    # ── Rendering ─────────────────────────────────────────────────────────────

    def _get_active(self) -> Tuple[List[dict], List[str], Dict[str, str]]:
        """Return (nodes, samples, sample_hex_colors) for chart rendering."""
        nodes = self._taxa_sel.get_active_nodes()
        samples = self._sample_sel.get_active_samples()
        colors = {s: (self._sample_colors.get(s, QColor("#3498e0")).name())
                  for s in samples}
        return nodes, samples, colors

    @staticmethod
    def _nothing_reason(nodes, samples) -> str:
        if not nodes:
            return "no taxa selected: select taxa in the tree or tick them in the Taxa list"
        return "no samples ticked: tick samples in the Samples list"

    def _effective_mode(self, chart: str, nodes: List[dict]) -> str:
        """The reads mode *chart* is drawn (and exported) with: the user's choice, except that a partition chart falls
        back to Direct when an ancestor and one of its descendants are both selected."""
        if self._reads_pref == READS_CLADE and chart in _PARTITION_CHARTS and _has_ancestor_overlap(nodes):
            return READS_DIRECT
        return self._reads_pref

    def _prepare_render(self, chart: str, nodes: List[dict], samples: List[str]) -> None:
        """Fix the effective reads mode and the figure notes for the chart about to be drawn / exported."""
        mode = self._effective_mode(chart, nodes)
        notes: List[str] = []
        if mode == READS_DIRECT:
            if self._reads_pref == READS_CLADE:
                notes.append("Direct reads used: one selected taxon contains another selected taxon, so clade counts "
                             "would count the same reads twice.")
            else:
                notes.append("Reads: direct (assigned exactly at each taxon).")
        if chart in _DIVERSITY_CHARTS:
            notes.append(_EXPLORATORY_NOTE + " " + _SELECTED_TAXA_NOTE)
        self._reads_mode = mode
        self._chart_notes = notes

    def _draw_notes(self, fig) -> None:
        """tight_layout the figure, leaving room for (and drawing) the one-line notes under it."""
        import textwrap
        notes = list(self._chart_notes or [])
        rect = None
        text = ""
        fs = max(6, getattr(self, "_global_font_size", 9) - 2)
        if notes:
            width = max(40, int(fig.get_figwidth() * 72 / (fs * 0.56)))
            text = "\n".join(textwrap.fill(n, width) for n in notes)
            n_lines = text.count("\n") + 1
            rect = (0, min(0.35, 0.012 + n_lines * (fs * 1.5) / (fig.get_figheight() * 72)), 1, 1)
        try:
            fig.tight_layout(pad=1.2, rect=rect)
        except Exception:
            pass
        if text:
            fig.text(0.5, 0.004, text, ha="center", va="bottom", fontsize=fs, color="#7890a0")

    def _refresh_chart(self) -> None:
        if not self.isVisible():
            return
        import matplotlib
        # rc_context: the dark/themed screen style applies to THIS chart only (no global rcParams leak)
        with matplotlib.rc_context(self._screen_style()):
            self._refresh_chart_impl()

    def _refresh_chart_impl(self) -> None:
        self._init_canvas()
        # Do NOT call set_size_inches here — the figure automatically fills the
        # canvas widget via Qt's resizeEvent.  Manually overriding the size here
        # creates a mismatch where the figure is smaller than the widget, leaving
        # stale pixels in the empty canvas area (visual artifacts).
        # Full clear + re-fill background so no stale pixels remain at edges
        fig_bg = self._fig.get_facecolor()
        self._fig.clear()
        self._fig.set_facecolor(fig_bg)
        nodes, samples, sample_colors = self._get_active()
        if not nodes or not samples:
            ax = self._fig.add_subplot(111)
            ax.set_facecolor(fig_bg)
            msg = ("No data loaded — open a database first."
                   if not self._all_nodes else
                   "No taxa / samples selected.\nCheck items in the Taxa and Samples panels.")
            ax.text(0.5, 0.5, msg, ha="center", va="center",
                    transform=ax.transAxes, color="#7890a0", fontsize=11)
            ax.set_axis_off()
            self._canvas.draw()
            self._canvas.flush_events()
            self._canvas.update()
            return
        renderer = {
            "Heatmap":            self._render_heatmap,
            "Stacked Bar":        self._render_stacked_bar,
            "Bubble Plot":        self._render_bubble,
            "Bar Chart":          self._render_bar,
            "Pie Chart":          self._render_pie,
            "Rank Abundance":     self._render_rank_abundance,
            "PCoA":               self._render_pcoa,
            "PCA":                self._render_pca,
            "Alpha Diversity":    self._render_alpha,
            "Rarefaction Curves": self._render_rarefaction,
            "Sample Correlation": self._render_sample_corr,
            "Scatter Plot":       self._render_scatter,
            "Box / Violin":       self._render_box_violin,
            "Damage vs Reads":    self._render_dmg_reads,
            "Damage vs Breadth":  self._render_dmg_breadth,
            "Tier Summary":       self._render_tier_summary,
            "Sample Damage":      self._render_sample_damage,
        }.get(self._current_chart)
        self._prepare_render(self._current_chart, nodes, samples)
        if renderer:
            try:
                renderer(nodes, samples, sample_colors)
            except Exception as exc:
                ax = self._fig.add_subplot(111)
                ax.text(0.5, 0.5, f"Render error:\n{exc}",
                        ha="center", va="center", transform=ax.transAxes,
                        color="#e03838", fontsize=9)
                ax.set_axis_off()
        if not self._fig.get_axes():
            # W172: a chart that has nothing to draw says so instead of showing a blank canvas
            ax = self._fig.add_subplot(111)
            ax.set_facecolor(fig_bg)
            ax.text(0.5, 0.5, "Nothing to plot for this chart with the current selection.\n"
                              "(e.g. none of the selected taxa has reads in the ticked samples)",
                    ha="center", va="center", transform=ax.transAxes, color="#7890a0", fontsize=11)
            ax.set_axis_off()
        # tight_layout after render so axes fill the figure cleanly (and room for the notes under it)
        self._draw_notes(self._fig)
        if self._screen_is_light():
            # Light app theme: renderers hard-code light-on-dark colours (legend frames, tier labels,
            # halos); run the shared recolour pass so the on-screen chart is legible too.
            from ..export_theme import apply_export_theme
            apply_export_theme(self._fig, "light")
            self._fig.set_facecolor(fig_bg)
        self._canvas.draw()
        self._canvas.flush_events()
        self._canvas.update()   # force Qt repaint so no stale area remains

    # ── Matplotlib helpers ────────────────────────────────────────────────────

    def _ax_style(self, ax) -> None:
        # Colours come from the style of the figure being drawn: the export theme while a throw-away export
        # figure is rendered (_pub_mode), otherwise the on-screen chart style (follows the app theme).
        if getattr(self, "_pub_mode", False):
            from ..export_theme import THEMES, normalise_theme
            t = THEMES[normalise_theme(getattr(self, "_export_theme_active", None))]
            bg, spine, ink = t["axes_bg"], t["spine"], t["fg"]
        else:
            st = self._screen_style()
            bg, spine, ink = st["axes.facecolor"], st["axes.edgecolor"], st["text.color"]
        ax.set_facecolor(bg)
        for sp in ax.spines.values():
            sp.set_color(spine)
        fs = getattr(self, '_global_font_size', 9)
        ax.tick_params(colors=ink, labelsize=fs - 1)
        ax.xaxis.label.set_color(ink)
        ax.yaxis.label.set_color(ink)
        ax.title.set_color(ink)
        ax.xaxis.label.set_size(fs)
        ax.yaxis.label.set_size(fs)
        ax.title.set_size(fs + 1)

    @staticmethod
    def _count_cmap():
        import matplotlib.colors as mc
        return mc.LinearSegmentedColormap.from_list("fillet_count", _COUNT_CMAP_COLORS)

    @staticmethod
    def _damage_cmap():
        import matplotlib.colors as mc
        return mc.LinearSegmentedColormap.from_list("fillet_damage", _DAMAGE_CMAP_COLORS)

    def _tier_color_for_node(self, node: dict) -> str:
        t = _node_tier(node)
        return _TIER_COLORS.get(t, "#9e9e9e") if t is not None else _TIER_UNGRADED

    def _mat(self, nodes, samples):
        """taxa x ticked-samples read matrix in the reads mode of the chart being drawn."""
        return _build_matrix(nodes, samples, mode=self._reads_mode)

    def _reads(self, node, samples) -> int:
        """The node's reads over the ticked samples in the current reads mode (same numbers as the matrix / CSV / R)."""
        return _node_reads_selected(node, samples, self._reads_mode)

    # ── Renderers ─────────────────────────────────────────────────────────────

    def _render_heatmap(self, nodes, samples, sample_colors) -> None:
        import numpy as np
        from matplotlib.gridspec import GridSpec

        nodes = _drop_virtual_nodes(nodes)
        if not nodes:
            return
        show_tier = getattr(self, "_hm_tier", None)
        show_tier = show_tier.isChecked() if show_tier else True
        log_scale = getattr(self, "_hm_scale", None)
        log_scale = (log_scale.currentText() == "Log") if log_scale else False
        normalize = getattr(self, "_hm_norm", None)
        normalize = normalize.isChecked() if normalize else False
        annotate = getattr(self, "_hm_annot", None)
        annotate = annotate.isChecked() if annotate else False

        # Apply global options
        global_scale = getattr(self, '_global_scale', 'Linear')
        if not log_scale and global_scale == 'Log':
            log_scale = True
        elif not log_scale and global_scale == 'Sqrt':
            log_scale = 'sqrt'
        show_legend = getattr(self, '_global_show_legend', True)
        fs = getattr(self, '_global_font_size', 9)
        show_support = getattr(self, '_global_show_support', True)

        # Respect list order (nodes already in user's chosen order)
        names, mat = self._mat(nodes, samples)
        if mat.size == 0:
            return
        data = mat.astype(float)
        if log_scale == 'sqrt':
            data = np.sqrt(data)
        elif log_scale:
            data = np.log1p(data)
        if normalize:
            col_max = data.max(axis=0, keepdims=True)
            col_max[col_max == 0] = 1
            data = data / col_max

        # W34: the tier strip sits directly LEFT of the heatmap and the taxon labels go on the STRIP axes
        # (to its left), so a label can never run under the strip; the old layout drew the labels of the
        # main axes into the strip and put the "Tier" axis label on top of them.
        use_strip = bool(show_tier and show_support)
        cax = None
        ax_main = self._fig.add_subplot(111)
        if use_strip:
            # The strip is a child (inset) axes just left of the heatmap: tight_layout then reserves the room
            # for its taxon labels (a GridSpec with wspace is not tight_layout compatible and the labels ran
            # off the figure).
            ax_tier = ax_main.inset_axes([-0.034, 0.0, 0.028, 1.0])

        self._ax_style(ax_main)

        from ..figure_export import vector_matrix
        im = vector_matrix(ax_main, data, cmap=self._count_cmap())  # vector cells (no bitmap)
        if show_legend:
            _cb_kw = dict(cax=cax) if cax is not None else dict(ax=ax_main, shrink=0.7, pad=0.02)
            self._fig.colorbar(im, label="sqrt(reads)" if log_scale == 'sqrt'
                               else "log(reads+1)" if log_scale
                               else "normalised" if normalize else "reads", **_cb_kw)

        # Y labels coloured by tier
        n_names = [heatmap_label(nm) for nm in names]
        ax_lab = ax_tier if use_strip else ax_main
        ax_lab.set_yticks(range(len(n_names)))
        ytick_labels = ax_lab.set_yticklabels(n_names, fontsize=fs - 1)
        if use_strip:
            ax_main.set_yticks([])
            ax_lab.tick_params(axis="y", length=0, pad=3)
        for i, (lbl, node) in enumerate(zip(ytick_labels, nodes)):
            t = _node_tier(node)
            lbl.set_color(_TIER_COLORS.get(t, "#e6edf3") if t is not None else "#e6edf3")

        ax_main.set_xticks(range(len(samples)))
        ax_main.set_xticklabels(samples, rotation=35, ha="right", fontsize=fs - 1)
        ax_main.set_title("Read-count heatmap")

        if annotate and len(nodes) <= 25 and len(samples) <= 12:
            for i in range(data.shape[0]):
                for j in range(data.shape[1]):
                    # in-cell value: black/white chosen from the luminance of the cell actually drawn (the old
                    # data-fraction rule was inverted for this colormap); gid keeps the export-theme
                    # recolour pass from overriding it.
                    ax_main.text(j, i, str(mat[i, j]), ha="center", va="center",
                                 fontsize=max(4, fs - 4), gid="on_cell",
                                 color=_cell_text_color(im, data[i, j]))

        self._overlay_cells(ax_main, nodes, samples, mat, y_down=True)

        if use_strip:
            self._ax_style(ax_tier)
            tier_colors = [[_TIER_COLORS.get(_node_tier(n), _TIER_UNGRADED) if _node_tier(n) is not None else _TIER_UNGRADED]
                           for n in nodes]
            import matplotlib.patches as mpatches
            for i, row_c in enumerate(tier_colors):
                ax_tier.add_patch(mpatches.Rectangle(
                    (0, i - 0.5), 1, 1, color=row_c[0]))
            ax_tier.set_xlim(0, 1)
            # row 0 at the TOP, like the heatmap (its y axis is inverted); the old (-0.5, n-0.5) order drew the
            # tier colours bottom-up, i.e. reversed relative to the taxon labels
            ax_tier.set_ylim(len(nodes) - 0.5, -0.5)
            # re-assert the label ticks after _ax_style / set_ylim, keep the tier colour of each label
            ax_tier.set_yticks(range(len(n_names)))
            ax_tier.set_yticklabels(n_names, fontsize=fs - 1)
            ax_tier.tick_params(axis="y", length=0, pad=3)
            for lbl, node in zip(ax_tier.get_yticklabels(), nodes):
                t = _node_tier(node)
                lbl.set_color(_TIER_COLORS.get(t, "#e6edf3") if t is not None else "#e6edf3")
            ax_tier.set_xticks([])
            # "Tier" caption ABOVE the strip (title slot): it cannot meet the taxon labels, which lie inside the
            # strip's vertical extent
            ax_tier.set_title("Tier", fontsize=fs - 2, pad=3)
            for spine in ax_tier.spines.values():
                spine.set_visible(False)

    def _render_stacked_bar(self, nodes, samples, sample_colors) -> None:
        import numpy as np
        max_t = getattr(self, "_sb_max", None)
        max_t = max_t.value() if max_t else 15
        proportional = getattr(self, "_sb_norm", None)
        proportional = proportional.isChecked() if proportional else False

        # Global options
        show_legend = getattr(self, '_global_show_legend', True)
        show_support = getattr(self, '_global_show_support', True)
        fs = getattr(self, '_global_font_size', 9)
        global_scale = getattr(self, '_global_scale', 'Linear')

        # AN1: keep the TOP max_t taxa by reads over the ticked samples (not the first max_t in list order); the
        # remaining taxa form an "Other" band so the stack total and the Proportional option stay correct.
        all_nodes = _drop_virtual_nodes(nodes)
        all_names, all_mat = self._mat(all_nodes, samples)
        order = _top_n_order(all_mat, max_t)
        disp_nodes = [all_nodes[i] for i in order]
        names = [all_names[i] for i in order]
        data = all_mat[order].astype(float)
        n_other = len(all_nodes) - len(order)
        if n_other > 0:
            other = all_mat.astype(float).sum(axis=0) - data.sum(axis=0)
            data = np.vstack([data, other[None, :]])
        if proportional:
            col_sum = all_mat.astype(float).sum(axis=0, keepdims=True)
            col_sum[col_sum == 0] = 1
            data = data / col_sum * 100

        ax = self._fig.add_subplot(111)
        self._ax_style(ax)

        # Apply global scale if not proportional
        if not proportional:
            if global_scale == 'Log':
                ax.set_yscale('log')
            elif global_scale == 'Sqrt':
                data = np.sqrt(data)

        bottoms = [0.0] * len(samples)
        x = list(range(len(samples)))
        for i, (name, node) in enumerate(zip(names, disp_nodes)):
            color = self._taxa_color_for(node, i, categorical=True)
            t = _node_tier(node)
            row = [data[i, j] for j in range(len(samples))]
            if show_support and t is not None:
                tier_lbl = f" {_TIER_SHAPES.get(t, '')}T{t}"
            else:
                tier_lbl = ""
            ax.bar(x, row, bottom=bottoms, label=f"{name[:22]}{tier_lbl}",
                   color=color, edgecolor="#0d1220", linewidth=0.3, alpha=0.88)
            bottoms = [bottoms[j] + row[j] for j in range(len(samples))]
        if n_other > 0:
            row = [data[len(disp_nodes), j] for j in range(len(samples))]
            ax.bar(x, row, bottom=bottoms, label=f"Other ({n_other} taxa)",
                   color="#8a96a3", edgecolor="#0d1220", linewidth=0.3, alpha=0.88)
            names = list(names) + [f"Other ({n_other} taxa)"]
        ax.set_xticks(x)
        ax.set_xticklabels(samples, rotation=30, ha="right", fontsize=fs - 1)
        ylabel = "%" if proportional else ("sqrt(Reads)" if global_scale == 'Sqrt' and not proportional else "Reads")
        ax.set_ylabel(ylabel)
        ax.set_title("Taxonomic composition — stacked bar")
        if show_legend and len(names) <= 20:
            ax.legend(loc="upper right", fontsize=max(5, fs - 3), framealpha=0.3,
                      facecolor="#1c2536", edgecolor="#2c3a4a")

    def _render_bubble(self, nodes, samples, sample_colors) -> None:
        import numpy as np
        from ..authenticity_spokes import tier_rank
        log_sc = getattr(self, "_bb_log", None)
        log_sc = log_sc.isChecked() if log_sc else False
        by_tier = getattr(self, "_bb_color_tier", None)
        by_tier = by_tier.isChecked() if by_tier else True

        # Global options
        show_legend = getattr(self, '_global_show_legend', True)
        show_support = getattr(self, '_global_show_support', True)
        fs = getattr(self, '_global_font_size', 9)
        global_scale = getattr(self, '_global_scale', 'Linear')

        nodes = _drop_virtual_nodes(nodes)
        names, mat = self._mat(nodes, samples)
        data = mat.astype(float)
        if log_sc or global_scale == 'Log':
            data = np.log1p(data)
        elif global_scale == 'Sqrt':
            data = np.sqrt(data)

        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        vmax = data.max() or 1
        use_palette = (self._active_palette != "Tier (evidence)"
                       or bool(self._taxa_colors))
        col_list = list(sample_colors.values())
        for i, (name, node) in enumerate(zip(names, nodes)):
            t = _node_tier(node)
            if use_palette:
                node_color = self._taxa_color_for(node, i)
            elif by_tier and show_support and t is not None:
                node_color = _TIER_COLORS.get(t, _TIER_UNGRADED)
            else:
                node_color = None
            for j, sid in enumerate(samples):
                v = data[i, j]
                if v > 0:
                    size = (v / vmax) ** 0.5 * 800
                    c = node_color if node_color else col_list[j % len(col_list)]
                    ax.scatter(j, i, s=size, color=c, alpha=0.65,
                               edgecolors="#0d1220", linewidths=0.5)
        n_names = [nm[:30] for nm in names]
        ax.set_yticks(range(len(n_names)))
        ytlbls = ax.set_yticklabels(n_names, fontsize=fs - 1)
        for lbl, node in zip(ytlbls, nodes):
            t = _node_tier(node)
            lbl.set_color(_TIER_COLORS.get(t, "#e6edf3") if t is not None else "#e6edf3")
        ax.set_xticks(range(len(samples)))
        ax.set_xticklabels(samples, rotation=30, ha="right", fontsize=fs - 1)
        ax.set_xlim(-0.5, len(samples) - 0.5)
        ax.set_ylim(-0.5, len(nodes) - 0.5)
        ax.set_title("Bubble plot — read counts")
        ax.grid(True, alpha=0.12)
        self._overlay_cells(ax, nodes, samples, mat, y_down=False)
        if by_tier and show_support and show_legend:
            for tier, col in sorted(_TIER_COLORS.items(), key=lambda kv: tier_rank(kv[0])):
                ax.scatter([], [], c=col, label=f"{_TIER_SHAPES[tier]} T{tier}", s=30)
            ax.legend(fontsize=max(5, fs - 2), framealpha=0.25, facecolor="#1c2536", edgecolor="#2c3a4a")

    def _bar_display_nodes(self, nodes, samples, sort_mode: str) -> list:
        """The (at most 40) taxa the Bar Chart draws, in drawing order. Shared by the viewer and the R export so that the
        palette colour of bar k (= display position k) is the same in both."""
        if sort_mode == "By reads":
            disp_nodes = sorted(nodes, key=lambda n: self._reads(n, samples), reverse=True)
        elif sort_mode == "Alphabetical":
            disp_nodes = sorted(nodes, key=lambda n: (n.get("name") or ""))
        else:
            disp_nodes = list(nodes)  # list order
        return disp_nodes[:40]

    def _render_bar(self, nodes, samples, sample_colors) -> None:
        from ..authenticity_spokes import tier_rank
        log_sc = getattr(self, "_bar_log", None)
        log_sc = log_sc.isChecked() if log_sc else False
        color_mode = getattr(self, "_bar_color", None)
        color_mode = color_mode.currentText() if color_mode else "By tier"
        sort_mode = getattr(self, "_bar_sort", None)
        sort_mode = sort_mode.currentText() if sort_mode else "List order"

        # Global options
        show_legend = getattr(self, '_global_show_legend', True)
        show_labels = getattr(self, '_global_show_labels', True)
        show_support = getattr(self, '_global_show_support', True)
        fs = getattr(self, '_global_font_size', 9)
        global_scale = getattr(self, '_global_scale', 'Linear')

        # W172: reads of the TICKED samples (not the all-sample total with blanks); virtual read-fate rows are not taxa
        nodes = _drop_virtual_nodes(nodes)
        if not nodes:
            return
        disp_nodes = self._bar_display_nodes(nodes, samples, sort_mode)
        names = [_node_label(n) for n in disp_nodes]
        reads = [self._reads(n, samples) for n in disp_nodes]

        # Apply sqrt transform if global scale is Sqrt
        disp_reads = reads
        if not log_sc and global_scale == 'Sqrt':
            disp_reads = [math.sqrt(max(r, 0)) for r in reads]

        ax = self._fig.add_subplot(111)
        self._ax_style(ax)

        use_palette = (self._active_palette != "Tier (evidence)" or bool(self._taxa_colors))
        if use_palette:
            colors = [self._taxa_color_for(n, i) for i, n in enumerate(disp_nodes)]
        elif color_mode == "By tier":
            colors = [_TIER_COLORS.get(_node_tier(n), _TIER_UNGRADED) if _node_tier(n) is not None else _TIER_UNGRADED
                      for n in disp_nodes]
        else:
            max_r = max(reads) if reads else 1
            span = math.log10(max(max_r, 1))      # AN5: 0 when every bar has <= 1 read (no ZeroDivisionError)
            colors = [_COUNT_CMAP_COLORS[
                          min(int(math.log10(max(r, 1)) / span * (len(_COUNT_CMAP_COLORS) - 1)) if span > 0 else 0,
                              len(_COUNT_CMAP_COLORS) - 1)]
                      for r in reads]

        y = list(range(len(names)))
        # Add tier badge to label
        labels = []
        for n, nm in zip(disp_nodes, names):
            t = _node_tier(n)
            badge = (f" {_TIER_SHAPES.get(t,'')}T{t}" if t is not None else "") if show_support else ""
            d = _node_damage_selected(n, samples, self._reads_mode)
            dmg = f"  d={d:.2f}" if d > 0 else ""
            labels.append(f"{nm[:30]}{badge}{dmg}")

        bars = ax.barh(y, disp_reads, color=colors, edgecolor="#0d1220", linewidth=0.3)
        if log_sc and any(r > 0 for r in reads):
            ax.set_xscale("log")
        elif not log_sc and global_scale == 'Log' and any(r > 0 for r in reads):
            ax.set_xscale("log")
        ax.set_yticks(y)
        ytlbls = ax.set_yticklabels(labels, fontsize=fs - 2)
        for lbl, node in zip(ytlbls, disp_nodes):
            t = _node_tier(node)
            lbl.set_color(_TIER_COLORS.get(t, "#e6edf3") if t is not None else "#e6edf3")
        xlabel = "sqrt(Reads)" if (not log_sc and global_scale == 'Sqrt') else "Reads"
        ax.set_xlabel(xlabel)
        ax.set_title("Read counts per taxon")
        ax.invert_yaxis()
        ax.grid(axis="x", alpha=0.2)
        self._overlay_rows(ax, disp_nodes)
        if show_labels and any(r > 0 for r in reads):
            for bar, r in zip(bars, reads):
                w = bar.get_width()
                if w > 0:
                    ax.text(w, bar.get_y() + bar.get_height() / 2,
                            f" {r:,}", va="center", fontsize=max(4, fs - 3),
                            color="#e6edf3", alpha=0.8)
        if show_legend and color_mode == "By tier":
            # (W172: Patch handles: the empty barh() legend entries all came out in the default blue, not the tier colour)
            from matplotlib.patches import Patch
            handles = [Patch(facecolor=col, edgecolor="#0d1220",
                             label=f"{_TIER_SHAPES[tier]} {_TIER_LABELS[tier]}" if show_support else _TIER_LABELS[tier])
                       for tier, col in sorted(_TIER_COLORS.items(), key=lambda kv: tier_rank(kv[0]))]
            ax.legend(handles=handles, fontsize=max(5, fs - 2), framealpha=0.25, facecolor="#1c2536",
                      edgecolor="#2c3a4a", loc="lower right")

    def _render_pie(self, nodes, samples, sample_colors) -> None:
        sid = None
        max_slices = 12
        if getattr(self, "_pie_sample", None) is not None and getattr(self, "_pie_max", None) is not None:
            sid = self._pie_sample.currentData()
            max_slices = self._pie_max.value()

        nodes = _drop_virtual_nodes(nodes)
        names = [_node_label(n) for n in nodes]
        if sid and sid != "__all__" and sid in samples:
            counts = [_node_by_sample(n, samples, self._reads_mode).get(sid, 0) for n in nodes]
        else:
            counts = [self._reads(n, samples) for n in nodes]   # the ticked samples only (was: every sample + blanks)

        idx_of = {id(n): i for i, n in enumerate(nodes)}
        pairs = [(nm, cnt, node) for nm, cnt, node in zip(names, counts, nodes) if cnt > 0]
        if not pairs:
            return
        pairs.sort(key=lambda x: x[1], reverse=True)
        if len(pairs) > max_slices:
            top = pairs[:max_slices - 1]
            other_cnt = sum(c for _, c, _ in pairs[max_slices - 1:])
            top.append(("Other", other_cnt, None))
            pairs = top

        labels = [f"{_TIER_SHAPES.get(_node_tier(nd), '')}{p[:24]}" if nd else p[:24]
                  for p, _, nd in pairs]
        values = [c for _, c, _ in pairs]
        # colour by the taxon's position in the ticked list (not its slice rank) so Pie and the R export agree
        colors = [
            self._taxa_color_for(nd, idx_of[id(nd)], categorical=True) if nd else _COUNT_CMAP_COLORS[i % len(_COUNT_CMAP_COLORS)]
            for i, (_, _, nd) in enumerate(pairs)
        ]

        ax = self._fig.add_subplot(111)
        ax.set_facecolor("#0d1220")
        wedges, texts, autotexts = ax.pie(
            values, labels=None, colors=colors, autopct="%1.1f%%",
            startangle=90, pctdistance=0.75,
            wedgeprops=dict(linewidth=0.5, edgecolor="#0d1220"),
        )
        for at in autotexts:
            at.set_color("white")
            at.set_fontsize(7)
        ax.legend(wedges, labels, loc="center left", bbox_to_anchor=(1, 0.5),
                  fontsize=7, framealpha=0.2, facecolor="#1c2536", edgecolor="#2c3a4a")
        title = (f"Composition — {sid}" if sid and sid != "__all__" and sid in samples
                 else "Composition (ticked samples merged)")
        ax.set_title(title, fontsize=10, color="#e6edf3")

    def _render_rank_abundance(self, nodes, samples, sample_colors) -> None:
        log_y = getattr(self, "_ra_log", None)
        log_y = log_y.isChecked() if log_y else True

        # Global options
        fs = getattr(self, '_global_font_size', 9)
        global_scale = getattr(self, '_global_scale', 'Linear')

        reads_all = sorted([self._reads(n, samples) for n in _drop_virtual_nodes(nodes)], reverse=True)
        reads_all = [r for r in reads_all if r > 0]
        if not reads_all:
            return
        ranks = list(range(1, len(reads_all) + 1))

        # Apply sqrt transform if requested via global scale
        disp_reads = reads_all
        if not log_y and global_scale == 'Sqrt':
            disp_reads = [math.sqrt(r) for r in reads_all]

        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        ax.plot(ranks, disp_reads, "o-", color="#3498e0",
                markersize=3, linewidth=1.2, alpha=0.85)
        ax.set_xscale("log")
        if log_y or global_scale == 'Log':
            ax.set_yscale("log")
        ax.set_xlabel("Rank")
        ylabel = "sqrt(Reads)" if (not log_y and global_scale == 'Sqrt') else "Reads"
        ax.set_ylabel(ylabel)
        ax.set_title("Rank-abundance (Whittaker) plot")
        ax.grid(True, alpha=0.15, which="both")

    def _render_pcoa(self, nodes, samples, sample_colors) -> None:
        if len(samples) < 3:
            ax = self._fig.add_subplot(111)
            self._ax_style(ax)
            ax.text(0.5, 0.5, "PCoA requires ≥ 3 samples",
                    ha="center", va="center", transform=ax.transAxes, color="#7890a0")
            ax.set_axis_off()
            return
        nodes = _drop_virtual_nodes(nodes)
        _, mat = self._mat(nodes, samples)
        dist_name = getattr(self, "_pcoa_dist", None)
        dist_name = dist_name.currentText() if dist_name else "Bray-Curtis"
        show_lbl_opt = getattr(self, "_pcoa_labels", None)
        show_lbl_opt = show_lbl_opt.isChecked() if show_lbl_opt else True

        # Global options
        show_labels = getattr(self, '_global_show_labels', True)
        show_legend = getattr(self, '_global_show_legend', True)
        fs = getattr(self, '_global_font_size', 9)

        show_lbl = show_lbl_opt and show_labels
        D = _bray_curtis(mat) if dist_name == "Bray-Curtis" else _jaccard(mat)
        try:
            coords, var_exp = _pcoa(D)
        except Exception:
            return
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        col_list = list(sample_colors.values())
        pc1 = coords[:, 0] if coords.shape[1] > 0 else [0] * len(samples)
        pc2 = coords[:, 1] if coords.shape[1] > 1 else [0] * len(samples)
        for i, sid in enumerate(samples):
            ax.scatter(pc1[i], pc2[i], s=90, color=col_list[i % len(col_list)],
                       edgecolors="#0d1220", linewidths=0.8, zorder=3,
                       label=sid if show_legend else None)
            if show_lbl:
                ax.annotate(sid, (pc1[i], pc2[i]), textcoords="offset points",
                            xytext=(5, 5), fontsize=fs - 2, color="#e6edf3")
        v1 = var_exp[0] * 100 if len(var_exp) > 0 else 0
        v2 = var_exp[1] * 100 if len(var_exp) > 1 else 0
        ax.set_xlabel(f"PC1 ({v1:.1f}%)")
        ax.set_ylabel(f"PC2 ({v2:.1f}%)")
        ax.set_title(f"PCoA — {dist_name}")
        ax.axhline(0, color="#2c3a4a", linewidth=0.7)
        ax.axvline(0, color="#2c3a4a", linewidth=0.7)
        ax.grid(True, alpha=0.1)
        if show_legend:
            ax.legend(fontsize=max(5, fs - 2), framealpha=0.25, facecolor="#1c2536", edgecolor="#2c3a4a")

    def _render_pca(self, nodes, samples, sample_colors) -> None:
        import numpy as np
        if len(samples) < 2:
            ax = self._fig.add_subplot(111)
            self._ax_style(ax)
            ax.text(0.5, 0.5, "PCA requires ≥ 2 samples",
                    ha="center", va="center", transform=ax.transAxes, color="#7890a0")
            ax.set_axis_off()
            return
        show_lbl_opt = getattr(self, "_pca_labels", None)
        show_lbl_opt = show_lbl_opt.isChecked() if show_lbl_opt else True

        # Global options
        show_labels = getattr(self, '_global_show_labels', True)
        show_legend = getattr(self, '_global_show_legend', True)
        fs = getattr(self, '_global_font_size', 9)

        show_lbl = show_lbl_opt and show_labels
        _, mat = self._mat(_drop_virtual_nodes(nodes), samples)
        X = mat.T.astype(float)
        X -= X.mean(axis=0)
        col_std = X.std(axis=0, ddof=1)   # sample sd (n-1): the same convention as sd() in the exported R script
        col_std[col_std == 0] = 1
        X /= col_std
        U, S, Vt = np.linalg.svd(X, full_matrices=False)
        var_exp = (S ** 2) / max((S ** 2).sum(), 1e-12)
        # AN2: plot the PC SCORES (U*S), not U: unit-norm U distorts the geometry (every axis the same length)
        scores = U * S
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        col_list = list(sample_colors.values())
        for i, sid in enumerate(samples):
            u0 = scores[i, 0] if scores.shape[1] > 0 else 0
            u1 = scores[i, 1] if scores.shape[1] > 1 else 0
            ax.scatter(u0, u1, s=90, color=col_list[i % len(col_list)],
                       edgecolors="#0d1220", linewidths=0.8, zorder=3,
                       label=sid if show_legend else None)
            if show_lbl:
                ax.annotate(sid, (u0, u1), textcoords="offset points",
                            xytext=(5, 5), fontsize=fs - 2, color="#e6edf3")
        v1 = var_exp[0] * 100 if len(var_exp) > 0 else 0
        v2 = var_exp[1] * 100 if len(var_exp) > 1 else 0
        ax.set_xlabel(f"PC1 ({v1:.1f}%)")
        ax.set_ylabel(f"PC2 ({v2:.1f}%)")
        ax.set_title("PCA — taxa × samples matrix")
        ax.axhline(0, color="#2c3a4a", linewidth=0.7)
        ax.axvline(0, color="#2c3a4a", linewidth=0.7)
        ax.grid(True, alpha=0.1)
        if show_legend:
            ax.legend(fontsize=max(5, fs - 2), framealpha=0.25, facecolor="#1c2536", edgecolor="#2c3a4a")

    def _render_alpha(self, nodes, samples, sample_colors) -> None:
        metric_name = getattr(self, "_alpha_metric", None)
        metric_name = metric_name.currentText() if metric_name else "Shannon H′"

        # Global options
        show_labels = getattr(self, '_global_show_labels', True)
        show_legend = getattr(self, '_global_show_legend', True)
        fs = getattr(self, '_global_font_size', 9)
        global_scale = getattr(self, '_global_scale', 'Linear')

        _, mat = self._mat(_drop_virtual_nodes(nodes), samples)
        metric_fn = {
            "Shannon H′": _shannon,
            "Simpson 1-D": _simpson,
            "Chao1": _chao1,
            "Observed": lambda col: float((col > 0).sum()),
        }.get(metric_name, _shannon)
        values = [metric_fn(mat[:, j]) for j in range(len(samples))]
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        col_list = list(sample_colors.values())
        x = list(range(len(samples)))
        # W172: an undefined value (a sample with no reads: Simpson / Shannon are NaN) is not drawn as a bar
        plot_vals = [0.0 if math.isnan(v) else v for v in values]
        bars = ax.bar(x, plot_vals, color=col_list, edgecolor="#0d1220", linewidth=0.4)
        if global_scale == 'Log':
            ax.set_yscale('log')
        ax.set_xticks(x)
        ax.set_xticklabels(samples, rotation=30, ha="right", fontsize=fs - 1)
        ax.set_ylabel(metric_name)
        ax.set_title(f"Alpha diversity — {metric_name}")
        ax.grid(axis="y", alpha=0.2)
        for bar, val in zip(bars, values):
            if math.isnan(val):
                ax.text(bar.get_x() + bar.get_width() / 2, 0, "no reads", ha="center", va="bottom",
                        fontsize=max(5, fs - 2), color="#7890a0")
            elif show_labels:
                ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height(),
                        _fmt2(val), ha="center", va="bottom", fontsize=max(5, fs - 2),
                        color="#e6edf3")

    def _render_rarefaction(self, nodes, samples, sample_colors) -> None:
        import numpy as np
        steps = getattr(self, "_rare_steps", None)
        steps = steps.value() if steps else 20

        # Global options
        show_legend = getattr(self, '_global_show_legend', True)
        fs = getattr(self, '_global_font_size', 9)
        global_scale = getattr(self, '_global_scale', 'Linear')

        _, mat = self._mat(_drop_virtual_nodes(nodes), samples)
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        col_list = list(sample_colors.values())
        for j, sid in enumerate(samples):
            col = mat[:, j]
            # analytic Hurlbert expectation (deterministic, monotone, instant): no per-read pool, no random draws
            depths, richness = _rarefaction_expected(col, steps=steps)
            ax.plot(depths, richness, "-o", color=col_list[j % len(col_list)],
                    markersize=3, linewidth=1.2, label=sid, alpha=0.85)
        if global_scale == 'Log':
            ax.set_yscale('log')
        ax.set_xlabel("Sequencing depth (reads)")
        ax.set_ylabel("Expected taxa (analytic rarefaction)")
        ax.set_title("Rarefaction curves")
        if show_legend:
            ax.legend(fontsize=max(5, fs - 2), framealpha=0.25, facecolor="#1c2536", edgecolor="#2c3a4a")
        ax.grid(True, alpha=0.15)

    def _render_sample_corr(self, nodes, samples, sample_colors) -> None:
        import numpy as np
        method = getattr(self, "_corr_method", None)
        method = method.currentText() if method else "Pearson"
        show_v = getattr(self, "_corr_annot", None)
        show_v = show_v.isChecked() if show_v else True
        _, mat = self._mat(_drop_virtual_nodes(nodes), samples)
        n = len(samples)
        R = [[0.0] * n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                xi = mat[:, i].astype(float)
                xj = mat[:, j].astype(float)
                if method == "Spearman":
                    from scipy.stats import spearmanr
                    r_val, _ = spearmanr(xi, xj)
                    # AN5: an undefined r (a constant column) stays NaN (R's cor() gives NA), also on the diagonal
                    R[i][j] = float(r_val) if not math.isnan(float(r_val)) else float("nan")
                else:
                    sx, sy = xi.std(), xj.std()
                    R[i][j] = float(np.corrcoef(xi, xj)[0, 1]) if (sx > 0 and sy > 0) else float("nan")
        import numpy as np
        R_arr = np.array(R)
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        import matplotlib.colors as mc
        cmap = mc.LinearSegmentedColormap.from_list("corr", ["#e03838", "#1c2536", "#50b840"])
        from ..figure_export import vector_matrix
        im = vector_matrix(ax, R_arr, cmap=cmap, vmin=-1, vmax=1)  # vector cells (no bitmap)
        self._fig.colorbar(im, ax=ax, shrink=0.7, label="r")
        # Global options
        show_labels = getattr(self, '_global_show_labels', True)
        fs = getattr(self, '_global_font_size', 9)

        ax.set_xticks(range(n))
        ax.set_yticks(range(n))
        ax.set_xticklabels([heatmap_label(s_, 24) for s_ in samples], rotation=35, ha="right", fontsize=fs - 1)
        ax.set_yticklabels([heatmap_label(s_, 24) for s_ in samples], fontsize=fs - 1)
        ax.set_title(f"{method} correlation — samples")
        if show_v and show_labels and n <= 12:
            for i in range(n):
                for j in range(n):
                    if np.isnan(R_arr[i, j]):
                        ax.text(j, i, "n/a", ha="center", va="center", gid="on_cell",
                                fontsize=max(4, fs - 3), color="#7890a0")
                        continue
                    ax.text(j, i, _fmt2(R_arr[i, j]), ha="center", va="center", gid="on_cell",
                            fontsize=max(4, fs - 3), color=_cell_text_color(im, R_arr[i, j]))

    def _render_scatter(self, nodes, samples, sample_colors) -> None:
        from ..authenticity_spokes import tier_rank
        x_met = getattr(self, "_sc_x", None)
        x_met = x_met.currentText() if x_met else "reads"
        y_met = getattr(self, "_sc_y", None)
        y_met = y_met.currentText() if y_met else "damage"
        color_mode = getattr(self, "_sc_color", None)
        color_mode = color_mode.currentText() if color_mode else "Colour by tier"
        show_lbl = getattr(self, "_sc_labels", None)
        show_lbl = show_lbl.isChecked() if show_lbl else False

        mode = self._reads_mode

        def _get(node, metric):
            # W172: every metric is taken over the TICKED samples (reads-weighted), exactly as the CSV / R export do
            if metric == "reads":   return float(_node_reads_selected(node, samples, mode))
            if metric == "damage":  return _node_damage_selected(node, samples, mode)
            if metric == "breadth": return _node_breadth_selected(node, samples, mode)
            if metric == "posterior": return _node_posterior_selected(node, samples, mode)
            t = _node_tier(node)
            return float(t) if t is not None else float("nan")

        # taxa with no reads in the ticked samples are not plotted (they would sit at 0 on every axis)
        nodes = [n for n in _drop_virtual_nodes(nodes) if _node_reads_selected(n, samples, mode) > 0]
        if not nodes:
            return
        xs = [_get(n, x_met) for n in nodes]
        ys = [_get(n, y_met) for n in nodes]
        names = [_node_label(n) for n in nodes]

        ax = self._fig.add_subplot(111)
        self._ax_style(ax)

        if color_mode == "Colour by tier":
            colors = [_TIER_COLORS.get(_node_tier(n), _TIER_UNGRADED) if _node_tier(n) is not None else _TIER_UNGRADED
                      for n in nodes]
        else:
            reads_all = [_node_reads_selected(n, samples, mode) for n in nodes]
            max_r = max(reads_all) or 1
            colors = [_COUNT_CMAP_COLORS[min(int(r / max_r * (len(_COUNT_CMAP_COLORS) - 1)),
                                             len(_COUNT_CMAP_COLORS) - 1)]
                      for r in reads_all]

        # Global options
        show_legend = getattr(self, '_global_show_legend', True)
        show_support = getattr(self, '_global_show_support', True)
        gl_show_labels = getattr(self, '_global_show_labels', True)
        fs = getattr(self, '_global_font_size', 9)

        ax.scatter(xs, ys, c=colors, s=45, alpha=0.75,
                   edgecolors="#0d1220", linewidths=0.5)
        if show_lbl or gl_show_labels:
            for xi, yi, nm in zip(xs, ys, names):
                ax.annotate(nm[:20], (xi, yi), textcoords="offset points",
                            xytext=(4, 3), fontsize=max(4, fs - 3), color="#c0ccd8", alpha=0.8)
        _axis = {"reads": "Reads (ticked samples)", "damage": "Mean per-read damage score (diluted)",
                 "breadth": "Breadth of coverage (best reference)", "tier": "Evidence tier",
                 "posterior": "Mean posterior (not the probability the call is correct)"}
        ax.set_xlabel(_axis.get(x_met, x_met.capitalize()))
        ax.set_ylabel(_axis.get(y_met, y_met.capitalize()))
        ax.set_title(f"Scatter: {x_met} vs {y_met}")
        ax.grid(True, alpha=0.12)
        if show_legend and color_mode == "Colour by tier":
            for tier, col in sorted(_TIER_COLORS.items(), key=lambda kv: tier_rank(kv[0])):
                label = f"{_TIER_SHAPES[tier]} T{tier}" if show_support else f"T{tier}"
                ax.scatter([], [], c=col, label=label, s=25)
            ax.legend(fontsize=max(5, fs - 2), framealpha=0.25, facecolor="#1c2536", edgecolor="#2c3a4a")

    def _render_box_violin(self, nodes, samples, sample_colors) -> None:
        import numpy as np
        plot_type = getattr(self, "_box_type", None)
        plot_type = plot_type.currentText() if plot_type else "Box"
        metric = getattr(self, "_box_metric", None)
        metric = metric.currentText() if metric else "reads"
        nodes = _drop_virtual_nodes(nodes)
        _, mat = self._mat(nodes, samples)
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        col_list = list(sample_colors.values())
        data_cols = []
        for j, sid in enumerate(samples):
            if metric in ("damage", "breadth"):
                # W172: each sample's OWN value, for the taxa that have reads in that sample (a 0 is data). It used to
                # be the one taxon-level vector repeated in every sample, so every box was identical.
                key_fn = ((lambda sm: float(sm.get("mean_damage_score") or 0)) if metric == "damage" else
                          (lambda sm: float(sm.get("best_reference_breadth") or sm.get("breadth_of_coverage") or 0)))
                col = np.array([key_fn(((n.get("metrics") or {}).get("by_sample") or {}).get(sid) or {})
                                for i, n in enumerate(nodes) if mat[i, j] > 0], dtype=float)
            else:
                col = mat[:, j].astype(float)
                col = col[col > 0]
            data_cols.append(col)
        positions = list(range(1, len(samples) + 1))
        drawn = [i for i, c in enumerate(data_cols) if len(c) > 0]
        if not drawn:
            return
        d_cols = [data_cols[i] for i in drawn]
        d_pos = [positions[i] for i in drawn]
        if plot_type == "Violin":
            parts = ax.violinplot(d_cols, positions=d_pos, showmedians=True)
            for k, pc in enumerate(parts.get("bodies", [])):
                pc.set_facecolor(col_list[drawn[k] % len(col_list)])
                pc.set_alpha(0.65)
        else:
            bp = ax.boxplot(d_cols, positions=d_pos, patch_artist=True,
                            medianprops=dict(color="#e6edf3"),
                            whiskerprops=dict(color="#7890a0"),
                            capprops=dict(color="#7890a0"),
                            flierprops=dict(color="#7890a0", markersize=3))
            for k, patch in enumerate(bp["boxes"]):
                patch.set_facecolor(col_list[drawn[k] % len(col_list)])
                patch.set_alpha(0.7)
        # Global options
        fs = getattr(self, '_global_font_size', 9)
        global_scale = getattr(self, '_global_scale', 'Linear')

        if global_scale == 'Log':
            ax.set_yscale('log')
        ax.set_xticks(positions)
        ax.set_xticklabels(samples, rotation=30, ha="right", fontsize=fs - 1)
        ax.set_ylabel({"reads": "Reads per taxon", "damage": "Mean per-read damage score (diluted)",
                       "breadth": "Breadth of coverage (best reference)"}.get(metric, metric.capitalize()))
        ax.set_title(f"{plot_type} — {metric} distribution per sample")
        ax.grid(axis="y", alpha=0.15)

    def _render_dmg_reads(self, nodes, samples, sample_colors) -> None:
        from ..authenticity_spokes import tier_rank
        color_mode = getattr(self, "_dmr_color", None)
        color_mode = color_mode.currentText() if color_mode else "By tier"
        top_n = getattr(self, "_dmr_top", None)
        top_n = top_n.value() if top_n else 10

        # W172: real taxa only (the virtual read-fate rows were drawn at damage 0), with reads in the ticked samples
        mode = self._reads_mode
        nodes = [n for n in _drop_virtual_nodes(nodes) if _node_reads_selected(n, samples, mode) > 0]
        if not nodes:
            return
        xs = [_node_reads_selected(n, samples, mode) for n in nodes]
        ys = [_node_damage_selected(n, samples, mode) for n in nodes]
        names = [_node_label(n) for n in nodes]

        ax = self._fig.add_subplot(111)
        self._ax_style(ax)

        if color_mode == "By tier":
            colors = [_TIER_COLORS.get(_node_tier(n), _TIER_UNGRADED) if _node_tier(n) is not None else _TIER_UNGRADED
                      for n in nodes]
        else:
            # By damage — use damage colormap
            dmg_vals = ys
            max_d = max(dmg_vals) or 1
            d_cmap = self._damage_cmap()
            colors = [d_cmap(v / max_d) for v in dmg_vals]

        # Global options
        show_legend = getattr(self, '_global_show_legend', True)
        show_labels = getattr(self, '_global_show_labels', True)
        show_support = getattr(self, '_global_show_support', True)
        fs = getattr(self, '_global_font_size', 9)

        ax.scatter(xs, ys, c=colors, s=50, alpha=0.75,
                   edgecolors="#0d1220", linewidths=0.5)
        ax.set_xscale("symlog", linthresh=1)
        ax.set_xlabel("Reads (symlog)")
        ax.set_ylabel("Mean per-read damage score (diluted)")
        ax.set_title("Damage vs reads — authenticity fingerprint")
        # W172: the old fixed lines (0.05 "threshold", 0.15) had no source: no fixed value separates genuine aDNA from
        # modern DNA, and under -T 1 a genuine T1 taxon can sit at 0.085. The reference is the median of the plotted taxa.
        import numpy as _np
        med = float(_np.median(ys))
        ax.axhline(med, color="#7890a0", linewidth=0.8, linestyle="--", alpha=0.8,
                   label=f"median of plotted taxa ({med:.3f})")
        ax.grid(True, alpha=0.1)
        self._overlay_points(ax, nodes, xs, ys)
        if show_labels:
            ranked = sorted(zip(xs, ys, names), reverse=True)[:top_n]
            for x, y, nm in ranked:
                ax.annotate(nm[:20], (x, y), textcoords="offset points",
                            xytext=(4, 3), fontsize=max(4, fs - 3), color="#c0ccd8", alpha=0.85)
        if show_legend:
            if color_mode == "By tier" and show_support:
                for tier, col in sorted(_TIER_COLORS.items(), key=lambda kv: tier_rank(kv[0])):
                    ax.scatter([], [], c=col, label=f"{_TIER_SHAPES[tier]} {_TIER_LABELS[tier]}", s=25)
            ax.legend(fontsize=max(5, fs - 2), framealpha=0.25, facecolor="#1c2536",
                      edgecolor="#2c3a4a", loc="upper right")

    def _render_dmg_breadth(self, nodes, samples, sample_colors) -> None:
        from ..authenticity_spokes import tier_rank
        color_mode = getattr(self, "_dmb_color", None)
        color_mode = color_mode.currentText() if color_mode else "By tier"
        show_lbl = getattr(self, "_dmb_labels", None)
        show_lbl = show_lbl.isChecked() if show_lbl else True

        mode = self._reads_mode
        nodes = [n for n in _drop_virtual_nodes(nodes) if _node_reads_selected(n, samples, mode) > 0]
        if not nodes:
            return
        xs = [_node_breadth_selected(n, samples, mode) for n in nodes]
        ys = [_node_damage_selected(n, samples, mode) for n in nodes]
        names = [_node_label(n) for n in nodes]
        reads = [_node_reads_selected(n, samples, mode) for n in nodes]

        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        if color_mode == "By tier":
            colors = [_TIER_COLORS.get(_node_tier(n), _TIER_UNGRADED) if _node_tier(n) is not None else _TIER_UNGRADED
                      for n in nodes]
        else:
            dmg_vals = ys
            max_d = max(dmg_vals) or 1
            d_cmap = self._damage_cmap()
            colors = [d_cmap(v / max_d) for v in dmg_vals]
        # Global options
        show_legend = getattr(self, '_global_show_legend', True)
        gl_show_labels = getattr(self, '_global_show_labels', True)
        show_support = getattr(self, '_global_show_support', True)
        fs = getattr(self, '_global_font_size', 9)

        sizes = [max(10, min(200, math.sqrt(r + 1) * 3)) for r in reads]
        ax.scatter(xs, ys, c=colors, s=sizes, alpha=0.75,
                   edgecolors="#0d1220", linewidths=0.5)
        ax.set_xlabel("Breadth of coverage (best reference)")
        ax.set_ylabel("Mean per-read damage score (diluted)")
        ax.set_title("Damage vs breadth of coverage")
        ax.grid(True, alpha=0.1)
        self._overlay_points(ax, nodes, xs, ys)
        if show_lbl or gl_show_labels:
            ranked = sorted(zip(reads, xs, ys, names), reverse=True)[:10]
            for _, x, y, nm in ranked:
                ax.annotate(nm[:20], (x, y), textcoords="offset points",
                            xytext=(4, 3), fontsize=max(4, fs - 3), color="#c0ccd8", alpha=0.85)
        if show_legend and color_mode == "By tier":
            for tier, col in sorted(_TIER_COLORS.items(), key=lambda kv: tier_rank(kv[0])):
                label = f"{_TIER_SHAPES[tier]} {_TIER_LABELS[tier]}" if show_support else _TIER_LABELS[tier]
                ax.scatter([], [], c=col, label=label, s=25)
            ax.legend(fontsize=max(5, fs - 2), framealpha=0.25, facecolor="#1c2536", edgecolor="#2c3a4a")

    def _render_tier_summary(self, nodes, samples, sample_colors) -> None:
        from ..authenticity_spokes import tier_rank
        stacked = getattr(self, "_tier_stacked", None)
        stacked = stacked.isChecked() if stacked else False
        all_tiers = sorted(_TIER_COLORS.keys(), key=tier_rank)

        # Global options
        show_legend = getattr(self, '_global_show_legend', True)
        show_labels = getattr(self, '_global_show_labels', True)
        show_support = getattr(self, '_global_show_support', True)
        fs = getattr(self, '_global_font_size', 9)

        if stacked and len(samples) > 1:
            ax = self._fig.add_subplot(111)
            self._ax_style(ax)
            x = list(range(len(samples)))
            bottoms = [0.0] * len(samples)
            for tier in all_tiers:
                counts = []
                for sid in samples:
                    cnt = sum(1 for n in nodes
                              if _node_tier(n) == tier
                              and _node_by_sample(n, samples, self._reads_mode).get(sid, 0) > 0)
                    counts.append(cnt)
                tier_label = (f"{_TIER_SHAPES[tier]} {_TIER_LABELS[tier]}"
                              if show_support else _TIER_LABELS[tier])
                ax.bar(x, counts, bottom=bottoms,
                       label=tier_label,
                       color=_TIER_COLORS[tier], edgecolor="#0d1220", linewidth=0.3)
                bottoms = [bottoms[j] + counts[j] for j in range(len(samples))]
            ax.set_xticks(x)
            ax.set_xticklabels(samples, rotation=30, ha="right", fontsize=fs - 1)
            ax.set_ylabel("Number of taxa")
            ax.set_title("Evidence tier counts per sample")
            if show_legend:
                ax.legend(fontsize=max(5, fs - 2), framealpha=0.25, facecolor="#1c2536", edgecolor="#2c3a4a")
        else:
            tier_counts: Dict[int, int] = defaultdict(int)
            for n in nodes:
                if (n.get("metrics") or {}).get("by_sample") and self._reads(n, samples) <= 0:
                    continue   # no reads in the ticked samples: not a taxon of this view
                t = _node_tier(n)
                # Nodes with no tier data at all are excluded, not folded into
                # tier 0 ("Rejected") -- matches the stacked branch above,
                # which naturally excludes them via `_node_tier(n) == tier`
                # (None never equals any real tier 0-5).
                if t is not None:
                    tier_counts[t] += 1
            ax = self._fig.add_subplot(111)
            self._ax_style(ax)
            labels = [(f"{_TIER_SHAPES[t]} {_TIER_LABELS[t]}" if show_support else _TIER_LABELS[t])
                      for t in all_tiers]
            counts = [tier_counts.get(t, 0) for t in all_tiers]
            colors = [_TIER_COLORS[t] for t in all_tiers]
            bars = ax.bar(labels, counts, color=colors, edgecolor="#0d1220", linewidth=0.4)
            ax.set_ylabel("Number of taxa")
            ax.set_title("Evidence tier summary")
            ax.tick_params(axis="x", labelsize=fs - 2)
            if show_labels:
                for bar, cnt in zip(bars, counts):
                    if cnt > 0:
                        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height(),
                                str(cnt), ha="center", va="bottom", fontsize=max(5, fs - 1),
                                color="#e6edf3")

    def _render_sample_damage(self, nodes, samples, sample_colors) -> None:
        plot_type = getattr(self, "_sdmg_type", None)
        plot_type = plot_type.currentText() if plot_type else "Violin"
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        col_list = list(sample_colors.values())
        data_cols = []
        nodes = _drop_virtual_nodes(nodes)
        for sid in samples:
            # W172: every taxon that has reads in this sample, INCLUDING a damage score of 0 (a 0 is data; dropping the
            # zeros inflated the distribution); taxa absent from the sample are not counted
            vals = []
            for n in nodes:
                sm = ((n.get("metrics") or {}).get("by_sample") or {}).get(sid) or {}
                if _sample_reads(sm, self._reads_mode) > 0:
                    vals.append(float(sm.get("mean_damage_score") or 0))
            data_cols.append(vals)
        positions = list(range(1, len(samples) + 1))
        drawn = [i for i, c in enumerate(data_cols) if len(c) > 0]
        if not drawn:
            return
        d_cols = [data_cols[i] for i in drawn]
        d_pos = [positions[i] for i in drawn]
        if plot_type == "Violin":
            parts = ax.violinplot(d_cols, positions=d_pos, showmedians=True)
            for k, pc in enumerate(parts.get("bodies", [])):
                pc.set_facecolor(col_list[drawn[k] % len(col_list)])
                pc.set_alpha(0.65)
        else:
            bp = ax.boxplot(d_cols, positions=d_pos, patch_artist=True,
                            medianprops=dict(color="#e6edf3"),
                            whiskerprops=dict(color="#7890a0"),
                            capprops=dict(color="#7890a0"),
                            flierprops=dict(color="#7890a0", markersize=3))
            for k, patch in enumerate(bp["boxes"]):
                patch.set_facecolor(col_list[drawn[k] % len(col_list)])
                patch.set_alpha(0.7)
        # Global options
        show_legend = getattr(self, '_global_show_legend', True)
        fs = getattr(self, '_global_font_size', 9)
        global_scale = getattr(self, '_global_scale', 'Linear')

        if global_scale == 'Log':
            ax.set_yscale('log')
        ax.set_xticks(positions)
        ax.set_xticklabels(samples, rotation=30, ha="right", fontsize=fs - 1)
        ax.set_ylabel("Mean per-read damage score (diluted)")
        ax.set_title("Per-sample damage-score distribution")
        import numpy as _np
        med = float(_np.median(_np.concatenate([_np.asarray(c, dtype=float) for c in d_cols])))
        ax.axhline(med, color="#7890a0", linewidth=0.8, linestyle="--", alpha=0.8,
                   label=f"median over all plotted taxa ({med:.3f})")
        if show_legend:
            ax.legend(fontsize=max(5, fs - 2), framealpha=0.25, facecolor="#1c2536", edgecolor="#2c3a4a")
        ax.grid(axis="y", alpha=0.15)

    # ── Export ────────────────────────────────────────────────────────────────

    def _export(self, fmt: str) -> None:
        if fmt == "clip":
            self.copy_to_clipboard()
            return
        if fmt == "csv":
            self._export_csv()
            return
        if self._fig is None:
            return
        ext_filter = "PNG image (*.png)" if fmt == "png" else "SVG image (*.svg)"
        path, _ = QFileDialog.getSaveFileName(
            self, f"Export chart as {fmt.upper()}",
            f"fillet_{self._current_chart.lower().replace(' ', '_')}.{fmt}",
            ext_filter,
        )
        if path:
            # Throw-away figure on the export theme (white page by default; 'Export: Dark' option);
            # SVG keeps <text> (figure_export vector defaults); the on-screen chart is untouched.
            try:
                self._save_export(path, None, dpi=150)
            except NothingToPlotError as exc:
                self._tell_nothing_to_plot(exc)

    def _export_csv(self) -> None:
        import csv
        nodes, samples, _ = self._get_active()
        if not nodes or not samples:
            self._tell_nothing_to_plot(NothingToPlotError(self._nothing_reason(nodes, samples)))
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export data as CSV", "fillet_data.csv", "CSV (*.csv)",
        )
        if not path:
            return
        self._prepare_render(self._current_chart, nodes, samples)
        header, rows = _build_export_rows(nodes, samples, mode=self._reads_mode)
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(header)
            w.writerows(rows)
        try:    # AN3: a plain CSV has no room for a header, so the context goes in a sidecar next to it
            side = os.path.splitext(path)[0] + ".provenance.txt"
            with open(side, "w", encoding="utf-8") as f:
                f.write("Fillet Analysis CSV export -- " + os.path.basename(path) + "\n")
                f.write(f"Reads were counted: {self._reads_mode}\n")
                f.write("\n".join(self._provenance_lines() + self._export_context_lines(nodes, samples)) + "\n")
        except OSError:
            pass

    def _gather_chart_options(self) -> Dict[str, object]:
        """Read whichever per-chart UI controls are relevant to the CURRENTLY
        selected chart, the same defensive getattr pattern the _render_*
        methods already use, so the exported R script matches what's on
        screen (which sample the Pie chart is sliced to, which two metrics
        the Scatter plot compares, etc.)."""
        # W34: every widget read is guarded. The per-chart option widgets are rebuilt (and the old ones
        # deleteLater'd) whenever the chart changes, so a Python attribute can reference a deleted C++
        # object; reading it raises RuntimeError. A control that cannot be read falls back to its default.
        def _text(name, default):
            try:
                w = getattr(self, name, None)
                return w.currentText() if w is not None else default
            except (RuntimeError, AttributeError):
                return default

        def _checked(name, default):
            try:
                w = getattr(self, name, None)
                return w.isChecked() if w is not None else default
            except (RuntimeError, AttributeError):
                return default

        opts: Dict[str, object] = {}
        try:
            pie_sid = getattr(self, "_pie_sample", None)
            pie_sid = pie_sid.currentData() if pie_sid is not None else None
        except (RuntimeError, AttributeError):
            pie_sid = None
        try:
            ticked = set(self._sample_sel.get_active_samples())
        except Exception:
            ticked = None
        opts["pie_col"] = (f"reads_{pie_sid}" if pie_sid and pie_sid != "__all__"
                           and (ticked is None or pie_sid in ticked) else "reads_total_calc")
        opts["dist_method"] = "jaccard" if _text("_pcoa_dist", "Bray-Curtis") == "Jaccard" else "bray"
        opts["alpha_metric"] = _text("_alpha_metric", "Shannon H'").replace("′", "'")   # R expects ASCII
        opts["corr_method"] = "spearman" if _text("_corr_method", "Pearson") == "Spearman" else "pearson"
        opts["x_col"] = _R_METRIC_COL_MAP.get(_text("_sc_x", "reads"), "reads_total_calc")
        opts["y_col"] = _R_METRIC_COL_MAP.get(_text("_sc_y", "damage"), "damage")
        opts["box_type"] = _text("_box_type", "Box")
        box_metric = _text("_box_metric", "reads")
        opts["box_metric"] = box_metric if box_metric in ("reads", "damage", "breadth") else "reads"
        opts["stacked"] = _checked("_tier_stacked", False)
        opts["sdmg_type"] = _text("_sdmg_type", "Violin")
        # on-screen options that change what the chart shows (W34: carried into the script)
        opts["log_scale"] = _text("_hm_scale", "Linear") == "Log"
        opts["normalize"] = _checked("_hm_norm", False)
        opts["annotate"] = _checked("_hm_annot", False)
        opts["tier_strip"] = _checked("_hm_tier", True) and bool(getattr(self, "_global_show_support", True))

        def _value(name, default):
            try:
                w = getattr(self, name, None)
                return int(w.value()) if w is not None else default
            except (RuntimeError, AttributeError, TypeError, ValueError):
                return default

        opts["sb_max"] = _value("_sb_max", 15)
        opts["sb_prop"] = _checked("_sb_norm", False)
        opts["bb_tier"] = _checked("_bb_color_tier", True)
        opts["bb_log"] = _checked("_bb_log", False)
        opts["bar_sort"] = _text("_bar_sort", "List order")
        opts["bar_log"] = _checked("_bar_log", False)
        opts["pie_max"] = _value("_pie_max", 12)
        opts["ra_log"] = _checked("_ra_log", True)
        opts["global_scale"] = str(getattr(self, "_global_scale", "Linear") or "Linear")
        try:
            opts["font_size"] = int(getattr(self, "_global_font_size", 9))
        except (TypeError, ValueError):
            opts["font_size"] = 9
        opts["show_legend"] = bool(getattr(self, "_global_show_legend", True))
        return opts

    def _export_reproducible(self) -> None:
        """Export chart as ZIP: data.csv + plot.R (standalone R/ggplot2 script,
        no Fillet GUI needed) + README.txt. Every chart type gets a REAL
        chart-specific R snippet (previously this always emitted a Python
        script hardcoded to a horizontal stacked bar regardless of which
        chart was on screen, mislabelled with the actual chart's name)."""
        import io
        import zipfile
        nodes, samples, sample_colors = self._get_active()
        if not nodes or not samples:
            from qtpy.QtWidgets import QMessageBox
            QMessageBox.information(self, "Code Export", "No data selected to export.")
            return

        chart = self._current_chart
        path, _ = QFileDialog.getSaveFileName(
            self, "Export reproducible code as ZIP",
            f"fillet_{chart.replace(' ', '_').lower()}_code.zip",
            "ZIP archive (*.zip)",
        )
        if not path:
            return

        files = self._build_reproducible_bundle(chart, nodes, samples, sample_colors)
        with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for name, blob in files.items():
                zf.writestr(name, blob)

        from qtpy.QtWidgets import QMessageBox
        QMessageBox.information(self, "Code Export", f"Saved reproducible archive to:\n{path}")

    def set_evidence_state_provider(self, provider) -> None:
        """``provider()`` returns the toolbar's (max_tier, min_reads, basis); only used to RECORD it in exports."""
        self._evidence_state_provider = provider

    def _export_context_lines(self, nodes: List[dict], samples: List[str]) -> List[str]:
        """AN3: which tier filter / read filter / user-T6 marks / blank handling were in effect for an export
        (best effort, never raises)."""
        lines: List[str] = []
        try:
            prov = getattr(self, "_evidence_state_provider", None)
            state = prov() if prov is not None else None
            if state is not None:
                from .evidence_filter import is_active, summary_text
                mt, mr, bs = state
                txt = summary_text(mt, mr, bs)
                if is_active(mt, mr):
                    lines.append(f"Toolbar evidence filter: {txt} -- NOT applied to Analysis charts or this export "
                                 "(the Analysis panel lists every selected taxon).")
                else:
                    lines.append(f"Toolbar evidence filter: none ({txt}).")
            else:
                lines.append("Toolbar evidence filter: not recorded (the Analysis panel does not apply it).")
        except Exception:
            lines.append("Toolbar evidence filter: not recorded.")
        try:
            marked = [(n.get("taxid", ""), _node_label(n)) for n in _drop_virtual_nodes(nodes) if _is_user_t6(n)]
            if marked:
                lines.append("User T6 marks among the exported taxa (tier column = effective tier T6; user_t6 column = 1): "
                             + ", ".join(f"{nm} [{tid}]" for tid, nm in marked))
            else:
                lines.append("User T6 marks among the exported taxa: none (user_t6 column = 0 for every row).")
            n_all = sum(1 for n in self._all_nodes if _is_user_t6(n))
            lines.append(f"User T6 marks in the open file (all taxa): {n_all}")
        except Exception:
            pass
        try:
            blanks = sorted(self._blank_samples)
            ticked = list(samples)
            lines.append("Samples included (ticked): " + (", ".join(ticked) if ticked else "none"))
            unticked = [s for s in self._all_samples if s not in set(ticked)]
            lines.append("Samples left out (unticked): " + (", ".join(unticked) if unticked else "none"))
            if blanks:
                inc = [s for s in blanks if s in set(ticked)]
                lines.append("Blank / negative-control samples: " + ", ".join(blanks) + "; "
                             + ("INCLUDED in the exported numbers: " + ", ".join(inc) if inc else "excluded (unticked)"))
            else:
                lines.append("Blank / negative-control samples: none flagged in this file.")
        except Exception:
            pass
        return lines

    def _provenance_lines(self) -> List[str]:
        """Where the exported numbers come from (best effort, never raises)."""
        lines: List[str] = []
        db = getattr(self, "_export_db_path", None)
        try:
            lines.append(f"Source file: {db}" if db else "Source file: (not recorded)")
            if db:
                import sqlite3
                con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
                try:
                    params = {k: v for k, v in con.execute(
                        "SELECT param_key, param_value FROM pipeline_params WHERE stage='classify'")}
                finally:
                    con.close()
                for k in ("fillet_version", "composite_version", "min_composite_authenticity",
                          "min_composite_authenticity_v2", "min_composite_authenticity_v2_leaf",
                          "tier_scheme", "last_whole_read", "udg_treatment", "run_timestamp"):
                    if params.get(k) not in (None, ""):
                        lines.append(f"  classify {k}: {params[k]}")
        except Exception:
            pass
        return lines

    def _build_reproducible_bundle(self, chart: str, nodes: List[dict], samples: List[str],
                                   sample_colors: Optional[Dict[str, str]] = None,
                                   dark: Optional[bool] = None) -> Dict[str, bytes]:
        """{filename: bytes} of the reproducible-code archive (data.csv, plot.R, README.txt).
        Never raises on stale option widgets (W34): unreadable controls fall back to their defaults.

        data.csv is the same FINAL gated per-taxon table the viewer draws from (the classifier's gated
        summary: tiers, damage, reads after the final gating), plus the on-screen colour of each taxon; the
        script is white-page by default (`dark <- TRUE` for the dark variant, following the Export theme)."""
        import csv as _csv
        import io
        try:
            opts = self._gather_chart_options()
        except Exception:      # belt and braces: the export must never fail on a control
            opts = {}
        if dark is None:
            try:
                from ..export_theme import get_export_theme
                dark = get_export_theme() == "dark"
            except Exception:
                dark = False

        categorical = chart in _CATEGORICAL_CHARTS

        # F2: the Stacked Bar draws taxon k (k = rank by reads over the ticked samples) in palette colour k, not in
        # the colour of its list position, so the exported taxon_color must use the same display rank.
        display_rank: Dict[int, int] = {}

        def _colour(node, i):
            try:
                return self._taxa_color_for(node, display_rank.get(id(node), i), categorical=categorical)
            except Exception:
                return ""

        self._prepare_render(chart, nodes, samples)
        if chart == "Stacked Bar":
            try:
                sb_nodes = _drop_virtual_nodes(nodes)
                _, sb_mat = self._mat(sb_nodes, samples)
                for k, idx in enumerate(_top_n_order(sb_mat, len(sb_nodes))):
                    display_rank[id(sb_nodes[idx])] = k
            except Exception:
                display_rank.clear()
        elif chart == "Bar Chart":
            # same mismatch as the Stacked Bar: the Bar Chart colours bar k (display position after the sort) with
            # palette colour k, so the exported taxon_color must follow the sort order, not the list position.
            try:
                bar_nodes = _drop_virtual_nodes(nodes)
                for k, nd in enumerate(self._bar_display_nodes(bar_nodes, samples, opts.get("bar_sort", "List order"))):
                    display_rank[id(nd)] = k
            except Exception:
                display_rank.clear()
        header, rows = _build_export_rows(nodes, samples, color_fn=_colour, mode=self._reads_mode)
        csv_buf = io.StringIO()
        w = _csv.writer(csv_buf)
        w.writerow(header)
        w.writerows(rows)
        script = _build_r_script(
            chart, opts, samples, dict(_TIER_COLORS),
            fig_w=getattr(self, "_global_fig_w", 8.0), fig_h=getattr(self, "_global_fig_h", 5.0),
            sample_colors=sample_colors, dark=bool(dark),
        )
        readme = (
            f"Fillet reproducible export — {chart}\n"
            "Files:\n"
            "  data.csv — taxon × sample read/metric matrix (reads_<sample>, dmg_<sample> per-sample\n"
            "             brd_<sample> columns; reads_total = the sum of the reads_<sample> columns;\n"
            "             damage/breadth/mean_posterior are reads-weighted means over the ticked samples\n"
            "             (damage = mean per-read damage score, diluted; mean_posterior is NOT the probability\n"
            "             that the call is correct); tier is the taxon-level evidence tier;\n"
            "             taxon_color = the colour the viewer draws the taxon in)\n"
            f"  Reads were counted: {self._reads_mode} ("
            + ("the taxon plus everything below it" if self._reads_mode == READS_CLADE
               else "only reads assigned exactly at each taxon") + ")\n"
            "             Columns: " + ", ".join(header) + "\n"
            "             Rows are in the order shown in the viewer (top to bottom for the Heatmap).\n"
            "  plot.R   — standalone R script that reproduces this chart (same colours, ordering,\n"
            "             labels and the on-screen options at export time); no Fillet installation needed\n"
            "             (ggplot2 >= 3.5; the Heatmap legend/frame theme needs it)\n\n"
            "Data provenance: the numbers are the FINAL gated classification summary shown in the Fillet\n"
            "viewer (not raw LCA output); only taxa/samples ticked in the Analysis panel are included.\n"
            + "\n".join(self._provenance_lines()) + "\n"
            + "\n".join(self._export_context_lines(nodes, samples)) + "\n\n"
            + ("PCA convention: taxa are centred and scaled by their sample standard deviation (n-1, as R's sd()), the\n"
               "same in the viewer and in plot.R, so the PC scores agree; PC1/PC2 % are variance shares.\n\n"
               if chart == "PCA" else "")
            + "Page colour: white by default; set `dark <- TRUE` at the top of plot.R for the dark variant"
            f" (this export used the {'dark' if dark else 'light'} Export theme).\n\n"
            "Requirements: R with the ggplot2 and scales packages\n"
            "  install.packages(c(\"ggplot2\", \"scales\"))\n"
            "Usage: Rscript plot.R   (run from this directory)\n"
        )
        return {"data.csv": csv_buf.getvalue().encode("utf-8"), "plot.R": script.encode("utf-8"),
                "README.txt": readme.encode("utf-8")}

    # ── Visibility ────────────────────────────────────────────────────────────

    def showEvent(self, event) -> None:
        super().showEvent(event)
        self._refresh_chart()
