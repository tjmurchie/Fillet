"""Fillet analysis & visualization panel — comprehensive chart suite.

Includes MEGAN-style charts, aDNA-specific plots, and ordination analyses.
All charts respond to tree/list selection (auto mode) or a custom taxa/sample
checklist with drag-reorder (evolutionary order by default, MetaMerge-style).
"""
from __future__ import annotations

import logging as _logging
import math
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
    ("PCoA",                "Ordination",   "Principal Coordinates Analysis (Bray-Curtis / Jaccard)"),
    ("PCA",                 "Ordination",   "Principal Component Analysis of taxa × samples matrix"),
    ("Alpha Diversity",     "Diversity",    "Shannon H′, Simpson 1-D, Chao1, Observed richness per sample"),
    ("Rarefaction Curves",  "Diversity",    "Subsampled species richness vs sequencing depth"),
    ("Sample Correlation",  "Correlation",  "Pearson/Spearman pairwise heatmap between samples"),
    ("Scatter Plot",        "Correlation",  "Any two metrics (X vs Y) across selected taxa"),
    ("Box / Violin",        "Distribution", "Distribution of a metric across taxa, grouped by sample"),
    ("Damage vs Reads",     "aDNA",         "Reads (X) vs CT-damage (Y) — authenticity fingerprint"),
    ("Damage vs Breadth",   "aDNA",         "Breadth of coverage (X) vs CT-damage (Y)"),
    ("Tier Summary",        "aDNA",         "Bar chart of authenticity tier counts across samples"),
    ("Sample Damage",       "aDNA",         "Per-sample CT-damage violin/box — contamination overview"),
]
_CHART_NAMES = [c[0] for c in _CHARTS]

# MetaMerge-derived palettes
_COUNT_CMAP_COLORS = [
    "#f4efcf", "#dbe8a4", "#b8df8a", "#7fcdbb",
    "#41b6c4", "#2c7fb8", "#253494", "#1a237e", "#0d164d",
]

# Named taxa color palettes (name → list of hex colors, cycled as needed)
_TAXA_PALETTES: Dict[str, List[str]] = {
    "Tier (auth.)": [],  # sentinel — means "use tier colors" (default)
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
_DAMAGE_CMAP_COLORS = [
    "#eeeeee", "#fff7bc", "#fec44f", "#fe9929", "#cc4c02", "#662506",
]

# Authenticity tier shapes & colors (T1 = best, T0 = rejected/flagged)
_TIER_SHAPES = {1: "★", 2: "●", 3: "◆", 4: "▲", 5: "○", 0: "✕"}
_TIER_COLORS = {
    1: "#50b840", 2: "#3498e0", 3: "#c8a010",
    4: "#e08028", 5: "#7890a0", 0: "#e03838",
}
_TIER_LABELS = {
    1: "T1 Excellent", 2: "T2 Strong", 3: "T3 Moderate",
    4: "T4 Weak", 5: "T5 Uncertain", 0: "T0 Rejected",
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


# ─── Data helpers ─────────────────────────────────────────────────────────────

_KINGDOM_RANKS = {"kingdom", "superkingdom", "domain"}


def _walk_tree(node: dict, out: list, include_internal: bool = False,
                _kingdom: Optional[str] = None) -> None:
    """Flatten the tree into `out`, tagging each node with `_inferred_kingdom`:
    the name of the nearest ancestor (or self) whose rank is kingdom/
    superkingdom/domain (e.g. Bacteria, Archaea, Viruses, Eukaryota is too
    broad on its own -- most Eukaryota-rank children resolve to a more
    specific kingdom like Metazoa/Viridiplantae/Fungi further down, which
    this correctly picks up since a deeper match overrides an inherited one).
    Not an NCBI-authoritative kingdom assignment (some lineages have no clean
    single kingdom-rank ancestor, e.g. some protist/incertae-sedis groups) --
    good enough for a coarse UI filter, not a taxonomic claim."""
    rank = (node.get("rank") or "").lower()
    if rank in _KINGDOM_RANKS:
        _kingdom = node.get("name") or _kingdom
    node["_inferred_kingdom"] = _kingdom
    children = node.get("children") or []
    if not children:
        out.append(node)
    else:
        if include_internal:
            out.append(node)
        for c in children:
            _walk_tree(c, out, include_internal, _kingdom)


def _node_reads(node: dict) -> int:
    return int((node.get("metrics") or {}).get("hard_reads") or 0)


def _node_damage(node: dict) -> float:
    m = node.get("metrics") or {}
    d = float(m.get("mean_damage_score") or 0)
    if d == 0:
        by_s = m.get("by_sample") or {}
        vals = [float((sm or {}).get("mean_damage_score") or 0) for sm in by_s.values()]
        d = sum(vals) / len(vals) if vals else 0.0
    return d


def _node_breadth(node: dict) -> float:
    # best_reference_breadth is the real TaxonSummary/metrics_json field
    # (relic_lca.py); breadth_of_coverage is a legacy/no-producer key kept only
    # as a fallback for consistency with auth_panel.py's own
    # best_reference_breadth-then-breadth_of_coverage lookup order.
    m = node.get("metrics") or {}
    b = float(m.get("best_reference_breadth") or m.get("breadth_of_coverage") or 0)
    if b == 0:
        by_s = m.get("by_sample") or {}
        vals = [
            float((sm or {}).get("best_reference_breadth") or (sm or {}).get("breadth_of_coverage") or 0)
            for sm in by_s.values()
        ]
        b = sum(vals) / len(vals) if vals else 0.0
    return b


def _node_tier(node: dict) -> Optional[int]:
    t = (node.get("metrics") or {}).get("authenticity_tier")
    return int(t) if t is not None else None


def _node_posterior(node: dict) -> float:
    return float((node.get("metrics") or {}).get("posterior_probability") or 0)


def _node_by_sample(node: dict, samples: List[str]) -> Dict[str, int]:
    m = node.get("metrics") or {}
    by_s = m.get("by_sample") or {}
    return {sid: int((by_s.get(sid) or {}).get("hard_reads") or 0) for sid in samples}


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


def _build_matrix(nodes: List[dict], samples: List[str]):
    import numpy as np
    names = [n.get("name") or str(n.get("taxid", "?")) for n in nodes]
    mat = np.zeros((len(nodes), len(samples)), dtype=np.int64)
    for i, node in enumerate(nodes):
        by_s = _node_by_sample(node, samples)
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
    import numpy as np
    p = col[col > 0]
    p = p / p.sum()
    return float(-np.sum(p * np.log(p)))


def _simpson(col):
    import numpy as np
    p = col[col > 0]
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
    c(`0`="#e03838", `1`="#50b840", ...) -- matches how tier_color_for() in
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
    "posterior": "posterior", "tier": "tier",
}


def _build_export_rows(nodes: List[dict], samples: List[str]) -> Tuple[List[str], List[list]]:
    """Shared by _export_csv() and _export_reproducible() -- one row per
    active node: taxon-level aggregates plus per-sample reads_<sid> AND
    dmg_<sid> columns (the latter needed for the "Sample Damage" chart's R
    export to use each sample's OWN damage distribution rather than the
    taxon-level aggregate).

    Virtual nodes are omitted: they have no per-sample breakdown, so their
    reads_<sid> columns would all be 0 next to a non-zero reads_total."""
    nodes = _drop_virtual_nodes(nodes)
    _, mat = _build_matrix(nodes, samples)
    header = (
        ["taxon", "taxid", "rank", "tier", "damage", "breadth", "posterior", "reads_total"]
        + [f"reads_{sid}" for sid in samples]
        + [f"dmg_{sid}" for sid in samples]
    )
    rows = []
    for i, n in enumerate(nodes):
        t = _node_tier(n)
        dmg_by_sample = _node_damage_by_sample(n, samples)
        rows.append([
            n.get("name", ""), n.get("taxid", ""), n.get("rank", ""),
            t if t is not None else "", _node_damage(n), _node_breadth(n),
            _node_posterior(n), _node_reads(n),
        ] + list(mat[i]) + [dmg_by_sample.get(sid, 0.0) for sid in samples])
    return header, rows


_R_PREAMBLE_TEMPLATE = '''\
#!/usr/bin/env Rscript
# Reproducible plot script generated by Fillet GUI.
# Chart: __CHART_TITLE__
#
# Requirements: ggplot2 (install.packages("ggplot2") if missing)
# Usage: Rscript plot.R   (run from the same directory as data.csv)

suppressMessages(library(ggplot2))

samples <- __SAMPLES_VEC__
tier_colors <- __TIER_COLORS_VEC__

df <- read.csv("data.csv", stringsAsFactors = FALSE, check.names = FALSE)
reads_cols <- paste0("reads_", samples)
mat <- as.matrix(df[, reads_cols, drop = FALSE])
mode(mat) <- "numeric"
rownames(mat) <- df$taxon

tier_color_for <- function(t) {
  key <- as.character(t)
  if (is.na(t) || !(key %in% names(tier_colors))) return("#7890a0")
  unname(tier_colors[[key]])
}
df$tier_color <- vapply(df$tier, tier_color_for, character(1))

dmg_cols <- paste0("dmg_", samples)
dmg_mat <- as.matrix(df[, dmg_cols, drop = FALSE])
mode(dmg_mat) <- "numeric"

'''

_R_TRAILER_TEMPLATE = '''
ggsave("plot.png", plot = p, width = __FIG_W__, height = __FIG_H__, dpi = 300, bg = "white")
ggsave("plot.svg", plot = p, width = __FIG_W__, height = __FIG_H__, bg = "white")
cat("Saved plot.png and plot.svg\\n")
'''

# Chart-body templates. Tokens (__UPPER_SNAKE__) are substituted per-export;
# everything else assumes the preamble's df/mat/samples/tier_colors/dmg_mat.
_R_CHART_BODIES: Dict[str, str] = {
    "Heatmap": '''\
long <- do.call(rbind, lapply(seq_len(nrow(mat)), function(i) {
  data.frame(taxon = rownames(mat)[i], sample = samples, reads = as.numeric(mat[i, ]),
             stringsAsFactors = FALSE)
}))
long$taxon <- factor(long$taxon, levels = rev(rownames(mat)))
long$sample <- factor(long$sample, levels = samples)
p <- ggplot(long, aes(x = sample, y = taxon, fill = reads)) +
  geom_tile(color = "grey20") +
  scale_fill_gradient(low = "#132038", high = "#3fa0ff", name = "Reads") +
  labs(title = "Read-count heatmap", x = NULL, y = NULL) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
''',
    "Stacked Bar": '''\
long <- do.call(rbind, lapply(seq_len(nrow(mat)), function(i) {
  data.frame(taxon = rownames(mat)[i], sample = samples, reads = as.numeric(mat[i, ]),
             stringsAsFactors = FALSE)
}))
long$taxon <- factor(long$taxon, levels = rownames(mat))
long$sample <- factor(long$sample, levels = samples)
p <- ggplot(long, aes(x = sample, y = reads, fill = taxon)) +
  geom_col(color = "grey10", linewidth = 0.2) +
  labs(title = "Taxonomic composition — stacked bar", x = NULL, y = "Reads") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
''',
    "Bubble Plot": '''\
long <- do.call(rbind, lapply(seq_len(nrow(mat)), function(i) {
  data.frame(taxon = rownames(mat)[i], sample = samples, reads = as.numeric(mat[i, ]),
             stringsAsFactors = FALSE)
}))
long <- long[long$reads > 0, ]
long$taxon <- factor(long$taxon, levels = rev(rownames(mat)))
long$sample <- factor(long$sample, levels = samples)
p <- ggplot(long, aes(x = sample, y = taxon, size = reads, color = taxon)) +
  geom_point(alpha = 0.7) +
  scale_size_area(max_size = 14, name = "Reads") +
  guides(color = "none") +
  labs(title = "Bubble plot — read counts", x = NULL, y = NULL) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
''',
    "Bar Chart": '''\
df$reads_total_calc <- rowSums(mat)
df_sorted <- df[order(-df$reads_total_calc), ]
df_sorted$taxon <- factor(df_sorted$taxon, levels = rev(df_sorted$taxon))
p <- ggplot(df_sorted, aes(x = taxon, y = reads_total_calc, fill = tier_color)) +
  geom_col() +
  scale_fill_identity() +
  coord_flip() +
  labs(title = "Read counts per taxon", x = NULL, y = "Reads") +
  theme_minimal()
''',
    "Pie Chart": '''\
pie_col <- __PIE_COL__
df$reads_total_calc <- rowSums(mat)
pie_df <- df[df[[pie_col]] > 0, c("taxon", pie_col)]
names(pie_df)[2] <- "value"
pie_df <- pie_df[order(-pie_df$value), ]
MAX_SLICES <- 12
if (nrow(pie_df) > MAX_SLICES) {
  top <- pie_df[1:(MAX_SLICES - 1), ]
  other <- data.frame(taxon = "Other", value = sum(pie_df$value[MAX_SLICES:nrow(pie_df)]))
  pie_df <- rbind(top, other)
}
pie_df$taxon <- factor(pie_df$taxon, levels = pie_df$taxon)
pie_df$pct <- pie_df$value / sum(pie_df$value) * 100
p <- ggplot(pie_df, aes(x = "", y = value, fill = taxon)) +
  geom_col(width = 1, color = "grey10", linewidth = 0.2) +
  coord_polar(theta = "y") +
  labs(title = "Composition", fill = NULL, x = NULL, y = NULL) +
  theme_void()
''',
    "Rank Abundance": '''\
df$reads_total_calc <- rowSums(mat)
ra <- sort(df$reads_total_calc[df$reads_total_calc > 0], decreasing = TRUE)
ra_df <- data.frame(rank = seq_along(ra), reads = ra)
p <- ggplot(ra_df, aes(x = rank, y = reads)) +
  geom_point(color = "#3498e0") +
  geom_line(color = "#3498e0", alpha = 0.6) +
  scale_x_log10() + scale_y_log10() +
  labs(title = "Rank-abundance (Whittaker) plot", x = "Rank (log)", y = "Reads (log)") +
  theme_minimal()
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
var_exp <- mds$eig / sum(abs(mds$eig)) * 100
p <- ggplot(coords, aes(x = PC1, y = PC2, color = sample, label = sample)) +
  geom_point(size = 4) +
  geom_text(vjust = -1, size = 3, show.legend = FALSE) +
  labs(title = paste0("PCoA — ", ifelse(dist_method == "jaccard", "Jaccard", "Bray-Curtis")),
       x = sprintf("PC1 (%.1f%%)", var_exp[1]),
       y = sprintf("PC2 (%.1f%%)", if (length(var_exp) > 1) var_exp[2] else 0)) +
  theme_minimal()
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
scores <- as.data.frame(sv$u[, 1:min(2, ncol(sv$u)), drop = FALSE])
if (ncol(scores) < 2) scores$V2 <- 0
names(scores)[1:2] <- c("PC1", "PC2")
scores$sample <- samples
p <- ggplot(scores, aes(x = PC1, y = PC2, color = sample, label = sample)) +
  geom_point(size = 4) +
  geom_text(vjust = -1, size = 3, show.legend = FALSE) +
  labs(title = "PCA — taxa × samples matrix",
       x = sprintf("PC1 (%.1f%%)", var_exp[1]),
       y = sprintf("PC2 (%.1f%%)", if (length(var_exp) > 1) var_exp[2] else 0)) +
  theme_minimal()
''',
    "Alpha Diversity": '''\
metric_name <- __ALPHA_METRIC__
shannon <- function(col) { p <- col[col > 0]; p <- p / sum(p); -sum(p * log(p)) }
simpson <- function(col) { p <- col[col > 0]; p <- p / sum(p); 1 - sum(p^2) }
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
p <- ggplot(div_df, aes(x = sample, y = value, fill = sample)) +
  geom_col(show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.2f", value)), vjust = -0.3, size = 3) +
  labs(title = paste0("Alpha diversity — ", metric_name), x = NULL, y = metric_name) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
''',
    "Rarefaction Curves": '''\
set.seed(42)
rarefy_curve <- function(col, steps = 20) {
  total <- sum(col)
  if (total == 0) return(data.frame(depth = 0, richness = 0))
  depths <- unique(as.integer(floor(seq(0, total, length.out = steps + 1))))
  pool <- rep(seq_along(col), times = col)
  richness <- sapply(depths, function(d) {
    if (d == 0) return(0)
    sub <- sample(pool, size = min(d, length(pool)), replace = FALSE)
    length(unique(sub))
  })
  data.frame(depth = depths, richness = richness)
}
curves <- do.call(rbind, lapply(seq_along(samples), function(j) {
  cbind(rarefy_curve(mat[, j]), sample = samples[j])
}))
p <- ggplot(curves, aes(x = depth, y = richness, color = sample)) +
  geom_line() + geom_point(size = 1) +
  labs(title = "Rarefaction curves", x = "Sequencing depth (reads)", y = "Observed richness") +
  theme_minimal()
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
  geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
  scale_fill_gradient2(low = "#e03838", mid = "#1c2536", high = "#50b840",
                       midpoint = 0, limits = c(-1, 1), name = "r") +
  labs(title = paste0(tools::toTitleCase(method), " correlation — samples"), x = NULL, y = NULL) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
''',
    "Scatter Plot": '''\
x_col <- __X_COL__
y_col <- __Y_COL__
df$reads_total_calc <- rowSums(mat)
p <- ggplot(df, aes(x = .data[[x_col]], y = .data[[y_col]], color = tier_color, label = taxon)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_identity() +
  geom_text(vjust = -1, size = 2.5, show.legend = FALSE) +
  labs(title = paste0("Scatter: ", x_col, " vs ", y_col), x = x_col, y = y_col) +
  theme_minimal()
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
  vals_all <- df[[metric]]
  vals_all <- vals_all[vals_all > 0]
  if (length(vals_all) == 0) vals_all <- 0
  long <- do.call(rbind, lapply(samples, function(s) data.frame(sample = s, value = vals_all)))
}
long$sample <- factor(long$sample, levels = samples)
p <- ggplot(long, aes(x = sample, y = value, fill = sample))
if (plot_type == "Violin") {
  p <- p + geom_violin(show.legend = FALSE)
} else {
  p <- p + geom_boxplot(show.legend = FALSE)
}
p <- p + labs(title = paste0(plot_type, " — ", metric, " distribution per sample"), x = NULL, y = metric) +
  theme_minimal() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
''',
    "Damage vs Reads": '''\
df$reads_total_calc <- rowSums(mat)
p <- ggplot(df, aes(x = reads_total_calc, y = damage, color = tier_color, label = taxon)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_identity() +
  scale_x_continuous(trans = scales::pseudo_log_trans(base = 10)) +
  geom_hline(yintercept = 0.05, linetype = "dashed", color = "#c8a010") +
  geom_hline(yintercept = 0.15, linetype = "dashed", color = "#50b840") +
  labs(title = "Damage vs reads — authenticity fingerprint", x = "Reads (symlog)", y = "CT-damage score") +
  theme_minimal()
''',
    "Damage vs Breadth": '''\
df$reads_total_calc <- rowSums(mat)
p <- ggplot(df, aes(x = breadth, y = damage, color = tier_color, size = reads_total_calc, label = taxon)) +
  geom_point(alpha = 0.8) +
  scale_color_identity() +
  scale_size_continuous(range = c(2, 10), name = "Reads") +
  labs(title = "Damage vs breadth of coverage", x = "Breadth of coverage", y = "CT-damage score") +
  theme_minimal()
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
    scale_fill_manual(values = tier_colors[tier_levels]) +
    labs(title = "Authenticity tier counts per sample", x = NULL, y = "Number of taxa") +
    theme_minimal() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
} else {
  counts <- sapply(tier_levels, function(t) sum(as.character(df$tier) == t, na.rm = TRUE))
  tsum <- data.frame(tier = factor(tier_levels, levels = tier_levels), count = counts)
  p <- ggplot(tsum, aes(x = tier, y = count, fill = tier)) +
    geom_col(show.legend = FALSE) +
    scale_fill_manual(values = tier_colors[tier_levels]) +
    labs(title = "Authenticity tier counts", x = NULL, y = "Number of taxa") +
    theme_minimal()
}
''',
    "Sample Damage": '''\
plot_type <- __SDMG_TYPE__
long <- do.call(rbind, lapply(seq_along(samples), function(j) {
  vals <- dmg_mat[, j]; vals <- vals[vals > 0]
  if (length(vals) == 0) vals <- 0
  data.frame(sample = samples[j], value = vals)
}))
long$sample <- factor(long$sample, levels = samples)
p <- ggplot(long, aes(x = sample, y = value, fill = sample))
if (plot_type == "Violin") {
  p <- p + geom_violin(show.legend = FALSE)
} else {
  p <- p + geom_boxplot(show.legend = FALSE)
}
p <- p + geom_hline(yintercept = 0.05, linetype = "dashed", color = "#c8a010") +
  labs(title = "Per-sample CT-damage distribution", x = NULL, y = "CT-damage score") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
''',
}


def _build_r_script(chart: str, opts: Dict[str, object], samples: List[str],
                     tier_colors: Dict[int, str], fig_w: float = 8.0, fig_h: float = 5.0) -> str:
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
    )
    body = _R_CHART_BODIES.get(chart, _R_CHART_BODIES["Stacked Bar"])
    body = (
        body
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
    f = QFrame()
    f.setFrameShape(QFrame.VLine)
    f.setFrameShadow(QFrame.Sunken)
    return f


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
            "'Tier (auth.)' colours by authenticity tier (default).\n"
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

            color_hex = _TIER_COLORS.get(tier, "#7890a0") if tier is not None else "#7890a0"

            # Format: "Name  1,234r  d=0.08  p=0.92"
            reads_s = f"{reads:,}" if reads else "0"
            label = f"{name[:28]}  {reads_s}r"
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
    ) -> None:
        first_time = not self._original_order
        self._original_order = list(samples)
        self._colors = dict(colors)
        if active_samples is not None:
            keep = set(active_samples)
        elif not first_time:
            keep = self._checked_set()
        else:
            keep = None
        self._populate_list(samples, keep)

    def _populate_list(self, samples: List[str], checked_set: Optional[set]) -> None:
        self._list.blockSignals(True)
        self._list.clear()
        for sid in samples:
            c = self._colors.get(sid, QColor("#3498e0"))
            item = QListWidgetItem(sid)
            item.setData(Qt.UserRole, sid)
            item.setIcon(_color_swatch_icon(c))
            item.setFlags(item.flags() | Qt.ItemIsUserCheckable | Qt.ItemIsDragEnabled)
            check = Qt.Checked if (checked_set is None or sid in checked_set) else Qt.Unchecked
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
        self._active_palette: str = "Tier (auth.)"
        # Global options (apply to all charts)
        self._global_show_labels = True
        self._global_show_legend = True
        self._global_scale = "Linear"      # "Linear", "Log", "Sqrt"
        self._global_font_size = 9
        self._global_show_support = True   # tier symbols on/off
        self._global_fig_w: float = 8.0
        self._global_fig_h: float = 5.0
        self._pub_mode: bool = False   # True while rendering a publication export
        self._build_ui()

    # ── Public API ────────────────────────────────────────────────────────────

    def set_data(
        self,
        tree_data: Optional[dict],
        samples: List[str],
        sample_colors: Dict[str, QColor],
        active_samples: Optional[List[str]] = None,
    ) -> None:
        self._tree_data = tree_data
        self._all_samples = list(samples)
        self._sample_colors = dict(sample_colors)
        self._all_nodes = []
        if tree_data:
            _walk_tree(tree_data, self._all_nodes, include_internal=False)
        self._taxa_sel.populate(self._all_nodes)
        self._sample_sel.populate(self._all_samples, self._sample_colors, active_samples=active_samples)
        self._rebuild_pie_sample_combo()
        # Re-apply active palette after populate (populate always uses tier colors).
        if self._active_palette != "Tier (auth.)" or self._taxa_colors:
            color_map = self._rebuild_taxon_color_map()
            if self._active_palette != "Tier (auth.)":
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

    def set_db_path(self, db_path: str) -> None:
        """Forward db_path to panels that query the SQLite database directly."""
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

    def export_all_charts(self, folder: str) -> None:
        """Render and save all charts as PNG files to *folder*."""
        import os
        self._init_canvas()
        current = self._current_chart
        for name in _CHART_NAMES:
            self.select_chart(name)
            fname = name.lower().replace(" ", "_").replace("/", "_") + ".png"
            try:
                self._fig.savefig(
                    os.path.join(folder, fname), dpi=150,
                    facecolor=self._fig.get_facecolor(), bbox_inches="tight",
                )
            except Exception:
                pass
        self.select_chart(current)

    def copy_to_clipboard(self) -> None:
        """Copy the current chart to the system clipboard as a PNG image."""
        if self._fig is None:
            return
        import io
        buf = io.BytesIO()
        self._fig.savefig(buf, format="png", dpi=150,
                          facecolor=self._fig.get_facecolor(), bbox_inches="tight")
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
        global_bar = QWidget()
        global_bar.setFixedHeight(34)
        gl = QHBoxLayout(global_bar)
        gl.setContentsMargins(6, 2, 6, 2)
        gl.setSpacing(6)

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

        gl.addWidget(_lbl("Scale:"))
        self._gl_scale = QComboBox()
        self._gl_scale.addItems(["Linear", "Log", "Sqrt"])
        self._gl_scale.setFixedHeight(24)
        self._gl_scale.setFixedWidth(70)
        self._gl_scale.setToolTip("Y-axis (or data) scaling applied to all charts")
        self._gl_scale.currentTextChanged.connect(self._on_global_changed)
        gl.addWidget(self._gl_scale)

        gl.addWidget(_vsep())

        gl.addWidget(_lbl("Font:"))
        btn_font_m = QPushButton("−")
        btn_font_m.setFixedSize(22, 22)
        btn_font_m.setToolTip("Decrease font size")
        btn_font_m.clicked.connect(lambda: self._change_font_size(-1))
        gl.addWidget(btn_font_m)

        self._gl_font_lbl = QLabel("9")
        self._gl_font_lbl.setAlignment(Qt.AlignCenter)
        self._gl_font_lbl.setFixedWidth(24)
        gl.addWidget(self._gl_font_lbl)

        btn_font_p = QPushButton("+")
        btn_font_p.setFixedSize(22, 22)
        btn_font_p.setToolTip("Increase font size")
        btn_font_p.clicked.connect(lambda: self._change_font_size(1))
        gl.addWidget(btn_font_p)

        gl.addWidget(_vsep())

        gl.addWidget(_lbl("W:"))
        self._gl_fig_w_spin = QDoubleSpinBox()
        self._gl_fig_w_spin.setRange(2.0, 40.0)
        self._gl_fig_w_spin.setSingleStep(0.5)
        self._gl_fig_w_spin.setDecimals(1)
        self._gl_fig_w_spin.setValue(self._global_fig_w)
        self._gl_fig_w_spin.setSuffix(" in")
        self._gl_fig_w_spin.setFixedWidth(68)
        self._gl_fig_w_spin.setFixedHeight(24)
        self._gl_fig_w_spin.setToolTip(
            "Chart width in inches. Changes on-screen size and is used for PNG/SVG/PDF export."
        )
        self._gl_fig_w_spin.valueChanged.connect(self._apply_fig_size)
        gl.addWidget(self._gl_fig_w_spin)

        gl.addWidget(_lbl("H:"))
        self._gl_fig_h_spin = QDoubleSpinBox()
        self._gl_fig_h_spin.setRange(2.0, 40.0)
        self._gl_fig_h_spin.setSingleStep(0.5)
        self._gl_fig_h_spin.setDecimals(1)
        self._gl_fig_h_spin.setValue(self._global_fig_h)
        self._gl_fig_h_spin.setSuffix(" in")
        self._gl_fig_h_spin.setFixedWidth(68)
        self._gl_fig_h_spin.setFixedHeight(24)
        self._gl_fig_h_spin.setToolTip(
            "Chart height in inches. Changes on-screen size and is used for PNG/SVG/PDF export."
        )
        self._gl_fig_h_spin.valueChanged.connect(self._apply_fig_size)
        gl.addWidget(self._gl_fig_h_spin)

        btn_reset_sz = QPushButton("↺")
        btn_reset_sz.setFixedSize(22, 22)
        btn_reset_sz.setToolTip("Reset chart to auto-fill the panel width")
        btn_reset_sz.clicked.connect(self._reset_fig_size)
        gl.addWidget(btn_reset_sz)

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

        # Options bar (rebuilt per-chart)
        self._opts_bar = QWidget()
        self._opts_bar.setFixedHeight(38)
        self._opts_layout = QHBoxLayout(self._opts_bar)
        self._opts_layout.setContentsMargins(6, 4, 6, 4)
        self._opts_layout.setSpacing(8)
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
            "Export reproducible Python code + data CSV as a ZIP archive.\n"
            "Includes a plot.py script and data.csv with the chart data.\n"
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
        import matplotlib
        style = dict(_DARK_STYLE)
        try:
            from fillet.gui.colours_dialog import get_chart_rcparams
            style.update(get_chart_rcparams())
        except Exception:
            pass
        matplotlib.rcParams.update(style)
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import (
            FigureCanvasQTAgg as FigureCanvas,
            NavigationToolbar2QT as NavToolbar,
        )
        fig_bg = style.get("figure.facecolor", "#0d1220")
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
        self._scroll_area.setStyleSheet(f"QScrollArea {{ border: none; background: {fig_bg}; }}")
        self._scroll_area.setWidget(self._canvas)
        self._canvas_layout.addWidget(self._nav)
        self._canvas_layout.addWidget(self._scroll_area, 1)

    def update_chart_colours(self) -> None:
        """Re-apply saved chart colour overrides and redraw (called after Colours dialog)."""
        import matplotlib
        style = dict(_DARK_STYLE)
        try:
            from fillet.gui.colours_dialog import get_chart_rcparams
            style.update(get_chart_rcparams())
        except Exception:
            pass
        matplotlib.rcParams.update(style)
        if self._fig is not None:
            bg = style.get("figure.facecolor", "#0d1220")
            axes_bg = style.get("axes.facecolor", "#131a28")
            self._fig.set_facecolor(bg)
            for ax in self._fig.get_axes():
                ax.set_facecolor(axes_bg)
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
        form.addRow("Theme:", theme_combo)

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

        self._pub_export(
            path, ext,
            w=w_spin.value(), h=h_spin.value(),
            dpi=dpi_spin.value(),
            theme=theme_combo.currentIndex(),
            font_size=font_spin.value(),
        )

    def _pub_export(self, path: str, fmt: str, *, w: float, h: float,
                    dpi: int, theme: int, font_size: int) -> None:
        """Render the current chart in a light publication theme and save."""
        import matplotlib
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_agg import FigureCanvasAgg

        bg_color = "white"
        axes_bg = "white" if theme == 0 else ("#f5f5f5" if theme == 1 else "white")
        text_color = "#111111"
        spine_color = "#333333" if theme < 2 else "#999999"
        grid_alpha = 0.15 if theme < 2 else 0.0

        pub_style = {
            "figure.facecolor": bg_color,
            "axes.facecolor": axes_bg,
            "text.color": text_color,
            "axes.labelcolor": text_color,
            "xtick.color": text_color,
            "ytick.color": text_color,
            "axes.edgecolor": spine_color,
            "grid.color": "#cccccc",
            "axes.grid": False,
            "font.family": "sans-serif",
            "font.sans-serif": ["Helvetica Neue", "Arial", "Liberation Sans", "sans-serif"],
            "font.size": font_size,
            "axes.titlesize": font_size + 1,
            "axes.labelsize": font_size,
            "xtick.labelsize": font_size - 1,
            "ytick.labelsize": font_size - 1,
            "legend.fontsize": font_size - 1,
        }

        saved_rcparams = {k: matplotlib.rcParams[k] for k in pub_style if k in matplotlib.rcParams}
        saved_font_size = self._global_font_size
        saved_pub = self._pub_mode

        try:
            matplotlib.rcParams.update(pub_style)
            self._pub_mode = True
            self._global_font_size = font_size

            pub_fig = Figure(figsize=(w, h), facecolor=bg_color)
            pub_fig.set_facecolor(bg_color)
            pub_canvas = FigureCanvasAgg(pub_fig)

            saved_fig = self._fig
            saved_canvas = self._canvas
            self._fig = pub_fig
            self._canvas = pub_canvas

            nodes, samples, sample_colors = self._get_active()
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

            if renderer and nodes and samples:
                try:
                    renderer(nodes, samples, sample_colors)
                except Exception as exc:
                    ax = pub_fig.add_subplot(111)
                    ax.text(0.5, 0.5, f"Render error:\n{exc}",
                            ha="center", va="center", transform=ax.transAxes,
                            color="#880000", fontsize=9)
                    ax.set_axis_off()

            # Fix up all axes facecolor and spine colors in pub mode
            for ax in pub_fig.get_axes():
                ax.set_facecolor(axes_bg)
                for sp in ax.spines.values():
                    sp.set_color(spine_color)

            try:
                pub_fig.tight_layout(pad=1.2)
            except Exception:
                pass

            pub_canvas.draw()
            pub_fig.savefig(path, format=fmt, dpi=dpi, bbox_inches="tight",
                            facecolor=bg_color, edgecolor="none")

        finally:
            self._fig = saved_fig
            self._canvas = saved_canvas
            self._pub_mode = saved_pub
            self._global_font_size = saved_font_size
            matplotlib.rcParams.update(saved_rcparams)

        from qtpy.QtWidgets import QMessageBox
        QMessageBox.information(self, "Pub Export", f"Saved to:\n{path}")

    # ── Taxa colour helpers ───────────────────────────────────────────────────

    def _taxa_color_for(self, node: dict, index: int) -> str:
        """Return hex color for a taxon node.

        Priority: per-taxon override → active palette → tier color.
        """
        taxid = str(node.get("taxid", ""))
        if taxid in self._taxa_colors:
            return self._taxa_colors[taxid]
        palette_name = self._active_palette
        palette = _TAXA_PALETTES.get(palette_name, [])
        if palette:
            return palette[index % len(palette)]
        # "Tier (auth.)" sentinel — fall back to tier color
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
        if palette_name != "Tier (auth.)":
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
        while self._opts_layout.count():
            item = self._opts_layout.takeAt(0)
            if item.widget():
                item.widget().deleteLater()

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
        self._pie_sample.addItem("All (merged)", "__all__")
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
        self._alpha_metric.addItems(["Shannon H′", "Simpson 1-D", "Chao1", "Observed"])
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
        if not hasattr(self, "_pie_sample"):
            return
        cur = self._pie_sample.currentData()
        self._pie_sample.blockSignals(True)
        self._pie_sample.clear()
        self._pie_sample.addItem("All (merged)", "__all__")
        for sid in self._all_samples:
            self._pie_sample.addItem(sid, sid)
        idx = self._pie_sample.findData(cur)
        if idx >= 0:
            self._pie_sample.setCurrentIndex(idx)
        self._pie_sample.blockSignals(False)

    def _on_global_changed(self) -> None:
        """Called when any global option changes; updates instance vars and redraws."""
        self._global_show_labels = self._gl_labels.isChecked()
        self._global_show_legend = self._gl_legend.isChecked()
        self._global_show_support = self._gl_support.isChecked()
        self._global_scale = self._gl_scale.currentText()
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

    def _refresh_chart(self) -> None:
        if not self.isVisible():
            return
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
        if renderer:
            try:
                renderer(nodes, samples, sample_colors)
            except Exception as exc:
                ax = self._fig.add_subplot(111)
                ax.text(0.5, 0.5, f"Render error:\n{exc}",
                        ha="center", va="center", transform=ax.transAxes,
                        color="#e03838", fontsize=9)
                ax.set_axis_off()
        # tight_layout after render so axes fill the figure cleanly
        try:
            self._fig.tight_layout(pad=1.2)
        except Exception:
            pass
        self._canvas.draw()
        self._canvas.flush_events()
        self._canvas.update()   # force Qt repaint so no stale area remains

    # ── Matplotlib helpers ────────────────────────────────────────────────────

    def _ax_style(self, ax) -> None:
        if getattr(self, "_pub_mode", False):
            ax.set_facecolor("white")
            for spine in ax.spines.values():
                spine.set_color("#333333")
            fs = getattr(self, '_global_font_size', 9)
            ax.tick_params(colors="#222222", labelsize=fs - 1)
            ax.xaxis.label.set_color("#111111")
            ax.yaxis.label.set_color("#111111")
            ax.title.set_color("#111111")
        else:
            ax.set_facecolor("#131a28")
            for spine in ax.spines.values():
                spine.set_color("#2c3a4a")
            fs = getattr(self, '_global_font_size', 9)
            ax.tick_params(colors="#e6edf3", labelsize=fs - 1)
            ax.xaxis.label.set_color("#e6edf3")
            ax.yaxis.label.set_color("#e6edf3")
            ax.title.set_color("#e6edf3")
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
        return _TIER_COLORS.get(t, "#9e9e9e") if t is not None else "#7890a0"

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
        names, mat = _build_matrix(nodes, samples)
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

        if show_tier:
            gs = GridSpec(1, 2, width_ratios=[0.04, 0.96], wspace=0.01,
                          figure=self._fig)
            ax_tier = self._fig.add_subplot(gs[0])
            ax_main = self._fig.add_subplot(gs[1])
        else:
            ax_main = self._fig.add_subplot(111)

        self._ax_style(ax_main)

        im = ax_main.imshow(data, aspect="auto", cmap=self._count_cmap(),
                            interpolation="nearest")
        if show_legend:
            self._fig.colorbar(im, ax=ax_main, shrink=0.7, pad=0.02,
                               label="sqrt(reads)" if log_scale == 'sqrt'
                               else "log(reads+1)" if log_scale
                               else "normalised" if normalize else "reads")

        # Y labels coloured by tier
        n_names = [nm[:32] for nm in names]
        ax_main.set_yticks(range(len(n_names)))
        ytick_labels = ax_main.set_yticklabels(n_names, fontsize=fs - 1)
        for i, (lbl, node) in enumerate(zip(ytick_labels, nodes)):
            t = _node_tier(node)
            lbl.set_color(_TIER_COLORS.get(t, "#e6edf3") if t is not None else "#e6edf3")

        ax_main.set_xticks(range(len(samples)))
        ax_main.set_xticklabels(samples, rotation=35, ha="right", fontsize=fs - 1)
        ax_main.set_title("Read-count heatmap")

        if annotate and len(nodes) <= 25 and len(samples) <= 12:
            for i in range(data.shape[0]):
                for j in range(data.shape[1]):
                    ax_main.text(j, i, str(mat[i, j]), ha="center", va="center",
                                 fontsize=max(4, fs - 4),
                                 color="white" if data[i, j] < data.max() * 0.6 else "black")

        if show_tier and show_support:
            self._ax_style(ax_tier)
            tier_colors = [[_TIER_COLORS.get(_node_tier(n), "#7890a0") if _node_tier(n) is not None else "#7890a0"]
                           for n in nodes]
            import matplotlib.patches as mpatches
            for i, row_c in enumerate(tier_colors):
                ax_tier.add_patch(mpatches.Rectangle(
                    (0, i - 0.5), 1, 1, color=row_c[0]))
            ax_tier.set_xlim(0, 1)
            ax_tier.set_ylim(-0.5, len(nodes) - 0.5)
            ax_tier.set_yticks([])
            ax_tier.set_xticks([])
            ax_tier.set_ylabel("Tier", fontsize=fs - 2)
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

        # Respect list order; only cap if more than max_t
        disp_nodes = _drop_virtual_nodes(nodes)[:max_t]
        names, mat = _build_matrix(disp_nodes, samples)
        data = mat.astype(float)
        if proportional:
            col_sum = data.sum(axis=0, keepdims=True)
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
            color = self._taxa_color_for(node, i)
            t = _node_tier(node)
            row = [data[i, j] for j in range(len(samples))]
            if show_support and t is not None:
                tier_lbl = f" {_TIER_SHAPES.get(t, '')}T{t}"
            else:
                tier_lbl = ""
            ax.bar(x, row, bottom=bottoms, label=f"{name[:22]}{tier_lbl}",
                   color=color, edgecolor="#0d1220", linewidth=0.3, alpha=0.88)
            bottoms = [bottoms[j] + row[j] for j in range(len(samples))]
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
        names, mat = _build_matrix(nodes, samples)
        data = mat.astype(float)
        if log_sc or global_scale == 'Log':
            data = np.log1p(data)
        elif global_scale == 'Sqrt':
            data = np.sqrt(data)

        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        vmax = data.max() or 1
        use_palette = (self._active_palette != "Tier (auth.)"
                       or bool(self._taxa_colors))
        col_list = list(sample_colors.values())
        for i, (name, node) in enumerate(zip(names, nodes)):
            t = _node_tier(node)
            if use_palette:
                node_color = self._taxa_color_for(node, i)
            elif by_tier and show_support and t is not None:
                node_color = _TIER_COLORS.get(t, "#7890a0")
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
        if by_tier and show_support and show_legend:
            for tier, col in sorted(_TIER_COLORS.items(), key=lambda kv: tier_rank(kv[0])):
                ax.scatter([], [], c=col, label=f"{_TIER_SHAPES[tier]} T{tier}", s=30)
            ax.legend(fontsize=max(5, fs - 2), framealpha=0.25, facecolor="#1c2536", edgecolor="#2c3a4a")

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

        if sort_mode == "By reads":
            disp_nodes = sorted(nodes, key=_node_reads, reverse=True)
        elif sort_mode == "Alphabetical":
            disp_nodes = sorted(nodes, key=lambda n: (n.get("name") or ""))
        else:
            disp_nodes = list(nodes)  # list order

        disp_nodes = disp_nodes[:40]
        names = [n.get("name") or str(n.get("taxid", "?")) for n in disp_nodes]
        reads = [_node_reads(n) for n in disp_nodes]

        # Apply sqrt transform if global scale is Sqrt
        disp_reads = reads
        if not log_sc and global_scale == 'Sqrt':
            disp_reads = [math.sqrt(max(r, 0)) for r in reads]

        ax = self._fig.add_subplot(111)
        self._ax_style(ax)

        use_palette = (self._active_palette != "Tier (auth.)" or bool(self._taxa_colors))
        if use_palette:
            colors = [self._taxa_color_for(n, i) for i, n in enumerate(disp_nodes)]
        elif color_mode == "By tier":
            colors = [_TIER_COLORS.get(_node_tier(n), "#3498e0") if _node_tier(n) is not None else "#3498e0"
                      for n in disp_nodes]
        else:
            max_r = max(reads) if reads else 1
            colors = [_COUNT_CMAP_COLORS[
                          min(int(math.log10(max(r, 1)) / math.log10(max(max_r, 1)) * (len(_COUNT_CMAP_COLORS) - 1)),
                              len(_COUNT_CMAP_COLORS) - 1)]
                      for r in reads]

        y = list(range(len(names)))
        # Add tier badge to label
        labels = []
        for n, nm in zip(disp_nodes, names):
            t = _node_tier(n)
            badge = (f" {_TIER_SHAPES.get(t,'')}T{t}" if t is not None else "") if show_support else ""
            d = _node_damage(n)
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
        if show_labels and any(r > 0 for r in reads):
            for bar, r in zip(bars, reads):
                w = bar.get_width()
                if w > 0:
                    ax.text(w, bar.get_y() + bar.get_height() / 2,
                            f" {r:,}", va="center", fontsize=max(4, fs - 3),
                            color="#e6edf3", alpha=0.8)
        if show_legend and color_mode == "By tier":
            for tier, col in sorted(_TIER_COLORS.items(), key=lambda kv: tier_rank(kv[0])):
                ax.barh([], [], color=col, label=f"{_TIER_SHAPES[tier]} {_TIER_LABELS[tier]}" if show_support else _TIER_LABELS[tier])
            ax.legend(fontsize=max(5, fs - 2), framealpha=0.25, facecolor="#1c2536",
                      edgecolor="#2c3a4a", loc="lower right")

    def _render_pie(self, nodes, samples, sample_colors) -> None:
        sid = None
        max_slices = 12
        if hasattr(self, "_pie_sample"):
            sid = self._pie_sample.currentData()
            max_slices = self._pie_max.value()

        names = [n.get("name") or str(n.get("taxid", "?")) for n in nodes]
        if sid and sid != "__all__" and sid in samples:
            counts = [_node_by_sample(n, samples).get(sid, 0) for n in nodes]
        else:
            counts = [_node_reads(n) for n in nodes]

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
        colors = [
            self._taxa_color_for(nd, i) if nd else _COUNT_CMAP_COLORS[i % len(_COUNT_CMAP_COLORS)]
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
        title = f"Composition — {sid}" if sid and sid != "__all__" else "Composition (all samples merged)"
        ax.set_title(title, fontsize=10, color="#e6edf3")

    def _render_rank_abundance(self, nodes, samples, sample_colors) -> None:
        log_y = getattr(self, "_ra_log", None)
        log_y = log_y.isChecked() if log_y else True

        # Global options
        fs = getattr(self, '_global_font_size', 9)
        global_scale = getattr(self, '_global_scale', 'Linear')

        reads_all = sorted([_node_reads(n) for n in nodes], reverse=True)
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
        _, mat = _build_matrix(nodes, samples)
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
        _, mat = _build_matrix(_drop_virtual_nodes(nodes), samples)
        X = mat.T.astype(float)
        X -= X.mean(axis=0)
        col_std = X.std(axis=0)
        col_std[col_std == 0] = 1
        X /= col_std
        U, S, Vt = np.linalg.svd(X, full_matrices=False)
        var_exp = (S ** 2) / max((S ** 2).sum(), 1e-12)
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        col_list = list(sample_colors.values())
        for i, sid in enumerate(samples):
            u0 = U[i, 0] if U.shape[1] > 0 else 0
            u1 = U[i, 1] if U.shape[1] > 1 else 0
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

        _, mat = _build_matrix(_drop_virtual_nodes(nodes), samples)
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
        bars = ax.bar(x, values, color=col_list, edgecolor="#0d1220", linewidth=0.4)
        if global_scale == 'Log':
            ax.set_yscale('log')
        ax.set_xticks(x)
        ax.set_xticklabels(samples, rotation=30, ha="right", fontsize=fs - 1)
        ax.set_ylabel(metric_name)
        ax.set_title(f"Alpha diversity — {metric_name}")
        ax.grid(axis="y", alpha=0.2)
        if show_labels:
            for bar, val in zip(bars, values):
                ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height(),
                        f"{val:.2f}", ha="center", va="bottom", fontsize=max(5, fs - 2),
                        color="#e6edf3")

    def _render_rarefaction(self, nodes, samples, sample_colors) -> None:
        import numpy as np
        steps = getattr(self, "_rare_steps", None)
        steps = steps.value() if steps else 20

        # Global options
        show_legend = getattr(self, '_global_show_legend', True)
        fs = getattr(self, '_global_font_size', 9)
        global_scale = getattr(self, '_global_scale', 'Linear')

        _, mat = _build_matrix(_drop_virtual_nodes(nodes), samples)
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        col_list = list(sample_colors.values())
        rng = np.random.default_rng(42)
        for j, sid in enumerate(samples):
            col = mat[:, j]
            depths, richness = _rarefaction_once(col, steps=steps, rng=rng)
            ax.plot(depths, richness, "-o", color=col_list[j % len(col_list)],
                    markersize=3, linewidth=1.2, label=sid, alpha=0.85)
        if global_scale == 'Log':
            ax.set_yscale('log')
        ax.set_xlabel("Sequencing depth (reads)")
        ax.set_ylabel("Observed taxa")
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
        _, mat = _build_matrix(_drop_virtual_nodes(nodes), samples)
        n = len(samples)
        R = [[0.0] * n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                xi = mat[:, i].astype(float)
                xj = mat[:, j].astype(float)
                if method == "Spearman":
                    from scipy.stats import spearmanr
                    r_val, _ = spearmanr(xi, xj)
                    R[i][j] = float(r_val) if not __import__("math").isnan(float(r_val)) else 0.0
                else:
                    sx, sy = xi.std(), xj.std()
                    R[i][j] = float(np.corrcoef(xi, xj)[0, 1]) if (sx > 0 and sy > 0) else 0.0
        import numpy as np
        R_arr = np.array(R)
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        import matplotlib.colors as mc
        cmap = mc.LinearSegmentedColormap.from_list("corr", ["#e03838", "#1c2536", "#50b840"])
        im = ax.imshow(R_arr, vmin=-1, vmax=1, cmap=cmap, aspect="auto")
        self._fig.colorbar(im, ax=ax, shrink=0.7, label="r")
        # Global options
        show_labels = getattr(self, '_global_show_labels', True)
        fs = getattr(self, '_global_font_size', 9)

        ax.set_xticks(range(n))
        ax.set_yticks(range(n))
        ax.set_xticklabels(samples, rotation=35, ha="right", fontsize=fs - 1)
        ax.set_yticklabels(samples, fontsize=fs - 1)
        ax.set_title(f"{method} correlation — samples")
        if show_v and show_labels and n <= 12:
            for i in range(n):
                for j in range(n):
                    ax.text(j, i, f"{R_arr[i,j]:.2f}", ha="center", va="center",
                            fontsize=max(4, fs - 3), color="white")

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

        def _get(node, metric):
            if metric == "reads":   return float(_node_reads(node))
            if metric == "damage":  return _node_damage(node)
            if metric == "breadth": return _node_breadth(node)
            if metric == "posterior": return _node_posterior(node)
            t = _node_tier(node)
            return float(t) if t is not None else float("nan")

        xs = [_get(n, x_met) for n in nodes]
        ys = [_get(n, y_met) for n in nodes]
        names = [n.get("name") or str(n.get("taxid", "?")) for n in nodes]

        ax = self._fig.add_subplot(111)
        self._ax_style(ax)

        if color_mode == "Colour by tier":
            colors = [_TIER_COLORS.get(_node_tier(n), "#7890a0") if _node_tier(n) is not None else "#7890a0"
                      for n in nodes]
        else:
            reads_all = [_node_reads(n) for n in nodes]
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
        ax.set_xlabel(x_met.capitalize())
        ax.set_ylabel(y_met.capitalize())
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
        _, mat = _build_matrix(nodes, samples)
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        col_list = list(sample_colors.values())
        data_cols = []
        for j in range(len(samples)):
            if metric == "damage":
                col = np.array([_node_damage(n) for n in nodes])
            elif metric == "breadth":
                col = np.array([_node_breadth(n) for n in nodes])
            else:
                col = mat[:, j].astype(float)
            data_cols.append(col[col > 0] if len(col[col > 0]) > 0 else [0.0])
        positions = list(range(1, len(samples) + 1))
        if plot_type == "Violin":
            parts = ax.violinplot(data_cols, positions=positions, showmedians=True)
            for i, pc in enumerate(parts.get("bodies", [])):
                pc.set_facecolor(col_list[i % len(col_list)])
                pc.set_alpha(0.65)
        else:
            bp = ax.boxplot(data_cols, positions=positions, patch_artist=True,
                            medianprops=dict(color="#e6edf3"),
                            whiskerprops=dict(color="#7890a0"),
                            capprops=dict(color="#7890a0"),
                            flierprops=dict(color="#7890a0", markersize=3))
            for i, patch in enumerate(bp["boxes"]):
                patch.set_facecolor(col_list[i % len(col_list)])
                patch.set_alpha(0.7)
        # Global options
        fs = getattr(self, '_global_font_size', 9)
        global_scale = getattr(self, '_global_scale', 'Linear')

        if global_scale == 'Log':
            ax.set_yscale('log')
        ax.set_xticks(positions)
        ax.set_xticklabels(samples, rotation=30, ha="right", fontsize=fs - 1)
        ax.set_ylabel(metric.capitalize())
        ax.set_title(f"{plot_type} — {metric} distribution per sample")
        ax.grid(axis="y", alpha=0.15)

    def _render_dmg_reads(self, nodes, samples, sample_colors) -> None:
        from ..authenticity_spokes import tier_rank
        color_mode = getattr(self, "_dmr_color", None)
        color_mode = color_mode.currentText() if color_mode else "By tier"
        top_n = getattr(self, "_dmr_top", None)
        top_n = top_n.value() if top_n else 10

        xs = [_node_reads(n) for n in nodes]
        ys = [_node_damage(n) for n in nodes]
        names = [n.get("name") or str(n.get("taxid", "?")) for n in nodes]

        ax = self._fig.add_subplot(111)
        self._ax_style(ax)

        if color_mode == "By tier":
            colors = [_TIER_COLORS.get(_node_tier(n), "#7890a0") if _node_tier(n) is not None else "#7890a0"
                      for n in nodes]
        else:
            # By damage — use damage colormap
            dmg_vals = [_node_damage(n) for n in nodes]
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
        ax.set_ylabel("CT-damage score")
        ax.set_title("Damage vs reads — authenticity fingerprint")
        ax.axhline(0.05, color="#c8a010", linewidth=0.8, linestyle="--", alpha=0.6, label="d=0.05")
        ax.axhline(0.15, color="#50b840", linewidth=0.8, linestyle="--", alpha=0.6, label="d=0.15")
        ax.grid(True, alpha=0.1)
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

        xs = [_node_breadth(n) for n in nodes]
        ys = [_node_damage(n) for n in nodes]
        names = [n.get("name") or str(n.get("taxid", "?")) for n in nodes]
        reads = [_node_reads(n) for n in nodes]

        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        if color_mode == "By tier":
            colors = [_TIER_COLORS.get(_node_tier(n), "#7890a0") if _node_tier(n) is not None else "#7890a0"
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
        ax.set_xlabel("Breadth of coverage")
        ax.set_ylabel("CT-damage score")
        ax.set_title("Damage vs breadth of coverage")
        ax.grid(True, alpha=0.1)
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
                              and _node_by_sample(n, samples).get(sid, 0) > 0)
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
            ax.set_title("Authenticity tier counts per sample")
            if show_legend:
                ax.legend(fontsize=max(5, fs - 2), framealpha=0.25, facecolor="#1c2536", edgecolor="#2c3a4a")
        else:
            tier_counts: Dict[int, int] = defaultdict(int)
            for n in nodes:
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
            ax.set_title("Authenticity tier summary")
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
        for sid in samples:
            vals = []
            for n in nodes:
                sm = ((n.get("metrics") or {}).get("by_sample") or {}).get(sid) or {}
                d = float(sm.get("mean_damage_score") or 0)
                if d > 0:
                    vals.append(d)
            data_cols.append(vals if vals else [0.0])
        positions = list(range(1, len(samples) + 1))
        if plot_type == "Violin":
            parts = ax.violinplot(data_cols, positions=positions, showmedians=True)
            for i, pc in enumerate(parts.get("bodies", [])):
                pc.set_facecolor(col_list[i % len(col_list)])
                pc.set_alpha(0.65)
        else:
            bp = ax.boxplot(data_cols, positions=positions, patch_artist=True,
                            medianprops=dict(color="#e6edf3"),
                            whiskerprops=dict(color="#7890a0"),
                            capprops=dict(color="#7890a0"),
                            flierprops=dict(color="#7890a0", markersize=3))
            for i, patch in enumerate(bp["boxes"]):
                patch.set_facecolor(col_list[i % len(col_list)])
                patch.set_alpha(0.7)
        # Global options
        show_legend = getattr(self, '_global_show_legend', True)
        fs = getattr(self, '_global_font_size', 9)
        global_scale = getattr(self, '_global_scale', 'Linear')

        if global_scale == 'Log':
            ax.set_yscale('log')
        ax.set_xticks(positions)
        ax.set_xticklabels(samples, rotation=30, ha="right", fontsize=fs - 1)
        ax.set_ylabel("CT-damage score")
        ax.set_title("Per-sample CT-damage distribution")
        ax.axhline(0.05, color="#c8a010", linewidth=0.8, linestyle="--",
                   alpha=0.6, label="d=0.05 threshold")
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
            orig_w, orig_h = self._fig.get_size_inches()
            self._fig.set_size_inches(self._global_fig_w, self._global_fig_h)
            try:
                self._fig.savefig(path, dpi=150, facecolor=self._fig.get_facecolor(),
                                  bbox_inches="tight")
            finally:
                self._fig.set_size_inches(orig_w, orig_h)

    def _export_csv(self) -> None:
        import csv
        nodes, samples, _ = self._get_active()
        path, _ = QFileDialog.getSaveFileName(
            self, "Export data as CSV", "fillet_data.csv", "CSV (*.csv)",
        )
        if not path:
            return
        header, rows = _build_export_rows(nodes, samples)
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(header)
            w.writerows(rows)

    def _gather_chart_options(self) -> Dict[str, object]:
        """Read whichever per-chart UI controls are relevant to the CURRENTLY
        selected chart, the same defensive getattr pattern the _render_*
        methods already use, so the exported R script matches what's on
        screen (which sample the Pie chart is sliced to, which two metrics
        the Scatter plot compares, etc.)."""
        def _text(name, default):
            w = getattr(self, name, None)
            return w.currentText() if w is not None else default

        def _checked(name, default):
            w = getattr(self, name, None)
            return w.isChecked() if w is not None else default

        opts: Dict[str, object] = {}
        pie_sid = getattr(self, "_pie_sample", None)
        pie_sid = pie_sid.currentData() if pie_sid is not None else None
        opts["pie_col"] = f"reads_{pie_sid}" if pie_sid and pie_sid != "__all__" else "reads_total_calc"
        opts["dist_method"] = "jaccard" if _text("_pcoa_dist", "Bray-Curtis") == "Jaccard" else "bray"
        opts["alpha_metric"] = _text("_alpha_metric", "Shannon H'")
        opts["corr_method"] = "spearman" if _text("_corr_method", "Pearson") == "Spearman" else "pearson"
        opts["x_col"] = _R_METRIC_COL_MAP.get(_text("_sc_x", "reads"), "reads_total_calc")
        opts["y_col"] = _R_METRIC_COL_MAP.get(_text("_sc_y", "damage"), "damage")
        opts["box_type"] = _text("_box_type", "Box")
        box_metric = _text("_box_metric", "reads")
        opts["box_metric"] = box_metric if box_metric in ("reads", "damage", "breadth") else "reads"
        opts["stacked"] = _checked("_tier_stacked", False)
        opts["sdmg_type"] = _text("_sdmg_type", "Violin")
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

        header, rows = _build_export_rows(nodes, samples)
        csv_buf = io.StringIO()
        import csv as _csv
        w = _csv.writer(csv_buf)
        w.writerow(header)
        w.writerows(rows)
        csv_bytes = csv_buf.getvalue().encode("utf-8")

        opts = self._gather_chart_options()
        script = _build_r_script(
            chart, opts, samples, dict(_TIER_COLORS),
            fig_w=getattr(self, "_global_fig_w", 8.0), fig_h=getattr(self, "_global_fig_h", 5.0),
        )

        with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("data.csv", csv_bytes)
            zf.writestr("plot.R", script.encode("utf-8"))
            readme = (
                f"Fillet reproducible export — {chart}\n"
                "Files:\n"
                "  data.csv — taxon × sample read/metric matrix (reads_<sample>,\n"
                "             dmg_<sample> per-sample columns; tier/damage/breadth/\n"
                "             posterior are taxon-level aggregates)\n"
                "  plot.R   — standalone R script that reproduces this chart, no\n"
                "             Fillet installation required\n\n"
                "Requirements: R with the ggplot2 package\n"
                "  install.packages(\"ggplot2\")\n"
                "Usage: Rscript plot.R   (run from this directory)\n"
            )
            zf.writestr("README.txt", readme.encode("utf-8"))

        from qtpy.QtWidgets import QMessageBox
        QMessageBox.information(self, "Code Export", f"Saved reproducible archive to:\n{path}")

    # ── Visibility ────────────────────────────────────────────────────────────

    def showEvent(self, event) -> None:
        super().showEvent(event)
        self._refresh_chart()
