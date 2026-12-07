"""TaxonGraphicsTree — MEGAN7-style taxonomy tree using QGraphicsView.

Implements a Reingold-Tilford-style layout where each leaf = 1 unit of
horizontal space, internal nodes are centred over their children, and Y
depth increases downward.  Supports zoom (Ctrl+scroll), pan (middle-drag),
node selection, expand/collapse on double-click, and a context menu for
read extraction.
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Set, Tuple

from qtpy.QtWidgets import (
    QGraphicsView, QGraphicsScene, QGraphicsEllipseItem,
    QGraphicsLineItem, QGraphicsTextItem, QGraphicsItem,
    QGraphicsPolygonItem, QGraphicsPathItem,
    QMenu, QAction, QApplication, QWidget, QToolTip,
)
from qtpy.QtGui import (
    QPainter, QColor, QBrush, QPen, QFont, QPolygonF, QTransform,
    QWheelEvent, QMouseEvent, QContextMenuEvent, QDesktopServices,
    QPainterPath, QFontMetrics,
)
from qtpy.QtCore import Qt, QPointF, QRect, QRectF, QUrl, Signal, QTimeLine, QTimer

from .spider_widget import metrics_to_values as _spider_metrics_to_values
from .spider_widget import _is_na as _spider_is_na
from .spider_widget import _zone_solid as _spider_zone_solid

# Run context (authenticity_spokes.SpokeContext) for the mini spider glyphs; set
# once per opened .fillet by the main window. A 1-element list (not a bare
# global) so set_spoke_context() can rebind it without a `global` statement.
_SPOKE_CTX: list = [None]

# Longest line (in characters, whole row including the label column) of a node tooltip; long values are wrapped with
# explicit <br> so the tooltip stays about 480 px wide instead of running across monitors.
TOOLTIP_WRAP_CHARS = 64


def _wrap_html(text: str, width: int) -> str:
    """HTML-escape ``text`` and word-wrap it at ``width`` characters using explicit <br> (words are never split)."""
    import html as _h
    import textwrap as _tw
    lines = _tw.wrap(str(text), width=max(10, int(width)), break_long_words=False, break_on_hyphens=False) or [""]
    return "<br>".join(_h.escape(ln, quote=False) for ln in lines)


def set_spoke_context(ctx) -> None:
    """Register the SpokeContext used by every mini spider glyph built after this call."""
    _SPOKE_CTX[0] = ctx
from .spider_widget import _NA_RADIUS_FRAC as _SPIDER_NA_RADIUS_FRAC
from ..authenticity_spokes import worst_sample_tier_and_badge
from ..authenticity_spokes import TIER_SHORT as _TIER_SHORT, TIER_GLYPHS as _TIER_GLYPHS
from .. import tier_symbols as _tier_symbols
from .. import badges as _badges
from ..tier_symbols import paint_tier_symbol as _paint_tier_symbol, html_glyph as _tier_html_glyph  # noqa: F401
from ..authenticity_spokes import tier_fraction_text as _tier_fraction_text, node_tier_scheme as _node_tier_scheme
from ..authenticity_spokes import damage_counted as _spoke_damage_counted  # noqa: F401  (kept for importers)
from ..authenticity_spokes import (
    ca_scores as _ca_scores, spoke_angle_deg as _spoke_angle_deg, a_sector_deg as _a_sector_deg,
    SPOKE_NAMES as _SPOKE_NAMES_T, SPOKE_DISPLAY_ORDER as _SPOKE_DISPLAY_ORDER_T,
    GROUP_GAP_DEG as _GROUP_GAP_DEG_T, zone_for as _zone_for_t,
)
from ..authenticity_spokes import WEDGE_MIN_FRAC as _SPOKE_WEDGE_MIN_FRAC
from .main_window import (
    C_BORDER, C_DIM, C_GREEN, C_YELLOW, C_ORANGE, C_RED,
    C_TREE_BG, C_TREE_DIM,
    SAMPLE_PALETTE, _support_color, _max_reads_in_tree,
    RANK_ORDER, _SIM_CATEGORY_COLORS,
)

# ─── Layout constants ──────────────────────────────────────────────────────────
_V_SPACING = 70          # px between depth levels
_H_UNIT = 90             # px per leaf unit
_LABEL_OFFSET = 6        # px right of node circle edge
_MIN_RADIUS = 4       # zero-reads / pass-through nodes
_MIN_POS_RADIUS = 7  # minimum for any node with reads > 0
_MAX_RADIUS = 30     # maximum; large enough to show clear size differences
_BRANCH_WIDTH = 1.5

# Taxonomic ranks considered "structurally important" for label visibility.
# Nodes at these ranks always get labels even when they have no direct reads,
# so the user can orient themselves in the tree.
_MAJOR_RANKS: frozenset = frozenset({
    "genus", "family", "order", "class", "phylum",
    "kingdom", "superkingdom", "domain",
})


def _node_radius(reads: int, max_reads: int, scale_mode: str = "sqrt") -> float:
    """Map read count to a node radius in scene pixels.

    Nodes with zero reads get _MIN_RADIUS (small dot).
    Nodes with reads > 0 map from _MIN_POS_RADIUS (fewest reads) to _MAX_RADIUS
    (most reads) using the chosen scale mode, giving clear visual differentiation.
    """
    if max_reads <= 0 or reads <= 0:
        return _MIN_RADIUS
    if scale_mode == "linear":
        ratio = reads / max_reads
    elif scale_mode == "log":
        ratio = math.log1p(reads) / math.log1p(max_reads)
    else:  # sqrt (default)
        ratio = math.sqrt(reads) / math.sqrt(max_reads)
    # Map ratio to [_MIN_POS_RADIUS, _MAX_RADIUS] so any node with reads
    # is visibly larger than zero-read pass-through nodes.
    r = _MIN_POS_RADIUS + (_MAX_RADIUS - _MIN_POS_RADIUS) * ratio
    return max(_MIN_POS_RADIUS, min(_MAX_RADIUS, r))


#: Node outline: the fill colour darkened by this factor, drawn with this pen width. The one source for the tree nodes
#: and for the circular Legend swatches, so the two always look alike.
NODE_OUTLINE_DARKER = 140
NODE_OUTLINE_WIDTH = 1.2

#: Node-size controls (Legend tab): the scale multiplies every radius (1.0 = the original sizes); the mode is how the
#: read count maps to the radius. Defaults reproduce the sizes of earlier versions exactly.
NODE_SIZE_MODES = (("linear", "Linear"), ("sqrt", "Square root"), ("log", "Log"))
DEFAULT_NODE_SIZE_MODE = "sqrt"
NODE_SIZE_SCALE_MIN = 0.25
NODE_SIZE_SCALE_MAX = 3.0
DEFAULT_NODE_SIZE_SCALE = 1.0


def clean_node_size_mode(value) -> str:
    v = str(value or "").strip().lower()
    return v if v in dict(NODE_SIZE_MODES) else DEFAULT_NODE_SIZE_MODE


def clamp_node_size_scale(value) -> float:
    try:
        v = float(value)
    except (TypeError, ValueError):
        return DEFAULT_NODE_SIZE_SCALE
    if v != v:          # NaN
        return DEFAULT_NODE_SIZE_SCALE
    return max(0.1, min(8.0, v))     # wider than the slider: the +/- buttons on the tree may go beyond 25%-300%


def nice_read_counts(lo: int, hi: int, n: int = 5) -> List[int]:
    """Up to ``n`` round read counts (1, 2, 5 x 10^k) spanning ``lo``..``hi`` for the node-size key; the last entry is the
    true maximum (the node that sets the scale)."""
    lo = max(1, int(lo))
    hi = max(lo, int(hi))
    if lo == hi:
        return [hi]
    cands = sorted({m * 10 ** e for e in range(0, 13) for m in (1, 2, 5) if lo <= m * 10 ** e <= hi})
    if not cands:
        return [lo, hi]
    if cands[0] > lo * 2:
        cands.insert(0, lo)
    if hi > cands[-1]:
        if hi < cands[-1] * 1.5:
            cands[-1] = hi
        else:
            cands.append(hi)
    while len(cands) > max(2, n):         # thin evenly, always keeping the smallest and the largest
        keep = max(2, n)
        idx = sorted({round(i * (len(cands) - 1) / (keep - 1)) for i in range(keep)})
        cands = [cands[i] for i in idx]
    return cands


# ─── Internal tree layout node ────────────────────────────────────────────────

class _LayoutNode:
    """Wraps a raw taxon dict with layout information."""

    def __init__(self, data: dict, depth: int, parent: Optional["_LayoutNode"] = None):
        self.data = data
        self.depth = depth
        self.parent = parent
        self.children: List[_LayoutNode] = []
        self.x: float = 0.0   # set by layout pass (leaf units)
        self.y: float = 0.0   # set by layout pass (px)
        self.collapsed: bool = False
        # Per-node override so a user can force one specific node's label to
        # show regardless of the active label-visibility mode (2026-07-24) --
        # survives _relayout() (which reuses this same node object, not a
        # rebuilt tree) but intentionally resets on a genuinely new data load.
        self.force_show_label: bool = False
        self.reads: int = int((data.get("metrics") or {}).get("hard_reads") or 0)
        self.taxid: str = str(data.get("taxid") or "")
        self.name: str = data.get("name") or data.get("taxid") or "?"
        self.flags: list = data.get("flags") or []
        self.by_sample: Dict[str, int] = {}   # populated during load
        m = data.get("metrics") or {}
        # direct_hard_reads: reads assigned only to this node (not descendants).
        # Absent in older SQLite files (fallback 0 is safe — "direct" label shows nothing).
        self.direct_reads: int = int(m.get("direct_hard_reads") or 0)
        _top_tier = m.get("authenticity_tier")
        _top_badge = str(m.get("authenticity_badge") or "")
        if _top_tier is None:
            # Fall back to the worst tier across samples (same rule as the
            # payload rollup and spider widget) and that sample's badge.
            _top_tier, _sample_badge = worst_sample_tier_and_badge(m.get("by_sample") or {})
            if not _top_badge:
                _top_badge = _sample_badge
        self.authenticity_tier: Optional[int] = (
            int(_top_tier) if _top_tier is not None else None
        )
        self.authenticity_badge: str = _top_badge
        # The user's own T6 override (user_tier.py): authenticity_tier above is then the EFFECTIVE tier (6).
        self.user_tier_set: bool = bool(m.get("authenticity_tier_user"))
        self.computed_tier: Optional[int] = (
            (None if m.get("authenticity_tier_computed") is None else int(m.get("authenticity_tier_computed")))
            if self.user_tier_set else self.authenticity_tier
        )
        # Pre-computed metric scalars for support filtering
        from ..authenticity_spokes import node_mean_damage_score   # W41b (B7): pooled, non-blank, hard-read-weighted
        _dmg = node_mean_damage_score(m)
        self.mean_damage: float = _dmg
        self.mean_posterior: float = float(m.get("mean_posterior") or 0)
        self.breadth: float = float(m.get("best_reference_breadth") or 0)
        # Fossil/archaeofaunal support flag (age/site-resolved)
        _fos = bool(m.get("fos_support"))
        if not _fos:
            _by_s = m.get("by_sample") or {}
            _fos = any(bool((sm or {}).get("fos_support")) for sm in _by_s.values())
        self.fos_support: bool = _fos
        # Conflicted-read fraction — fraction of direct reads with cross-clade hits.
        # Near 0 = clean clade assignment; near 1 = reads hit multiple distant taxa (FP risk).
        # Aggregated across samples: max conflicted fraction seen in any sample.
        # A stored direct_hard_reads of 0 means "no direct reads": the fraction is undefined there, and the engine can leave a
        # stale value behind (windows_rank_promote zeroes the direct counts only, relic_lca.py:7008), so it is ignored.
        def _no_direct(d) -> bool:
            return d.get("direct_hard_reads") is not None and int(d.get("direct_hard_reads") or 0) == 0
        _dcf = 0.0 if _no_direct(m) else float(m.get("direct_conflicted_fraction") or 0.0)
        if _dcf == 0.0:
            _by_s = m.get("by_sample") or {}
            _dcf = max(
                (float((sm or {}).get("direct_conflicted_fraction") or 0.0) for sm in _by_s.values()
                 if not _no_direct(sm or {})),
                default=0.0,
            )
        self.direct_conflicted_fraction: float = _dcf
        # Ecological plausibility support — True when taxon found in GBIF/palaeo regional list.
        # Only meaningful when a --regional-taxa plausibility file was provided.
        _eco = bool(m.get("eco_support"))
        if not _eco:
            _by_s = m.get("by_sample") or {}
            _eco = any(bool((sm or {}).get("eco_support")) for sm in _by_s.values())
        self.eco_support: bool = _eco
        # Graduated plausibility-gate flags (Phase 4 of the graduated-plausibility
        # plan) -- whether either gate flagged this taxon, and the worst (lowest,
        # most severe) weight seen across samples, so the eco badge can show a
        # graduated warning state instead of only the binary eco_support presence
        # badge above. Both gates default off (enable_organelle_gap_filter/
        # enable_eco_implausibility_filter), so this flag can fire even when
        # composite_authenticity was never actually multiplied -- it reflects
        # what WOULD be penalized, matching plausibility_audit's own semantics.
        _eco_impl_flag = bool(m.get("eco_implausibility_flag"))
        _org_gap_flag = bool(m.get("organelle_gap_flag"))
        _eco_impl_weight = float(m.get("eco_implausibility_weight") if m.get("eco_implausibility_weight") is not None else 1.0)
        _org_gap_weight = float(m.get("organelle_gap_weight") if m.get("organelle_gap_weight") is not None else 1.0)
        if not (_eco_impl_flag or _org_gap_flag):
            _by_s = m.get("by_sample") or {}
            for sm in _by_s.values():
                sm = sm or {}
                if bool(sm.get("eco_implausibility_flag")):
                    _eco_impl_flag = True
                    _eco_impl_weight = min(_eco_impl_weight, float(sm.get("eco_implausibility_weight") or 1.0))
                if bool(sm.get("organelle_gap_flag")):
                    _org_gap_flag = True
                    _org_gap_weight = min(_org_gap_weight, float(sm.get("organelle_gap_weight") or 1.0))
        self.eco_implausibility_flag: bool = _eco_impl_flag
        self.organelle_gap_flag: bool = _org_gap_flag
        # The single worst (lowest) weight across whichever gate(s) fired, used to
        # scale the badge's warning intensity -- 1.0 (no-op) when neither fires.
        self.eco_gate_weight: float = min(
            _eco_impl_weight if _eco_impl_flag else 1.0,
            _org_gap_weight if _org_gap_flag else 1.0,
        )
        # Virtual (synthetic) node flags — set for the unclassified/excluded branch
        self.is_virtual_node: bool = bool(data.get("is_virtual_node"))
        self.virtual_category: str = str(data.get("virtual_category") or "")
        self.virtual_tooltip: str = str(data.get("virtual_tooltip") or "")
        # Deconvolution badge — sensitivity level used, or None if not deconvolved
        self.deconvolution_sensitivity: Optional[str] = data.get("deconvolution_sensitivity") or None
        # --simulation ground-truth grading (Phase E) — dominant category (by read
        # count) for this taxon, or None if this taxon was never a simulated taxon
        # (no data, not "unclassified" — see ViewerDB.payload()'s own guard against
        # attaching a category from an all-zero/empty tie).
        self.simulation_category: Optional[str] = m.get("simulation_category") or None
        # Species/ancestral split of the FP reads called at this node (a property
        # of the called taxon's rank) -- set whenever ANY FP read was called here,
        # None otherwise; it only tints the colour when the dominant category is
        # itself FP (see _sim_category_color).
        self.simulation_fp_specificity: Optional[str] = m.get("simulation_fp_specificity") or None
        self.simulation_n_simulated: int = int(m.get("simulation_n_simulated") or 0)
        # Called-here tallies ({category: n} of simulated reads CALLED at this
        # node, TN/unclassified excluded) -- drives the pie for mixed nodes.
        # simulation_colour_basis is "called" (new files), "truth" (legacy
        # truth-plurality colouring) or "" (no simulation data on this node).
        self.simulation_called: Dict[str, int] = {
            str(k): int(v) for k, v in (m.get("simulation_called") or {}).items() if int(v) > 0
        }
        self.simulation_called_n: int = int(m.get("simulation_called_n") or sum(self.simulation_called.values()))
        self.simulation_mixed: bool = bool(m.get("simulation_mixed"))
        self.simulation_colour_basis: str = str(m.get("simulation_colour_basis") or "")
        self.simulation_recall: float = float(m.get("simulation_recall") or 0.0)
        self.simulation_divergence: float = float(m.get("simulation_divergence") or 0.0)
        self.simulation_mean_tas: float = float(m.get("simulation_mean_tas") or 0.0)

    def visible_children(self) -> List["_LayoutNode"]:
        if self.collapsed:
            return []
        return self.children

    def _sim_subtree(self) -> tuple:
        """(called tallies, FP-specificity counts) of this node plus ALL
        descendants. Static for a loaded tree, so computed once and cached
        (collapse/expand never recomputes it)."""
        cached = self.__dict__.get("_cache_sim_subtree")
        if cached is None:
            tally: Dict[str, int] = dict(self.simulation_called)
            fp: Dict[str, int] = {}
            own_fp = tally.get("FP_moderate", 0) + tally.get("FP_severe", 0)
            if own_fp and self.simulation_fp_specificity:
                fp[self.simulation_fp_specificity] = own_fp
            for c in self.children:
                ct, cf = c._sim_subtree()
                for k, v in ct.items():
                    tally[k] = tally.get(k, 0) + v
                for k, v in cf.items():
                    fp[k] = fp.get(k, 0) + v
            cached = (tally, fp)
            self._cache_sim_subtree = cached
        return cached

    def sim_effective(self) -> tuple:
        """(category, fp_specificity, called tallies, mixed) as displayed for
        this node's CURRENT collapse state. An expanded node reports only the
        simulated reads called exactly at it; a collapsed node (its
        descendants are visually inside it) reports its own plus all hidden
        descendants' called reads. Only the called-here basis rolls up; the
        legacy truth basis is returned unchanged."""
        if not (self.collapsed and self.children and self.simulation_colour_basis != "truth"):
            return (self.simulation_category, self.simulation_fp_specificity,
                    self.simulation_called, self.simulation_mixed)
        tally, fp = self._sim_subtree()
        if not tally:
            return (None, None, {}, False)
        from ..simulation import CALLED_PURE_THRESHOLD, dominant_called_category
        dom, share = dominant_called_category(tally)
        spec = max(fp, key=fp.get) if fp else None
        return (dom, spec, tally, share < CALLED_PURE_THRESHOLD)

    def all_reads(self) -> int:
        """Sum reads of self and descendants (for filter pruning)."""
        if not hasattr(self, "_cache_all_reads"):
            total = self.reads
            for c in self.children:
                total += c.all_reads()
            self._cache_all_reads: int = total
        return self._cache_all_reads

    def max_node_reads(self) -> int:
        """Maximum reads at any single node in this subtree (for radius scaling)."""
        if not hasattr(self, "_cache_max_reads"):
            m = self.reads
            for c in self.children:
                m = max(m, c.max_node_reads())
            self._cache_max_reads: int = m
        return self._cache_max_reads

    def max_direct_reads(self) -> int:
        """Maximum direct_reads at any single node in this subtree."""
        if not hasattr(self, "_cache_max_direct"):
            m = self.direct_reads
            for c in self.children:
                m = max(m, c.max_direct_reads())
            self._cache_max_direct: int = m
        return self._cache_max_direct


def _subtree_taxids(data: dict) -> Set[str]:
    """Collect all taxids in the data subtree (for focus filtering)."""
    result: Set[str] = set()
    tid = str(data.get("taxid") or "")
    if tid:
        result.add(tid)
    for child in data.get("children") or []:
        result |= _subtree_taxids(child)
    return result


def _iter_subtree_dicts(data: dict):
    """Yield the raw taxon dict and every descendant dict (iterative)."""
    stack = [data]
    while stack:
        d = stack.pop()
        yield d
        stack.extend(d.get("children") or [])


def _layout_subtree_taxids(node: "_LayoutNode") -> List[str]:
    """Collect all taxids in a _LayoutNode subtree (for collapsed-node panel queries)."""
    result = [node.taxid]
    for child in node.children:
        result.extend(_layout_subtree_taxids(child))
    return result


def node_scopes_to_samples(data: dict, selected_samples: List[str]) -> bool:
    """Whether a payload node's reads should be restricted to
    *selected_samples*. Real taxa always are. Virtual (__unclassified__ etc.)
    nodes are too when they carry a per-sample breakdown; files written
    before that breakdown existed have only all-sample totals, which are
    shown as-is -- except with no sample selected, where nothing is."""
    if not data.get("is_virtual_node"):
        return True
    if not selected_samples:
        return True
    return "by_sample" in (data.get("metrics") or {})


def _build_layout_tree(
    data: dict,
    depth: int = 0,
    parent: Optional[_LayoutNode] = None,
    selected_samples: Optional[List[str]] = None,
    focus_taxids: Optional[Set[str]] = None,
    support_filter: str = "all",
    evidence_filter: Optional[tuple] = None,
) -> Optional[_LayoutNode]:
    """Recursively build _LayoutNode tree, pruning nodes with no reads.

    focus_taxids: if set, only keep nodes whose taxid is in the set OR that
    have at least one descendant in the set (ancestor path nodes are kept to
    maintain tree structure).
    support_filter: multi-metric threshold key from _SUPPORT_LEVELS; leaf
    nodes that fail the threshold are pruned (internal nodes kept when a
    descendant passes).
    evidence_filter: optional (max_tier, min_reads, basis) display filter (gui.evidence_filter); a node that fails it is
    pruned unless a descendant is kept (ancestors stay so the tree is connected); the root and the Unclassified branch
    are never pruned.
    """
    node = _LayoutNode(data, depth, parent)

    # Compute per-sample reads filtered to selected_samples
    by_sample_raw = (data.get("metrics") or {}).get("by_sample") or {}
    if selected_samples is not None and node_scopes_to_samples(data, selected_samples):
        node.by_sample = {
            sid: int((m or {}).get("hard_reads") or 0)
            for sid, m in by_sample_raw.items()
            if sid in selected_samples
        }
        node.reads = sum(node.by_sample.values())
        if node.is_virtual_node:
            node.direct_reads = sum(
                int((m or {}).get("direct_hard_reads") or 0)
                for sid, m in by_sample_raw.items() if sid in selected_samples
            )
    else:
        node.by_sample = {
            sid: int((m or {}).get("hard_reads") or 0)
            for sid, m in by_sample_raw.items()
        }
        node.reads = int((data.get("metrics") or {}).get("hard_reads") or 0)

    # When focus_taxids is set: once we're inside a focused subtree, pass None
    # so all descendants are included; otherwise propagate the filter.
    this_tid = str(data.get("taxid") or "")
    child_focus = None if (focus_taxids is None or this_tid in (focus_taxids or set())) else focus_taxids

    for child_data in (data.get("children") or []):
        child_node = _build_layout_tree(
            child_data, depth + 1, node, selected_samples, child_focus, support_filter, evidence_filter
        )
        if child_node is not None:
            node.children.append(child_node)

    # Focus filter: prune if this node is not in focus AND has no focused descendants
    if focus_taxids is not None and this_tid not in focus_taxids:
        if not node.children:
            return None   # leaf not in focus — prune

    # Read-based prune: keep node only if it or its subtree has reads
    if node.reads == 0 and not node.children:
        return None

    # Support filter: prune leaf nodes that fail the multi-metric threshold.
    # Internal nodes (with children) are kept as long as a descendant passed.
    if support_filter != "all" and not node.children:
        if not _node_passes_support(node, support_filter):
            return None

    # Evidence-tier / read-count display filter (toolbar). A node with a shown descendant stays as its ancestor.
    if evidence_filter is not None and not node.children and parent is not None and not node.is_virtual_node:
        from .evidence_filter import node_passes_evidence
        _had_kids = bool(data.get("children"))
        _direct = node.direct_reads if (_had_kids or node.direct_reads) else node.reads
        if not node_passes_evidence(node.authenticity_tier, _direct, node.reads, *evidence_filter):
            return None

    # Infer direct_reads for leaf nodes in old SQLite files (pre-direct_hard_reads).
    # For a leaf with no children, every read is direct by definition.
    if not node.children and node.direct_reads == 0 and node.reads > 0:
        node.direct_reads = node.reads

    return node


# ─── Reingold-Tilford leaf-counting layout ────────────────────────────────────

def _count_all_leaves(node: _LayoutNode) -> int:
    """Count leaves in the FULL tree (ignoring collapse state)."""
    if not node.children:
        return 1
    return sum(_count_all_leaves(c) for c in node.children)


def _apply_auto_collapse(root: _LayoutNode, max_depth: int = 5) -> None:
    """For large trees (> 100 leaves), collapse all internal nodes at depth >= max_depth."""
    if _count_all_leaves(root) <= 100:
        return  # Small tree — show everything expanded

    def _collapse(node: _LayoutNode) -> None:
        if node.children:
            node.collapsed = node.depth >= max_depth
            if not node.collapsed:
                for c in node.children:
                    _collapse(c)
    _collapse(root)


def _smart_collapse_node(
    node: _LayoutNode,
    min_reads: int,
    large_tree: bool,
    depth_cap: int,
) -> bool:
    """Recursively decide collapse state.  Returns True if this subtree contains
    at least one well-supported (non-critical-flag, reads >= min_reads) node."""
    # Virtual nodes (unclassified branch) are always kept expanded
    if node.is_virtual_node:
        node.collapsed = False
        for child in node.children:
            _smart_collapse_node(child, min_reads, large_tree, depth_cap)
        return True
    # Hard depth cap — always collapse below this level
    if node.depth >= depth_cap:
        if node.children:
            node.collapsed = True
        return False

    # "phylo_isolated" removed: relic_lca.py's summarize_assignments() never
    # writes that flag (grepped every flags.append(...) call there) -- it was
    # dead, always-false code, silently making low_read_support the only real
    # flag this check ever caught.
    _CRITICAL = {"low_read_support"}
    node_is_good = (
        node.reads >= min_reads
        and not any(f in _CRITICAL for f in node.flags)
    )

    if not node.children:
        return node_is_good

    # Recurse into children first
    any_child_good = False
    for child in node.children:
        child_good = _smart_collapse_node(child, min_reads, large_tree, depth_cap)
        any_child_good = any_child_good or child_good

    # Collapse if neither this node nor any descendant is well-supported
    if not node_is_good and not any_child_good:
        node.collapsed = True
    else:
        node.collapsed = False

    return node_is_good or any_child_good


def _apply_smart_collapse(root: _LayoutNode, min_reads: int = 3) -> None:
    """Collapse subtrees that contain only low-quality / critically-flagged
    assignments.  Well-supported nodes (reads >= min_reads, no critical flags)
    are kept expanded so the user can explore their children.

    Critical flags that trigger collapse consideration:
        ``low_read_support``, ``phylo_isolated``

    Non-critical (kept expanded regardless):
        ``conflicted_reads_present``, ``incongruent_with_dominant``,
        ``high_entropy_family``, etc.
    """
    too_large = _count_all_leaves(root) > 200
    depth_cap = 6 if too_large else 8
    _smart_collapse_node(root, min_reads, too_large, depth_cap)


def _count_leaves(node: _LayoutNode) -> int:
    vis = node.visible_children()
    if not vis:
        return 1
    return sum(_count_leaves(c) for c in vis)


def _assign_x(node: _LayoutNode, offset: float = 0.0) -> float:
    """Assign x positions (in leaf units). Returns total width consumed."""
    vis = node.visible_children()
    if not vis:
        node.x = offset + 0.5
        return 1.0
    x = offset
    for c in vis:
        w = _assign_x(c, x)
        x += w
    node.x = (vis[0].x + vis[-1].x) / 2.0
    return x - offset


def _assign_y(node: _LayoutNode, v_spacing: float = _V_SPACING) -> None:
    node.y = float(node.depth * v_spacing)
    for c in node.children:   # recurse all children (even collapsed, we need their coords)
        _assign_y(c, v_spacing)


def _max_depth(node: _LayoutNode) -> int:
    """Return max visible depth in this subtree."""
    vis = node.visible_children()
    if not vis:
        return node.depth
    return max(_max_depth(c) for c in vis)


def _assign_y_dendrogram(node: _LayoutNode, max_depth: int,
                          v_spacing: float = _V_SPACING) -> None:
    """Right-align leaves: leaf Y = max_depth * v_spacing, internal Y pushed up."""
    vis = node.visible_children()
    if not vis:
        node.y = float(max_depth * v_spacing)
    else:
        for c in node.children:
            _assign_y_dendrogram(c, max_depth, v_spacing)
        child_ys = [c.y for c in vis]
        node.y = min(child_ys) - v_spacing


# ─── Multi-metric support levels ──────────────────────────────────────────────
# Each preset defines: (min_reads, min_damage, min_posterior, max_tier, flagged_only)
# A leaf node is pruned from the tree when it fails ALL of the criteria.
# Internal (pass-through) nodes are kept as long as a descendant passes.

_SUPPORT_LEVELS: Dict[str, dict] = {
    "all":      {"reads": 0,   "damage": 0.00, "posterior": 0.00, "tier": 99, "flagged": False},
    "minimal":  {"reads": 3,   "damage": 0.00, "posterior": 0.00, "tier": 99, "flagged": False},
    "low":      {"reads": 10,  "damage": 0.00, "posterior": 0.00, "tier": 99, "flagged": False},
    "moderate": {"reads": 10,  "damage": 0.02, "posterior": 0.70, "tier":  5, "flagged": False},
    "confident":{"reads": 20,  "damage": 0.05, "posterior": 0.80, "tier":  4, "flagged": False},
    "high":     {"reads": 50,  "damage": 0.10, "posterior": 0.85, "tier":  3, "flagged": False},
    "flagged":  {"reads": 0,   "damage": 0.00, "posterior": 0.00, "tier": 99, "flagged": True},
}


def _node_passes_support(node: "_LayoutNode", sf: str) -> bool:
    """Return True if the node meets the minimum support threshold for level sf."""
    if node.is_virtual_node:
        return True  # always show the unclassified/excluded branch, regardless of filter --
        # virtual leaves have no real mean_damage/mean_posterior (always 0), so they would
        # otherwise fail every "moderate"/"confident"/"high" preset and silently vanish.
    if sf not in _SUPPORT_LEVELS:
        return True
    lvl = _SUPPORT_LEVELS[sf]
    if lvl["flagged"]:
        return len(node.flags) > 0
    if node.reads < lvl["reads"]:
        return False
    tier = node.authenticity_tier
    if tier is not None:
        # lvl["tier"] == 99 ("all"/"minimal"/"low"/"flagged" presets) is a
        # deliberate "no tier constraint at all" sentinel -- those presets
        # must keep showing tier-0 (flagged/rejected) taxa same as anything
        # else. For a REAL threshold (moderate/confident/high), tier 0 is
        # the WORST classification and must never satisfy it, even though
        # 0 < lvl["tier"] numerically -- a raw `tier > lvl["tier"]`
        # comparison let tier-0 taxa pass "Confident"/"High" filters that
        # real tier 4/5 taxa correctly fail.
        if lvl["tier"] < 99 and tier == 0:
            return False
        if tier > lvl["tier"]:
            return False
    # For damage/posterior: pass if EITHER metric meets threshold (OR logic),
    # or if the threshold is 0 (no constraint).
    dmg_ok = (lvl["damage"] == 0) or (node.mean_damage >= lvl["damage"])
    post_ok = (lvl["posterior"] == 0) or (node.mean_posterior >= lvl["posterior"])
    if lvl["damage"] > 0 or lvl["posterior"] > 0:
        return dmg_ok or post_ok
    return True


# ─── Graphics items ────────────────────────────────────────────────────────────

# Tier-mode node fill = the tier SYMBOL colours (one variable, one colour code: tier 1 is gold everywhere).
# Source of truth: tier_symbols.palette() / FLAG_RED.
_AUTH_TIER_COLORS = {
    1: QColor(_tier_symbols.fill_colour(1)),   # gold
    2: QColor(_tier_symbols.fill_colour(2)),   # silver
    3: QColor(_tier_symbols.fill_colour(3)),   # sky blue
    4: QColor(_tier_symbols.fill_colour(4)),   # reddish purple
    5: QColor(_tier_symbols.fill_colour(5)),   # grey
    0: QColor(_tier_symbols.FLAG_RED),         # red    — flagged (c5 / legacy files)
    6: QColor(_tier_symbols.FLAG_RED),         # red    — flagged (scheme c6, W24)
}


# "simulation": flat colour when pure, pie of category proportions when mixed.
# "simulation_flat": always the dominant category's flat colour.
_SIM_COLOR_MODES = ("simulation", "simulation_flat")
_SIM_PIE_MAX_SLICES = 6        # == number of called-here categories
_SIM_PIE_MIN_FRACTION = 0.02   # slivers under 2% of the node are not drawn (still in the tooltip)
_SIM_CALLED_ORDER = ("TP_exact", "TP_conservative", "pTP", "near_TP", "FP_moderate", "FP_severe")
_SIM_TOOLTIP_LABELS = {
    "TP_exact": "exact species", "TP_conservative": "stopped at parent species",
    "pTP": "correct ancestor", "near_TP": "right genus, wrong species",
    "FP_moderate": "wrong (same order/class)", "FP_severe": "wrong (other phylum/kingdom)",
}


def _sim_category_color(category: str, fp_specificity: Optional[str] = None) -> "QColor":
    if fp_specificity:
        specific_key = f"{category}_{fp_specificity}"
        if specific_key in _SIM_CATEGORY_COLORS:
            return _SIM_CATEGORY_COLORS[specific_key]
    return _SIM_CATEGORY_COLORS.get(category, C_BORDER)


def _sim_pie_slices(node: "_LayoutNode") -> List[tuple]:
    """Precomputed pie for a mixed called-here node: [(QColor, start16, span16)].

    Empty (=> flat colour) unless the node is mixed and has >= 2 categories
    above the sliver threshold. Computed once per node when its item is built,
    never per paint.
    """
    _cat, fp_spec, called, mixed = node.sim_effective()
    if not mixed or node.simulation_colour_basis == "truth":
        return []
    total = sum(called.values())
    if total <= 0:
        return []
    cats = [
        (c, called[c]) for c in _SIM_CALLED_ORDER
        if called.get(c, 0) / total >= _SIM_PIE_MIN_FRACTION
    ][:_SIM_PIE_MAX_SLICES]
    if len(cats) < 2:
        return []
    shown = sum(n for _, n in cats)
    slices = []
    angle = 90 * 16
    for i, (c, n) in enumerate(cats):
        span = int(round(-360 * 16 * n / shown))   # clockwise from 12 o'clock
        if i == len(cats) - 1:
            span = -(360 * 16) - (angle - 90 * 16)  # close the circle exactly
        slices.append((_sim_category_color(c, fp_spec), angle, span))
        angle += span
    return slices


def _metric_color(
    node: "_LayoutNode",
    color_by: str,
    sample_colors: Optional[Dict[str, "QColor"]] = None,
) -> "QColor":
    """Return the fill color for a node given the current color-by mode."""
    m = node.data.get("metrics") or {}
    if color_by == "damage":
        if node.reads == 0:
            return C_BORDER
        # ONE scale: the node's Damage SPOKE value (lower 95% Wilson bound of the terminal C->T / G->A excess over the
        # interior background, piecewise-mapped to 0-1 by authenticity_spokes._damage_terms for this run's alignment
        # mode) painted with the spoke's own five zone colours. NaN = not assessable (< 20 terminal observations, full
        # UDG, no alignment strings): neutral grey, never the red of an assessed zero excess.
        v = _spider_metrics_to_values(m, _SPOKE_CTX[0])[0]
        return _spider_zone_solid(v)
    if color_by == "tier":
        tier = node.authenticity_tier
        return _AUTH_TIER_COLORS.get(tier, C_DIM) if tier is not None else C_DIM
    if color_by == "blank":
        blank = float(m.get("blank_fraction") or 0)
        if node.reads == 0:
            return C_BORDER
        if blank >= 0.3:
            return C_RED
        if blank >= 0.1:
            return C_ORANGE
        if blank > 0:
            return C_YELLOW
        return C_GREEN
    if color_by == "posterior":
        post = float(m.get("mean_posterior") or 0)
        if node.reads == 0:
            return C_BORDER
        # ONE scale: the node's Posterior SPOKE value ((mean posterior - 0.80) / 0.20) painted with the spoke's own
        # five zone colours, exactly like the RELIC wedge and the Authentication tab's posterior plot.
        from ..authenticity_spokes import posterior_spoke_value
        return _spider_zone_solid(posterior_spoke_value(post))
    if color_by in _SIM_COLOR_MODES:
        _cat, _spec, _called, _mixed = node.sim_effective()
        if _cat is None:
            return C_BORDER  # no simulated read called here -- distinct from "unclassified"
        return _sim_category_color(_cat, _spec)
    if color_by == "sample" and sample_colors:
        # Color by dominant sample (the one contributing the most reads)
        by_s = node.by_sample
        if by_s:
            dominant = max(by_s, key=lambda sid: by_s.get(sid, 0))
            return sample_colors.get(dominant, _support_color(node.flags, node.reads))
    # default: "support"
    return _support_color(node.flags, node.reads)


_CMP_A_COLOR  = QColor("#3498e0")   # logo blue   — more reads in sample A
_CMP_B_COLOR  = QColor("#e08028")   # logo orange — more reads in sample B
_CMP_EQ_COLOR = QColor("#2c3a4a")   # navy-grey   — roughly equal


def _comparison_color(node: "_LayoutNode", sample_a: str, sample_b: str) -> "QColor":
    """Return A>B / B>A / equal color for comparison mode."""
    ra = node.by_sample.get(sample_a, 0)
    rb = node.by_sample.get(sample_b, 0)
    if ra == 0 and rb == 0:
        return C_BORDER
    if ra == rb:
        return _CMP_EQ_COLOR
    ratio = ra / (ra + rb) if (ra + rb) > 0 else 0.5
    # Blue for A-dominant, orange for B-dominant; intensity scales with imbalance
    if ratio > 0.5:
        strength = (ratio - 0.5) * 2.0   # 0..1
        return _CMP_A_COLOR.lighter(int(100 + 60 * (1 - strength)))
    else:
        strength = (0.5 - ratio) * 2.0
        return _CMP_B_COLOR.lighter(int(100 + 60 * (1 - strength)))


class _BadgeConfig:
    """Badge display settings shared by every node of one tree view (families on, size in px, detail, intensity)."""

    def __init__(self, view=None):
        self.view = view
        self.families = frozenset(_badges.FAMILIES)
        self.size: int = _badges.DEFAULT_SIZE
        self.detail: str = _badges.DEFAULT_DETAIL
        self.intensity: int = _badges.DEFAULT_INTENSITY

    def zoom(self) -> float:
        try:
            return float(self.view.transform().m11()) if self.view is not None else 1.0
        except Exception:
            return 1.0


class _BadgeStripItem(QGraphicsItem):
    """The node's badges, laid out AROUND the node rim: a child item at a CONSTANT screen size (ItemIgnoresTransformations)
    whose origin is the node centre. The tier symbol sits on the rim at the upper right, the other families at fixed
    angular slots clockwise from it (review lower right, ecological context lower left, read caveats upper left; see
    ``badges.SLOT_ANGLES``). Every badge has the same pixel size at any zoom / node radius; for a tiny node they are moved
    radially outward so they still touch the rim but never cover the node centre. One item paints and hit-tests all of the
    node's badges via ``badges.paint_badge``, the same painter the Legend uses. What is drawn depends on the detail setting
    and the zoom (level of detail)."""

    def __init__(self, node_item: "_NodeItem", badges_list, cfg: _BadgeConfig):
        super().__init__(node_item)
        self.setFlag(QGraphicsItem.ItemIgnoresTransformations, True)
        self.setAcceptedMouseButtons(Qt.NoButton)   # clicks fall through to the view's own hit-testing
        self.setAcceptHoverEvents(True)             # hovering a badge shows the node's caption card
        self._node = node_item
        self._badges = list(badges_list)
        self._cfg = cfg

    # -- level of detail -------------------------------------------------------------------------------------
    def focused(self) -> bool:
        n = self._node
        return bool(n.isSelected() or n._selected_override or n._multi_selected or n._hovered)

    def overview(self) -> bool:
        return _badges.is_overview(self._cfg.zoom())

    def shown(self) -> list:
        return _badges.visible_badges(self._badges, self._cfg.families, self._cfg.detail,
                                      overview=self.overview(), focused=self.focused())

    def badge_px(self) -> float:
        """Drawn size in screen pixels (overview badges are slightly smaller)."""
        s = float(self._cfg.size)
        if self._cfg.detail != "all" and self.overview() and not self.focused():
            s *= _badges.OVERVIEW_SCALE
        return s

    # -- geometry (screen pixels relative to the node centre; the item ignores the view transform) ---------------
    def rim_px(self) -> float:
        """The node radius in screen pixels at the current zoom."""
        return float(self._node._radius) * self._cfg.zoom()

    def _n_total(self) -> int:
        return sum(1 for b in self._badges if b.family in self._cfg.families)

    def centres(self, shown=None) -> list:
        """[(badge, cx, cy)] of the currently shown badges (screen px relative to the node centre)."""
        shown = self.shown() if shown is None else shown
        if not shown:
            return []
        pos = _badges.rim_layout([b.family for b in shown], self.rim_px(), float(self._cfg.size), self._n_total())
        return [(b, cx, cy) for b, (_f, cx, cy) in zip(shown, pos)]

    def half_extent(self, badge) -> float:
        return _badges.badge_extent(badge.family, self.badge_px())

    def boundingRect(self) -> QRectF:
        fams = [b.family for b in self._badges if b.family in self._cfg.families]
        if not fams:
            return QRectF()
        rects = _badges.rim_rects(fams, self.rim_px(), float(self._cfg.size), len(fams), pad=3.0)
        l = min(r[1] for r in rects)
        t = min(r[2] for r in rects)
        rr = max(r[3] for r in rects)
        bb = max(r[4] for r in rects)
        return QRectF(l, t, rr - l, bb - t)

    def shape(self) -> QPainterPath:
        path = QPainterPath()
        for b, cx, cy in self.centres():
            h = self.half_extent(b)
            path.addEllipse(QPointF(cx, cy), h, h)
        return path

    def paint(self, painter, option=None, widget=None) -> None:
        shown = self.shown()
        if not shown:
            return
        painter.setOpacity(max(0.0, min(1.0, self._cfg.intensity / 100.0)))
        size = self.badge_px()
        for b, cx, cy in self.centres(shown):
            _badges.paint_badge(painter, b.family, b.state, cx, cy, size, user_set=b.user_set)

    def geometry_changed(self) -> None:
        """Zoom / node radius / settings changed: the rim position in pixels moved."""
        self.prepareGeometryChange()
        self.update()

    # -- forward hover to the node so the caption card (tooltip) works over the strip too ------------------------
    def hoverEnterEvent(self, event) -> None:
        self._node.hoverEnterEvent(event)

    def hoverLeaveEvent(self, event) -> None:
        self._node.hoverLeaveEvent(event)


class _NodeItem(QGraphicsEllipseItem):
    """A clickable node circle (pie chart or coxcomb for multi-sample).

    Labels are attached as child QGraphicsTextItem items so they move with
    the node during animations and receive click-through to the parent node.
    """

    def __init__(self, layout_node: _LayoutNode, radius: float,
                 color: QColor, sample_colors: Dict[str, QColor],
                 review_mark: str = "", display_mode: str = "pie",
                 ltr_layout: bool = False, dark_taxon: bool = False,
                 color_by: str = "support",
                 badge_cfg: Optional[_BadgeConfig] = None, rim_extra: float = 0.0):
        super().__init__(-radius, -radius, radius * 2, radius * 2)
        self._strip: Optional[_BadgeStripItem] = None
        self._hovered = False
        self.layout_node = layout_node
        self._dark_taxon = dark_taxon
        self._color = _DARK_TAXON_COLOR if dark_taxon else color
        self._radius = radius
        self._sample_colors = sample_colors
        self._review_mark = review_mark
        self._display_mode = display_mode   # "pie" | "coxcomb" | "spider"
        self._auth_badge = layout_node.authenticity_badge
        self._auth_tier = layout_node.authenticity_tier
        self._fos_support = layout_node.fos_support
        self._deconv_sensitivity: Optional[str] = layout_node.deconvolution_sensitivity
        self._conflicted_fraction: float = layout_node.direct_conflicted_fraction
        self._eco_support: bool = layout_node.eco_support
        self._eco_gate_flagged: bool = (
            layout_node.eco_implausibility_flag or layout_node.organelle_gap_flag
        )
        self._eco_gate_weight: float = layout_node.eco_gate_weight
        self._ltr_layout = ltr_layout
        self._is_virtual_node: bool = layout_node.is_virtual_node
        if self._is_virtual_node:
            # Override color for virtual nodes — ignore the passed-in color
            self._color = _VIRTUAL_NODE_COLOR
            self._dark_taxon = False
        self.setFlag(QGraphicsItem.ItemIsSelectable, True)
        self.setAcceptHoverEvents(True)
        self.setCursor(Qt.PointingHandCursor)
        self._selected_override = False
        self._multi_selected = False
        self._search_match = False
        self._label_item: Optional[QGraphicsTextItem] = None

        # Pre-compute spider spoke values (matches spider_widget's spoke set/order)
        m = layout_node.data.get("metrics") or {}
        # (same shared authenticity_spokes code + the per-file run context the
        # main window registers via set_spoke_context(), so the mini glyph agrees
        # with the full spider chart and the PDF)
        self._spider_vals: List[float] = _spider_metrics_to_values(m, _SPOKE_CTX[0])
        # Damage measured but NOT scored (undamaged library): the mini glyph draws it
        # in the same grey/hatched true-length style as the full chart, never red.
        # C / A from the SAME shared function as the big chart and the PDF (never own maths).
        self._spider_ca = _ca_scores(self._spider_vals, m, _SPOKE_CTX[0])
        self._spider_dmg_muted: bool = bool(
            self._spider_vals and not _spider_is_na(self._spider_vals[0])
            and self._spider_ca.damage_state in ("no_reference", "mixed", "inconclusive", "na"))

        sample_counts = [(sid, cnt) for sid, cnt in layout_node.by_sample.items() if cnt > 0]
        self._is_pie = (color_by == "sample") and len(sample_counts) > 1 and bool(sample_colors)
        self._pie_slices = sample_counts if self._is_pie else []
        # Simulation called-here pie: only nodes that are actually mixed get
        # one (built once here, not per paint); pure nodes stay flat circles.
        self._sim_slices: List[tuple] = (
            _sim_pie_slices(layout_node) if color_by == "simulation" else []
        )

        if not self._is_pie:
            self.setBrush(QBrush(color))
            self.setPen(QPen(color.darker(NODE_OUTLINE_DARKER), NODE_OUTLINE_WIDTH))

        # Rim badges (badges.py): ordered data model + ONE child item at constant screen size beside the node.
        self._badge_list = _badges.node_badges(layout_node, review_mark)
        if badge_cfg is not None and self._badge_list:
            self._strip = _BadgeStripItem(self, self._badge_list, badge_cfg)
            self._strip.setPos(0.0, 0.0)     # origin = node centre; badges sit on the rim (rim_extra: legacy, unused)

    def badge_list(self):
        return list(self._badge_list)

    def update(self, *args) -> None:      # keep the strip (level of detail follows selection/hover) in step
        super().update(*args)
        strip = getattr(self, "_strip", None)
        if strip is not None:
            strip.update()

    def itemChange(self, change, value):
        out = super().itemChange(change, value)
        if change == QGraphicsItem.ItemSelectedHasChanged:
            strip = getattr(self, "_strip", None)
            if strip is not None:
                strip.update()
        return out

    def set_label(self, text: str, font: QFont, color: QColor,
                  offset_x: float, offset_y: float) -> None:
        """Attach a text label as a child item at the given node-relative offset."""
        lbl = QGraphicsTextItem(text, self)
        lbl.setFont(font)
        lbl.setDefaultTextColor(color)
        lbl.setPos(offset_x, offset_y)
        lbl.setFlag(QGraphicsItem.ItemIsSelectable, False)
        lbl.setAcceptedMouseButtons(Qt.NoButton)  # pass clicks through to scene
        self._label_item = lbl

    def hoverEnterEvent(self, event) -> None:
        """Show tooltip immediately on hover — bypasses the OS delay. Hovering also shows the node's full badge set."""
        self._hovered = True
        self.update()
        tip = self.toolTip()
        if tip:
            sp = event.screenPos()
            # screenPos() returns QPoint in some PyQt5 builds, QPointF in others
            pos = sp.toPoint() if hasattr(sp, "toPoint") else sp
            from .tooltip_manager import show_text as _show_text
            _show_text(pos, tip, self.scene().views()[0].viewport() if self.scene() and self.scene().views() else None)
        super().hoverEnterEvent(event)

    def hoverLeaveEvent(self, event) -> None:
        self._hovered = False
        self.update()
        from .tooltip_manager import hide_text as _hide_text
        _hide_text()
        super().hoverLeaveEvent(event)

    def set_search_match(self, matched: bool) -> None:
        if self._search_match != matched:
            self._search_match = matched
            self.update()

    def set_multi_selected(self, state: bool) -> None:
        if self._multi_selected != state:
            self._multi_selected = state
            self.update()

    def _draw_spider_node(self, painter: "QPainter", r: float) -> None:
        """Draw a mini spider/radar web node (replaces pie/coxcomb when display_mode='spider').

        RELIC C/A (v4): spokes in DISPLAY order (Damage and Blank ctrl adjacent at the top, the
        same angles as the big chart via authenticity_spokes.spoke_angle_deg); the tier-coloured
        border circle is replaced by the split ring: an A arc over Damage + Blank ctrl and a C arc
        over the other five spokes, each in its own zone colour (1.6 px at r >= 10, 1.2 px below;
        10 degree gap + boundary ticks only at r >= 10; the arcs abut below that). Below r = 6 only
        the C circle is drawn (too small for two arcs; the tooltip carries both). The polygon fill
        keeps the authenticity-tier colour (the glyph's tier encoding). C/A come from
        ca_scores() (the shared implementation), never from glyph-local maths."""
        n = len(self._spider_vals)
        if n == 0 or r < 4:
            return
        names = list(_SPOKE_NAMES_T)
        order = list(_SPOKE_DISPLAY_ORDER_T)
        idx = [names.index(nm) for nm in order]

        def ang(name: str) -> float:
            return -math.pi / 2 + math.radians(_spoke_angle_deg(name))

        tier   = self._auth_tier or 0
        # Reuses the canonical tier palette (also used by auth_panel.py's
        # _TIER_COLORS) instead of a separate inline dict -- that dict had
        # tier 0 ("Rejected") and tier 5 ("Uncertain") swapped relative to
        # every other tier-colour consumer in the GUI, so a flagged taxon's
        # mini spider glyph showed grey instead of red.
        base_col  = _AUTH_TIER_COLORS.get(tier, self._color)
        grid_col  = QColor("#2c3a4a")
        fill_col  = QColor(base_col); fill_col.setAlpha(70)
        edge_col  = QColor(base_col); edge_col.setAlpha(220)

        if r >= 6:
            # Web rings (0.33, 0.67, 1.0)
            painter.setBrush(Qt.NoBrush)
            painter.setPen(QPen(grid_col, 0.7))
            for frac in (0.33, 0.67, 1.0):
                ring = QPolygonF()
                for nm in order:
                    a = ang(nm)
                    ring.append(QPointF(frac * r * math.cos(a), frac * r * math.sin(a)))
                ring.append(ring[0])
                painter.drawPolygon(ring)

            # Spokes
            painter.setPen(QPen(grid_col, 0.6))
            for nm in order:
                a = ang(nm)
                painter.drawLine(QPointF(0, 0), QPointF(r * math.cos(a), r * math.sin(a)))

        # Data polygon. NaN spoke values ("not applicable/unmeasurable" -- see
        # authenticity_spokes.metrics_to_values's docstring, e.g. Coverage on
        # a coordinate-free row) get a FIXED neutral radius instead of
        # max(0.05, v), which silently collapses to the near-zero floor for
        # NaN (comparisons against NaN are always False) -- visually
        # indistinguishable from "genuinely near-zero evidence", the opposite
        # of "unmeasurable". Reuses spider_widget's own NA radius constant so
        # the mini tree glyph and the full spider chart agree on what "N/A"
        # looks like.
        poly = QPolygonF()
        for nm, i in zip(order, idx):
            v = self._spider_vals[i]
            a = ang(nm)
            r_v = (_SPIDER_NA_RADIUS_FRAC if _spider_is_na(v) else max(0.05, v)) * r
            poly.append(QPointF(r_v * math.cos(a), r_v * math.sin(a)))
        poly.append(poly[0])
        painter.setBrush(QBrush(fill_col))
        painter.setPen(QPen(edge_col, 1.2))
        painter.drawPolygon(poly)

        # Damage measured but not judged (no damaged reference): grey hatched wedge at
        # its TRUE length (0% = sliver at the centre), same style as the full chart.
        if getattr(self, "_spider_dmg_muted", False) and self._spider_vals:
            half = math.pi / n
            a0 = ang("Damage")
            wr = max(_SPOKE_WEDGE_MIN_FRAC, self._spider_vals[0]) * r
            wedge = QPolygonF()
            wedge.append(QPointF(0, 0))
            for k in range(7):
                a = a0 - half + 2 * half * k / 6
                wedge.append(QPointF(wr * math.cos(a), wr * math.sin(a)))
            grey = QColor(124, 138, 152)
            painter.setBrush(QBrush(grey, Qt.BDiagPattern))
            painter.setPen(QPen(grey, 0.8))
            painter.drawPolygon(wedge)

        # Split ring (A arc + C arc) replaces the tier border circle.
        ca = getattr(self, "_spider_ca", None)
        rect = QRectF(-r, -r, r * 2, r * 2)
        lw = 1.6 if r >= 10 else 1.2
        painter.setBrush(Qt.NoBrush)

        def zone_col(score: float) -> QColor:
            return _spider_zone_solid(score)

        if ca is None or r < 6:
            c = ca.C if ca is not None else float("nan")
            painter.setPen(QPen(zone_col(c) if not _spider_is_na(c) else QColor(124, 138, 152), lw))
            painter.drawEllipse(rect)
            return
        gap = _GROUP_GAP_DEG_T["glyph"] if r >= 10 else 0.0
        a_lo, a_hi = _a_sector_deg()

        def arc(t0: float, t1: float, score: float, partial: bool = False) -> None:
            start16, span16 = int((90.0 - t0) * 16), int(-(t1 - t0) * 16)
            if _spider_is_na(score):
                painter.setPen(QPen(QColor(124, 138, 152), 0.8, Qt.DotLine, Qt.FlatCap))
            else:
                painter.setPen(QPen(zone_col(score), lw, Qt.DashLine if partial else Qt.SolidLine, Qt.FlatCap))
            painter.drawArc(rect, start16, span16)

        arc(a_lo + gap / 2, a_hi - gap / 2, ca.A)
        arc(a_hi + gap / 2, 360 + a_lo - gap / 2, ca.C, partial=bool(getattr(ca, "c_partial", False)))
        if r >= 10:
            painter.setPen(QPen(QColor("#8A97A6"), 1.0))
            for b in (a_lo, a_hi):
                th = -math.pi / 2 + math.radians(b)
                painter.drawLine(QPointF((r - 2) * math.cos(th), (r - 2) * math.sin(th)),
                                 QPointF((r + 3) * math.cos(th), (r + 3) * math.sin(th)))

    def _draw_coxcomb(self, painter: "QPainter", r: float) -> None:
        """Draw equal-angle sectors whose radius is proportional to sqrt(count)."""
        n = len(self._pie_slices)
        if n == 0:
            return
        max_cnt = max(cnt for _, cnt in self._pie_slices) or 1
        sector_deg = 360.0 / n
        start_deg = 90.0  # start at top, go clockwise

        for i, (sid, cnt) in enumerate(self._pie_slices):
            sector_r = r * math.sqrt(cnt / max_cnt)
            sector_rect = QRectF(-sector_r, -sector_r, sector_r * 2, sector_r * 2)
            angle_qt = int(round((start_deg - i * sector_deg) * 16))
            span_qt = int(round(-sector_deg * 16))  # negative = clockwise in Qt
            sc = self._sample_colors.get(sid, self._color)
            painter.setBrush(QBrush(sc))
            painter.setPen(QPen(sc.darker(130), 0.6))
            painter.drawPie(sector_rect, angle_qt, span_qt)

        # Outer reference circle (bounding radius)
        painter.setBrush(Qt.NoBrush)
        painter.setPen(QPen(self._color.darker(150), 1.0))
        painter.drawEllipse(QRectF(-r, -r, r * 2, r * 2))

    def _draw_virtual_node(self, painter: "QPainter", r: float) -> None:
        """Hollow dashed circle for virtual (unclassified/excluded) branch nodes."""
        rect = QRectF(-r, -r, r * 2, r * 2)
        painter.setBrush(QBrush(_VIRTUAL_NODE_COLOR))
        pen = QPen(_VIRTUAL_NODE_BORDER, 1.4)
        pen.setStyle(Qt.DashLine)
        painter.setPen(pen)
        painter.drawEllipse(rect)
        # Small crosshair inside to distinguish from real nodes
        if r >= 5:
            arm = r * 0.35
            painter.setPen(QPen(_VIRTUAL_NODE_BORDER, 0.8))
            painter.drawLine(QPointF(-arm, 0.0), QPointF(arm, 0.0))
            painter.drawLine(QPointF(0.0, -arm), QPointF(0.0, arm))

    def paint(self, painter, option, widget=None):
        try:
            self._paint_impl(painter)
        except Exception:
            pass

    def _paint_impl(self, painter):
        painter.setRenderHint(QPainter.Antialiasing)
        r = self._radius
        rect = QRectF(-r, -r, r * 2, r * 2)

        if self._is_virtual_node:
            self._draw_virtual_node(painter, r)
            # Still draw selection/search rings on top
            if self._search_match:
                painter.setBrush(Qt.NoBrush)
                painter.setPen(QPen(QColor("#c8a010"), 2.5))
                painter.drawEllipse(rect.adjusted(-4, -4, 4, 4))
            if self.isSelected() or self._selected_override:
                painter.setBrush(Qt.NoBrush)
                painter.setPen(QPen(QColor("#ffffff"), 2.0))
                painter.drawEllipse(rect.adjusted(-2, -2, 2, 2))
            if self._multi_selected:
                pen = QPen(QColor("#00e5ff"), 2.2)
                pen.setStyle(Qt.DashLine)
                painter.setBrush(Qt.NoBrush)
                painter.setPen(pen)
                painter.drawEllipse(rect.adjusted(-3, -3, 3, 3))
            return

        if self._display_mode == "spider":
            self._draw_spider_node(painter, r)
        elif self._is_pie and self._pie_slices:
            if self._display_mode == "coxcomb":
                self._draw_coxcomb(painter, r)
            else:
                total = sum(cnt for _, cnt in self._pie_slices)
                angle = int(90 * 16)
                for sid, cnt in self._pie_slices:
                    span = int(round(360 * 16 * cnt / total))
                    sc = self._sample_colors.get(sid, self._color)
                    painter.setBrush(QBrush(sc))
                    painter.setPen(QPen(Qt.NoPen))
                    painter.drawPie(rect, angle, span)
                    angle += span
                # Border
                painter.setBrush(Qt.NoBrush)
                painter.setPen(QPen(self._color.darker(NODE_OUTLINE_DARKER), NODE_OUTLINE_WIDTH))
                painter.drawEllipse(rect)
        elif self._sim_slices:
            for sc, start, span in self._sim_slices:
                painter.setBrush(QBrush(sc))
                painter.setPen(QPen(Qt.NoPen))
                painter.drawPie(rect, start, span)
            painter.setBrush(Qt.NoBrush)
            painter.setPen(QPen(self._color.darker(NODE_OUTLINE_DARKER), NODE_OUTLINE_WIDTH))
            painter.drawEllipse(rect)
        else:
            painter.setBrush(QBrush(self._color))
            if self._dark_taxon:
                painter.setPen(QPen(_DARK_TAXON_BORDER, 1.5))
            else:
                painter.setPen(QPen(self._color.darker(NODE_OUTLINE_DARKER), NODE_OUTLINE_WIDTH))
            painter.drawEllipse(rect)
            # Draw a hollow-circle "ghost" icon for dark taxa (no ref sequences)
            if self._dark_taxon:
                painter.setBrush(Qt.NoBrush)
                painter.setPen(QPen(_DARK_TAXON_BORDER, 1.0))
                inner_r = max(2.0, r * 0.45)
                painter.drawEllipse(QRectF(-inner_r, -inner_r, inner_r * 2, inner_r * 2))

        # Search match ring (yellow, outermost)
        if self._search_match:
            painter.setBrush(Qt.NoBrush)
            painter.setPen(QPen(QColor("#c8a010"), 2.5))
            painter.drawEllipse(rect.adjusted(-4, -4, 4, 4))

        # Primary selection ring (white solid — single-select primary)
        if self.isSelected() or self._selected_override:
            painter.setBrush(Qt.NoBrush)
            painter.setPen(QPen(QColor("#ffffff"), 2.0))
            painter.drawEllipse(rect.adjusted(-2, -2, 2, 2))

        # Multi-selection ring (cyan dashed — member of multi-select set)
        if self._multi_selected:
            pen = QPen(QColor("#00e5ff"), 2.2)
            pen.setStyle(Qt.DashLine)
            painter.setBrush(Qt.NoBrush)
            painter.setPen(pen)
            painter.drawEllipse(rect.adjusted(-3, -3, 3, 3))

        # Badges (tier symbol, review mark, ecological context, read caveats) are NOT painted here: they live in the
        # node's _BadgeStripItem child (badges.py painter), at fixed angular slots around the node rim at a constant
        # screen size, so they never cover the node centre and stay legible at any zoom.

    def boundingRect(self) -> QRectF:
        r = self._radius + 6   # selection / search / multi-select rings (badges are a separate child item)
        return QRectF(-r, -r, r * 2, r * 2)


class _CollapseTriangle(QGraphicsPolygonItem):
    """Small triangle indicator for collapsed nodes."""

    def __init__(self, radius: float, color: QColor, pointing_right: bool = True):
        if pointing_right:
            pts = QPolygonF([
                QPointF(radius + 3, 0),
                QPointF(radius + 10, -5),
                QPointF(radius + 10, 5),
            ])
        else:
            # Pointing down (top-to-bottom layout)
            pts = QPolygonF([
                QPointF(0, radius + 3),
                QPointF(-5, radius + 10),
                QPointF(5, radius + 10),
            ])
        super().__init__(pts)
        self.setBrush(QBrush(color))
        self.setPen(QPen(Qt.NoPen))


# ─── Dark taxon visual constants ───────────────────────────────────────────────
# These mark nodes whose taxid was in the DB build BFS expansion but ended up
# with 0 qualifying reference sequences.  Reads assigned here go to the nearest
# represented ancestor.  Visually shown as a near-black fill with a muted border.

_DARK_TAXON_COLOR  = QColor("#1a1a2e")   # near-black navy
_DARK_TAXON_BORDER = QColor("#6c6c8a")   # muted purple-grey border

_VIRTUAL_NODE_COLOR  = QColor("#0f1520")  # near-black blue-grey
_VIRTUAL_NODE_BORDER = QColor("#3a5060")  # muted teal border (dashed in paint)


def _build_virtual_tooltip(node: "_LayoutNode") -> str:
    """HTML tooltip for virtual (unclassified/excluded) branch nodes."""
    DIM = "#7890a0"
    HDR = "#3a8cc8"
    FG  = "#c8d4e0"
    reads = node.reads
    desc  = node.virtual_tooltip or ""
    # Replace newlines with HTML line breaks
    desc_html = desc.replace("\n\n", "<br/><br/>").replace("\n", "<br/>")
    tip  = f'<b style="color:{HDR};">{node.name}</b>'
    tip += f'  <span style="color:{DIM};">│  virtual category</span><br/>'
    if reads > 0:
        tip += f'<span style="color:{FG};">{reads:,} reads</span><br/>'
    else:
        tip += f'<span style="color:{DIM};">0 reads in this category</span><br/>'
    if desc_html:
        tip += '<hr style="border:0; border-top:1px solid #2c3a4a; margin:4px 0;"/>'
        tip += f'<span style="color:{FG};">{desc_html}</span>'
    return tip


def scroll_hint_axes(ltr: bool) -> tuple:
    """Screen directions driven by the two wheel gestures, as (Shift+scroll, Ctrl+Shift+scroll).

    Shift+scroll changes LEAF spacing and Ctrl+Shift+scroll changes DEPTH spacing. In the left-to-right layout
    leaves spread vertically and depth runs horizontally; the top-to-bottom layout is transposed."""
    return ("vertical", "horizontal") if ltr else ("horizontal", "vertical")


def scroll_hint_phrases(ltr: bool) -> tuple:
    """Plain-language hint phrases (Shift+scroll, Ctrl+Shift+scroll) that always match the real screen direction."""
    shift_ax, cs_ax = scroll_hint_axes(ltr)
    return (f"{shift_ax} spacing (spread leaves)", f"{cs_ax} spacing (depth)")


class _ShortcutsOverlay(QWidget):
    """Semi-transparent shortcut-key hint pinned to the bottom-left of the tree viewport."""

    _TEXT = (
        "Mouse shortcuts\n"
        "  Left-drag          Pan\n"
        "  Middle-drag        Pan\n"
        "  Ctrl+scroll        Zoom\n"
        "  Shift+scroll       {SHIFT}\n"
        "  Ctrl+Shift+scroll  {CTRLSHIFT}\n"
        "  Double-click       Expand / collapse\n"
        "  Right-click        Context menu\n"
        "  Ctrl+click         Multi-select\n"
        "\n"
        "Keys\n"
        "  Ctrl++   Expand all\n"
        "  Ctrl+-   Collapse all\n"
        "  Home     Fit to window\n"
        "  /        Focus search\n"
        "  Esc      Clear search\n"
    )

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setAttribute(Qt.WA_TransparentForMouseEvents, False)
        self.setAttribute(Qt.WA_TranslucentBackground)
        self.setWindowFlags(Qt.SubWindow)
        self._font = QFont("Consolas", 8)
        self._ltr = True
        self._update_size()

    def text(self) -> str:
        sh, cs = scroll_hint_phrases(self._ltr)
        return self._TEXT.replace("{SHIFT}", sh).replace("{CTRLSHIFT}", cs)

    def set_ltr(self, ltr: bool) -> None:
        """Re-word the scroll hints for the current tree orientation."""
        self._ltr = bool(ltr)
        self._update_size()
        self.update()

    def _update_size(self) -> None:
        from qtpy.QtGui import QFontMetrics
        fm = QFontMetrics(self._font)
        lines = self.text().split("\n")
        w = max(fm.horizontalAdvance(l) for l in lines) + 24
        h = fm.height() * len(lines) + 16
        self.setFixedSize(w, h)

    def paintEvent(self, event) -> None:
        from qtpy.QtGui import QPainter, QColor, QBrush, QPen
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.setBrush(QBrush(QColor(10, 15, 30, 200)))
        p.setPen(QPen(QColor(50, 80, 120, 180), 1))
        p.drawRoundedRect(self.rect().adjusted(1, 1, -1, -1), 6, 6)
        p.setFont(self._font)
        p.setPen(QPen(QColor(160, 200, 230, 220)))
        p.drawText(self.rect().adjusted(8, 6, -8, -6), Qt.AlignLeft | Qt.AlignTop, self.text())
        p.end()

    def reposition(self, viewport_size) -> None:
        margin = 8
        self.move(margin, viewport_size.height() - self.height() - margin)


class _OverlayPanel(QWidget):
    """Fixed overlay panel pinned to the top-left of the viewport."""

    def __init__(self, parent=None):
        super().__init__(parent)


# ─── Main view ─────────────────────────────────────────────────────────────────

# Aliases kept for one release so stray imports do not break; the single source of truth is badges.py
# (colours, glyph painter, wording). Review marks keep the same four state strings and stored per-file data.
_REVIEW_COLORS = {k: QColor(v) for k, v in _badges.REVIEW_COLORS.items()}
_REVIEW_LABELS = {          # plain-text marks for places that can only show text (menus); the tree paints vector glyphs
    "reviewed":    "✓",
    "uncertain":   "?",
    "rejected":    "✗",
    "contaminant": "C",
}
_FOSSIL_BADGE_COLOR = _badges.CONTEXT_COLORS["fossil"]
_ECO_BADGE_COLOR = _badges.CONTEXT_COLORS["regional"]
_ECO_FLAG_BADGE_COLOR = _badges.CONTEXT_COLORS["flagged"]
_DECONV_BADGE_COLOR = _badges.CAVEAT_COLORS["deconvolved"]
_CONFLICTED_BADGE_COLOR = _badges.CAVEAT_COLORS["conflicted"]


class TaxonGraphicsTree(QGraphicsView):
    """MEGAN7-style taxonomy tree rendered in a QGraphicsView."""

    node_selected = Signal(dict)
    selection_cleared = Signal()           # emitted when clicking on empty space to deselect
    extract_requested = Signal(list)       # list of taxid strings
    mark_changed = Signal(str, str)        # taxid, mark ("reviewed"/"uncertain"/"rejected"/"")
    user_tier_requested = Signal(str, bool, bool)   # taxid, True = mark as user T6 / False = restore computed tier, with descendants
    multi_selection_changed = Signal(list) # list of selected taxid strings (empty = cleared)
    subtree_focus_changed = Signal(bool)   # True = focused view active, False = full tree
    show_in_list_requested = Signal(str)      # taxid — switch to list view and scroll to taxon
    rerun_requested = Signal()                # open RunAnalysisDialog
    bookmark_requested = Signal(str, str)     # taxid, name — add to bookmarks
    reclassify_requested = Signal(list, str)  # [taxids], taxon_name — re-classify subtree
    open_alignment_requested = Signal(str, str)   # W41a: taxid, name — open the large alignment window
    node_size_changed = Signal()              # node size scale / mode changed (the Legend's size key follows)
    zoom_changed = Signal()                   # the view transform changed (the Legend's size key follows)
    node_range_changed = Signal()             # a tree was (re)loaded: the read-count range behind the sizes changed

    def __init__(self, parent=None):
        super().__init__(parent)
        self._scene = QGraphicsScene(self)
        self.setScene(self._scene)
        self.setRenderHint(QPainter.Antialiasing)
        self.setDragMode(QGraphicsView.NoDrag)
        self.setTransformationAnchor(QGraphicsView.AnchorUnderMouse)
        self.setResizeAnchor(QGraphicsView.AnchorViewCenter)
        self.setBackgroundBrush(QBrush(C_TREE_BG))
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)

        self._samples: List[str] = []
        self._selected_samples: Optional[List[str]] = None
        self._sample_colors: Dict[str, QColor] = {}
        self._max_reads: int = 1
        self._root: Optional[_LayoutNode] = None
        self._node_items: Dict[str, _NodeItem] = {}   # taxid -> _NodeItem
        self._selected_taxid: Optional[str] = None
        self._multi_selected_taxids: Set[str] = set()   # Ctrl+Click set
        self._focus_taxids: Optional[Set[str]] = None   # subtree focus filter
        self._scale_mode: str = "sqrt"
        self._layout_mode: str = "cladogram"   # "cladogram" | "dendrogram"
        self._ltr_layout: bool = True          # left-to-right (True) or top-to-bottom (False)
        self._node_display_mode: str = "pie"   # "pie" | "coxcomb" | "spider"
        self._color_by: str = "tier"            # "support" | "damage" | "tier" | "blank" | "posterior"
        self._label_mode: str = "name_reads"   # "name" | "name_reads" | "name_damage" | "name_tier"
        self._count_display: str = "cumulative"  # "cumulative" | "direct" | "both"
        self._label_visibility: str = "direct_major"  # "all" | "direct" | "direct_major"
        self._max_direct_reads: int = 1          # max direct_reads across all nodes
        self._node_size_factor: float = 1.0     # user-adjustable node radius multiplier
        self._review_marks: Dict[str, str] = {}    # taxid -> "reviewed"/"uncertain"/"rejected"
        self._badge_cfg = _BadgeConfig(self)        # badge families / size / detail / intensity (Display > Badges)
        self._dark_taxids: Set[str] = set()         # taxids with no reference sequences in DB

        # Comparison mode
        self._comparison_mode: bool = False
        self._compare_a: Optional[str] = None  # sample id A
        self._compare_b: Optional[str] = None  # sample id B

        self._branch_style: str = "square"   # "square" | "rounded"

        # Label overlap tracking (reset before each draw pass)
        self._placed_label_rects: List[QRectF] = []

        # Stretch scale factors — modified by Shift+scroll / Ctrl+Shift+scroll
        # and applied to layout spacing constants before each relayout.
        self._h_scale: float = 1.0   # horizontal (leaf spread)
        self._v_scale: float = 1.0   # vertical (depth spacing)
        self._eff_h_unit: float = _H_UNIT
        self._eff_v_spacing: float = _V_SPACING

        # Pan state — left-button: track drag vs click; middle-button: always pan
        self._left_pan_start: Optional[QPointF] = None
        self._left_pan_dragging: bool = False
        self._mid_pan_active: bool = False
        self._mid_pan_start: QPointF = QPointF()
        # Deferred deselect: fires after short delay so dragging from empty space
        # doesn't clear selection before pan is confirmed (avoids dock-resize jitter).
        self._deselect_timer = QTimer(self)
        self._deselect_timer.setSingleShot(True)
        self._deselect_timer.setInterval(80)
        self._deselect_timer.timeout.connect(self._deselect_all)

        # Search
        self._search_text: str = ""

        # Shortcut hint overlay
        self._shortcuts_overlay = _ShortcutsOverlay(self.viewport())
        self._shortcuts_overlay.hide()

        # Font (size adjustable via d-pad A+/A− buttons)
        self._font_pt: int = 9
        self._label_font = QFont("Segoe UI", self._font_pt)

        # Animation
        self._anim_timeline: Optional["QTimeLine"] = None  # node slide animation

        # Debounce timer: after zoom stops, relayout labels at the new scale
        self._zoom_relabel_timer = QTimer(self)
        self._zoom_relabel_timer.setSingleShot(True)
        self._zoom_relabel_timer.setInterval(280)
        self._zoom_relabel_timer.timeout.connect(self._relayout)

        # Cursor reset timer: restores default cursor 600ms after wheel-stretch gesture
        self._cursor_reset_timer = QTimer(self)
        self._cursor_reset_timer.setSingleShot(True)
        self._cursor_reset_timer.setInterval(600)
        self._cursor_reset_timer.timeout.connect(self.viewport().unsetCursor)

        # Viewport overlay buttons (Fit, Expand, Collapse, Redraw)
        self._setup_overlay_buttons()

    # ─── Overlay buttons ───────────────────────────────────────────────────────

    @staticmethod
    def _overlay_stylesheet() -> str:
        """Style of the floating tree-toolbar overlay. Dark themes keep the original dark chips; on a LIGHT theme the
        panel and buttons follow the page colours (W41a: they used to stay dark navy on every theme)."""
        from . import main_window as _mw
        bg, panel, brd, txt, dim = _mw.C_BG, _mw.C_PANEL, _mw.C_BORDER, _mw.C_TEXT, _mw.C_DIM
        if (0.299 * bg.red() + 0.587 * bg.green() + 0.114 * bg.blue()) <= 140:
            return (
                "_OverlayPanel { background: rgba(10,15,28,218); border-radius: 6px; }"
                "QPushButton { background: rgba(30,45,65,200); color: #dde8f0; "
                "              border: 1px solid #2a4060; font-size: 9px; border-radius: 3px; }"
                "QPushButton:hover  { color: #ffffff; background: rgba(50,80,110,220); }"
                "QPushButton:pressed{ background: rgba(0,150,200,140); }"
                "QLabel { color: #5a7898; font-size: 7pt; background: transparent; border: none; }"
            )
        btn = panel.darker(106)
        hov = brd.darker(105)
        edge = brd.darker(140)
        return (
            f"_OverlayPanel {{ background: rgba({panel.red()},{panel.green()},{panel.blue()},235); border-radius: 6px; "
            f"border: 1px solid {brd.name()}; }}"
            f"QPushButton {{ background: {btn.name()}; color: {txt.name()}; border: 1px solid {edge.name()}; "
            "font-size: 9px; border-radius: 3px; }"
            f"QPushButton:hover  {{ color: {txt.name()}; background: {hov.name()}; }}"
            "QPushButton:pressed{ background: rgba(0,150,200,140); }"
            f"QLabel {{ color: {dim.name()}; font-size: 7pt; background: transparent; border: none; }}"
        )

    def _setup_overlay_buttons(self) -> None:
        """Floating overlay: Spacing d-pad + Pan/Zoom d-pad + action row + legend."""
        from qtpy.QtWidgets import (QPushButton, QGridLayout, QHBoxLayout,
                                    QVBoxLayout, QLabel, QFrame)

        # ── hold-to-pan / hold-to-zoom timers ─────────────────────────────
        self._pan_hold_timer = QTimer(self)
        self._pan_hold_timer.setInterval(80)
        self._pan_hold_dx = 0
        self._pan_hold_dy = 0
        self._pan_hold_timer.timeout.connect(
            lambda: self._pan(self._pan_hold_dx, self._pan_hold_dy)
        )
        self._zoom_hold_timer = QTimer(self)
        self._zoom_hold_timer.setInterval(150)  # slightly slower than pan (100→150ms)
        self._zoom_hold_factor = 1.0
        self._zoom_hold_timer.timeout.connect(self._zoom_hold_tick)

        panel = _OverlayPanel(self.viewport())
        self._overlay_panel = panel
        panel.setStyleSheet(self._overlay_stylesheet())
        outer = QVBoxLayout(panel)
        outer.setContentsMargins(6, 6, 6, 6)
        outer.setSpacing(4)

        # ── helper: normal click button ────────────────────────────────────
        def _btn(label: str, tip: str, fn, w: int = 36, h: int = 20) -> QPushButton:
            b = QPushButton(label)
            b.setFixedSize(w, h)
            b.setToolTip(tip)
            b.clicked.connect(fn)
            return b

        # ── helper: press-and-hold button (fires fn on press, repeats via timer) ─
        def _hold_btn(label: str, tip: str, start_fn, stop_fn=None,
                      w: int = 26, h: int = 20) -> QPushButton:
            b = QPushButton(label)
            b.setFixedSize(w, h)
            b.setToolTip(tip)
            b.pressed.connect(start_fn)
            b.released.connect(stop_fn or (lambda: None))
            return b

        # ── two d-pads side by side ────────────────────────────────────────
        pads_row = QHBoxLayout()
        pads_row.setSpacing(8)

        # ── Spacing d-pad ─────────────────────────────────────────────────
        # In TTB (top-to-bottom) mode: V = depth axis (vertical), H = leaf axis (horizontal).
        # In LTR (left-to-right) mode: depth is horizontal and leaf spread is vertical, so
        # buttons labelled "V+/-" should control whatever currently appears vertical on screen.
        # _update_spacing_buttons() swaps connections when orientation changes.
        sp_frame = QFrame()
        sp_frame.setStyleSheet("QFrame{background:transparent;border:none;}")
        rg = QGridLayout(sp_frame)
        rg.setContentsMargins(0, 0, 0, 0)
        rg.setSpacing(1)
        self._sp_top_btn    = _btn("↑ +", "More vertical screen spacing", self._v_expand, 36, 20)
        self._sp_left_btn   = _btn("← −", "Less horizontal screen spacing", self._h_compress, 36, 20)
        self._sp_reset_btn  = _btn("↺", "Reset spacing to default", self._reset_scales, 26, 20)
        self._sp_right_btn  = _btn("→ +", "More horizontal screen spacing", self._h_expand, 36, 20)
        self._sp_bottom_btn = _btn("↓ −", "Less vertical screen spacing", self._v_compress, 36, 20)
        rg.addWidget(self._sp_top_btn,    0, 1)
        rg.addWidget(self._sp_left_btn,   1, 0)
        rg.addWidget(self._sp_reset_btn,  1, 1)
        rg.addWidget(self._sp_right_btn,  1, 2)
        rg.addWidget(self._sp_bottom_btn, 2, 1)
        sp_lbl = QLabel("Spacing")
        sp_lbl.setAlignment(Qt.AlignCenter)
        sp_col = QVBoxLayout()
        sp_col.setSpacing(1)
        sp_col.addWidget(sp_lbl)
        sp_col.addWidget(sp_frame)
        self._update_spacing_buttons()  # wire correct functions for current layout

        # ── Pan / Zoom d-pad ───────────────────────────────────────────────
        pz_frame = QFrame()
        pz_frame.setStyleSheet("QFrame{background:transparent;border:none;}")
        pg = QGridLayout(pz_frame)
        pg.setContentsMargins(0, 0, 0, 0)
        pg.setSpacing(1)

        def _start_pan(dx, dy):
            self._pan_hold_dx, self._pan_hold_dy = dx, dy
            self._pan(dx, dy)          # fire immediately
            self._pan_hold_timer.start()

        def _stop_pan():
            self._pan_hold_timer.stop()

        def _start_zoom(factor):
            self._zoom_hold_factor = factor
            self._zoom_hold_tick()     # fire immediately
            self._zoom_hold_timer.start()

        def _stop_zoom():
            self._zoom_hold_timer.stop()

        # Zoom-in (+) at top-left, Zoom-out (−) at bottom-right
        pg.addWidget(
            _hold_btn("Zoom+", "Zoom in (Ctrl+scroll up)",
                      lambda: _start_zoom(1.20), _stop_zoom, 36, 20), 0, 0)
        pg.addWidget(
            _hold_btn("▲", "Pan up",
                      lambda: _start_pan(0, -80), _stop_pan, 26, 20), 0, 1)
        # top-right corner: fit
        pg.addWidget(
            _btn("⊡ Fit", "Fit tree to window (Home)", self._fit_all, 36, 20), 0, 2)
        pg.addWidget(
            _hold_btn("◄", "Pan left",
                      lambda: _start_pan(-80, 0), _stop_pan, 26, 20), 1, 0)
        # center: empty spacer (use empty label for alignment)
        _spacer = QLabel("")
        _spacer.setFixedSize(26, 20)
        pg.addWidget(_spacer, 1, 1)
        pg.addWidget(
            _hold_btn("►", "Pan right",
                      lambda: _start_pan(80, 0), _stop_pan, 26, 20), 1, 2)
        pg.addWidget(
            _hold_btn("Zoom−", "Zoom out (Ctrl+scroll down)",
                      lambda: _start_zoom(1/1.20), _stop_zoom, 36, 20), 2, 0)
        pg.addWidget(
            _hold_btn("▼", "Pan down",
                      lambda: _start_pan(0, 80), _stop_pan, 26, 20), 2, 1)

        pz_lbl = QLabel("Pan / Zoom")
        pz_lbl.setAlignment(Qt.AlignCenter)
        pz_col = QVBoxLayout()
        pz_col.setSpacing(1)
        pz_col.addWidget(pz_lbl)
        pz_col.addWidget(pz_frame)

        pads_row.addLayout(sp_col)
        pads_row.addLayout(pz_col)
        outer.addLayout(pads_row)

        # ── action row ─────────────────────────────────────────────────────
        act_row = QHBoxLayout()
        act_row.setSpacing(2)

        def _expand_all():
            if self._root:
                self._set_collapsed(self._root, False)
                self._relayout()
                self._auto_compact_fit()

        act_row.addWidget(_btn("Expand All",   "Expand all nodes (Ctrl++)",
                               _expand_all, 72, 22))
        act_row.addWidget(_btn("Collapse All", "Collapse all nodes (Ctrl+-)",
                               self.collapse_all, 72, 22))
        outer.addLayout(act_row)

        # ── font size row ──────────────────────────────────────────────────
        font_row = QHBoxLayout()
        font_row.setSpacing(2)
        font_lbl = QLabel("Font:")
        font_lbl.setStyleSheet("color: #5a7898; font-size: 7pt; background: transparent;")
        font_row.addWidget(font_lbl)
        font_row.addWidget(_btn("A+", "Increase label font size", self._font_up,  32, 20))
        font_row.addWidget(_btn("A−", "Decrease label font size", self._font_down, 32, 20))
        font_row.addStretch()
        outer.addLayout(font_row)

        # ── node size row ──────────────────────────────────────────────────
        sz_row = QHBoxLayout()
        sz_row.setSpacing(2)
        sz_lbl = QLabel("Node:")
        sz_lbl.setStyleSheet("color: #5a7898; font-size: 7pt; background: transparent;")
        sz_row.addWidget(sz_lbl)
        sz_row.addWidget(_btn("N+", "Increase base node size (scales all nodes up)",
                              self._node_size_up,    32, 20))
        sz_row.addWidget(_btn("N−", "Decrease base node size (scales all nodes down)",
                              self._node_size_down,  32, 20))
        sz_row.addWidget(_btn("N↺", "Reset node size to default",
                              self._node_size_reset, 26, 20))
        sz_row.addStretch()
        outer.addLayout(sz_row)

        # ── colour-by indicator ────────────────────────────────────────────
        self._overlay_color_lbl = QLabel("Color: Evidence tier")
        self._overlay_color_lbl.setStyleSheet(
            "color: #80b0d0; font-size: 7pt; background: transparent; border: none;"
        )
        color_row = QHBoxLayout()
        color_row.setSpacing(4)
        color_row.addWidget(self._overlay_color_lbl)
        color_row.addStretch()
        # Small chip that collapses / expands the grey keyboard-shortcut legend below (state persisted).
        self._keys_chip = QPushButton()
        self._keys_chip.setObjectName("keysChip")
        self._keys_chip.setFixedSize(46, 16)
        self._keys_chip.setCursor(Qt.PointingHandCursor)
        self._keys_chip.setFocusPolicy(Qt.NoFocus)
        self._keys_chip.clicked.connect(self._toggle_keys_hint)
        color_row.addWidget(self._keys_chip)
        outer.addLayout(color_row)

        # ── shortcut legend ────────────────────────────────────────────────
        self._overlay_tips_lbl = QLabel(self._tips_text())
        self._overlay_tips_lbl.setWordWrap(True)
        outer.addWidget(self._overlay_tips_lbl)
        self._keys_hint_expanded = self._load_keys_hint_state()
        self._apply_keys_hint_state()

        panel.adjustSize()
        panel.show()
        self._overlay_panel = panel
        self._reposition_overlay()

    # ── keyboard-shortcut legend (layout-aware wording + collapsible chip) ─────

    _KEYS_HINT_SETTING = "tree/keys_hint_expanded"

    def _tips_text(self) -> str:
        sh, cs = scroll_hint_phrases(self._ltr_layout)
        return (
            "Ctrl+scroll: zoom  ·  Home: fit\n"
            f"Shift+scroll: {sh}\n"
            f"Ctrl+Shift+scroll: {cs}\n"
            "Ctrl++ Expand  ·  Ctrl+- Collapse\n"
            "Dbl-click Expand/collapse  ·  Ctrl+click Multi-sel"
        )

    @staticmethod
    def _load_keys_hint_state() -> bool:
        from qtpy.QtCore import QSettings
        v = QSettings("TackleBox", "Fillet").value(TaxonGraphicsTree._KEYS_HINT_SETTING, True)
        return str(v).lower() not in ("false", "0", "")

    def _apply_keys_hint_state(self) -> None:
        exp = bool(self._keys_hint_expanded)
        self._overlay_tips_lbl.setVisible(exp)
        self._keys_chip.setText("Keys ▾" if exp else "Keys ▸")
        self._keys_chip.setToolTip("Hide the keyboard-shortcut hints" if exp
                                   else "Show the keyboard-shortcut hints")
        panel = getattr(self, "_overlay_panel", None)
        if panel is not None:
            panel.adjustSize()
            self._reposition_overlay()

    def _toggle_keys_hint(self) -> None:
        from qtpy.QtCore import QSettings
        self._keys_hint_expanded = not self._keys_hint_expanded
        QSettings("TackleBox", "Fillet").setValue(self._KEYS_HINT_SETTING, self._keys_hint_expanded)
        self._apply_keys_hint_state()

    # ── overlay action helpers ─────────────────────────────────────────────────

    def _pan(self, dx: int, dy: int) -> None:
        self.horizontalScrollBar().setValue(self.horizontalScrollBar().value() + dx)
        self.verticalScrollBar().setValue(self.verticalScrollBar().value() + dy)

    def _zoom_hold_tick(self) -> None:
        """Called by the zoom hold timer to apply one zoom step."""
        f = self._zoom_hold_factor
        cur = self.transform().m11()
        if f > 1 and cur * f > 200.0:
            return
        if f < 1 and cur * f < 0.01:
            return
        self.scale(f, f)
        self._zoom_relabel_timer.start()

    def _h_expand(self) -> None:
        self._h_scale = min(8.0, self._h_scale * 1.25)
        self._scale_relayout()

    def _h_compress(self) -> None:
        self._h_scale = max(0.08, self._h_scale / 1.25)
        self._scale_relayout()

    def _v_expand(self) -> None:
        self._v_scale = min(8.0, self._v_scale * 1.25)
        self._scale_relayout()

    def _v_compress(self) -> None:
        self._v_scale = max(0.08, self._v_scale / 1.25)
        self._scale_relayout()

    def _reset_scales(self) -> None:
        self._h_scale = 1.0
        self._v_scale = 1.0
        self._scale_relayout()
        self._fit_all()

    def _font_up(self) -> None:
        self._font_pt = min(36, self._font_pt + 1)
        self._label_font = QFont("Segoe UI", self._font_pt)
        self._scale_relayout()

    def _font_down(self) -> None:
        self._font_pt = max(5, self._font_pt - 1)
        self._label_font = QFont("Segoe UI", self._font_pt)
        self._scale_relayout()

    def _node_size_up(self) -> None:
        self._node_size_factor = min(8.0, self._node_size_factor * 1.4)
        self._relayout()
        self.node_size_changed.emit()

    def _node_size_down(self) -> None:
        self._node_size_factor = max(0.1, self._node_size_factor / 1.4)
        self._relayout()
        self.node_size_changed.emit()

    def _node_size_reset(self) -> None:
        self._node_size_factor = 1.0
        self._relayout()
        self.node_size_changed.emit()

    # ─── Node size scale / mode / legend samples ─────────────────────────────────────────────────────────────
    def node_size_scale(self) -> float:
        return float(self._node_size_factor)

    def set_node_size_scale(self, factor) -> None:
        """Multiply every node radius by ``factor`` (1.0 = today's sizes; clamped to NODE_SIZE_SCALE_MIN..MAX)."""
        f = clamp_node_size_scale(factor)
        if abs(f - self._node_size_factor) > 1e-9:
            self._node_size_factor = f
            self._relayout()
            self.node_size_changed.emit()

    def scale_mode(self) -> str:
        return self._scale_mode

    def node_radius_for_reads(self, reads: int) -> float:
        """The scene radius the tree gives a node of ``reads`` reads right now (mode, scale and count display
        included). The Legend's size key calls this, so it can never disagree with the tree."""
        mx = self._max_direct_reads if self._count_display == "direct" else self._max_reads
        return max(_MIN_RADIUS, _node_radius(int(reads), mx, self._scale_mode) * self._node_size_factor)

    def node_read_range(self) -> Tuple[int, int]:
        """(smallest positive, largest) read count among the tree's nodes under the current count display; (0, 0) when
        the tree is empty."""
        if self._root is None:
            return (0, 0)
        direct = self._count_display == "direct"
        lo, hi = 0, 0
        stack = [self._root]
        while stack:
            n = stack.pop()
            stack.extend(n.children)
            v = int(n.direct_reads if direct else n.reads)
            if v > 0:
                hi = max(hi, v)
                lo = v if lo == 0 else min(lo, v)
        return (lo, hi)

    def node_size_legend_samples(self, n: int = 5) -> List[Tuple[int, float]]:
        """[(reads, scene_radius)] for the Legend: round numbers spanning this file's smallest..largest node."""
        lo, hi = self.node_read_range()
        if hi <= 0:
            return []
        return [(c, self.node_radius_for_reads(c)) for c in nice_read_counts(lo, hi, n)]

    def view_zoom(self) -> float:
        return float(self.transform().m11())

    def _notify_zoom(self) -> None:
        self.refresh_badge_geometry()
        self.zoom_changed.emit()

    def _update_spacing_buttons(self) -> None:
        """Wire spacing d-pad buttons so top/bottom control screen-vertical spacing
        and left/right control screen-horizontal spacing, regardless of tree orientation.

        In TTB layout: depth is vertical (v_scale) → top/bottom; leaf spread is
        horizontal (h_scale) → left/right. In LTR layout the axes are transposed.
        """
        if not hasattr(self, "_sp_top_btn"):
            return
        # Disconnect all first
        for btn, fn in [
            (self._sp_top_btn,    None),
            (self._sp_bottom_btn, None),
            (self._sp_left_btn,   None),
            (self._sp_right_btn,  None),
        ]:
            try:
                btn.clicked.disconnect()
            except RuntimeError:
                pass

        if self._ltr_layout:
            # LTR: depth is horizontal (v_scale), leaf spread is vertical (h_scale)
            # ↑ = more vertical (leaf spread); ↓ = less vertical
            self._sp_top_btn.clicked.connect(self._h_expand)
            self._sp_bottom_btn.clicked.connect(self._h_compress)
            self._sp_left_btn.clicked.connect(self._v_compress)
            self._sp_right_btn.clicked.connect(self._v_expand)
            self._sp_top_btn.setToolTip("More vertical spacing (leaf spread)\n(Shift+scroll up)")
            self._sp_bottom_btn.setToolTip("Less vertical spacing (leaf spread)\n(Shift+scroll down)")
            self._sp_left_btn.setToolTip("Less horizontal spacing (depth)\n(Ctrl+Shift+scroll down)")
            self._sp_right_btn.setToolTip("More horizontal spacing (depth)\n(Ctrl+Shift+scroll up)")
        else:
            # TTB: depth is vertical (v_scale), leaf spread is horizontal (h_scale)
            # ↑ = more vertical (depth); ↓ = less vertical
            self._sp_top_btn.clicked.connect(self._v_expand)
            self._sp_bottom_btn.clicked.connect(self._v_compress)
            self._sp_left_btn.clicked.connect(self._h_compress)
            self._sp_right_btn.clicked.connect(self._h_expand)
            self._sp_top_btn.setToolTip("More vertical spacing (depth)\n(Ctrl+Shift+scroll up)")
            self._sp_bottom_btn.setToolTip("Less vertical spacing (depth)\n(Ctrl+Shift+scroll down)")
            self._sp_left_btn.setToolTip("Less horizontal spacing (leaf spread)\n(Shift+scroll down)")
            self._sp_right_btn.setToolTip("More horizontal spacing (leaf spread)\n(Shift+scroll up)")

    def _scale_relayout(self) -> None:
        """Instant (no-animation) relayout for scale changes — prevents nodes lagging behind branches."""
        if self._root is None:
            return
        if self._anim_timeline is not None:
            self._anim_timeline.stop()
            self._anim_timeline = None
        self._eff_h_unit = _H_UNIT * self._h_scale
        self._eff_v_spacing = _V_SPACING * self._v_scale
        _assign_x(self._root, 0.0)
        self._apply_y_layout(self._root)
        self._scene.clear()
        self._node_items.clear()
        self._placed_label_rects = []
        self._draw_counter = 0
        self._scene.setItemIndexMethod(QGraphicsScene.NoIndex)
        self._draw_subtree(self._root, None)
        self._scene.setSceneRect(self._scene.itemsBoundingRect().adjusted(-20, -20, 20, 20))
        self._apply_search_highlights()
        if hasattr(self, "_overlay_panel"):
            self._overlay_panel.raise_()

    def _reposition_overlay(self) -> None:
        if hasattr(self, "_overlay_panel"):
            self._overlay_panel.adjustSize()
            self._overlay_panel.move(8, 8)
            self._overlay_panel.raise_()

    # ─── Public API ────────────────────────────────────────────────────────────

    def set_dark_taxids(self, dark_taxids: Set[str]) -> None:
        """Set the taxids that had no reference sequences in the DB build.

        Call this after loading a DB (e.g. from DarkTaxidPanel data) so that
        matching nodes are rendered with the ghost styling in _draw_subtree.
        """
        self._dark_taxids = set(dark_taxids)

    def load_tree(
        self,
        tree: dict,
        samples: List[str],
        selected_samples: Optional[List[str]] = None,
        support_filter: str = "all",
        sample_colors: Optional[Dict] = None,
    ) -> None:
        self._samples = samples
        self._selected_samples = selected_samples
        if sample_colors:
            self._sample_colors = dict(sample_colors)
        else:
            self._sample_colors = {
                sid: SAMPLE_PALETTE[i % len(SAMPLE_PALETTE)]
                for i, sid in enumerate(samples)
            }
        self._max_reads = max(1, _max_reads_in_tree(tree))
        self._support_filter = support_filter
        self._build_scene(tree)
        self.node_range_changed.emit()

    def set_selected_samples(self, selected: List[str]) -> None:
        self._selected_samples = selected
        if self._root is not None:
            self._rebuild_scene()

    def set_scale_mode(self, mode: str) -> None:
        """Set node radius scaling: 'sqrt', 'linear', or 'log'."""
        if mode != self._scale_mode:
            self._scale_mode = mode
            self._relayout()
            self.node_size_changed.emit()

    def set_layout_mode(self, mode: str) -> None:
        """Set tree layout: 'cladogram' (depth-based) or 'dendrogram' (right-aligned leaves)."""
        if mode != self._layout_mode:
            self._layout_mode = mode
            self._relayout()

    def set_ltr_layout(self, ltr: bool) -> None:
        """Set orientation: True = left-to-right (root at left), False = top-to-bottom."""
        if ltr != self._ltr_layout:
            self._ltr_layout = ltr
            self._update_spacing_buttons()
            self._refresh_scroll_hints()
            self._relayout()

    def _refresh_scroll_hints(self) -> None:
        """Re-word every scroll hint (overlay legend + shortcuts popup) for the current orientation."""
        lbl = getattr(self, "_overlay_tips_lbl", None)
        if lbl is not None:
            lbl.setText(self._tips_text())
            panel = getattr(self, "_overlay_panel", None)
            if panel is not None:
                panel.adjustSize()
        ov = getattr(self, "_shortcuts_overlay", None)
        if ov is not None:
            ov.set_ltr(self._ltr_layout)

    def refresh_theme(self) -> None:
        """Re-apply current global theme colors to background and redraw scene."""
        self.setBackgroundBrush(QBrush(C_TREE_BG))
        _op = getattr(self, "_overlay_panel", None)
        if _op is not None:                       # W41a: the floating toolbar follows light/dark themes
            _op.setStyleSheet(self._overlay_stylesheet())
        if self._root is not None:
            self._rebuild_scene()

    def set_node_display_mode(self, mode: str) -> None:
        """Set node drawing style: 'pie' (proportional angle) or 'coxcomb' (proportional radius)."""
        if mode != self._node_display_mode:
            self._node_display_mode = mode
            self._rebuild_scene()

    _COLOR_BY_LABELS = {
        "tier":      "Evidence tier",
        "support":   "Support",
        "damage":    "Damage",
        "blank":     "Blank ctrl",
        "posterior": "Posterior",
        "sample":    "Sample",
        "depth":     "Depth",
        "simulation": "Sim truth (pie)",
        "simulation_flat": "Sim truth (dominant)",
    }

    def set_color_by(self, mode: str) -> None:
        """Set node color-by mode: 'support', 'damage', 'tier', 'blank', 'posterior'."""
        if mode != self._color_by:
            self._color_by = mode
            self._relayout()
        self._update_color_by_label(mode)

    def _update_color_by_label(self, mode: str) -> None:
        if hasattr(self, "_overlay_color_lbl"):
            lbl = self._COLOR_BY_LABELS.get(mode, mode)
            self._overlay_color_lbl.setText(f"Color: {lbl}")

    def set_label_mode(self, mode: str) -> None:
        """Set node label mode: 'name', 'name_reads', 'name_damage', 'name_tier'."""
        if mode != self._label_mode:
            self._label_mode = mode
            self._relayout()

    def set_count_display(self, mode: str) -> None:
        """Set count display mode: 'cumulative', 'direct', or 'both'.

        cumulative: label and node size use sum of reads across node + all descendants.
        direct:     label and node size use only reads directly assigned to this taxon.
        both:       label shows '<direct> / <cumulative>'; size uses cumulative.
        """
        if mode not in ("cumulative", "direct", "both"):
            return
        if mode != self._count_display:
            self._count_display = mode
            self._relayout()
            self.node_size_changed.emit()

    def set_cumulative_counts(self, enabled: bool) -> None:
        """Backward-compatible shim; prefer set_count_display()."""
        self.set_count_display("cumulative" if enabled else "direct")

    def set_label_visibility(self, mode: str) -> None:
        """Control which nodes display a name label.

        all:          all nodes (except zero-read pass-through internal nodes)
        direct:       only nodes with direct_reads > 0
        direct_major: nodes with direct_reads > 0, OR at a standard taxonomic
                      rank (genus/family/order/class/phylum/kingdom/domain)
        """
        if mode not in ("all", "direct", "direct_major"):
            return
        if mode != self._label_visibility:
            self._label_visibility = mode
            self._relayout()

    def _should_show_label(self, node: "_LayoutNode") -> bool:
        """Return True if this node should display a name label."""
        if node.is_virtual_node:
            return True  # always label virtual nodes
        if node.force_show_label:
            return True  # per-node "Show label" override, regardless of mode
        vis = self._label_visibility
        if vis == "all":
            return not (node.reads == 0 and bool(node.children))
        if vis == "direct":
            return node.direct_reads > 0
        # "direct_major": show if direct reads OR a major structural rank
        if node.direct_reads > 0:
            return True
        rank = (node.data.get("rank") or "").lower()
        return rank in _MAJOR_RANKS

    def set_comparison_mode(
        self, enabled: bool, sample_a: Optional[str] = None, sample_b: Optional[str] = None
    ) -> None:
        """Enable/disable A-vs-B comparison overlay.

        When enabled, nodes are colored blue (A > B) or orange (B > A) based on
        per-sample read counts.  The existing color-by mode is suspended.
        """
        changed = (
            self._comparison_mode != enabled
            or self._compare_a != sample_a
            or self._compare_b != sample_b
        )
        self._comparison_mode = enabled
        self._compare_a = sample_a
        self._compare_b = sample_b
        if changed:
            self._relayout()

    @property
    def comparison_active(self) -> bool:
        return self._comparison_mode and bool(self._compare_a) and bool(self._compare_b)

    def set_review_marks(self, marks: Dict[str, str]) -> None:
        """Update the review status dict and redraw nodes."""
        self._review_marks = dict(marks)
        self._relayout()

    # ─── Badge strip settings (Display > Badges) ───────────────────────────────────────────────────────────────

    def badge_families(self) -> frozenset:
        return self._badge_cfg.families

    def badge_size(self) -> int:
        return self._badge_cfg.size

    def badge_detail(self) -> str:
        return self._badge_cfg.detail

    def badge_intensity(self) -> int:
        return self._badge_cfg.intensity

    def set_badge_families(self, families) -> None:
        fams = frozenset(f for f in families if f in _badges.FAMILIES)
        if fams != self._badge_cfg.families:
            self._badge_cfg.families = fams
            self._relayout()

    def set_badge_size(self, size_px) -> None:
        v = _badges.clamp_size(size_px)
        if v != self._badge_cfg.size:
            self._badge_cfg.size = v
            self._relayout()

    def set_badge_detail(self, mode: str) -> None:
        v = _badges.clean_detail(mode)
        if v != self._badge_cfg.detail:
            self._badge_cfg.detail = v
            self._relayout()

    def set_badge_intensity(self, pct) -> None:
        v = _badges.clamp_intensity(pct)
        if v != self._badge_cfg.intensity:
            self._badge_cfg.intensity = v
            self._relayout()

    def badge_state_counts(self) -> Dict[tuple, int]:
        """{(family, state): number of taxa in the loaded file carrying it} for the Legend (all nodes, incl. collapsed)."""
        if self._root is None:
            return {}
        nodes: List[_LayoutNode] = []
        stack = [self._root]
        while stack:
            n = stack.pop()
            nodes.append(n)
            stack.extend(n.children)
        return _badges.count_states(nodes, self._review_marks)

    def _badge_extents_for(self, node: "_LayoutNode", mark: str, radius: float) -> Dict[str, object]:
        """Rectangles the node's currently shown badges cover, in SCENE units relative to the node centre, as extents
        {'left','top','right','bottom','rects'} (each extent >= 0 = how far the badges reach beyond the centre; the
        rects are (l, t, r, b) tuples). Used so labels / counts step aside. Empty extents when nothing is shown."""
        cfg = self._badge_cfg
        out: Dict[str, object] = {"left": 0.0, "top": 0.0, "right": 0.0, "bottom": 0.0, "rects": []}
        bl = _badges.node_badges(node, mark)
        if not bl:
            return out
        zoom = max(0.05, cfg.zoom())
        shown = _badges.visible_badges(bl, cfg.families, cfg.detail, overview=_badges.is_overview(zoom), focused=False)
        if not shown:
            return out
        size = float(cfg.size)
        draw = size * (_badges.OVERVIEW_SCALE if (cfg.detail != "all" and _badges.is_overview(zoom)) else 1.0)
        n_total = sum(1 for b in bl if b.family in cfg.families)
        pos = _badges.rim_layout([b.family for b in shown], radius * zoom, size, n_total)
        rects = []
        for fam, cx, cy in pos:
            h = _badges.badge_extent(fam, draw) + 1.0
            rects.append(((cx - h) / zoom, (cy - h) / zoom, (cx + h) / zoom, (cy + h) / zoom))
        out["rects"] = rects
        out["left"] = max(0.0, -min(r[0] for r in rects))
        out["top"] = max(0.0, -min(r[1] for r in rects))
        out["right"] = max(0.0, max(r[2] for r in rects))
        out["bottom"] = max(0.0, max(r[3] for r in rects))
        return out

    def refresh_badge_geometry(self) -> None:
        """Re-measure every node's badges (the rim position in screen pixels depends on the zoom)."""
        for it in list(getattr(self, "_node_items", {}).values()):
            strip = getattr(it, "_strip", None)
            if strip is not None:
                strip.geometry_changed()

    def scale(self, sx, sy) -> None:                 # zoom changes: badge positions (screen px) follow the rim
        super().scale(sx, sy)
        self._notify_zoom()

    def resetTransform(self) -> None:
        super().resetTransform()
        self._notify_zoom()

    def setTransform(self, matrix, combine: bool = False) -> None:
        super().setTransform(matrix, combine)
        self._notify_zoom()

    def set_branch_style(self, style: str) -> None:
        """Set branch drawing style: 'square' (Manhattan) or 'rounded' (S-curve bezier)."""
        if style != self._branch_style:
            self._branch_style = style
            self._relayout()

    def toggle_shortcuts_overlay(self) -> None:
        """Show/hide the shortcut hint overlay."""
        if self._shortcuts_overlay.isVisible():
            self._shortcuts_overlay.hide()
        else:
            self._shortcuts_overlay.reposition(self.viewport().size())
            self._shortcuts_overlay.show()
            self._shortcuts_overlay.raise_()

    def set_support_filter(self, sf: str) -> None:
        """Apply a multi-metric support filter and rebuild the tree.

        sf must be a key in _SUPPORT_LEVELS.  Nodes (leaves) that fail
        the threshold are removed; the tree is fully rebuilt so counts
        and layouts reflect only the passing taxa.
        """
        if sf != getattr(self, "_support_filter", "all"):
            self._support_filter = sf
            self._rebuild_scene()

    def set_evidence_filter(self, max_tier: int = 6, min_reads: int = 0, basis: str = "direct") -> None:
        """Hide taxa below a minimum evidence tier and/or minimum read count (see gui.evidence_filter).

        The default (6, 0) is "show everything".  Hidden taxa that still have a shown descendant stay as connecting
        ancestors.  Rebuilds the scene only when the setting changes."""
        from .evidence_filter import clean_basis, clean_max_tier, clean_min_reads, is_active
        mt, mr, bs = clean_max_tier(max_tier), clean_min_reads(min_reads), clean_basis(basis)
        new = (mt, mr, bs) if is_active(mt, mr) else None
        if new != getattr(self, "_evidence_filter", None):
            self._evidence_filter = new
            self._rebuild_scene()

    def refresh_user_tiers(self) -> None:
        """The user's T6 marks changed (metrics were updated in place): rebuild the scene so tiers, badges, tooltips and the
        evidence filter follow the effective tier."""
        self._rebuild_scene()

    # ─── Internal scene building ────────────────────────────────────────────────

    def _build_scene(self, tree: dict) -> None:
        self._tree_data = tree
        self._rebuild_scene()

    def _rebuild_scene(self) -> None:
        if self._anim_timeline is not None:
            self._anim_timeline.stop()
            self._anim_timeline = None
        self._scene.clear()
        self._node_items.clear()
        self._placed_label_rects = []
        if not hasattr(self, "_tree_data") or self._tree_data is None:
            return

        self._root = _build_layout_tree(
            self._tree_data, depth=0, parent=None,
            selected_samples=self._selected_samples,
            focus_taxids=self._focus_taxids,
            support_filter=getattr(self, "_support_filter", "all"),
            evidence_filter=getattr(self, "_evidence_filter", None),
        )
        if self._root is None:
            return

        self._max_reads = max(1, self._root.max_node_reads())
        self._max_direct_reads = max(1, self._root.max_direct_reads())
        _apply_smart_collapse(self._root)

        # Compute effective layout constants from user-applied stretch scales
        self._eff_h_unit = _H_UNIT * self._h_scale
        self._eff_v_spacing = _V_SPACING * self._v_scale

        # Layout
        _assign_x(self._root, 0.0)
        self._apply_y_layout(self._root)

        # Draw — NoIndex is kept throughout; BSP rebuild would stall on large trees
        self._scene.setItemIndexMethod(QGraphicsScene.NoIndex)
        self._draw_counter = 0
        self._draw_subtree(self._root, None)

        # Fit
        self.fitInView(self._scene.itemsBoundingRect().adjusted(-20, -20, 20, 20),
                       Qt.KeepAspectRatio)
        self._apply_search_highlights()
        if hasattr(self, "_overlay_panel"):
            self._overlay_panel.raise_()

    def _draw_subtree(self, node: _LayoutNode,
                      parent_bar: Optional[float] = None,
                      parent_px: float = 0.0, parent_py: float = 0.0,
                      parent_r: float = 0.0) -> None:
        """Draw node and descendants.

        Square mode (default): parent_bar is the crossbar coordinate.
        Rounded mode: parent_px/py/r are the parent node's scene position and radius,
        used to draw S-curve bezier branches directly parent→child.
        """
        self._draw_counter = getattr(self, '_draw_counter', 0) + 1
        hu = self._eff_h_unit
        vs = self._eff_v_spacing
        if self._ltr_layout:
            px = node.y              # depth → X axis (grows rightward)
            py = node.x * hu         # leaf spread → Y axis (grows downward)
        else:
            px = node.x * hu         # leaf spread → X axis
            py = node.y              # depth → Y axis (grows downward)

        if self.comparison_active:
            color = _comparison_color(node, self._compare_a, self._compare_b)
        else:
            color = _metric_color(node, self._color_by, self._sample_colors)
        if self._count_display == "direct" and not (node.collapsed and node.children):
            radius = _node_radius(node.direct_reads, self._max_direct_reads, self._scale_mode)
        else:
            radius = _node_radius(node.reads, self._max_reads, self._scale_mode)
        radius = max(_MIN_RADIUS, radius * getattr(self, "_node_size_factor", 1.0))
        pen = QPen(color, _BRANCH_WIDTH)

        vis = node.visible_children()
        rounded = self._branch_style == "rounded"

        if rounded:
            # S-curve bezier from parent node to this node (skips crossbar/stub)
            if parent_bar is not None or (parent_px != 0.0 or parent_py != 0.0):
                path = QPainterPath()
                if self._ltr_layout:
                    mid_x = (parent_px + px) / 2
                    path.moveTo(parent_px + parent_r, parent_py)
                    path.cubicTo(mid_x, parent_py, mid_x, py, px - radius, py)
                else:
                    mid_y = (parent_py + py) / 2
                    path.moveTo(parent_px, parent_py + parent_r)
                    path.cubicTo(parent_px, mid_y, px, mid_y, px, py - radius)
                pi = QGraphicsPathItem(path)
                pi.setPen(pen)
                self._scene.addItem(pi)
            for c in vis:
                self._draw_subtree(c, None, px, py, radius)
        else:
            # Square (Manhattan) branches with crossbar
            if self._ltr_layout:
                if parent_bar is not None:
                    stub = QGraphicsLineItem(parent_bar, py, px - radius, py)
                    stub.setPen(pen)
                    self._scene.addItem(stub)
                if vis:
                    bar_x = px + vs * 0.5
                    stem = QGraphicsLineItem(px + radius, py, bar_x, py)
                    stem.setPen(pen)
                    self._scene.addItem(stem)
                    top_y    = vis[0].x  * hu
                    bottom_y = vis[-1].x * hu
                    cross = QGraphicsLineItem(bar_x, top_y, bar_x, bottom_y)
                    cross.setPen(pen)
                    self._scene.addItem(cross)
                    for c in vis:
                        self._draw_subtree(c, bar_x)
            else:
                if parent_bar is not None:
                    stub = QGraphicsLineItem(px, parent_bar, px, py - radius)
                    stub.setPen(pen)
                    self._scene.addItem(stub)
                if vis:
                    bar_y = py + vs * 0.5
                    stem = QGraphicsLineItem(px, py + radius, px, bar_y)
                    stem.setPen(pen)
                    self._scene.addItem(stem)
                    left_x  = vis[0].x  * hu
                    right_x = vis[-1].x * hu
                    bar = QGraphicsLineItem(left_x, bar_y, right_x, bar_y)
                    bar.setPen(pen)
                    self._scene.addItem(bar)
                    for c in vis:
                        self._draw_subtree(c, bar_y)

        # Node circle drawn on top of branch lines
        mark = self._review_marks.get(node.taxid, "")
        is_dark = node.taxid in self._dark_taxids
        node_item = _NodeItem(node, radius, color, self._sample_colors, review_mark=mark,
                              display_mode=self._node_display_mode, ltr_layout=self._ltr_layout,
                              dark_taxon=is_dark, color_by=self._color_by,
                              badge_cfg=self._badge_cfg)
        # Where the badges sit around the rim, in scene units at the current zoom (labels/counts step aside).
        _bx = (self._badge_extents_for(node, mark, radius) if node_item._strip is not None
               else {"rects": []})
        _brects = list(_bx["rects"])

        def _reach(side: str, lo: float, hi: float) -> float:
            """How far (scene units, >= radius) the badges reach from the node centre on ``side``, counting only the
            badges that overlap the band [lo, hi] on the other axis."""
            ext = radius
            for l, t, r, b in _brects:
                if side in ("left", "right") and not (t < hi and b > lo):
                    continue
                if side in ("top", "bottom") and not (l < hi and r > lo):
                    continue
                ext = max(ext, {"left": -l, "right": r, "top": -t, "bottom": b}[side])
            return ext
        node_item.setPos(px, py)
        node_item.setToolTip(self._build_tooltip(node, mark))
        self._scene.addItem(node_item)
        self._node_items[node.taxid] = node_item

        # Collapse triangle + descendant count badge
        if node.collapsed and node.children:
            tri = _CollapseTriangle(radius, color, pointing_right=self._ltr_layout)
            tri.setPos(px, py)
            self._scene.addItem(tri)
            n_desc = len(_layout_subtree_taxids(node)) - 1
            if n_desc > 0:
                cnt_item = QGraphicsTextItem(f"+{n_desc}")
                cnt_font = QFont(self._label_font)
                cnt_font.setPointSizeF(max(5.0, cnt_font.pointSizeF() - 1.0))
                cnt_item.setFont(cnt_font)
                cnt_item.setDefaultTextColor(color.lighter(140))
                if self._ltr_layout:
                    _cy = cnt_font.pointSizeF() + 2
                    cnt_item.setPos(px + _reach("right", -_cy, _cy) + 12, py - cnt_font.pointSizeF() - 2)
                else:
                    cnt_item.setPos(px - cnt_font.pointSizeF(),
                                    py + _reach("bottom", -cnt_font.pointSizeF(), cnt_font.pointSizeF() * 3) + 11)
                cnt_item.setFlag(QGraphicsItem.ItemIsSelectable, False)
                cnt_item.setAcceptedMouseButtons(Qt.NoButton)
                cnt_item.setToolTip(f"{n_desc} collapsed taxa — click to expand")
                self._scene.addItem(cnt_item)

        if self._should_show_label(node):
            label_text = self._make_label(node)
            fm = QFontMetrics(self._label_font)
            lbl_w = fm.horizontalAdvance(label_text) + 6
            lbl_h = fm.height()
            gap = 3  # px gap between node edge and label
            # candidate positions: (scene_x, scene_y, offset_x_from_node, offset_y_from_node)
            # (every side clears the node's badges, which sit around the rim: see _reach)
            e_top = _reach("top", -lbl_w / 2, lbl_w / 2)
            e_bot = _reach("bottom", -lbl_w / 2, lbl_w / 2)
            e_right = _reach("right", -lbl_h / 2, lbl_h / 2)
            e_left = _reach("left", -lbl_h / 2, lbl_h / 2)
            candidates = [
                (px - lbl_w / 2, py - e_top - lbl_h - gap,
                 -lbl_w / 2, -e_top - lbl_h - gap),                           # above (primary)
                (px - lbl_w / 2, py + e_bot + gap,
                 -lbl_w / 2, e_bot + gap),                                    # below
                (px + e_right + _LABEL_OFFSET, py - lbl_h / 2,
                 e_right + _LABEL_OFFSET, -lbl_h / 2),                        # right
                (px - e_left - lbl_w - _LABEL_OFFSET, py - lbl_h / 2,
                 -e_left - lbl_w - _LABEL_OFFSET, -lbl_h / 2),                # left
            ]
            best_off_x = candidates[0][2]
            best_off_y = candidates[0][3]
            best_rect = QRectF(candidates[0][0], candidates[0][1], lbl_w, lbl_h)
            best_overlap = float('inf')
            for sx, sy, off_x, off_y in candidates:
                rect = QRectF(sx, sy, lbl_w, lbl_h)
                overlap = sum(
                    rect.intersected(r).width() * rect.intersected(r).height()
                    for r in self._placed_label_rects if rect.intersects(r)
                )
                if overlap < best_overlap:
                    best_overlap = overlap
                    best_off_x, best_off_y = off_x, off_y
                    best_rect = rect
                if overlap == 0:
                    break  # perfect position found
            node_item.set_label(
                label_text, self._label_font,
                color if node.reads > 0 else C_TREE_DIM,
                best_off_x, best_off_y,
            )
            self._placed_label_rects.append(best_rect)

        # Other nodes' labels / hints avoid this node's badges as well as its own label.
        for _l, _t, _r, _b in _brects:
            self._placed_label_rects.append(QRectF(px + _l, py + _t, _r - _l, _b - _t))

        # ── Soft-call annotation (LCA-collapsed nodes) ─────────────────────────
        # When a node has most reads in one child sub-clade, show a small italic
        # annotation (e.g. "↳ Mustelidae 36%") below/beside the node.
        if not node.is_virtual_node:
            m_sc = node.data.get("metrics") or {}
            top_frac = float(m_sc.get("top_child_fraction") or 0)
            top_name = str(m_sc.get("top_child_name") or "")
            cumul_reads = int(m_sc.get("hard_reads") or 0)
            direct_reads = int(m_sc.get("direct_hard_reads") or 0)
            # Show annotation when top child carries ≥15% of clade and node is LCA-collapsed
            lca_collapsed = cumul_reads > 0 and direct_reads < cumul_reads * 0.5
            if top_frac >= 0.15 and top_name and lca_collapsed:
                ann_text = f"↳ {top_name}  {top_frac * 100:.0f}%"
                ann_item = QGraphicsTextItem(ann_text)
                ann_font = QFont(self._label_font)
                ann_font.setPointSizeF(max(5.0, ann_font.pointSizeF() - 1.5))
                ann_font.setItalic(True)
                ann_item.setFont(ann_font)
                ann_item.setDefaultTextColor(QColor("#5a8090"))
                # Position below the node label area
                ann_fm = QFontMetrics(ann_font)
                ann_h = ann_fm.height()
                _ann_w = ann_fm.horizontalAdvance(ann_text) + 6
                if self._ltr_layout:
                    ann_x = px + radius + 2
                    ann_y = py + _reach("bottom", radius + 2, radius + 2 + _ann_w) + 2
                else:
                    ann_x = px - ann_fm.horizontalAdvance(ann_text) / 2
                    ann_y = py + _reach("bottom", ann_x - px, ann_x - px + _ann_w) + 2
                # W55: nodes of a chain sit a few px apart, so their "↳ child NN%" hints stacked on top of each
                # other (and on the labels).  A hint that would overlap a label / another hint is left out (the
                # same text is in the node's tooltip); the ones that are drawn are registered so labels avoid them.
                ann_rect = QRectF(ann_x, ann_y, ann_fm.horizontalAdvance(ann_text) + 6, ann_h)
                if any(ann_rect.intersects(r) for r in self._placed_label_rects):
                    return
                self._placed_label_rects.append(ann_rect)
                ann_item.setPos(ann_x, ann_y)
                ann_item.setFlag(QGraphicsItem.ItemIsSelectable, False)
                ann_item.setAcceptedMouseButtons(Qt.NoButton)
                ann_item.setToolTip(
                    f"LCA soft-call: most reads ({top_frac * 100:.1f}%) in {top_name} sub-clade.\n"
                    f"RELIC-LCA assigned to this rank because reads also matched sister clades.\n"
                    f"Use 'fillet deconvolve' for species-level resolution."
                )
                self._scene.addItem(ann_item)

    def _passes_support_filter(self, node: _LayoutNode) -> bool:
        if node.is_virtual_node:
            return True  # always show the unclassified branch
        sf = getattr(self, "_support_filter", "all")
        reads = node.reads
        flags = node.flags
        if sf == "all":
            return True
        if sf == "confident":
            return reads >= 10 and "low_read_support" not in flags
        if sf == "high":
            return reads >= 100 and "low_read_support" not in flags
        if sf == "flagged":
            return len(flags) > 0
        return True

    # Wording is about EVIDENCE LINES (a yes/no tally over the lines assessable for the taxon, scheme c5),
    # deliberately not "authentic"/"modern": the authenticity read-out is the spider chart's A score.
    # The glyph is NOT part of the label: the tooltip prints the node's own badge glyph first (the same
    # symbol as the legend and the on-tree badge: hexagon, pentagon, square, diamond, triangle, X).
    _TIER_LABELS = {t: f"Evidence tier {t} — {_TIER_SHORT[t]}" for t in (1, 2, 3, 4, 5, 6, 0)}
    # Descriptions for every flag summarize_assignments() (relic_lca.py) can
    # actually write into TaxonSummary.flags. Keep this in sync with that
    # function's `flags.append(...)` calls -- a stale/renamed key here just
    # falls back to showing the raw internal flag string in the tooltip.
    _FLAG_DESCRIPTIONS = {
        "negative_control_overlap": "reads also detected in a blank/negative control sample",
        "conflicted_reads_present": "some reads have ambiguous cross-clade support",
        "low_read_support": "read count below the flagging threshold — treat as tentative",
        "no_reference_length_for_breadth": "reference length unavailable — breadth could not be computed",
        "low_reference_breadth": "reference breadth below the flagging threshold",
        "stacked_locus_warning": "reads pile on one locus — possible contamination or conserved-region artifact",
        "high_ses_warning": "high stack excess score or few covered windows — consistent with a conserved-locus cross-clade false positive",
        "single_reference_species": "species/subspecies call backed by only one reference accession — no cross-accession corroboration",
        "incongruent_with_dominant": "this taxon's family is absent from the sample's dominant clades",
        "user_contaminant": "flagged as a known contaminant",
        "stacking_present_but_supported": "reads pile on one locus, but sufficient non-stacked evidence remains",
        "short_reference_unassessable": "reference too short to reliably assess within-locus stacking",
        "windows_rank_promoted": "assignment promoted to a higher rank due to limited reference-window coverage",
        "short_fragment_only": "≥90% of reads are 24-30bp — least-resolvable length band",
    }

    @staticmethod
    def _build_tooltip(node: _LayoutNode, review_mark: str = "") -> str:
        if node.is_virtual_node:
            return _build_virtual_tooltip(node)
        m = node.data.get("metrics") or {}
        by_sample = m.get("by_sample") or {}
        from ..authenticity_spokes import node_mean_damage_score   # W41b (B7)
        dmg = node_mean_damage_score(m)
        wt =float(m.get("weighted_reads") or 0)
        post = float(m.get("mean_posterior") or 0)
        blank = float(m.get("blank_fraction") or 0)
        breadth = float(m.get("best_reference_breadth") or 0)
        mean_breadth = float(m.get("mean_reference_breadth") or 0)
        max_stack = int(m.get("max_stack_depth") or 0)
        conf = int(m.get("conflicted_reads") or 0)
        stk = float(m.get("stack_concentration") or m.get("top_locus_fraction") or 0)
        unique_refs = int(m.get("unique_references") or 0)
        rpm = float(m.get("reads_per_million") or 0)
        cumul = node.all_reads()

        DIM = "#7890a0"
        FG  = "#e6edf3"
        WARN = "#e08028"

        def _row(label: str, val: str, color: str = FG) -> str:
            return (f'<tr><td style="color:{DIM}; padding-right:10px;">{label}</td>'
                    f'<td style="color:{color};">{val}</td></tr>')

        auth_badge = node.authenticity_badge
        auth_tier = node.authenticity_tier

        # Core classification metrics
        reads_str = f"{node.reads:,} direct"
        if cumul > node.reads:
            reads_str += f" / {cumul:,} cumul."
        rows = [
            _row("Rank",      node.data.get("rank") or "no rank"),
            _row("Taxid",     node.taxid),
            _row("Reads",     reads_str),
            _row("Weighted",  f"{wt:.1f}"),
            _row("Posterior", f"{post:.3f}"),
        ]

        # Evidence tier with full description (glyph = the legend/badge glyph for this tier)
        if auth_tier is not None:
            tier_label = TaxonGraphicsTree._TIER_LABELS.get(auth_tier, f"Evidence tier {auth_tier}")
            _glyph = _tier_html_glyph(auth_tier)
            try:
                _frac = _tier_fraction_text(m, _SPOKE_CTX[0])
                _sch = _node_tier_scheme(m, _SPOKE_CTX[0])
                if _sch == "legacy":
                    from ..authenticity_spokes import TIER_WORDING_LEGACY as _TWL
                    tier_label = _TWL.get(auth_tier, tier_label)
                elif _sch == "c5":
                    from ..authenticity_spokes import TIER_SHORT_C5 as _TS5
                    tier_label = f"Evidence tier {auth_tier} — {_TS5.get(auth_tier, '')}"
                else:   # W41b (A1/B11): c6 label + the actual reason (cap / unmet line); blank rows say 'blank control (not graded)'
                    from ..authenticity_spokes import node_tier_short as _nts
                    tier_label = f"Evidence tier {auth_tier} — {_nts(dict(m, authenticity_tier=auth_tier), _SPOKE_CTX[0])}"
                _tier_tail = f"{_frac} lines met" + (", provisional scheme" if _sch in ("c5", "c6") else ", legacy scheme")
            except Exception:
                _tier_tail = ""
            from .. import user_tier as _ut
            if _ut.is_user_set(m):      # the user's own T6 mark: say so, and what the computed tier was
                tier_label = f"Evidence tier {auth_tier} — set by you ({_ut.user_tier_text(m)}); right-click to restore"
                _tier_tail = ""
            # Short header (glyph + tier + short wording), then the detail ([reason], n lines met) wrapped below it,
            # so no line of the tooltip is longer than TOOLTIP_WRAP_CHARS (nothing is dropped).
            _head, _sep, _why = tier_label.rpartition(" [")
            if _sep and _why.endswith("]"):
                _why = _why[:-1]
            else:
                _head, _why = tier_label, ""
            _head_html = _wrap_html(_head, TOOLTIP_WRAP_CHARS - 4)
            rows.append(_row("Evidence tier", f"{_glyph}  {_head_html}" if _glyph else _head_html))
            if _why:
                rows.append(_row("", "Reason: " + _wrap_html(_why, TOOLTIP_WRAP_CHARS - 12)))
            if _tier_tail:
                rows.append(_row("", _wrap_html(_tier_tail, TOOLTIP_WRAP_CHARS - 12)))

        # Caption card for the rim badges: one row per active non-tier family, with the very glyph the tree draws.
        _FAM_ROW = {"review": "Your review", "context": "Context", "caveat": "Caveat"}
        for _b in _badges.node_badges(node, review_mark):
            if _b.family == "tier":
                continue
            _img = _badges.html_img(_b.family, _b.state, 14)
            _col = WARN if _b.attention else FG
            _txt = _b.label if _b.family == "review" else (_b.detail or _b.label)
            rows.append(_row(_FAM_ROW[_b.family], f"{_img}&nbsp; {_txt}", _col))

        # Coverage / breadth
        if breadth > 0:
            rows.append(_row("Best breadth", f"{breadth:.3f}"))
        if mean_breadth > 0:
            rows.append(_row("Mean breadth", f"{mean_breadth:.3f}"))
        if max_stack > 0:
            rows.append(_row("Max stack",    str(max_stack)))
        if unique_refs > 0:
            rows.append(_row("Unique refs",  str(unique_refs)))

        # Damage & contamination signals
        if dmg > 0:
            dmg_color = "#90caf9" if dmg >= 0.10 else (WARN if dmg >= 0.03 else FG)
            rows.append(_row("Damage",       f"{dmg:.3f}", dmg_color))
        if blank > 0:
            bk_color = WARN if blank >= 0.10 else FG
            rows.append(_row("Blank frac.",  f"{blank:.4f}", bk_color))
        if stk > 0:
            rows.append(_row("Stack conc.",  f"{stk:.3f}"))
        if conf > 0:
            rows.append(_row("Conflicted",   str(conf)))
        if rpm > 0:
            rows.append(_row("RPM",          f"{rpm:.2f}"))

        # Per-sample breakdown with damage
        sample_rows = ""
        if by_sample:
            visible = [
                (sid,
                 int((sm or {}).get("hard_reads") or 0),
                 float((sm or {}).get("mean_damage_score") or 0))
                for sid, sm in sorted(by_sample.items())
                if int((sm or {}).get("hard_reads") or 0) > 0
            ]
            if visible:
                sample_rows = (
                    f'<tr><td colspan="2" style="color:{DIM}; padding-top:6px;">'
                    f'<i>Per sample:</i></td></tr>'
                )
                for sid, r, d in visible:
                    dmg_note = f"  dmg={d:.3f}" if d > 0 else ""
                    sample_rows += _row(sid, f"{r:,}{dmg_note}")

        # Flags with descriptions
        flags_row = ""
        if node.flags:
            flag_lines = []
            for f in node.flags:
                desc = TaxonGraphicsTree._FLAG_DESCRIPTIONS.get(f, f)
                flag_lines.append("⚑ " + _wrap_html(desc, TOOLTIP_WRAP_CHARS - 2))
            flags_row = (
                f'<tr><td colspan="2" style="color:{WARN}; padding-top:6px;">'
                + "<br>".join(flag_lines) + "</td></tr>"
            )

        # Simulation ground truth: outcomes of the simulated reads CALLED at this
        # node (what drives the Simulation-truth colour/pie), or a legacy notice.
        _s_cat, _s_spec, _s_called, _s_mixed = node.sim_effective()
        if _s_called:
            tot = sum(_s_called.values())
            parts = []
            for c in _SIM_CALLED_ORDER:
                n = _s_called.get(c, 0)
                if n:
                    parts.append(f"{_SIM_TOOLTIP_LABELS[c]} {n:,} ({100.0 * n / tot:.0f}%)")
            rolled = node.collapsed and bool(node.children)
            rows.append(_row(
                "Sim. reads called here" + (" (incl. collapsed descendants)" if rolled else ""),
                f"{tot:,}",
            ))
            for p in parts:
                rows.append(_row("", p))
        elif node.simulation_colour_basis == "truth" and node.simulation_category:
            rows.append(_row("Sim. colour",
                             _wrap_html("legacy truth-based colouring; re-score to enable called-here colouring",
                                        TOOLTIP_WRAP_CHARS - 14),
                             WARN))

        deconv_row = ""   # (deconvolution is now one of the "Caveat" rows of the caption card above)

        return (
            f'<table style="font-family:Consolas,monospace; font-size:9pt;">'
            f'<tr><td colspan="2" style="color:#e6edf3; font-weight:bold; '
            f'font-size:10pt; padding-bottom:4px;">{node.name}</td></tr>'
            f'{"".join(rows)}{sample_rows}{flags_row}{deconv_row}'
            f'</table>'
        )

    # ─── Mouse / keyboard ──────────────────────────────────────────────────────

    def wheelEvent(self, event: QWheelEvent) -> None:
        try:
            mods = event.modifiers()
            delta_y = event.angleDelta().y()
            factor = 1.15 if delta_y > 0 else 1.0 / 1.15
            if mods & Qt.ControlModifier and mods & Qt.ShiftModifier:
                # Ctrl+Shift+scroll → depth spacing (_v_scale)
                # In TTB layout v_scale is vertical; in LTR it is horizontal
                self._v_scale = max(0.15, min(8.0, self._v_scale * factor))
                self._scale_relayout()
                cur = Qt.SizeHorCursor if self._ltr_layout else Qt.SizeVerCursor
                self.viewport().setCursor(cur)
                self._cursor_reset_timer.start()
                event.accept()
            elif mods & Qt.ControlModifier:
                # Ctrl+scroll → uniform zoom (view transform, does not distort)
                cur = self.transform().m11()
                new_sx = cur * factor
                if new_sx < 0.01:
                    new_sx = 0.01
                elif new_sx > 200.0:
                    new_sx = 200.0
                if abs(new_sx - cur) > 1e-6:
                    self.scale(new_sx / cur, new_sx / cur)
                    # Debounce: relayout labels ~280ms after zoom settles
                    self._zoom_relabel_timer.start()
                event.accept()
            elif mods & Qt.ShiftModifier:
                # Shift+scroll → leaf spacing (_h_scale)
                # In TTB layout h_scale is horizontal; in LTR it is vertical
                self._h_scale = max(0.15, min(8.0, self._h_scale * factor))
                self._scale_relayout()
                cur = Qt.SizeVerCursor if self._ltr_layout else Qt.SizeHorCursor
                self.viewport().setCursor(cur)
                self._cursor_reset_timer.start()
                event.accept()
            else:
                super().wheelEvent(event)
        except Exception:
            super().wheelEvent(event)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MiddleButton:
            self._mid_pan_active = True
            self._mid_pan_start = event.pos()
            self.viewport().setCursor(Qt.ClosedHandCursor)
            event.accept()
            return

        if event.button() == Qt.LeftButton:
            self._left_pan_start = QPointF(event.pos())
            self._left_pan_dragging = False
            self._deselect_timer.stop()
            # Fire selection immediately on press.
            # Use items(rect) for robust hit-testing: handles label sub-items,
            # multi-select rings, and items with small bounding rects.
            ep = event.pos()
            hit_items = self.items(QRect(ep.x() - 5, ep.y() - 5, 11, 11))
            item = next((it for it in hit_items if isinstance(it, _NodeItem)), None)
            if item is None:
                item = self._strip_owner_at(ep)     # a click on the badge strip selects its node
            if item is None:
                # Walk parent chain for any hit subitem
                scene_pos = self.mapToScene(ep)
                top = self._scene.itemAt(scene_pos, QTransform())
                while top is not None and not isinstance(top, _NodeItem):
                    top = top.parentItem()
                item = top if isinstance(top, _NodeItem) else None
            if isinstance(item, _NodeItem):
                node = item.layout_node
                if event.modifiers() & Qt.ControlModifier:
                    self._toggle_multi_select(node)
                else:
                    self._select_node(node)
            else:
                # Defer deselect: cancelled if user starts a drag before 80ms
                self._deselect_timer.start()
                self.viewport().setCursor(Qt.OpenHandCursor)
            event.accept()
            return

        super().mousePressEvent(event)

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        if self._mid_pan_active:
            delta = event.pos() - self._mid_pan_start
            self._mid_pan_start = QPointF(event.pos())
            self.horizontalScrollBar().setValue(
                self.horizontalScrollBar().value() - int(delta.x())
            )
            self.verticalScrollBar().setValue(
                self.verticalScrollBar().value() - int(delta.y())
            )
            event.accept()
            return

        if event.buttons() & Qt.LeftButton and self._left_pan_start is not None:
            delta = event.pos() - self._left_pan_start
            if not self._left_pan_dragging and delta.manhattanLength() > 5:
                self._deselect_timer.stop()   # drag started — no deselect
                self._left_pan_dragging = True
                self.viewport().setCursor(Qt.ClosedHandCursor)
            if self._left_pan_dragging:
                self.horizontalScrollBar().setValue(
                    self.horizontalScrollBar().value() - int(delta.x())
                )
                self.verticalScrollBar().setValue(
                    self.verticalScrollBar().value() - int(delta.y())
                )
                self._left_pan_start = QPointF(event.pos())
                event.accept()
                return

        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MiddleButton and self._mid_pan_active:
            self._mid_pan_active = False
            self.viewport().unsetCursor()
            event.accept()
            return
        if event.button() == Qt.LeftButton:
            self._left_pan_start = None
            self._left_pan_dragging = False
            self.viewport().unsetCursor()
            event.accept()
            return
        super().mouseReleaseEvent(event)

    def _strip_owner_at(self, ep) -> Optional["_NodeItem"]:
        """The node whose badge strip lies under view position ``ep`` (strips ignore the view transform, so the plain
        scene hit-test with an identity device transform cannot find them; view-level items() can)."""
        for it in self.items(QRect(ep.x() - 1, ep.y() - 1, 3, 3)):
            if isinstance(it, _BadgeStripItem):
                return it.parentItem()
        return None

    def mouseDoubleClickEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.LeftButton:
            scene_pos = self.mapToScene(event.pos())
            item = self._scene.itemAt(scene_pos, QTransform())
            while item is not None and not isinstance(item, _NodeItem):
                item = item.parentItem()
            if item is None:
                item = self._strip_owner_at(event.pos())
            if isinstance(item, _NodeItem):
                node = item.layout_node
                if node.children:
                    node.collapsed = not node.collapsed
                    self._relayout()
                event.accept()
                return
        super().mouseDoubleClickEvent(event)

    def scrollContentsBy(self, dx: int, dy: int) -> None:
        super().scrollContentsBy(dx, dy)
        self._reposition_overlay()

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._reposition_overlay()
        if hasattr(self, '_shortcuts_overlay') and self._shortcuts_overlay.isVisible():
            self._shortcuts_overlay.reposition(self.viewport().size())

    def _show_user_tier_help(self) -> None:
        from .explainer_widgets import ExplainerHub
        ExplainerHub.instance().show("tier.user_t6", near=self)

    def _show_review_marks_help(self) -> None:
        from .explainer_widgets import ExplainerHub
        ExplainerHub.instance().show("review.marks", near=self)

    def contextMenuEvent(self, event: QContextMenuEvent) -> None:
        scene_pos = self.mapToScene(event.pos())
        item = self._scene.itemAt(scene_pos, QTransform())
        while item is not None and not isinstance(item, _NodeItem):
            item = item.parentItem()
        if item is None:
            item = self._strip_owner_at(event.pos())

        menu = QMenu(self)
        if isinstance(item, _NodeItem):
            node = item.layout_node

            # ── Virtual (unclassified/excluded) nodes: simplified menu ────────
            if node.is_virtual_node:
                lbl = QAction(f"Category: {node.name}", self)
                lbl.setEnabled(False)
                menu.addAction(lbl)
                menu.addSeparator()
                if node.children:
                    if node.collapsed:
                        a = QAction("Expand", self)
                        a.triggered.connect(lambda: self._toggle_and_relayout(node, False))
                        menu.addAction(a)
                    else:
                        a = QAction("Collapse", self)
                        a.triggered.connect(lambda: self._toggle_and_relayout(node, True))
                        menu.addAction(a)
                    menu.addSeparator()
                if node.reads > 0:
                    a_ext = QAction(f"Extract reads ({node.reads:,})…", self)
                    a_ext.triggered.connect(lambda _c=False, tid=node.taxid: self._emit_extract([tid]))
                    menu.addAction(a_ext)
                a_copy = QAction("Copy category name", self)
                a_copy.triggered.connect(lambda _c=False, n=node.name: QApplication.clipboard().setText(n))
                menu.addAction(a_copy)
                menu.exec(event.globalPos())
                return
            # ── End virtual node fast-path ────────────────────────────────────

            if node.children:
                if node.collapsed:
                    act_expand = QAction(f"Expand '{node.name}'", self)
                    act_expand.triggered.connect(lambda: self._toggle_and_relayout(node, False))
                    menu.addAction(act_expand)
                    act_expand_sub = QAction("Expand subtree", self)
                    act_expand_sub.triggered.connect(
                        lambda: self._expand_subtree(node)
                    )
                    menu.addAction(act_expand_sub)
                else:
                    act_collapse = QAction(f"Collapse '{node.name}'", self)
                    act_collapse.triggered.connect(lambda: self._toggle_and_relayout(node, True))
                    menu.addAction(act_collapse)
                    act_collapse_sub = QAction("Collapse subtree", self)
                    act_collapse_sub.triggered.connect(
                        lambda _c=False, n=node: self._collapse_subtree(n)
                    )
                    menu.addAction(act_collapse_sub)
                menu.addSeparator()

            act_show_label = QAction("Show label", self)
            act_show_label.setCheckable(True)
            act_show_label.setChecked(node.force_show_label)
            act_show_label.setToolTip(
                "Force this node's name label to always show, regardless of the "
                "active label-visibility mode (useful for a low-importance node "
                "hidden by the current density setting)."
            )
            act_show_label.triggered.connect(
                lambda checked, n=node: self._toggle_force_label(n, checked)
            )
            menu.addAction(act_show_label)
            menu.addSeparator()

            act_extract = QAction(f"Extract reads for '{node.name}'…", self)
            act_extract.triggered.connect(lambda: self._emit_extract([node.taxid]))
            menu.addAction(act_extract)
            act_extract_sub = QAction("Extract reads for subtree…", self)
            act_extract_sub.triggered.connect(
                lambda: self._emit_extract(self._collect_subtree_taxids(node))
            )
            menu.addAction(act_extract_sub)
            if node.reads > 0:     # W41a: the large, resizable alignment window for this taxon
                act_aln = QAction("Open large alignment window", self)
                act_aln.triggered.connect(
                    lambda _c=False, tid=node.taxid, nm=node.name: self.open_alignment_requested.emit(tid, nm)
                )
                menu.addAction(act_aln)
            menu.addSeparator()

            act_copy_name = QAction("Copy name", self)
            act_copy_name.triggered.connect(
                lambda: QApplication.clipboard().setText(node.name)
            )
            menu.addAction(act_copy_name)
            act_copy_id = QAction("Copy taxid", self)
            act_copy_id.triggered.connect(
                lambda: QApplication.clipboard().setText(node.taxid)
            )
            menu.addAction(act_copy_id)
            act_ncbi = QAction("View on NCBI Taxonomy…", self)
            act_ncbi.triggered.connect(
                lambda: QDesktopServices.openUrl(
                    QUrl(f"https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={node.taxid}")
                )
            )
            menu.addAction(act_ncbi)
            act_copy_lineage = QAction("Copy full lineage", self)
            act_copy_lineage.triggered.connect(
                lambda _c=False, n=node: self._copy_lineage(n)
            )
            menu.addAction(act_copy_lineage)
            act_show_list = QAction("Show in List view", self)
            act_show_list.triggered.connect(
                lambda _c=False, tid=node.taxid: self.show_in_list_requested.emit(tid)
            )
            menu.addAction(act_show_list)
            act_bookmark = QAction("Bookmark this taxon", self)
            act_bookmark.triggered.connect(
                lambda _c=False, n=node: self.bookmark_requested.emit(n.taxid, n.name)
            )
            menu.addAction(act_bookmark)
            act_rerun = QAction("Run new analysis…", self)
            act_rerun.triggered.connect(lambda: self.rerun_requested.emit())
            menu.addAction(act_rerun)
            act_reclassify = QAction(f"Re-classify subtree of '{node.name}'…", self)
            act_reclassify.triggered.connect(
                lambda _c=False, n=node: self.reclassify_requested.emit(
                    list(_subtree_taxids(n.data)), n.name
                )
            )
            menu.addAction(act_reclassify)
            menu.addSeparator()

            # Review marks
            current_mark = self._review_marks.get(node.taxid, "")
            mark_menu = QMenu("Mark as…", self)
            for mark_key, mark_label in [
                ("reviewed",    "✓ Reviewed"),
                ("uncertain",   "? Uncertain"),
                ("rejected",    "✗ Rejected"),
                ("contaminant", "C Contaminant"),
            ]:
                act_m = QAction(mark_label, self)
                act_m.setCheckable(True)
                act_m.setChecked(current_mark == mark_key)
                act_m.triggered.connect(
                    lambda _chk, mk=mark_key, tid=node.taxid: self._set_review_mark(tid, mk)
                )
                mark_menu.addAction(act_m)
            if current_mark:
                mark_menu.addSeparator()
                act_clear = QAction("Clear mark", self)
                act_clear.triggered.connect(
                    lambda _chk=False, tid=node.taxid: self._set_review_mark(tid, "")
                )
                mark_menu.addAction(act_clear)
            menu.addMenu(mark_menu)
            act_marks_help = QAction("What do review marks mean?", self)    # W41a
            act_marks_help.triggered.connect(self._show_review_marks_help)
            menu.addAction(act_marks_help)
            menu.addSeparator()

            # User-assigned tier T6 (a reversible override kept in your own marks; the computed tier is never changed)
            from .. import user_tier as _ut
            _is_user = _ut.is_user_set(node.data.get("metrics"))
            _sub_user = any(_ut.is_user_set((_d.get("metrics") if isinstance(_d, dict) else None))
                            for _d in _iter_subtree_dicts(node.data))
            _tid = node.taxid
            act_t6 = QAction("Mark as T6 (user contaminant)", self)
            act_t6.setToolTip("Set this taxon's evidence tier to T6 yourself. Reversible; the computed tier stays stored.")
            act_t6.setEnabled(not _is_user)
            act_t6.triggered.connect(lambda _c=False, t=_tid: self.user_tier_requested.emit(t, True, False))
            menu.addAction(act_t6)
            act_t6d = QAction("Mark as T6 (user contaminant): this node and all descendants", self)
            act_t6d.setToolTip("Set T6 for this taxon and every taxon below it as the tree is now. Reversible.")
            act_t6d.triggered.connect(lambda _c=False, t=_tid: self.user_tier_requested.emit(t, True, True))
            menu.addAction(act_t6d)
            act_rest = QAction("Restore computed tier", self)
            act_rest.setToolTip("Remove your T6 mark from this taxon and show its computed tier again.")
            act_rest.setEnabled(_is_user)
            act_rest.triggered.connect(lambda _c=False, t=_tid: self.user_tier_requested.emit(t, False, False))
            menu.addAction(act_rest)
            act_restd = QAction("Restore computed tier: this node and all descendants", self)
            act_restd.setToolTip("Remove your T6 marks from this taxon and every taxon below it.")
            act_restd.setEnabled(_sub_user)
            act_restd.triggered.connect(lambda _c=False, t=_tid: self.user_tier_requested.emit(t, False, True))
            menu.addAction(act_restd)
            act_t6help = QAction("What does the T6 mark mean?", self)
            act_t6help.triggered.connect(self._show_user_tier_help)
            menu.addAction(act_t6help)
            menu.addSeparator()

            # ── Select submenu ────────────────────────────────────────────────
            sel_menu = QMenu("Select…", self)

            is_selected = node.taxid in self._multi_selected_taxids
            act_sel_toggle = QAction(
                "Remove from selection" if is_selected else "Add to selection (Ctrl+click)", self
            )
            act_sel_toggle.triggered.connect(
                lambda _c=False, n=node: self._toggle_multi_select(n)
            )
            sel_menu.addAction(act_sel_toggle)

            act_sel_only = QAction("Select only this node", self)
            act_sel_only.triggered.connect(
                lambda _c=False, tid=node.taxid: self.set_multi_selection([tid])
            )
            sel_menu.addAction(act_sel_only)

            sel_menu.addSeparator()

            act_sel_sub = QAction("Select subtree", self)
            act_sel_sub.triggered.connect(
                lambda _c=False, n=node: self.set_multi_selection(
                    self._collect_subtree_taxids(n)
                )
            )
            sel_menu.addAction(act_sel_sub)

            act_add_sub = QAction("Add subtree to selection", self)
            act_add_sub.triggered.connect(
                lambda _c=False, n=node: self.set_multi_selection(
                    list(set(list(self._multi_selected_taxids) + self._collect_subtree_taxids(n)))
                )
            )
            sel_menu.addAction(act_add_sub)

            act_sel_leaves = QAction("Select leaves in subtree", self)
            act_sel_leaves.triggered.connect(
                lambda _c=False, n=node: self.set_multi_selection(
                    [t for t in self._collect_subtree_taxids(n)
                     if t in self._node_items and not self._node_items[t].layout_node.children]
                )
            )
            sel_menu.addAction(act_sel_leaves)

            sel_menu.addSeparator()

            act_sel_sibs = QAction("Select siblings", self)
            def _do_sel_siblings(n=node):
                parent = n.parent
                if parent:
                    sibs = [c.taxid for c in parent.children if c.taxid != n.taxid]
                    self.set_multi_selection(sibs)
            act_sel_sibs.triggered.connect(lambda _c=False, fn=_do_sel_siblings: fn())
            sel_menu.addAction(act_sel_sibs)

            act_sel_sib_incl = QAction("Select siblings + this node", self)
            def _do_sel_siblings_incl(n=node):
                parent = n.parent
                if parent:
                    sibs = [c.taxid for c in parent.children]
                    self.set_multi_selection(sibs)
            act_sel_sib_incl.triggered.connect(lambda _c=False, fn=_do_sel_siblings_incl: fn())
            sel_menu.addAction(act_sel_sib_incl)

            sel_menu.addSeparator()

            # Global select operations available from node context
            act_sel_all = QAction("Select all nodes", self)
            act_sel_all.triggered.connect(
                lambda: self.set_multi_selection(list(self._node_items.keys()))
            )
            sel_menu.addAction(act_sel_all)

            act_sel_all_leaves = QAction("Select all leaves", self)
            act_sel_all_leaves.triggered.connect(
                lambda: self.set_multi_selection(
                    [tid for tid, itm in self._node_items.items()
                     if not itm.layout_node.children]
                )
            )
            sel_menu.addAction(act_sel_all_leaves)

            act_sel_reads = QAction("Select nodes with direct reads", self)
            act_sel_reads.triggered.connect(
                lambda: self.set_multi_selection(
                    [tid for tid, itm in self._node_items.items()
                     if itm.layout_node.direct_reads > 0]
                )
            )
            sel_menu.addAction(act_sel_reads)

            act_sel_inv = QAction("Invert selection", self)
            act_sel_inv.triggered.connect(
                lambda: self.set_multi_selection(
                    [tid for tid in self._node_items if tid not in self._multi_selected_taxids]
                )
            )
            sel_menu.addAction(act_sel_inv)

            menu.addMenu(sel_menu)
            menu.addSeparator()

        # Multi-selection actions
        if self._multi_selected_taxids:
            n_sel = len(self._multi_selected_taxids)
            act_extract_sel = QAction(f"Extract reads for {n_sel} selected taxa…", self)
            act_extract_sel.triggered.connect(
                lambda: self._emit_extract(list(self._multi_selected_taxids))
            )
            menu.addAction(act_extract_sel)

            act_focus = QAction(f"Focus: show subtree of {n_sel} selected taxa", self)
            act_focus.triggered.connect(self._focus_selected_subtree)
            menu.addAction(act_focus)

            act_clear_sel = QAction("Clear selection (Ctrl+click to add/remove)", self)
            act_clear_sel.triggered.connect(self._clear_multi_selection)
            menu.addAction(act_clear_sel)
            menu.addSeparator()

        if self._focus_taxids is not None:
            act_unfocus = QAction("Return to full tree", self)
            act_unfocus.triggered.connect(self.clear_focus)
            menu.addAction(act_unfocus)
            menu.addSeparator()

        act_fit = QAction("Fit to window", self)
        act_fit.triggered.connect(self._fit_all)
        menu.addAction(act_fit)
        act_expand_all = QAction("Expand all", self)
        act_expand_all.triggered.connect(self.expand_all)
        menu.addAction(act_expand_all)
        act_collapse_all = QAction("Collapse all", self)
        act_collapse_all.triggered.connect(self.collapse_all)
        menu.addAction(act_collapse_all)
        menu.exec(event.globalPos())

    # ─── Helpers ───────────────────────────────────────────────────────────────

    def _copy_lineage(self, node: _LayoutNode) -> None:
        """Walk the parent chain to build a semicolon-separated lineage string and copy it."""
        parts: List[str] = []
        cur: Optional[_LayoutNode] = node
        while cur is not None:
            parts.append(cur.name)
            cur = cur.parent
        parts.reverse()
        QApplication.clipboard().setText("; ".join(parts))

    def _make_label(self, node: _LayoutNode) -> str:
        """Build the node label string according to the current label mode."""
        if node.is_virtual_node:
            reads = node.reads
            if reads > 0:
                return f"[{node.name}  {reads:,}]"
            return f"[{node.name}]"
        if self.comparison_active:
            ra = node.by_sample.get(self._compare_a, 0)
            rb = node.by_sample.get(self._compare_b, 0)
            if ra > 0 or rb > 0:
                return f"{node.name}  (A:{ra:,}  B:{rb:,})"
            return node.name
        m = node.data.get("metrics") or {}
        if self._label_mode == "name":
            return node.name
        if self._label_mode == "name_damage":
            from ..authenticity_spokes import node_mean_damage_score   # W41b (B7)
            dmg = node_mean_damage_score(m)
            if node.reads > 0 and dmg > 0:
                return f"{node.name}  ({dmg:.2f})"
            return node.name
        if self._label_mode == "name_tier":
            badge = _TIER_GLYPHS.get(node.authenticity_tier, "") if node.authenticity_badge else ""
            if node.reads > 0 and badge:
                return f"{node.name}  {badge}"
            return node.name
        # default: "name_reads"
        # node.reads = cumulative_hard_reads (reads at node + all descendants)
        # node.direct_reads = direct_hard_reads (reads assigned only to this node)
        cumul = node.reads
        direct = node.direct_reads
        mode = self._count_display
        # Collapsed nodes always show cumulative reads regardless of display mode
        is_collapsed_parent = node.collapsed and bool(node.children)
        if is_collapsed_parent:
            if cumul > 0:
                if mode == "both" and direct > 0 and direct != cumul:
                    return f"{node.name}  ({direct:,} / {cumul:,}*)"
                return f"{node.name}  ({cumul:,}*)"
            return node.name
        if mode == "both":
            if cumul > 0:
                if direct > 0 and direct != cumul:
                    return f"{node.name}  ({direct:,} / {cumul:,})"
                return f"{node.name}  ({cumul:,})"
        elif mode == "direct":
            if direct > 0:
                return f"{node.name}  ({direct:,})"
        else:  # "cumulative" (default)
            if cumul > 0:
                return f"{node.name}  ({cumul:,})"
        return node.name

    def _set_review_mark(self, taxid: str, mark: str) -> None:
        if mark:
            self._review_marks[taxid] = mark
        else:
            self._review_marks.pop(taxid, None)
        self.mark_changed.emit(taxid, mark)
        self._relayout()

    def _select_node(self, node: _LayoutNode) -> None:
        # Regular click: clear multi-selection, select single node
        self._clear_multi_selection(emit=False)
        if self._selected_taxid and self._selected_taxid in self._node_items:
            self._node_items[self._selected_taxid]._selected_override = False
            self._node_items[self._selected_taxid].update()
        self._selected_taxid = node.taxid
        item = self._node_items.get(node.taxid)
        if item:
            item._selected_override = True
            item.update()
        emit_data = node.data
        if node.collapsed and node.children:
            emit_data = {**node.data,
                         "collapsed_subtree_taxids": _layout_subtree_taxids(node)}
        self.node_selected.emit(emit_data)

    def _toggle_multi_select(self, node: _LayoutNode) -> None:
        """Ctrl+Click: add or remove a node from the multi-selection set."""
        tid = node.taxid
        if tid in self._multi_selected_taxids:
            self._multi_selected_taxids.discard(tid)
            item = self._node_items.get(tid)
            if item:
                item.set_multi_selected(False)
        else:
            self._multi_selected_taxids.add(tid)
            item = self._node_items.get(tid)
            if item:
                item.set_multi_selected(True)
        # Include primary single-click selection in emitted count
        all_sel = set(self._multi_selected_taxids)
        if self._selected_taxid:
            all_sel.add(self._selected_taxid)
        self.multi_selection_changed.emit(list(all_sel))

    def _clear_multi_selection(self, emit: bool = True) -> None:
        for tid in list(self._multi_selected_taxids):
            item = self._node_items.get(tid)
            if item:
                item.set_multi_selected(False)
        self._multi_selected_taxids.clear()
        if emit:
            self.multi_selection_changed.emit([])

    def set_multi_selection(self, taxids: list) -> None:
        """Programmatically replace multi-selection with the given taxid list."""
        self._clear_multi_selection(emit=False)
        for tid in taxids:
            s = str(tid)
            self._multi_selected_taxids.add(s)
            item = self._node_items.get(s)
            if item:
                item.set_multi_selected(True)
        self.multi_selection_changed.emit(list(self._multi_selected_taxids))

    def _deselect_all(self) -> None:
        """Clear both primary and multi-selection; emit selection_cleared."""
        self._clear_multi_selection(emit=False)
        if self._selected_taxid and self._selected_taxid in self._node_items:
            self._node_items[self._selected_taxid]._selected_override = False
            self._node_items[self._selected_taxid].update()
        self._selected_taxid = None
        self.multi_selection_changed.emit([])
        self.selection_cleared.emit()

    def _focus_selected_subtree(self) -> None:
        """Filter the tree to show only selected nodes + all their descendants."""
        if not self._multi_selected_taxids or self._tree_data is None:
            return
        # Collect all descendants of each selected node
        all_subtree_ids: Set[str] = set()
        def _collect(data: dict, inside: bool) -> bool:
            tid = str(data.get("taxid") or "")
            is_focused = inside or tid in self._multi_selected_taxids
            has_focus_below = is_focused
            for child in data.get("children") or []:
                has_focus_below = _collect(child, is_focused) or has_focus_below
            if has_focus_below:
                all_subtree_ids.add(tid)
            return has_focus_below
        _collect(self._tree_data, False)

        self._focus_taxids = all_subtree_ids
        self._clear_multi_selection(emit=False)
        self._rebuild_scene()
        self.subtree_focus_changed.emit(True)

    def clear_focus(self) -> None:
        """Return to full tree view, clearing any subtree focus."""
        if self._focus_taxids is not None:
            self._focus_taxids = None
            self._rebuild_scene()
            self.subtree_focus_changed.emit(False)

    @property
    def is_focused(self) -> bool:
        """True when a subtree focus filter is active."""
        return self._focus_taxids is not None

    def _emit_extract(self, taxids: List[str]) -> None:
        self.extract_requested.emit(taxids)

    @staticmethod
    def _collect_subtree_taxids(node: _LayoutNode) -> List[str]:
        result: List[str] = [node.taxid]
        for c in node.children:
            result.extend(TaxonGraphicsTree._collect_subtree_taxids(c))
        return result

    def _toggle_and_relayout(self, node: "_LayoutNode", collapsed: bool) -> None:
        node.collapsed = collapsed
        self._relayout()

    def _toggle_force_label(self, node: "_LayoutNode", force: bool) -> None:
        node.force_show_label = force
        self._relayout()

    def _expand_subtree(self, node: "_LayoutNode") -> None:
        self._set_collapsed(node, False)
        self._relayout()

    def _collapse_subtree(self, node: "_LayoutNode") -> None:
        """Collapse all children/descendants of node, leaving node itself expanded."""
        for child in node.children:
            self._set_collapsed(child, True)
        self._relayout()

    def _fit_all(self) -> None:
        r = self._scene.itemsBoundingRect()
        if r.isEmpty():
            return
        self.fitInView(r.adjusted(-20, -20, 20, 20), Qt.KeepAspectRatio)

    def _auto_compact_fit(self) -> None:
        """Adjust h/v spacing so the tree fills the viewport compactly, then fitInView.

        Always resets h_scale/v_scale to 1.0 first so repeated calls (e.g. Expand All)
        compute from the baseline and never compound-squish the tree.
        """
        if self._root is None:
            return
        if self._anim_timeline is not None:
            self._anim_timeline.stop()
            self._anim_timeline = None

        # Step 1 — draw at default scale to get an accurate bounding rect
        self._h_scale = 1.0
        self._v_scale = 1.0
        self._eff_h_unit = _H_UNIT
        self._eff_v_spacing = _V_SPACING
        _assign_x(self._root, 0.0)
        self._apply_y_layout(self._root)
        self._scene.clear()
        self._node_items.clear()
        self._placed_label_rects = []
        self._draw_counter = 0
        self._scene.setItemIndexMethod(QGraphicsScene.NoIndex)
        self._draw_subtree(self._root, None)

        vp = self.viewport().size()
        r = self._scene.itemsBoundingRect()
        if r.isEmpty() or vp.width() <= 0 or vp.height() <= 0:
            self._fit_all()
            return

        # Guard: if the viewport is suspiciously small the widget hasn't been
        # laid out yet (e.g. loaded while hidden in a QStackedWidget). Retry
        # after the event loop has processed the show event.
        if vp.width() < 50 or vp.height() < 50:
            from qtpy.QtCore import QTimer
            QTimer.singleShot(300, self._auto_compact_fit)
            return

        pad = 40
        sx = vp.width()  / (r.width()  + pad)
        sy = vp.height() / (r.height() + pad)

        # Step 2 — scale axes to fill the viewport.
        # h_scale fills the viewport width; v_scale compresses/stretches the depth.
        # v_scale is floored at a minimum that keeps labels readable (≥22 px per node).
        _MIN_V_PX = 22.0
        min_v_scale = _MIN_V_PX / _V_SPACING
        new_h = max(0.20, min(sx, 2.0))
        new_v = max(min_v_scale, min(sy, 1.5))

        if abs(new_h - 1.0) > 0.03 or abs(new_v - 1.0) > 0.03:
            self._h_scale = new_h
            self._v_scale = new_v
            self._eff_h_unit = _H_UNIT * self._h_scale
            self._eff_v_spacing = _V_SPACING * self._v_scale
            _assign_x(self._root, 0.0)
            self._apply_y_layout(self._root)
            self._scene.clear()
            self._node_items.clear()
            self._placed_label_rects = []
            self._draw_counter = 0
            self._scene.setItemIndexMethod(QGraphicsScene.NoIndex)
            self._draw_subtree(self._root, None)
            self._apply_search_highlights()

        r2 = self._scene.itemsBoundingRect()
        if r2.isEmpty():
            return
        self._scene.setSceneRect(r2.adjusted(-10, -10, 10, 10))
        scene_h = r2.height() + 20

        # Minimum scene-transform scale that keeps labels readable.
        # At 9pt base font, scale 0.70 → ~6.3pt effective — clearly legible.
        _MIN_ZOOM = 0.70

        if scene_h <= vp.height():
            # Tree fits in viewport height: use KeepAspectRatio so node circles
            # stay circular (IgnoreAspectRatio stretches x/y independently when the
            # h/v scale caps don't exactly match the viewport aspect ratio).
            self.fitInView(r2.adjusted(-10, -10, 10, 10), Qt.KeepAspectRatio)
            # Enforce minimum readable zoom — on wide/shallow trees fitInView can
            # return a scale so small that labels are invisible.
            if self.transform().m11() < _MIN_ZOOM:
                self.setTransform(QTransform.fromScale(_MIN_ZOOM, _MIN_ZOOM))
                self.verticalScrollBar().setValue(0)
                self.horizontalScrollBar().setValue(0)
        else:
            # Tree is taller than viewport at minimum readable spacing.
            # Reset to 1:1 (h_scale already fills width) and let scrollbars handle height.
            self.resetTransform()
            self.verticalScrollBar().setValue(0)

    # ─── Public helpers ────────────────────────────────────────────────────────

    def highlight_search(self, text: str) -> None:
        """Highlight tree nodes whose name contains `text` (case-insensitive)."""
        self._search_text = text.strip().lower()
        self._apply_search_highlights()

    def _apply_search_highlights(self) -> None:
        text = self._search_text
        for taxid, item in self._node_items.items():
            matched = bool(text) and text in item.layout_node.name.lower()
            item.set_search_match(matched)
            # Restore multi-selection visual state after scene rebuild
            item.set_multi_selected(taxid in self._multi_selected_taxids)

    def select_taxid(self, taxid: str) -> None:
        item = self._node_items.get(str(taxid))
        if item:
            self._select_node(item.layout_node)
            self.centerOn(item)

    def select_taxid_silent(self, taxid: str) -> None:
        """Update visual selection state without emitting node_selected.
        Used for cross-widget sync to prevent feedback loops.
        """
        item = self._node_items.get(str(taxid))
        if item is None:
            return
        node = item.layout_node
        self._clear_multi_selection(emit=False)
        if self._selected_taxid and self._selected_taxid in self._node_items:
            self._node_items[self._selected_taxid]._selected_override = False
            self._node_items[self._selected_taxid].update()
        self._selected_taxid = node.taxid
        item._selected_override = True
        item.update()
        self.centerOn(item)

    def get_selected_taxids(self) -> List[str]:
        """Return all selected taxids: multi-selection set + primary if active, else single."""
        if self._multi_selected_taxids:
            result = set(self._multi_selected_taxids)
            if self._selected_taxid:
                result.add(self._selected_taxid)
            return list(result)
        if self._selected_taxid:
            return [self._selected_taxid]
        return []

    def expand_to_taxid(self, taxid: str) -> None:
        """Expand the path from root to taxid and center the view on the node."""
        if self._root is None:
            return
        target_tid = str(taxid)
        changed = self._expand_path(self._root, target_tid)
        if changed:
            self._relayout()
        item = self._node_items.get(target_tid)
        if item:
            self.centerOn(item)

    def _expand_path(self, node: "_LayoutNode", target: str) -> bool:
        """Return True if target is in this subtree; expand the path to it."""
        if node.taxid == target:
            return True
        for c in node.children:
            if self._expand_path(c, target):
                node.collapsed = False
                return True
        return False

    def expand_all(self) -> None:
        if self._root is None:
            return
        self._set_collapsed(self._root, False)
        self._relayout()

    def collapse_all(self) -> None:
        if self._root is None:
            return
        self._set_collapsed(self._root, True)
        self._relayout()

    def collapse_to_rank(self, rank: str) -> None:
        """Collapse all nodes whose rank is below 'rank' in the taxonomy hierarchy."""
        if self._root is None:
            return
        try:
            cutoff = RANK_ORDER.index(rank)
        except ValueError:
            cutoff = len(RANK_ORDER)

        def _collapse(node: "_LayoutNode") -> None:
            if not node.children:
                return
            node_rank = node.data.get("rank") or ""
            try:
                node_rank_idx = RANK_ORDER.index(node_rank)
            except ValueError:
                node_rank_idx = -1
            # Collapse if this node's rank is at or below the cutoff rank
            node.collapsed = node_rank_idx >= cutoff
            for c in node.children:
                _collapse(c)
        _collapse(self._root)
        self._relayout()

    def collapse_to_clade(self, clade_taxid: Optional[int]) -> None:
        """Collapse everything outside the given clade's subtree.

        Nodes on the path from root → clade root are force-expanded.
        Nodes inside the clade subtree are left unchanged (rank filter applies).
        Pass None to remove the clade filter (expand all).
        """
        if self._root is None:
            return
        if clade_taxid is None:
            self._set_collapsed(self._root, False)
            self._relayout()
            return

        clade_str = str(clade_taxid)
        in_path: set = set()

        def _mark(node: "_LayoutNode") -> bool:
            this = str(node.data.get("taxid") or "")
            matched = this == clade_str
            child_hit = any(_mark(c) for c in node.children)
            if matched or child_hit:
                in_path.add(id(node))
            return matched or child_hit

        _mark(self._root)

        def _apply(node: "_LayoutNode", inside: bool = False) -> None:
            this = str(node.data.get("taxid") or "")
            if inside or this == clade_str:
                # Inside the target clade — don't change collapsed state;
                # rank filter already applied it.
                for c in node.children:
                    _apply(c, inside=True)
            elif id(node) in in_path:
                # Ancestor of the clade root — keep expanded.
                node.collapsed = False
                for c in node.children:
                    _apply(c)
            else:
                # Outside the clade — collapse this subtree.
                if node.children:
                    node.collapsed = True

        _apply(self._root)
        self._relayout()

    @staticmethod
    def _set_collapsed(node: "_LayoutNode", state: bool) -> None:
        if node.children:
            node.collapsed = state
            for c in node.children:
                TaxonGraphicsTree._set_collapsed(c, state)

    def _apply_y_layout(self, root: _LayoutNode) -> None:
        vs = self._eff_v_spacing
        if self._layout_mode == "dendrogram":
            md = _max_depth(root)
            _assign_y_dendrogram(root, md, vs)
            for c in root.children:
                _assign_y_dendrogram(c, md, vs)
        else:
            _assign_y(root, vs)

    def _relayout(self) -> None:
        """Recompute layout and redraw; preserves current zoom/pan.

        When the tree has ≤300 visible nodes, node circles slide from their
        old positions to their new ones over 220 ms (ease-in-out). Branch lines
        snap immediately to the new layout — the same approach used by MEGAN.
        """
        if self._root is None:
            return

        # Stop any running animation BEFORE clearing the scene.
        # The _tick closure holds live _NodeItem references; scene.clear() deletes the
        # underlying C++ objects, so any subsequent _tick call raises RuntimeError.
        if self._anim_timeline is not None:
            self._anim_timeline.stop()
            self._anim_timeline = None

        # Snapshot old node positions before clearing
        old_pos: Dict[str, QPointF] = {
            tid: item.pos() for tid, item in self._node_items.items()
        }

        self._eff_h_unit = _H_UNIT * self._h_scale
        self._eff_v_spacing = _V_SPACING * self._v_scale
        _assign_x(self._root, 0.0)
        self._apply_y_layout(self._root)
        self._scene.clear()
        self._node_items.clear()
        self._placed_label_rects = []
        self._draw_counter = 0
        self._scene.setItemIndexMethod(QGraphicsScene.NoIndex)
        self._draw_subtree(self._root, None)
        self._scene.setSceneRect(self._scene.itemsBoundingRect().adjusted(-20, -20, 20, 20))
        self._apply_search_highlights()

        if old_pos and len(self._node_items) <= 300:
            self._animate_nodes(old_pos)
        if hasattr(self, "_overlay_panel"):
            self._overlay_panel.raise_()
        self.viewport().update()

    def _animate_nodes(self, old_pos: Dict[str, QPointF]) -> None:
        """Slide node circles from old_pos to their current (new) positions."""
        transitions = []
        for tid, item in self._node_items.items():
            if tid in old_pos:
                frm = old_pos[tid]
                to  = item.pos()
                if (to - frm).manhattanLength() > 0.5:
                    transitions.append((item, frm, to))

        if not transitions:
            return

        # Stop any running animation
        if self._anim_timeline is not None:
            self._anim_timeline.stop()
            self._anim_timeline = None

        # Place all animated items at their start positions
        for item, frm, _to in transitions:
            item.setPos(frm)

        tl = QTimeLine(220, self)
        tl.setFrameRange(0, 100)
        tl.setCurveShape(QTimeLine.EaseInOutCurve)

        def _tick(frame: int) -> None:
            t = frame / 100.0
            for item, frm, to in transitions:
                item.setPos(
                    frm.x() + (to.x() - frm.x()) * t,
                    frm.y() + (to.y() - frm.y()) * t,
                )

        def _done() -> None:
            for item, _frm, to in transitions:
                item.setPos(to)
            self._anim_timeline = None

        tl.frameChanged.connect(_tick)
        tl.finished.connect(_done)
        tl.start()
        self._anim_timeline = tl
