"""KronaPanel — interactive sunburst (radial tree) for taxonomy visualization.

Replaces the Phase-1 placeholder.  Click any arc to zoom into that subtree;
use the Back button to navigate up.  Ctrl+scroll zooms the whole view.
Arcs are coloured by support (same scheme as the tree view).
"""
from __future__ import annotations

import math
import time as _time
from typing import Dict, List, Optional

try:
    from qtpy.QtWidgets import (
        QWidget, QVBoxLayout, QHBoxLayout, QPushButton, QLabel,
        QGraphicsView, QGraphicsScene, QGraphicsPathItem, QGraphicsTextItem,
        QGraphicsEllipseItem, QApplication,
    )
    from qtpy.QtGui import (
        QPainter, QColor, QBrush, QPen, QFont, QPainterPath, QTransform,
        QWheelEvent, QMouseEvent, QKeyEvent,
    )
    from qtpy.QtCore import Qt, QPointF, QRectF, Signal, QTimer
except ImportError:
    raise

from .main_window import (
    C_BG, C_BORDER, C_TEXT, C_DIM, C_GREEN, C_YELLOW, C_ORANGE, C_RED,
    _support_color, _render_scene_to_svg,
)

# ─── Layout constants ──────────────────────────────────────────────────────────
_RING_W     = 70      # px per depth ring
_MAX_DEPTH  = 6       # rings from current root
_MIN_ANGLE  = 1.5     # degrees — arcs smaller than this are skipped
_LABEL_MIN  = 10.0    # degrees — minimum arc width to draw a text label
_CENTER_R   = 30      # radius of the centre circle


# ─── Internal node wrapper ─────────────────────────────────────────────────────

class _SNode:
    """Lightweight sunburst node with cached angle assignments."""

    __slots__ = ("data", "depth", "children", "reads", "taxid", "name", "flags",
                 "start_deg", "span_deg", "by_sample", "is_virtual_node")

    def __init__(self, data: dict, depth: int = 0):
        self.data   = data
        self.depth  = depth
        self.reads  = int((data.get("metrics") or {}).get("hard_reads") or 0)
        self.taxid  = str(data.get("taxid") or "")
        self.name   = data.get("name") or data.get("taxid") or "?"
        self.flags  = data.get("flags") or []
        self.is_virtual_node = bool(data.get("is_virtual_node"))
        self.by_sample: Dict[str, int] = {
            sid: int((m or {}).get("hard_reads") or 0)
            for sid, m in ((data.get("metrics") or {}).get("by_sample") or {}).items()
        }
        self.start_deg = 0.0
        self.span_deg  = 0.0
        self.children: List[_SNode] = []


def _build_snodes(
    data: dict,
    depth: int = 0,
    selected_samples: Optional[List[str]] = None,
) -> Optional[_SNode]:
    node = _SNode(data, depth)
    # viewer_sqlite._build_virtual_nodes() emits virtual-node (__unclassified__
    # etc.) metrics with NO by_sample breakdown at all -- summing an empty
    # by_sample dict always gives 0, so node.reads became 0 and the prune
    # below silently deleted the whole virtual branch whenever selected_samples
    # was given (i.e. every real production load -- selected_samples() only
    # returns None for a zero-sample file). Virtual nodes are synthetic
    # cross-cutting bookkeeping categories, not real per-sample taxa, so
    # they're exempt from sample-selection scoping entirely (same convention
    # as tree_graphics.py's _build_layout_tree).
    if selected_samples is not None and not data.get("is_virtual_node"):
        node.reads = sum(
            v for k, v in node.by_sample.items() if k in selected_samples
        )
    for child_data in (data.get("children") or []):
        child = _build_snodes(child_data, depth + 1, selected_samples)
        if child is not None:
            node.children.append(child)
    if node.reads == 0 and not node.children:
        return None
    return node


def _snode_support_color(node: _SNode) -> QColor:
    """_support_color(), but virtual/pseudo-taxon nodes (__unclassified__
    etc.) never get a real confidence colour.

    2026-10 audit finding: _support_color()'s heuristic ("no flags + many
    reads = high support") has no concept of virtual nodes -- a real
    production "No alignments" bucket with, say, 500,000 reads and no flags
    set painted bright GREEN ("high support"), the exact opposite of what it
    represents (zero real classification confidence). Uses the same neutral
    C_BORDER already used for the genuinely-no-data (reads<=0) case, since a
    virtual bucket isn't a confidence-scored taxon at all, not just a weak one.
    """
    if node.is_virtual_node:
        return C_BORDER
    return _support_color(node.flags, node.reads)


def _subtree_reads(node: _SNode) -> int:
    """Total reads in node's subtree (self + all descendants).

    node.reads (from TaxonSummary.hard_reads == cumulative_hard_reads) is
    ALREADY this rolled-up total -- relic_lca.py propagates every read's
    count to every ancestor of its assigned taxid (including self) via
    `for anc in taxonomy.ancestors(...): cum_hard[akey] += 1`. Previously
    this function ADDED each child's own (already-cumulative) subtree total
    on top of the parent's own already-cumulative value, double- (or, at
    depth N, N-fold-) counting every descendant's contribution: a genus
    with 100 cumulative reads, all from one leaf species with 100 reads,
    computed _subtree_reads(genus) == 200, not 100. Since the amount of
    over-counting scaled with subtree depth (not read count), this visibly
    distorted the sunburst's angular proportions -- deeper/more-nested
    taxa got systematically inflated arc sizes relative to shallower ones
    with the same real read count.
    """
    return node.reads


def _assign_angles(node: _SNode, start: float, span: float) -> None:
    node.start_deg = start
    node.span_deg  = span
    if not node.children:
        return
    # The denominator must be the node's OWN full cumulative total
    # (_subtree_reads(node), i.e. node.reads), not just the sum of its
    # children's totals. node.reads already includes any reads assigned
    # directly to this node (an LCA-collapsed/ambiguous call that never
    # resolved to a specific child) in addition to every child's subtree --
    # using only the children's sum as the denominator silently gave the
    # children's arcs the node's ENTIRE angular span regardless of how much
    # of the node's real total they actually represent. With only one child
    # and substantial direct-to-parent reads, that child's arc filled the
    # full 360 degrees of the parent's span, structurally overstating its
    # true species-level resolution. max() guards against the (should-never-
    # happen, per relic_lca.py's rollup invariant) case of children summing
    # to more than the parent, which would otherwise overflow the parent's
    # own allotted span.
    total = max(_subtree_reads(node), sum(_subtree_reads(c) for c in node.children))
    if total == 0:
        return
    angle = start
    for child in node.children:
        child_reads = _subtree_reads(child)
        child_span  = span * child_reads / total
        _assign_angles(child, angle, child_span)
        angle += child_span


# ─── Clickable arc item ────────────────────────────────────────────────────────

class _ArcItem(QGraphicsPathItem):
    def __init__(self, node: _SNode, path: QPainterPath, color: QColor):
        super().__init__(path)
        self.snode = node
        self.setBrush(QBrush(color))
        self.setPen(QPen(C_BG, 1.0))
        self.setAcceptHoverEvents(True)
        self.setCursor(Qt.PointingHandCursor)
        self._base_color = color

    def hoverEnterEvent(self, event) -> None:
        self.setPen(QPen(QColor("#ffffff"), 1.5))
        self.setOpacity(0.9)

    def hoverLeaveEvent(self, event) -> None:
        self.setPen(QPen(C_BG, 1.0))
        self.setOpacity(1.0)


# ─── Sunburst graphics view ────────────────────────────────────────────────────

class KronaGraphicsView(QGraphicsView):
    """Radial sunburst chart — the main Krona visualization widget."""

    node_selected = Signal(dict)   # emits raw node dict on click
    root_changed  = Signal(str)    # emits taxid of new root (for back-button label)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._scene = QGraphicsScene(self)
        self.setScene(self._scene)
        self.setRenderHint(QPainter.Antialiasing)
        self.setBackgroundBrush(QBrush(C_BG))
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setTransformationAnchor(QGraphicsView.AnchorViewCenter)
        self.setFocusPolicy(Qt.StrongFocus)

        self._tree_root: Optional[_SNode] = None
        self._current_root: Optional[_SNode] = None
        self._history: List[_SNode] = []
        self._label_font = QFont("Segoe UI", 7)
        self._label_font_size = 7

        # Fade-in animation
        self._anim_timer = QTimer(self)
        self._anim_timer.setInterval(16)
        self._anim_timer.timeout.connect(self._anim_step)
        self._anim_start = 0.0
        self._anim_duration = 0.32  # seconds

    # ─── Public API ────────────────────────────────────────────────────────────

    def redraw(self) -> None:
        """Redraw the current view (useful after visual glitches or resize)."""
        self._draw()

    def set_font_size(self, size: int) -> None:
        self._label_font_size = max(5, min(16, size))
        self._draw()

    def load_tree(
        self,
        tree: dict,
        samples: List[str],
        selected_samples: Optional[List[str]] = None,
        support_filter: str = "all",
    ) -> None:
        self._history.clear()
        self._tree_root = _build_snodes(tree, 0, selected_samples)
        self._current_root = self._tree_root
        self._support_filter = support_filter
        self._samples = samples
        self._draw()

    def go_back(self) -> None:
        if self._history:
            self._current_root = self._history.pop()
            self._draw()
            self.root_changed.emit(
                self._current_root.name if self._history else "root"
            )
            self._start_fade_in()

    def go_root(self) -> None:
        self._history.clear()
        self._current_root = self._tree_root
        self._draw()
        self.root_changed.emit("root")
        self._start_fade_in()

    # ─── Fade-in animation ─────────────────────────────────────────────────────

    def _start_fade_in(self) -> None:
        """Set all scene items to opacity 0 and start the fade-in timer."""
        self._anim_timer.stop()
        for item in self._scene.items():
            item.setOpacity(0.0)
        self._anim_start = _time.monotonic()
        self._anim_timer.start()

    def _anim_step(self) -> None:
        """Called every 16 ms; advances opacity with smoothstep easing."""
        elapsed = _time.monotonic() - self._anim_start
        if elapsed >= self._anim_duration:
            self._anim_timer.stop()
            try:
                for item in self._scene.items():
                    item.setOpacity(1.0)
            except RuntimeError:
                pass
            return
        t = elapsed / self._anim_duration
        opacity = t * t * (3.0 - 2.0 * t)  # smoothstep
        try:
            for item in self._scene.items():
                item.setOpacity(opacity)
        except RuntimeError:
            self._anim_timer.stop()

    # ─── Drawing ───────────────────────────────────────────────────────────────

    def _draw(self) -> None:
        self._scene.clear()
        if self._current_root is None:
            return

        _assign_angles(self._current_root, 0.0, 360.0)

        max_r = _CENTER_R + _RING_W * _MAX_DEPTH

        # Draw rings depth-first
        self._draw_node(self._current_root, 0)

        # Centre circle (current root)
        cr = _CENTER_R
        color = _snode_support_color(self._current_root)
        centre = QGraphicsEllipseItem(-cr, -cr, cr * 2, cr * 2)
        centre.setBrush(QBrush(color))
        centre.setPen(QPen(C_BG, 1))
        centre.setToolTip(self._tooltip(self._current_root))
        self._scene.addItem(centre)

        # Centre label
        lbl = QGraphicsTextItem(self._current_root.name)
        lbl.setFont(QFont("Segoe UI", 7, QFont.Bold))
        lbl.setDefaultTextColor(C_TEXT)
        lbl.setTextWidth(_CENTER_R * 2 - 4)
        lbl.setPos(-_CENTER_R + 2, -lbl.boundingRect().height() / 2)
        self._scene.addItem(lbl)

        # Fit in view — use actual items bounding rect so labels don't clip
        pad = 20
        items_rect = self._scene.itemsBoundingRect()
        padded = items_rect.adjusted(-pad, -pad, pad, pad)
        self._scene.setSceneRect(padded)
        self.fitInView(padded, Qt.KeepAspectRatio)

    def _draw_node(self, node: _SNode, rel_depth: int) -> None:
        if rel_depth >= _MAX_DEPTH:
            return
        inner_r = _CENTER_R + rel_depth * _RING_W
        outer_r = inner_r + _RING_W

        for child in node.children:
            if child.span_deg < _MIN_ANGLE:
                continue
            color = _snode_support_color(child)
            path = self._annulus_path(inner_r, outer_r, child.start_deg, child.span_deg)
            arc = _ArcItem(child, path, color)
            arc.setToolTip(self._tooltip(child))
            # Click handler: zoom into this node
            if child.children:
                arc.mousePressEvent = lambda ev, n=child: self._on_arc_click(n)
            else:
                arc.mousePressEvent = lambda ev, n=child: self._on_leaf_click(n)
            self._scene.addItem(arc)

            # Label if arc is wide enough
            if child.span_deg >= _LABEL_MIN:
                self._add_label(child, inner_r, outer_r, color)

            self._draw_node(child, rel_depth + 1)

    def _on_arc_click(self, node: _SNode) -> None:
        self.node_selected.emit(node.data)
        self._history.append(self._current_root)
        self._current_root = node
        self._draw()
        self.root_changed.emit(node.name)
        self._start_fade_in()

    def _on_leaf_click(self, node: _SNode) -> None:
        self.node_selected.emit(node.data)

    def _annulus_path(
        self, inner_r: float, outer_r: float, start_deg: float, span_deg: float
    ) -> QPainterPath:
        """Build a QPainterPath annulus segment (ring slice)."""
        path = QPainterPath()
        # Qt measures angles from 3 o'clock, counter-clockwise
        # We use clockwise convention: negate span for arcTo
        qt_start = -start_deg        # flip so 0° is "north" (12 o'clock)
        qt_span  = -span_deg

        # Outer arc
        path.arcMoveTo(-outer_r, -outer_r, outer_r * 2, outer_r * 2, qt_start)
        path.arcTo(-outer_r, -outer_r, outer_r * 2, outer_r * 2, qt_start, qt_span)
        # Inner arc (reversed)
        path.arcTo(-inner_r, -inner_r, inner_r * 2, inner_r * 2,
                   qt_start + qt_span, -qt_span)
        path.closeSubpath()
        return path

    @staticmethod
    def _contrasting_text_color(bg: QColor) -> QColor:
        """Return black or white depending on background luminance."""
        r, g, b = bg.red() / 255.0, bg.green() / 255.0, bg.blue() / 255.0
        # sRGB luminance
        lum = 0.2126 * r + 0.7152 * g + 0.0722 * b
        return QColor("#000000") if lum > 0.45 else QColor("#ffffff")

    def _add_label(self, node: _SNode, inner_r: float, outer_r: float,
                   sector_color: "QColor | None" = None) -> None:
        mid_angle_deg = node.start_deg + node.span_deg / 2.0
        mid_r = (inner_r + outer_r) / 2.0
        mid_angle_rad = math.radians(-mid_angle_deg)   # same flip as _annulus_path
        x = mid_r * math.cos(mid_angle_rad)
        y = mid_r * math.sin(mid_angle_rad)

        name = node.name
        max_chars = max(4, int(node.span_deg * 0.7))
        if len(name) > max_chars:
            name = name[:max_chars - 1] + "…"

        lbl = QGraphicsTextItem(name)
        font = QFont(self._label_font)
        font.setPointSize(self._label_font_size)
        lbl.setFont(font)
        # Always use contrasting color vs sector background
        if sector_color is not None and node.reads > 0:
            text_color = self._contrasting_text_color(sector_color)
        elif node.reads > 0:
            text_color = C_TEXT
        else:
            text_color = C_DIM
        lbl.setDefaultTextColor(text_color)
        br = lbl.boundingRect()
        # Rotate around the text centre so it stays anchored on the arc
        cx, cy = br.width() / 2.0, br.height() / 2.0
        lbl.setTransformOriginPoint(cx, cy)
        lbl.setPos(x - cx, y - cy)
        lbl.setRotation(-mid_angle_deg - 90 if (mid_angle_deg % 360) > 180 else -mid_angle_deg + 90)
        self._scene.addItem(lbl)

    @staticmethod
    def _tooltip(node: _SNode) -> str:
        m = node.data.get("metrics") or {}
        lines = [
            f"<b>{node.name}</b>",
            f"Rank: {node.data.get('rank') or 'no rank'}",
            f"Taxid: {node.taxid}",
            f"Reads: {node.reads:,}",
            f"Posterior: {float(m.get('mean_posterior') or 0):.3f}",
        ]
        if node.flags:
            lines.append("Flags: " + ", ".join(node.flags))
        lines.append("")
        lines.append("Click to zoom in" if node.children else "Click to select")
        return "<br>".join(lines)

    # ─── Mouse / keyboard ──────────────────────────────────────────────────────

    def wheelEvent(self, event: QWheelEvent) -> None:
        factor = 1.15 if event.angleDelta().y() > 0 else 1.0 / 1.15
        self.scale(factor, factor)
        event.accept()

    def keyPressEvent(self, event: QKeyEvent) -> None:
        key = event.key()
        mod = event.modifiers()
        # Alt+Left or Backspace → back
        if (key == Qt.Key_Left and mod & Qt.AltModifier) or key == Qt.Key_Backspace:
            if self._history:
                self.go_back()
            event.accept()
            return
        # Escape or Home → root
        if key in (Qt.Key_Escape, Qt.Key_Home):
            self.go_root()
            event.accept()
            return
        super().keyPressEvent(event)

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        try:
            if self._current_root is not None:
                rect = self._scene.sceneRect()
                if not rect.isEmpty():
                    self.fitInView(rect, Qt.KeepAspectRatio)
        except Exception:
            pass


# ─── Wrapper panel with back navigation ────────────────────────────────────────

class KronaPanel(QWidget):
    """Sunburst chart panel with breadcrumb navigation.

    Replaces the placeholder KronaPanel from main_window.py.
    """

    node_selected = Signal(dict)
    # emits taxid of currently selected node, to be shown in the main tree. NOTE: this same
    # "select this taxid in the main tree" job is done under at least three different signal
    # names across the GUI -- show_in_tree_requested (here, and separately on main_window.py's
    # own top-taxa table widget), navigate_requested (top_taxa_panel.py, main_window.py's
    # breadcrumb/bookmarks widgets), and taxon_selected (assembly_panel.py, simulation_panel.py,
    # simulation_explorer.py) -- all ultimately wired to MainWindow._show_taxid_in_tree. Purely
    # cosmetic/naming inconsistency, does not affect functionality; left as-is here since
    # unifying the names would require touching cross-file signal/slot connections in several
    # other GUI modules this file doesn't own -- flagging for a future dedicated pass rather
    # than acting on it now.
    show_in_tree_requested = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._last_taxid: str = ""

        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)

        # ── Navigation bar ────────────────────────────────────────────────────
        nav = QHBoxLayout()
        self._btn_back = QPushButton("◀ Back")
        self._btn_back.setFixedHeight(26)
        self._btn_back.setEnabled(False)
        self._btn_back.clicked.connect(self._go_back)
        nav.addWidget(self._btn_back)

        self._btn_root = QPushButton("⌂ Root")
        self._btn_root.setFixedHeight(26)
        self._btn_root.setEnabled(False)
        self._btn_root.clicked.connect(self._go_root)
        nav.addWidget(self._btn_root)

        self._btn_show_in_tree = QPushButton("↗ Show in tree")
        self._btn_show_in_tree.setFixedHeight(26)
        self._btn_show_in_tree.setEnabled(False)
        self._btn_show_in_tree.clicked.connect(self._emit_show_in_tree)
        nav.addWidget(self._btn_show_in_tree)

        self._breadcrumb = QLabel("No data loaded")
        self._breadcrumb.setStyleSheet(f"color: {C_DIM.name()};")
        nav.addWidget(self._breadcrumb, stretch=1)

        hint = QLabel("Click arc to zoom · Scroll to scale")
        hint.setStyleSheet(f"color: {C_BORDER.name()}; font-size: 8pt;")
        nav.addWidget(hint)

        # Font size controls
        _font_lbl = QLabel("Font:")
        _font_lbl.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
        nav.addWidget(_font_lbl)
        self._btn_font_m = QPushButton("−")
        self._btn_font_m.setFixedSize(22, 22)
        self._btn_font_m.setToolTip("Decrease label font size")
        self._btn_font_m.clicked.connect(lambda: self._view.set_font_size(self._view._label_font_size - 1))
        nav.addWidget(self._btn_font_m)
        self._btn_font_p = QPushButton("+")
        self._btn_font_p.setFixedSize(22, 22)
        self._btn_font_p.setToolTip("Increase label font size")
        self._btn_font_p.clicked.connect(lambda: self._view.set_font_size(self._view._label_font_size + 1))
        nav.addWidget(self._btn_font_p)

        btn_redraw = QPushButton("↺")
        btn_redraw.setFixedSize(26, 26)
        btn_redraw.setToolTip("Redraw Krona chart")
        btn_redraw.clicked.connect(lambda: self._view.redraw())
        nav.addWidget(btn_redraw)

        self._btn_png = QPushButton("📷 PNG / SVG")
        self._btn_png.setFixedHeight(26)
        self._btn_png.setToolTip("Export Krona chart as PNG or SVG image")
        self._btn_png.clicked.connect(self._export_png)
        nav.addWidget(self._btn_png)

        layout.addLayout(nav)

        # ── Sunburst view ─────────────────────────────────────────────────────
        self._view = KronaGraphicsView()
        self._view.node_selected.connect(self.node_selected)
        self._view.node_selected.connect(self._on_node_selected)
        self._view.root_changed.connect(self._on_root_changed)
        layout.addWidget(self._view, stretch=1)

        # ── Legend ────────────────────────────────────────────────────────────
        leg = QHBoxLayout()
        leg.setSpacing(12)
        for color, label in [
            (C_GREEN,  "High support (≥100 reads)"),
            (C_YELLOW, "Moderate (≥10)"),
            (C_ORANGE, "Low / flagged"),
            (C_RED,    "Flagged / isolated"),
        ]:
            dot = QLabel("■")
            dot.setStyleSheet(f"color: {color.name()}; font-size: 10pt;")
            lbl = QLabel(label)
            lbl.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
            leg.addWidget(dot)
            leg.addWidget(lbl)
        leg.addStretch()
        layout.addLayout(leg)

    # ─── Public API (same as old KronaPanel) ──────────────────────────────────

    def load_tree(
        self,
        tree: dict,
        samples: List[str],
        selected_samples: Optional[List[str]] = None,
        support_filter: str = "all",
    ) -> None:
        self._view.load_tree(tree, samples, selected_samples, support_filter)
        self._breadcrumb.setText("root")
        self._btn_back.setEnabled(False)
        self._btn_root.setEnabled(False)
        self._last_taxid = ""
        self._btn_show_in_tree.setEnabled(False)

    # ─── Slots ────────────────────────────────────────────────────────────────

    def _go_back(self) -> None:
        self._view.go_back()
        has_history = bool(self._view._history)
        self._btn_back.setEnabled(has_history)
        self._btn_root.setEnabled(has_history)
        if self._view._current_root is not None:
            self._last_taxid = self._view._current_root.taxid
            self._btn_show_in_tree.setEnabled(bool(self._last_taxid))

    def _go_root(self) -> None:
        self._view.go_root()
        self._btn_back.setEnabled(False)
        self._btn_root.setEnabled(False)
        self._breadcrumb.setText("root")
        if self._view._current_root is not None:
            self._last_taxid = self._view._current_root.taxid
            self._btn_show_in_tree.setEnabled(bool(self._last_taxid))

    def _on_root_changed(self, name: str) -> None:
        has_history = bool(self._view._history)
        self._btn_back.setEnabled(has_history)
        self._btn_root.setEnabled(has_history)
        self._breadcrumb.setText(name)
        if self._view._current_root is not None:
            self._last_taxid = self._view._current_root.taxid
            self._btn_show_in_tree.setEnabled(bool(self._last_taxid))

    def _on_node_selected(self, node_data: dict) -> None:
        """Track the taxid of the most recently clicked arc."""
        taxid = str(node_data.get("taxid") or "")
        self._last_taxid = taxid
        self._btn_show_in_tree.setEnabled(bool(taxid))

    def _emit_show_in_tree(self) -> None:
        if self._last_taxid:
            self.show_in_tree_requested.emit(self._last_taxid)

    def _export_png(self) -> None:
        from qtpy.QtWidgets import QFileDialog, QMessageBox
        from qtpy.QtGui import QPixmap
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Krona chart as PNG or SVG", "krona_chart.png",
            "PNG image (*.png);;SVG vector (*.svg);;All files (*)"
        )
        if not path:
            return
        scene = self._view.scene()
        rect = scene.itemsBoundingRect().adjusted(-10, -10, 10, 10)
        if rect.isEmpty():
            return
        if path.lower().endswith(".svg"):
            _render_scene_to_svg(scene, rect, path)
        else:
            pm = QPixmap(int(rect.width()), int(rect.height()))
            pm.fill(C_BG)
            painter = QPainter(pm)
            painter.setRenderHint(QPainter.Antialiasing)
            scene.render(painter, source=rect)
            painter.end()
            # QPixmap.save() returns False on failure (bad path, unwritable
            # dir, disk full) rather than raising -- previously discarded,
            # so a failed export silently wrote no file (or an empty/blank
            # one) with no indication to the user that anything went wrong.
            if not pm.save(path):
                QMessageBox.warning(self, "Export failed", f"Could not save PNG to:\n{path}")

    def export_png(self, path: str) -> None:
        """Public API for programmatic PNG export."""
        from qtpy.QtGui import QPixmap, QPainter
        scene = self._view.scene()
        rect = scene.itemsBoundingRect().adjusted(-10, -10, 10, 10)
        if rect.isEmpty():
            return
        pm = QPixmap(int(rect.width()), int(rect.height()))
        pm.fill(C_BG)
        painter = QPainter(pm)
        painter.setRenderHint(QPainter.Antialiasing)
        scene.render(painter, source=rect)
        painter.end()
        # See _export_png()'s comment -- save() returns False rather than
        # raising, so a programmatic caller needs an explicit signal that
        # the export actually failed, not a silent no-op.
        if not pm.save(path):
            raise OSError(f"Failed to save Krona PNG export to: {path}")
