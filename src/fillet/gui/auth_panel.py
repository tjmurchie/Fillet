"""AuthenticationPanel — per-taxon authentication scatter for Fillet inspector.

Shows damage vs reads scatter (one point per sample) for the selected taxon,
styled after metaDMG output.  No DB access required — all data comes from the
node dict returned by the tree/payload.
"""
from __future__ import annotations

import json
import math
from typing import Dict, List, Optional

try:
    from qtpy.QtWidgets import (
        QWidget, QVBoxLayout, QHBoxLayout, QLabel, QFrame, QSizePolicy,
        QScrollArea, QGridLayout, QPushButton, QComboBox, QSpinBox, QToolButton, QMenu, QFileDialog,
        QSplitter, QSplitterHandle,
    )
    from qtpy.QtGui import QColor, QFont
    from qtpy.QtCore import Qt, Signal, QTimer, QSettings
except ImportError:
    raise

from .main_window import C_DIM
from . import main_window as _mw
from .. import auth_plots as _ap
from ..posterior_zones import zones_text
from ..authenticity_spokes import (
    TIER_SHORT as _TIER_SHORT, TIER_GLYPHS as _TIER_GLYPHS,
    tier_tooltip_text as _tier_tooltip_text, tier_fraction_text as _tier_fraction_text,
    tier_legend_text as _tier_legend_text,
    node_tier_short as _node_tier_short,
)

from .. import tier_symbols as _ts

_TIER_COLORS: Dict[int, str] = {   # the tier symbol palette (tree fill == symbol colour)
    1: _ts.fill_colour(1), 2: _ts.fill_colour(2), 3: _ts.fill_colour(3),
    4: _ts.fill_colour(4), 5: _ts.fill_colour(5), 0: _ts.FLAG_RED, 6: _ts.FLAG_RED,   # 0 = flagged in c5/legacy files, 6 = flagged in c6
}
# Evidence tier (a yes/no tally of evidence lines, NOT an authenticity verdict): same glyphs and words as the
# legend, the tree hover and the spider chart's T badge.
_TIER_LABELS: Dict[int, str] = {t: f"{_TIER_GLYPHS[t]} T{t}: {_TIER_SHORT[t]}" for t in (1, 2, 3, 4, 5, 6, 0)}


def _node_tier_label(m, t: int, ctx) -> str:
    """W41b: this node's own tier label: its own scheme's wording (c5/legacy files never get c6 text), the c6 reason
    ('capped at T2: undamaged library', 'unmet: Coverage 0.31 < 0.4') and 'blank control (not graded)' for blank rows."""
    try:
        short = _node_tier_short(dict(m, authenticity_tier=t), ctx)
    except Exception:
        short = _TIER_SHORT.get(t, "")
    return f"{_TIER_GLYPHS.get(t, '')} T{t}: {short}"


def _posterior_color(p: float) -> str:
    """W55: the single posterior colour scheme (fillet.posterior_zones) -- dots, zone lines and legend agree."""
    from ..posterior_zones import posterior_hex
    return posterior_hex(p)


def _draw_posterior_zones(ax, fs: float, with_legend_labels: bool = True) -> None:
    """Dashed zone lines at every band boundary (0.90 / 0.70 / 0.50) in the band's own colour, each labelled with
    the band word and threshold, drawn from the same table that colours the dots."""
    from ..posterior_zones import POSTERIOR_BANDS, band_label
    for i, (lo, _word, col) in enumerate(POSTERIOR_BANDS[:-1]):
        ax.axhline(lo, color=col, linewidth=0.8, linestyle="--", alpha=0.75)
        if with_legend_labels:
            ax.text(0.02, lo + 0.012, band_label(i), transform=ax.get_yaxis_transform(),
                    fontsize=max(4, int(5.5 * fs)), color=col, va="bottom", fontweight="bold")
    if with_legend_labels:
        lo, _word, col = POSTERIOR_BANDS[-1]
        ax.text(0.02, POSTERIOR_BANDS[-2][0] - 0.012, band_label(len(POSTERIOR_BANDS) - 1),
                transform=ax.get_yaxis_transform(), fontsize=max(4, int(5.5 * fs)), color=col,
                va="top", fontweight="bold")


def _zone_color_right(breadth: float, damage: float, thr_low: float, thr_high: float) -> str:
    """Color for the right (authentication) scatter dot based on which named zone it falls in."""
    if breadth >= 0.20 and damage >= thr_high:
        return "#50b840"   # green: damaged and well covered
    if damage >= thr_high and breadth < 0.20:
        return "#e0c040"   # yellow: Damaged, poor coverage
    if breadth >= 0.20 and damage < thr_low:
        return "#e08028"   # orange: little damage, well covered
    if breadth < 0.05 and damage < thr_low:
        return "#f05050"   # red: Insufficient evidence
    return "#c8a010"       # amber: borderline


class _InstantTipLabel(QLabel):
    """QLabel that shows its tooltip immediately on mouse-enter (no Qt delay)."""
    def enterEvent(self, event):
        if self.toolTip():
            from qtpy.QtWidgets import QToolTip
            from qtpy.QtGui import QCursor
            QToolTip.showText(QCursor.pos(), self.toolTip(), self)
        super().enterEvent(event)

    def leaveEvent(self, event):
        from qtpy.QtWidgets import QToolTip
        QToolTip.hideText()
        super().leaveEvent(event)


class _ElideLabel(_InstantTipLabel):
    """W55: a label that paints an ellipsis instead of being cut off (text() stays the full string, and the
    tooltip carries it), so a label column the user narrows never shows half a word."""

    def paintEvent(self, event):
        from qtpy.QtGui import QPainter
        p = QPainter(self)
        p.setPen(self.palette().windowText().color())
        p.setFont(self.font())
        p.drawText(self.rect(), int(Qt.AlignLeft | Qt.AlignVCenter),
                   self.fontMetrics().elidedText(self.text(), Qt.ElideRight, max(1, self.width())))
        p.end()

    def minimumSizeHint(self):
        from qtpy.QtCore import QSize
        return QSize(24, super().minimumSizeHint().height())


class _ElideColorLabel(QLabel):
    """Header tier text (W67): paints an ellipsis instead of being cut off when the header is crowded; text() is the full
    string and the tooltip carries the explanation.  The colour comes from the label's own stylesheet."""

    def paintEvent(self, event):
        import re
        from qtpy.QtGui import QPainter
        m = re.search(r"color:\s*(#[0-9a-fA-F]{6})", self.styleSheet())
        p = QPainter(self)
        p.setPen(QColor(m.group(1)) if m else self.palette().windowText().color())
        f = QFont(self.font())
        f.setBold(True)
        p.setFont(f)
        p.drawText(self.rect().adjusted(8, 0, -8, 0), int(Qt.AlignLeft | Qt.AlignVCenter),
                   p.fontMetrics().elidedText(self.text(), Qt.ElideRight, max(1, self.width() - 16)))
        p.end()

    def minimumSizeHint(self):
        from qtpy.QtCore import QSize
        return QSize(0, super().minimumSizeHint().height())


_LABEL_COL_DEFAULT = 150


def _kv(label: str, value: str, tip: str = "", label_w: int = _LABEL_COL_DEFAULT) -> QWidget:
    row = QWidget()
    lay = QHBoxLayout(row)
    lay.setContentsMargins(0, 0, 0, 0)
    lay.setSpacing(6)
    lbl = _ElideLabel(label + ":")
    lbl.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
    lbl.setFixedWidth(label_w)                    # the panel's column header re-sets this when the user drags it
    lbl.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Preferred)
    lbl.setToolTip((label + "\n\n" + tip) if tip else label)    # the full label (it may be elided) + the explanation
    val = _InstantTipLabel(value)
    val.setStyleSheet("color: palette(window-text); font-size: 8pt;")
    val.setTextInteractionFlags(Qt.TextSelectableByMouse)
    val.setWordWrap(True)                         # long values (the evidence-tier sentence) wrap, never get cut off
    val.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
    val.setMinimumWidth(40)
    val.setToolTip((value + "\n\n" + tip) if tip else value)
    lay.addWidget(lbl, 0, Qt.AlignTop)
    lay.addWidget(val, 1)
    return row


class _GripHandle(QSplitterHandle):
    """Draggable divider with a themed bar and grip dots (W67): always visible, 7 px, follows the app theme."""

    def paintEvent(self, ev) -> None:
        from qtpy.QtGui import QPainter
        p = QPainter(self)
        r = self.rect()
        bar = QColor(_mw.C_BORDER)
        bar.setAlpha(110)
        p.fillRect(r, bar)
        p.setPen(Qt.NoPen)
        p.setBrush(QColor(_mw.C_DIM))
        horiz = self.orientation() == Qt.Horizontal          # a Horizontal splitter has VERTICAL handles
        cx, cy = r.center().x(), r.center().y()
        for k in range(-2, 3):
            if horiz:
                p.drawEllipse(cx - 1, cy + k * 5 - 1, 3, 3)
            else:
                p.drawEllipse(cx + k * 5 - 1, cy - 1, 3, 3)
        p.end()


class _GripSplitter(QSplitter):
    def __init__(self, orientation, parent=None):
        super().__init__(orientation, parent)
        self.setHandleWidth(7)

    def createHandle(self):
        return _GripHandle(self.orientation(), self)


def _fit_combo(combo: QComboBox, chars: int) -> None:
    """A compact combo: shows ``chars`` characters (the rest is elided) while the drop-down list stays full width."""
    combo.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
    combo.setMinimumContentsLength(chars)
    fm = combo.fontMetrics()
    widest = max((fm.horizontalAdvance(combo.itemText(i)) for i in range(combo.count())), default=0)
    combo.view().setMinimumWidth(widest + 36)


_PLOT_STEP = 1.25
_PLOT_MIN, _PLOT_MAX = 190, 2400
_PLOT_FLOOR_H = 190


class AuthenticationPanel(QWidget):
    """Per-taxon authentication scatter panel — 4th inspector tab.

    W62: the two main plots are resizable (H+/H-/W+/W-/Fit, remembered), drawn on a constrained-layout figure that
    follows the app theme, can show MANY taxa (top N / clade / kingdom / selected nodes), and a scrolling strip of
    profile plot cards (fillet.auth_plots) sits underneath.  Clicking a point emits ``taxonSelected(taxid)``."""

    taxonSelected = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._qs = QSettings("TackleBox", "Fillet")
        try:
            self._cfg = _ap.ViewConfig.from_dict(json.loads(str(self._qs.value("auth/view_cfg", "{}") or "{}")))
        except Exception:
            self._cfg = _ap.ViewConfig()
        if self._cfg.mode not in _ap.MODE_KEYS:
            self._cfg.mode = "selected"
        self._plot_w = self._int_setting("auth/plot_w", 0)     # 0 = fit the available width
        self._plot_h = self._int_setting("auth/plot_h", 0)     # 0 = fit the available height
        self._tree_provider = None
        self._pcache = None                                    # (tree, ctx, points)
        self._gallery = None                                   # 'More plots...' window (created on demand)
        self._gallery_strip = None
        self._strip_key = None
        self._overlay_colors: Dict[str, str] = {}
        self._overlay_points: list = []
        self._slots: list = []                                 # the two plot cards (left, right)
        self._selected_nodes: List[str] = []
        self._node: Optional[dict] = None
        self._font_scale: float = 1.0
        # Terminus C→T / G→A rates used for the right scatter's Y-axis.
        # Source is tracked so the correct thresholds / labels can be shown.
        # _terminus_ct_is_pos1=True → DmgWorker pos-1 value (more precise)
        # _terminus_ct_is_pos1=False → pre-computed 5-pos-average from metrics
        self._terminus_ct: Optional[float] = None
        self._terminus_ga: Optional[float] = None
        self._terminus_ct_is_pos1: bool = False
        # Per-sample live pos-1 C→T rates from DmgWorker ({sample_id: rate}),
        # keyed by sample so the right scatter can plot each sample's own value
        # instead of broadcasting one taxon-wide scalar to every point.
        self._terminus_ct_by_sample: Dict[str, float] = {}
        self._spoke_ctx = None   # authenticity_spokes.SpokeContext of the open file (evidence-tier scheme/thresholds)
        self._build_ui()
        self._sync_x_visibility()

    def _build_ui(self) -> None:
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(3)

        # ── Header (W67).  One row when it fits: [species + tier text] ... [Colour][Left plot][Right plot][X axis]
        # [Show] [More plots...] [H+ H- W+ W- Fit] [A+ A-] [Dots - +] [Export].  Narrower: labels drop out, the size
        # buttons fold into one menu, and finally the controls wrap to a second row (see _relayout_header).
        self._hdr = QGridLayout()
        self._hdr.setContentsMargins(0, 0, 0, 0)
        self._hdr.setHorizontalSpacing(6)
        self._hdr.setVerticalSpacing(2)
        title_box = QWidget()
        tl = QHBoxLayout(title_box)
        tl.setContentsMargins(0, 0, 0, 0)
        tl.setSpacing(4)
        self._title_lbl = QLabel("Authentication summary")
        self._title_lbl.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic; font-size: 9pt;")
        self._title_lbl.setSizePolicy(QSizePolicy.Minimum, QSizePolicy.Preferred)
        tl.addWidget(self._title_lbl)
        self._tier_badge = _ElideColorLabel("")
        self._tier_badge.setStyleSheet("font-weight: bold; font-size: 9pt; padding: 1px 8px;")
        self._tier_badge.setToolTip(_tier_legend_text(None, None))   # shipped default scheme until a node is loaded
        self._tier_badge.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)   # long tier text is clipped, never pushes
        self._tier_badge.setMinimumWidth(0)
        self._tier_badge.hide()
        tl.addWidget(self._tier_badge, 1)
        self._title_box = title_box
        title_box.setMinimumWidth(120)
        self._hdr.addWidget(title_box, 0, 0)
        self._hdr.setColumnStretch(0, 1)

        ctl = QWidget()
        hdr = QHBoxLayout(ctl)
        hdr.setContentsMargins(0, 0, 0, 0)
        hdr.setSpacing(4)
        self._ctl = ctl
        _cf = ctl.font()
        _cf.setPointSizeF(min(_cf.pointSizeF() if _cf.pointSizeF() > 0 else 9.0, 9.0))
        ctl.setFont(_cf)                      # compact header controls (the long drop-down texts are elided)
        self._ctl_labels: List[QLabel] = []

        _SHORT = {"Left plot:": "Left:", "Right plot:": "Right:", "X axis:": "X:"}

        def _lbl(text: str) -> QLabel:
            lb = QLabel(text)
            lb.setProperty("full_text", text)
            lb.setProperty("short_text", _SHORT.get(text, text))
            self._ctl_labels.append(lb)
            hdr.addWidget(lb)
            return lb

        # Colour (moved up from the view row)
        _lbl("Colour:")
        self._color_combo = QComboBox()
        for k, label in _ap.COLOR_BY:
            self._color_combo.addItem(label, k)
        self._color_combo.setCurrentIndex(max(0, [k for k, _l in _ap.COLOR_BY].index(self._cfg.color_by)
                                              if self._cfg.color_by in dict(_ap.COLOR_BY) else 0))
        self._color_combo.setToolTip("Colour of the dots. Zone: the plot's own bands. Evidence tier. Kingdom.")
        self._color_combo.currentIndexChanged.connect(self._on_view_changed)
        hdr.addWidget(self._color_combo)

        # Left / right plot choosers: exactly two plots are shown, each picked from the same grouped list
        _lbl("Left plot:")
        self._left_combo = QComboBox()
        self._fill_plot_combo(self._left_combo, self._cfg.left_plot, 0)
        self._left_combo.setToolTip("Which plot the left slot shows (Classification, Damage, Spokes, Profiles). "
                                    "Mix and match: any plot can go in either slot.")
        self._left_combo.currentIndexChanged.connect(lambda _i: self._on_plot_chosen(0))
        hdr.addWidget(self._left_combo)
        _lbl("Right plot:")
        self._right_combo = QComboBox()
        self._fill_plot_combo(self._right_combo, self._cfg.right_plot, 1)
        self._right_combo.setToolTip("Which plot the right slot shows. The same list as the left slot.")
        self._right_combo.currentIndexChanged.connect(lambda _i: self._on_plot_chosen(1))
        hdr.addWidget(self._right_combo)

        # x axis of the damage-vs-coverage plots (only shown while such a plot is on screen)
        self._x_lbl = _lbl("X axis:")
        self._x_combo = QComboBox()
        for k, x in _ap.XMETRICS.items():
            self._x_combo.addItem(x.label, k)
            self._x_combo.setItemData(self._x_combo.count() - 1, x.tip, Qt.ToolTipRole)
        self._x_combo.setCurrentIndex(max(0, _ap.X_METRIC_KEYS.index(self._cfg.x_metric)
                                          if self._cfg.x_metric in _ap.XMETRICS else 0))
        self._x_combo.setToolTip(
            "Measure on the x axis of the damage plots. Breadth is the fraction of BASES covered (small for a big "
            "genome at modest read counts); the Coverage spoke is the evidence-based spread value the spider chart "
            "shows. Hover an entry for what it measures.")
        self._x_combo.currentIndexChanged.connect(self._on_x_metric_changed)
        hdr.addWidget(self._x_combo)

        self._show_lbl = _lbl("Show:")
        self._mode_combo = QComboBox()
        for key, label in _ap.MODES:
            self._mode_combo.addItem(label, key)
        self._mode_combo.setCurrentIndex(max(0, _ap.MODE_KEYS.index(self._cfg.mode)))
        self._mode_combo.setToolTip(
            "What the plots show.\nSelected node: the node you clicked in the tree (one point per sample).\n"
            "Top N by reads / Top N in a clade / Entire kingdom: many taxa at once (one point per taxon).\n"
            "Selected nodes: the nodes you Ctrl+clicked.")
        self._mode_combo.currentIndexChanged.connect(self._on_mode_changed)
        hdr.addWidget(self._mode_combo)
        for cb, chars in ((self._color_combo, 6), (self._left_combo, 14), (self._right_combo, 14),
                          (self._x_combo, 12), (self._mode_combo, 11)):
            _fit_combo(cb, chars)

        self._btn_more = QPushButton("More plots...")
        self._btn_more.setFixedHeight(22)
        self._btn_more.setToolTip("Open a scrolling gallery of every plot (for browsing and exporting)")
        self._btn_more.clicked.connect(self._open_gallery)
        hdr.addWidget(self._btn_more)

        self._size_btns: List[QPushButton] = []

        def _tb(text: str, tip: str, slot, w: int = 28) -> QPushButton:
            b = QPushButton(text)
            b.setFixedSize(w, 22)
            b.setToolTip(tip)
            b.clicked.connect(slot)
            hdr.addWidget(b)
            return b

        for text, tip, slot, w in (
                ("H+", "Make the plots taller (they scroll when taller than the panel)", self._plot_taller, 28),
                ("H-", "Make the plots shorter", self._plot_shorter, 28),
                ("W+", "Make the plots wider (they scroll sideways when wider than the panel)", self._plot_wider, 28),
                ("W-", "Make the plots narrower", self._plot_narrower, 28),
                ("Fit", "Fit the plots to the available space again", self._plot_fit, 30)):
            self._size_btns.append(_tb(text, tip, slot, w))
        # compact form of the five size buttons (shown instead of them on narrow panels)
        self._btn_size_menu = QToolButton()
        self._btn_size_menu.setText("Size")
        self._btn_size_menu.setToolTip("Plot size: taller / shorter / wider / narrower / fit")
        self._btn_size_menu.setPopupMode(QToolButton.InstantPopup)
        _sm = QMenu(self._btn_size_menu)
        for text, slot in (("Taller (H+)", self._plot_taller), ("Shorter (H-)", self._plot_shorter),
                           ("Wider (W+)", self._plot_wider), ("Narrower (W-)", self._plot_narrower),
                           ("Fit to the panel", self._plot_fit)):
            _sm.addAction(text).triggered.connect(slot)
        self._btn_size_menu.setMenu(_sm)
        hdr.addWidget(self._btn_size_menu)
        self._btn_font_up = _tb("A+", "Increase font size", self._font_bigger)
        self._btn_font_dn = _tb("A-", "Decrease font size", self._font_smaller)

        # global dot size (every plot, remembered)
        self._dots_lbl = _lbl("Dots:")
        self._btn_dot_minus = QPushButton("-")
        self._btn_dot_minus.setFixedSize(22, 22)
        self._btn_dot_minus.clicked.connect(lambda: self._dots_step(-1))
        hdr.addWidget(self._btn_dot_minus)
        self._btn_dot_plus = QPushButton("+")
        self._btn_dot_plus.setFixedSize(22, 22)
        self._btn_dot_plus.clicked.connect(lambda: self._dots_step(+1))
        hdr.addWidget(self._btn_dot_plus)
        self._btn_dot_mode = QPushButton("Fixed")
        self._btn_dot_mode.setCheckable(True)
        self._btn_dot_mode.setChecked(self._cfg.dot_mode == "fixed")
        self._btn_dot_mode.setFixedHeight(22)
        self._btn_dot_mode.toggled.connect(self._on_dot_mode_toggled)
        hdr.addWidget(self._btn_dot_mode)
        self._sync_dot_tips()

        self._btn_export = QToolButton()
        self._btn_export.setText("Export")
        self._btn_export.setToolTip("Export both plots (PNG / PDF / SVG), the overview PDF or all gallery plots. "
                                    "Each plot also has its own export button.")
        self._btn_export.setPopupMode(QToolButton.InstantPopup)
        _em = QMenu(self._btn_export)
        for fmt in ("png", "pdf", "svg"):
            _em.addAction(f"Export both plots ({fmt.upper()})...").triggered.connect(
                lambda _c=False, f=fmt: self.export_both(None, f))
        _em.addSeparator()
        _em.addAction("Export authenticity overview PDF (all taxa, by kingdom)...").triggered.connect(self.export_overview_pdf)
        _em.addAction("Export all gallery plots to a folder (PDF)...").triggered.connect(self.export_strip_folder)
        self._btn_export.setMenu(_em)
        hdr.addWidget(self._btn_export)

        self._hdr_single = True
        self._hdr.addWidget(ctl, 0, 1)
        layout.addLayout(self._hdr)
        layout.addWidget(self._build_view_row())

        # ── Body: ONE row of three columns: text metrics | left plot | right plot (draggable dividers)
        splitter = _GripSplitter(Qt.Horizontal)
        splitter.setChildrenCollapsible(False)

        # Left: key metrics
        # W55: the pane is no longer fixed at 260 px -- drag the splitter handle to widen it -- and the Metric |
        # Value column boundary is draggable too (header strip below), so no value is ever cut off.
        left_box = QWidget()
        left_v = QVBoxLayout(left_box)
        left_v.setContentsMargins(0, 0, 0, 0)
        left_v.setSpacing(0)
        self._cols_split = QSplitter(Qt.Horizontal)
        self._cols_split.setChildrenCollapsible(False)
        self._cols_split.setHandleWidth(6)
        self._cols_split.setFixedHeight(20)
        self._col_hdr_metric = QLabel("Metric")
        self._col_hdr_value = QLabel("Value")
        for _h in (self._col_hdr_metric, self._col_hdr_value):
            _h.setStyleSheet(f"color: {C_DIM.name()}; font-size: 7pt; font-weight: bold; padding-left: 2px; "
                             "border-bottom: 1px solid #2c3a4a;")
        self._col_hdr_metric.setToolTip("Drag the divider to resize the label column")
        self._cols_split.addWidget(self._col_hdr_metric)
        self._cols_split.addWidget(self._col_hdr_value)
        self._label_col_w = _LABEL_COL_DEFAULT
        self._label_widgets: List[QWidget] = []
        self._cols_split.setStretchFactor(0, 0)
        self._cols_split.setStretchFactor(1, 1)
        self._cols_split.setSizes([self._label_col_w, 200])
        self._cols_split.splitterMoved.connect(self._on_cols_moved)
        left_v.addWidget(self._cols_split)
        left = QScrollArea()
        left.setWidgetResizable(True)
        left.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        left.setStyleSheet("QScrollArea { border: none; background: transparent; }")
        left.setMinimumWidth(0)
        self._metrics_widget = QWidget()
        self._metrics_layout = QVBoxLayout(self._metrics_widget)
        self._metrics_layout.setContentsMargins(2, 2, 2, 2)
        self._metrics_layout.setSpacing(2)
        self._metrics_layout.addStretch()
        left.setWidget(self._metrics_widget)
        left_v.addWidget(left, 1)
        self._left_scroll = left
        left = left_box
        left.setMinimumWidth(200)

        # Right: the two plot slots (a splitter of two cards; created on first use, matplotlib is imported lazily)
        self._canvas_container = QWidget()
        self._canvas_layout = QVBoxLayout(self._canvas_container)
        self._canvas_layout.setContentsMargins(0, 0, 0, 0)
        self._canvas_layout.setSpacing(0)
        placeholder = QLabel(
            "Select a taxon in the tree to view its authentication plots.\n"
            "Click the Load button to populate inspector panels."
        )
        placeholder.setAlignment(Qt.AlignCenter)
        placeholder.setStyleSheet(f"color: {C_DIM.name()}; font-size: 9pt;")
        placeholder.setWordWrap(True)
        self._placeholder = placeholder
        self._canvas_layout.addWidget(placeholder)
        self._slots_split = _GripSplitter(Qt.Horizontal)
        self._slots_split.setChildrenCollapsible(False)
        self._slots_split.hide()
        self._canvas_layout.addWidget(self._slots_split, 1)
        self._slots: list = []

        # W62: the plots live in a scroll area so H+/W+ can make them larger than the panel
        self._plot_scroll = QScrollArea()
        self._plot_scroll.setWidgetResizable(True)
        self._plot_scroll.setFrameShape(QFrame.NoFrame)
        self._plot_scroll.setStyleSheet("QScrollArea { border: none; background: transparent; }")
        self._plot_scroll.setWidget(self._canvas_container)
        splitter.addWidget(left)
        splitter.addWidget(self._plot_scroll)
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([340, 960])
        self._main_split = splitter
        self._hsplit_pending = True
        splitter.splitterMoved.connect(lambda *_a: self._save_split())
        self._slots_split.splitterMoved.connect(lambda *_a: self._save_split())
        layout.addWidget(splitter, 1)
        self._relayout_header()

    # ── W67: header helpers ──────────────────────────────────────────────────
    def _fill_plot_combo(self, combo: QComboBox, current: str, slot: int) -> None:
        """Grouped list of every plot: Classification / Damage / Spokes / Profiles (group rows are not selectable)."""
        combo.blockSignals(True)
        combo.clear()
        keys = []
        for grp in _ap.CARD_GROUPS:
            specs = [c for c in _ap.CARDS if c.group == grp]
            if not specs:
                continue
            combo.addItem(f"— {grp} —")
            it = combo.model().item(combo.count() - 1)
            it.setEnabled(False)
            for c in specs:
                combo.addItem(c.title, c.key)
                combo.setItemData(combo.count() - 1, f"{grp}: {c.title}", Qt.ToolTipRole)
                keys.append(c.key)
        if current not in keys:
            current = _ap.MAIN_DEFAULTS[slot]
        combo.setCurrentIndex(combo.findData(current))
        combo.blockSignals(False)

    def _set_header_mode(self, labels: int, size_buttons: bool) -> None:
        """labels: 2 = full ('Left plot:'), 1 = short ('Left:'), 0 = none (tooltips only)."""
        for lb in self._ctl_labels:
            if labels:
                lb.setText(lb.property("full_text" if labels == 2 else "short_text"))
            lb.setVisible(bool(labels) and (lb is not self._x_lbl or self._x_combo.isVisibleTo(self)))
        chars = (6, 14, 14, 12, 11) if labels == 2 else (5, 9, 9, 8, 9)
        for cb, n in zip((self._color_combo, self._left_combo, self._right_combo, self._x_combo, self._mode_combo),
                         chars):
            cb.setMinimumContentsLength(n)
            cb.updateGeometry()
        for b in self._size_btns:
            b.setVisible(size_buttons)
        self._btn_size_menu.setVisible(not size_buttons)
        self._btn_more.setText("More plots..." if labels == 2 else "More...")
        self._header_labels_on = labels
        self._header_size_buttons = size_buttons

    def _place_ctl(self, single: bool) -> None:
        if single == self._hdr_single:
            return
        self._hdr_single = single
        self._hdr.removeWidget(self._ctl)
        if single:
            self._hdr.addWidget(self._ctl, 0, 1)
        else:
            self._hdr.addWidget(self._ctl, 1, 0, 1, 2)

    def _relayout_header(self) -> None:
        """Compact / wrap the header for the panel width: first drop the 'Colour:' style labels, then fold the five
        size buttons into one menu, and when even that does not fit put the controls on a second row."""
        if getattr(self, "_relaying", False):
            return
        self._relaying = True
        try:
            avail = max(240, self.width() - 12)
            title_w = min(520, max(140, self._title_lbl.sizeHint().width() + 20 + (150 if self._tier_badge.text() else 0)))
            cands = ((2, True), (1, True), (1, False), (0, False))
            for lab, sb in cands:
                self._set_header_mode(lab, sb)
                self._ctl.layout().activate()
                if title_w + 8 + self._ctl.sizeHint().width() <= avail:
                    self._place_ctl(True)
                    return
            for lab, sb in cands:
                self._set_header_mode(lab, sb)
                self._ctl.layout().activate()
                if self._ctl.sizeHint().width() <= avail:
                    break
            self._place_ctl(False)
        finally:
            self._relaying = False

    def resizeEvent(self, ev) -> None:
        super().resizeEvent(ev)
        self._relayout_header()

    def minimumSizeHint(self):
        """The panel may be narrower than the full header: the header compacts and wraps instead of widening it."""
        from qtpy.QtCore import QSize
        return QSize(420, 260)

    def header_layout_state(self) -> dict:
        """Single row or wrapped, labels shown, size buttons or the Size menu (for tests / diagnostics)."""
        return {"single_row": self._hdr_single, "labels": self._header_labels_on,
                "size_buttons": self._header_size_buttons}

    def _sync_x_visibility(self) -> None:
        on = any(("x_metric" in c.spec.uses) for c in self._slots) if self._slots else any(
            "x_metric" in _ap.CARD_BY_KEY[k].uses for k in (self._cfg.left_plot, self._cfg.right_plot)
            if k in _ap.CARD_BY_KEY)
        self._x_combo.setVisible(on)
        self._relayout_header()

    def _on_plot_chosen(self, slot: int) -> None:
        combo = self._left_combo if slot == 0 else self._right_combo
        key = combo.currentData()
        if not key:
            return
        if slot == 0:
            self._cfg.left_plot = str(key)
        else:
            self._cfg.right_plot = str(key)
        self._save_cfg()
        if self._slots:
            self._redraw_scatter()
        self._sync_x_visibility()

    def set_main_plots(self, left: str, right: str) -> None:
        """Programmatic choice of the two plots (CARD_BY_KEY keys)."""
        for combo, key in ((self._left_combo, left), (self._right_combo, right)):
            i = combo.findData(key)
            if i >= 0:
                combo.setCurrentIndex(i)

    def main_plot_keys(self) -> tuple:
        return (self._cfg.left_plot, self._cfg.right_plot)

    def _on_x_metric_changed(self, _i: int = 0) -> None:
        self._cfg.x_metric = self._x_combo.currentData() or _ap.X_DEFAULT
        self._save_cfg()
        for c in self._slots:
            c.cfg.x_metric = self._cfg.x_metric
            c._sync_menu()
        self._redraw_scatter()
        self._refresh_strip(force=True)

    # ── W67: global dot size ─────────────────────────────────────────────────
    def _sync_dot_tips(self) -> None:
        n = int(self._cfg.dot_size)
        self._dots_lbl.setText("Dots:")
        for b, tip in ((self._btn_dot_minus, f"Smaller dots in every plot (now {n} pt; range 2-40)"),
                       (self._btn_dot_plus, f"Larger dots in every plot (now {n} pt; range 2-40)"),
                       (self._btn_dot_mode, "Fixed: every dot the same size. Off: size follows reads "
                                            "(breadth on the posterior plot), scaled by the dot size.")):
            b.setToolTip(tip)

    def _apply_dots(self, size: int, mode: Optional[str] = None) -> None:
        self._cfg.dot_size = int(max(2, min(40, size)))
        if mode in ("reads", "fixed"):
            self._cfg.dot_mode = mode
        self._qs.setValue("auth/dot_size", self._cfg.dot_size)
        self._qs.setValue("auth/dot_mode", self._cfg.dot_mode)
        self._save_cfg()
        self._sync_dot_tips()
        for c in self._slots:
            c.set_dots(self._cfg.dot_size, self._cfg.dot_mode)
        if self._gallery is not None:
            self._gallery_strip.set_dots(self._cfg.dot_size, self._cfg.dot_mode)

    def _dots_step(self, direction: int) -> None:
        n = int(self._cfg.dot_size)
        self._apply_dots(n + direction * (1 if n < 12 else 2))

    def _on_dot_mode_toggled(self, on: bool) -> None:
        self._apply_dots(self._cfg.dot_size, "fixed" if on else "reads")

    def _on_cols_moved(self, pos: int, _index: int) -> None:
        """The user dragged the Metric | Value divider: re-width every label (the row spacing is 6 px)."""
        self.set_label_column_width(pos)

    def set_label_column_width(self, w: int) -> None:
        w = int(max(60, min(300, w)))
        self._label_col_w = w
        for lbl in list(self._label_widgets):
            try:
                lbl.setFixedWidth(w)
            except RuntimeError:       # row already deleted by a reload
                self._label_widgets.remove(lbl)
        sizes = self._cols_split.sizes()
        if sizes and sizes[0] != w:
            self._cols_split.blockSignals(True)
            self._cols_split.setSizes([w, max(40, sum(sizes) - w)])
            self._cols_split.blockSignals(False)

    def _init_canvas(self) -> None:
        """Create the two plot slots on first use (matplotlib is imported lazily)."""
        if self._slots:
            return
        import dataclasses
        from .auth_plot_cards import AuthPlotCard
        self._placeholder.hide()
        saved = {}
        try:
            saved = json.loads(str(self._qs.value("auth/slot_cfg", "{}") or "{}"))
        except Exception:
            saved = {}
        for i, key in enumerate((self._cfg.left_plot, self._cfg.right_plot)):
            spec = _ap.CARD_BY_KEY.get(key) or _ap.CARD_BY_KEY[_ap.MAIN_DEFAULTS[i]]
            scfg = dataclasses.replace(self._cfg)
            for k, v in (saved.get(str(i)) or {}).items():       # per-plot settings the user changed in the plot's menu
                if k in ("color_by", "density", "label_k", "dot_size", "dot_mode", "layout", "n") and hasattr(scfg, k):
                    try:
                        setattr(scfg, k, type(getattr(scfg, k))(v))
                    except (TypeError, ValueError):
                        pass
            card = AuthPlotCard(spec, scfg, slot=True)
            card.taxonSelected.connect(self.taxonSelected)
            card.configChanged.connect(lambda _k, c=card: self._on_slot_cfg_changed(c))
            self._slots.append(card)
            self._slots_split.addWidget(card)
        self._slots_split.setSizes([1, 1])
        self._restore_slots_split()
        self._slots_split.show()
        self._apply_plot_size()
        self._sync_x_visibility()

    # compatibility accessors: the first slot's figure / canvas, and both slots' hover layers
    @property
    def _fig(self):
        return self._slots[0].figure if self._slots else None

    @property
    def _canvas(self):
        return self._slots[0].canvas if self._slots else None

    @property
    def _infos(self) -> list:
        return [c.info for c in self._slots]

    @property
    def slots(self) -> list:
        """The two AuthPlotCard slots (left, right); empty until the first taxon is shown."""
        return list(self._slots)

    def set_spoke_context(self, ctx) -> None:
        """Run context of the open .fillet (tier scheme and thresholds for the tier wording only)."""
        self._spoke_ctx = ctx
        self._pcache = None

    # ── W62: settings helpers ────────────────────────────────────────────────
    def _int_setting(self, key: str, default: int) -> int:
        try:
            return int(float(self._qs.value(key, default)))
        except (TypeError, ValueError):
            return default

    def _save_cfg(self) -> None:
        try:
            d = self._cfg.to_dict()
            d.pop("colors", None)
            self._qs.setValue("auth/view_cfg", json.dumps(d))
        except Exception:
            pass

    def _save_split(self) -> None:
        try:
            self._qs.setValue("auth/hsplit_sizes", json.dumps(self._main_split.sizes()))
            self._qs.setValue("auth/slots_split", json.dumps(self._slots_split.sizes()))
        except Exception:
            pass

    def _on_slot_cfg_changed(self, card) -> None:
        """A plot's own settings menu was used: remember it; the x-metric is shared by both plots."""
        idx = self._slots.index(card) if card in self._slots else -1
        if idx >= 0 and "x_metric" in card.spec.uses and card.cfg.x_metric != self._cfg.x_metric:
            self._cfg.x_metric = card.cfg.x_metric
            self._x_combo.blockSignals(True)
            self._x_combo.setCurrentIndex(max(0, _ap.X_METRIC_KEYS.index(self._cfg.x_metric)))
            self._x_combo.blockSignals(False)
            for o in self._slots:
                if o is not card:
                    o.cfg.x_metric = self._cfg.x_metric
                    o._sync_menu()
                    o.render()
            self._save_cfg()
        try:
            self._qs.setValue("auth/slot_cfg", json.dumps({
                str(i): {k: getattr(c.cfg, k) for k in ("color_by", "density", "label_k", "dot_size", "dot_mode",
                                                        "layout", "n")} for i, c in enumerate(self._slots)}))
        except Exception:
            pass

    # ── W62: resizable plots ─────────────────────────────────────────────────
    def plot_size(self) -> tuple:
        """(width, height) in px of the two-plot area; 0 = fits the available space."""
        return self._plot_w, self._plot_h

    def _canvas_extent(self) -> tuple:
        if not self._slots:
            return (self._plot_scroll.viewport().width(), self._plot_scroll.viewport().height())
        return (self._slots_split.width(), self._slots_split.height())

    def _bump(self, axis: str, factor: float) -> None:
        cw, ch = self._canvas_extent()
        cur = self._plot_w if axis == "w" else self._plot_h
        base = cur or (cw if axis == "w" else ch)
        new = int(max(_PLOT_MIN, min(_PLOT_MAX, round(base * factor))))
        if axis == "w":
            self._plot_w = new
            self._qs.setValue("auth/plot_w", new)
        else:
            self._plot_h = new
            self._qs.setValue("auth/plot_h", new)
        self._apply_plot_size()

    def _plot_taller(self) -> None:
        self._bump("h", _PLOT_STEP)

    def _plot_shorter(self) -> None:
        self._bump("h", 1 / _PLOT_STEP)

    def _plot_wider(self) -> None:
        self._bump("w", _PLOT_STEP)

    def _plot_narrower(self) -> None:
        self._bump("w", 1 / _PLOT_STEP)

    def _plot_fit(self) -> None:
        self._plot_w = self._plot_h = 0
        self._qs.setValue("auth/plot_w", 0)
        self._qs.setValue("auth/plot_h", 0)
        self._apply_plot_size()

    def _apply_plot_size(self) -> None:
        """0 -> the plots expand with the panel; N -> a fixed size (the scroll area adds scroll bars)."""
        if not self._slots:
            return
        big = 16777215
        w, h = self._plot_w, self._plot_h
        self._slots_split.setMinimumSize(w or 0, h or _PLOT_FLOOR_H)      # never so small that the layout collapses
        self._slots_split.setMaximumSize(w or big, h or big)
        self._slots_split.updateGeometry()
        for c in self._slots:
            c._resize_timer.start()

    # ── W62: view selector row ───────────────────────────────────────────────
    def _build_view_row(self) -> QWidget:
        row = QWidget()
        lay = QHBoxLayout(row)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(5)
        self._view_row = row
        self._lbl_n = QLabel("N:")
        lay.addWidget(self._lbl_n)
        self._n_combo = QComboBox()
        self._n_combo.setEditable(True)
        for n in (10, 25, 50, 100):
            self._n_combo.addItem(str(n), n)
        self._n_combo.setCurrentText(str(self._cfg.n))
        self._n_combo.setFixedWidth(70)
        self._n_combo.setToolTip("How many taxa (10 / 25 / 50 / 100, or type your own number)")
        self._n_combo.currentTextChanged.connect(self._on_view_changed)
        lay.addWidget(self._n_combo)
        self._lbl_clade = QLabel("Clade:")
        lay.addWidget(self._lbl_clade)
        self._clade_combo = QComboBox()
        for k in _ap.KINGDOM_NAMES:
            self._clade_combo.addItem(k, k)
        self._clade_combo.setCurrentText(self._cfg.clade)
        self._clade_combo.setToolTip("Kingdom / group: Animals, Plants, Fungi, Bacteria, Archaea, Viruses, Protists, Other")
        self._clade_combo.currentIndexChanged.connect(self._on_view_changed)
        lay.addWidget(self._clade_combo)
        lay.addWidget(QLabel("Ranks:"))
        self._rank_combo = QComboBox()
        for k, label in _ap.RANK_FILTERS:
            self._rank_combo.addItem(label, k)
        self._rank_combo.setCurrentIndex(max(0, [k for k, _l in _ap.RANK_FILTERS].index(self._cfg.rank)
                                             if self._cfg.rank in dict(_ap.RANK_FILTERS) else 0))
        self._rank_combo.currentIndexChanged.connect(self._on_view_changed)
        lay.addWidget(self._rank_combo)
        lay.addWidget(QLabel("Min reads:"))
        self._minreads = QSpinBox()
        self._minreads.setRange(1, 10_000_000)
        self._minreads.setValue(max(1, self._cfg.min_reads))
        self._minreads.setToolTip("Hide taxa with fewer reads than this")
        self._minreads.valueChanged.connect(self._on_view_changed)
        lay.addWidget(self._minreads)
        lay.addWidget(QLabel("Labels:"))
        self._labels = QSpinBox()
        self._labels.setRange(0, 60)
        self._labels.setValue(self._cfg.label_k)
        self._labels.setToolTip("Label the largest K taxa; the others show their name when you hover over the point")
        self._labels.valueChanged.connect(self._on_view_changed)
        lay.addWidget(self._labels)
        lay.addWidget(QLabel("Density:"))
        self._density_combo = QComboBox()
        for k, label in _ap.DENSITY:
            self._density_combo.addItem(label, k)
        self._density_combo.setCurrentIndex(max(0, [k for k, _l in _ap.DENSITY].index(self._cfg.density)
                                                if self._cfg.density in dict(_ap.DENSITY) else 0))
        self._density_combo.setToolTip("Gradient under the points for thousands of taxa")
        self._density_combo.currentIndexChanged.connect(self._on_view_changed)
        lay.addWidget(self._density_combo)
        lay.addStretch(1)
        self._sync_view_row()
        return row

    def _sync_view_row(self) -> None:
        """The second row exists only while MANY taxa are shown (N / clade / ranks / labels / density); for the
        selected node it is hidden, so its height goes to the plots (W67)."""
        mode = self._cfg.mode
        multi = mode != "selected"
        for w in (self._lbl_n, self._n_combo):
            w.setVisible(mode in ("top_reads", "top_clade"))
        for w in (self._lbl_clade, self._clade_combo):
            w.setVisible(mode in ("top_clade", "kingdom"))
        for w in self._view_row.findChildren(QWidget):
            if w in (self._rank_combo, self._minreads, self._labels, self._density_combo):
                w.setVisible(multi)
        for lbl in self._view_row.findChildren(QLabel):
            if lbl.text() in ("Ranks:", "Min reads:", "Labels:", "Density:"):
                lbl.setVisible(multi)
        self._view_row.setVisible(multi)

    def _on_mode_changed(self, _i: int = 0) -> None:
        self._cfg.mode = self._mode_combo.currentData() or "selected"
        self._save_cfg()
        self._sync_view_row()
        self._redraw_scatter()
        self._refresh_strip(force=True)

    def _on_view_changed(self, *_a) -> None:
        try:
            self._cfg.n = max(1, int(float(self._n_combo.currentText())))
        except ValueError:
            pass
        self._cfg.clade = self._clade_combo.currentData() or "Animals"
        self._cfg.rank = self._rank_combo.currentData() or "species"
        self._cfg.min_reads = int(self._minreads.value())
        self._cfg.color_by = self._color_combo.currentData() or "zone"
        self._cfg.label_k = int(self._labels.value())
        self._cfg.density = self._density_combo.currentData() or "none"
        self._save_cfg()
        for c in self._slots:                     # the header choices are the defaults of both plots
            for k in ("color_by", "density", "label_k"):
                setattr(c.cfg, k, getattr(self._cfg, k))
            c._sync_menu()
        self._redraw_scatter()
        self._refresh_strip(force=True)

    def view_config(self) -> "_ap.ViewConfig":
        return self._cfg

    def set_view_mode(self, mode: str) -> None:
        """Programmatic mode switch (tests / actions): one of auth_plots.MODE_KEYS."""
        if mode in _ap.MODE_KEYS:
            self._mode_combo.setCurrentIndex(_ap.MODE_KEYS.index(mode))

    # ── W62: profile data + gallery ──────────────────────────────────────────
    def set_profile_source(self, tree_provider) -> None:
        """``tree_provider()`` -> the open file's payload tree (nodes with metrics / children).  The profile plots, the
        multi-taxon modes and the overview PDF read it; nothing is recomputed with other formulas."""
        self._tree_provider = tree_provider
        self._pcache = None

    def set_profile_points(self, points) -> None:
        """Hand over ready AuthPoints instead of a tree (tests / other callers)."""
        self._tree_provider = None
        self._pcache = (None, None, list(points))

    def profile_points(self) -> list:
        if self._pcache is not None and self._pcache[0] is None and self._tree_provider is None:
            return self._pcache[2]
        tree = self._tree_provider() if self._tree_provider is not None else None
        if not tree:
            return []
        c = self._pcache
        if c is not None and c[0] is tree and c[1] is self._spoke_ctx:
            return c[2]
        try:
            pts = _ap.points_from_tree(tree, self._spoke_ctx, direct_only=True)
        except Exception:
            pts = []
        self._pcache = (tree, self._spoke_ctx, pts)
        return pts

    def _open_gallery(self) -> None:
        """"More plots...": a non-modal window with every plot in a scrolling row (browse / export)."""
        from qtpy.QtWidgets import QDialog
        from .auth_plot_cards import AuthPlotStrip
        if self._gallery is None:
            dlg = QDialog(self)
            dlg.setWindowTitle("Authentication plots: gallery")
            dlg.setModal(False)
            v = QVBoxLayout(dlg)
            v.setContentsMargins(4, 4, 4, 4)
            self._gallery_strip = AuthPlotStrip()
            self._gallery_strip.taxonSelected.connect(self.taxonSelected)
            self._gallery_strip.set_dots(self._cfg.dot_size, self._cfg.dot_mode)
            v.addWidget(self._gallery_strip)
            dlg.resize(1280, 330)
            self._gallery = dlg
        self._gallery.show()
        self._gallery.raise_()
        self._refresh_strip(force=True)

    @property
    def _strip(self):
        """The gallery's strip of cards (None until 'More plots...' was opened)."""
        return self._gallery_strip if self._gallery is not None else None

    def _current_taxid(self) -> str:
        return str((self._node or {}).get("taxid", "")) if self._node else ""

    def _refresh_strip(self, force: bool = False) -> None:
        if self._gallery is None or not self._gallery.isVisible():
            return
        pts = self.profile_points()
        strip = self._gallery_strip
        if not pts:
            return
        key = (id(pts), self._cfg.mode, self._cfg.clade, self._cfg.rank, self._cfg.min_reads,
               self._cfg.n if self._cfg.mode == "top_reads" else 0, self._cfg.x_metric)
        if force or key != self._strip_key:
            self._strip_key = key
            for c in strip.cards:
                c.cfg.x_metric = self._cfg.x_metric
                c._sync_menu()
            strip.set_data(pts, [self._current_taxid()], self._cfg)
        else:
            strip.set_highlight([self._current_taxid()])

    def showEvent(self, ev) -> None:
        super().showEvent(ev)
        self._apply_saved_split()
        self._relayout_header()

    def _apply_saved_split(self) -> None:
        """Remembered divider positions (text column | plots | between the two plots)."""
        if not getattr(self, "_hsplit_pending", False) or self.width() < 400:
            return
        self._hsplit_pending = False
        try:
            sizes = json.loads(str(self._qs.value("auth/hsplit_sizes", "[]") or "[]"))
            if len(sizes) == 2 and all(int(s) > 0 for s in sizes):
                tot = max(1, self._main_split.width())
                left = int(sizes[0])
                self._main_split.setSizes([min(left, max(200, tot - 300)), max(300, tot - left)])
        except Exception:
            pass

    def _restore_slots_split(self) -> None:
        try:
            sizes = json.loads(str(self._qs.value("auth/slots_split", "[]") or "[]"))
            if len(sizes) == 2 and all(int(s) > 0 for s in sizes):
                self._slots_split.setSizes([int(s) for s in sizes])
        except Exception:
            pass

    def refresh_theme(self) -> None:
        """App theme changed: restyle the canvases (background, text, grid) and redraw everything."""
        for c in self._slots:
            st = _ap.gui_style()
            c.canvas.setStyleSheet(f"background: {st.fig_bg};")
        self._redraw_scatter()
        if self._gallery is not None:
            self._gallery_strip.refresh_theme()

    # ── exports ──────────────────────────────────────────────────────────────
    def export_overview_pdf(self, path: Optional[str] = None) -> Optional[str]:
        """Authenticity overview PDF (all taxa, kingdom-organised, white page, live text) from the open file."""
        pts = self.profile_points()
        if not pts:
            return None
        if not path:
            path, _f = QFileDialog.getSaveFileName(self, "Export authenticity overview PDF", "auth_overview.pdf",
                                                   "PDF (*.pdf)")
        if not path:
            return None
        from ..export_theme import get_export_theme
        return _ap.write_auth_overview_pdf(pts, path, title="Authenticity overview", theme=get_export_theme(),
                                           source="open file")

    def export_both(self, path: Optional[str] = None, fmt: str = "png") -> List[str]:
        """Export BOTH plots: ``<path>_left.<fmt>`` and ``<path>_right.<fmt>`` (white page, export theme).  Each plot
        also has its own export button."""
        import os
        if not self._slots:
            return []
        if not path:
            path, _f = QFileDialog.getSaveFileName(self, "Export both plots", f"authentication.{fmt}",
                                                   f"{fmt.upper()} (*.{fmt})")
        if not path:
            return []
        root, ext = os.path.splitext(path)
        fmt = (ext.lstrip(".") or fmt).lower()
        out = []
        for tag, card in zip(("left", "right"), self._slots):
            out.append(card.export_to(f"{root}_{tag}.{fmt}"))
        return out

    def export_main_png(self, path: Optional[str] = None) -> Optional[str]:
        """Kept for callers of the old API: exports both plots as PNG and returns the first path."""
        out = self.export_both(path, "png")
        return out[0] if out else None

    def export_strip_folder(self, folder: Optional[str] = None) -> List[str]:
        if self._gallery is None:
            self._open_gallery()
        strip = self._strip
        if strip is None:
            return []
        if not folder:
            folder = QFileDialog.getExistingDirectory(self, "Export gallery plots to folder")
        return strip.export_all(folder, "pdf") if folder else []

    def _font_bigger(self) -> None:
        self._font_scale = min(2.0, self._font_scale * 1.2)
        self._redraw_scatter()

    def _font_smaller(self) -> None:
        self._font_scale = max(0.5, self._font_scale / 1.2)
        self._redraw_scatter()

    # ── drawing: one card per slot ───────────────────────────────────────────
    def _effective_mode(self) -> str:
        """Ctrl+click overlays (load_nodes) behave as the 'Selected nodes' mode while no single node is loaded."""
        if self._node is None and self._selected_nodes:
            return "nodes"
        return self._cfg.mode

    def _slot_points(self, spec):
        """(points, highlight, legacy_damage) for one slot.  Whole-profile plots (kingdom panels, heat strip, radars)
        always use the whole file with the current node highlighted; every other plot shows the selected node's samples
        or the many-taxa selection of the Show mode."""
        cur = self._current_taxid()
        mode = self._effective_mode()
        if spec.whole:
            pts = _ap.filter_for_cards(self.profile_points(), self._cfg)
            return pts, ([cur] if cur else []), False
        if mode == "selected":
            if self._node is None:
                return [], [], False
            pts, any_term = self._sample_points(self._node, self._node.get("metrics") or {})
            return pts, [], not any_term
        pts, _title = self._multi_selection()
        return pts, ([cur] if cur else []), False

    def _redraw_scatter(self) -> None:
        """Redraw both slots from the current node / selection and the header choices."""
        if not self._slots:
            return
        mode = self._effective_mode()
        title = None
        if mode != "selected":
            _p, title = self._multi_selection()
        if title is not None and (self._node is None or mode != "selected"):
            self._title_lbl.setText(title)
            self._title_lbl.setStyleSheet("color: palette(window-text); font-size: 9pt; font-weight: bold;")
            if self._node is None:
                self._tier_badge.hide()
        for i, card in enumerate(self._slots):
            key = self._cfg.left_plot if i == 0 else self._cfg.right_plot
            spec = _ap.CARD_BY_KEY.get(key) or _ap.CARD_BY_KEY[_ap.MAIN_DEFAULTS[i]]
            card.set_spec(spec)
            pts, hl, legacy = self._slot_points(spec)
            c = card.cfg
            for k in ("mode", "clade", "rank", "min_reads", "n"):
                setattr(c, k, getattr(self._cfg, k))
            c.font_scale = self._font_scale
            c.show_title = False               # the card header names the plot on screen; exports keep the title
            c.x_metric = self._cfg.x_metric
            c.damage_legacy = bool(legacy)
            c.colors = dict(self._overlay_colors) if mode == "nodes" else {}
            c.label_k = 0 if (mode == "selected" and not spec.whole and len(pts) <= 1) else max(
                self._cfg.label_k, 8 if mode == "nodes" else 0)
            card.click_enabled = mode != "selected"
            card.set_points(pts, hl)
            card.render()
        self._sync_x_visibility()

    def clear(self) -> None:
        self._node = None
        self._title_lbl.setText("Authentication summary")
        self._title_lbl.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic; font-size: 9pt;")
        self._tier_badge.hide()
        self._clear_metrics()
        self._selected_nodes = []
        for card in self._slots:
            card.set_points([], [])
            card.render()

    def _clear_metrics(self) -> None:
        while self._metrics_layout.count() > 0:
            item = self._metrics_layout.takeAt(0)
            w = item.widget()
            if w:
                w.deleteLater()

    def update_terminus_ct(self, per_sample_ct: Dict[str, float], ga_pos1: float) -> None:
        """Update scatter with the live DmgWorker POOLED 5-position C→T rate.

        per_sample_ct: {sample_id: pooled C→T over the first 5 aligned positions}. Each
        scatter point uses its OWN sample's rate (looked up in _draw_scatter) rather than
        a single taxon-wide value, so a low-signal sample can no longer drag every other
        sample's dot down with it. W23: this is NOT position 1 (0 under -T 0, ~1.5x the
        pooled rate under -T 1) and, when the sample has a stored pooled rate
        (terminus_ct_5p), the stored value is kept (the live preview reads <= 400 reads).
        """
        self._terminus_ct_by_sample = dict(per_sample_ct or {})
        self._terminus_ct = max(self._terminus_ct_by_sample.values()) if self._terminus_ct_by_sample else None
        self._terminus_ga = ga_pos1
        self._terminus_ct_is_pos1 = False   # W23: pooled 5-position rate, never position 1
        self._redraw_scatter()

    def load_node(self, node: dict) -> None:
        """Populate authentication panel from a tree node dict (no DB required)."""
        m_pre = (node.get("metrics") or {})
        # Initialise terminus values from pre-computed metrics (v0.9+ files).
        # DmgWorker can override these later with the more precise pos-1 value.
        tc = float(m_pre.get("terminus_ct_5p") or 0)
        tg = float(m_pre.get("terminus_ga_3p") or 0)
        self._terminus_ct = tc if tc > 0 else None
        self._terminus_ga = tg if tg > 0 else None
        self._terminus_ct_is_pos1 = False   # 5-pos-average from pre-computed metrics
        self._terminus_ct_by_sample = {}    # cleared until a live DmgWorker update arrives
        self._node = node
        self._init_canvas()
        m = node.get("metrics") or {}
        name = node.get("name") or str(node.get("taxid", "?"))

        # Update header
        self._title_lbl.setText(name[:50])
        self._title_lbl.setStyleSheet("color: palette(window-text); font-size: 9pt; font-weight: bold;")
        tier = m.get("authenticity_tier")
        # Tier 0 ("Rejected") is a real, meaningful classification
        # (relic_lca.py) -- `if tier:` treats it as falsy, same as "no tier
        # data at all" (same bug class already fixed in analysis_panel.py/
        # main_window.py/community_engine.py this session).
        if tier is not None:
            t = int(tier)
            self._tier_badge.setText(f"{_node_tier_label(m, t, self._spoke_ctx)} ({_tier_fraction_text(m, self._spoke_ctx)} lines)")
            self._tier_badge.setToolTip(_tier_tooltip_text(m, self._spoke_ctx))
            self._tier_badge.setStyleSheet(
                f"font-weight: bold; font-size: 9pt; padding: 1px 8px; color: {_TIER_COLORS.get(t, '#7890a0')};"
            )
            self._tier_badge.show()
        else:
            self._tier_badge.hide()

        # Build metrics panel
        self._clear_metrics()
        lo = self._metrics_layout

        def _hdr(text: str) -> None:
            lbl = QLabel(text)
            lbl.setStyleSheet("color: #7890a0; font-size: 7pt; font-weight: bold; "
                               "border-bottom: 1px solid #2c3a4a; margin-top: 4px;")
            lo.addWidget(lbl)

        self._label_widgets = []

        def _row(label, val, tip="") -> None:
            _r = _kv(label, str(val), tip, self._label_col_w)
            self._label_widgets.append(_r.layout().itemAt(0).widget())
            lo.addWidget(_r)

        _hdr("Classification")
        _row("Taxon", name,
             "Scientific name of the classified taxon as determined by RELIC-LCA.")
        _row("Taxid", str(node.get("taxid", "?")),
             "NCBI Taxonomy identifier (taxid) for this taxon.\n"
             "Stable integer ID used to look up lineage in nodes.dmp / names.dmp.")
        rank = (node.get("lineage") or [{}])[-1].get("rank", "") if node.get("lineage") else ""
        if rank:
            _row("Rank", rank,
                 "Taxonomic rank assigned by RELIC-LCA: species, genus, family, order, etc.\n"
                 "Higher ranks indicate the classifier could not resolve to a lower level.")

        _hdr("Damage and evidence")
        post = m.get("mean_posterior")
        if post is None:
            post = m.get("posterior_probability")
        _row("Evidence tier", _node_tier_label(m, int(tier), self._spoke_ctx) if tier is not None else "—",
             _tier_tooltip_text(m, self._spoke_ctx))
        _row("Posterior", f"{float(post):.3f}" if post is not None else "—",
             "Mean posterior of the reads assigned to this taxon (RELIC-LCA): how strongly they favour this taxon over its relatives. Not the probability that the call is correct.\nColour bands everywhere in Fillet: " + zones_text() + ".")
        dmg = m.get("mean_damage_score")
        tc5p = m.get("terminus_ct_5p")
        tg3p = m.get("terminus_ga_3p")
        if tc5p is not None and float(tc5p) > 0:
            _row("Terminal C→T (%)", f"{float(tc5p)*100:.1f}%",
                 "Pooled C→T rate over the first 5 aligned positions of the 5′ read terminus\n"
                 "(sum of C→T counts over sum of reference-C observations, pre-computed during classification).\n"
                 "The primary ancient-DNA deamination signal; damaged libraries typically show about 5–25%\n"
                 "(whole-read alignment, -T 1; local alignment, -T 0, shows about a quarter of that).\n"
                 "The position-1 value in the Damage panel is higher under -T 1 (about 1.5x) and 0 under -T 0.")
            if tg3p is not None and float(tg3p) > 0:
                _row("Terminal G→A (%)", f"{float(tg3p)*100:.1f}%",
                     "Pooled G→A rate over the last 5 aligned positions of the 3′ read terminus.\n"
                     "Complementary to C→T; expected in genuine aDNA (minus-strand deamination).")
        _row("Mean damage score (%)", f"{float(dmg)*100:.2f}%" if dmg is not None else "—",
             "Mean per-read damage score, in percent: for each read the average of its C→T rate over the first 5\n"
             "aligned positions and its G→A rate over the last 5 (0 for a window with no reference C/G),\n"
             "averaged over the taxon's reads. It is DILUTED (about 0.6–0.85x the pooled Terminal rates above)\n"
             "and is NOT the Damage spoke (which tests the excess over the interior background).\n"
             "No fixed value means 'genuine aDNA': bacteria in a damaged library sit at about 5–9% and a\n"
             "divergent modern taxon can reach 3%; judge it against the library, not a cut-off.")
        stk = m.get("stack_concentration")
        if stk is None:
            stk = m.get("top_locus_fraction")
        _row("Stack conc.", f"{float(stk):.3f}" if stk is not None else "—",
             "Fraction of evidence reads at the single most covered position "
             "(high = reads stacked at one locus, possible false positive)")

        _hdr("Coverage")
        _row("Clade reads", f"{int(m.get('hard_reads') or 0):,}",
             "Reads assigned to this taxon plus all descendants (clade total)")
        breadth = m.get("best_reference_breadth")
        if breadth is None:
            breadth = m.get("breadth_of_coverage")
        _row("Breadth", f"{float(breadth):.4f}" if breadth is not None else "n/a",
             "Fraction of reference sequence covered by ≥1 read")

        _hdr("Blank / Decontam")
        bf = m.get("blank_fraction")
        _row("Blank fraction", f"{float(bf or 0):.3f}" if bf is not None else "—",
             "Fraction of reads in blank/negative controls (higher = potential contamination)")

        _hdr("Multi-Proxy Support")
        _eco_impl_flag = bool(m.get("eco_implausibility_flag"))
        _org_gap_flag = bool(m.get("organelle_gap_flag"))
        if m.get("eco_support"):
            _eco_val, _eco_tip = "✓", "Regional species list supports presence of this taxon (FlyGuide/Spinner)"
        elif _eco_impl_flag or _org_gap_flag:
            _eco_w = m.get("eco_implausibility_weight") if _eco_impl_flag else m.get("organelle_gap_weight")
            _gate_name = "eco_implausibility_flag" if _eco_impl_flag else "organelle_gap_flag"
            _eco_val = "⚠"
            _eco_tip = (
                f"Flagged by {_gate_name} (weight={float(_eco_w):.3f} if applied) -- not necessarily "
                "suppressed, since both plausibility gates default off. See the Plausibility Audit tab "
                "for the full record."
            )
        else:
            _eco_val, _eco_tip = "—", "Regional species list supports presence of this taxon (FlyGuide/Spinner)"
        _row("Ecological", _eco_val, _eco_tip)
        _row("Palynological",
             "✓" if m.get("pal_support") else "—",
             "Pollen/spore record from same site supports this taxon")
        fos_flag = bool(m.get("fos_support"))
        fos_ev = m.get("fos_evidence_text") or ""
        fos_label = "🦴 ✓" if fos_flag else "—"
        fos_tip = (
            f"Macrofossil/archaeofaunal evidence: {fos_ev}"
            if fos_flag and fos_ev
            else "Physical macrofossil or archaeofaunal record supports this taxon at this site and time period"
            if fos_flag
            else "No fossil/archaeofaunal record for this taxon at this site in the relevant age range"
        )
        _row("Fossil record", fos_label, fos_tip)
        if fos_flag and fos_ev:
            ev_lbl = QLabel(fos_ev)
            ev_lbl.setStyleSheet(
                "color: #8bacc8; font-size: 7pt; padding-left: 8px; padding-bottom: 2px;"
            )
            ev_lbl.setWordWrap(True)
            lo.addWidget(ev_lbl)

        lo.addStretch()

        # Build the plots
        self._selected_nodes = []
        self._redraw_scatter()
        self._refresh_strip()

    def _sample_points(self, node: dict, m: dict):
        """One AuthPoint per SAMPLE of the selected node (the single-node view), built with the same spoke / C / A /
        coverage helpers as every other plot.  Numbers as always: the stored pooled terminal C->T of each sample (live
        DmgWorker value only fills a gap; mean damage score for old files).  A node without per-sample entries is
        plotted as ONE point from its own metrics (W67: no more empty 'No per-sample data' area)."""
        from dataclasses import replace as _replace
        by_sample = m.get("by_sample") or {}
        taxid = str(node.get("taxid", ""))
        name = node.get("name") or taxid
        rank = node.get("rank") or m.get("rank") or ""
        rows = [(str(sid), sm) for sid, sm in by_sample.items() if isinstance(sm, dict)]
        if not rows:
            rows = [("", m)] if m else []
        live = self._terminus_ct_by_sample or {}
        any_term = any(float(sm.get("terminus_ct_5p") or 0) > 0 for _s, sm in rows) or bool(live)
        pts = []
        for sid, sm in rows:
            tc = float(sm.get("terminus_ct_5p") or 0)
            if any_term:
                dmg = tc if tc > 0 else (live[sid] if sid in live else (self._terminus_ct or 0.0))
            else:
                dmg = float(sm.get("mean_damage_score") or 0)
            post = float(sm.get("mean_posterior") or sm.get("posterior_probability") or 0)
            breadth = float(sm.get("best_reference_breadth") or sm.get("breadth_of_coverage") or 0)
            tier = _ap._tier_key(sm.get("authenticity_tier"))
            reads = int(sm.get("hard_reads") or 0)
            dreads = int(sm.get("direct_hard_reads") or 0)
            label = sid or name
            try:
                src = {k: v for k, v in sm.items() if k != "by_sample"}
                base = _ap.point_from_metrics(taxid, label, rank, "", src, self._spoke_ctx)
                p = _replace(base, name=label, rank=rank, reads=reads, direct_reads=dreads, breadth=breadth,
                             damage=dmg, posterior=post, tier=tier, sample=sid)
            except Exception:
                p = _ap.AuthPoint(taxid=taxid, name=label, rank=rank, kingdom="", reads=reads, direct_reads=dreads,
                                  breadth=breadth, damage=dmg, posterior=post, c=float("nan"), a=float("nan"),
                                  tier=tier, spokes=tuple(float("nan") for _ in _ap.SPOKE_NAMES), sample=sid)
            pts.append(p)
        return pts, any_term

    def _multi_selection(self):
        """(points to plot, title) for the active multi-taxon mode."""
        cfg = self._cfg
        allp = self.profile_points()
        mode = self._effective_mode()
        if mode == "nodes":
            ids = list(self._selected_nodes)
            by_id = {p.taxid: p for p in allp}
            pts = [by_id[i] for i in ids if i in by_id]
            if not pts and self._overlay_points:
                pts = list(self._overlay_points)
            return pts, f"{len(pts)} selected nodes"
        pts = _ap.select_points(allp, cfg, [self._current_taxid()])
        label = dict(_ap.MODES).get(cfg.mode, cfg.mode)
        if cfg.mode == "top_reads":
            label = f"Top {cfg.n} by reads"
        elif cfg.mode == "top_clade":
            label = f"Top {cfg.n} {cfg.clade}"
        elif cfg.mode == "kingdom":
            label = f"All {cfg.clade}"
        return pts, f"{label}: {len(pts)} taxa"

    def load_nodes(self, nodes: List[dict], overlay_colors: Dict[str, str]) -> None:
        """Several nodes selected (Ctrl+click): plot them side by side, one point per node, in the overlay colours."""
        if not nodes:
            return
        self._init_canvas()
        self._selected_nodes = [str(n.get("taxid", "")) for n in nodes]
        self._node = None
        self._overlay_colors = dict(overlay_colors or {})
        if not self.profile_points():
            self.set_profile_points(_ap.points_from_nodes(nodes, self._spoke_ctx))
        sel = set(self._selected_nodes)
        pts = [p for p in self.profile_points() if p.taxid in sel]
        if not pts:
            pts = _ap.points_from_nodes(nodes, self._spoke_ctx)
        self._overlay_points = list(pts)
        self._title_lbl.setText(f"Overlay: {len(nodes)} taxa")
        self._title_lbl.setStyleSheet("color: palette(window-text); font-size: 9pt; font-weight: bold;")
        self._tier_badge.hide()
        self._redraw_scatter()
        self._title_lbl.setText(f"Overlay: {len(nodes)} taxa")
