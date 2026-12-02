"""SpiderGraphWidget -- QPainter radar / spider chart for RELIC-LCA authenticity.

Read Evidence-weighted Likelihoods for Inferred Classification (RELIC-LCA).

Renders 7 evidence spokes for the selected taxon in DISPLAY order (Damage and Blank ctrl
adjacent at the top). ALL numbers (the 7 values, N/A states, the two scores C and A, the
eco badge, the library damage tick and the tooltip text) come from
authenticity_spokes.spoke_panel() -- the same function damage_plots.py's PDF panel calls --
so the GUI and the PDF always agree; this widget only draws. The ring is split: the arc over
Damage + Blank ctrl is coloured by A (authenticity), the arc over the other five spokes by C
(classification quality). A dashed grey arc / a dash means not assessable. The classifier's
gate composite is no longer on the face (tooltip/legend/exports only). Each measure is one
line of evidence; together they build a case for the call (a single green spoke does not by
itself establish that a taxon is present or ancient). Clicking the word RELIC in the header
opens the RELIC overview window (gui/relic_overview_window.py; text in relic_overview.py).
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Tuple

try:
    from qtpy.QtWidgets import QWidget, QSizePolicy, QToolTip, QToolButton, QDialog, QVBoxLayout
    from qtpy.QtGui import (
        QPainter, QPen, QBrush, QColor, QFont, QPolygonF, QFontMetrics,
    )
    from qtpy.QtCore import Qt, QPointF, QSize, QRectF, QEvent
except ImportError:
    raise

# ── palette ───────────────────────────────────────────────────────────────────

_C_BG    = QColor("#131a28")
_C_GRID  = QColor("#2c3a4a")
_C_SPOKE = QColor("#3d5570")
_C_TEXT  = QColor("#e6edf3")
_C_DIM   = QColor("#7890a0")
_C_TITLE = QColor("#5588aa")
_C_GATE  = QColor("#8a97a6")   # grey second header line (gate composite)
_C_LIBTICK = QColor("#f4f6f8")

# 5-zone colour system (quintiles of the normalised [0, 1] value), matching
# authenticity_spokes.zone_for() exactly -- applied to every spoke AND the
# C/A ring arcs. Grid rings are drawn at these same 4 boundaries.
_ZONE_THRESHOLDS = [0.8, 0.6, 0.4, 0.2]  # descending: green, yellow_green, yellow, orange; else red
_ZONE_SOLID: Dict[str, QColor] = {
    "green":        QColor(46, 204, 113),
    "yellow_green": QColor(139, 195, 74),
    "yellow":       QColor(241, 196, 15),
    "orange":       QColor(230, 126, 34),
    "red":          QColor(224, 56, 56),
}

# Neutral "not applicable / unmeasurable" colour and placeholder radius, used
# whenever a spoke value is float("nan") (authenticity_spokes: Damage <20
# terminal observations / full UDG, Blank ctrl with no blank in the run,
# Coverage without coordinate evidence). Deliberately NOT one of the 5 real
# zone colours: a NaN spoke is not "bad" or "good"; it has no measurement to
# show. Drawn at a fixed mid-radius in flat grey and labelled "N/A".
_C_NA = QColor(124, 138, 152)
_FILL_ALPHA = [52]    # wedge fill opacity (a list so apply_spider_palette can raise it on light themes)
_NA_RADIUS_FRAC = 0.05   # data-polygon vertex only (centre sliver): a mid-radius vertex read like a 50% value; the N/A wedge itself is a dashed full-height ghost


def _qf(pt: float, bold: bool = False) -> QFont:
    """Segoe UI at a fractional point size (the chart's label font scales with the chart)."""
    f = QFont("Segoe UI")
    f.setPointSizeF(float(pt))
    f.setBold(bold)
    return f


def _chart_pt(R: float) -> float:
    """Label point size for a chart of wedge radius R: 7 pt (the legibility floor) up to _FONT_MAX_PT as R grows."""
    return max(MIN_PT, min(_FONT_MAX_PT, 7.0 + (R - 70.0) / 30.0))


def _is_na(v: float) -> bool:
    return isinstance(v, float) and math.isnan(v)


from .. import tier_symbols as _ts   # the tier symbol palette is the one tier colour code (tree fill == symbol)

_TIER_PALETTE: Dict[int, QColor] = {
    1: QColor(_ts.fill_colour(1)),   # Tier 1 — gold
    2: QColor(_ts.fill_colour(2)),   # Tier 2 — silver
    3: QColor(_ts.fill_colour(3)),   # Tier 3 — sky blue
    4: QColor(_ts.fill_colour(4)),   # Tier 4 — reddish purple
    5: QColor(_ts.fill_colour(5)),   # Tier 5 — grey (present only, minimal evidence)
    0: QColor(_ts.FLAG_RED),         # Tier 0 — red (flagged; files made with the c5 / legacy schemes)
    6: QColor(_ts.FLAG_RED),         # Tier 6 — red (flagged; scheme c6)
}
_DEFAULT_FILL = QColor(_ts.UNGRADED)   # no tier: neutral, never a tier colour



def _zone_name(v: float) -> str:
    if v >= 0.8:
        return "green"
    if v >= 0.6:
        return "yellow_green"
    if v >= 0.4:
        return "yellow"
    if v >= 0.2:
        return "orange"
    return "red"


def _zone_fill(v: float) -> QColor:
    """Semi-transparent wedge fill colour for a spoke value."""
    if _is_na(v):
        c = QColor(_C_NA)
        c.setAlpha(_FILL_ALPHA[0])
        return c
    c = QColor(_ZONE_SOLID[_zone_name(v)])
    c.setAlpha(_FILL_ALPHA[0])
    return c


def _zone_solid(v: float) -> QColor:
    """Fully-opaque zone colour (tip dots, C/A ring arcs and header underlines)."""
    if _is_na(v):
        return _C_NA
    return _ZONE_SOLID[_zone_name(v)]


def _spoke_radius_frac(v: float) -> float:
    """Fraction of R to draw a spoke's data-polygon vertex/tip dot at.

    NaN ("not applicable/unmeasurable") gets a FIXED neutral radius, not the
    near-zero floor a raw ``max(0.025, v)`` would silently collapse it to (NaN
    comparisons are always False, so max() with a NaN argument returns the
    floor -- indistinguishable from "genuinely near-zero evidence").
    """
    if _is_na(v):
        return _NA_RADIUS_FRAC
    return max(0.025, v)


# ── spoke definitions ─────────────────────────────────────────────────────────
# (name, short_label, tooltip). Tooltip text is SPOKE_DOCS: the single source
# shared with the PDF legend page and the manual.

from ..authenticity_spokes import (  # noqa: E402
    SPOKE_NAMES as _SPOKE_NAMES, SPOKE_SHORT as _SPOKE_SHORT, SPOKE_DOCS as _SPOKE_DOCS,
    SpokeContext, SpokePanel, spoke_panel, spoke_tooltip_text,
    WEDGE_MIN_FRAC as _WEDGE_MIN_FRAC, WEDGE_NA_GHOST_FRAC as _WEDGE_NA_GHOST_FRAC,
    SPOKE_DISPLAY_ORDER as _DISPLAY_ORDER, SPOKE_GROUP as _SPOKE_GROUP,
    GROUP_GAP_DEG as _GROUP_GAP_DEG, spoke_angle_deg as _spoke_angle_deg,
    a_sector_deg as _a_sector_deg,
    spoke_popup_content, spoke_hover_text, PopupContent, evidence_line_count, tier_fraction_text, node_tier_scheme,
    RELIC_FULLNAME as _RELIC_FULLNAME,
)

_SPOKES: List[Tuple[str, str, str]] = [
    (n, sh, _SPOKE_DOCS[n]) for n, sh in zip(_SPOKE_NAMES, _SPOKE_SHORT)
]
N_SPOKES = len(_SPOKES)
# Data index of each spoke in DISPLAY order (Damage, Blank ctrl, Coverage, ...): every polygon
# and wedge is drawn in this order; values are always looked up by data index.
_DISPLAY_IDX: List[int] = [_SPOKE_NAMES.index(n) for n in _DISPLAY_ORDER]

# Grid ring fractions (drawn as context lines at zone boundaries)
_RINGS = [0.2, 0.4, 0.6, 0.8, 1.00]

MIN_PT = 7                          # legibility floor for every drawn string (hide rather than go smaller)
_C_ECO = QColor("#5588aa")          # neutral eco badge (never a zone colour)
_C_ECO_AMBER = QColor("#C8A010")    # implausible only
_C_UNDER_BG = _C_BG


def apply_spider_palette(bg: str, grid: str, text: str, dim: str) -> None:
    """Re-colour the module-level palette IN PLACE from the app theme (pass the Dark Navy values and you get
    exactly the constants above).  Light backgrounds get dark ink; accent colours (title, gate line, dim text)
    are pushed to >= 4.5:1 against ``bg``.  Call ``widget.update()`` afterwards."""
    from ..export_theme import ensure_contrast, luminance
    import matplotlib.colors as _mc
    bg_rgb = _mc.to_rgb(bg)
    light = luminance(bg_rgb) > 0.5

    def _fix(hex_colour: str) -> str:
        return _mc.to_hex(ensure_contrast(_mc.to_rgb(hex_colour), bg_rgb, 4.5))

    _C_BG.setNamedColor(bg)            # _C_UNDER_BG is the same object, so it follows
    _C_GRID.setNamedColor(grid)
    _C_TEXT.setNamedColor(text)
    _C_DIM.setNamedColor(_fix(dim))    # W33: also on dark themes whose dim ink is faint (e.g. Dracula)
    _C_SPOKE.setNamedColor(_mc.to_hex(tuple((a + b) / 2 for a, b in zip(_mc.to_rgb(grid), _mc.to_rgb(dim))))
                           if light else "#3d5570")
    _C_TITLE.setNamedColor(_fix("#5588aa") if light else "#5588aa")
    _C_GATE.setNamedColor(_fix("#8a97a6") if light else "#8a97a6")
    # library-damage tick contrasts with the page (near-white on dark, ink on light)
    _C_LIBTICK.setNamedColor(text if light else "#f4f6f8")
    # W33: hover highlight + grid follow the page: a WHITE outline/label on a light page disappeared (the hovered
    # spoke label vanished); now the highlight ink is the theme's high-contrast colour (near-white on dark, ink on light)
    ink = _mc.to_rgb(text if light else "#ffffff")
    ink = _mc.to_rgb(_mc.to_hex(ensure_contrast(ink, bg_rgb, 7.0)))
    r, g, b = (int(round(255 * c)) for c in ink)
    _HOVER_OUTLINE.setRgb(r, g, b, 235)
    _HOVER_GLOW.setRgb(r, g, b, 70 if not light else 55)
    br, bgc, bb = (int(round(255 * c)) for c in bg_rgb)
    _HOVER_DIM.setRgb(br, bgc, bb, 120 if not light else 150)
    _GRID_LINE.setRgb(r, g, b, 150 if not light else 95)
    _FILL_ALPHA[0] = 90 if light else 52

# Chart geometry (shared by _paint and the hover hit-testing so they can never drift apart).
_MARGIN = 40      # (legacy name) vertical space for spoke labels
_MARGIN_X = 54    # W13: horizontal space for the side spoke labels (labels are wider than tall)
_MARGIN_Y = 30    # W13: vertical space for the top/bottom spoke labels (minimal: the chart fills the widget)
_TITLE_H = 44     # three header lines: C/A numbers / eco badge / notes
ZOOM_MIN, ZOOM_MAX, ZOOM_STEP = 0.5, 4.0, 1.25    # W13 zoom limits and factor per +/- click or wheel notch
_VALUE_LABEL_MIN_R = 56.0    # value labels inside the wedges are hidden below this radius (legibility floor)
_FONT_MAX_PT = 10.0          # spoke/value label font grows with the chart up to this size
_RING_W = 3.0     # split ring thickness
_RING_GAP = 7.0   # distance between the wedges and the ring
_LPAD = 17 + _RING_GAP   # spoke-label offset (clear of the split ring)
_TIER_CHIP_H = 28.0      # height of the tier chip in the header, upper right (opposite the C/A numbers)
_TIER_CHIP_PAD = 4.0     # gap between the chip and the widget edge / the header text to its left
_HOVER_DIM = QColor(19, 26, 40, 120)     # translucent bg over the non-hovered wedges
_HOVER_OUTLINE = QColor(255, 255, 255, 235)
_HOVER_GLOW = QColor(255, 255, 255, 70)
_GRID_LINE = QColor(205, 214, 224, 150)  # web rings over the wedges (apply_spider_palette: ink on a light page)


# ── normalisation ─────────────────────────────────────────────────────────────
# The actual [0,1] spoke normalisation lives in authenticity_spokes.py (no Qt
# dependency) so damage_plots.py's static panel uses the exact same code.
# Re-exported here so existing callers of gui.spider_widget.metrics_to_values
# are unaffected.
from ..authenticity_spokes import metrics_to_values, relic_score_from_metrics, worst_sample_tier_and_badge  # noqa: E402,F401
from ..tier_symbols import paint_tier_symbol  # noqa: E402


# ── main widget ───────────────────────────────────────────────────────────────

class SpiderGraphWidget(QWidget):
    """Radar / spider chart for RELIC-LCA authenticity metrics (C/A redesign, v4).

    Each spoke wedge is independently coloured by its own zone (one of 5 shades, red
    through green) and spoke length encodes the normalised value. Two scores sit in the
    header: C (classification quality) and A (authenticity), each with a zone-coloured
    underline matching its arc of the split ring (A over Damage + Blank ctrl, C over the
    other five spokes); a neutral eco badge sits under them (the gate composite is in
    the tooltip). Text below MIN_PT (7 pt) is never drawn: it is shortened or hidden instead
    (the full text stays in the tooltip). N/A is a dashed grey arc and a dash ('A —').

    Use ``set_node(metrics, label, ctx)`` for a single taxon or
    ``set_nodes(list_of_metrics, ctx)`` for multi-selection (plots an average
    that skips N/A spokes). ``ctx`` is an authenticity_spokes.SpokeContext
    (alignment mode, UDG treatment, blank control, library damage reference); None uses
    the documented legacy fallbacks. Call ``clear()`` to reset.
    """

    def __init__(self, parent=None):
        super().__init__(parent)
        self._values: Optional[List[float]] = None
        self._c: Optional[float]            = None   # None = nothing selected; NaN = N/A
        self._a: Optional[float]            = None
        self._tier: Optional[int]           = None
        self._label: str                    = ""
        self._multi: bool                   = False
        self._panel: Optional[SpokePanel]   = None
        self._lib_tick: Optional[float]     = None
        self._c_text: str                   = ""
        self._a_text: str                   = ""
        self._basis_text: str               = ""     # "damage only" / notes (short basis first)
        self._basis_short: str              = ""
        self._eco_text: str                 = ""
        self._eco_state: str                = ""
        self._labels: List[str]             = []
        self._muted: bool                   = False   # Damage measurable but not judged
        self._approx: bool                  = False
        self._c_partial: bool               = False   # Coverage N/A: C drawn dashed (partial)
        self._na_reasons: Dict[str, str]    = {}
        self._metrics: Optional[dict]       = None   # the node metrics the panel was built from (popup content)
        self._ctx: Optional[SpokeContext]   = None
        self._hover: Optional[str]          = None   # spoke name | "C" | "A" | "eco" | "tier" | "relic" | None
        self._press_key: Optional[str]      = None
        self._popup = None                           # SpokePopup (created lazily on first click)
        self._overview = None                        # RelicOverviewWindow (W14; created lazily on a click on "RELIC")
        self.setMouseTracking(True)
        # W13: the chart grows with its widget (square, centred) instead of a small fixed-height strip.
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        self.setMinimumHeight(190)   # 3-line header (C/A numbers, eco badge, notes)
        self._zoom: float = 1.0
        self._popout_dlg = None
        self._popout_widget = None
        self._is_popout_clone = False
        self._build_zoom_buttons()
        self._build_tooltips()

    # ── W13: zoom / fit / pop-out ─────────────────────────────────────────────

    def _build_zoom_buttons(self) -> None:
        """Small +/-/fit/pop-out buttons overlaid at the bottom-right corner (the free corner of the square chart)."""
        css = self._zoom_css()
        specs = [("zoom_out", "−", "Zoom out (Ctrl + scroll down)", self.zoom_out),
                 ("zoom_fit", "□", "Fit: reset the zoom (double-click the chart also resets it)", self.zoom_reset),
                 ("zoom_in", "+", "Zoom in (Ctrl + scroll up)", self.zoom_in),
                 ("popout", "↗", "Open the chart in a larger separate window", self.popout)]
        self._zoom_btns: Dict[str, QToolButton] = {}
        for name, text, tip, slot in specs:
            b = QToolButton(self)
            b.setText(text)
            b.setToolTip(tip)
            b.setObjectName("spider_" + name)
            b.setFixedSize(20, 20)
            b.setAutoRaise(True)
            b.setStyleSheet(css)
            b.setFocusPolicy(Qt.NoFocus)
            b.clicked.connect(slot)
            self._zoom_btns[name] = b
        self._place_zoom_buttons()

    @staticmethod
    def _zoom_css() -> str:
        """Style of the overlay buttons from the live palette (W33: was a fixed dark-navy button on every theme)."""
        bg, tx, bd = _C_BG, _C_TEXT, _C_SPOKE
        # slightly raised from the page so the button reads on both dark and light pages
        lighter = bg.lightness() < 128
        raised = bg.lighter(140) if lighter else bg.darker(108)
        hov = QColor("#27496d") if lighter else QColor("#cfe0f2")
        hov_tx = "#ffffff" if lighter else "#0b2545"
        return ("QToolButton { background: rgba(%d,%d,%d,215); color:%s; border:1px solid %s; border-radius:3px; "
                "font-size:10pt; font-weight:bold; } QToolButton:hover { background:%s; color:%s; }"
                % (raised.red(), raised.green(), raised.blue(), tx.name(), bd.name(), hov.name(), hov_tx))

    def refresh_theme(self) -> None:
        """Re-style after a theme change (palette already applied via apply_spider_palette): buttons, repaint, pop-out."""
        css = self._zoom_css()
        for b in getattr(self, "_zoom_btns", {}).values():
            b.setStyleSheet(css)
        self.update()
        for pop in (getattr(self, "_popup", None), getattr(self, "_overview", None)):
            if pop is not None and hasattr(pop, "refresh_theme"):
                try:
                    pop.refresh_theme()
                except Exception:
                    pass
        w = getattr(self, "_popout_widget", None)
        if w is not None and w is not self:
            w.refresh_theme()

    def _place_zoom_buttons(self) -> None:
        names = ["zoom_out", "zoom_fit", "zoom_in"] + ([] if self._is_popout_clone else ["popout"])
        self._zoom_btns["popout"].setVisible(not self._is_popout_clone)
        x = self.width() - 4
        y = self.height() - 24
        for n in reversed(names):
            b = self._zoom_btns[n]
            x -= b.width() + 2
            b.move(x, y)
            b.raise_()

    def resizeEvent(self, e) -> None:
        super().resizeEvent(e)
        self._place_zoom_buttons()

    def zoom(self) -> float:
        return self._zoom

    def set_zoom(self, z: float) -> None:
        z = max(ZOOM_MIN, min(ZOOM_MAX, float(z)))
        if abs(z - self._zoom) < 1e-9:
            return
        self._zoom = z
        self.update()

    def zoom_in(self) -> None:
        self.set_zoom(self._zoom * ZOOM_STEP)

    def zoom_out(self) -> None:
        self.set_zoom(self._zoom / ZOOM_STEP)

    def zoom_reset(self) -> None:
        """Back to 'fit' (the chart fills the widget)."""
        self._zoom = 1.0
        self.update()

    def wheelEvent(self, e) -> None:
        if e.modifiers() & Qt.ControlModifier:
            dy = e.angleDelta().y()
            if dy > 0:
                self.zoom_in()
            elif dy < 0:
                self.zoom_out()
            e.accept()
            return
        super().wheelEvent(e)

    def mouseDoubleClickEvent(self, e) -> None:
        if e.button() == Qt.LeftButton:
            self.zoom_reset()
            e.accept()
            return
        super().mouseDoubleClickEvent(e)

    def sizeHint(self) -> QSize:
        return QSize(300, 300)

    def popout(self):
        """Open (or raise) a separate, resizable window showing the same chart (a second widget kept in sync)."""
        if self._popout_dlg is None:
            dlg = QDialog(self.window())
            dlg.setWindowTitle("RELIC spider chart")
            dlg.setWindowFlags(Qt.Window | Qt.WindowCloseButtonHint | Qt.WindowMaximizeButtonHint)
            lay = QVBoxLayout(dlg)
            lay.setContentsMargins(0, 0, 0, 0)
            w = SpiderGraphWidget(dlg)
            w._is_popout_clone = True
            w._place_zoom_buttons()
            w.setMinimumHeight(300)
            lay.addWidget(w)
            dlg.resize(720, 760)
            self._popout_dlg, self._popout_widget = dlg, w
        self._sync_popout()
        self._popout_dlg.show()
        self._popout_dlg.raise_()
        return self._popout_dlg

    def _sync_popout(self) -> None:
        w = self._popout_widget
        if w is None:
            return
        if self._values is None:
            w.clear()
        elif self._multi:
            w.set_nodes(list(getattr(self, "_multi_src", None) or []), self._ctx)
        else:
            w.set_node(self._metrics or {}, self._label, self._ctx)

    def _build_tooltips(self, panel: Optional[SpokePanel] = None) -> None:
        # SPOKE_DOCS verbatim (+ this node's numbers and the gate composite when a panel
        # is given) -- the same text the PDF legend page prints. Hovering a spoke / C / A /
        # the eco badge / the tier chip shows a short targeted tooltip instead (event()).
        base = spoke_tooltip_text(panel)
        if panel is not None or self._values:
            base += ("\n\nHover a spoke, C, A, the eco badge or the tier chip (upper right) for a one-line summary; "
                     "click it for what it measures, this taxon's numbers, why the score is what it is and how to read it.")
        self.setToolTip(base)

    # ── public API ────────────────────────────────────────────────────────────

    def set_node(self, metrics: dict, label: str = "", ctx: Optional[SpokeContext] = None,
                 terminus_ct: float = None) -> None:
        """Show one taxon. ``terminus_ct`` is DEPRECATED and ignored: the live
        per-position override made the GUI value differ from the PDF (the
        damage PANEL still uses it; the spoke value does not)."""
        panel = spoke_panel(metrics, ctx)
        self._panel = panel
        self._values = list(panel.values)
        self._labels = list(panel.labels)
        self._c, self._a = panel.ca.C, panel.ca.A
        self._c_text, self._a_text = panel.c_text, panel.a_text
        self._basis_short = {"damage only": "damage only", "blank only": "blank only",
                             "none": "no A evidence"}.get(panel.ca.basis, "")
        self._basis_text = " · ".join(panel.ca.notes)
        self._eco_text, self._eco_state = panel.eco_text, panel.eco_state
        self._lib_tick = panel.lib_tick
        self._muted = panel.damage_muted
        self._approx = panel.approximate
        self._c_partial = bool(panel.ca.c_partial)
        self._na_reasons = dict(panel.na_reasons)
        self._tier   = (metrics or {}).get("authenticity_tier")
        if self._tier is None:
            # Worst tier across samples, same rule as the payload rollup.
            self._tier, _ = worst_sample_tier_and_badge((metrics or {}).get("by_sample") or {})
        self._label  = label
        self._multi  = False
        self._metrics = metrics or {}
        self._ctx = ctx
        self._build_tooltips(panel)
        self.repaint()
        self._refresh_popup()
        self._sync_popout()

    def set_nodes(self, metrics_list: List[dict], ctx: Optional[SpokeContext] = None) -> None:
        if not metrics_list:
            self.clear()
            return
        panels = [spoke_panel(m or {}, ctx) for m in metrics_list]
        n = len(panels)
        # Per-spoke average, skipping NaN ("not applicable/unmeasurable")
        # inputs rather than letting them poison the whole group's average
        # (nan + x == nan). If every node is N/A for a spoke the average is
        # legitimately N/A too (NaN -> the neutral "N/A" state).
        self._values = []
        for i in range(N_SPOKES):
            vals_i = [p.values[i] for p in panels if not _is_na(p.values[i])]
            self._values.append(sum(vals_i) / len(vals_i) if vals_i else float("nan"))
        cs = [p.ca.C for p in panels if not _is_na(p.ca.C)]
        as_ = [p.ca.A for p in panels if not _is_na(p.ca.A)]
        self._c = sum(cs) / len(cs) if cs else float("nan")
        self._a = sum(as_) / len(as_) if as_ else float("nan")
        self._c_text = "C —" if _is_na(self._c) else f"C {self._c:.2f}"
        self._a_text = "A —" if _is_na(self._a) else f"A {self._a:.2f}"
        self._basis_short = ""
        self._basis_text = "(average of selection)"
        self._eco_text, self._eco_state = "", ""
        ticks = [p.lib_tick for p in panels if p.lib_tick is not None]
        self._lib_tick = sum(ticks) / len(ticks) if ticks else None
        self._labels = ["N/A" if _is_na(v) else f"{v:.2f}" for v in self._values]
        self._muted = False
        self._c_partial = False
        self._approx = any(p.approximate for p in panels)
        self._na_reasons = {}
        self._panel = None
        self._tier   = None
        self._label  = f"{n} taxa · avg"
        self._multi  = True
        self._metrics = None
        self._multi_src = list(metrics_list)
        self._ctx = ctx
        self._build_tooltips(None)
        self.repaint()
        self._refresh_popup()
        self._sync_popout()

    def clear(self) -> None:
        self._values = None
        self._c = self._a = None
        self._tier   = None
        self._label  = ""
        self._multi  = False
        self._panel  = None
        self._lib_tick = None
        self._c_text = self._a_text = self._basis_text = self._basis_short = ""
        self._eco_text = self._eco_state = ""
        self._labels = []
        self._muted = False
        self._c_partial = False
        self._approx = False
        self._na_reasons = {}
        self._metrics = None
        self._hover = None
        self._build_tooltips(None)
        self.repaint()
        self._refresh_popup()
        self._sync_popout()

    # ── interaction: hover highlight, tooltips, click popup (W3) ──────────────

    def _geometry(self, W: float, H: float) -> Tuple[float, float, float]:
        """(cx, cy, R): wedge centre and radius, shared by painting and hit-testing."""
        cx = W / 2.0
        cy = (H + _TITLE_H) / 2.0
        R = min(W / 2.0 - _MARGIN_X, (H - _TITLE_H) / 2.0 - _MARGIN_Y) - _RING_W - _RING_GAP
        return cx, cy, R * self._zoom

    def _header_layout(self, W: float) -> dict:
        """Positions of the header items (C and A numbers, basis, eco pill); used by _paint_header and
        by the hit-testing so the clickable zones are exactly the drawn items."""
        fb = QFont("Segoe UI", 8, QFont.Bold)
        fbm = QFontMetrics(fb)
        fs = QFont("Segoe UI", MIN_PT)
        fsm = QFontMetrics(fs)
        gap = 8
        chip = self._tier_chip_rect(W)
        reserve = (chip.width() + _TIER_CHIP_PAD) if chip is not None else 0.0   # header lines 1-2 stay left of the chip
        w_lab = fbm.horizontalAdvance("RELIC")
        c_draw = self._c_text + (" ~" if self._approx else "")
        w_c, w_a = fbm.horizontalAdvance(c_draw), fbm.horizontalAdvance(self._a_text)
        w_b = fsm.horizontalAdvance(self._basis_short) if self._basis_short else 0
        x_c = 4.0 + w_lab + gap
        x_a = x_c + w_c + gap
        basis_on_1 = bool(self._basis_short) and (4 + w_lab + gap + w_c + gap + w_a + gap + w_b + 4) <= W - reserve
        Y1 = 12
        out = {"fb": fb, "fs": fs, "fbm": fbm, "fsm": fsm, "Y1": Y1, "x_c": x_c, "x_a": x_a, "w_c": w_c,
               "w_a": w_a, "c_draw": c_draw, "basis_on_1": basis_on_1, "w_b": w_b, "x_basis": x_a + w_a + gap,
               "rect_relic": QRectF(2.0, max(0.0, Y1 - fbm.ascent() - 2), w_lab + 4.0, Y1 + 6 - max(0.0, Y1 - fbm.ascent() - 2)),
               "rect_c": QRectF(x_c - 3, Y1 - fbm.ascent() - 1, w_c + 6, fbm.ascent() + 7),
               "rect_a": QRectF(x_a - 3, Y1 - fbm.ascent() - 1, w_a + 6, fbm.ascent() + 7),
               "y2": 27, "eco": None, "x2": 4.0}
        x2 = 4.0
        if self._basis_short and not basis_on_1:
            x2 += w_b + 6
        out["x2"] = x2
        if self._eco_text:
            txt = self._eco_text
            avail = W - reserve - x2 - 10
            while fsm.horizontalAdvance(txt) > avail and len(txt) > 6:
                txt = txt[:-2].rstrip() + "…"
            tw = fsm.horizontalAdvance(txt)
            if tw <= avail:      # hide rather than draw below the 7 pt floor
                out["eco"] = (txt, tw, QRectF(x2, out["y2"] - fsm.ascent() - 1, tw + 8, fsm.height() + 1))
        return out

    def _tier_chip_rect(self, W: float) -> Optional[QRectF]:
        """Upper-right tier chip (symbol + 'T#' on the first header line, 'n/N' on the second): None when no tier is
        shown (multi-selection / nothing loaded) or the widget is too narrow to hold it beside RELIC C A.
        Painting and hit-testing both use this rect, so they cannot drift apart."""
        if self._tier is None or self._multi or self._values is None:
            return None
        bfm = QFontMetrics(QFont("Segoe UI", 9, QFont.Bold))
        sfm = QFontMetrics(QFont("Segoe UI", MIN_PT))
        row1 = 12.0 + 4.0 + bfm.horizontalAdvance(f"T{self._tier}")
        st = tier_fraction_text(self._metrics, self._ctx) if self._metrics is not None else ""
        w = max(row1, float(sfm.horizontalAdvance(st))) + 8.0
        if W < 150.0 + w:        # below this the chip would collide with the header text
            return None
        return QRectF(W - w - _TIER_CHIP_PAD, 3.0, w, _TIER_CHIP_H)

    def _relic_rect(self, W: float) -> QRectF:
        """Clickable zone of the word RELIC in the header (W14): exactly the drawn label, at every zoom (the header is
        outside the zoomed chart). With nothing loaded the header reads 'RELIC-LCA' and that whole label is the zone."""
        if self._c is not None:
            return self._header_layout(W)["rect_relic"]
        f = QFont("Segoe UI", 7, QFont.Bold)
        fm = QFontMetrics(f)
        top = max(0.0, 11 - fm.ascent() - 2)
        return QRectF(2.0, top, fm.horizontalAdvance("RELIC-LCA") + 4.0, 11 + 6 - top)

    def hit_test(self, pos) -> Optional[str]:
        """What is under ``pos`` (widget coordinates): "relic" (the word RELIC in the header), a spoke name, "C"/"A"
        (header numbers or the ring arc over that group), "eco" (the eco badge), "tier" (the tier chip, upper right) or None."""
        px, py = float(pos.x()), float(pos.y())
        W, H = float(self.width()), float(self.height())
        if self._geometry(W, H)[2] >= 16 and self._relic_rect(W).contains(px, py):
            return "relic"
        if self._values is None:
            return None
        if self._c is not None:
            hl = self._header_layout(W)
            if hl["rect_c"].contains(px, py):
                return "C"
            if hl["rect_a"].contains(px, py):
                return "A"
            if hl["eco"] is not None and hl["eco"][2].contains(px, py) and not self._multi:
                return "eco"
        chip = self._tier_chip_rect(W)
        if chip is not None and chip.contains(px, py):
            return "tier"
        cx, cy, R = self._geometry(W, H)
        if R < 16:
            return None
        dx, dy = px - cx, py - cy
        dist = math.hypot(dx, dy)
        if dist < 2.0 or py < _TITLE_H - 4:
            return None
        if dist > R + _RING_GAP + _RING_W + 34:
            return None
        th = math.atan2(dy, dx)
        half = math.pi / N_SPOKES
        for i in _DISPLAY_IDX:
            d = (th - _spoke_angle(i) + math.pi) % (2 * math.pi) - math.pi
            if abs(d) <= half:
                name = _SPOKE_NAMES[i]
                if self._c is not None and (R + _RING_GAP - 3.0) <= dist <= (R + _RING_GAP + _RING_W + 3.0):
                    return _SPOKE_GROUP[name]      # the ring arc belongs to the C / A group
                return name
        return None

    def _hover_spokes(self) -> set:
        k = self._hover
        if k in _SPOKE_NAMES:
            return {k}
        if k in ("C", "A"):
            return {n for n in _SPOKE_NAMES if _SPOKE_GROUP[n] == k}
        return set()

    def _set_hover(self, key: Optional[str]) -> None:
        if key == self._hover:
            return
        self._hover = key
        if key is None:
            self.unsetCursor()
        else:
            self.setCursor(Qt.PointingHandCursor)
        self.update()

    @staticmethod
    def _ev_pos(e) -> QPointF:
        try:
            return e.position()
        except AttributeError:
            return QPointF(e.pos())

    def hover_tooltip(self, key: str) -> str:
        """Short tooltip for one element (same numbers as the popup)."""
        if key == "relic":
            return (f"RELIC-LCA: {_RELIC_FULLNAME}\nClick for a plain-language overview of the spider chart and of how "
                    "RELIC-LCA turns alignments into calls.")
        if key in _SPOKE_NAMES and self._multi:
            v = self._values[_SPOKE_NAMES.index(key)] if self._values else float("nan")
            return spoke_hover_text(None, None, key, value=v)
        if key in ("C", "A") and self._multi:
            return spoke_hover_text(None, None, key, value=self._c if key == "C" else self._a)
        return spoke_hover_text(self._panel, self._metrics, key, ctx=self._ctx)

    def popup_content(self, key: str) -> Optional[PopupContent]:
        """Structured popup content for ``key`` (None when nothing is loaded). Never raises on missing metrics."""
        if self._values is None:
            return None
        value = None
        if self._panel is None:
            if key in _SPOKE_NAMES:
                value = self._values[_SPOKE_NAMES.index(key)]
            elif key == "C":
                value = self._c
            elif key == "A":
                value = self._a
        return spoke_popup_content(self._panel, self._metrics, self._ctx, key, value=value)

    def open_relic_overview(self, global_pos=None):
        """Show (or raise) the RELIC overview window (W14); returns it. Needs no data: it explains the chart and the method."""
        from .relic_overview_window import RelicOverviewWindow
        # the loaded file's scheme (node field, else the run parameters, else legacy for older files);
        # with nothing loaded, describe the shipped default scheme (c6)
        if self._ctx is None and not self._metrics:
            from ..evidence_tier import DEFAULT_TIER_SCHEME
            scheme = DEFAULT_TIER_SCHEME
        else:
            scheme = node_tier_scheme(self._metrics, self._ctx)
        if self._overview is None:
            self._overview = RelicOverviewWindow(self.window(), tier_scheme=scheme)
            self._overview.spokeRequested.connect(self._open_spoke_from_overview)
        elif scheme != self._overview.tier_scheme():
            self._overview.set_tier_scheme(scheme)
        self._overview.show_near(self, global_pos)
        return self._overview

    def _open_spoke_from_overview(self, key: str) -> None:
        """A spoke / element link in the overview opens its popup (generic text when no taxon is loaded)."""
        c = self.popup_content(key)
        if c is None:
            c = spoke_popup_content(None, None, None, key, value=None)
        from .spoke_popup import SpokePopup
        if self._popup is None:
            self._popup = SpokePopup(self.window())
        self._popup.set_content(c)
        self._popup.show_near(self._overview if self._overview is not None else self)

    def open_popup(self, key: str, global_pos=None):
        """Show (or update) the non-modal explanation window for ``key``; returns the popup or None."""
        if key == "relic":
            return self.open_relic_overview(global_pos)
        c = self.popup_content(key)
        if c is None:
            return None
        from .spoke_popup import SpokePopup
        if self._popup is None:
            self._popup = SpokePopup(self.window())
        self._popup.set_content(c)
        self._popup.show_near(self, global_pos)
        return self._popup

    def _refresh_popup(self) -> None:
        pu = self._popup
        if pu is None or not pu.isVisible():
            return
        key = pu.content.key if pu.content is not None else None
        if self._values is None or key is None:
            pu.hide()
            return
        c = self.popup_content(key)
        if c is not None:
            pu.set_content(c)

    def fillet_tooltip_at(self, pos) -> str:
        """Tooltip text for the element under ``pos`` (used by the application tooltip manager, which would otherwise show
        the whole-chart ``toolTip()`` -- every spoke explained at once -- for a single hovered spoke)."""
        key = self.hit_test(pos)
        if key is not None:
            return self.hover_tooltip(key)
        return "RELIC spider chart: hover a spoke for its value and meaning; click it for details."

    def event(self, e) -> bool:
        if e.type() == QEvent.ToolTip:
            key = self.hit_test(e.pos())
            if key is not None:
                from qtpy.QtWidgets import QToolTip as _QT
                _QT.showText(e.globalPos(), self.hover_tooltip(key), self)
                return True
        return super().event(e)

    def mouseMoveEvent(self, e) -> None:
        self._set_hover(self.hit_test(self._ev_pos(e)))
        super().mouseMoveEvent(e)

    def leaveEvent(self, e) -> None:
        self._set_hover(None)
        super().leaveEvent(e)

    def mousePressEvent(self, e) -> None:
        if e.button() == Qt.LeftButton:
            self._press_key = self.hit_test(self._ev_pos(e))
        super().mousePressEvent(e)

    def mouseReleaseEvent(self, e) -> None:
        if e.button() == Qt.LeftButton and self._press_key is not None:
            key = self.hit_test(self._ev_pos(e))
            if key == self._press_key:
                try:
                    gp = e.globalPosition().toPoint()
                except AttributeError:
                    gp = e.globalPos()
                self.open_popup(key, gp)
        self._press_key = None
        super().mouseReleaseEvent(e)

    # ── painting ──────────────────────────────────────────────────────────────

    def paintEvent(self, _event) -> None:
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        self._paint(p, self.rect())
        p.end()

    # -- header ---------------------------------------------------------------
    def _paint_relic_link(self, p: QPainter, rect: QRectF, y_base: float) -> None:
        """Link affordance for the word RELIC (W14): a faint dotted underline always, an outline when hovered."""
        hot = self._hover == "relic"
        p.save()
        p.setBrush(Qt.NoBrush)
        if hot:
            p.setPen(QPen(_HOVER_OUTLINE, 1.2))
            p.drawRoundedRect(rect, 3, 3)
        else:
            p.setPen(QPen(_C_DIM, 1.0, Qt.DotLine))
            p.drawLine(QPointF(rect.left() + 2, y_base + 3.5), QPointF(rect.right() - 2, y_base + 3.5))
        p.restore()

    def _paint_header(self, p: QPainter, W: int) -> None:
        """3-line header, every line fitted to the widget width: line 1 'RELIC C 0.98 A 0.91
        [basis]' with zone-coloured underlines under the numbers (never truncated); line 2 the
        neutral eco badge (+ basis when it did not fit on line 1); line 3 notes."""
        hl = self._header_layout(W)
        fb, fs, fsm = hl["fb"], hl["fs"], hl["fsm"]
        Y1, basis_on_1 = hl["Y1"], hl["basis_on_1"]
        x = 4.0
        p.setFont(fb)
        p.setPen(_C_TEXT)
        p.drawText(QPointF(x, Y1), "RELIC")
        self._paint_relic_link(p, hl["rect_relic"], Y1)
        for txt, w, score, xx in ((self._c_text, hl["w_c"], self._c, hl["x_c"]),
                                  (self._a_text, hl["w_a"], self._a, hl["x_a"])):
            p.setFont(fb)
            p.setPen(_C_TEXT)
            p.drawText(QPointF(xx, Y1), hl["c_draw"] if txt.startswith("C") else txt)
            na = _is_na(score)
            partial = self._c_partial and txt.startswith("C")
            hot = self._hover == ("C" if txt.startswith("C") else "A")
            if na:
                p.setPen(QPen(_C_NA, 1.2, Qt.DashLine))
            elif partial:      # Coverage N/A: C rests on fewer spokes -> dashed, not a confident solid
                p.setPen(QPen(_zone_solid(score), 3.0, Qt.DashLine, Qt.FlatCap))
            else:
                p.setPen(QPen(_zone_solid(score), 3.0, Qt.SolidLine, Qt.FlatCap))
            p.drawLine(QPointF(xx, Y1 + 3.5), QPointF(xx + w, Y1 + 3.5))
            if hot:      # hovered header number: outlined hit zone
                p.setPen(QPen(_HOVER_OUTLINE, 1.2))
                p.setBrush(Qt.NoBrush)
                p.drawRoundedRect(hl["rect_c"] if txt.startswith("C") else hl["rect_a"], 3, 3)
        if basis_on_1:
            p.setFont(fs)
            p.setPen(_C_DIM)
            p.drawText(QPointF(hl["x_basis"], Y1), self._basis_short)
        # line 2: eco badge (+ basis fallback)
        y2 = hl["y2"]
        x2 = 4.0
        if self._basis_short and not basis_on_1:
            p.setFont(fs)
            p.setPen(_C_DIM)
            p.drawText(QPointF(x2, y2), self._basis_short)
        if hl["eco"] is not None:
            txt, tw, erect = hl["eco"]
            col = _C_ECO_AMBER if self._eco_state == "implausible" else _C_ECO
            p.setFont(fs)
            ls = Qt.DotLine if self._eco_state in ("not_provided", "no_record", "not_checked") else Qt.SolidLine
            hot = self._hover == "eco"
            p.setPen(QPen(_HOVER_OUTLINE if hot else col, 1.4 if hot else 0.8, Qt.SolidLine if hot else ls))
            p.setBrush(Qt.NoBrush)
            p.drawRoundedRect(erect, 4, 4)
            p.setPen(_C_TEXT if hot else col)
            p.drawText(QPointF(erect.x() + 4, y2), txt)
        # line 3: A-component notes / selection note
        if self._basis_text:
            p.setFont(fs)
            p.setPen(_C_DIM)
            txt = self._basis_text
            while fsm.horizontalAdvance(txt) > W - 8 and len(txt) > 6:
                txt = txt[:-2].rstrip() + "…"
            p.drawText(QPointF(4, 40), txt)

    def _paint(self, p: QPainter, rect) -> None:
        W, H = rect.width(), rect.height()
        TITLE_H, RING_W, RING_GAP = _TITLE_H, _RING_W, _RING_GAP
        cx, cy, R = self._geometry(W, H)
        if R < 16:
            return
        hot_spokes = self._hover_spokes()

        # ── background ───────────────────────────────────────────────────────
        p.fillRect(rect, _C_BG)

        # ── header ───────────────────────────────────────────────────────────
        if self._c is not None:
            self._paint_header(p, W)
        else:
            p.setFont(QFont("Segoe UI", 7, QFont.Bold))
            p.setPen(_C_TITLE)
            p.drawText(QPointF(4, 11), "RELIC-LCA")
            self._paint_relic_link(p, self._relic_rect(W), 11)

        p.setClipRect(QRectF(0, TITLE_H - 2, W, max(0, H - TITLE_H + 2)))

        # ── per-spoke coloured wedge backgrounds ─────────────────────────────
        half_step = math.pi / N_SPOKES          # half inter-spoke angle
        arc_steps  = 7                           # polygon approximation of arc
        p.setPen(Qt.NoPen)

        vals = self._values if self._values else [0.0] * N_SPOKES
        for i, v in enumerate(vals):
            if not self._values:
                break      # W33: empty state draws only the web + labels (it used to fill seven red 0.0 wedges)
            wr = R                                   # wedge radius
            if _is_na(v):
                # Genuinely missing: dashed outlined ghost wedge at full height.
                gp = QPen(_C_NA, 0.9, Qt.DashLine)
                p.setPen(gp)
                p.setBrush(Qt.NoBrush)
                wr = R * _WEDGE_NA_GHOST_FRAC
            elif i == 0 and self._muted:
                # Damage measured but NOT judged (no damaged reference / inconclusive):
                # desaturated grey, hatched, TRUE length (0% -> a sliver at the base).
                p.setPen(Qt.NoPen)
                mc = QColor(_C_NA)
                mc.setAlpha(170)
                p.setBrush(QBrush(mc, Qt.BDiagPattern))
                wr = R * max(_WEDGE_MIN_FRAC, v)
            else:
                p.setPen(Qt.NoPen)
                p.setBrush(QBrush(_zone_fill(v)))
            a_c   = _spoke_angle(i)
            a_lo  = a_c - half_step
            a_hi  = a_c + half_step
            poly  = QPolygonF()
            poly.append(QPointF(cx, cy))
            for step in range(arc_steps + 1):
                a = a_lo + (a_hi - a_lo) * step / arc_steps
                poly.append(QPointF(cx + wr * math.cos(a), cy + wr * math.sin(a)))
            p.drawPolygon(poly)
            if hot_spokes and _SPOKE_NAMES[i] not in hot_spokes:
                # hover: dim every wedge that is not part of the highlighted spoke / group
                full = QPolygonF()
                full.append(QPointF(cx, cy))
                for step in range(arc_steps + 1):
                    a = a_lo + (a_hi - a_lo) * step / arc_steps
                    full.append(QPointF(cx + R * math.cos(a), cy + R * math.sin(a)))
                p.setPen(Qt.NoPen)
                p.setBrush(QBrush(_HOVER_DIM))
                p.drawPolygon(full)
            if i == 0 and self._muted and not _is_na(v):
                # faint full-height outline so the empty remainder of the spoke is visible
                p.setPen(QPen(_C_NA, 0.6, Qt.DotLine))
                p.setBrush(Qt.NoBrush)
                full = QPolygonF()
                full.append(QPointF(cx, cy))
                for step in range(arc_steps + 1):
                    a = a_lo + (a_hi - a_lo) * step / arc_steps
                    full.append(QPointF(cx + R * math.cos(a), cy + R * math.sin(a)))
                p.drawPolygon(full)
            p.setPen(Qt.NoPen)

        # ── web grid rings at zone boundaries ────────────────────────────────
        gc = _GRID_LINE                        # semi-opaque line in the page's ink: clear over the wedges
        p.setPen(QPen(gc, 0.9, Qt.SolidLine))
        p.setBrush(Qt.NoBrush)
        for frac in _RINGS:
            p.drawPolygon(_ring_polygon(cx, cy, frac * R))

        # ── spoke lines ───────────────────────────────────────────────────────
        p.setPen(QPen(_C_SPOKE, 0.8))
        for i in range(N_SPOKES):
            ax, ay = _spoke_xy(cx, cy, R, i)
            p.drawLine(QPointF(cx, cy), QPointF(ax, ay))

        # ── hovered spoke / group: bright outline + glow around its sector(s) ──
        for i in range(N_SPOKES):
            if _SPOKE_NAMES[i] not in hot_spokes:
                continue
            a_c = _spoke_angle(i)
            sector = QPolygonF()
            sector.append(QPointF(cx, cy))
            for step in range(arc_steps + 1):
                a = a_c - half_step + 2 * half_step * step / arc_steps
                sector.append(QPointF(cx + R * math.cos(a), cy + R * math.sin(a)))
            p.setBrush(Qt.NoBrush)
            p.setPen(QPen(_HOVER_GLOW, 4.5, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
            p.drawPolygon(sector)
            p.setPen(QPen(_HOVER_OUTLINE, 1.6, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
            p.drawPolygon(sector)

        # ── split ring: A arc over Damage + Blank ctrl, C arc over the other five ──
        if self._c is not None:
            self._paint_split_ring(p, cx, cy, R + RING_GAP, RING_W)

        # ── data polygon ─────────────────────────────────────────────────────
        if self._values:
            # Pass a real None tier straight through (multi-selection): `or 0`
            # would coerce it into tier 0 = rejected/red.
            base_col = _TIER_PALETTE.get(self._tier, _DEFAULT_FILL)
            fill_col = QColor(base_col); fill_col.setAlpha(28)
            edge_col = QColor(base_col); edge_col.setAlpha(200)

            poly = QPolygonF()
            for i in _DISPLAY_IDX:
                v = self._values[i]
                r_v = _spoke_radius_frac(v) * R
                ax, ay = _spoke_xy(cx, cy, r_v, i)
                poly.append(QPointF(ax, ay))
            poly.append(poly[0])

            p.setBrush(QBrush(fill_col))
            p.setPen(QPen(edge_col, 1.5))
            p.drawPolygon(poly)

            # tip dots — each coloured by its own zone
            p.setPen(Qt.NoPen)
            for i, v in enumerate(self._values):
                r_v = _spoke_radius_frac(v) * R
                ax, ay = _spoke_xy(cx, cy, r_v, i)
                if _is_na(v):
                    continue       # no value -> no tip dot (the dashed ghost wedge + "N/A" is the marker)
                p.setBrush(QBrush(_C_NA if (i == 0 and self._muted) else _zone_solid(v)))
                p.drawEllipse(QPointF(ax, ay), 3.0, 3.0)

            # library damage tick: short light arc across the Damage wedge
            if self._lib_tick is not None and not _is_na(vals[0]):
                lr = _spoke_radius_frac(self._lib_tick) * R
                a0 = _spoke_angle(0)
                p.setPen(QPen(_C_LIBTICK, 1.8))
                pts = [QPointF(cx + lr * math.cos(a0 + d), cy + lr * math.sin(a0 + d))
                       for d in (-0.80 * half_step + 1.6 * half_step * k / 10 for k in range(11))]
                for k in range(len(pts) - 1):
                    p.drawLine(pts[k], pts[k + 1])

            # "N/A" markers on unmeasurable spokes
            pt = _chart_pt(R)
            p.setFont(_qf(pt, True))
            p.setPen(_C_NA)
            nfm = QFontMetrics(_qf(pt, True))
            rfont = _qf(pt)
            rfm = QFontMetrics(rfont)
            for i, v in enumerate(self._values):
                if _is_na(v):
                    ax, ay = _spoke_xy(cx, cy, 0.5 * R, i)
                    tw = nfm.horizontalAdvance("N/A")
                    p.setFont(_qf(pt, True))
                    p.drawText(QPointF(ax - tw / 2, ay + nfm.ascent() / 2 - 1), "N/A")
                    reason = self._na_reasons.get(_SPOKE_NAMES[i], "")
                    di_ = _DISPLAY_IDX.index(i)
                    nb_na = any(_is_na(self._values[_DISPLAY_IDX[(di_ + d) % N_SPOKES]]) for d in (-1, 1))
                    if reason and R >= 45 and not nb_na:   # adjacent N/A spokes: reason in the tooltip only
                        # N/A reason on the face, shortened to fit the wedge; HIDDEN (tooltip only)
                        # when even a shortened version would be cut to < 60% of the text, since the
                        # font may not go below MIN_PT.
                        p.setFont(rfont)
                        short = reason
                        while rfm.horizontalAdvance(short) > 0.95 * R and len(short) > 5:
                            short = short[:-2].rstrip() + "…"
                        if rfm.horizontalAdvance(short) <= 0.95 * R and len(short) >= 0.6 * len(reason):
                            rw = rfm.horizontalAdvance(short)
                            p.drawText(QPointF(ax - rw / 2, ay + nfm.ascent() / 2 + rfm.ascent() - 0.5), short)
            # Bold value labels with a dark halo inside each measured wedge (as in the PDF)
            if self._labels and not self._multi and R >= _VALUE_LABEL_MIN_R:
                self._paint_value_labels(p, cx, cy, R)

        # ── spoke labels ─────────────────────────────────────────────────────
        font = _qf(_chart_pt(R))
        font_hot = _qf(_chart_pt(R), True)
        LPAD = _LPAD   # clear of the split ring
        for i, (name, short, _tip) in enumerate(_SPOKES):
            # all seven spoke names: same regular weight and colour (equal prominence); the
            # hovered one is bold (hover highlight)
            f = font_hot if name in hot_spokes else font
            p.setFont(f)
            fm = QFontMetrics(f)
            lx, ly = _spoke_xy(cx, cy, R + LPAD, i)
            lbl = name
            tw  = fm.horizontalAdvance(lbl)
            lx += math.cos(_spoke_angle(i)) * tw / 2   # push side labels fully outside the ring
            tx  = max(1, min(lx - tw / 2, W - tw - 1))
            ty  = ly + fm.ascent() / 2
            ty  = max(fm.ascent() + TITLE_H + 1, min(ty, H - 2))
            if name in hot_spokes:
                # W33: the hovered label is drawn LAST-ON-TOP with a page-coloured halo and the theme's
                # high-contrast ink, so it stays legible on every theme (it used to be white = invisible on a
                # light page, and could lose out to the dim overlay)
                from qtpy.QtGui import QPainterPath
                path = QPainterPath()
                path.addText(QPointF(tx, ty), f, lbl)
                p.setPen(QPen(_C_BG, 3.2, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
                p.setBrush(Qt.NoBrush)
                p.drawPath(path)
                p.setPen(Qt.NoPen)
                hot_ink = QColor(_HOVER_OUTLINE)
                hot_ink.setAlpha(255)
                p.setBrush(QBrush(hot_ink))
                p.drawPath(path)
                p.setBrush(Qt.NoBrush)
            else:
                p.setPen(_C_TEXT)
                p.drawText(QPointF(tx, ty), lbl)

        # ── tier chip (upper right, opposite the C/A numbers; never over the spokes) ──
        chip = self._tier_chip_rect(W)
        if chip is not None:
            self._paint_tier_chip(p, chip)

        # ── multi-selection label ─────────────────────────────────────────────
        if self._multi and self._label:
            lf  = QFont("Segoe UI", 7)
            p.setFont(lf)
            p.setPen(_C_DIM)
            lfm = QFontMetrics(lf)
            lw  = lfm.horizontalAdvance(self._label)
            p.drawText(QPointF(cx - lw / 2, cy + lfm.ascent() / 2 - 2), self._label)

        p.setClipping(False)

        # ── empty state ──────────────────────────────────────────────────────
        if not self._values:
            ef  = QFont("Segoe UI", 8)
            p.setFont(ef)
            p.setPen(_C_DIM)
            msg = "Select a taxon to view authenticity spider"
            efm = QFontMetrics(ef)
            mw  = efm.horizontalAdvance(msg)
            p.drawText(QPointF(cx - mw / 2, cy + efm.ascent() / 2), msg)

    def _paint_tier_chip(self, p: QPainter, chip: QRectF) -> None:
        """Evidence-tier chip: the shared tier symbol (black outline + tier fill) beside 'T#', and the lines-met
        count 'n/N' under it (a support count, not 'authenticity'). Drawn in the header, clear of the spokes."""
        p.save()
        p.setClipping(False)
        bf = QFont("Segoe UI", 9, QFont.Bold)
        bfm = QFontMetrics(bf)
        txt = f"T{self._tier}"
        row1 = 12.0 + 4.0 + bfm.horizontalAdvance(txt)
        x0 = chip.center().x() - row1 / 2.0
        yc = chip.top() + 9.0
        paint_tier_symbol(p, x0 + 6.0, yc, 12.0, int(self._tier))
        p.setFont(bf)
        p.setPen(_C_TEXT)
        p.drawText(QPointF(x0 + 16.0, yc + bfm.ascent() / 2.0 - 1.0), txt)
        if self._metrics is not None:
            sf = QFont("Segoe UI", MIN_PT)
            sfm = QFontMetrics(sf)
            st = tier_fraction_text(self._metrics, self._ctx)   # n/N (c5/c6: assessable lines; legacy: n/7)
            p.setFont(sf)
            p.setPen(_C_DIM)
            p.drawText(QPointF(chip.center().x() - sfm.horizontalAdvance(st) / 2.0, chip.top() + 24.0), st)
        if self._hover == "tier":
            p.setBrush(Qt.NoBrush)
            p.setPen(QPen(_HOVER_OUTLINE, 1.4))
            p.drawRoundedRect(chip, 4, 4)
        p.restore()

    def _paint_split_ring(self, p: QPainter, cx: float, cy: float, rr: float, width: float) -> None:
        """A arc over the Damage + Blank ctrl sector, C arc over the rest, 8 degree gaps, grey
        boundary ticks, a background-coloured under-stroke; N/A = dashed grey at 0.6 width."""
        gap = _GROUP_GAP_DEG["gui"]
        a0, a1 = _a_sector_deg()                 # clockwise from north
        rect = QRectF(cx - rr, cy - rr, 2 * rr, 2 * rr)

        def arc(t0: float, t1: float, score: Optional[float], partial: bool = False, hot: bool = False) -> None:
            start16, span16 = int((90.0 - t0) * 16), int(-(t1 - t0) * 16)
            na = score is None or _is_na(score)
            if hot:      # hovered group: glow under the arc
                p.setPen(QPen(_HOVER_GLOW, width + 5.0, Qt.SolidLine, Qt.FlatCap))
                p.drawArc(rect, start16, span16)
            if not na:
                p.setPen(QPen(_C_UNDER_BG, width + 2.0, Qt.SolidLine, Qt.FlatCap))
                p.drawArc(rect, start16, span16)
            if na:
                p.setPen(QPen(_C_NA, width * 0.6, Qt.DashLine, Qt.FlatCap))
            else:
                p.setPen(QPen(_zone_solid(score), width, Qt.DashLine if partial else Qt.SolidLine, Qt.FlatCap))
            p.drawArc(rect, start16, span16)

        p.setBrush(Qt.NoBrush)
        arc(a0 + gap / 2, a1 - gap / 2, self._a, hot=self._hover == "A")
        arc(a1 + gap / 2, 360 + a0 - gap / 2, self._c, partial=self._c_partial, hot=self._hover == "C")
        p.setPen(QPen(QColor("#8A97A6"), 1.0))
        for b in (a0, a1):
            th = -math.pi / 2 + math.radians(b)
            p.drawLine(QPointF(cx + (rr - 5) * math.cos(th), cy + (rr - 5) * math.sin(th)),
                       QPointF(cx + (rr + 6) * math.cos(th), cy + (rr + 6) * math.sin(th)))

    def _paint_value_labels(self, p: QPainter, cx: float, cy: float, R: float) -> None:
        from qtpy.QtGui import QPainterPath
        f = _qf(_chart_pt(R), True)
        fm = QFontMetrics(f)
        for i, v in enumerate(self._values):
            if _is_na(v) or i >= len(self._labels):
                continue
            lbl = self._labels[i]
            if i == 0 and self._muted:
                lbl = lbl.replace(" (not scored)", "").replace(" (not judged)", "").replace(" (inconclusive)", "")
            ax, ay = _spoke_xy(cx, cy, 0.64 * R, i)
            tw = fm.horizontalAdvance(lbl)
            path = QPainterPath()
            path.addText(QPointF(ax - tw / 2, ay + fm.ascent() / 2 - 1), f, lbl)
            p.setPen(QPen(_C_BG, 2.4, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
            p.setBrush(Qt.NoBrush)
            p.drawPath(path)
            p.setPen(Qt.NoPen)
            p.setBrush(QBrush(_C_DIM if (i == 0 and self._muted) else _C_TEXT))
            p.drawPath(path)


# ── helper functions ──────────────────────────────────────────────────────────

def _spoke_angle(i: int) -> float:
    """Screen angle (radians, y down, clockwise) of the spoke with DATA index i, using the
    display order (Damage and Blank ctrl straddle 12 o'clock): authenticity_spokes.spoke_angle_deg."""
    return -math.pi / 2 + math.radians(_spoke_angle_deg(_SPOKE_NAMES[i]))


def _spoke_xy(cx: float, cy: float, r: float, i: int) -> Tuple[float, float]:
    a = _spoke_angle(i)
    return cx + r * math.cos(a), cy + r * math.sin(a)


def _ring_polygon(cx: float, cy: float, r: float) -> QPolygonF:
    poly = QPolygonF()
    for i in _DISPLAY_IDX:
        ax, ay = _spoke_xy(cx, cy, r, i)
        poly.append(QPointF(ax, ay))
    poly.append(poly[0])
    return poly
