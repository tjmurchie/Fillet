"""SpiderGraphWidget — QPainter radar / spider chart for RELIC-LCA authenticity.

Read Evidence-weighted Likelihoods for Inferred Classification (RELIC-LCA).

Renders 7 authenticity-evidence spokes for the currently selected taxon.
All values normalised to [0, 1].  A FULLY expanded chart = perfect evidence;
small spokes = caution for that metric.  Each spoke wedge is independently
coloured by its zone (green / amber / red), and spoke length encodes the value.
TAC (Total Authenticity Composite) — the mean of the 6 non-Composite spokes
(Composite is itself a blend of several of the others, so it's excluded from
TAC's own average to avoid double-counting -- see authenticity_spokes.py) —
is displayed and coloured by its own zone.
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Tuple

try:
    from qtpy.QtWidgets import QWidget, QSizePolicy, QToolTip
    from qtpy.QtGui import (
        QPainter, QPen, QBrush, QColor, QFont, QPolygonF, QFontMetrics,
    )
    from qtpy.QtCore import Qt, QPointF, QSize, QRectF
except ImportError:
    raise

# ── palette ───────────────────────────────────────────────────────────────────

_C_BG    = QColor("#131a28")
_C_GRID  = QColor("#2c3a4a")
_C_SPOKE = QColor("#3d5570")
_C_TEXT  = QColor("#e6edf3")
_C_DIM   = QColor("#7890a0")
_C_TITLE = QColor("#5588aa")

# Zone thresholds (spoke fraction)
_ZONE_GREEN_THR = 0.67   # above this = green zone
_ZONE_AMBER_THR = 0.33   # above this, below green = amber zone
                          # below amber = red zone

_TIER_PALETTE: Dict[int, QColor] = {
    1: QColor("#1a9850"),   # Tier 1 — Fillet green
    2: QColor("#3498e0"),   # Tier 2 — blue
    3: QColor("#c8a010"),   # Tier 3 — amber
    4: QColor("#e08028"),   # Tier 4 — orange
    5: QColor("#e03838"),   # Tier 5 — red
    0: QColor("#555555"),   # Tier 0 — grey (no evidence)
}
_DEFAULT_FILL = QColor("#1a9850")

_RELIC_FULLNAME = "Read Evidence-weighted Likelihoods for Inferred Classification"


def _zone_fill(v: float) -> QColor:
    """Semi-transparent wedge fill colour for a spoke value."""
    if v >= _ZONE_GREEN_THR:
        return QColor(46, 204, 113, 48)
    if v >= _ZONE_AMBER_THR:
        return QColor(224, 160, 40, 58)
    return QColor(224, 56, 56, 68)


def _zone_solid(v: float) -> QColor:
    """Fully-opaque zone colour (tip dots, TAC text)."""
    if v >= _ZONE_GREEN_THR:
        return QColor(46, 204, 113)
    if v >= _ZONE_AMBER_THR:
        return QColor(224, 160, 40)
    return QColor(224, 56, 56)


# ── spoke definitions ─────────────────────────────────────────────────────────
# (name, short_label, tooltip)

_SPOKES: List[Tuple[str, str, str]] = [
    (
        "Damage", "Dmg",
        "aDNA deamination damage — terminal C→T and G→A misincorporation.\n"
        "Uses terminus_ct_5p (5-position-average C→T rate at 5′ terminus) when\n"
        "available in the classification metrics (all files classified by Fillet v0.9+).\n"
        "For older files, falls back to the mean per-read deamination score.\n\n"
        "Terminus C→T norms (5-pos avg): <2% → red, 2–5% → amber, 5%+ → green.\n"
        "  (≈ pos-1 values: <3%, 3–8%, 8%+; i.e. '8% deaminated' = amber/green)\n"
        "Mean score fallback norms: <1.6% → red, 1.6–3.3% → amber, 3.3%+ → green.\n"
        "Higher is stronger evidence of authentic ancient DNA.\n"
        "Load the Damage panel to see full per-position C→T and G→A plots."
    ),
    (
        "Coverage", "Cov",
        "Merged coverage-shape score (mean of 4 sub-signals, each catching a\n"
        "distinct failure mode a stacking false positive can slip through):\n"
        "  • Breadth — fraction of reference length covered by ≥1 read\n"
        "  • Windows — distinct 50 bp genomic windows covered (log scale,\n"
        "    5+ windows = green; stacked FPs concentrate in 1–2)\n"
        "  • Evenness (1 − coverage_gini) — is DEPTH within the covered region\n"
        "    spread out, or piled on one spot?\n"
        "  • Non-stacking (1 − stack_concentration) — is one reference\n"
        "    dominating all others?\n"
        "Genuine taxa score well on all four simultaneously; stacked FPs at a\n"
        "conserved locus fail all four simultaneously.\n"
        "Higher = broader, more even coverage across the genome."
    ),
    (
        "Posterior", "Post",
        "RELIC-LCA posterior probability of the taxonomic assignment.\n"
        "The EM classifier estimates how uniquely the reads support this clade\n"
        "vs. all competing taxa (0 = highly ambiguous, 1 = unambiguous).\n"
        "Higher = assignment is more confident."
    ),
    (
        "Reads", "Rds",
        "Read support: log₁₀(direct_weighted_reads+1) / log₁₀(10 000), capped at 1.\n"
        "Uses posterior-weighted read counts from the EM classifier.\n"
        "A log scale so both low-abundance taxa and abundant taxa are visible.\n"
        "1000 reads ≈ 0.75; 10 000 reads ≈ 1.0.\n"
        "Higher = more reads support this classification."
    ),
    (
        "Blank ctrl", "Blk",
        "Contamination control score: 1 − blank_fraction.\n"
        "blank_fraction = negative-control reads / (sample + negative-control reads).\n"
        "A high blank_fraction suggests the taxon originates from lab contamination.\n"
        "Shows 1.0 (max) when no negative controls are present in the merged DB.\n"
        "Higher = less blank-control signal = less likely to be a contaminant."
    ),
    (
        "Composite", "Comp",
        "RELIC-LCA composite authenticity score (composite_authenticity, 0–1).\n"
        "Combines breadth (29-44%, dominant -- rises when damage weight is low),\n"
        "read support (18%), coverage uniformity (Gini, 20%), damage (0-15%, scaled\n"
        "by kingdom-specific damage_weight), global stacking excess score (6%),\n"
        "per-reference SES (5%), posterior (4%), and reference coverage windows (3%).\n"
        "Breadth/reads/damage are the strongest discriminants (Phase 2 calibration,\n"
        "AUROC 0.71); posterior and windows are the weakest -- posterior in particular\n"
        "is often INVERSELY correlated with genuineness for single-locus stacking FPs\n"
        "(high posterior + low Gini/SES is the classic conserved-locus false-positive\n"
        "signature this composite exists to catch).\n"
        "Normalised: raw score / 0.8 → amber zone is typical for genuine taxa;\n"
        "green (>0.54) = strong evidence; red (<0.27) = investigate further.\n"
        "Higher = more likely a genuine ancient detection.\n"
        "NOTE: Composite is a blend of several of the OTHER spokes here (most of\n"
        "Coverage, plus Reads/Damage/Posterior) plus a global stacking excess\n"
        "score not shown separately -- not an independent axis. TAC below\n"
        "excludes this spoke from its own average for exactly that reason\n"
        "(see authenticity_spokes.py)."
    ),
    (
        "Identity", "Idn",
        "Mean percent identity (best_pident) across every read that reaches\n"
        "this node -- pure sequence-similarity evidence, independent of\n"
        "coverage/breadth/damage/posterior.\n"
        "Norms: 85% → red floor, 95% → green-zone boundary, 100% → full.\n"
        "Calibrated against confirmed spurious cross-mapping hits (cluster at\n"
        "92-96% identity) vs. genuine TPs (typically ≥92-98%).\n"
        "Higher = stronger sequence-level support for this exact assignment."
    ),
]
N_SPOKES = len(_SPOKES)

# Grid ring fractions (drawn as context lines at zone boundaries)
_RINGS = [_ZONE_AMBER_THR, _ZONE_GREEN_THR, 1.00]


# ── normalisation ─────────────────────────────────────────────────────────────
# The actual [0,1] spoke normalisation lives in authenticity_spokes.py (no Qt
# dependency) so damage_plots.py's static authentication panel can reuse the
# exact same formulas without pulling in qtpy. Re-exported here so existing
# callers of gui.spider_widget.metrics_to_values are unaffected.
from ..authenticity_spokes import metrics_to_values, tac_from_spoke_values  # noqa: E402


# ── main widget ───────────────────────────────────────────────────────────────

class SpiderGraphWidget(QWidget):
    """Radar / spider chart for RELIC-LCA authenticity metrics.

    Each spoke wedge is independently coloured green / amber / red based on
    that metric's zone, and spoke length encodes the normalised value.
    TAC (Total Authenticity Composite) — mean of the 6 non-Composite spokes —
    is shown below the title.

    Use ``set_node(metrics)`` for a single taxon or
    ``set_nodes(list_of_metrics)`` for multi-selection (plots an average).
    Call ``clear()`` to reset to the empty / placeholder state.
    """

    def __init__(self, parent=None):
        super().__init__(parent)
        self._values: Optional[List[float]] = None
        self._tier: Optional[int]           = None
        self._label: str                    = ""
        self._multi: bool                   = False
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.setMinimumHeight(175)
        self.setMaximumHeight(220)
        self._build_tooltips()

    def _build_tooltips(self) -> None:
        lines = [
            f"RELIC-LCA — {_RELIC_FULLNAME}",
            "",
            "Each spoke wedge is coloured by its zone (green = good, amber = borderline, red = caution).",
            "Spoke length encodes the normalised value — a tiny blip means very low support.",
            "",
            "TAC (Total Authenticity Composite): mean of the 6 non-Composite spoke",
            "values (Composite is a blend of several of the others, so it's excluded",
            "from TAC's own average to avoid double-counting them).",
            "  TAC ≥ 0.67 = green (strong overall evidence)",
            "  TAC 0.33–0.67 = amber (borderline)",
            "  TAC < 0.33 = red (weak evidence — treat with caution)",
            "",
            "Authenticity spokes (larger = better evidence):",
            "",
        ]
        for name, _, tip in _SPOKES:
            lines.append(f"  ▸ {name}:")
            for ln in tip.splitlines():
                lines.append(f"      {ln}")
            lines.append("")
        lines.append("Zone rings:  inner red boundary = 0.33  |  outer green boundary = 0.67")
        self.setToolTip("\n".join(lines))

    # ── public API ────────────────────────────────────────────────────────────

    def set_node(self, metrics: dict, label: str = "", terminus_ct: float = None) -> None:
        self._values = metrics_to_values(metrics, terminus_ct=terminus_ct)
        self._tier   = (metrics or {}).get("authenticity_tier")
        if self._tier is None:
            by_s = (metrics or {}).get("by_sample") or {}
            tier_vals = [int(sm.get("authenticity_tier")) for sm in by_s.values()
                         if (sm or {}).get("authenticity_tier") is not None]
            self._tier = min(tier_vals) if tier_vals else None
        self._label  = label
        self._multi  = False
        self.repaint()

    def set_nodes(self, metrics_list: List[dict]) -> None:
        if not metrics_list:
            self.clear()
            return
        all_v = [metrics_to_values(m or {}) for m in metrics_list]
        n = len(all_v)
        self._values = [sum(v[i] for v in all_v) / n for i in range(N_SPOKES)]
        self._tier   = None
        self._label  = f"{n} taxa · avg"
        self._multi  = True
        self.repaint()

    def clear(self) -> None:
        self._values = None
        self._tier   = None
        self._label  = ""
        self._multi  = False
        self.repaint()

    # ── painting ──────────────────────────────────────────────────────────────

    def paintEvent(self, _event) -> None:
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        self._paint(p, self.rect())
        p.end()

    def _paint(self, p: QPainter, rect) -> None:
        W, H = rect.width(), rect.height()
        MARGIN  = 34   # space for spoke labels
        TITLE_H = 26   # two header lines: "RELIC-LCA" + "TAC = ..."
        cx = W / 2.0
        cy = (H + TITLE_H) / 2.0
        R  = min(W / 2.0 - MARGIN, (H - TITLE_H) / 2.0 - MARGIN)
        if R < 16:
            return

        # ── background ───────────────────────────────────────────────────────
        p.fillRect(rect, _C_BG)

        # ── header lines ─────────────────────────────────────────────────────
        tf = QFont("Segoe UI", 7, QFont.Bold)
        p.setFont(tf)
        p.setPen(_C_TITLE)
        p.drawText(QPointF(4, 11), "RELIC-LCA")

        if self._values:
            tac = tac_from_spoke_values(self._values)
            tac_col = _zone_solid(tac)
            p.setFont(QFont("Segoe UI", 7))
            p.setPen(tac_col)
            p.drawText(QPointF(4, 23), f"TAC = {tac:.2f}")

        # ── per-spoke coloured wedge backgrounds ─────────────────────────────
        # Each wedge spans the sector "belonging" to spoke i.
        # Width = 2π / N_SPOKES, centred on spoke i's angle.
        half_step = math.pi / N_SPOKES          # half inter-spoke angle
        arc_steps  = 7                           # polygon approximation of arc
        p.setPen(Qt.NoPen)

        vals = self._values if self._values else [0.0] * N_SPOKES
        for i, v in enumerate(vals):
            p.setBrush(QBrush(_zone_fill(v)))
            a_c   = _spoke_angle(i)
            a_lo  = a_c - half_step
            a_hi  = a_c + half_step
            poly  = QPolygonF()
            poly.append(QPointF(cx, cy))
            for step in range(arc_steps + 1):
                a = a_lo + (a_hi - a_lo) * step / arc_steps
                poly.append(QPointF(cx + R * math.cos(a), cy + R * math.sin(a)))
            p.drawPolygon(poly)

        # ── web grid rings at zone boundaries ────────────────────────────────
        p.setPen(QPen(_C_GRID, 0.7, Qt.SolidLine))
        p.setBrush(Qt.NoBrush)
        for frac in _RINGS:
            p.drawPolygon(_ring_polygon(cx, cy, frac * R))

        # ── spoke lines ───────────────────────────────────────────────────────
        p.setPen(QPen(_C_SPOKE, 0.8))
        for i in range(N_SPOKES):
            ax, ay = _spoke_xy(cx, cy, R, i)
            p.drawLine(QPointF(cx, cy), QPointF(ax, ay))

        # ── data polygon ─────────────────────────────────────────────────────
        if self._values:
            tier     = self._tier or 0
            base_col = _TIER_PALETTE.get(tier, _DEFAULT_FILL)
            fill_col = QColor(base_col); fill_col.setAlpha(28)
            edge_col = QColor(base_col); edge_col.setAlpha(200)

            poly = QPolygonF()
            for i, v in enumerate(self._values):
                r_v = max(0.025, v) * R
                ax, ay = _spoke_xy(cx, cy, r_v, i)
                poly.append(QPointF(ax, ay))
            poly.append(poly[0])

            p.setBrush(QBrush(fill_col))
            p.setPen(QPen(edge_col, 1.5))
            p.drawPolygon(poly)

            # tip dots — each coloured by its own zone
            p.setPen(Qt.NoPen)
            for i, v in enumerate(self._values):
                r_v = max(0.025, v) * R
                ax, ay = _spoke_xy(cx, cy, r_v, i)
                p.setBrush(QBrush(_zone_solid(v)))
                p.drawEllipse(QPointF(ax, ay), 3.0, 3.0)

        # ── spoke labels ─────────────────────────────────────────────────────
        font = QFont("Segoe UI", 7)
        p.setFont(font)
        fm   = QFontMetrics(font)
        p.setPen(_C_DIM)
        LPAD = 12
        for i, (name, short, _tip) in enumerate(_SPOKES):
            lx, ly = _spoke_xy(cx, cy, R + LPAD, i)
            lbl = name
            tw  = fm.horizontalAdvance(lbl)
            tx  = max(1, min(lx - tw / 2, W - tw - 1))
            ty  = ly + fm.ascent() / 2
            ty  = max(fm.ascent() + TITLE_H + 1, min(ty, H - 2))
            p.drawText(QPointF(tx, ty), lbl)

        # ── centre badge (tier) ───────────────────────────────────────────────
        if self._tier is not None and not self._multi:
            col = _TIER_PALETTE.get(self._tier, _DEFAULT_FILL)
            bf  = QFont("Segoe UI", 9, QFont.Bold)
            p.setFont(bf)
            p.setPen(col)
            txt = f"T{self._tier}"
            bfm = QFontMetrics(bf)
            bw  = bfm.horizontalAdvance(txt)
            p.drawText(QPointF(cx - bw / 2, cy + bfm.ascent() / 2 - 2), txt)

        # ── multi-selection label ─────────────────────────────────────────────
        if self._multi and self._label:
            lf  = QFont("Segoe UI", 7)
            p.setFont(lf)
            p.setPen(_C_DIM)
            lfm = QFontMetrics(lf)
            lw  = lfm.horizontalAdvance(self._label)
            p.drawText(QPointF(cx - lw / 2, cy + lfm.ascent() / 2 - 2), self._label)

        # ── empty state ──────────────────────────────────────────────────────
        if not self._values:
            ef  = QFont("Segoe UI", 8)
            p.setFont(ef)
            p.setPen(_C_DIM)
            msg = "Select a taxon to view authenticity spider"
            efm = QFontMetrics(ef)
            mw  = efm.horizontalAdvance(msg)
            p.drawText(QPointF(cx - mw / 2, cy + efm.ascent() / 2), msg)


# ── helper functions ──────────────────────────────────────────────────────────

def _spoke_angle(i: int) -> float:
    """Angle for spoke i; top = -π/2, clockwise."""
    return -math.pi / 2 + 2 * math.pi * i / N_SPOKES


def _spoke_xy(cx: float, cy: float, r: float, i: int) -> Tuple[float, float]:
    a = _spoke_angle(i)
    return cx + r * math.cos(a), cy + r * math.sin(a)


def _ring_polygon(cx: float, cy: float, r: float) -> QPolygonF:
    poly = QPolygonF()
    for i in range(N_SPOKES):
        ax, ay = _spoke_xy(cx, cy, r, i)
        poly.append(QPointF(ax, ay))
    poly.append(poly[0])
    return poly
