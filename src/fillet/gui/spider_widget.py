"""SpiderGraphWidget — QPainter radar / spider chart for RELIC-LCA authenticity.

Read Evidence-weighted Likelihoods for Inferred Classification (RELIC-LCA).

Renders 7 authenticity-evidence spokes for the currently selected taxon.
All values normalised to [0, 1].  A FULLY expanded chart = perfect evidence;
small spokes = caution for that metric.  Each spoke wedge is independently
coloured by its zone (one of 5 shades, red through green), and spoke length
encodes the value.  The RELIC Score (composite_authenticity, normalised) is
NOT one of the 7 spokes -- it's a weighted recombination of most of the
others, not an independent evidence axis -- so it's instead shown as a
coloured ring around the whole chart (same 5-shade scale), the "how does
this all add up" verdict kept visually separate from the individual
evidence spokes that feed it.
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

# 5-zone colour system (quintiles of the normalised [0, 1] value), matching
# authenticity_spokes.zone_for() exactly -- applied to every spoke AND the
# RELIC Score ring. Grid rings are drawn at these same 4 boundaries.
_ZONE_THRESHOLDS = [0.8, 0.6, 0.4, 0.2]  # descending: green, yellow_green, yellow, orange; else red
_ZONE_SOLID: Dict[str, QColor] = {
    "green":        QColor(46, 204, 113),
    "yellow_green": QColor(139, 195, 74),
    "yellow":       QColor(241, 196, 15),
    "orange":       QColor(230, 126, 34),
    "red":          QColor(224, 56, 56),
}

# Neutral "not applicable / unmeasurable" colour and placeholder radius, used
# whenever a spoke value is float("nan") (see authenticity_spokes.metrics_to_
# values's own docstring: the Damage spoke's udg_treatment=="full" sentinel
# and the Coverage spoke's evidence_reads==0 sentinel both use this same NaN
# convention). Deliberately NOT one of the 5 real zone colours (red/orange/
# yellow/yellow_green/green) -- a NaN spoke is not "bad" (which is what an
# unhandled NaN previously rendered as, via max(0.025, nan) == 0.025 pinning
# the radius to the near-zero floor, and zone_for(nan) falling through to
# "red") or "good"; it genuinely has no measurement to show. Rendered at a
# fixed mid-radius (distinct from both the near-zero floor and a real mapped
# value) in a flat grey so it reads at a glance as "N/A", not as data.
_C_NA = QColor(124, 138, 152)
_NA_RADIUS_FRAC = 0.5


def _is_na(v: float) -> bool:
    return isinstance(v, float) and math.isnan(v)


_TIER_PALETTE: Dict[int, QColor] = {
    1: QColor("#50b840"),   # Tier 1 — Fillet green
    2: QColor("#3498e0"),   # Tier 2 — blue
    3: QColor("#c8a010"),   # Tier 3 — amber
    4: QColor("#e08028"),   # Tier 4 — orange
    5: QColor("#7890a0"),   # Tier 5 — blue-grey (present only, minimal evidence)
    0: QColor("#e03838"),   # Tier 0 — red (rejected/flagged)
}
_DEFAULT_FILL = QColor("#50b840")

_RELIC_FULLNAME = "Read Evidence-weighted Likelihoods for Inferred Classification"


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
        c.setAlpha(52)
        return c
    c = QColor(_ZONE_SOLID[_zone_name(v)])
    c.setAlpha(52)
    return c


def _zone_solid(v: float) -> QColor:
    """Fully-opaque zone colour (tip dots, RELIC Score ring/text)."""
    if _is_na(v):
        return _C_NA
    return _ZONE_SOLID[_zone_name(v)]


def _spoke_radius_frac(v: float) -> float:
    """Fraction of R to draw a spoke's data-polygon vertex/tip dot at.

    NaN ("not applicable/unmeasurable" -- see authenticity_spokes.metrics_to_
    values's docstring) gets a FIXED neutral radius, not the near-zero floor
    a raw ``max(0.025, v)`` would silently collapse it to (NaN comparisons
    are always False, so max() with a NaN argument just returns the floor
    unchanged -- visually indistinguishable from "genuinely near-zero
    evidence", which is the opposite of "unmeasurable").
    """
    if _is_na(v):
        return _NA_RADIUS_FRAC
    return max(0.025, v)


# ── spoke definitions ─────────────────────────────────────────────────────────
# (name, short_label, tooltip)

_SPOKES: List[Tuple[str, str, str]] = [
    (
        "Damage", "Dmg",
        "aDNA deamination damage — PEAK (not averaged) terminal C→T/G→A rate,\n"
        "the two termini averaged together. A single well-preserved read's real\n"
        "damage signal shouldn't be diluted by averaging in less-damaged reads.\n"
        "Uses max_terminus_ct_5p/max_terminus_ga_3p when available (all files\n"
        "classified by Fillet v0.9+); falls back to the older 5-position-average\n"
        "fields, then mean_damage_score, for older files.\n\n"
        "Norms: <5% → red, ~5% → mid-scale, ≥10% → green (human-friendly\n"
        "mapDamage-style cutoffs).\n"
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
        "Higher = assignment is more confident.\n"
        "CAUTION: a read piled onto one conserved locus can produce a high\n"
        "posterior with no real corroborating evidence, since nothing competes\n"
        "at that locus to create doubt. Read this spoke alongside Coverage --\n"
        "high Posterior + low Coverage is the classic single-locus-stacking\n"
        "false-positive signature."
    ),
    (
        "Reads", "Rds",
        "Read support: log₁₀(direct_weighted_reads+1) / log₁₀(1 000+1), capped at 1.\n"
        "Uses posterior-weighted read counts from the EM classifier.\n"
        "A log scale so both low-abundance taxa and abundant taxa are visible.\n"
        "Calibrated against real benchmark data (median genuine TP ~373 reads).\n"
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
        "Robustness", "Rob",
        "Merged Entropy + UniqWeight score -- two angles on the same underlying\n"
        "question: could another taxon plausibly explain this same evidence?\n"
        "  • Entropy (mean_entropy) — how spread the read-level evidence was\n"
        "    across ALL candidate taxa, not just the winner. Normalised against\n"
        "    THIS node's own rank-specific entropy-pullup ceiling (the same\n"
        "    threshold the classifier itself uses to decide a call is too\n"
        "    ambiguous to trust at that rank).\n"
        "  • UniqWeight (mean_hit_uniqueness) — is the winning alignment on a\n"
        "    genomically unique region, or one shared/conserved across many\n"
        "    taxonomic orders? Enabled by default (pass --no-uniqweight to\n"
        "    disable); defaults to a flattering 1.0 (fully unique) when a run\n"
        "    had it disabled, which this spoke cannot currently distinguish\n"
        "    from a genuinely unique locus -- a known limitation.\n"
        "Higher = the call is less likely to be a database-bias artefact or a\n"
        "toss-up between close relatives."
    ),
    (
        "Identity", "Idn",
        "Mean percent identity (best_pident), discounted by mean query coverage\n"
        "(mean_qcov) -- 100% identity over only 90% of the read is weaker\n"
        "evidence than 100% over the full length, so the uncovered fraction is\n"
        "treated as 0% identity rather than ignored.\n"
        "NOTE: the spoke value is NOT the raw percent identity -- it is that\n"
        "coverage-discounted identity RESCALED so 85% -> 0.0 (red floor, the\n"
        "lowest identity a surviving hit is expected to have) and 100% -> 1.0.\n"
        "A near-perfect 99% full-coverage hit therefore reads as ~0.93, not\n"
        "0.99, on this spoke -- the scale is stretched across the 85-100%\n"
        "range where real discrimination happens, not across the full 0-100%.\n"
        "Norms: 85% → red floor, ~95% → green-zone boundary, 100% → full.\n"
        "Calibrated against confirmed spurious cross-mapping hits (cluster at\n"
        "92-96% identity) vs. genuine TPs (typically ≥92-98%).\n"
        "Higher = stronger sequence-level support for this exact assignment."
    ),
]
N_SPOKES = len(_SPOKES)

# Grid ring fractions (drawn as context lines at zone boundaries)
_RINGS = [0.2, 0.4, 0.6, 0.8, 1.00]


# ── normalisation ─────────────────────────────────────────────────────────────
# The actual [0,1] spoke normalisation lives in authenticity_spokes.py (no Qt
# dependency) so damage_plots.py's static authentication panel can reuse the
# exact same formulas without pulling in qtpy. Re-exported here so existing
# callers of gui.spider_widget.metrics_to_values are unaffected.
from ..authenticity_spokes import metrics_to_values, relic_score_from_metrics, worst_sample_tier_and_badge  # noqa: E402


# ── main widget ───────────────────────────────────────────────────────────────

class SpiderGraphWidget(QWidget):
    """Radar / spider chart for RELIC-LCA authenticity metrics.

    Each spoke wedge is independently coloured by its own zone (one of 5
    shades, red through green) and spoke length encodes the normalised
    value. The RELIC Score (composite_authenticity, normalised) is shown as
    a coloured ring around the whole chart, using the same 5-shade scale --
    it's a recombination of most of the individual spokes, not an
    independent axis, so it's kept visually distinct from them rather than
    drawn as an 8th spoke.

    Use ``set_node(metrics)`` for a single taxon or
    ``set_nodes(list_of_metrics)`` for multi-selection (plots an average).
    Call ``clear()`` to reset to the empty / placeholder state.
    """

    def __init__(self, parent=None):
        super().__init__(parent)
        self._values: Optional[List[float]] = None
        self._relic_score: Optional[float]  = None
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
            "Each spoke wedge is coloured by its own zone (5 shades, red through green).",
            "Spoke length encodes the normalised value — a tiny blip means very low support.",
            "",
            "RELIC Score (composite_authenticity, normalised): shown as the ring colour",
            "around the whole chart, not a spoke -- it's a weighted recombination of most",
            "of the other spokes (breadth/gini/reads/damage/SES/posterior/windows), not an",
            "independent evidence axis, so it's kept visually separate from them.",
            "",
            "Authenticity spokes (larger = better evidence):",
            "",
        ]
        for name, _, tip in _SPOKES:
            lines.append(f"  ▸ {name}:")
            for ln in tip.splitlines():
                lines.append(f"      {ln}")
            lines.append("")
        lines.append("Zone rings (quintiles): red < 0.2 < orange < 0.4 < yellow < 0.6 < yellow-green < 0.8 < green")
        self.setToolTip("\n".join(lines))

    # ── public API ────────────────────────────────────────────────────────────

    def set_node(self, metrics: dict, label: str = "", terminus_ct: float = None) -> None:
        self._values = metrics_to_values(metrics, terminus_ct=terminus_ct)
        self._relic_score = relic_score_from_metrics(metrics)
        self._tier   = (metrics or {}).get("authenticity_tier")
        if self._tier is None:
            # Worst tier across samples, same rule as the payload rollup.
            self._tier, _ = worst_sample_tier_and_badge((metrics or {}).get("by_sample") or {})
        self._label  = label
        self._multi  = False
        self.repaint()

    def set_nodes(self, metrics_list: List[dict]) -> None:
        if not metrics_list:
            self.clear()
            return
        all_v = [metrics_to_values(m or {}) for m in metrics_list]
        n = len(all_v)
        # Per-spoke average, skipping NaN ("not applicable/unmeasurable" --
        # e.g. a coordinate-free row's Coverage spoke, or a full-UDG row's
        # Damage spoke) inputs rather than letting them poison the whole
        # group's average via ordinary float arithmetic (nan + x == nan for
        # any x, so a single N/A node used to blank that spoke for the ENTIRE
        # multi-selection, silently hiding every other node's real value).
        # If every node in the selection is N/A for a given spoke, the
        # average is legitimately N/A too -- reported as NaN, which the paint
        # path below already renders as the neutral "N/A" state.
        self._values = []
        for i in range(N_SPOKES):
            vals_i = [v[i] for v in all_v if not _is_na(v[i])]
            self._values.append(sum(vals_i) / len(vals_i) if vals_i else float("nan"))
        self._relic_score = sum(relic_score_from_metrics(m or {}) for m in metrics_list) / n
        self._tier   = None
        self._label  = f"{n} taxa · avg"
        self._multi  = True
        self.repaint()

    def clear(self) -> None:
        self._values = None
        self._relic_score = None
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
        TITLE_H = 26   # two header lines: "RELIC-LCA" + "RELIC Score = ..."
        RING_W  = 3.0  # RELIC Score border ring thickness
        cx = W / 2.0
        cy = (H + TITLE_H) / 2.0
        R  = min(W / 2.0 - MARGIN, (H - TITLE_H) / 2.0 - MARGIN) - RING_W
        if R < 16:
            return

        # ── background ───────────────────────────────────────────────────────
        p.fillRect(rect, _C_BG)

        # ── RELIC Score border ring ──────────────────────────────────────────
        # The one-number "how does this all add up" verdict, kept OFF the
        # spoke wheel (it's a recombination of most of the spokes, not an
        # independent axis) and rendered as a ring colour instead.
        if self._relic_score is not None:
            ring_col = _zone_solid(self._relic_score)
            p.setPen(QPen(ring_col, RING_W))
            p.setBrush(Qt.NoBrush)
            p.drawEllipse(QPointF(cx, cy), R + RING_W, R + RING_W)

        # ── header lines ─────────────────────────────────────────────────────
        tf = QFont("Segoe UI", 7, QFont.Bold)
        p.setFont(tf)
        p.setPen(_C_TITLE)
        p.drawText(QPointF(4, 11), "RELIC-LCA")

        if self._relic_score is not None:
            score_col = _zone_solid(self._relic_score)
            p.setFont(QFont("Segoe UI", 7))
            p.setPen(score_col)
            p.drawText(QPointF(4, 23), f"RELIC Score = {self._relic_score:.2f}")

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
            # `self._tier or 0` would coerce a real `None` (multi-selection,
            # see set_nodes()) into the literal int 0 -- a REAL dict key
            # (tier 0 = rejected/red), not a miss that falls through to
            # _DEFAULT_FILL. Pass None straight through instead, matching the
            # already-correct pattern used for the single-selection tier badge
            # a few lines below (`_TIER_PALETTE.get(self._tier, _DEFAULT_FILL)`).
            base_col = _TIER_PALETTE.get(self._tier, _DEFAULT_FILL)
            fill_col = QColor(base_col); fill_col.setAlpha(28)
            edge_col = QColor(base_col); edge_col.setAlpha(200)

            poly = QPolygonF()
            for i, v in enumerate(self._values):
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
