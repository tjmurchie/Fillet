"""AuthenticationPanel — per-taxon authentication scatter for Fillet inspector.

Shows damage vs reads scatter (one point per sample) for the selected taxon,
styled after metaDMG output.  No DB access required — all data comes from the
node dict returned by the tree/payload.
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional

try:
    from qtpy.QtWidgets import (
        QWidget, QVBoxLayout, QHBoxLayout, QLabel, QFrame, QSizePolicy,
        QScrollArea, QGridLayout, QPushButton,
    )
    from qtpy.QtGui import QColor, QFont
    from qtpy.QtCore import Qt
except ImportError:
    raise

from .main_window import C_DIM

_TIER_COLORS: Dict[int, str] = {
    1: "#50b840", 2: "#3498e0", 3: "#c8a010",
    4: "#e08028", 5: "#7890a0", 0: "#e03838",
}
_TIER_LABELS: Dict[int, str] = {
    1: "T1 Excellent", 2: "T2 Strong", 3: "T3 Moderate",
    4: "T4 Weak", 5: "T5 Uncertain", 0: "T0 Rejected",
}


def _posterior_color(p: float) -> str:
    if p >= 0.90:
        return "#50b840"
    if p >= 0.70:
        return "#c8a010"
    if p >= 0.50:
        return "#e08028"
    return "#e03838"


def _zone_color_right(breadth: float, damage: float, thr_low: float, thr_high: float) -> str:
    """Color for the right (authentication) scatter dot based on which named zone it falls in."""
    if breadth >= 0.20 and damage >= thr_high:
        return "#50b840"   # green: Authentic
    if damage >= thr_high and breadth < 0.20:
        return "#e0c040"   # yellow: Damaged, poor coverage
    if breadth >= 0.20 and damage < thr_low:
        return "#e08028"   # orange: Modern / contaminant?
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


def _kv(label: str, value: str, tip: str = "") -> QWidget:
    row = QWidget()
    lay = QHBoxLayout(row)
    lay.setContentsMargins(0, 0, 0, 0)
    lay.setSpacing(6)
    lbl = _InstantTipLabel(label + ":")
    lbl.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
    lbl.setFixedWidth(120)
    if tip:
        lbl.setToolTip(tip)
    val = _InstantTipLabel(value)
    val.setStyleSheet("color: #e6edf3; font-size: 8pt;")
    val.setTextInteractionFlags(Qt.TextSelectableByMouse)
    if tip:
        val.setToolTip(tip)
    lay.addWidget(lbl)
    lay.addWidget(val, 1)
    return row


class AuthenticationPanel(QWidget):
    """Per-taxon authentication scatter panel — 4th inspector tab."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._node: Optional[dict] = None
        self._fig = None
        self._canvas = None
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
        self._build_ui()

    def _build_ui(self) -> None:
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)

        # Header
        hdr = QHBoxLayout()
        self._title_lbl = QLabel("Authentication summary")
        self._title_lbl.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic; font-size: 9pt;")
        hdr.addWidget(self._title_lbl)
        self._tier_badge = QLabel("")
        self._tier_badge.setStyleSheet("font-weight: bold; font-size: 9pt; padding: 1px 8px;")
        self._tier_badge.setToolTip(
            "Authentication tier — a count of independent support lines (0–7),\n"
            "not a posterior threshold ladder; posterior is only 1 of 7 inputs:\n"
            "  damage ≥0.02, reference breadth ≥0.05, posterior ≥0.75, clean blank\n"
            "  control (when negatives exist), ecological / palynological / fossil\n"
            "  plausibility support. (defaults; configurable per run)\n"
            "  T1 Excellent — ≥4 support lines AND damage ≥ 0.05, no stacking\n"
            "  warning (tier-1 floor)\n"
            "  T2 Strong    — ≥3 support lines AND damage ≥ 0.02 (tier-2 floor)\n"
            "  T3 Moderate  — ≥2 support lines (no damage floor)\n"
            "  T4 Weak      — exactly 1 support line\n"
            "  T5 Uncertain — 0 support lines\n"
            "  T0 Rejected  — flagged as contaminant, or blank_fraction > 0.5"
        )
        self._tier_badge.hide()
        hdr.addWidget(self._tier_badge)
        hdr.addStretch()

        btn_font_up = QPushButton("A+")
        btn_font_up.setFixedSize(28, 22)
        btn_font_up.setToolTip("Increase font size")
        btn_font_up.clicked.connect(self._font_bigger)
        hdr.addWidget(btn_font_up)

        btn_font_dn = QPushButton("A-")
        btn_font_dn.setFixedSize(28, 22)
        btn_font_dn.setToolTip("Decrease font size")
        btn_font_dn.clicked.connect(self._font_smaller)
        hdr.addWidget(btn_font_dn)

        layout.addLayout(hdr)

        # Splitter: metrics on left, scatter on right
        from qtpy.QtWidgets import QSplitter
        splitter = QSplitter(Qt.Horizontal)
        splitter.setChildrenCollapsible(False)

        # Left: key metrics
        left = QScrollArea()
        left.setWidgetResizable(True)
        left.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        left.setStyleSheet("QScrollArea { border: none; background: transparent; }")
        left.setFixedWidth(260)
        self._metrics_widget = QWidget()
        self._metrics_layout = QVBoxLayout(self._metrics_widget)
        self._metrics_layout.setContentsMargins(2, 2, 2, 2)
        self._metrics_layout.setSpacing(2)
        self._metrics_layout.addStretch()
        left.setWidget(self._metrics_widget)

        # Right: matplotlib scatter
        self._canvas_container = QWidget()
        self._canvas_layout = QVBoxLayout(self._canvas_container)
        self._canvas_layout.setContentsMargins(0, 0, 0, 0)
        self._canvas_layout.setSpacing(0)
        placeholder = QLabel(
            "Select a taxon in the tree to view authentication scatter.\n"
            "Click the Load button to populate inspector panels."
        )
        placeholder.setAlignment(Qt.AlignCenter)
        placeholder.setStyleSheet(f"color: {C_DIM.name()}; font-size: 9pt;")
        placeholder.setWordWrap(True)
        self._placeholder = placeholder
        self._canvas_layout.addWidget(placeholder)

        splitter.addWidget(left)
        splitter.addWidget(self._canvas_container)
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        layout.addWidget(splitter, 1)

    def _init_canvas(self) -> None:
        if self._canvas is not None:
            return
        import matplotlib
        matplotlib.use("QtAgg")
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
        from qtpy.QtGui import QPalette as _QPalette
        self._placeholder.hide()
        self._fig = Figure(figsize=(5, 4), facecolor="#0d1220")
        self._canvas = FigureCanvas(self._fig)
        self._canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        pal = self._canvas.palette()
        pal.setColor(_QPalette.Window, QColor("#0d1220"))
        self._canvas.setPalette(pal)
        self._canvas.setAutoFillBackground(True)
        self._canvas.setStyleSheet("background: #0d1220;")
        self._canvas.setToolTip(
            "Left — Classification Evidence: posterior probability (y) vs reads (x, log "
            "scale), point size = breadth. Zones: Strong ≥0.80, Moderate ≥0.50, Weak below.\n\n"
            "Right — Authentication: breadth of coverage (x) vs terminal C→T damage rate "
            "(y). Zones: top-right = Authentic (damaged + well covered), top-left = "
            "Damaged/poor coverage, bottom-right = Modern/contaminant?, bottom-left = "
            "Insufficient evidence. Each point is one sample; size ∝ read count."
        )
        self._canvas_layout.addWidget(self._canvas, 1)

    def _font_bigger(self) -> None:
        self._font_scale = min(2.0, self._font_scale * 1.2)
        self._redraw_scatter()

    def _font_smaller(self) -> None:
        self._font_scale = max(0.5, self._font_scale / 1.2)
        self._redraw_scatter()

    def _redraw_scatter(self) -> None:
        if self._node is not None and self._fig is not None:
            m = self._node.get("metrics") or {}
            self._draw_scatter(self._node, m)

    def clear(self) -> None:
        self._node = None
        self._title_lbl.setText("Authentication summary")
        self._title_lbl.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic; font-size: 9pt;")
        self._tier_badge.hide()
        self._clear_metrics()
        if self._fig is not None:
            self._fig.clear()
            if self._canvas:
                self._canvas.draw()

    def _clear_metrics(self) -> None:
        while self._metrics_layout.count() > 0:
            item = self._metrics_layout.takeAt(0)
            w = item.widget()
            if w:
                w.deleteLater()

    def update_terminus_ct(self, per_sample_ct: Dict[str, float], ga_pos1: float) -> None:
        """Update scatter with DmgWorker pos-1 C→T (more precise than pre-computed 5-pos-avg).

        per_sample_ct: {sample_id: ct_pos1_rate}. Each scatter point uses its OWN
        sample's rate (looked up in _draw_scatter) rather than a single taxon-wide
        value, so a low-signal sample can no longer drag every other sample's dot
        down with it.
        """
        self._terminus_ct_by_sample = dict(per_sample_ct or {})
        self._terminus_ct = max(self._terminus_ct_by_sample.values()) if self._terminus_ct_by_sample else None
        self._terminus_ga = ga_pos1
        self._terminus_ct_is_pos1 = True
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
        self._title_lbl.setStyleSheet("color: #e6edf3; font-size: 9pt; font-weight: bold;")
        tier = m.get("authenticity_tier")
        # Tier 0 ("Rejected") is a real, meaningful classification
        # (relic_lca.py) -- `if tier:` treats it as falsy, same as "no tier
        # data at all" (same bug class already fixed in analysis_panel.py/
        # main_window.py/community_engine.py this session).
        if tier is not None:
            t = int(tier)
            self._tier_badge.setText(_TIER_LABELS.get(t, f"T{t}"))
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

        def _row(label, val, tip="") -> None:
            lo.addWidget(_kv(label, str(val), tip))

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

        _hdr("Authenticity")
        post = m.get("mean_posterior")
        if post is None:
            post = m.get("posterior_probability")
        _row("Tier", _TIER_LABELS.get(tier, "—") if tier is not None else "—",
             "Authentication tier — a count of independent support lines (0–7),\n"
             "not a posterior threshold ladder; posterior is only 1 of 7 inputs:\n"
             "  damage ≥0.02, reference breadth ≥0.05, posterior ≥0.75, clean blank\n"
             "  control (when negatives exist), ecological / palynological / fossil\n"
             "  plausibility support. (defaults; configurable per run)\n"
             "  T1 Excellent — ≥4 support lines AND damage ≥ 0.05, no stacking\n"
             "  warning (tier-1 floor)\n"
             "  T2 Strong    — ≥3 support lines AND damage ≥ 0.02 (tier-2 floor)\n"
             "  T3 Moderate  — ≥2 support lines (no damage floor)\n"
             "  T4 Weak      — exactly 1 support line\n"
             "  T5 Uncertain — 0 support lines\n"
             "  T0 Rejected  — flagged as contaminant, or blank_fraction > 0.5")
        _row("Posterior", f"{float(post):.3f}" if post is not None else "—",
             "Posterior probability that this assignment is correct (RELIC-LCA)")
        dmg = m.get("mean_damage_score")
        tc5p = m.get("terminus_ct_5p")
        tg3p = m.get("terminus_ga_3p")
        if tc5p is not None and float(tc5p) > 0:
            _row("Terminal C→T", f"{float(tc5p)*100:.1f}%",
                 "Mean C→T substitution rate across the first 5 positions of the 5′ read terminus\n"
                 "(5-position average, pre-computed during classification).\n"
                 "The primary aDNA deamination signal — authentic aDNA: 5–25%.\n"
                 "Slightly lower than the position-1-only value shown in the Damage panel.")
            if tg3p is not None and float(tg3p) > 0:
                _row("Terminal G→A", f"{float(tg3p)*100:.1f}%",
                     "Mean G→A substitution rate across the last 5 positions of the 3′ read terminus.\n"
                     "Complementary to C→T; expected in genuine aDNA (minus-strand deamination).")
        _row("Mean dmg score", f"{float(dmg):.4f}" if dmg is not None else "—",
             "Mean per-read deamination score averaged over all alignment positions.\n"
             "Diluted ~10× relative to the terminus peak — use Terminal C→T above.\n"
             "Retained for backward compatibility. Typical range: 0.01–0.06 for authentic aDNA.")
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

        # Build scatter
        self._draw_scatter(node, m)

    def _draw_scatter(self, node: dict, m: dict) -> None:
        fs = self._font_scale  # local alias
        self._fig.clear()
        self._fig.set_facecolor("#0d1220")

        by_sample = m.get("by_sample") or {}
        if not by_sample:
            ax = self._fig.add_subplot(111)
            ax.set_facecolor("#131a28")
            ax.text(0.5, 0.5, "No per-sample data available.",
                    ha="center", va="center", transform=ax.transAxes,
                    color="#7890a0", fontsize=int(9 * fs))
            ax.set_axis_off()
            self._canvas.draw()
            return

        pts = []
        for sid, sm in by_sample.items():
            if not isinstance(sm, dict):
                continue
            r = int(sm.get("hard_reads") or 0)
            d = float(sm.get("mean_damage_score") or 0)
            p = float(sm.get("mean_posterior") or sm.get("posterior_probability") or 0)
            b = float(sm.get("best_reference_breadth") or sm.get("breadth_of_coverage") or 0)
            tc5p = float(sm.get("terminus_ct_5p") or 0)
            pts.append((sid, r, d, p, b, tc5p))

        if not pts:
            ax = self._fig.add_subplot(111)
            ax.set_facecolor("#131a28")
            ax.text(0.5, 0.5, "No per-sample data available.",
                    ha="center", va="center", transform=ax.transAxes,
                    color="#7890a0", fontsize=int(9 * fs))
            ax.set_axis_off()
            self._canvas.draw()
            return

        ax1 = self._fig.add_subplot(121)
        ax2 = self._fig.add_subplot(122)
        _TEXT = "#e8f0fa"   # bright near-white for all text
        for ax in (ax1, ax2):
            ax.set_facecolor("#131a28")
            for sp in ax.spines.values():
                sp.set_color("#3a4a5e")
            ax.tick_params(colors=_TEXT, labelsize=int(7 * fs))
            ax.xaxis.label.set_color(_TEXT)
            ax.yaxis.label.set_color(_TEXT)
            ax.title.set_color(_TEXT)

        sids, reads, damages, posteriors, breadths, tc5ps = zip(*pts)

        # ── Left: Classification Evidence — posterior vs reads ──────────────────
        # Color = posterior (matching right scatter, zone lines, and bottom legend); Size = breadth
        colors1 = [_posterior_color(p) for p in posteriors]
        sizes1 = [max(25, min(220, 30 + float(b) * 250)) for b in breadths]
        xs1 = list(reads)
        ys1 = list(posteriors)
        ax1.scatter(xs1, ys1, c=colors1, s=sizes1, alpha=0.85,
                    edgecolors="#0d1220", linewidths=0.8, zorder=3)
        max_reads = max(reads, default=0)
        if max_reads > 0:
            ax1.set_xscale("log")
            import matplotlib.ticker as mticker
            ax1.xaxis.set_major_formatter(mticker.FuncFormatter(
                lambda x, _: f"{int(x):,}" if x >= 1 else f"{x:.1g}"
            ))
        else:
            ax1.set_xlim(-0.5, 1.5)
        ax1.set_ylim(-0.05, 1.10)
        ax1.set_xlabel("Reads", fontsize=int(7 * fs))
        ax1.set_ylabel("Posterior probability", fontsize=int(7 * fs))
        ax1.set_title("Classification Evidence", fontsize=int(8 * fs))
        # Threshold lines
        ax1.axhline(0.80, color="#50b840", linewidth=0.8, linestyle="--", alpha=0.6)
        ax1.axhline(0.50, color="#c8a010", linewidth=0.8, linestyle="--", alpha=0.6)
        ax1.grid(True, alpha=0.12, color="#3a4a5e")
        # Zone annotations
        ax1.text(0.02, 0.97, "Strong", transform=ax1.transAxes,
                 fontsize=int(6 * fs), color="#60d850", va="top", fontweight="bold")
        ax1.text(0.02, 0.55, "Moderate", transform=ax1.transAxes,
                 fontsize=int(6 * fs), color="#e0c040", va="top", fontweight="bold")
        ax1.text(0.02, 0.35, "Weak", transform=ax1.transAxes,
                 fontsize=int(6 * fs), color="#f05050", va="top", fontweight="bold")
        # Label each dot directly (no separate legend)
        for i, (sid, x, y) in enumerate(zip(sids, xs1, ys1)):
            ax1.annotate(sid[:16], xy=(x, y), xytext=(5, 4), textcoords="offset points",
                         fontsize=int(5.5 * fs), color="#c0d4e8", alpha=0.9,
                         arrowprops=None)
        ax1.text(0.98, 0.02, "size ∝ breadth", transform=ax1.transAxes,
                 fontsize=int(5 * fs), color="#a0b8d0", ha="right", va="bottom")

        # ── Right: Authentication — damage vs breadth ───────────────────────────
        # Y-axis priority (best available), evaluated PER SAMPLE so one sample's
        # low-signal read subset can't drag every other sample's point down with
        # it (previously a single taxon-wide scalar was broadcast to all points):
        #   1. DmgWorker pos-1 CT for that sample (_terminus_ct_by_sample): mapDamage-style
        #   2. That sample's own pre-computed terminus_ct_5p (5-pos average)
        #   3. mean_damage_score fallback for old files
        live_by_sample = self._terminus_ct_by_sample or {}
        if live_by_sample:
            ys2 = [
                live_by_sample[sid] if sid in live_by_sample
                else (tc5ps[i] if tc5ps[i] > 0 else (self._terminus_ct or 0.0))
                for i, sid in enumerate(sids)
            ]
            dmg_ylabel = "Terminal C→T (5′ pos.1)"
            thr_low  = (0.05, "#c8a010", ":")   # 5% pos-1 — weak
            thr_mid  = (0.10, "#e08028", "--")  # 10% — moderate aDNA
            thr_high = (0.20, "#50b840", "--")  # 20% — strong aDNA
            use_terminus, use_pos1 = True, True
        elif any(tc5ps):
            ys2 = list(tc5ps)
            dmg_ylabel = "Terminal C→T (5-pos avg)"
            thr_low  = (0.02, "#c8a010", ":")   # 2% 5-pos-avg (≈3% pos-1)
            thr_mid  = (0.05, "#e08028", "--")  # 5% (≈8% pos-1)
            thr_high = (0.10, "#50b840", "--")  # 10% (≈15% pos-1)
            use_terminus, use_pos1 = True, False
        else:
            ys2 = list(damages)
            dmg_ylabel = "Mean dmg score"
            thr_low  = (0.008, "#c8a010", ":")
            thr_mid  = (0.02,  "#e08028", "--")
            thr_high = (0.04,  "#50b840", "--")
            use_terminus, use_pos1 = False, False

        # Right scatter: color by zone (breadth × damage position), not by posterior
        colors2 = [_zone_color_right(b, d, thr_low[0], thr_high[0])
                   for b, d in zip(breadths, ys2)]
        sizes2 = [max(20, min(200, math.sqrt(r + 1) * 5)) for r in reads]
        xs2 = list(breadths)
        ax2.scatter(xs2, ys2, c=colors2, s=sizes2, alpha=0.80,
                    edgecolors="#0d1220", linewidths=0.5, zorder=3)
        # Label each dot directly
        for i, (sid, x, y) in enumerate(zip(sids, xs2, ys2)):
            ax2.annotate(sid[:16], xy=(x, y), xytext=(5, 4), textcoords="offset points",
                         fontsize=int(5.5 * fs), color="#c0d4e8", alpha=0.9)
        ax2.set_xlabel("Breadth of coverage", fontsize=int(7 * fs))
        ax2.set_ylabel(dmg_ylabel, fontsize=int(7 * fs))
        if use_terminus and use_pos1:
            title_suffix = " (pos-1 C→T)"
        elif use_terminus:
            title_suffix = " (terminus C→T)"
        else:
            title_suffix = ""
        ax2.set_title(f"Authentication{title_suffix}", fontsize=int(8 * fs))
        ax2.set_xlim(-0.02, 1.05)
        # Threshold lines
        ax2.axhline(thr_low[0],  color=thr_low[1],  linewidth=0.8, linestyle=thr_low[2],  alpha=0.7)
        ax2.axhline(thr_mid[0],  color=thr_mid[1],  linewidth=0.8, linestyle=thr_mid[2],  alpha=0.6)
        ax2.axhline(thr_high[0], color=thr_high[1], linewidth=0.8, linestyle=thr_high[2], alpha=0.6)
        ax2.axvline(0.05, color="#7890a0", linewidth=0.8, linestyle=":", alpha=0.5)
        ax2.axvline(0.20, color="#7890a0", linewidth=0.8, linestyle="--", alpha=0.4)
        ax2.grid(True, alpha=0.12, color="#3a4a5e")
        # Zone annotations — breadth (x) close to 1 = good coverage; high Y = aDNA signal
        ax2.text(0.98, 0.98, "Authentic", transform=ax2.transAxes,
                 fontsize=int(6 * fs), color="#60d850", va="top", ha="right", fontweight="bold")
        ax2.text(0.02, 0.98, "Damaged\npoor coverage", transform=ax2.transAxes,
                 fontsize=int(6 * fs), color="#e0c040", va="top", fontweight="bold")
        ax2.text(0.02, 0.02, "Insufficient\nevidence", transform=ax2.transAxes,
                 fontsize=int(6 * fs), color="#f05050", va="bottom", fontweight="bold")
        ax2.text(0.98, 0.02, "Modern /\ncontaminant?", transform=ax2.transAxes,
                 fontsize=int(6 * fs), color="#e0c040", va="bottom", ha="right", fontweight="bold")
        ax2.text(0.50, 0.02, "size ∝ reads  ·  color = zone", transform=ax2.transAxes,
                 fontsize=int(5 * fs), color="#a0b8d0", ha="center", va="bottom")

        # Posterior probability legend — under the LEFT plot only
        import matplotlib.patches as mpatches
        patches = [
            mpatches.Patch(color="#60d850", label="Post ≥ 0.90"),
            mpatches.Patch(color="#e0c040", label="Post ≥ 0.70"),
            mpatches.Patch(color="#e09040", label="Post ≥ 0.50"),
            mpatches.Patch(color="#f05050", label="Post < 0.50"),
        ]
        _leg1 = ax1.legend(handles=patches, title="Posterior probability",
                           fontsize=int(5.5 * fs), title_fontsize=int(5.5 * fs),
                           loc="upper center", ncol=4,
                           framealpha=0.5, facecolor="#1c2a3a", edgecolor="#3a4a5e",
                           labelcolor=_TEXT,
                           bbox_to_anchor=(0.5, -0.14), bbox_transform=ax1.transAxes)
        if _leg1:
            _leg1.get_title().set_color(_TEXT)
            _leg1.get_frame().set_linewidth(0.5)

        try:
            self._fig.tight_layout(pad=1.0, rect=[0, 0.10, 1, 1])
        except Exception:
            pass
        self._canvas.draw()
        self._canvas.flush_events()
        self._canvas.update()

    def load_nodes(self, nodes: List[dict], overlay_colors: Dict[str, str]) -> None:
        """Multi-node overlay view: one scatter point per node, each colored by overlay color."""
        if not nodes:
            return
        self._init_canvas()
        # Show metrics sidebar for first node only
        self._node = nodes[0]
        first_m = nodes[0].get("metrics") or {}
        name = nodes[0].get("name") or str(nodes[0].get("taxid", "?"))
        self._title_lbl.setText(f"Overlay: {len(nodes)} taxa")
        self._title_lbl.setStyleSheet("color: #e6edf3; font-size: 9pt; font-weight: bold;")
        self._tier_badge.hide()
        self._draw_multi_scatter(nodes, overlay_colors)

    def _draw_multi_scatter(self, nodes: List[dict], overlay_colors: Dict[str, str]) -> None:
        """Scatter showing one aggregate point per node, colored by overlay_colors."""
        fs = self._font_scale
        self._fig.clear()
        self._fig.set_facecolor("#0d1220")

        pts = []
        for nd in nodes:
            taxid = str(nd.get("taxid", ""))
            name = (nd.get("name") or taxid)[:22]
            m = nd.get("metrics") or {}
            post = float(m.get("mean_posterior") or m.get("posterior_probability") or 0)
            breadth = float(m.get("best_reference_breadth") or m.get("breadth_of_coverage") or 0)
            reads = int(m.get("hard_reads") or 0)
            tc = float(m.get("terminus_ct_5p") or 0)
            if tc == 0:
                tc = float(m.get("mean_damage_score") or 0)
            color = overlay_colors.get(taxid, "#7890a0")
            pts.append((name, color, post, breadth, reads, tc))

        if not pts:
            return

        ax1 = self._fig.add_subplot(121)
        ax2 = self._fig.add_subplot(122)
        _TEXT = "#e8f0fa"
        for ax in (ax1, ax2):
            ax.set_facecolor("#131a28")
            for sp in ax.spines.values():
                sp.set_color("#3a4a5e")
            ax.tick_params(colors=_TEXT, labelsize=int(7 * fs))
            ax.xaxis.label.set_color(_TEXT)
            ax.yaxis.label.set_color(_TEXT)
            ax.title.set_color(_TEXT)

        names = [p[0] for p in pts]
        colors = [p[1] for p in pts]
        posteriors = [p[2] for p in pts]
        breadths = [p[3] for p in pts]
        reads = [p[4] for p in pts]
        damages = [p[5] for p in pts]

        sizes1 = [max(60, min(320, 60 + b * 320)) for b in breadths]
        sizes2 = [max(60, min(320, math.sqrt(r + 1) * 8)) for r in reads]

        # Left: posterior vs reads
        ax1.scatter(reads or [1], posteriors, c=colors, s=sizes1,
                    alpha=0.85, edgecolors="#0d1220", linewidths=1.2, zorder=3)
        max_r = max(reads) if reads else 0
        if max_r > 0:
            ax1.set_xscale("log")
            import matplotlib.ticker as mticker
            ax1.xaxis.set_major_formatter(mticker.FuncFormatter(
                lambda x, _: f"{int(x):,}" if x >= 1 else f"{x:.1g}"
            ))
        ax1.set_ylim(-0.05, 1.10)
        ax1.axhline(0.80, color="#50b840", linewidth=0.8, linestyle="--", alpha=0.6)
        ax1.axhline(0.50, color="#c8a010", linewidth=0.8, linestyle="--", alpha=0.6)
        ax1.set_xlabel("Reads", fontsize=int(7 * fs))
        ax1.set_ylabel("Posterior probability", fontsize=int(7 * fs))
        ax1.set_title("Classification Evidence", fontsize=int(8 * fs))
        ax1.grid(True, alpha=0.12, color="#3a4a5e")
        ax1.text(0.02, 0.97, "Strong", transform=ax1.transAxes,
                 fontsize=int(6 * fs), color="#60d850", va="top", fontweight="bold")
        ax1.text(0.02, 0.55, "Moderate", transform=ax1.transAxes,
                 fontsize=int(6 * fs), color="#e0c040", va="top", fontweight="bold")

        # Right: damage vs breadth
        ax2.scatter(breadths, damages, c=colors, s=sizes2,
                    alpha=0.85, edgecolors="#0d1220", linewidths=0.8, zorder=3)
        ax2.set_xlim(-0.02, 1.05)
        ax2.axhline(0.05, color="#e08028", linewidth=0.8, linestyle="--", alpha=0.6)
        ax2.axhline(0.10, color="#50b840", linewidth=0.8, linestyle="--", alpha=0.6)
        ax2.axvline(0.05, color="#7890a0", linewidth=0.8, linestyle=":", alpha=0.5)
        ax2.set_xlabel("Breadth of coverage", fontsize=int(7 * fs))
        ax2.set_ylabel("Terminal C→T", fontsize=int(7 * fs))
        ax2.set_title("Authentication (overlay)", fontsize=int(8 * fs))
        ax2.grid(True, alpha=0.12, color="#3a4a5e")
        ax2.text(0.98, 0.98, "Authentic", transform=ax2.transAxes,
                 fontsize=int(6 * fs), color="#60d850", va="top", ha="right", fontweight="bold")
        ax2.text(0.02, 0.02, "Insufficient", transform=ax2.transAxes,
                 fontsize=int(6 * fs), color="#f05050", va="bottom", fontweight="bold")

        # Node legend
        import matplotlib.patches as mpatches
        patches = [mpatches.Patch(color=c, label=n) for n, c, *_ in pts]
        ncol = min(4, max(1, len(pts)))
        self._fig.legend(handles=patches, fontsize=int(6 * fs),
                         loc="lower center", ncol=ncol,
                         framealpha=0.5, facecolor="#1c2a3a", edgecolor="#3a4a5e",
                         labelcolor=_TEXT, bbox_to_anchor=(0.5, 0.0))

        try:
            self._fig.tight_layout(pad=1.0, rect=[0, 0.10, 1, 1])
        except Exception:
            pass
        self._canvas.draw()
        self._canvas.flush_events()
        self._canvas.update()
