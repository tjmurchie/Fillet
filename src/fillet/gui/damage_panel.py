"""DamagePanel — mapDamage-style per-position C→T / G→A + FLD visualisation for Fillet GUI.

Three-panel layout (side by side):
  Left  (CT):  5' C→T misincorporation — line + filled area, red
  Center (GA): 3' G→A misincorporation — line + filled area, blue, x reversed
  Right (FLD): Fragment Length Distribution — bar chart, green

Multiple samples overlay as separate lines.
"""
from __future__ import annotations

import math
from collections import Counter
from typing import Dict, List, Optional, Tuple

try:
    from qtpy.QtWidgets import (
        QWidget, QVBoxLayout, QHBoxLayout, QLabel,
        QPushButton, QSizePolicy, QFileDialog,
    )
    from qtpy.QtGui import (
        QPainter, QColor, QBrush, QPen, QFont, QFontMetrics,
        QPainterPath, QLinearGradient,
    )
    from qtpy.QtCore import Qt, QRectF, Signal, QThread, QObject, QPointF
except ImportError:
    raise

from .main_window import (
    C_BG, C_PANEL, C_BORDER, C_TEXT, C_DIM, C_ORANGE, C_BLUE,
    SAMPLE_PALETTE, _render_scene_to_svg,
)

# Panel colours
_CT_COLOR  = QColor("#C0392B")   # C→T  (red, mapDamage style)
_GA_COLOR  = QColor("#2980B9")   # G→A  (blue, mapDamage style)
_FLD_COLOR = QColor("#5DC288")   # FLD  (green)

_CT_LABEL  = "C→T  (5' end)"
_GA_LABEL  = "G→A  (3' end)"
_FLD_LABEL = "Fragment length"

_N_POS = 25                # positions from each end
_MARGIN_L = 72             # left margin (y-axis title + labels)
_MARGIN_R = 44             # right margin (FLD right y-axis labels)
_MARGIN_T = 24             # top margin (panel title)
_MARGIN_B = 50             # bottom margin (x-axis labels + title)
_PANEL_GAP = 14            # horizontal gap between panels
_FLD_MAX_LEN = 90          # max fragment length shown in FLD (matches R script xlim)
_FLD_MIN_LEN = 25          # min fragment length shown in FLD
_MIN_Y_DMG = 0.01          # always show at least 1% on damage y-axis

# Light-mode plot colors
_PLOT_BG   = QColor("#f8f8f8")   # panel fill — near white
_PLOT_AXIS = QColor("#333333")   # axis labels, tick marks, border
_PLOT_GRID = QColor("#e0e0e0")   # horizontal grid lines

# Dark-mode plot colors (default, matches app dark navy theme)
_DARK_PLOT_BG   = QColor("#131a28")   # matches C_PANEL
_DARK_PLOT_AXIS = QColor("#7890a0")   # matches C_DIM
_DARK_PLOT_GRID = QColor("#2c3a4a")   # matches C_BORDER

_DMG_READ_LIMIT = 400      # quick-load default; enough for stable CT/GA curves
_DMG_READ_LIMIT_FULL = None  # full-load: no cap — all reads (slow on NFS)


# ─── Async loader ──────────────────────────────────────────────────────────────

_MAX_DESCENDANTS = 400   # cap on descendant taxids for quick mode
_MAX_DESCENDANTS_FULL = 0  # no cap for full mode


class _DmgWorker(QObject):
    finished = Signal(list)        # List[Tuple[str, dict]]  (sample_id, pattern_dict)
    error    = Signal(str)
    progress = Signal(int, int)    # (current_step, total_steps)

    def __init__(self, db_path: str, taxids: List[str],
                 selected_samples: Optional[List[str]],
                 limit: Optional[int] = _DMG_READ_LIMIT):
        super().__init__()
        self._db_path = db_path
        self._taxids = taxids
        self._selected = selected_samples
        self._limit = limit
        self._max_desc = _MAX_DESCENDANTS if limit is not None else _MAX_DESCENDANTS_FULL

    def run(self) -> None:
        import logging
        _log = logging.getLogger("fillet.gui.damage")
        _log.info("_DmgWorker.run started taxids=%s selected=%s limit=%s",
                  self._taxids, (self._selected or [])[:3], self._limit)
        try:
            from ..viewer_sqlite import ViewerDB
            from ..relic_lca import compute_damage_pattern
            db = ViewerDB(self._db_path)
            try:
                self.progress.emit(0, 3)
                # Single query for all samples — mirrors alignment panel approach
                all_reads = db.reads(
                    self._taxids, sample="__ALL__",
                    limit=self._limit, descendants=True,
                    ordered=False, max_desc=self._max_desc,
                )
                _log.info("_DmgWorker.run fetched %d reads", len(all_reads))
                self.progress.emit(2, 3)

                # Group by sample_id in Python (filter to selected if specified)
                if self._selected:
                    sel = set(self._selected)
                    by_sample: dict = {}
                    for r in all_reads:
                        sid = r.get("sample_id") or "__UNKNOWN__"
                        if sid in sel:
                            by_sample.setdefault(sid, []).append(r)
                    groups = list(by_sample.items()) if by_sample else [("__ALL__", all_reads)]
                else:
                    groups = [("__ALL__", all_reads)]

                results = []
                for sid, reads_list in groups:
                    alignments = []
                    for r in reads_list:
                        for hit in (r.get("hits") or []):
                            q = hit.get("qseq") or ""
                            s = hit.get("sseq") or ""
                            if q and s:
                                alignments.append((q, s))
                                break
                    pat = compute_damage_pattern(alignments, n_pos=_N_POS)
                    pat["total_reads"] = len(reads_list)

                    lengths = []
                    for r in reads_list:
                        rl = int(r.get("read_len") or 0)
                        if rl == 0:
                            seq = r.get("read_sequence") or ""
                            if not seq:
                                for hit in (r.get("hits") or []):
                                    seq = hit.get("qseq") or ""
                                    if seq:
                                        break
                            rl = len(seq)
                        lengths.append(rl)
                    lengths = [l for l in lengths if _FLD_MIN_LEN <= l <= _FLD_MAX_LEN]
                    if lengths:
                        cnt = Counter(lengths)
                        total_l = sum(cnt.values())
                        pat["fld"] = {k: cnt[k] / total_l for k in sorted(cnt)}
                        pat["fld_mean"] = sum(k * v for k, v in cnt.items()) / total_l
                        pat["fld_mode"] = max(cnt, key=cnt.get)
                    else:
                        pat["fld"] = {}
                        pat["fld_mean"] = 0.0
                        pat["fld_mode"] = 0
                    results.append((sid, pat))

                self.progress.emit(3, 3)
                _log.info("_DmgWorker.run done: %d groups", len(results))
                self.finished.emit(results)
            finally:
                db.con.close()
        except Exception as exc:
            import traceback as _tb
            _log.error("_DmgWorker error: %s\n%s", exc, _tb.format_exc())
            self.error.emit(str(exc))


# ─── Plot widget (QPainter-based, three panels) ────────────────────────────────

class _DamagePlot(QWidget):
    """Three-panel damage plot: C→T line | G→A line | FLD bar chart."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._patterns: List[Tuple[str, dict]] = []
        self._sample_colors: Dict[str, QColor] = {}
        self._is_loading: bool = False
        self._loading_n_reads: int = 0
        self._font_scale: float = 1.3
        self._light_mode: bool = False
        self.setMinimumHeight(160)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)

    def set_data(self, patterns: List[Tuple[str, dict]],
                 sample_colors: Dict[str, QColor]) -> None:
        self._patterns = patterns
        self._sample_colors = sample_colors
        self.update()

    def clear(self) -> None:
        self._patterns = []
        self.update()

    def set_loading(self, v: bool, n_reads: int = 0) -> None:
        self._is_loading = v
        self._loading_n_reads = n_reads
        self.update()

    def set_font_scale(self, v: float) -> None:
        self._font_scale = v
        self.update()

    def set_light_mode(self, v: bool) -> None:
        self._light_mode = v
        self.update()

    # ── dynamic color helpers ─────────────────────────────────────────────────

    @property
    def _pb(self) -> QColor:  # plot background
        return _PLOT_BG if self._light_mode else _DARK_PLOT_BG

    @property
    def _pa(self) -> QColor:  # axis labels / ticks / border
        return _PLOT_AXIS if self._light_mode else _DARK_PLOT_AXIS

    @property
    def _pg(self) -> QColor:  # grid lines
        return _PLOT_GRID if self._light_mode else _DARK_PLOT_GRID

    @property
    def _fill_alpha(self) -> float:
        return 0.28 if self._light_mode else 0.18

    # ── paint ─────────────────────────────────────────────────────────────────

    def paintEvent(self, event) -> None:  # noqa: N802
        p = QPainter(self)
        try:
            self._paint_impl(p)
        except Exception:
            pass
        finally:
            p.end()

    def _sample_color(self, si: int, sid: str) -> QColor:
        """Return the QColor for a given sample index / id."""
        n_samp = len(self._patterns)
        if n_samp == 1 and sid == "__ALL__":
            return None  # use per-panel default colour
        return self._sample_colors.get(sid, QColor(SAMPLE_PALETTE[si % len(SAMPLE_PALETTE)]))

    def _paint_impl(self, p: QPainter) -> None:
        p.setRenderHint(QPainter.Antialiasing)

        W = self.width()
        H = self.height()

        # background (outer widget bg; use panel bg in light mode, app bg in dark mode)
        p.fillRect(0, 0, W, H, QBrush(self._pb if self._light_mode else C_BG))

        if not self._patterns:
            p.setPen(QPen(self._pa))
            if self._is_loading:
                n = self._loading_n_reads
                msg = (f"Computing damage pattern...\n(checking {n:,} reads)"
                       if n > 0 else "Computing damage pattern...")
                p.setFont(QFont("Segoe UI", max(1, int(9 * self._font_scale))))
                p.drawText(QRectF(0, 0, W, H), Qt.AlignCenter, msg)
            else:
                p.setFont(QFont("Segoe UI", max(1, int(9 * self._font_scale))))
                p.drawText(QRectF(0, 0, W, H), Qt.AlignCenter,
                           "No damage data\n(requires qseq/sseq in BLAST output)")
            return

        # Check for any non-zero damage data
        all_ct = [pat.get("ct_5p") for _, pat in self._patterns if pat.get("ct_5p")]
        has_damage = bool(all_ct) and any(
            r > 0 for rates in all_ct for r in rates
        )

        # Layout: three panels
        avail_w = W - _MARGIN_L - _MARGIN_R - 2 * _PANEL_GAP
        # Proportions: CT 37%, GA 37%, FLD 26%
        ct_w  = int(avail_w * 0.37)
        ga_w  = int(avail_w * 0.37)
        fld_w = avail_w - ct_w - ga_w  # remainder
        plot_h = H - _MARGIN_T - _MARGIN_B

        ct_x0  = _MARGIN_L
        ga_x0  = ct_x0 + ct_w + _PANEL_GAP
        fld_x0 = ga_x0 + ga_w + _PANEL_GAP
        base_y = H - _MARGIN_B

        # ── Panel backgrounds ─────────────────────────────────────────────────
        for px, pw in [(ct_x0, ct_w), (ga_x0, ga_w), (fld_x0, fld_w)]:
            p.fillRect(QRectF(px, _MARGIN_T, pw, plot_h), QBrush(self._pb))

        if not has_damage:
            p.setPen(QPen(self._pa))
            p.setFont(QFont("Segoe UI", max(1, int(9 * self._font_scale))))
            p.drawText(QRectF(ct_x0, _MARGIN_T, ct_w + _PANEL_GAP + ga_w, plot_h),
                       Qt.AlignCenter,
                       "No per-position damage data\n"
                       "(requires --outfmt 6 with qseq sseq)")
            # Still draw FLD if available
            self._draw_fld_panel(p, fld_x0, fld_w, plot_h, base_y)
            self._draw_axes_labels(p, ct_x0, ga_x0, fld_x0, ct_w, ga_w, fld_w, base_y, plot_h, 0.02)
            return

        # ── Compute y_max for damage panels ──────────────────────────────────
        max_rate = _MIN_Y_DMG
        for _, pat in self._patterns:
            for rates in (pat.get("ct_5p") or [], pat.get("ga_3p") or []):
                for r in rates:
                    try:
                        rv = float(r)
                        if rv > max_rate:
                            max_rate = rv
                    except (TypeError, ValueError):
                        pass
        y_max = max(min(1.0, max_rate * 1.15), _MIN_Y_DMG)

        # ── Draw grid lines ───────────────────────────────────────────────────
        self._draw_grid(p, ct_x0, ct_w, plot_h, base_y, y_max)
        self._draw_grid(p, ga_x0, ga_w, plot_h, base_y, y_max)

        # ── Draw y-axis labels ────────────────────────────────────────────────
        # CT: full _MARGIN_L gap to the left — room for title + labels
        self._draw_y_axis(p, ct_x0, plot_h, base_y, y_max,
                          axis_title="C→T frequency", left_offset=0)
        # GA: only _PANEL_GAP between CT and GA panels — just labels, no title
        self._draw_y_axis(p, ga_x0, plot_h, base_y, y_max,
                          axis_title="", left_offset=ct_x0 + ct_w)

        # ── Draw damage lines for each sample ─────────────────────────────────
        n_samp = len(self._patterns)
        for si, (sid, pat) in enumerate(self._patterns):
            sc = self._sample_color(si, sid)

            ct_rates = pat.get("ct_5p") or [0.0] * _N_POS
            ga_rates = pat.get("ga_3p") or [0.0] * _N_POS

            # Determine colors
            if sc is None:
                ct_col = QColor(_CT_COLOR)
                ga_col = QColor(_GA_COLOR)
            else:
                ct_col = QColor(sc)
                ga_col = QColor(sc)

            alpha = max(0.4, 0.85 - si * 0.12) if n_samp > 1 else 0.85
            ct_col.setAlphaF(alpha)
            ga_col.setAlphaF(alpha)

            # CT panel (left-to-right: pos 1 at left, pos 25 at right)
            self._draw_line_panel(
                p, ct_rates, ct_x0, ct_w, plot_h, base_y, y_max, ct_col,
                reversed_x=False,
            )
            # GA panel (x reversed: pos -1 at right, pos -25 at left)
            self._draw_line_panel(
                p, ga_rates, ga_x0, ga_w, plot_h, base_y, y_max, ga_col,
                reversed_x=True,
            )

        # ── Draw x-axis tick labels ────────────────────────────────────────────
        self._draw_x_labels_ct(p, ct_x0, ct_w, base_y)
        self._draw_x_labels_ga(p, ga_x0, ga_w, base_y)

        # ── FLD panel ─────────────────────────────────────────────────────────
        self._draw_fld_panel(p, fld_x0, fld_w, plot_h, base_y)

        # ── Panel titles ──────────────────────────────────────────────────────
        self._draw_axes_labels(p, ct_x0, ga_x0, fld_x0, ct_w, ga_w, fld_w, base_y, plot_h, y_max)

    def _draw_grid(self, p: QPainter, x0: int, pw: int, plot_h: int, base_y: int, y_max: float) -> None:
        """Draw subtle horizontal grid lines."""
        grid_pen = QPen(self._pg)
        grid_pen.setWidthF(0.8)
        grid_pen.setStyle(Qt.SolidLine if self._light_mode else Qt.DashLine)
        p.setPen(grid_pen)
        for frac in (0.25, 0.50, 0.75, 1.0):
            yt = base_y - frac * plot_h
            p.drawLine(int(x0), int(yt), int(x0 + pw), int(yt))

    def _draw_y_axis(self, p: QPainter, x0: int, plot_h: int, base_y: int, y_max: float,
                     axis_title: str = "", left_offset: int = 0) -> None:
        """Draw y-axis % labels + tick marks + optional rotated axis title."""
        p.setFont(QFont("Consolas", max(1, int(7 * self._font_scale))))
        p.setPen(QPen(self._pa))
        raw_step = y_max / 4
        step = max(0.01, round(raw_step / 0.05) * 0.05)
        rate = 0.0
        label_x0 = 18 + left_offset
        while rate <= y_max + 1e-9:
            yt = base_y - (rate / y_max) * plot_h
            lbl = f"{rate * 100:.0f}%"
            p.drawText(
                QRectF(label_x0, yt - 8, x0 - label_x0 - 5, 16),
                Qt.AlignRight | Qt.AlignVCenter, lbl,
            )
            tick_pen = QPen(self._pa, 1)
            p.setPen(tick_pen)
            p.drawLine(int(x0) - 4, int(yt), int(x0), int(yt))
            p.setPen(QPen(self._pa))
            rate += step

        if not axis_title:
            return
        # Rotated y-axis title in the leftmost 18px strip
        title_font_sz = max(1, int(7 * self._font_scale))
        p.save()
        p.setFont(QFont("Segoe UI", title_font_sz))
        p.setPen(QPen(self._pa))
        title_center_y = base_y - plot_h / 2
        p.translate(left_offset + 10, title_center_y)
        p.rotate(-90)
        fm = QFontMetrics(p.font())
        tw = fm.horizontalAdvance(axis_title)
        p.drawText(QRectF(-tw / 2, -9, tw, 18), Qt.AlignCenter, axis_title)
        p.restore()

    def _draw_line_panel(
        self, p: QPainter, rates: List[float],
        x0: int, pw: int, plot_h: int, base_y: int, y_max: float,
        color: QColor, reversed_x: bool,
    ) -> None:
        """Draw a filled-area + line + dot plot for one sample's damage rates (R/mapDamage style)."""
        n = min(_N_POS, len(rates))
        if n == 0:
            return

        x_step = pw / _N_POS

        def screen_x(pos_i: int) -> float:
            return x0 + (pos_i + 0.5) * x_step

        def screen_y(rate: float) -> float:
            return base_y - (min(rate, y_max) / y_max) * plot_h

        pts = []
        for i in range(n):
            data_i = (n - 1 - i) if reversed_x else i
            try:
                rate = float(rates[data_i] or 0)
            except (TypeError, ValueError):
                rate = 0.0
            pts.append(QPointF(screen_x(i), screen_y(rate)))

        if not pts:
            return

        fill_color = QColor(color)
        fill_color.setAlphaF(self._fill_alpha)
        fill_path = QPainterPath()
        if not reversed_x:
            # CT panel — deaminated side is LEFT (pts[0]).
            fill_path.moveTo(x0, pts[0].y())       # left panel edge at pts[0]'s rate
            fill_path.lineTo(pts[0])
            for pt in pts[1:]:
                fill_path.lineTo(pt)
            fill_path.lineTo(pts[-1].x(), base_y)  # down to baseline at the right
            fill_path.lineTo(x0, base_y)            # baseline back to left edge
        else:
            # GA panel — deaminated side is RIGHT (pts[-1]).
            fill_path.moveTo(pts[0].x(), base_y)   # baseline at left
            fill_path.lineTo(pts[0])
            for pt in pts[1:]:
                fill_path.lineTo(pt)
            fill_path.lineTo(x0 + pw, pts[-1].y()) # right panel edge at pts[-1]'s rate
            fill_path.lineTo(x0 + pw, base_y)      # down to baseline at right edge
            fill_path.lineTo(pts[0].x(), base_y)   # baseline back to left
        fill_path.closeSubpath()
        p.fillPath(fill_path, QBrush(fill_color))

        # Baseline at y=0
        baseline_pen = QPen(self._pa)
        baseline_pen.setWidthF(0.8)
        p.setPen(baseline_pen)
        p.drawLine(int(x0), int(base_y), int(x0 + pw), int(base_y))

        # Solid line (R geom_line linewidth=0.7; scaled to 1.5 for screen readability)
        line_pen = QPen(color, 1.5)
        line_pen.setCapStyle(Qt.RoundCap)
        line_pen.setJoinStyle(Qt.RoundJoin)
        p.setPen(line_pen)
        line_path = QPainterPath()
        line_path.moveTo(pts[0])
        for pt in pts[1:]:
            line_path.lineTo(pt)
        p.drawPath(line_path)

        # Small dots at each position (R geom_point(size=0.9))
        dot_r = max(1.5, 2.5 * self._font_scale * 0.65)
        p.setPen(QPen(Qt.NoPen))
        p.setBrush(QBrush(color))
        for pt in pts:
            p.drawEllipse(pt, dot_r, dot_r)
        p.setBrush(Qt.NoBrush)

    def _draw_x_labels_ct(self, p: QPainter, x0: int, pw: int, base_y: int) -> None:
        """Draw x-axis tick labels + title for CT panel."""
        p.setFont(QFont("Consolas", max(1, int(7 * self._font_scale))))
        p.setPen(QPen(self._pa))
        x_step = pw / _N_POS
        for tick_i, pos_label in [(0, "1"), (4, "5"), (9, "10"), (14, "15"), (19, "20"), (24, "25")]:
            if tick_i >= _N_POS:
                continue
            cx = x0 + (tick_i + 0.5) * x_step
            p.drawText(QRectF(cx - 14, base_y + 3, 28, 13), Qt.AlignCenter, pos_label)
            p.setPen(QPen(self._pa, 1))
            p.drawLine(int(cx), int(base_y), int(cx), int(base_y + 3))
            p.setPen(QPen(self._pa))
        # X-axis title
        p.setFont(QFont("Segoe UI", max(1, int(7 * self._font_scale))))
        p.drawText(QRectF(x0, base_y + 18, pw, 16), Qt.AlignCenter, "Position from 5′ end")

    def _draw_x_labels_ga(self, p: QPainter, x0: int, pw: int, base_y: int) -> None:
        """Draw x-axis tick labels + title for GA panel (x reversed)."""
        p.setFont(QFont("Consolas", max(1, int(7 * self._font_scale))))
        p.setPen(QPen(self._pa))
        x_step = pw / _N_POS
        # Screen index 0 → data position 25; screen index 24 → data position 1
        for screen_i, neg_pos in [(0, 25), (4, 21), (9, 16), (14, 11), (19, 6), (24, 1)]:
            if screen_i >= _N_POS:
                continue
            cx = x0 + (screen_i + 0.5) * x_step
            p.drawText(QRectF(cx - 14, base_y + 3, 28, 13), Qt.AlignCenter, str(neg_pos))
            p.setPen(QPen(self._pa, 1))
            p.drawLine(int(cx), int(base_y), int(cx), int(base_y + 3))
            p.setPen(QPen(self._pa))
        # X-axis title
        p.setFont(QFont("Segoe UI", max(1, int(7 * self._font_scale))))
        p.drawText(QRectF(x0, base_y + 18, pw, 16), Qt.AlignCenter, "Position from 3′ end")

    def _draw_fld_panel(self, p: QPainter, x0: int, pw: int, plot_h: int, base_y: int) -> None:
        """Draw the FLD bar chart — always shows 25-90 bp range (R script style)."""
        n_samp = len(self._patterns)
        if not n_samp:
            return

        p.fillRect(QRectF(x0, base_y - plot_h, pw, plot_h), QBrush(self._pb))

        has_any = any(bool(pat.get("fld")) for _, pat in self._patterns)
        if not has_any:
            p.setPen(QPen(self._pa))
            p.setFont(QFont("Segoe UI", max(1, int(8 * self._font_scale))))
            p.drawText(QRectF(x0, base_y - plot_h, pw, plot_h),
                       Qt.AlignCenter, "No\nlength\ndata")
            return

        # Fixed display range matches R script: xlim c(25, 90)
        x_lo = float(_FLD_MIN_LEN)   # 25.0
        x_hi = float(_FLD_MAX_LEN)   # 90.0
        x_span = x_hi - x_lo         # 65.0
        bar_w = pw / x_span

        # Y-max across all samples (in-range only) with 15% headroom
        y_max_fld = 1e-9
        for _, pat in self._patterns:
            for length, prop in (pat.get("fld") or {}).items():
                if x_lo <= length <= x_hi:
                    y_max_fld = max(y_max_fld, prop)
        y_max_fld = max(y_max_fld * 1.15, 1e-4)

        # Grid lines
        grid_pen = QPen(self._pg)
        grid_pen.setWidthF(0.8)
        grid_pen.setStyle(Qt.SolidLine if self._light_mode else Qt.DashLine)
        p.setPen(grid_pen)
        for frac in (0.25, 0.50, 0.75, 1.0):
            yt = base_y - frac * plot_h
            p.drawLine(int(x0), int(yt), int(x0 + pw), int(yt))

        # Bars for each sample
        for si, (sid, pat) in enumerate(self._patterns):
            fld = pat.get("fld") or {}
            if not fld:
                continue
            sc = self._sample_color(si, sid)
            bar_color = QColor(_FLD_COLOR) if sc is None else QColor(sc)
            alpha = max(0.35, 0.78 - si * 0.10) if n_samp > 1 else 0.88
            bar_color.setAlphaF(alpha)
            for length, proportion in fld.items():
                if length < x_lo or length > x_hi:
                    continue
                bh = (proportion / y_max_fld) * plot_h
                bx = x0 + (length - x_lo) / x_span * pw
                by = base_y - bh
                p.fillRect(QRectF(bx, by, max(1.0, bar_w * 0.90), bh), QBrush(bar_color))

        # Fixed x-axis ticks: 30, 40, 50, 60, 70, 80, 90
        p.setFont(QFont("Consolas", max(1, int(7 * self._font_scale))))
        p.setPen(QPen(self._pa))
        for tick_val in range(30, 91, 10):
            cx = x0 + (tick_val - x_lo) / x_span * pw
            p.drawText(QRectF(cx - 14, base_y + 3, 28, 13), Qt.AlignCenter, str(tick_val))
            p.setPen(QPen(self._pa, 1))
            p.drawLine(int(cx), int(base_y), int(cx), int(base_y + 3))
            p.setPen(QPen(self._pa))
        # X-axis title
        p.setFont(QFont("Segoe UI", max(1, int(7 * self._font_scale))))
        p.drawText(QRectF(x0, base_y + 18, pw, 16), Qt.AlignCenter, "Fragment length (bp)")

        # Right-side y-axis: proportion as %
        p.setFont(QFont("Consolas", max(1, int(6 * self._font_scale))))
        p.setPen(QPen(self._pa))
        raw_step = y_max_fld / 4
        pct_step = max(0.001, round(raw_step / 0.001) * 0.001)
        pct_rate = 0.0
        right_x = x0 + pw + 2
        while pct_rate <= y_max_fld + 1e-9:
            yt = base_y - (pct_rate / y_max_fld) * plot_h
            lbl = f"{pct_rate * 100:.1f}%"
            p.drawText(QRectF(right_x, yt - 7, 38, 14), Qt.AlignLeft | Qt.AlignVCenter, lbl)
            pct_rate += pct_step

        # Caption: mean = XX bp  |  mode = XX bp  (R sprintf format)
        fld_mean = 0.0
        fld_mode = 0
        for _, pat in self._patterns:
            if pat.get("fld_mean"):
                fld_mean = pat["fld_mean"]
                fld_mode = pat.get("fld_mode") or 0
                break
        if fld_mean > 0:
            caption = f"mean = {fld_mean:.1f} bp  |  mode = {fld_mode} bp"
            p.setFont(QFont("Segoe UI", max(1, int(7 * self._font_scale))))
            p.setPen(QPen(self._pa))
            p.drawText(QRectF(x0, base_y - plot_h, pw, 14),
                       Qt.AlignHCenter | Qt.AlignTop, caption)

    def _draw_axes_labels(
        self, p: QPainter,
        ct_x0: int, ga_x0: int, fld_x0: int,
        ct_w: int, ga_w: int, fld_w: int,
        base_y: int, plot_h: int, y_max: float,
    ) -> None:
        """Draw panel titles and full box borders (mapDamage style)."""
        font_sz = max(1, int(8 * self._font_scale))
        p.setFont(QFont("Segoe UI", font_sz, QFont.Bold))

        # CT panel title — coloured italic label at top center
        p.setPen(QPen(_CT_COLOR))
        p.drawText(QRectF(ct_x0, 2, ct_w, _MARGIN_T - 2), Qt.AlignCenter, "5′ C→T")

        # GA panel title
        p.setPen(QPen(_GA_COLOR))
        p.drawText(QRectF(ga_x0, 2, ga_w, _MARGIN_T - 2), Qt.AlignCenter, "3′ G→A")

        # FLD panel title
        p.setPen(QPen(QColor("#2e8b57")))
        p.drawText(QRectF(fld_x0, 2, fld_w, _MARGIN_T - 2), Qt.AlignCenter,
                   "Fragment Length Distribution")

        # Full box border around each panel
        border_pen = QPen(self._pa, 0.8)
        p.setPen(border_pen)
        for px, pw in [(ct_x0, ct_w), (ga_x0, ga_w), (fld_x0, fld_w)]:
            p.drawRect(QRectF(px, _MARGIN_T, pw, plot_h))

    def render_to_pixmap(self):
        from qtpy.QtGui import QPixmap
        pm = QPixmap(self.size())
        pm.fill(C_BG)
        rp = QPainter(pm)
        self.render(rp)
        rp.end()
        return pm


# ─── Main panel widget ─────────────────────────────────────────────────────────

_DMG_TIMEOUT_MS = 300_000  # 5 min — NFS cold-cache reads can take 2+ min for large files


class DamagePanel(QWidget):
    """mapDamage-style per-position C→T / G→A + FLD damage panel."""

    load_finished  = Signal()
    progress       = Signal(int, int)    # (current_step, total_steps) — forwarded from worker
    # Emitted after a successful load: (primary_taxid, per_sample_ct_pos1_dict)
    # per_sample_ct_pos1_dict = {sample_id: ct_pos1_rate}  (C→T rate at 5′ pos-1)
    terminus_ready = Signal(str, object)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._thread: Optional[QThread] = None
        self._worker: Optional[_DmgWorker] = None
        self._sample_colors: Dict[str, QColor] = {}
        self._load_finished_emitted: bool = True  # True = idle (no pending load)
        self._primary_taxid: str = ""             # taxid passed to load_damage()
        # State for quick/full reload
        self._last_taxids: Optional[List[str]] = None
        self._last_db_path: Optional[str] = None
        self._last_selected: Optional[List[str]] = None
        self._current_limit: Optional[int] = _DMG_READ_LIMIT  # None = full load

        from qtpy.QtCore import QTimer as _QTimer
        self._timeout_timer = _QTimer(self)
        self._timeout_timer.setSingleShot(True)
        self._timeout_timer.setInterval(_DMG_TIMEOUT_MS)
        self._timeout_timer.timeout.connect(self._on_timeout)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)

        # Header row
        hdr = QHBoxLayout()
        self._title_label = QLabel("Damage pattern")
        self._title_label.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic;")
        self._title_label.setToolTip(
            "Ancient DNA damage pattern panel.\n"
            "Left plot: C→T substitution rate at each read position from the 5' end.\n"
            "Center plot: G→A substitution rate from the 3' end.\n"
            "Right plot: Fragment Length Distribution (FLD) — bar chart of read lengths.\n"
            "Elevated rates at the termini (positions 1-5) indicate genuine aDNA deamination.\n"
            "Lines represent individual samples; shaded area = filled ribbon below line."
        )
        hdr.addWidget(self._title_label)
        hdr.addStretch()

        self._reads_label = QLabel("")
        self._reads_label.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
        self._reads_label.setToolTip(
            "Number of reads used to compute the damage plot for this taxon.\n"
            "Preview mode uses up to 400 reads for fast display.\n"
            "Click 'Load All' for the full read set (may be slow on NFS)."
        )
        hdr.addWidget(self._reads_label)

        self._btn_load_all = QPushButton("Load All")
        self._btn_load_all.setFixedHeight(22)
        self._btn_load_all.setEnabled(False)
        self._btn_load_all.setToolTip(
            "Reload the damage plot using ALL reads for this taxon.\n"
            "Quick mode (default) uses 400 reads — sufficient for typical display.\n"
            "Full mode is recommended before exporting for publication.\n"
            "WARNING: may take several minutes on NFS-mounted databases."
        )
        self._btn_load_all.clicked.connect(self._reload_full)
        hdr.addWidget(self._btn_load_all)

        self._font_scale: float = 1.3

        self._btn_light = QPushButton("Light")
        self._btn_light.setFixedHeight(22)
        self._btn_light.setCheckable(True)
        self._btn_light.setToolTip("Toggle light / dark background for the damage plot")
        self._btn_light.clicked.connect(self._toggle_light_mode)
        hdr.addWidget(self._btn_light)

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

        self._btn_png = QPushButton("PNG / SVG")
        self._btn_png.setFixedHeight(22)
        self._btn_png.setToolTip("Export damage plot as PNG or SVG")
        self._btn_png.clicked.connect(self._export_png)
        hdr.addWidget(self._btn_png)

        layout.addLayout(hdr)

        self._plot = _DamagePlot()
        self._plot.set_font_scale(self._font_scale)
        layout.addWidget(self._plot, stretch=1)

        # Legend row (per-sample colour dots, shown when > 1 sample)
        self._legend_row = QHBoxLayout()
        self._legend_row.setSpacing(10)
        layout.addLayout(self._legend_row)

    def _ensure_load_finished(self) -> None:
        """Emit load_finished exactly once per load cycle (belt-and-suspenders).

        Connected to both the worker's finished/error signals AND thread.finished,
        so the loading bar always completes even if the worker exits unexpectedly.
        """
        if not self._load_finished_emitted:
            self._load_finished_emitted = True
            self.load_finished.emit()

    def _toggle_light_mode(self) -> None:
        v = self._btn_light.isChecked()
        self._btn_light.setText("Dark" if v else "Light")
        self._plot.set_light_mode(v)

    def _font_bigger(self) -> None:
        self._font_scale = min(2.0, self._font_scale * 1.2)
        self._plot.set_font_scale(self._font_scale)

    def _font_smaller(self) -> None:
        self._font_scale = max(0.5, self._font_scale / 1.2)
        self._plot.set_font_scale(self._font_scale)

    def set_sample_colors(self, colors: Dict[str, QColor]) -> None:
        self._sample_colors = dict(colors)

    def load_damage(
        self,
        taxids: List[str],
        taxon_name: str,
        db,
        selected_samples: Optional[List[str]] = None,
        limit: Optional[int] = _DMG_READ_LIMIT,
    ) -> None:
        # Store state for "Load All" reload
        self._last_taxids = list(taxids)
        self._last_db_path = db.path
        self._last_selected = list(selected_samples) if selected_samples else None
        self._current_limit = limit

        loading_mode = "Loading all reads" if limit is None else f"Loading damage"
        self._title_label.setText(f"{loading_mode} for {taxon_name}...")
        self._title_label.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic;")
        self._reads_label.setText("")
        self._btn_load_all.setEnabled(False)
        self._btn_load_all.setText("Load All")
        self._plot.clear()
        self._plot.set_loading(True)
        self._clear_legend()

        self._timeout_timer.stop()
        try:
            if self._thread is not None and self._thread.isRunning():
                self._thread.requestInterruption()
                self._thread.quit()
                self._thread.wait(500)   # short wait — don't block UI
        except RuntimeError:
            pass
        self._thread = None
        self._worker = None

        self._taxon_name = taxon_name
        self._primary_taxid = taxids[0] if taxids else ""
        self._load_finished_emitted = False   # arm the guard for this load cycle
        thread = QThread(self)
        worker = _DmgWorker(db.path, taxids, selected_samples or None, limit=limit)
        worker.moveToThread(thread)
        thread.started.connect(worker.run)
        worker.finished.connect(self._on_loaded)
        worker.error.connect(self._on_error)
        worker.progress.connect(self.progress)   # forward to panel-level signal
        worker.finished.connect(thread.quit)
        worker.error.connect(thread.quit)
        thread.finished.connect(self._timeout_timer.stop)
        # Safety net: if worker exits without emitting finished/error, still complete.
        thread.finished.connect(self._ensure_load_finished)
        thread.finished.connect(self._clear_thread)
        thread.finished.connect(worker.deleteLater)
        thread.finished.connect(thread.deleteLater)
        self._thread = thread
        self._worker = worker
        thread.start()
        self._timeout_timer.start()

    def _on_timeout(self) -> None:
        """Damage worker took too long — treat as an error so the bar isn't stuck."""
        self._plot.set_loading(False)
        import logging
        logging.getLogger("fillet.gui.damage").warning(
            "Damage worker timed out after %ds", _DMG_TIMEOUT_MS // 1000
        )
        try:
            if self._thread is not None and self._thread.isRunning():
                self._thread.requestInterruption()
                self._thread.quit()
                self._thread.wait(500)
        except RuntimeError:
            pass
        self._thread = None
        self._worker = None
        self._title_label.setText(
            "Damage timed out — too many reads or samples. "
            "Try filtering to fewer samples."
        )
        self._title_label.setStyleSheet(f"color: #c8a010; font-style: italic;")
        self._ensure_load_finished()

    def _clear_thread(self) -> None:
        self._thread = None
        self._worker = None

    def _reload_full(self) -> None:
        """Reload damage plot using all reads (no cap). May be slow on NFS."""
        if self._last_taxids is None or self._last_db_path is None:
            return
        from ..viewer_sqlite import ViewerDB
        db = ViewerDB(self._last_db_path)
        name = getattr(self, "_taxon_name", "?")
        self.load_damage(
            self._last_taxids, name, db,
            selected_samples=self._last_selected,
            limit=_DMG_READ_LIMIT_FULL,
        )

    def clear(self) -> None:
        try:
            if self._thread is not None and self._thread.isRunning():
                self._thread.quit()
                self._thread.wait(1000)
        except RuntimeError:
            pass
        self._thread = None
        self._worker = None
        self._plot.clear()
        self._title_label.setText("Damage pattern")
        self._title_label.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic;")
        self._reads_label.setText("")
        self._btn_load_all.setEnabled(False)
        self._btn_load_all.setText("Load All")
        self._last_taxids = None
        self._last_db_path = None
        self._last_selected = None
        self._current_limit = _DMG_READ_LIMIT
        self._clear_legend()

    def _clear_legend(self) -> None:
        while self._legend_row.count():
            item = self._legend_row.takeAt(0)
            w = item.widget()
            if w:
                w.deleteLater()

    def _on_loaded(self, patterns: List[Tuple[str, dict]]) -> None:
        self._plot.set_loading(False)
        name = getattr(self, "_taxon_name", "?")
        total = sum(p.get("total_reads", 0) for _, p in patterns)
        n_samp = len(patterns)
        has_data = any(
            any(r > 0 for r in (p.get("ct_5p") or []))
            for _, p in patterns
        )

        is_full = self._current_limit is None
        is_capped = (not is_full) and (total >= (self._current_limit or _DMG_READ_LIMIT))

        if not has_data:
            self._title_label.setText(
                f"{name}  -  {total:,} reads (no per-base alignment data)"
            )
        else:
            self._title_label.setText(f"{name}  -  {total:,} reads")
        self._title_label.setStyleSheet(f"color: {C_TEXT.name()};")

        if is_full:
            self._reads_label.setText("(all reads)")
            self._reads_label.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
            self._btn_load_all.setEnabled(False)
            self._btn_load_all.setText("All Loaded")
        elif is_capped:
            self._reads_label.setText("(preview)")
            self._reads_label.setStyleSheet(f"color: #c8a010; font-size: 8pt;")
            self._btn_load_all.setEnabled(self._last_db_path is not None)
            self._btn_load_all.setText("Load All")
        else:
            self._reads_label.setText("")
            self._btn_load_all.setEnabled(False)
            self._btn_load_all.setText("Load All")

        try:
            self._plot.set_data(patterns, self._sample_colors)

            # Legend for multi-sample
            self._clear_legend()
            if n_samp > 1 or (n_samp == 1 and patterns[0][0] != "__ALL__"):
                for si, (sid, _) in enumerate(patterns):
                    color = self._sample_colors.get(sid, QColor(SAMPLE_PALETTE[si % len(SAMPLE_PALETTE)]))
                    dot = QLabel("■")
                    dot.setStyleSheet(f"color: {color.name()}; font-size: 10pt;")
                    lbl = QLabel(sid)
                    lbl.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
                    self._legend_row.addWidget(dot)
                    self._legend_row.addWidget(lbl)
                self._legend_row.addStretch()

            # Emit per-sample terminus C→T rates for spider/auth panel updates.
            # Use the first position of ct_5p (5′ terminus) — the aDNA signal position.
            if self._primary_taxid and has_data:
                per_sample_ct: dict = {}
                for sid, pat in patterns:
                    ct_list = pat.get("ct_5p") or []
                    per_sample_ct[sid] = float(ct_list[0]) if ct_list else 0.0
                self.terminus_ready.emit(self._primary_taxid, per_sample_ct)
        except Exception as exc:
            self._title_label.setText(f"Render error: {exc}")
            self._title_label.setStyleSheet(f"color: {C_DIM.name()};")
        finally:
            self._ensure_load_finished()

    def _on_error(self, msg: str) -> None:
        self._plot.set_loading(False)
        self._title_label.setText(f"Error computing damage: {msg}")
        self._title_label.setStyleSheet(f"color: {C_DIM.name()};")
        self._ensure_load_finished()

    def _export_png(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export damage plot", "damage_pattern.png",
            "PNG image (*.png);;SVG vector (*.svg);;All files (*)",
        )
        if not path:
            return
        if path.lower().endswith(".svg"):
            from qtpy.QtWidgets import QGraphicsScene, QGraphicsProxyWidget
            from qtpy.QtCore import QRectF as _QRectF
            scene = QGraphicsScene()
            pm = self._plot.render_to_pixmap()
            from qtpy.QtWidgets import QGraphicsPixmapItem
            item = scene.addPixmap(pm)
            _render_scene_to_svg(scene, scene.sceneRect(), path)
        else:
            pm = self._plot.render_to_pixmap()
            pm.save(path)
