"""DamagePanel — mapDamage-style per-position C→T / G→A + FLD visualisation for Fillet GUI.

Three-panel layout (side by side):
  Left  (CT):  5' C→T misincorporation — line + filled area, red
  Center (GA): 3' G→A misincorporation — line + filled area, blue, x reversed
  Right (FLD): Fragment Length Distribution — bar chart, green

Multiple samples overlay as separate lines.
"""
from __future__ import annotations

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
    from qtpy.QtCore import Qt, QRectF, Signal, QThread, QObject, QPointF, QSettings
except ImportError:
    raise

from .explainer_widgets import ExplainerButton   # W41a
from .load_guard import keep_alive_until_finished   # W66
from .damage_style import DamageStyle, LEGEND_POSITIONS, PALETTES, make_preset, preset_names, load_style, save_style
from .main_window import (
    C_BG, C_TEXT, C_DIM, SAMPLE_PALETTE, _render_scene_to_svg,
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
_PLOT_BG   = QColor("#ffffff")   # panel fill — white (W28: exports default to a white page)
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
                 limit: Optional[int] = _DMG_READ_LIMIT,
                 use_cache: bool = True):
        super().__init__()
        self._db_path = db_path
        self._taxids = taxids
        self._selected = selected_samples
        self._limit = limit
        self._use_cache = use_cache      # W63: serve the exact all-read numbers from the precomputed damage cache when present
        self._max_desc = _MAX_DESCENDANTS if limit is not None else _MAX_DESCENDANTS_FULL
        self.db_con = None            # set once run() opens its own sqlite connection
        self._cancelled = False

    def cancel(self) -> None:
        """Abort this worker's in-flight query, if any, right now -- see the
        matching docstring on coverage_panel.py's _CovWorker.cancel() for the
        full 2026-09-22 rationale (sqlite3.Connection.interrupt() actually
        stops a running query, unlike QThread.requestInterruption() alone)."""
        self._cancelled = True
        con = self.db_con
        if con is not None:
            try:
                con.interrupt()
            except Exception:
                pass

    def run(self) -> None:
        import logging
        _log = logging.getLogger("fillet.gui.damage")
        _log.debug("_DmgWorker.run started taxids=%s selected=%s limit=%s",
                   self._taxids, (self._selected or [])[:3], self._limit)
        try:
            from ..viewer_sqlite import ViewerDB
            from ..gui_cache import live_damage_group
            db = ViewerDB(self._db_path)
            self.db_con = db.con
            try:
                self.progress.emit(0, 3)
                if self._use_cache and hasattr(db, "damage_cache_patterns"):
                    # W63: a SUM of the precomputed per-taxon counts over the node's descendants (exact, all reads);
                    # None (no/stale/partial cache, virtual node...) falls through to the live path below.
                    _cached = db.damage_cache_patterns(self._taxids, self._selected, _N_POS, _FLD_MIN_LEN, _FLD_MAX_LEN)
                    if _cached is not None:
                        self.progress.emit(3, 3)
                        _log.debug("_DmgWorker.run served from the damage cache: %d groups", len(_cached))
                        self.finished.emit(_cached)
                        return
                # None = no filter active (show everything); [] = the user
                # explicitly unchecked every sample (show nothing) -- these are
                # NOT the same thing, a truthy check here collapsed them.
                #
                # When specific samples ARE selected, scope the query to
                # exactly those samples (SQL sample_id IN (...)) rather than
                # fetching "__ALL__" under the same global `limit` and
                # filtering in Python afterward -- with ordered=False (no
                # deterministic priority order), the global cap could be
                # entirely consumed by OTHER (deselected) samples' rows
                # before the query ever reached the selected sample's own
                # reads, silently showing "no data" for a selection that
                # actually has plenty of real reads.
                if self._selected is None:
                    all_reads = db.reads(
                        self._taxids, sample="__ALL__",
                        limit=self._limit, descendants=True,
                        ordered=False, max_desc=self._max_desc,
                    )
                    _log.debug("_DmgWorker.run fetched %d reads", len(all_reads))
                    groups = [("__ALL__", all_reads)]
                elif not self._selected:
                    groups = []
                else:
                    sel_reads = db.reads(
                        self._taxids, sample=list(self._selected),
                        limit=self._limit, descendants=True,
                        ordered=False, max_desc=self._max_desc,
                    )
                    _log.debug("_DmgWorker.run fetched %d reads (scoped to %d selected samples)",
                               len(sel_reads), len(self._selected))
                    by_sample: dict = {}
                    for r in sel_reads:
                        sid = r.get("sample_id") or "__UNKNOWN__"
                        by_sample.setdefault(sid, []).append(r)
                    # If the selected sample(s) genuinely have zero reads for
                    # this taxon, show nothing -- NOT the pooled aggregate of
                    # the deselected samples (that used to silently substitute
                    # other samples' data with no visual cue it wasn't the
                    # selection's own data, functionally the same confusion as
                    # the None-vs-[] bug this file already fixes elsewhere).
                    # Matches _CovWorker's own behavior for the same case.
                    groups = list(by_sample.items())
                self.progress.emit(2, 3)

                results = []
                for sid, reads_list in groups:
                    # W63: the per-group computation (first hit with qseq/sseq, extended columns preferred; fragment
                    # lengths 25-90) lives in gui_cache.live_damage_group, shared with the cache check and tests.
                    results.append((sid, live_damage_group(reads_list, _N_POS, _FLD_MIN_LEN, _FLD_MAX_LEN)))

                self.progress.emit(3, 3)
                _log.debug("_DmgWorker.run done: %d groups", len(results))
                self.finished.emit(results)
            finally:
                db.con.close()
        except Exception as exc:
            if self._cancelled:
                _log.debug("_DmgWorker cancelled (interrupted) for taxids=%s", self._taxids)
                return
            import traceback as _tb
            _log.error("_DmgWorker error: %s\n%s", exc, _tb.format_exc())
            self.error.emit(str(exc))


# ─── Multi-node overlay loader ─────────────────────────────────────────────────

class _OverlayLoader(QObject):
    """Chains N _DmgWorker calls sequentially; emits all_done when all complete."""
    all_done = Signal(list)   # List[Tuple[str, QColor, List[Tuple[str, dict]]]]
    error    = Signal(str)
    progress = Signal(int, int)   # (groups_done, groups_total)

    def __init__(
        self,
        groups: List[Tuple],          # (name, QColor, taxids)
        db_path: str,
        selected_samples: Optional[List[str]],
        limit: Optional[int],
        parent=None,
    ):
        super().__init__(parent)
        self._groups = list(groups)
        self._db_path = db_path
        self._selected = selected_samples
        self._limit = limit
        self._results: list = []
        self._idx: int = 0
        self._thread = None
        self._worker = None
        self._cancelled = False
        self._thread_graveyard: list = []

    def start(self) -> None:
        self._results = []
        self._idx = 0
        self._cancelled = False
        self._start_next()

    def cancel(self) -> None:
        self._cancelled = True
        try:
            if self._thread is not None and self._thread.isRunning():
                self._thread.requestInterruption()
                self._thread.quit()
                self._thread.wait(300)
                if self._thread.isRunning():
                    # Thread didn't stop in time; park it so Python won't GC the wrapper
                    # before the OS thread completes its teardown.
                    t = self._thread
                    self._thread_graveyard.append(t)
                    def _release(_t=t):
                        try:
                            self._thread_graveyard.remove(_t)
                        except (ValueError, RuntimeError):
                            pass
                    try:
                        t.finished.connect(_release)
                    except RuntimeError:
                        self._thread_graveyard.pop()
        except RuntimeError:
            pass
        self._thread = None
        self._worker = None

    def _start_next(self) -> None:
        if self._cancelled:
            return
        if self._idx >= len(self._groups):
            self.all_done.emit(list(self._results))
            return
        name, color, taxids = self._groups[self._idx]
        thread = QThread()                       # W66: unparented + process-wide graveyard (see load_guard)
        keep_alive_until_finished(thread)
        worker = _DmgWorker(self._db_path, taxids, self._selected, limit=self._limit)
        worker.moveToThread(thread)
        thread.started.connect(worker.run)
        worker.finished.connect(
            lambda pats, _n=name, _c=color: self._on_group_done(_n, _c, pats)
        )
        worker.error.connect(self._on_group_error)
        worker.finished.connect(thread.quit)
        worker.error.connect(thread.quit)
        # W66: worker is NOT deleteLater()-ed from the thread (the destructor would run in the worker thread and deadlock on the GIL against a main-thread QObject.connect); Python frees it on the GUI thread
        thread.finished.connect(thread.deleteLater)
        # W60: the previous group's QThread is still inside run() when its `finished` slot (this chain) starts the
        # next group.  Overwriting self._thread dropped the last Python reference to a RUNNING QThread ->
        # "QThread: Destroyed while thread is still running" -> qFatal -> abort (Tyler's multi-select crash).
        # Keep every loader thread alive until its own `finished` fires.
        self._thread_graveyard.append(thread)
        thread.finished.connect(lambda _t=thread: self._release_thread(_t))
        self._thread = thread
        self._worker = worker
        thread.start()
        self.progress.emit(self._idx, len(self._groups))

    def _release_thread(self, t) -> None:
        try:
            self._thread_graveyard.remove(t)
        except (ValueError, RuntimeError):
            pass

    def _on_group_done(self, name: str, color, patterns: list) -> None:
        if self._cancelled:
            return
        self._results.append((name, color, patterns))
        self._idx += 1
        self.progress.emit(self._idx, len(self._groups))
        self._start_next()

    def _on_group_error(self, msg: str) -> None:
        if self._cancelled:
            return
        import logging
        logging.getLogger("fillet.gui.damage").warning("Overlay group %d error: %s", self._idx, msg)
        self._idx += 1
        self.progress.emit(self._idx, len(self._groups))
        self._start_next()


def _weighted_group_average(
    patterns: List[Tuple[str, dict]], n_pos: int,
) -> Tuple[List[float], List[float], Dict[int, float], int]:
    """Merge one overlay group's per-sample damage patterns into one averaged
    (ct_avg, ga_avg, fld_norm, total_reads), weighted by each contributing
    pattern's own total_reads -- NOT by n_p (the raw number of patterns/samples
    in the group). Found 2026-09-01 while investigating a "damage curve looks
    wrong in the GUI" report: a group combining e.g. a 10-read sample and a
    50,000-read sample previously gave both EQUAL weight (divide-by-n_p), so a
    small, noisy sample's rate estimates (near-arbitrary at low n) could visibly
    distort the merged curve away from the true, well-supported pattern -- same
    class of bug as gui/simulation_panel.py's aggregate_simulation_summary()
    TN-weighting fix earlier this session. FLD merging had the identical flaw:
    each pattern's `fld` dict is already a per-sample-normalized distribution
    (sums to 1.0), so naively summing several and renormalizing also weighted
    every contributing sample equally regardless of how many reads it
    represented.

    *patterns* must be non-empty (callers filter this before calling).
    """
    ct_sum = [0.0] * n_pos
    ga_sum = [0.0] * n_pos
    ct_sum_unweighted = [0.0] * n_pos
    ga_sum_unweighted = [0.0] * n_pos
    fld_merged: Dict[int, float] = {}
    total_reads = 0
    weight_sum = 0
    for _, pat in patterns:
        w = int(pat.get("total_reads", 0) or 0)
        total_reads += w
        weight_sum += w
        for i, v in enumerate(pat.get("ct_5p") or []):
            if i < n_pos:
                fv = float(v or 0)
                ct_sum[i] += fv * w
                ct_sum_unweighted[i] += fv
        for i, v in enumerate(pat.get("ga_3p") or []):
            if i < n_pos:
                fv = float(v or 0)
                ga_sum[i] += fv * w
                ga_sum_unweighted[i] += fv
        for k, v in (pat.get("fld") or {}).items():
            fld_merged[int(k)] = fld_merged.get(int(k), 0.0) + float(v or 0) * w
    if weight_sum > 0:
        ct_avg = [v / weight_sum for v in ct_sum]
        ga_avg = [v / weight_sum for v in ga_sum]
    else:
        # No pattern had a usable read count (e.g. all-zero/placeholder data) --
        # can't weight by reads at all, so fall back to a plain per-pattern
        # average of the UNWEIGHTED sums (ct_sum/ga_sum are all-zero here, since
        # every term above was multiplied by w=0).
        ct_sum, ga_sum = ct_sum_unweighted, ga_sum_unweighted
        n_p = len(patterns)
        ct_avg = [v / n_p for v in ct_sum]
        ga_avg = [v / n_p for v in ga_sum]
    fld_total = sum(fld_merged.values())
    fld_norm = {k: v / fld_total for k, v in fld_merged.items()} if fld_total > 0 else {}
    return ct_avg, ga_avg, fld_norm, total_reads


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
        self._overlay_groups: list = []   # List[(name, QColor, patterns)]
        self._overlay_mode: bool = False
        self._style: DamageStyle = DamageStyle()   # W60
        self.setMinimumHeight(160)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)

    def set_data(self, patterns: List[Tuple[str, dict]],
                 sample_colors: Dict[str, QColor]) -> None:
        self._patterns = patterns
        self._sample_colors = sample_colors
        self._overlay_mode = False
        self._overlay_groups = []
        self.update()

    def set_overlay_data(
        self,
        groups: List[Tuple],  # (node_name, QColor, List[Tuple[str, dict]])
    ) -> None:
        """Switch to overlay mode: draw CT/GA/FLD for multiple node groups."""
        self._overlay_groups = list(groups)
        self._overlay_mode = True
        self._patterns = []
        self.update()

    def clear(self) -> None:
        self._patterns = []
        self._overlay_groups = []
        self._overlay_mode = False
        self.update()

    def set_loading(self, v: bool, n_reads: int = 0) -> None:
        self._is_loading = v
        self._loading_n_reads = n_reads
        self.update()

    def set_style(self, style: DamageStyle) -> None:
        """W60: apply a DamageStyle (colours, widths, fill, grid, fonts, legend); repaint."""
        self._style = style
        self._font_scale = float(style.font_scale)
        self.update()

    def damage_style(self) -> DamageStyle:
        return self._style

    def set_font_scale(self, v: float) -> None:
        self._font_scale = v
        self.update()

    def set_light_mode(self, v: bool) -> None:
        self._light_mode = v
        self.update()

    # ── dynamic color helpers ─────────────────────────────────────────────────

    # W33: the on-screen (non "Light" toggle) plot follows the ACTIVE app theme (live main-window colours; under
    # Dark Navy these equal the old _DARK_PLOT_* constants). Exports use the _PLOT_* white set via light_mode.
    @property
    def _pb(self) -> QColor:  # plot background
        if not self._style.use_app_theme:
            return QColor(self._style.bg)
        if self._light_mode:
            return _PLOT_BG
        from .main_window import C_PANEL
        return C_PANEL

    @property
    def _pa(self) -> QColor:  # axis labels / ticks / border
        if not self._style.use_app_theme:
            return QColor(self._style.axis)
        if self._light_mode:
            return _PLOT_AXIS
        from .main_window import C_DIM as _cd, C_BG as _cb
        from ..export_theme import ensure_contrast, luminance
        if luminance((_cb.redF(), _cb.greenF(), _cb.blueF())) > 0.5:   # light theme: dim ink stays readable
            r, g, b = ensure_contrast((_cd.redF(), _cd.greenF(), _cd.blueF()), (_cb.redF(), _cb.greenF(), _cb.blueF()), 4.5)
            return QColor.fromRgbF(r, g, b)
        return _cd

    @property
    def _pg(self) -> QColor:  # grid lines
        if not self._style.use_app_theme:
            return QColor(self._style.grid)
        if self._light_mode:
            return _PLOT_GRID
        from .main_window import C_BORDER
        return C_BORDER

    @property
    def _fill_alpha(self) -> float:
        if not self._style.fill_on:
            return 0.0
        if not self._style.use_app_theme:
            return float(self._style.fill_alpha)
        return 0.28 if self._light_mode else float(self._style.fill_alpha)

    def _outer_bg(self) -> QColor:
        if not self._style.use_app_theme:
            return QColor(self._style.bg)
        return self._pb if self._light_mode else C_BG

    def _grid_pen(self) -> QPen:
        pen = QPen(self._pg)
        pen.setWidthF(0.8)
        dashed = self._style.grid_dashed if not self._style.use_app_theme else (not self._light_mode)
        pen.setStyle(Qt.DashLine if dashed else Qt.SolidLine)
        return pen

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
        if self._overlay_mode and self._overlay_groups:
            self._paint_overlay_impl(p)
            return

        p.setRenderHint(QPainter.Antialiasing)

        W = self.width()
        H = self.height()

        # background (outer widget bg; use panel bg in light mode, app bg in dark mode)
        p.fillRect(0, 0, W, H, QBrush(self._outer_bg()))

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

        # 2026-09-22 fix: this used to short-circuit here with "No per-position
        # damage data (requires --outfmt 6 with qseq sseq)" whenever every
        # position's rate rounded to exactly 0 -- but that wording claims the
        # underlying alignment data is missing/malformed, which is a real,
        # separate condition from "the data IS there, it just shows no
        # damage" (this preview's read sample may also just be too small to
        # catch a rare individual damaged read that a taxon's own summary
        # max_damage_score, computed across ALL reads, already found -- see
        # the spider chart's Damage spoke, which deliberately shows peak, not
        # mean, for exactly that reason). Falling through to the normal
        # drawing path below now correctly renders a real flat line at 0%
        # instead of hiding the chart behind misleading text.
        if not has_damage:
            p.setPen(QPen(self._pa))
            p.setFont(QFont("Segoe UI", max(1, int(7.5 * self._font_scale))))
            p.drawText(
                QRectF(ct_x0, _MARGIN_T, ct_w + _PANEL_GAP + ga_w, 14),
                Qt.AlignLeft | Qt.AlignTop,
                "  No damage detected in the reads analyzed here (flat 0% below) — "
                "this may be a preview subset; see this taxon's Damage spoke/summary "
                "score for the full-dataset peak.",
            )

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
                ct_col = QColor(self._style.ct_color)
                ga_col = QColor(self._style.ga_color)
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
        if not self._style.grid_on:
            return
        p.setPen(self._grid_pen())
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
        line_pen = QPen(color, float(self._style.line_width))
        line_pen.setCapStyle(Qt.RoundCap)
        line_pen.setJoinStyle(Qt.RoundJoin)
        p.setPen(line_pen)
        line_path = QPainterPath()
        line_path.moveTo(pts[0])
        for pt in pts[1:]:
            line_path.lineTo(pt)
        p.drawPath(line_path)

        # Small dots at each position (R geom_point(size=0.9))
        if self._style.show_points:
            dot_r = max(1.5, 2.5 * self._font_scale * 0.65)
            p.setPen(QPen(Qt.NoPen))
            p.setBrush(QBrush(color))
            for pt in pts:
                p.drawEllipse(pt, dot_r, dot_r)
            p.setBrush(Qt.NoBrush)

        # W60: interior level = mean rate at positions 11-25 (the undamaged part of the read), dashed
        if self._style.show_interior and n > 11:
            vals = []
            for r in rates[10:n]:
                try:
                    vals.append(float(r or 0))
                except (TypeError, ValueError):
                    pass
            if vals:
                iy = screen_y(sum(vals) / len(vals))
                ipen = QPen(color, max(0.8, float(self._style.line_width) * 0.6))
                ipen.setStyle(Qt.DashLine)
                p.setPen(ipen)
                p.drawLine(int(x0), int(iy), int(x0 + pw), int(iy))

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
        if self._style.grid_on:
            p.setPen(self._grid_pen())
            for frac in (0.25, 0.50, 0.75, 1.0):
                yt = base_y - frac * plot_h
                p.drawLine(int(x0), int(yt), int(x0 + pw), int(yt))

        # Bars for each sample
        for si, (sid, pat) in enumerate(self._patterns):
            fld = pat.get("fld") or {}
            if not fld:
                continue
            sc = self._sample_color(si, sid)
            bar_color = QColor(self._style.fld_color) if sc is None else QColor(sc)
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
        p.setPen(QPen(QColor(self._style.ct_color)))
        p.drawText(QRectF(ct_x0, 2, ct_w, _MARGIN_T - 2), Qt.AlignCenter, "5′ C→T")

        # GA panel title
        p.setPen(QPen(QColor(self._style.ga_color)))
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

    # ── Overlay mode painting ──────────────────────────────────────────────────

    def _paint_overlay_impl(self, p: QPainter) -> None:
        """Draw CT/GA/FLD for multiple node groups, each with a distinct base color."""
        p.setRenderHint(QPainter.Antialiasing)
        W, H = self.width(), self.height()
        p.fillRect(0, 0, W, H, QBrush(self._outer_bg()))

        groups = self._overlay_groups
        if not groups:
            return

        avg_groups = [
            (name, color) + _weighted_group_average(patterns, _N_POS)
            for name, color, patterns in groups
            if patterns
        ]

        if not avg_groups:
            return

        # Layout identical to normal mode
        avail_w = W - _MARGIN_L - _MARGIN_R - 2 * _PANEL_GAP
        ct_w  = int(avail_w * 0.37)
        ga_w  = int(avail_w * 0.37)
        fld_w = avail_w - ct_w - ga_w
        plot_h = H - _MARGIN_T - _MARGIN_B
        ct_x0  = _MARGIN_L
        ga_x0  = ct_x0 + ct_w + _PANEL_GAP
        fld_x0 = ga_x0 + ga_w + _PANEL_GAP
        base_y = H - _MARGIN_B

        for px, pw in [(ct_x0, ct_w), (ga_x0, ga_w), (fld_x0, fld_w)]:
            p.fillRect(QRectF(px, _MARGIN_T, pw, plot_h), QBrush(self._pb))

        # y_max across all groups
        max_rate = _MIN_Y_DMG
        for _, _, ct_avg, ga_avg, _, _ in avg_groups:
            for r in ct_avg + ga_avg:
                if r > max_rate:
                    max_rate = r
        y_max = max(min(1.0, max_rate * 1.15), _MIN_Y_DMG)

        self._draw_grid(p, ct_x0, ct_w, plot_h, base_y, y_max)
        self._draw_grid(p, ga_x0, ga_w, plot_h, base_y, y_max)
        self._draw_y_axis(p, ct_x0, plot_h, base_y, y_max, axis_title="C→T frequency", left_offset=0)
        self._draw_y_axis(p, ga_x0, plot_h, base_y, y_max, axis_title="", left_offset=ct_x0 + ct_w)

        n_groups = len(avg_groups)
        avg_groups = [(nm, QColor(self._style.node_color(i, col.name())), *rest)
                      for i, (nm, col, *rest) in enumerate(avg_groups)]
        for gi, (name, color, ct_avg, ga_avg, fld_norm, _) in enumerate(avg_groups):
            alpha = max(0.5, 0.85 - gi * 0.08) if n_groups > 1 else 0.85
            ct_col = QColor(color)
            ct_col.setAlphaF(alpha)
            ga_col = QColor(color)
            ga_col.setAlphaF(alpha)
            self._draw_line_panel(p, ct_avg, ct_x0, ct_w, plot_h, base_y, y_max, ct_col, reversed_x=False)
            self._draw_line_panel(p, ga_avg, ga_x0, ga_w, plot_h, base_y, y_max, ga_col, reversed_x=True)

        self._draw_overlay_fld(p, avg_groups, fld_x0, fld_w, plot_h, base_y)
        self._draw_x_labels_ct(p, ct_x0, ct_w, base_y)
        self._draw_x_labels_ga(p, ga_x0, ga_w, base_y)
        self._draw_axes_labels(p, ct_x0, ga_x0, fld_x0, ct_w, ga_w, fld_w, base_y, plot_h, y_max)
        self._draw_overlay_legend(p, ct_x0, ct_w, avg_groups, ga_x0=ga_x0, ga_w=ga_w, plot_h=plot_h)

    def _draw_overlay_fld(
        self, p: QPainter, avg_groups: list,
        x0: int, pw: int, plot_h: int, base_y: int,
    ) -> None:
        p.fillRect(QRectF(x0, base_y - plot_h, pw, plot_h), QBrush(self._pb))
        # Gather all FLD data
        all_max = {}
        for _, _, _, _, fld_norm, _ in avg_groups:
            for k, v in (fld_norm or {}).items():
                if int(k) not in all_max or v > all_max[int(k)]:
                    all_max[int(k)] = v
        if not all_max:
            p.setPen(QPen(self._pa))
            p.setFont(QFont("Segoe UI", max(1, int(8 * self._font_scale))))
            p.drawText(QRectF(x0, base_y - plot_h, pw, plot_h), Qt.AlignCenter, "No\nlength\ndata")
            return
        y_max = max(all_max.values()) if all_max else 1.0
        if y_max <= 0:
            y_max = 1.0
        x_lo, x_hi = float(_FLD_MIN_LEN), float(_FLD_MAX_LEN)
        x_span = x_hi - x_lo
        bar_w = pw / x_span
        for _, color, _, _, fld_norm, _ in avg_groups:
            for fl, freq in (fld_norm or {}).items():
                fl = int(fl)
                if fl < _FLD_MIN_LEN or fl > _FLD_MAX_LEN:
                    continue
                bx = x0 + (fl - x_lo) * bar_w
                bh = max(1.0, (freq / y_max) * plot_h)
                fill = QColor(color)
                fill.setAlphaF(0.45)
                p.fillRect(QRectF(bx, base_y - bh, max(1.0, bar_w - 0.5), bh), QBrush(fill))
        p.setPen(QPen(self._pa, 0.8))
        p.drawLine(int(x0), int(base_y), int(x0 + pw), int(base_y))
        # Ticks
        p.setFont(QFont("Consolas", max(1, int(7 * self._font_scale))))
        p.setPen(QPen(self._pa))
        for tick_val in range(30, 91, 10):
            cx = x0 + (tick_val - x_lo) / x_span * pw
            p.drawText(QRectF(cx - 14, base_y + 3, 28, 13), Qt.AlignCenter, str(tick_val))
            p.setPen(QPen(self._pa, 1))
            p.drawLine(int(cx), int(base_y), int(cx), int(base_y + 3))
            p.setPen(QPen(self._pa))
        p.setFont(QFont("Segoe UI", max(1, int(7 * self._font_scale))))
        p.drawText(QRectF(x0, base_y + 18, pw, 16), Qt.AlignCenter, "Fragment length (bp)")

    def _draw_overlay_legend(
        self, p: QPainter, ct_x0: int, ct_w: int, avg_groups: list,
        ga_x0: int = 0, ga_w: int = 0, plot_h: int = 0,
    ) -> None:
        """Node legend box in the corner chosen by the style (top-right of the CT panel by default)."""
        pos = self._style.legend_pos
        if not avg_groups or pos in ("hidden", "below"):
            return
        font_sz = max(6, int(7 * self._font_scale))
        p.setFont(QFont("Segoe UI", font_sz))
        fm = p.fontMetrics()
        lh = fm.height() + 3
        max_label_w = max((fm.horizontalAdvance(name) for name, _, _, _, _, _ in avg_groups), default=40)
        box_w = min(max_label_w + 22, ct_w - 10)
        box_h = len(avg_groups) * lh + 8
        box_x = ct_x0 + ct_w - box_w - 6
        box_y = _MARGIN_T + 4
        if pos == "top-left":
            box_x = ct_x0 + 6
        elif pos == "bottom-right":
            box_x = ga_x0 + ga_w - box_w - 6 if ga_w else box_x
            box_y = _MARGIN_T + max(plot_h, box_h + 8) - box_h - 6
        bg = QColor(self._pb)
        bg.setAlphaF(0.88)
        p.fillRect(QRectF(box_x, box_y, box_w, box_h), QBrush(bg))
        border_pen = QPen(self._pg, 0.8)
        p.setPen(border_pen)
        p.drawRect(QRectF(box_x, box_y, box_w, box_h))
        for i, (name, color, _, _, _, _) in enumerate(avg_groups):
            cy = box_y + 4 + i * lh
            p.fillRect(QRectF(box_x + 4, cy + (lh - 8) / 2, 8, 8), QBrush(color))
            p.setPen(QPen(self._pa))
            avail_w = box_w - 18
            nm = name
            while len(nm) > 3 and fm.horizontalAdvance(nm + "…") > avail_w:
                nm = nm[:-1]
            if len(nm) < len(name):
                nm += "…"
            p.drawText(QRectF(box_x + 14, cy, box_w - 16, lh), Qt.AlignVCenter | Qt.AlignLeft, nm)

    def _export_bg(self, theme):
        from ..export_theme import normalise_theme, get_export_theme
        theme = normalise_theme(theme) if theme else get_export_theme()
        return theme, (_PLOT_BG if theme == "light" else C_BG)

    def render_to_pixmap(self, theme=None):
        """Render the plot to a pixmap on the export theme (white by default; ``theme='dark'`` for navy).
        The on-screen light/dark mode is restored afterwards."""
        from qtpy.QtGui import QPixmap
        theme, bg = self._export_bg(theme)
        saved = self._light_mode
        self._light_mode = (theme == "light")
        try:
            pm = QPixmap(self.size())
            pm.fill(bg)
            rp = QPainter(pm)
            self.render(rp)
            rp.end()
        finally:
            self._light_mode = saved
        return pm

    def render_to_svg(self, path: str, theme=None) -> None:
        """True vector SVG: paint the widget straight onto a QSvgGenerator (text stays <text>, curves stay
        paths).  The old SVG export embedded render_to_pixmap() as a bitmap inside an <svg> wrapper.
        Background follows the export theme (white by default)."""
        from qtpy.QtSvg import QSvgGenerator
        from qtpy.QtCore import QSize
        theme, bg = self._export_bg(theme)
        saved = self._light_mode
        self._light_mode = (theme == "light")
        try:
            w, h = max(1, self.width()), max(1, self.height())
            gen = QSvgGenerator()
            gen.setFileName(path)
            gen.setSize(QSize(w, h))
            gen.setViewBox(QRectF(0, 0, w, h))
            gen.setTitle("Fillet damage plot")
            gen.setDescription("Generated by Fillet")
            p = QPainter(gen)
            p.fillRect(QRectF(0, 0, w, h), bg)
            self.render(p)
            p.end()
        finally:
            self._light_mode = saved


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
        # Graveyard: hold references to threads being shut down until they emit finished.
        # Without this, Python GC can destroy the QThread wrapper before the OS thread
        # completes its final teardown, causing "QThread: Destroyed while thread is still
        # running" when rapidly switching selections.
        self._thread_graveyard: list = []
        # State for quick/full reload
        self._last_taxids: Optional[List[str]] = None
        self._last_db_path: Optional[str] = None
        self._last_selected: Optional[List[str]] = None
        self._current_limit: Optional[int] = _DMG_READ_LIMIT  # None = full load
        self._overlay_loader: Optional[_OverlayLoader] = None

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
        hdr.addWidget(ExplainerButton("damage.plot"))      # W41a
        hdr.addStretch()

        self._reads_label = QLabel("")
        self._reads_label.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
        self._reads_label.setToolTip(
            "Number of reads used to compute the damage plot for this taxon.\n"
            "Preview mode uses up to 400 reads for fast display.\n"
            "Click 'Load entire node' for every read of the node (may be slow on NFS; very large nodes ask first)."
        )
        hdr.addWidget(self._reads_label)
        hdr.addWidget(ExplainerButton("damage.fragment_length"))      # W56: explains the fragment-length panel (right)

        self._btn_load_all = QPushButton("Load entire node")
        self._btn_load_all.setFixedHeight(22)
        self._btn_load_all.setEnabled(False)
        self._btn_load_all.setToolTip(
            "Reload the damage plot using ALL reads of the selected node (descendants included).\n"
            "Default quick-load uses ≤400 reads — sufficient for most display purposes.\n"
            "Use this before exporting for publication.\n"
            "WARNING: may take several minutes on NFS-mounted databases; nodes over 20,000 reads ask first and at "
            "most 200,000 reads are used."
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

        self._btn_style = QPushButton("Style…")        # W60
        self._btn_style.setFixedHeight(22)
        self._btn_style.setToolTip("Colours, line widths, fill, background/grid, fonts, legend position and per-node "
                                   "palette of this plot; presets: GUI dark, PDF style, Publication white. "
                                   "Remembered, and used when you export.")
        self._btn_style.clicked.connect(self._open_style_dialog)
        hdr.addWidget(self._btn_style)

        self._btn_png = QPushButton("PNG / SVG")
        self._btn_png.setFixedHeight(22)
        self._btn_png.setToolTip("Export damage plot as PNG or SVG")
        self._btn_png.clicked.connect(self._export_png)
        hdr.addWidget(self._btn_png)

        layout.addLayout(hdr)

        self._plot = _DamagePlot()
        self._settings = QSettings("TackleBox", "Fillet")
        self._style = load_style(self._settings)
        self._plot.set_style(self._style)
        self._font_scale = self._plot._font_scale
        self._last_overlay_results = None
        layout.addWidget(self._plot, stretch=1)

        # Legend row (per-sample colour dots, shown when > 1 sample)
        self._legend_row = QHBoxLayout()
        self._legend_row.setSpacing(10)
        layout.addLayout(self._legend_row)

    def set_style(self, style: DamageStyle, persist: bool = True) -> None:
        """Apply (and remember) a plot style; refresh the legend row for the current data."""
        self._style = style
        self._plot.set_style(style)
        self._font_scale = self._plot._font_scale
        if persist:
            save_style(self._settings, style)
        if self._last_overlay_results is not None and self._plot._overlay_mode:
            self._fill_overlay_legend(self._last_overlay_results)

    def damage_style(self) -> DamageStyle:
        return self._style

    def _open_style_dialog(self) -> None:
        from .damage_style_dialog import DamageStyleDialog
        dlg = DamageStyleDialog(self._style, self)
        dlg.styleChanged.connect(self.set_style)
        self._style_dialog = dlg
        dlg.show()

    def cancel_load(self) -> None:
        """Cancel whatever this tab is loading (status-bar x / Esc)."""
        self._timeout_timer.stop()
        if self._overlay_loader is not None:
            self._overlay_loader.cancel()
            self._overlay_loader = None
        try:
            if self._thread is not None and self._thread.isRunning():
                if self._worker is not None:
                    self._worker.cancel()
                self._thread.requestInterruption()
                self._thread.quit()
                self._thread.wait(300)
        except RuntimeError:
            pass
        self._keep_until_done(self._thread)
        self._thread = None
        self._worker = None
        self._load_gen = getattr(self, "_load_gen", 0) + 1     # a late result of the cancelled load is ignored
        self._plot.set_loading(False)
        self._title_label.setText("Load cancelled")
        self._title_label.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic;")
        self._ensure_load_finished()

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
        self._style.font_scale = self._font_scale

    def _font_smaller(self) -> None:
        self._font_scale = max(0.5, self._font_scale / 1.2)
        self._plot.set_font_scale(self._font_scale)
        self._style.font_scale = self._font_scale

    def set_sample_colors(self, colors: Dict[str, QColor]) -> None:
        self._sample_colors = dict(colors)

    def load_damage(
        self,
        taxids: List[str],
        taxon_name: str,
        db,
        selected_samples: Optional[List[str]] = None,
        limit: Optional[int] = _DMG_READ_LIMIT,
        use_cache: bool = True,
    ) -> None:
        # W63: use_cache=False (the "Recompute from reads" button) forces the live computation from the reads.
        self._use_cache_now = bool(use_cache)
        # Store state for "Load All" reload. None vs [] must both survive
        # verbatim here -- a truthy "if selected_samples" collapsed an
        # explicit empty selection into "no filter", same bug as _DmgWorker's
        # own truthy check below.
        self._last_taxids = list(taxids)
        self._last_db_path = db.path
        self._last_selected = list(selected_samples) if selected_samples is not None else None
        self._current_limit = limit
        if self._overlay_loader is not None:          # W60: a superseded overlay load must not paint over this one
            self._overlay_loader.cancel()
            self._overlay_loader = None

        loading_mode = "Loading all reads" if limit is None else "Loading damage"
        self._title_label.setText(f"{loading_mode} for {taxon_name}...")
        self._title_label.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic;")
        self._reads_label.setText("")
        self._btn_load_all.setEnabled(False)
        self._btn_load_all.setText("Load entire node")
        self._plot.clear()
        self._plot.set_loading(True)
        self._clear_legend()

        self._timeout_timer.stop()
        try:
            if self._thread is not None and self._thread.isRunning():
                if self._worker is not None:
                    self._worker.cancel()   # aborts the in-flight SQL query now, not eventually
                self._thread.requestInterruption()
                self._thread.quit()
                self._thread.wait(500)   # short wait — don't block UI
        except RuntimeError:
            pass
        self._keep_until_done(self._thread)
        self._thread = None
        self._worker = None

        self._taxon_name = taxon_name
        self._primary_taxid = taxids[0] if taxids else ""
        self._load_finished_emitted = False   # arm the guard for this load cycle
        self._load_gen = getattr(self, "_load_gen", 0) + 1     # W56: results of superseded loads are ignored
        gen = self._load_gen
        thread = QThread()                       # W66: unparented + process-wide graveyard (see load_guard)
        keep_alive_until_finished(thread)
        worker = _DmgWorker(db.path, taxids, selected_samples, limit=limit, use_cache=bool(use_cache))
        worker.moveToThread(thread)
        thread.started.connect(worker.run)
        worker.finished.connect(lambda patterns, _g=gen: self._on_loaded(patterns) if _g == self._load_gen else None)
        worker.error.connect(lambda msg, _g=gen: self._on_error(msg) if _g == self._load_gen else None)
        worker.progress.connect(self.progress)   # forward to panel-level signal
        worker.finished.connect(thread.quit)
        worker.error.connect(thread.quit)
        # (a superseded thread's `finished` must neither stop the NEW load's timeout timer, nor emit the NEW load's
        #  load_finished early, nor clear the NEW thread's reference -- W56)
        thread.finished.connect(lambda _g=gen: self._timeout_timer.stop() if _g == self._load_gen else None)
        # Safety net: if worker exits without emitting finished/error, still complete.
        thread.finished.connect(lambda _g=gen: self._ensure_load_finished() if _g == self._load_gen else None)
        thread.finished.connect(lambda _t=thread: self._clear_thread(_t))
        # W66: worker is NOT deleteLater()-ed from the thread (the destructor would run in the worker thread and deadlock on the GIL against a main-thread QObject.connect); Python frees it on the GUI thread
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
        self._keep_until_done(self._thread)
        self._thread = None
        self._worker = None
        self._title_label.setText(
            "Damage timed out — too many reads or samples. "
            "Try filtering to fewer samples."
        )
        self._title_label.setStyleSheet("color: #c8a010; font-style: italic;")
        self._ensure_load_finished()

    def _clear_thread(self, thread=None) -> None:
        if thread is not None and thread is not self._thread:
            return      # a superseded thread finishing late must not drop the current thread's reference (W56)
        self._thread = None
        self._worker = None

    def _keep_until_done(self, thread: Optional[QThread]) -> None:
        """Park a thread in the graveyard so Python won't GC it before finished fires."""
        if thread is None:
            return
        try:
            if not thread.isRunning():
                return
        except RuntimeError:
            return
        self._thread_graveyard.append(thread)
        def _release(_t=thread):
            try:
                self._thread_graveyard.remove(_t)
            except (ValueError, RuntimeError):
                pass
        try:
            thread.finished.connect(_release)
        except RuntimeError:
            self._thread_graveyard.pop()

    def _reload_full(self) -> None:
        """Reload the damage plot with ALL reads of the node ("Load entire node"). May be slow on NFS.

        W56: a node larger than LARGE_NODE_READS asks first (count is an index-only COUNT), and "all" is bounded by
        the memory ceiling ALL_HARD_CEILING instead of being unlimited."""
        if self._last_taxids is None or self._last_db_path is None:
            return
        from ..viewer_sqlite import ViewerDB
        from .load_limit_bar import ALL_HARD_CEILING, LARGE_NODE_READS, confirm_large_node
        db = ViewerDB(self._last_db_path)
        try:
            n = db.count_reads(self._last_taxids, descendants=True)
        except Exception:
            n = 0
        if n > LARGE_NODE_READS and not getattr(self, "_confirm_large", confirm_large_node)(self, n, "reads"):
            return
        name = getattr(self, "_taxon_name", "?")
        self.load_damage(
            self._last_taxids, name, db,
            selected_samples=self._last_selected,
            limit=_DMG_READ_LIMIT_FULL if _DMG_READ_LIMIT_FULL is not None else ALL_HARD_CEILING,
            use_cache=False,          # W63: this button always recomputes from the reads (verification / no cache)
        )

    def load_overlay(
        self,
        groups: List[Tuple],            # [(node_name, hex_color, taxids)]
        db,
        selected_samples: Optional[List[str]] = None,
        limit: Optional[int] = _DMG_READ_LIMIT,
    ) -> None:
        """Load damage patterns for multiple node groups and render as a color overlay."""
        # Cancel any prior overlay load
        if self._overlay_loader is not None:
            self._overlay_loader.cancel()
            self._overlay_loader = None
        # Cancel any single-node load in progress (W60: and make its late result inert, it would otherwise replace the
        # overlay with a single-node plot and a stray per-sample legend)
        self._load_gen = getattr(self, "_load_gen", 0) + 1
        self._timeout_timer.stop()
        try:
            if self._thread is not None and self._thread.isRunning():
                self._thread.requestInterruption()
                self._thread.quit()
                self._thread.wait(300)
        except RuntimeError:
            pass
        self._keep_until_done(self._thread)
        self._thread = None
        self._worker = None

        self._plot.clear()
        self._plot.set_loading(True)
        self._clear_legend()
        self._reads_label.setText("")
        self._btn_load_all.setEnabled(False)
        n = len(groups)
        self._title_label.setText(f"Loading overlay ({n} node{'s' if n != 1 else ''})…")
        self._title_label.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic;")

        node_groups = [(name, QColor(hexc), taxids) for name, hexc, taxids in groups]
        loader = _OverlayLoader(node_groups, db.path, selected_samples, limit, parent=self)
        loader.all_done.connect(self._on_overlay_loaded)
        loader.error.connect(self._on_overlay_error)
        self._overlay_loader = loader
        self._load_finished_emitted = False
        loader.start()

    def _on_overlay_loaded(self, results: list) -> None:
        self._plot.set_loading(False)
        if not results:
            self._title_label.setText("No overlay data")
            self._ensure_load_finished()
            return
        try:
            self._last_overlay_results = results
            self._plot.set_overlay_data(results)
            self._fill_overlay_legend(results)
            total_all = sum(p.get("total_reads", 0) for _, pats in
                            [(n, pats) for n, _, pats in results] for _, p in pats)
            self._title_label.setText(
                f"Damage overlay — {len(results)} nodes, {total_all:,} reads"
            )
            self._title_label.setStyleSheet(f"color: {C_TEXT.name()};")
        except Exception as exc:
            self._title_label.setText(f"Overlay render error: {exc}")
            self._title_label.setStyleSheet(f"color: {C_DIM.name()};")
        finally:
            self._ensure_load_finished()

    def _fill_overlay_legend(self, results: list) -> None:
        """Legend row under the plot (only when the style puts the legend 'below'; otherwise the plot draws it)."""
        self._clear_legend()
        if self._style.legend_pos != "below":
            return
        for i, (name, color, pats) in enumerate(results):
            total = sum(p.get("total_reads", 0) for _, p in pats)
            col = QColor(self._style.node_color(i, color.name()))
            dot = QLabel("■")
            dot.setStyleSheet(f"color: {col.name()}; font-size: 10pt;")
            lbl = QLabel(f"{name} ({total:,} reads)" if total else f"{name} (no reads)")
            lbl.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
            self._legend_row.addWidget(dot)
            self._legend_row.addWidget(lbl)
        self._legend_row.addStretch()

    def _on_overlay_error(self, msg: str) -> None:
        self._plot.set_loading(False)
        self._title_label.setText(f"Overlay load error: {msg}")
        self._title_label.setStyleSheet(f"color: {C_DIM.name()};")
        self._ensure_load_finished()

    def clear(self) -> None:
        if self._overlay_loader is not None:
            self._overlay_loader.cancel()
            self._overlay_loader = None
        try:
            if self._thread is not None and self._thread.isRunning():
                self._thread.quit()
                self._thread.wait(1000)
        except RuntimeError:
            pass
        self._keep_until_done(self._thread)
        self._thread = None
        self._worker = None
        self._plot.clear()
        self._last_overlay_results = None
        self._title_label.setText("Damage pattern")
        self._title_label.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic;")
        self._reads_label.setText("")
        self._btn_load_all.setEnabled(False)
        self._btn_load_all.setText("Load entire node")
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

        from .load_limit_bar import ALL_HARD_CEILING
        from_cache = bool(patterns) and all(p.get("from_cache") for _, p in patterns)     # W63
        is_full = self._current_limit is None or self._current_limit >= ALL_HARD_CEILING
        is_capped = (not from_cache) and (not is_full) and (total >= (self._current_limit or _DMG_READ_LIMIT))

        if not has_data:
            self._title_label.setText(
                f"{name}  -  {total:,} reads (no per-base alignment data)"
            )
        else:
            self._title_label.setText(f"{name}  -  {total:,} reads")
        self._title_label.setStyleSheet(f"color: {C_TEXT.name()};")

        if from_cache:
            self._reads_label.setText(f"all {total:,} reads (precomputed)")
            self._reads_label.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
            self._reads_label.setToolTip(
                "Computed from ALL reads of this node (descendants included): the per-taxon damage counts were "
                "precomputed when the file was written (or by 'fillet add-gui-cache') and are summed here.\n"
                "'Recompute from reads' re-derives the same numbers live from the stored alignments.")
            self._btn_load_all.setEnabled(self._last_db_path is not None)
            self._btn_load_all.setText("Recompute from reads")
        elif is_full:
            self._reads_label.setText("(all reads)")
            self._reads_label.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
            self._reads_label.setToolTip("Full read set loaded.")
            self._btn_load_all.setEnabled(False)
            self._btn_load_all.setText("Entire node loaded")
        elif is_capped:
            self._reads_label.setText("≤400-read preview")
            self._reads_label.setStyleSheet("color: #c8a010; font-size: 8pt;")
            self._reads_label.setToolTip(
                "Damage is computed from a ≤400-read preview for speed.\n"
                "Click 'Load entire node' to reload using every read of the node.\n"
                "The preview is sufficient for most analysis; use full load before exporting."
            )
            self._btn_load_all.setEnabled(self._last_db_path is not None)
            self._btn_load_all.setText("Load entire node")
        else:
            self._reads_label.setText("")
            self._reads_label.setToolTip("")
            self._btn_load_all.setEnabled(False)
            self._btn_load_all.setText("Load entire node")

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

            # Emit per-sample terminal C→T rates for the auth panel.
            # W23: the POOLED rate over the first 5 aligned positions (not position 1 alone: it is 0
            # under local alignment, -T 0, and ~1.5x the pooled rate under whole-read, -T 1), and a
            # sample with fewer than 20 reference-C observations in that window is left out (an empty
            # denominator used to emit 0.0, indistinguishable from "no damage").
            if self._primary_taxid and has_data:
                from fillet.authenticity_spokes import pooled_terminal_from_pattern
                per_sample_ct: dict = {}
                for sid, pat in patterns:
                    _ct5, _ga5 = pooled_terminal_from_pattern(pat)
                    if _ct5 is not None:
                        per_sample_ct[sid] = float(_ct5)
                if per_sample_ct:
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
            self._plot.render_to_svg(path)  # vector (was: pixmap embedded in the SVG)
        else:
            pm = self._plot.render_to_pixmap()
            # QPixmap.save() reports failure (unwritable dir, disk full) by
            # returning False, not by raising.
            if not pm.save(path):
                from qtpy.QtWidgets import QMessageBox
                QMessageBox.warning(self, "Export failed", f"Could not save PNG to:\n{path}")
