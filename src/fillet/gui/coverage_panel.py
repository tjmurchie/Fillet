"""CoveragePanel — reference sequence coverage track viewer for Fillet GUI.

Shows read mapping intervals on reference sequences for a selected taxon,
styled as a genomics-style coverage track.  Uses QGraphicsView for scalable
rendering.
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Tuple

try:
    from qtpy.QtWidgets import (
        QWidget, QVBoxLayout, QHBoxLayout, QLabel, QGraphicsView,
        QGraphicsScene, QGraphicsRectItem, QGraphicsLineItem,
        QGraphicsTextItem, QGraphicsPathItem, QSplitter, QApplication,
    )
    from qtpy.QtGui import (
        QPainter, QColor, QBrush, QPen, QFont, QFontMetrics, QTransform,
        QWheelEvent, QPainterPath,
    )
    from qtpy.QtCore import Qt, QRectF, Signal, QThread, QObject
except ImportError:
    raise

from .explainer_widgets import ExplainerButton   # W41a
from .load_limit_bar import LoadLimitBar, effective_limit   # W57
from .load_guard import LoadSlot, keep_alive_until_finished   # W57, W66
from .main_window import C_BG, C_BORDER, C_TEXT, C_DIM, C_GREEN, C_YELLOW, C_ORANGE, C_RED, C_BLUE, _render_scene_to_svg

# ─── Layout constants ──────────────────────────────────────────────────────────
_ROW_H = 90          # height per reference row (px) — interval bar + density graph
_ROW_GAP = 10        # gap between rows
_LABEL_W = 330       # left gutter (px == scene units: the view is no longer scaled horizontally, W55)
_TEXT_W = 288        # width available to gutter text (the rest holds the right-aligned y-tick labels)
_RIGHT_PAD = 76      # right margin so the "N reads" label never leaves the scene
_TRACK_H = 16        # height of the coverage bar
_DENSITY_H = 40      # height of the read-depth density graph above each track
_TRACK_MARGIN = _DENSITY_H + 4  # interval bar sits below density graph
_AXIS_H = 30         # height of the x-axis at the top
_SUMM_H = 50         # height of summary overview area chart
_MIN_VIEW_W = 800    # minimum scene width
_TICK_INTERVAL = 1000  # try for ticks every ~1000 bp (adjusted to nice numbers)


from ..bp_format import bp_unit_for_span, format_bin_width, format_bp  # noqa: E402
from ..coarse_coverage import (  # noqa: E402
    CUM_THRESHOLDS, assembly_tier, assembly_tier_criterion, assembly_tier_text,
    depth_profile, fmt_depth_x, fmt_pct,
)


def _valid_intervals(intervals, slen: int) -> List[dict]:
    """Interval dicts for usable intervals (a < b), the same filter the row has always used."""
    out = []
    for iv in intervals or []:
        try:
            if not isinstance(iv, dict) or slen == 0:
                continue
            a = int(iv.get("a") or 0)
            b = int(iv.get("b") or 0)
            if a >= b:
                continue
            out.append(iv)
        except Exception:
            continue
    return out


def row_depth_profile(valid_ivs: List[dict], slen: int):
    """Depth-in-x profile of one reference row: the SAME shared function the PDF damage page uses
    (coarse_coverage.depth_profile), so GUI and PDF numbers and binning cannot diverge."""
    return depth_profile([(int(iv["a"]), int(iv["b"])) for iv in valid_ivs], slen)


def _nice_tick(slen: int, target_n: int = 8) -> int:
    """Return a nice tick interval for an axis of length slen."""
    raw = slen / target_n
    exp = 10 ** math.floor(math.log10(raw)) if raw > 0 else 1
    choices = [exp, 2 * exp, 5 * exp, 10 * exp]
    return min(choices, key=lambda c: abs(c - raw))


def _posterior_color(posterior: float) -> QColor:
    from ..posterior_zones import HIGH_MIN, MODERATE_MIN, LOW_MIN   # W55: the one posterior colour scheme
    if posterior >= HIGH_MIN:
        return C_GREEN
    if posterior >= MODERATE_MIN:
        return C_YELLOW
    if posterior >= LOW_MIN:
        return C_ORANGE
    return C_RED


def _fmt_bp(bp: int) -> str:
    """Format base-pair count as human-readable string."""
    if bp >= 1_000_000:
        return f"{bp / 1_000_000:.2f} Mb"
    if bp >= 1_000:
        return f"{bp / 1_000:.1f} kb"
    return f"{bp} bp"


def _coverage_score(subjects: List[dict]) -> tuple:
    """Compute aggregate breadth×evenness score across all subjects.

    Returns (score, mean_breadth, mean_evenness) all in [0, 1].
    Uses up to 1000 bins per reference, weighted by reference length.
    """
    total_w = 0.0
    w_breadth = 0.0
    w_evenness = 0.0
    for subj in subjects:
        slen = int(subj.get("slen") or 0)
        intervals = subj.get("intervals") or []
        if slen <= 0:
            continue
        n_bins = min(slen, 1000)
        pre = subj.get("_depth1000")      # W63: the exact bin depths from the precomputed coverage cache (all reads)
        if pre is not None and len(pre) == n_bins:
            depth = [int(x) for x in pre]
            intervals = ()
        else:
            depth = [0] * n_bins
        for iv in intervals:
            try:
                a = int(iv.get("a") or 0)
                b = int(iv.get("b") or 0)
                if a >= b:
                    continue
                bi_a = max(0, min(n_bins - 1, int((a / slen) * n_bins)))
                bi_b = max(0, min(n_bins - 1, int((b / slen) * n_bins)))
                for bi in range(bi_a, bi_b + 1):
                    depth[bi] += 1
            except Exception:
                continue
        covered = sum(1 for d in depth if d > 0)
        breadth = covered / n_bins
        total_d = sum(depth)
        if total_d == 0 or covered == 0:
            evenness = 0.0
        else:
            sd = sorted(depth)
            n = len(sd)
            gini = sum((2 * i - n - 1) * d for i, d in enumerate(sd, 1)) / (n * total_d)
            evenness = max(0.0, 1.0 - gini)
        w_breadth += breadth * slen
        w_evenness += evenness * slen
        total_w += slen
    if total_w == 0:
        return 0.0, 0.0, 0.0
    mb = w_breadth / total_w
    me = w_evenness / total_w
    return mb * me, mb, me


def _spoke_coverage_value(metrics: Optional[dict], ctx=None) -> Optional[float]:
    """The RELIC Coverage spoke (0-1) of the selected node, from its stored metrics; None when unavailable.

    ``ctx`` is the opened file's SpokeContext (as used by the spider chart): the displayed value (stacking / evenness
    adjusted) follows the file's recorded settings, so an older file whose settings were recorded with the adjustments
    off shows the same value here as on the spider chart."""
    if not metrics:
        return None
    try:
        import math
        from ..authenticity_spokes import coverage_display_value
        v = float(coverage_display_value(metrics, ctx))
        return None if math.isnan(v) else v
    except Exception:
        return None


def _score_tooltip(score: float, breadth: float, evenness: float, n_reads: int = 0,
                   spoke: Optional[float] = None, all_reads: bool = False) -> str:
    """W69: tooltip of the Coverage tab's 'Cov. score' badge (formula unchanged since W2; only the wording is new)."""
    lines = [
        "Cov. score = bin breadth x bin evenness of the reads loaded in this tab (0-1).",
        f"  breadth  = {breadth:.2f}  (fraction of 1,000 bins of the reference hit by at least one read)",
        f"  evenness = {evenness:.2f}  (1 - Gini coefficient of the 1,000 bin depths)",
        f"  score    = {score:.3f}",
        "",
        "It depends on how many reads are loaded: " + (
            "the precomputed coverage of ALL reads of this node is used here." if all_reads else
            f"{n_reads:,} read(s) are loaded now (2,000 by default; raise the cap or use Load entire node to use more). "
            "More reads fill more bins, so the score rises with the read count even for a random source."),
        "",
        "It is NOT the RELIC Coverage spoke of the spider chart and NOT the C score. Those come from the classification: the "
        "spoke compares the observed spread of ALL reads with what random placement would give, and does not grow with the "
        "read count. Compare taxa with the spoke.",
    ]
    if spoke is not None:
        lines += ["", f"RELIC Coverage spoke {spoke:.2f}  (this node, all reads, from the classification)"]
    lines += [
        "",
        "Colour: >= 0.70 green, 0.40-0.70 yellow, 0.20-0.40 orange, < 0.20 red (for this score only).",
    ]
    return "\n".join(lines)


def _score_badge_style(score: float) -> str:
    """Return CSS color for a coverage score badge."""
    if score >= 0.70:
        return "#50b840"   # green
    if score >= 0.40:
        return "#c8a010"   # yellow
    if score >= 0.20:
        return "#e08028"   # orange
    return "#e03838"       # red


# stacking_status values relic_lca.py's summarize_assignments() can actually
# leave on a taxon that survives to the viewer -- "stacking_fp" rows are
# dropped entirely before being written out, so they never reach here.
_STACKING_STATUS_DESCRIPTIONS = {
    "": "not flagged",
    "short_reference_unassessable": "reference too short to assess stacking",
    "stacking_present_but_supported": "stacking present, but sufficient non-stacked evidence remains",
}


# ─── Async loader ─────────────────────────────────────────────────────────────

_COV_READ_LIMIT = 2000   # DEFAULT max reads to fetch for coverage panel (W57: raise it, or load the entire node, from the header bar)
_COV_CAPS = (2000, 20000, 50000)


class _CovWorker(QObject):
    finished     = Signal(dict)
    error        = Signal(str)
    progress     = Signal(int, int)   # (current_step, total_steps)
    reads_ready  = Signal(int)        # emitted after reads are fetched, with the count

    def __init__(self, db_path: str, taxids: List[str], selected_samples: Optional[List[str]],
                 limit: int = _COV_READ_LIMIT, use_cache: bool = True):
        super().__init__()
        self._db_path = db_path
        self._taxids = taxids
        self._selected = selected_samples
        self._limit = int(limit)
        self._use_cache = use_cache      # W63: default view served from the precomputed coverage cache when present
        self.db_con = None            # set once run() opens its own sqlite connection
        self._cancelled = False

    def cancel(self) -> None:
        """Abort this worker's in-flight query, if any, right now.

        sqlite3.Connection.interrupt() is documented as safe to call from a
        different thread than the one executing the query -- unlike
        QThread.requestInterruption() (which nothing in db.reads()/db.coverage()
        ever polls for), this actually stops a long-running SQL query
        mid-flight instead of letting it run to completion in the background
        while a newer load for the same panel has already started (2026-09-22:
        this was the real cause of "coverage loads fine but alignment/damage
        go slow/stuck" after rapid re-selection -- concurrent orphaned queries
        piling up against the same large/NFS-hosted .fillet file).
        """
        self._cancelled = True
        con = self.db_con
        if con is not None:
            try:
                con.interrupt()
            except Exception:
                pass

    def run(self) -> None:
        import logging
        _log = logging.getLogger("fillet.gui.coverage")
        _log.debug("_CovWorker starting taxids=%s", self._taxids)
        try:
            from ..viewer_sqlite import ViewerDB
            db = ViewerDB(self._db_path)
            self.db_con = db.con
            try:
                self.progress.emit(0, 4)
                if self._use_cache and hasattr(db, "coverage_cache_view"):
                    # W63: exact all-read view from the precomputed per-reference tables; None (no/stale/partial
                    # cache, virtual node, any error) falls through to the live read-capped path below.
                    _cached = db.coverage_cache_view(self._taxids, self._selected)
                    if _cached is not None:
                        self.reads_ready.emit(int(_cached.get("total_reads", 0)))
                        self.progress.emit(4, 4)
                        self.finished.emit(_cached)
                        return
                # None = no filter active (show everything); [] = the user
                # explicitly unchecked every sample (show nothing) -- these
                # are NOT the same thing, a truthy check here collapsed them
                # (same bug class already fixed in damage_panel.py's _DmgWorker).
                if self._selected is None:
                    reads_cov = db.coverage(self._taxids, sample="__ALL__", limit=self._limit)
                    self.reads_ready.emit(reads_cov.get("total_reads", 0))
                    self.progress.emit(3, 4)
                    cov = reads_cov
                elif not self._selected:
                    self.reads_ready.emit(0)
                    self.progress.emit(3, 4)
                    cov = {"subjects": [], "total_reads": 0}
                else:
                    # Scope the query to exactly the selected samples (SQL
                    # sample_id IN (...)) rather than fetching "__ALL__" under
                    # the same global limit and filtering in Python afterward
                    # -- with ordered=False, the cap could be entirely consumed
                    # by OTHER (deselected) samples' rows before the query ever
                    # reached the selected sample's own reads, silently
                    # showing "no data" for a selection that actually has
                    # plenty of real reads.
                    reads = db.reads(self._taxids, sample=list(self._selected), limit=self._limit,
                                     descendants=True, ordered=False)
                    self.progress.emit(2, 4)
                    self.reads_ready.emit(len(reads))   # let UI update title
                    self.progress.emit(3, 4)
                    subjects: Dict[str, dict] = {}
                    for r in reads:
                        sid = r.get("best_subject_id") or ""
                        if not sid:
                            continue
                        if sid not in subjects:
                            subjects[sid] = {
                                "subject_id": sid,
                                "name": r.get("best_hit_name") or sid,
                                "slen": r.get("best_slen") or 0,
                                "intervals": [],
                            }
                        a = r.get("best_sstart") or 0
                        b = r.get("best_send") or 0
                        if a and b:
                            subjects[sid]["intervals"].append({
                                "a": int(min(a, b)),
                                "b": int(max(a, b)),
                                "posterior": float(r.get("posterior") or 0),
                                "read_id": r.get("read_id") or "",
                            })
                    sorted_subs = sorted(subjects.values(),
                                         key=lambda x: len(x["intervals"]), reverse=True)
                    cov = {"subjects": sorted_subs[:10], "all_subjects": sorted_subs,
                           "total_reads": len(reads)}
                self.progress.emit(4, 4)
                _log.debug("_CovWorker done: %d subjects", len(cov.get("subjects") or []))
                self.finished.emit(cov)
            finally:
                db.con.close()
        except Exception as exc:
            if self._cancelled:
                # Expected: cancel() called interrupt() on our own connection to
                # abort this query for a newer selection -- not a real error,
                # stay quiet (no error signal, no scary message on screen).
                _log.debug("_CovWorker cancelled (interrupted) for taxids=%s", self._taxids)
                return
            import traceback as _tb
            _log.error("_CovWorker error: %s\n%s", exc, _tb.format_exc())
            self.error.emit(str(exc))


class _CovRun:
    """W57: one load (worker + its QThread) as seen by load_guard.LoadSlot (cancel / isRunning / wait)."""

    def __init__(self, worker: "_CovWorker", thread) -> None:
        self.worker = worker
        self.thread = thread

    def cancel(self) -> None:
        try:
            self.worker.cancel()
        except Exception:
            pass

    def isRunning(self) -> bool:
        try:
            return bool(self.thread.isRunning())
        except RuntimeError:        # underlying C++ thread already deleted
            return False

    def wait(self, msecs: int = 3000) -> None:
        try:
            self.thread.wait(msecs)
        except RuntimeError:
            pass


# ─── Multi-node coverage overlay loader ───────────────────────────────────────

class _CovOverlayLoader(QObject):
    """Chains N _CovWorker calls sequentially; emits all_done when complete."""
    all_done = Signal(list)   # List[Tuple[str, QColor, dict]]  (name, color, cov_dict)
    progress = Signal(int, int)

    def __init__(
        self,
        groups: List[Tuple],           # (name, QColor, taxids)
        db_path: str,
        selected_samples: Optional[List[str]],
        parent=None,
    ):
        super().__init__(parent)
        self._groups = list(groups)
        self._db_path = db_path
        self._selected = selected_samples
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
        except RuntimeError:
            pass

    def _start_next(self) -> None:
        if self._cancelled or self._idx >= len(self._groups):
            if not self._cancelled:
                self.all_done.emit(list(self._results))
            return
        name, color, taxids = self._groups[self._idx]
        thread = QThread()                       # W66: unparented + process-wide graveyard (see load_guard)
        keep_alive_until_finished(thread)
        worker = _CovWorker(self._db_path, taxids, self._selected)
        worker.moveToThread(thread)
        thread.started.connect(worker.run)
        worker.finished.connect(
            lambda cov, _n=name, _c=color: self._on_group_done(_n, _c, cov)
        )
        worker.error.connect(self._on_group_error)
        worker.finished.connect(thread.quit)
        worker.error.connect(thread.quit)
        # W66: worker is NOT deleteLater()-ed from the thread (the destructor would run in the worker thread and deadlock on the GIL against a main-thread QObject.connect); Python frees it on the GUI thread
        thread.finished.connect(thread.deleteLater)
        # W60: keep every chained loader thread referenced until its own `finished` fires (overwriting self._thread
        # while the previous thread is still inside run() -> "QThread: Destroyed while thread is still running" abort).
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

    def _on_group_done(self, name: str, color, cov: dict) -> None:
        if self._cancelled:
            return
        self._results.append((name, color, cov))
        self._idx += 1
        self.progress.emit(self._idx, len(self._groups))
        self._start_next()

    def _on_group_error(self, msg: str) -> None:
        if self._cancelled:
            return
        import logging
        logging.getLogger("fillet.gui.coverage").warning("Overlay group %d error: %s", self._idx, msg)
        self._idx += 1
        self._start_next()


# ─── Coverage graphics view ────────────────────────────────────────────────────

class CoverageGraphicsView(QGraphicsView):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._scene = QGraphicsScene(self)
        self.setScene(self._scene)
        self.setRenderHint(QPainter.Antialiasing)
        self.setBackgroundBrush(QBrush(C_BG))
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self.setTransformationAnchor(QGraphicsView.AnchorUnderMouse)
        self._font_scale: float = 1.0
        self._last_subjects: Optional[List[dict]] = None
        self.read_cap_text: str = f"{_COV_READ_LIMIT:,}"   # W57: set by the panel for the footnote tooltip
        self._last_taxon_name: str = ""
        self._row_geom: Dict[str, tuple] = {}       # W41a: subject_id -> (row y, track width, reference length)
        self._hl_item = None                         # W41a: highlight rectangle of the alignment window's view
        self._hl_request: Optional[tuple] = None     # (acc, start1, end1), re-applied after every redraw
        self._update_fonts()

    def _update_fonts(self) -> None:
        s = self._font_scale
        self._label_font = QFont("Segoe UI", max(1, int(9 * s)))
        self._axis_font = QFont("Consolas", max(1, int(8 * s)))
        self._small_font = QFont("Consolas", max(1, int(6 * s)))
        self._bold_font = QFont("Segoe UI", max(1, int(7 * s)), QFont.Bold)
        self._dim_font = QFont("Segoe UI", max(1, int(7 * s)))

    def _track_width(self) -> int:
        """W55: tracks are laid out at 1 scene unit == 1 px (no horizontal view scaling), so the label gutter is a
        FIXED pixel width and gutter text can never run over the tracks, at any panel width."""
        return max(_MIN_VIEW_W - _LABEL_W - _RIGHT_PAD, self.viewport().width() - _LABEL_W - _RIGHT_PAD)

    def _gutter_item(self, text: str, font: QFont, colour, x: float, y: float, tooltip: str = "",
                     width: float = _TEXT_W):
        """A single-line gutter label elided (with an ellipsis) to ``width`` px; the full text is the tooltip."""
        from qtpy.QtGui import QFontMetrics
        shown = QFontMetrics(font).elidedText(text, Qt.ElideRight, int(width))
        it = QGraphicsTextItem(shown)
        it.setFont(font)
        it.setDefaultTextColor(colour)
        it.setPos(x, y)
        it.setFlag(it.ItemIgnoresTransformations, True)
        it.setZValue(2)
        if tooltip or shown != text:
            it.setToolTip(tooltip or text)
        return it

    def resizeEvent(self, ev) -> None:
        super().resizeEvent(ev)
        # re-lay-out the scene for the new width (debounced: a drag fires many resize events)
        if (self._last_subjects is not None and getattr(self, "_laid_kind", "single") == "single"
                and abs(self._track_width() - getattr(self, "_laid_track_w", 0)) > 8):
            from qtpy.QtCore import QTimer
            if getattr(self, "_relayout_timer", None) is None:
                self._relayout_timer = QTimer(self)
                self._relayout_timer.setSingleShot(True)
                self._relayout_timer.timeout.connect(self._relayout)
            self._relayout_timer.start(150)

    def _relayout(self) -> None:
        if (self._last_subjects is not None and getattr(self, "_laid_kind", "single") == "single"
                and abs(self._track_width() - getattr(self, "_laid_track_w", 0)) > 8):
            self.load_coverage(self._last_subjects, self._last_taxon_name)

    def refresh_theme(self) -> None:
        """Re-apply the current C_* palette (background + rebuild the scene)."""
        self.setBackgroundBrush(QBrush(C_BG))
        if self._last_subjects is not None:
            self.load_coverage(self._last_subjects, self._last_taxon_name)

    def set_font_scale(self, v: float) -> None:
        self._font_scale = v
        self._update_fonts()
        if self._last_subjects is not None:
            self.load_coverage(self._last_subjects, self._last_taxon_name)

    def wheelEvent(self, event: QWheelEvent) -> None:
        try:
            if event.modifiers() & Qt.ControlModifier:
                delta = event.angleDelta()
                factor = 1.15 if (delta is not None and delta.y() > 0) else 1.0 / 1.15
                # Clamp horizontal zoom to [1x (= fit, so the pixel-width gutter never shrinks), 200x]
                cur_sx = self.transform().m11()
                new_sx = cur_sx * factor
                if 1.0 <= new_sx <= 200.0:
                    self.scale(factor, 1.0)
                event.accept()
            else:
                super().wheelEvent(event)
        except Exception:
            super().wheelEvent(event)

    def load_coverage(self, subjects: List[dict], taxon_name: str) -> None:
        self._last_subjects = subjects
        self._last_taxon_name = taxon_name
        self._laid_kind = "single"
        self._scene.clear()
        self._row_geom = {}
        self._hl_item = None
        # 2026-09-22 fix (real freeze reproduced live via py-spy on a running
        # session, not guessed): QGraphicsScene's default index method
        # (BspTreeIndex) incrementally rebuilds its spatial index on EVERY
        # single addItem() call. A taxon whose reads concentrate on a small
        # number of loci (typical for aDNA -- a handful of conserved
        # mitochondrial regions) can mean thousands of per-read interval
        # rectangles added one at a time below, which made the BSP index
        # itself the real bottleneck -- not the interval count alone, and not
        # anything in this session's earlier worker-cancellation fix (that
        # code path had already finished; this hang is 100% inside synchronous
        # main-thread drawing). NoIndex during the bulk add, restored after,
        # is Qt's own documented fix for exactly this pattern.
        self._scene.setItemIndexMethod(QGraphicsScene.NoIndex)
        if not subjects:
            lbl = QGraphicsTextItem("No coverage data\n(requires inspection-format BLAST)")
            lbl.setDefaultTextColor(C_DIM)
            lbl.setFont(QFont("Segoe UI", 10))
            self._scene.addItem(lbl)
            self.fitInView(self._scene.itemsBoundingRect().adjusted(-10, -10, 10, 10),
                           Qt.KeepAspectRatio)
            self._scene.setItemIndexMethod(QGraphicsScene.BspTreeIndex)
            return

        # Use the longest reference as the scale baseline
        max_slen = max((s.get("slen") or 1) for s in subjects) if subjects else 1
        track_w = self._track_width()                 # W55: fixed-px gutter, 1 scene unit == 1 px
        self._laid_track_w = track_w
        scene_w = _LABEL_W + track_w + _RIGHT_PAD

        # Draw x-axis at top; get back tick x positions for grid lines
        tick_xs = self._draw_axis(max_slen, track_w)

        # Compact overview of all references
        y = self._draw_summary(subjects, max_slen, track_w, taxon_name=taxon_name)

        # Draw each reference row; processEvents keeps UI responsive for large numbers of rows
        from qtpy.QtWidgets import QApplication as _QApp
        for i, subj in enumerate(subjects):
            self._draw_row(subj, max_slen, track_w, y)
            y += _ROW_H + _ROW_GAP
            if i % 3 == 0:
                _QApp.processEvents()

        total_h = y + 10
        self._scene.setSceneRect(QRectF(0, 0, scene_w, total_h))

        # Draw grid lines from axis down through all rows
        self._draw_grid_lines(tick_xs, total_h)

        # Restore normal spatial indexing now that bulk-add is done -- scene
        # is effectively static after this (view-only), so BspTreeIndex is
        # back to being a net win for any hit-testing/selection Qt does.
        self._scene.setItemIndexMethod(QGraphicsScene.BspTreeIndex)

        # W55: no horizontal fit-scaling any more (the scene is laid out at viewport width, 1 unit == 1 px)
        self.resetTransform()
        self.verticalScrollBar().setValue(0)
        if self._hl_request is not None:
            self.highlight_window(*self._hl_request)

    def highlight_window(self, acc: str, start1: int, end1: int, scroll: bool = True) -> bool:
        """W41a: mark 1-based ``start1..end1`` of reference ``acc`` (the alignment window's current view) on its row.
        Remembered and re-applied after a redraw; returns False when that reference has no row here (yet)."""
        from qtpy.QtWidgets import QGraphicsRectItem
        self._hl_request = (acc, int(start1), int(end1))
        if self._hl_item is not None:
            try:
                self._scene.removeItem(self._hl_item)
            except Exception:
                pass
            self._hl_item = None
        geom = self._row_geom.get(acc)
        if geom is None:     # tolerate a version suffix difference (NC_000001.1 vs NC_000001)
            base = acc.split(".")[0]
            for k, v in self._row_geom.items():
                if k.split(".")[0] == base:
                    geom = v
                    break
        if geom is None:
            return False
        y, ref_w, slen = geom
        slen = max(1, slen)
        a = max(0.0, min(1.0, (int(start1) - 1) / slen))
        b = max(a, min(1.0, int(end1) / slen))
        x = _LABEL_W + a * ref_w
        w = max(2.0, (b - a) * ref_w)
        hl = QGraphicsRectItem(x, y, w, _ROW_H)
        col = QColor(C_TEXT)
        col.setAlpha(190)
        hl.setPen(QPen(col, 1.5))
        fill = QColor(C_TEXT)
        fill.setAlpha(36)
        hl.setBrush(QBrush(fill))
        hl.setZValue(5)
        hl.setToolTip(f"Alignment window view: {acc}:{int(start1):,}-{int(end1):,}")
        self._scene.addItem(hl)
        self._hl_item = hl
        if scroll:
            self.ensureVisible(hl, 40, 20)
        return True

    def clear_highlight(self) -> None:
        self._hl_request = None
        if self._hl_item is not None:
            try:
                self._scene.removeItem(self._hl_item)
            except Exception:
                pass
            self._hl_item = None

    def load_coverage_multi(
        self,
        groups: List[Tuple],   # (node_name, QColor, subjects_list)
        max_per_node: int = 5,
    ) -> None:
        """Overlay view: show coverage tracks for multiple nodes, separated by colored headers."""
        self._laid_kind = "multi"
        self._scene.clear()
        self._row_geom = {}
        self._hl_item = None
        # See load_coverage()'s matching comment -- same BSP-index-per-addItem
        # bulk-insert fix, same reasoning (this overlay view can add even more
        # items cumulatively across groups).
        self._scene.setItemIndexMethod(QGraphicsScene.NoIndex)
        if not groups:
            lbl = QGraphicsTextItem("No coverage data")
            lbl.setDefaultTextColor(C_DIM)
            lbl.setFont(QFont("Segoe UI", 10))
            self._scene.addItem(lbl)
            self._scene.setItemIndexMethod(QGraphicsScene.BspTreeIndex)
            return

        # Compute global max_slen across all groups
        max_slen = 1
        for _, _, subjects in groups:
            for s in (subjects or []):
                slen = s.get("slen") or 1
                if slen > max_slen:
                    max_slen = slen

        track_w = self._track_width()
        self._laid_track_w = track_w
        scene_w = _LABEL_W + track_w + _RIGHT_PAD
        tick_xs = self._draw_axis(max_slen, track_w)

        y = _AXIS_H
        _HDR_H = 28  # section header height
        from qtpy.QtWidgets import QApplication as _QApp

        for node_name, color, subjects in groups:
            subjects = (subjects or [])[:max_per_node]
            # Colored section header
            hdr_bg = QColor(color)
            hdr_bg.setAlphaF(0.18)
            hdr_rect = QGraphicsRectItem(0, y, scene_w, _HDR_H)
            hdr_rect.setBrush(QBrush(hdr_bg))
            hdr_rect.setPen(QPen(Qt.NoPen))
            self._scene.addItem(hdr_rect)
            # Left color stripe
            stripe = QGraphicsRectItem(0, y, 4, _HDR_H)
            stripe.setBrush(QBrush(color))
            stripe.setPen(QPen(Qt.NoPen))
            self._scene.addItem(stripe)
            # Node name label
            hdr_lbl = QGraphicsTextItem(node_name[:50])
            hdr_lbl.setFont(self._bold_font)
            hdr_lbl.setDefaultTextColor(color)
            hdr_lbl.setPos(8, y + 4)
            hdr_lbl.setFlag(hdr_lbl.ItemIgnoresTransformations, True)
            self._scene.addItem(hdr_lbl)
            y += _HDR_H

            if not subjects:
                no_data = QGraphicsTextItem("  No coverage data for this node")
                no_data.setFont(self._dim_font)
                no_data.setDefaultTextColor(C_DIM)
                no_data.setPos(0, y)
                no_data.setFlag(no_data.ItemIgnoresTransformations, True)
                self._scene.addItem(no_data)
                y += _ROW_H
            else:
                for i, subj in enumerate(subjects):
                    self._draw_row(subj, max_slen, track_w, y)
                    y += _ROW_H + _ROW_GAP
                    if i % 3 == 0:
                        _QApp.processEvents()

            y += 4  # gap between groups

        total_h = y + 10
        self._scene.setSceneRect(QRectF(0, 0, scene_w, total_h))
        self._draw_grid_lines(tick_xs, total_h)
        self._scene.setItemIndexMethod(QGraphicsScene.BspTreeIndex)
        self.resetTransform()
        self.verticalScrollBar().setValue(0)

    def _draw_axis(self, slen: int, track_w: int) -> List[float]:
        """Draw x-axis ticks and labels. Returns list of tick x positions in scene coords."""
        # "genome position (bp)" label at top-left of axis row
        pos_lbl = QGraphicsTextItem("genome position (bp)")
        pos_lbl.setFont(self._axis_font)
        pos_lbl.setDefaultTextColor(C_DIM)
        pos_lbl.setPos(_LABEL_W, 0)
        pos_lbl.setFlag(pos_lbl.ItemIgnoresTransformations, True)
        self._scene.addItem(pos_lbl)

        # Baseline
        line = QGraphicsLineItem(_LABEL_W, _AXIS_H - 4, _LABEL_W + track_w, _AXIS_H - 4)
        line.setPen(QPen(C_BORDER, 1))
        self._scene.addItem(line)

        tick = _nice_tick(slen)
        tick_xs: List[float] = []
        pos = 0
        while pos <= slen:
            x = _LABEL_W + (pos / slen) * track_w
            tick_xs.append(x)

            tick_line = QGraphicsLineItem(x, _AXIS_H - 8, x, _AXIS_H - 4)
            tick_line.setPen(QPen(C_BORDER, 1))
            self._scene.addItem(tick_line)

            lbl_text = format_bp(pos, bp_unit_for_span(slen))   # shared with the PDF (bp_format)
            lbl = QGraphicsTextItem(lbl_text)
            lbl.setFont(self._axis_font)
            lbl.setDefaultTextColor(C_DIM)
            lbl.setPos(x - lbl.boundingRect().width() / 2, 0)
            lbl.setFlag(lbl.ItemIgnoresTransformations, True)
            self._scene.addItem(lbl)
            pos += tick

        return tick_xs

    def _draw_grid_lines(self, tick_xs: List[float], total_h: float) -> None:
        """Draw semi-transparent vertical grid lines at each tick position."""
        from .theme_sync import map_colour as _tc   # W33: scene chrome follows the active theme
        grid_color = QColor(_tc("#2c3a4a"))
        grid_color.setAlpha(60)
        grid_pen = QPen(grid_color, 0.5)
        grid_pen.setStyle(Qt.DotLine)
        for x in tick_xs:
            gl = QGraphicsLineItem(x, _AXIS_H, x, total_h)
            gl.setPen(grid_pen)
            gl.setZValue(-1)   # behind everything else
            self._scene.addItem(gl)

    def _draw_summary(self, subjects: List[dict], total_max_slen: int, track_w: int,
                      taxon_name: str = "") -> float:
        """Draw a filled area chart overview of all reference sequences. Returns height used."""
        _SUMM_Y = _AXIS_H + 2

        # Label in left column: "Coverage Summary" with taxon name as tooltip
        n_refs = len(subjects)
        lbl_text = "Coverage Summary"
        lbl = QGraphicsTextItem(lbl_text)
        lbl.setFont(self._bold_font)
        lbl.setDefaultTextColor(C_TEXT)
        lbl.setPos(2, _SUMM_Y)
        lbl.setFlag(lbl.ItemIgnoresTransformations, True)
        tip_text = (
            f"Coverage summary for {taxon_name or 'selected taxon'}.\n"
            f"{n_refs} reference sequence{'s' if n_refs != 1 else ''}.\n"
            "Area chart shows aggregated read depth across all references.\n"
            "Coloured stripes at base show posterior probability of reads at each position:\n"
            "  green = high posterior (≥0.9)\n"
            "  yellow = moderate (0.7–0.9)\n"
            "  orange = uncertain (0.5–0.7)\n"
            "  red = low posterior (<0.5)\n"
            "Scroll down to see per-reference detail tracks."
        )
        lbl.setToolTip(tip_text)
        self._scene.addItem(lbl)

        # Taxon name sub-label
        if taxon_name:
            name_lbl = self._gutter_item(taxon_name, self._dim_font, C_DIM, 2, _SUMM_Y + 14,
                                         tooltip=taxon_name + "\n\n" + tip_text)   # W55: elided to the gutter
            self._scene.addItem(name_lbl)

        # Background bar
        bg = QGraphicsRectItem(_LABEL_W, _SUMM_Y, track_w, _SUMM_H)
        from .theme_sync import map_colour as _tc
        bg.setBrush(QBrush(QColor(_tc("#0d1117"))))
        bg.setPen(QPen(C_BORDER, 0.5))
        bg.setToolTip(tip_text)
        self._scene.addItem(bg)

        if total_max_slen <= 0:
            return _SUMM_Y + _SUMM_H + 12

        # Build depth array across all subjects (aggregate)
        n_bins = min(1000, int(track_w))
        if n_bins < 1:
            n_bins = 1
        depth = [0.0] * n_bins

        for subj in subjects:
            slen = int(subj.get("slen") or total_max_slen)
            if slen <= 0:
                continue
            allv = subj.get("_ivs")
            if allv is not None:
                # W63: ALL valid intervals of a cached view (vectorised, the same int((a / L) * n_bins) binning)
                import numpy as _np
                lo_, hi_ = allv
                if len(lo_):
                    ba_ = _np.clip(_np.trunc((_np.asarray(lo_, dtype=_np.float64) / total_max_slen) * n_bins).astype(_np.int64), 0, n_bins - 1)
                    bb_ = _np.clip(_np.trunc((_np.asarray(hi_, dtype=_np.float64) / total_max_slen) * n_bins).astype(_np.int64), 0, n_bins - 1)
                    dd_ = _np.cumsum(_np.bincount(ba_, minlength=n_bins + 1)[:n_bins + 1]
                                     - _np.bincount(bb_ + 1, minlength=n_bins + 1)[:n_bins + 1])[:n_bins]
                    for bi in range(n_bins):
                        depth[bi] += float(dd_[bi])
                continue
            intervals = subj.get("intervals") or []
            for iv in intervals:
                try:
                    a = int(iv.get("a") or 0)
                    b = int(iv.get("b") or 0)
                    if a >= b:
                        continue
                    bi_a = max(0, min(n_bins - 1, int((a / total_max_slen) * n_bins)))
                    bi_b = max(0, min(n_bins - 1, int((b / total_max_slen) * n_bins)))
                    for bi in range(bi_a, bi_b + 1):
                        depth[bi] += 1
                except Exception:
                    continue

        max_depth = max(depth) if depth else 1
        if max_depth == 0:
            max_depth = 1

        base_y = _SUMM_Y + _SUMM_H - 6   # bottom of area chart (leave 6px for posterior stripe)
        chart_h = _SUMM_H - 6 - 2        # usable height for depth chart

        # Build filled area path
        bin_w = track_w / n_bins
        area_path = QPainterPath()
        area_path.moveTo(_LABEL_W, base_y)
        for bi in range(n_bins):
            bx = _LABEL_W + bi * bin_w
            scaled = (depth[bi] / max_depth) * chart_h
            area_path.lineTo(bx, base_y - scaled)
        area_path.lineTo(_LABEL_W + track_w, base_y)
        area_path.closeSubpath()

        fill_color = QColor("#1565c0")
        fill_color.setAlphaF(0.6)
        area_item = QGraphicsPathItem(area_path)
        area_item.setBrush(QBrush(fill_color))
        area_item.setPen(QPen(Qt.NoPen))
        area_item.setToolTip(tip_text)
        self._scene.addItem(area_item)

        # Crest line on top of area
        crest_path = QPainterPath()
        first = True
        for bi in range(n_bins):
            bx = _LABEL_W + bi * bin_w
            scaled = (depth[bi] / max_depth) * chart_h
            if first:
                crest_path.moveTo(bx, base_y - scaled)
                first = False
            else:
                crest_path.lineTo(bx, base_y - scaled)
        crest_item = QGraphicsPathItem(crest_path)
        crest_pen = QPen(C_BLUE, 1.0)
        crest_item.setPen(crest_pen)
        crest_item.setBrush(QBrush(Qt.NoBrush))
        self._scene.addItem(crest_item)

        # Posterior colored stripes at the base of the area chart (6px tall)
        stripe_y = base_y
        for subj in subjects:
            slen = int(subj.get("slen") or total_max_slen)
            if slen <= 0:
                continue
            intervals = subj.get("intervals") or []
            for iv in intervals:
                try:
                    a = int(iv.get("a") or 0)
                    b = int(iv.get("b") or 0)
                    if a >= b:
                        continue
                    ix = _LABEL_W + (a / total_max_slen) * track_w
                    iw = max(1.0, (b - a) / total_max_slen * track_w)
                    post = float(iv.get("posterior") or 0)
                    color = _posterior_color(post)
                    bar = QGraphicsRectItem(ix, stripe_y, iw, 6)
                    bar.setBrush(QBrush(color))
                    bar.setPen(QPen(Qt.NoPen))
                    bar.setOpacity(0.75)
                    self._scene.addItem(bar)
                except Exception:
                    continue

        return _SUMM_Y + _SUMM_H + 12

    def _draw_row(self, subj: dict, max_slen: int, track_w: int, y: float) -> None:
        slen = int(subj.get("slen") or max_slen or 1)
        name = str(subj.get("name") or subj.get("subject_id") or "?")
        intervals = subj.get("intervals") or []
        self._row_geom[str(subj.get("subject_id") or "")] = (
            y, (slen / max_slen) * track_w if max_slen > 0 else track_w, slen)     # W41a: for highlight_window

        # Build label with reference length
        raw_name = name[:35] + "…" if len(name) > 35 else name
        bp_str = f"{slen:,} bp"
        label = f"{raw_name} — {bp_str}"

        # Semi-transparent background rectangle behind label
        from .theme_sync import map_colour as _tc
        lbl_bg_color = QColor(_tc("#131a28"))
        lbl_bg_color.setAlphaF(0.85)
        # We draw the bg rect first; its height covers the full row
        lbl_bg = QGraphicsRectItem(0, y, _LABEL_W - 2, _ROW_H)
        lbl_bg.setBrush(QBrush(lbl_bg_color))
        lbl_bg.setPen(QPen(Qt.NoPen))
        lbl_bg.setZValue(1)
        self._scene.addItem(lbl_bg)

        # W55: the label is elided to the fixed gutter (tooltip = full name + length), never wider than the gutter
        _genes_txt = subj.get("_genes_text") or ""          # W65: per-gene reads / breadth / depth (stored annotations)
        lbl = self._gutter_item(f"{name} — {bp_str}", self._label_font, C_TEXT, 2, y + 2,
                                tooltip=f"{name}\n{bp_str}" + (f"\n\n{_genes_txt}" if _genes_txt else ""))
        self._scene.addItem(lbl)

        # Per-row coverage score badge (breadth × evenness)
        ref_score, ref_breadth, ref_evenness = _coverage_score([subj])
        score_color = QColor(_score_badge_style(ref_score))
        score_lbl = QGraphicsTextItem(f"cov={ref_score:.2f}")
        score_lbl.setFont(self._axis_font)
        score_lbl.setDefaultTextColor(score_color)
        score_lbl.setPos(2, y + 18)
        score_lbl.setFlag(score_lbl.ItemIgnoresTransformations, True)
        score_lbl.setZValue(2)
        score_lbl.setToolTip(
            f"Per-reference coverage score\n"
            f"  breadth  = {ref_breadth:.2f}\n"
            f"  evenness = {ref_evenness:.2f}\n"
            f"  score    = {ref_score:.3f}"
        )
        self._scene.addItem(score_lbl)

        ref_w = (slen / max_slen) * track_w if max_slen > 0 else track_w

        # ── Density graph (depth histogram) ──────────────────────────────────
        # Depth (x) per bin -- the same shared profile as the PDF damage-page panel
        # (coarse_coverage.depth_profile: adaptive bins, Poisson band, cumulative >=1/3/10x).
        valid_ivs = _valid_intervals(intervals, slen)
        _cached_row = subj.get("from_cache") and "_prof" in subj          # W63: profile over ALL reads, precomputed
        n_valid_reads = int(subj.get("n_valid") or 0) if _cached_row else len(valid_ivs)
        prof = subj["_prof"] if _cached_row else row_depth_profile(valid_ivs, slen)
        depth_x = prof["depth_x"] if prof else []
        n_bins = len(depth_x) or 1
        mean_d = prof["mean_depth"] if prof else 0.0
        band_lo = prof["band_lo"] if prof else 0.0
        band_hi = prof["band_hi"] if prof else 0.0
        # y scale (x): 1x reference always visible; headroom keeps data under the corner inset
        y_max = max(max(depth_x, default=0.0), band_hi, 1.15) * 1.12
        if depth_x:
            k_ = max(1, int(round(len(depth_x) * 0.24)))
            y_max = max(y_max, max(depth_x[-k_:] + [band_hi, 1.0]) / 0.5)   # keep data below the inset
        density_y = y + 2
        bin_w = ref_w / n_bins

        def _yy(v: float) -> float:
            return density_y + _DENSITY_H - min(1.0, v / y_max) * _DENSITY_H

        if prof:
            # Poisson/uniform expectation band (mean +/- 2 sd) behind the data
            band = QGraphicsRectItem(_LABEL_W, _yy(band_hi), ref_w, max(0.5, _yy(band_lo) - _yy(band_hi)))
            band.setBrush(QBrush(QColor(154, 165, 177, 80)))
            band.setPen(QPen(Qt.NoPen))
            band.setToolTip("Expected depth range (mean ± 2 sd) if the same reads were placed uniformly at random")
            self._scene.addItem(band)
            # empty bins shaded red as before
            for bi, d in enumerate(depth_x):
                if d <= 1e-12:
                    gap = QGraphicsRectItem(_LABEL_W + bi * bin_w, density_y, bin_w + 0.5, _DENSITY_H)
                    gap.setBrush(QBrush(QColor(217, 83, 79, 40)))
                    gap.setPen(QPen(Qt.NoPen))
                    self._scene.addItem(gap)
        depth_color = QColor("#2a6496")
        for bi, d in enumerate(depth_x):
            if d <= 1e-12:
                continue
            bh = max(1.0, (min(d, y_max) / y_max) * _DENSITY_H)
            bx = _LABEL_W + bi * bin_w
            bar = QGraphicsRectItem(bx, density_y + _DENSITY_H - bh, bin_w + 0.5, bh)
            bar.setBrush(QBrush(depth_color))
            bar.setPen(QPen(Qt.NoPen))
            bar.setOpacity(0.7)
            bar.setToolTip(f"{d:.3g}× in this {format_bin_width(prof['bin_bp'])} bin")
            self._scene.addItem(bar)
        if prof:
            for val, style, col in ((mean_d, Qt.DashLine, QColor("#888888")), (1.0, Qt.DotLine, QColor("#dddddd"))):
                ln = QGraphicsLineItem(_LABEL_W, _yy(val), _LABEL_W + ref_w, _yy(val))
                pn = QPen(col, 0.8)
                pn.setStyle(style)
                ln.setPen(pn)
                ln.setToolTip(f"{'mean depth' if val == mean_d else '1×'} ({val:.3g}×)")
                self._scene.addItem(ln)
            # Corner inset: fraction of bases at >= 1x / 3x / 10x (bars drawn in the unused top-right)
            ins_w = ref_w * 0.24
            ins_x = _LABEL_W + ref_w - ins_w - 2
            # W55: a short reference (a few px wide) has no room for the inset, and its labels would spill left
            # over the gutter text; the same numbers are in the stats block / tooltip, so skip it there
            for r, t in enumerate(CUM_THRESHOLDS if ref_w >= 200 else ()):
                frac = float(prof["cum"][t])
                by = density_y + 1 + r * 6
                bg_ = QGraphicsRectItem(ins_x, by, ins_w, 4)
                bg_.setBrush(QBrush(QColor(228, 232, 236, 90)))
                bg_.setPen(QPen(Qt.NoPen))
                self._scene.addItem(bg_)
                fg_ = QGraphicsRectItem(ins_x, by, ins_w * frac, 4)
                fg_.setBrush(QBrush(QColor("#2a6496")))
                fg_.setPen(QPen(Qt.NoPen))
                fg_.setToolTip(f"{fmt_pct(frac)} of bases covered at ≥{t}×")
                self._scene.addItem(fg_)
                il = QGraphicsTextItem(f"≥{t}× {fmt_pct(frac)}")
                il.setFont(self._small_font)
                il.setDefaultTextColor(C_DIM)
                il.setFlag(il.ItemIgnoresTransformations, True)
                il.setPos(ins_x - il.boundingRect().width() - 2, by - 5)
                self._scene.addItem(il)
            # Fixed 4-line stats block under the cov= badge, same line structure/wording as the
            # PDF header: mean depth / bases >=1x,>=3x / bins + longest gap / assembly tier.
            n_empty_bins = sum(1 for d in depth_x if d <= 1e-12)
            run = best_run = 0
            for d in depth_x:
                run = run + 1 if d <= 1e-12 else 0
                best_run = max(best_run, run)
            nb_ = max(1, len(depth_x))
            bins_pct = 100.0 * (nb_ - n_empty_bins) / nb_
            gap_pct = 100.0 * best_run / nb_
            tier_ = assembly_tier(prof["cum"][1], prof["cum"][3])
            stats_txt = "\n".join([
                f"mean depth {fmt_depth_x(mean_d)}×",
                f"bases ≥1× {fmt_pct(prof['cum'][1])} · ≥3× {fmt_pct(prof['cum'][3])}",
                f"bins {bins_pct:.0f}% ({prof['bins']} × {format_bin_width(prof['bin_bp'])})"
                f" · longest gap {gap_pct:.0f}%",
                assembly_tier_text(prof["cum"][1], prof["cum"][3]),
            ])
            # W55: each stats line is elided to the gutter width (full text stays in the tooltip)
            from qtpy.QtGui import QFontMetrics as _QFM
            _fm = _QFM(self._axis_font)
            st = QGraphicsTextItem("\n".join(_fm.elidedText(_ln, Qt.ElideRight, int(_TEXT_W))
                                             for _ln in stats_txt.split("\n")))
            st.setFont(self._axis_font)
            st.setDefaultTextColor(C_DIM)
            st.setPos(2, y + 32)
            st.setFlag(st.ItemIgnoresTransformations, True)
            st.setZValue(2)
            st.setToolTip(stats_txt + "\n\n" +
                "Depth (×) per bin = sum of aligned read bases overlapping the bin / bin width.\n"
                "Grey band = mean ± 2 sd expected if the same reads were placed uniformly at random.\n"
                "Dotted line = 1×; dashed line = mean depth.\n"
                f"{assembly_tier_criterion(tier_)}\n"
                "(Tiers: A >=80% of reference at >=3x; B >=80% at >=1x or >=50% at >=3x; "
                "C >=50% at >=1x; D below.)\n"
                + (f"Computed from all {n_valid_reads:,} read(s) of this node (precomputed when the file was written); "
                   "the read bars below show an evenly spaced sample of them."
                   if _cached_row else
                   f"Computed from the {len(valid_ivs)} read(s) loaded for this panel (at most "
                   f"{self.read_cap_text} per taxon; raise it or use 'Load entire node' in the header); "
                   "the Assembly tab / PDF use all reads."))
            self._scene.addItem(st)

        # Density graph baseline
        base = QGraphicsLineItem(_LABEL_W, density_y + _DENSITY_H,
                                 _LABEL_W + ref_w, density_y + _DENSITY_H)
        base.setPen(QPen(C_BORDER, 0.5))
        self._scene.addItem(base)

        # Y-axis ticks and labels for density graph (0 / 1x / top, in x depth)
        _y_ticks = [(0.0, density_y + _DENSITY_H), (1.0, _yy(1.0)), (y_max, density_y)]
        _last_ty = None
        for tick_v, ty in _y_ticks:
            tick_mark = QGraphicsLineItem(_LABEL_W - 3, ty, _LABEL_W, ty)
            tick_mark.setPen(QPen(C_BORDER, 0.8))
            self._scene.addItem(tick_mark)
            # W55: when two ticks (0 and the 1x line, on deep rows) are < 12 px apart their numbers overprinted
            # each other: keep the tick mark, drop the second number
            if _last_ty is not None and abs(ty - _last_ty) < 12:
                continue
            _last_ty = ty
            tick_lbl = QGraphicsTextItem(f"{tick_v:.2g}" if tick_v else "0")
            tick_lbl.setFont(self._small_font)
            tick_lbl.setDefaultTextColor(C_DIM)
            tick_lbl.setFlag(tick_lbl.ItemIgnoresTransformations, True)
            lw = tick_lbl.boundingRect().width()
            tick_lbl.setPos(_LABEL_W - lw - 3, ty - 6)
            self._scene.addItem(tick_lbl)

        # ── Reference backbone ────────────────────────────────────────────────
        track_y = y + _TRACK_MARGIN
        ref_rect = QGraphicsRectItem(_LABEL_W, track_y + 5, ref_w, 3)
        ref_rect.setBrush(QBrush(C_BORDER))
        ref_rect.setPen(QPen(Qt.NoPen))
        self._scene.addItem(ref_rect)

        # ── Read intervals (coloured by posterior) ───────────────────────────
        for iv in valid_ivs:
            try:
                a = int(iv.get("a") or 0)
                b = int(iv.get("b") or 0)
                if a >= b or slen == 0:
                    continue
                x1 = _LABEL_W + (a / slen) * ref_w
                x2 = _LABEL_W + (b / slen) * ref_w
                iv_w = max(x2 - x1, 1.5)
                post = float(iv.get("posterior") or 0)
                color = _posterior_color(post)
                bar = QGraphicsRectItem(x1, track_y, iv_w, _TRACK_H)
                bar.setBrush(QBrush(color))
                bar.setPen(QPen(Qt.NoPen))
                bar.setOpacity(0.75)
                bar.setToolTip(
                    f"{iv.get('read_id') or '?'}\n"
                    f"Pos: {a}–{b}\n"
                    f"Posterior: {post:.3f}"
                )
                self._scene.addItem(bar)
            except Exception:
                continue

        # Read count label (right of interval bar)
        n_reads = n_valid_reads
        cnt_lbl = QGraphicsTextItem(f"  {n_reads} read{'s' if n_reads != 1 else ''}")
        cnt_lbl.setFont(self._axis_font)
        cnt_lbl.setDefaultTextColor(C_DIM)
        cnt_lbl.setPos(_LABEL_W + ref_w + 2, track_y - 1)
        cnt_lbl.setFlag(cnt_lbl.ItemIgnoresTransformations, True)
        self._scene.addItem(cnt_lbl)

        # Scale bar: show a nice interval indicator at right edge of track
        scale_bp = _nice_tick(slen, target_n=5)
        scale_px = (scale_bp / slen) * ref_w if slen > 0 else 0
        if scale_px > 5:  # only draw if visible
            scale_x = _LABEL_W + ref_w - scale_px
            scale_bar_y = track_y + _TRACK_H + 2
            sbar = QGraphicsLineItem(scale_x, scale_bar_y, scale_x + scale_px, scale_bar_y)
            sbar.setPen(QPen(C_DIM, 1.5))
            self._scene.addItem(sbar)
            scale_lbl_txt = f"{scale_bp // 1000}kb" if scale_bp >= 1000 else f"{scale_bp}bp"
            slbl = QGraphicsTextItem(scale_lbl_txt)
            slbl.setFont(self._axis_font)
            slbl.setDefaultTextColor(C_DIM)
            slbl.setPos(scale_x, scale_bar_y + 1)
            slbl.setFlag(slbl.ItemIgnoresTransformations, True)
            self._scene.addItem(slbl)


# ─── Main panel widget ─────────────────────────────────────────────────────────

class CoveragePanel(QWidget):
    """Reference coverage track panel — shows where reads map on reference genomes."""

    load_finished = Signal()
    progress      = Signal(int, int)   # (current_step, total_steps)

    def set_spoke_context(self, ctx) -> None:
        """Register the per-file SpokeContext (the same object the spider chart and Authentication tab use), so the
        displayed Coverage value follows the opened file's recorded settings rather than the code defaults."""
        self._spoke_ctx = ctx

    def __init__(self, parent=None):
        super().__init__(parent)
        self._thread: Optional[QThread] = None
        self._worker: Optional[_CovWorker] = None
        self._overlay_loader: Optional[_CovOverlayLoader] = None
        self._node_metrics: dict = {}
        self._spoke_ctx = None   # authenticity_spokes.SpokeContext of the open file (its recorded authenticity settings)
        # Graveyard: hold references to threads being cancelled/shut down until
        # they actually emit finished. Without this, dropping the reference to
        # a thread that hasn't fully stopped yet can let Python GC destroy the
        # QThread wrapper while the OS thread is still running ("QThread:
        # Destroyed while thread is still running"), or just silently leak an
        # orphaned thread with no way to track/cancel it further.
        self._thread_graveyard: list = []
        # W57: supersede/cancel bookkeeping + the arguments of the last load (so the cap bar can reload the SAME node)
        self._slot = LoadSlot()
        self._last_load: Optional[tuple] = None
        self._read_cap: Optional[int] = _COV_READ_LIMIT
        self._taxon_name: str = ""

        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)

        # Header
        hdr = QHBoxLayout()
        self._title_label = QLabel("Coverage tracks")
        # W57: the long title must not push the cap bar / buttons off a narrow dock: it clips instead
        from qtpy.QtWidgets import QSizePolicy as _QSP
        self._title_label.setSizePolicy(_QSP.Ignored, _QSP.Preferred)
        self._title_label.setMinimumWidth(140)
        self._title_label.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic;")
        self._title_label.setToolTip(
            "Genomic coverage panel — shows how aligned reads distribute across reference sequences.\n"
            "Each track is one reference sequence (e.g. mitochondrion, chloroplast, chromosome).\n"
            "Bar colour indicates read posterior probability (green = high confidence, red = low).\n"
            "The summary strip at the top aggregates all references."
        )
        hdr.addWidget(self._title_label, 1)
        hdr.addWidget(ExplainerButton("coverage.plot"))      # W41a

        # W57: read cap (2,000 default, 20,000, 50,000) or the entire node, same control as the Alignment tab.
        self._limit_bar = LoadLimitBar(_COV_CAPS, default=_COV_READ_LIMIT, parent=self, noun="reads")
        self._limit_bar.count_provider = self._count_node_reads
        self._limit_bar.limitRequested.connect(self._reload_with_limit)
        self._limit_bar.cancelRequested.connect(self.cancel_load)
        hdr.addWidget(self._limit_bar)

        self._score_badge = QLabel("")
        self._score_badge.setStyleSheet("font-weight: bold; font-size: 9pt; padding: 1px 6px;")
        self._score_badge.setToolTip(_score_tooltip(0.0, 0.0, 0.0))
        self._score_badge.hide()
        hdr.addWidget(self._score_badge)
        hdr.addStretch()

        hint = QLabel("Ctrl+scroll = horizontal zoom")
        hint.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
        hint.setToolTip(
            "Use Ctrl+scroll wheel to zoom in/out horizontally on the coverage tracks.\n"
            "Click and drag to pan. Right-click on a bar for read-level details."
        )
        hdr.addWidget(hint)

        from qtpy.QtWidgets import QPushButton
        self._font_scale: float = 1.0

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

        self._btn_png = QPushButton("📷 PNG / SVG")
        self._btn_png.setFixedHeight(22)
        self._btn_png.setToolTip("Export coverage tracks as PNG or SVG image")
        self._btn_png.clicked.connect(self._export_png)
        hdr.addWidget(self._btn_png)

        layout.addLayout(hdr)

        # Surfaces the project's own authoritative per-taxon stacking/coverage
        # metrics (computed once by relic_lca.py and stored in metrics_json) so
        # they don't silently diverge from this panel's own recomputed Score
        # badge -- e.g. a taxon can have a high breadth×evenness Score here
        # while relic_lca.py's stack_concentration/stacking_status already
        # flagged it as a likely conserved-locus false positive.
        self._canon_metrics_label = QLabel("")
        self._canon_metrics_label.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
        self._canon_metrics_label.setWordWrap(True)
        self._canon_metrics_label.hide()
        layout.addWidget(self._canon_metrics_label)

        self._view = CoverageGraphicsView()
        layout.addWidget(self._view, stretch=1)

        # Legend
        legend = QHBoxLayout()
        legend.setSpacing(12)
        _cov_tip = (
            "Bar colour indicates the RELIC-LCA posterior probability for reads at that position.\n"
            "Green (≥0.90): strong, unambiguous assignments.\n"
            "Yellow/Orange: moderate confidence — reads had competing alignments to other taxa.\n"
            "Red (<0.50): weak assignments — these reads were pulled to LCA with low confidence.\n"
            "High green coverage across the full reference length is the strongest signal of genuine detection."
        )
        for color, label in [
            (C_GREEN, "≥0.90 posterior"),
            (C_YELLOW, "≥0.70"),
            (C_ORANGE, "≥0.50"),
            (C_RED, "<0.50"),
        ]:
            dot = QLabel("■")
            dot.setStyleSheet(f"color: {color.name()}; font-size: 10pt;")
            dot.setToolTip(_cov_tip)
            lbl = QLabel(label)
            lbl.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
            lbl.setToolTip(_cov_tip)
            legend.addWidget(dot)
            legend.addWidget(lbl)
        legend.addStretch()
        layout.addLayout(legend)

    def highlight_window(self, acc: str, start1: int, end1: int) -> bool:
        """W41a: show the large alignment window's current view on this panel's track for ``acc``."""
        return self._view.highlight_window(acc, start1, end1)

    def _font_bigger(self) -> None:
        self._font_scale = min(2.0, self._font_scale * 1.2)
        self._view.set_font_scale(self._font_scale)

    def _font_smaller(self) -> None:
        self._font_scale = max(0.5, self._font_scale / 1.2)
        self._view.set_font_scale(self._font_scale)

    def load_coverage(
        self,
        taxids: List[str],
        taxon_name: str,
        db,
        selected_samples: Optional[List[str]] = None,
        node_metrics: Optional[dict] = None,
        limit: Optional[int] = -1,
    ) -> None:
        """Load coverage asynchronously.

        *limit* (W57): ``-1`` (default; what the main window passes on every tree selection) = the default cap of
        2,000 reads and resets the cap bar; an int caps the load; ``None`` loads the entire node (bounded by the
        200,000-read memory ceiling in load_limit_bar)."""
        # node_metrics is the currently-selected taxon's own aggregated
        # metrics dict (node["metrics"] from the tree payload) -- only
        # meaningful for a single taxon/collapsed-subtree selection, not a
        # multi-node overlay (see load_overlay(), which clears it instead).
        self._node_metrics = node_metrics or {}
        _default_view = (limit == -1)
        if limit == -1:
            limit = _COV_READ_LIMIT
            self._limit_bar.set_limit(limit)
            self._limit_bar.set_node_reads(None)
        self._last_load = (list(taxids), taxon_name, db, selected_samples)
        self._read_cap = limit
        # W63: the default view (a fresh selection) uses the precomputed all-read cache when the file has one; a cap
        # the user picks in the bar (or "Load entire node") always reads the reads live
        self._start_load(limit, use_cache=_default_view)

    def _count_node_reads(self) -> Optional[int]:
        if not self._last_load:
            return None
        taxids, _name, db, _sel = self._last_load
        return int(db.count_reads(taxids, descendants=True))

    def _reload_with_limit(self, limit) -> None:
        """LoadLimitBar -> reload the SAME node with a different cap (None = entire node)."""
        if not self._last_load:
            return
        self._read_cap = limit
        self._start_load(limit)

    def cancel_load(self) -> None:
        """Abort the in-flight load (SQL interrupt); the panel stays usable, pick a cap to load again."""
        self._slot.cancel_all()                  # bumps the token: any late result is stale
        self._cancel_running()
        self._limit_bar.set_busy(False)
        self._title_label.setText("Load cancelled. Pick a cap (or reselect the taxon) to load again.")
        self._title_label.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic;")
        self.load_finished.emit()

    def _cancel_running(self) -> None:
        # worker.cancel() interrupts the in-flight SQL now (requestInterruption() is never polled by db.reads())
        try:
            if self._thread is not None and self._thread.isRunning():
                if self._worker is not None:
                    self._worker.cancel()
                self._thread.requestInterruption()
                self._thread.quit()
                self._thread.wait(300)
                if self._thread.isRunning():
                    self._keep_until_done(self._thread)
        except RuntimeError:
            pass
        self._thread = None
        self._worker = None

    def _start_load(self, limit: Optional[int], use_cache: bool = False) -> None:
        taxids, taxon_name, db, selected_samples = self._last_load
        self._title_label.setText(f"Loading coverage for {taxon_name}…" if limit is not None and limit <= 5000 else
                                  f"Loading coverage for {taxon_name}… (large load; use Cancel to stop)")
        self._title_label.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic;")
        self._score_badge.hide()
        self._canon_metrics_label.hide()
        self._cancel_running()
        self._limit_bar.set_busy(limit is None or limit > 5000)
        self._view.read_cap_text = "all (up to 200,000)" if limit is None else f"{int(limit):,}"

        thread = QThread()                       # W66: unparented + process-wide graveyard (see load_guard)
        keep_alive_until_finished(thread)
        worker = _CovWorker(db.path, taxids, selected_samples, effective_limit(limit), use_cache=use_cache)
        worker.moveToThread(thread)
        handle = _CovRun(worker, thread)
        gen = self._slot.begin(handle)           # cancels + retains a superseded load, bumps the token
        thread.started.connect(worker.run)
        # generation-guarded: a result/error/progress from a superseded load is ignored
        worker.finished.connect(lambda cov, _g=gen: self._on_loaded(cov) if self._slot.is_current(_g) else None)
        worker.error.connect(lambda msg, _g=gen: self._on_error(msg) if self._slot.is_current(_g) else None)
        worker.reads_ready.connect(lambda n, _g=gen: self._on_reads_ready(n) if self._slot.is_current(_g) else None)
        worker.progress.connect(lambda a, b, _g=gen: self.progress.emit(a, b) if self._slot.is_current(_g) else None)
        worker.finished.connect(thread.quit)
        worker.error.connect(thread.quit)
        thread.finished.connect(lambda _t=thread, _h=handle: (self._slot.release(_h), self._clear_thread(_t)))
        # W66: worker is NOT deleteLater()-ed from the thread (the destructor would run in the worker thread and deadlock on the GIL against a main-thread QObject.connect); Python frees it on the GUI thread
        thread.finished.connect(thread.deleteLater)
        self._taxon_name = taxon_name
        self._thread = thread
        self._worker = worker
        thread.start()

    def _on_reads_ready(self, n_reads: int) -> None:
        """Called from the worker thread once reads are fetched; updates title so user sees progress."""
        name = getattr(self, "_taxon_name", "?")
        self._title_label.setText(
            f"Loading coverage for {name}…  ({n_reads:,} reads fetched, building tracks…)"
        )

    def _clear_thread(self, thread=None) -> None:
        # only the CURRENT thread may clear the refs: a late `finished` from a superseded thread must not drop the
        # NEW thread's reference (which would break later cancels)
        if thread is not None and thread is not self._thread:
            return
        self._thread = None
        self._worker = None

    def _keep_until_done(self, thread: Optional[QThread]) -> None:
        """Park a still-running thread in the graveyard so Python won't GC it
        before it actually finishes (see the graveyard comment in __init__)."""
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
            except ValueError:
                pass
        thread.finished.connect(_release)

    def load_overlay(
        self,
        groups: List[Tuple],             # [(node_name, hex_color, taxids)]
        db,
        selected_samples: Optional[List[str]] = None,
    ) -> None:
        """Load coverage for multiple node groups and render in grouped-section view."""
        # An overlay spans several taxa at once -- there's no single "the"
        # canonical stacking metrics set to show, so hide the strip entirely
        # rather than showing one arbitrary node's numbers as if they applied
        # to all of them.
        self._node_metrics = {}
        self._canon_metrics_label.hide()
        self._slot.cancel_all()          # W57: a pending single-node result must not repaint over the overlay
        self._limit_bar.set_busy(False)
        self._last_load = None
        if self._overlay_loader is not None:
            self._overlay_loader.cancel()
            self._overlay_loader = None
        try:
            if self._thread is not None and self._thread.isRunning():
                self._thread.requestInterruption()
                self._thread.quit()
                self._thread.wait(300)
        except RuntimeError:
            pass
        self._thread = None
        self._worker = None

        n = len(groups)
        self._title_label.setText(f"Loading coverage overlay ({n} node{'s' if n != 1 else ''})…")
        self._title_label.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic;")
        self._score_badge.hide()

        node_groups = [(name, QColor(hexc), taxids) for name, hexc, taxids in groups]
        loader = _CovOverlayLoader(node_groups, db.path, selected_samples, parent=self)
        loader.all_done.connect(self._on_overlay_all_loaded)
        loader.progress.connect(self.progress)
        self._overlay_loader = loader
        loader.start()

    def _on_overlay_all_loaded(self, results: list) -> None:
        """results: List[(node_name, QColor, cov_dict)]"""
        if not results:
            self._title_label.setText("No overlay coverage data")
            self.load_finished.emit()
            return
        # Build view_groups: (name, color, subjects_list)
        view_groups = []
        total_refs = 0
        for name, color, cov in results:
            subjects = (cov.get("subjects") or [])[:5]
            total_refs += len(subjects)
            view_groups.append((name, color, subjects))
        try:
            self._view.load_coverage_multi(view_groups)
            n_nodes = len(results)
            self._title_label.setText(
                f"Coverage overlay — {n_nodes} nodes, {total_refs} reference sequences"
            )
            self._title_label.setStyleSheet(f"color: {C_TEXT.name()};")
        except Exception as exc:
            self._title_label.setText(f"Overlay render error: {exc}")
            self._title_label.setStyleSheet(f"color: {C_DIM.name()};")
        finally:
            self.load_finished.emit()

    def clear(self) -> None:
        self._slot.cancel_all()          # W57: invalidate any in-flight callback
        try:
            if self._thread is not None and self._thread.isRunning():
                if self._worker is not None:
                    self._worker.cancel()
                self._thread.quit()
                self._thread.wait(1000)
                if self._thread.isRunning():
                    self._keep_until_done(self._thread)
        except RuntimeError:
            pass
        self._thread = None
        self._worker = None
        self._last_load = None
        self._limit_bar.set_busy(False)
        self._limit_bar.set_limit(_COV_READ_LIMIT)
        self._limit_bar.set_node_reads(None)
        self._read_cap = _COV_READ_LIMIT
        self._view._scene.clear()
        self._view._row_geom = {}
        self._view._hl_item = None
        self._view._hl_request = None
        self._title_label.setText("Coverage tracks")
        self._title_label.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic;")
        self._score_badge.hide()
        self._node_metrics = {}
        self._canon_metrics_label.hide()

    def _on_loaded(self, cov: dict) -> None:
        self._limit_bar.set_busy(False)
        subjects = cov.get("subjects") or []
        # Score from the FULL subject set, not just the top 10 shown in the
        # track view -- otherwise a taxon with many low-read-count references
        # gets a score that only reflects its busiest 10 loci, silently
        # inconsistent with the (untruncated) reads count shown next to it.
        all_subjects = cov.get("all_subjects") or subjects
        n_reads = cov.get("total_reads", 0)
        name = getattr(self, "_taxon_name", "?")
        n_refs = len(subjects)
        n_refs_total = len(all_subjects)
        if n_refs == 0:
            self._title_label.setText(
                f"No coverage data for {name} (requires inspection-format BLAST)"
            )
            self._score_badge.hide()
        else:
            shown_note = (
                f"  (top {n_refs} of {n_refs_total} shown)" if n_refs_total > n_refs
                else "  (all shown)"
            )
            self._title_label.setText(
                f"{name}  ·  {n_reads} reads  ·  {n_refs_total} reference sequence{'s' if n_refs_total != 1 else ''}"
                f"{shown_note}"
            )
            _cap = effective_limit(self._read_cap)
            if cov.get("from_cache"):                      # W63: exact, all reads of the node (precomputed)
                self._title_label.setText(self._title_label.text() +
                                          "  ·  all reads (precomputed)")
            elif self._read_cap is not None and n_reads >= _cap:
                self._title_label.setText(self._title_label.text() +
                                          f"  ·  first {_cap:,} reads (raise the cap or Load entire node)")
            elif self._read_cap is None and n_reads >= _cap:
                self._title_label.setText(self._title_label.text() +
                                          f"  ·  memory ceiling {_cap:,} reads reached")
            score, breadth, evenness = _coverage_score(all_subjects)
            color = _score_badge_style(score)
            spoke = _spoke_coverage_value(self._node_metrics, self._spoke_ctx)
            self._score_badge.setText(f"Cov. score {score:.2f} (loaded reads)")
            self._score_badge.setStyleSheet(
                f"font-weight: bold; font-size: 9pt; padding: 1px 6px; color: {color};"
            )
            self._score_badge.setToolTip(_score_tooltip(
                score, breadth, evenness, n_reads=int(n_reads or 0), spoke=spoke,
                all_reads=bool(cov.get("from_cache"))))
            if spoke is not None:
                self._score_badge.setText(
                    f"Cov. score {score:.2f} (loaded reads)  ·  RELIC Coverage spoke {spoke:.2f}")
            self._score_badge.show()
        self._title_label.setStyleSheet(f"color: {C_TEXT.name()};")
        self._render_canon_metrics()
        self._attach_gene_summaries(subjects)
        try:
            self._view.load_coverage(subjects, name)
        except Exception as exc:
            self._title_label.setText(f"Render error: {exc}")
            self._title_label.setStyleSheet(f"color: {C_RED.name()};")
        finally:
            self.load_finished.emit()

    def _attach_gene_summaries(self, subjects: List[dict]) -> None:
        """W65: when stored annotations (or a cached GenBank record) exist for a shown reference, attach a per-gene
        reads / breadth / mean-depth table (tooltip of the row's name label).  Silent no-op otherwise."""
        try:
            if not self._last_load:
                return
            db = self._last_load[2]
            prov = db.annotation_provider() if hasattr(db, "annotation_provider") else None
            if prov is None:
                return
            from ..annotations_fetch import format_gene_table, gene_coverage_summary
            for s in subjects:
                acc = str(s.get("subject_id") or "")
                if not acc or not prov.is_cached(acc):
                    continue
                feats = [f for f in prov.record(acc).features if f.feature_type != "intergenic"]
                if not feats:
                    continue
                if s.get("_ivs") is not None:
                    lo, hi = s["_ivs"]
                    basis = f"all {len(lo):,} read(s) of this node"
                else:
                    vi = _valid_intervals(s.get("intervals"), int(s.get("slen") or 0))
                    lo, hi = [int(i["a"]) for i in vi], [int(i["b"]) for i in vi]
                    basis = f"{len(vi):,} read(s) loaded"
                rows = gene_coverage_summary(feats, lo, hi)
                if rows:
                    s["_genes"] = rows
                    s["_genes_text"] = format_gene_table(rows, basis)
        except Exception:
            pass

    def _render_canon_metrics(self) -> None:
        """Show the project's own authoritative per-taxon stacking/coverage
        metrics (relic_lca.py's TaxonSummary, aggregated across samples by
        ViewerDB.payload()) alongside this panel's own recomputed Score badge
        -- so the two can never silently disagree without the user knowing
        both exist. Only meaningful for a single taxon/collapsed-subtree
        selection; load_overlay()/clear() reset _node_metrics to {} instead
        of calling this."""
        m = self._node_metrics
        if not m:
            self._canon_metrics_label.hide()
            return
        stacking = m.get("stacking_status") or ""
        stacking_desc = _STACKING_STATUS_DESCRIPTIONS.get(stacking, stacking or "not flagged")
        flags = m.get("flags") or []
        concerning = stacking == "stacking_present_but_supported" or "stacked_locus_warning" in flags
        stack_conc = float(m.get("stack_concentration") or 0.0)
        gini = float(m.get("coverage_gini") or 0.0)
        max_depth = int(m.get("max_stack_depth") or 0)
        top_locus = float(m.get("top_locus_fraction") or 0.0)
        best_breadth = float(m.get("best_reference_breadth") or 0.0)
        text = (
            f"Project metrics — stacking: {stacking_desc}"
            f"{'  ⚠' if concerning else ''}"
            f"   ·   concentration={stack_conc:.2f}   ·   gini={gini:.2f}"
            f"   ·   max depth={max_depth}   ·   top-locus={top_locus:.2f}"
            f"   ·   best breadth={best_breadth * 100:.0f}%"
        )
        self._canon_metrics_label.setText(text)
        self._canon_metrics_label.setStyleSheet(
            f"color: {'#c8a010' if concerning else C_DIM.name()}; font-size: 8pt;"
        )
        self._canon_metrics_label.setToolTip(
            "These are the project's own authoritative per-taxon metrics computed\n"
            "once during classification (relic_lca.py) and used by its stacking/\n"
            "authenticity filters -- shown here for comparison with this panel's own\n"
            "recomputed Cov. score badge above, which is a different (bin breadth x evenness)\n"
            "calculation over only the reads loaded in this tab (it is not the RELIC Coverage spoke).\n\n"
            f"stack_concentration = {stack_conc:.3f}  (peak stack depth / evidence reads)\n"
            f"coverage_gini       = {gini:.3f}  (Gini coefficient of 50bp-bin depth)\n"
            f"max_stack_depth     = {max_depth}\n"
            f"top_locus_fraction  = {top_locus:.3f}\n"
            f"best_reference_breadth = {best_breadth:.3f}\n"
            f"stacking_status     = {stacking or '(not assessed)'}"
        )
        self._canon_metrics_label.show()

    def _on_error(self, msg: str) -> None:
        self._limit_bar.set_busy(False)
        self._title_label.setText(f"Error: {msg}")
        self._title_label.setStyleSheet(f"color: {C_RED.name()};")
        self.load_finished.emit()

    def _export_png(self) -> None:
        from qtpy.QtWidgets import QFileDialog, QMessageBox
        from qtpy.QtGui import QPixmap, QPainter
        path, _ = QFileDialog.getSaveFileName(
            self, "Export coverage tracks as PNG or SVG", "coverage_tracks.png",
            "PNG image (*.png);;SVG vector (*.svg);;All files (*)"
        )
        if not path:
            return
        try:
            self.export_png(path)
        except OSError:
            # QPixmap.save() reports failure (unwritable dir, disk full) by returning False
            QMessageBox.warning(self, "Export failed", f"Could not save PNG to:\n{path}")

    def export_png(self, path: str, theme: Optional[str] = None) -> None:
        """Public API for programmatic PNG/SVG export.  Renders on the export theme (white page by default;
        QSettings 'export/theme' or ``theme='dark'``); the on-screen palette is restored afterwards."""
        from ..export_theme import export_scene_themed
        view = self._view
        export_scene_themed(lambda: view._scene, path, theme, refresh=view.refresh_theme,
                            rect_fn=lambda sc: sc.itemsBoundingRect().adjusted(-10, -10, 10, 10),
                            title="Fillet coverage tracks")
