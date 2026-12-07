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
        QGraphicsItem, QFrame, QSizePolicy, QScrollArea, QComboBox,
    )
    from qtpy.QtGui import (
        QPainter, QColor, QBrush, QPen, QFont, QFontMetrics, QTransform,
        QWheelEvent, QPainterPath,
    )
    from qtpy.QtCore import Qt, QRectF, Signal, QThread, QObject, QEvent, QSize
except ImportError:
    raise

from .explainer_widgets import ExplainerButton   # W41a
from .load_limit_bar import LoadLimitBar, effective_limit   # W57
from .load_guard import LoadSlot, keep_alive_until_finished   # W57, W66
from .main_window import C_BG, C_BORDER, C_TEXT, C_DIM, C_GREEN, C_YELLOW, C_ORANGE, C_RED, C_BLUE, _render_scene_to_svg

# ─── Layout constants ──────────────────────────────────────────────────────────
#
# 1.1.1 redesign: three columns (left = per-reference details, middle = tracks, right = per-reference depth charts), each
# its own QGraphicsView on its own scene, vertically synced; rows have the SAME y in all three.
_ROW_H = 96          # MINIMUM height per reference row (px); rows grow to fit the dock (auto) up to _ROW_H_MAX
_ROW_H_MAX = 240     # auto row height ceiling (a user choice in the header may go higher)
_ROW_GAP = 8         # gap between rows
_LABEL_W = 390      # default width of the left (details) column (wide enough for the one-line score + spoke badge)
_TEXT_W = 288        # width available to details text in the left column
_RIGHT_PAD = 76      # (legacy) margin that used to hold the "N reads" label; the right column replaced it
_RIGHT_COL_W = 236   # default width of the right (depth chart) column
_MIN_LEFT_W = 240    # narrowest left column (below this the view scrolls horizontally)
_MIN_RIGHT_W = 210   # narrowest right column (the charts stay readable; below this the view scrolls)
_MID_PAD = 40        # left margin of the middle scene (room for the y-tick labels)
_MID_RIGHT = 12      # right margin of the middle scene
_MIN_TRACK_W = 300   # narrowest middle track
_HDR_H = 30 + 2 + 40 + 8    # axis + summary track + spacing (shared by all three columns)
_TRACK_H = 16        # height of the coverage bar
_DENSITY_H = 40      # height of the read-depth density graph above each track
_TRACK_MARGIN = _DENSITY_H + 4  # interval bar sits below density graph
_AXIS_H = 30         # height of the x-axis at the top
_SUMM_H = 40         # height of summary overview area chart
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
    from ..posterior_zones import READ_HIGH_MIN as HIGH_MIN, READ_MODERATE_MIN as MODERATE_MIN, READ_LOW_MIN as LOW_MIN   # per-READ posterior (coverage stripes)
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
    Uses up to 1000 bins per reference.  References are weighted by their number of reads, so
    a reference that holds nearly all of a node's reads sets the score and the many near-empty same-length references
    (a few stray reads each) cannot dilute it to ~0 (2026-12-04: they did when the weight was the reference length:
    Dicrostonyx, one 16 kb mitogenome with 1,679 of 1,716 reads plus 14 more with 1-12 reads each scored 0.00 while its
    own row showed cov=0.45).  A single reference scores exactly as before.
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
        n_reads = int(subj.get("n_valid") or 0) if subj.get("from_cache") else 0
        if n_reads <= 0:
            n_reads = len(_valid_intervals(subj.get("intervals"), slen))
        if total_d <= 0:
            n_reads = 0
        elif n_reads <= 0:
            n_reads = 1
        w_breadth += breadth * n_reads
        w_evenness += evenness * n_reads
        total_w += n_reads
    if total_w == 0:
        return 0.0, 0.0, 0.0
    mb = w_breadth / total_w
    me = w_evenness / total_w
    return mb * me, mb, me


def _score_is_meaningful(subjects: List[dict]) -> bool:
    """True when at least one reference has a read to score (otherwise the score is 'n/a', not a red 0.00)."""
    for s in subjects or []:
        slen = int(s.get("slen") or 0)
        if s.get("from_cache") and int(s.get("n_valid") or 0) > 0:
            return True
        if _valid_intervals(s.get("intervals"), slen):
            return True
    return False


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
        "  (breadth and evenness are averaged over the references, each weighted by its reads, so a reference with a few "
        "stray reads does not pull the score down; each row shows its own cov= value)",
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


# ─── Legend, help text and layout helpers (1.1.1 Coverage tab redesign) ───────────────────────────────────────────

def row_layout(row_h: float) -> Dict[str, float]:
    """Vertical layout (px, relative to the row's top) of one reference row in the middle column: the depth graph on
    top (the emphasis, like the Summary chart above the rows), a slim read track below it (about a fifth of the plot,
    like the Summary's read-posterior stripe but tall enough to read and hover), a thin strip for the scale bar at the
    bottom.  Nothing is left empty: the plotted parts take ~80% of the row at the minimum row height, more beyond."""
    pad, gap, scale_h = 3.0, 3.0, 11.0
    plot = max(10.0, float(row_h) - 2 * pad - gap - scale_h)
    track_h = max(12.0, min(0.22 * plot, 30.0))
    dens_h = max(8.0, plot - track_h)
    return {
        "pad": pad, "dens_y": pad, "dens_h": dens_h,
        "track_y": pad + dens_h + gap, "track_h": track_h,
        "scale_y": pad + dens_h + gap + track_h + 2.0, "scale_h": scale_h,
        "plot_fraction": (dens_h + track_h) / float(row_h), "track_fraction": track_h / float(row_h),
    }


_DEPTH_BLUE = "#2a6496"        # depth bars / right-column bars
_SUMMARY_BLUE = "#1565c0"      # summary-track area


def legend_entries() -> List[dict]:
    """Every element the Coverage tab draws, as legend entries: kind (swatch shape), colour, short text, tooltip.
    ``kind == "heading"`` entries are group labels.  Pure data (no Qt) apart from the posterior colour lookup."""
    from ..posterior_zones import READ_HIGH_MIN, READ_MODERATE_MIN, READ_LOW_MIN
    post_tip = ("Each read is drawn as one bar on its reference (and as a stripe under the summary track), coloured by the "
                "read's own posterior (how strongly the read supports this taxon). Green is strongest; red is weakest. "
                "Read posterior is per read; it is not the taxon's call posterior.")
    ents: List[dict] = [
        dict(key="h_reads", kind="heading", text="Reads:", tip=post_tip),
        dict(key="post_high", kind="swatch", color=_posterior_color(1.0), text=f"posterior ≥{READ_HIGH_MIN:.2f}", tip=post_tip),
        dict(key="post_moderate", kind="swatch", color=_posterior_color(READ_MODERATE_MIN), text=f"≥{READ_MODERATE_MIN:.2f}", tip=post_tip),
        dict(key="post_low", kind="swatch", color=_posterior_color(READ_LOW_MIN), text=f"≥{READ_LOW_MIN:.2f}", tip=post_tip),
        dict(key="post_vlow", kind="swatch", color=_posterior_color(0.0), text=f"<{READ_LOW_MIN:.2f}", tip=post_tip),
        dict(key="h_depth", kind="heading", text="Depth graph:",
             tip="The graph above each reference's read track: read depth (x) along the reference."),
        dict(key="depth_bar", kind="bar", color=QColor(_DEPTH_BLUE), text="depth per bin (×)",
             tip="Blue bars: mean read depth (x) in each bin of the reference. The tooltip of a bar gives its value and bin width."),
        dict(key="band", kind="band", color=QColor(154, 165, 177), text="expected ±2 sd",
             tip="Grey band: the depth range (mean ± 2 sd) expected if the same reads were placed uniformly at random on this "
                 "reference. Bars far above it mean stacking; many bins below it mean patchy coverage."),
        dict(key="mean_line", kind="dash", color=QColor("#888888"), text="mean depth",
             tip="Dashed line: the mean depth of this reference (all bins, including empty ones)."),
        dict(key="one_x", kind="dot", color=QColor("#dddddd"), text="1×",
             tip="Dotted line: 1x, one read base per reference base."),
        dict(key="gap", kind="gap", color=QColor(217, 83, 79), text="no reads (gap)",
             tip="Red shading: bins where no read overlaps the reference (coverage gaps)."),
        dict(key="h_ref", kind="heading", text="Reference:",
             tip="The bar under the depth graph is the reference sequence, drawn to scale."),
        dict(key="lane", kind="lane", color=QColor(C_BORDER), text="reference (reads on it)",
             tip="Grey lane: the reference sequence, drawn to scale against the longest reference. Reads are drawn on it."),
        dict(key="scale", kind="scale", color=QColor(C_DIM), text="scale bar",
             tip="Scale bar at the lower right of each reference: the length shown beside it."),
        dict(key="h_summary", kind="heading", text="Summary track:",
             tip="The track above the first reference: all references together (positions scaled to the longest reference)."),
        dict(key="summary_area", kind="area", color=QColor(_SUMMARY_BLUE), text="depth summed over references",
             tip="Blue area: read depth summed over every shown reference, scaled to its own maximum."),
        dict(key="summary_stripe", kind="stripe", color=None, text="read posterior stripe",
             tip="Coloured stripe under the area: every read, coloured by its posterior (same colours as above)."),
        dict(key="h_right", kind="heading", text="Right column:",
             tip="Per-reference depth chart (right-hand column), aligned with the reference rows."),
        dict(key="depth_chart", kind="depthbar", color=QColor(_DEPTH_BLUE), text="bases covered at ≥1× / ≥3× / ≥10×",
             tip="Bars: the fraction of the reference's bases covered at depth >= 1x, >= 3x and >= 10x (full bar = 100%)."),
        dict(key="window", kind="window", color=QColor(C_TEXT), text="alignment window view",
             tip="Outlined box: the region currently shown in the large alignment window (appears once that window is open)."),
        dict(key="damage_note", kind="note", color=None, text="damage: see the Damage tab",
             tip="No damage markers are drawn in this tab; the C to T / G to A damage profile is on the Damage tab."),
    ]
    return ents


def _legend_layout(entries: List[dict], width: float, fm, fm_head, line_h: Optional[float] = None):
    """Flow-wrap legend entries into ``width`` px.  Returns ([(QRectF, entry)], total_height).  A group heading is kept
    on the same line as the entry that follows it."""
    sw = 18.0
    lh = float(line_h or max(fm.height() + 3, 15))
    items = []
    pad = 4.0
    x, y = pad, 2.0

    def _w(e):
        if e["kind"] == "heading":
            return fm_head.horizontalAdvance(e["text"]) + 6.0
        return sw + 4.0 + fm.horizontalAdvance(e["text"]) + 12.0

    for i, e in enumerate(entries):
        w = _w(e)
        need = w + (_w(entries[i + 1]) if e["kind"] == "heading" and i + 1 < len(entries) else 0.0)
        if x + need > width - pad and x > pad:
            x, y = pad, y + lh
        items.append((QRectF(x, y, w, lh), e))
        x += w
    return items, y + lh + 2.0


def paint_legend(painter, items, font: QFont, head_font: QFont) -> None:
    """Paint legend items (from :func:`_legend_layout`) with the CURRENT palette (so the export palette swap applies)."""
    painter.save()
    painter.setRenderHint(QPainter.Antialiasing)
    for rect, e in items:
        kind = e["kind"]
        if kind == "heading":
            painter.setFont(head_font)
            painter.setPen(QPen(QColor(C_TEXT)))
            painter.drawText(rect, int(Qt.AlignLeft | Qt.AlignVCenter), e["text"])
            continue
        sx, cy = rect.x(), rect.center().y()
        sw_rect = QRectF(sx, cy - 5, 16, 10)
        col = e.get("color")
        painter.setPen(Qt.NoPen)
        if kind == "swatch":
            painter.setBrush(QBrush(col))
            painter.drawRect(sw_rect)
        elif kind == "bar":
            c = QColor(col)
            c.setAlphaF(0.75)
            painter.setBrush(QBrush(c))
            for k, hh in enumerate((4, 8, 5, 10)):
                painter.drawRect(QRectF(sx + k * 4, cy + 5 - hh, 3.2, hh))
        elif kind == "band":
            c = QColor(col)
            c.setAlpha(110)
            painter.setBrush(QBrush(c))
            painter.setPen(QPen(QColor(C_BORDER), 0.6))
            painter.drawRect(QRectF(sx, cy - 4, 16, 8))
        elif kind in ("dash", "dot"):
            pen = QPen(QColor(col), 1.4)
            pen.setStyle(Qt.DashLine if kind == "dash" else Qt.DotLine)
            painter.setPen(pen)
            painter.drawLine(int(sx), int(cy), int(sx + 16), int(cy))
        elif kind == "gap":
            c = QColor(col)
            c.setAlpha(110)
            painter.setBrush(QBrush(c))
            painter.drawRect(sw_rect)
        elif kind == "lane":
            c = QColor(col)
            c.setAlpha(190)
            painter.setBrush(QBrush(c))
            painter.drawRect(QRectF(sx, cy - 3, 16, 6))
        elif kind == "scale":
            painter.setPen(QPen(QColor(col), 1.5))
            painter.drawLine(int(sx), int(cy), int(sx + 16), int(cy))
            painter.drawLine(int(sx), int(cy - 3), int(sx), int(cy + 3))
            painter.drawLine(int(sx + 16), int(cy - 3), int(sx + 16), int(cy + 3))
        elif kind == "area":
            c = QColor(col)
            c.setAlphaF(0.6)
            poly = QPainterPath()
            poly.moveTo(sx, cy + 5)
            for k, hh in enumerate((3, 7, 4, 9, 5, 2)):
                poly.lineTo(sx + k * 3.2, cy + 5 - hh)
            poly.lineTo(sx + 16, cy + 5)
            poly.closeSubpath()
            painter.setBrush(QBrush(c))
            painter.drawPath(poly)
        elif kind == "stripe":
            for k, v in enumerate((1.0, 0.8, 0.6, 0.2)):
                painter.setBrush(QBrush(_posterior_color(v)))
                painter.drawRect(QRectF(sx + k * 4, cy - 2, 4, 5))
        elif kind == "depthbar":
            bg = QColor(228, 232, 236, 90)
            painter.setBrush(QBrush(bg))
            painter.drawRect(QRectF(sx, cy - 5, 16, 3))
            painter.drawRect(QRectF(sx, cy - 1, 16, 3))
            painter.drawRect(QRectF(sx, cy + 3, 16, 3))
            painter.setBrush(QBrush(QColor(col)))
            painter.drawRect(QRectF(sx, cy - 5, 14, 3))
            painter.drawRect(QRectF(sx, cy - 1, 9, 3))
            painter.drawRect(QRectF(sx, cy + 3, 4, 3))
        elif kind == "window":
            c = QColor(col)
            c.setAlpha(60)
            painter.setBrush(QBrush(c))
            painter.setPen(QPen(QColor(col), 1.2))
            painter.drawRect(QRectF(sx + 1, cy - 4, 14, 8))
        elif kind == "note":
            painter.setPen(QPen(QColor(C_DIM), 1.0))
            painter.drawText(QRectF(sx, rect.y(), 16, rect.height()), int(Qt.AlignCenter), "•")
        painter.setFont(font)
        painter.setPen(QPen(QColor(C_DIM)))
        painter.drawText(QRectF(sx + 20, rect.y(), rect.width() - 20, rect.height()),
                         int(Qt.AlignLeft | Qt.AlignVCenter), e["text"])
    painter.restore()


class CoverageLegend(QWidget):
    """Compact, always-visible legend of every element drawn in the Coverage tab (swatch + short meaning, wrapped to
    the width; each entry has a hover tooltip).  Painted with the live palette."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._entries = legend_entries()
        self._scale = 1.0
        self.setMouseTracking(True)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Minimum)
        self._update_fonts()

    def _update_fonts(self) -> None:
        self._font = QFont(self.font())
        self._font.setPointSizeF(max(6.0, 8.0 * self._scale))
        self._head_font = QFont(self._font)
        self._head_font.setBold(True)

    def set_font_scale(self, s: float) -> None:
        self._scale = float(s)
        self._update_fonts()
        self._relayout()
        self.update()

    def entries(self) -> List[dict]:
        return list(self._entries)

    def layout_items(self, width: Optional[float] = None):
        w = float(width if width is not None else self.width())
        return _legend_layout(self._entries, w, QFontMetrics(self._font), QFontMetrics(self._head_font))

    def needed_height(self, width: Optional[float] = None) -> int:
        return int(math.ceil(self.layout_items(width)[1]))

    def _relayout(self) -> None:
        self.setMinimumHeight(self.needed_height(max(60, self.width())))

    def resizeEvent(self, ev) -> None:
        super().resizeEvent(ev)
        self._relayout()

    def sizeHint(self) -> QSize:
        return QSize(400, self.needed_height(400))

    def paintEvent(self, ev) -> None:
        p = QPainter(self)
        items, _h = self.layout_items()
        paint_legend(p, items, self._font, self._head_font)
        p.end()

    def tooltip_at(self, pos) -> str:
        items, _h = self.layout_items()
        for rect, e in items:
            if rect.contains(float(pos.x()), float(pos.y())):
                return str(e.get("tip") or e["text"])
        return ""

    def event(self, ev) -> bool:
        if ev.type() == QEvent.ToolTip:
            tip = self.tooltip_at(ev.pos())
            if tip:
                from .tooltip_manager import show_text
                show_text(ev.globalPos(), tip, self)
            ev.accept()
            return True
        return super().event(ev)


class _LegendItem(QGraphicsItem):
    """The legend as ONE scene item (vector: the SVG export keeps it as shapes + text), used by the PNG/SVG export."""

    def __init__(self, items, w: float, h: float, font: QFont, head_font: QFont):
        super().__init__()
        self._items, self._w, self._h, self._font, self._head = items, w, h, font, head_font

    def boundingRect(self) -> QRectF:
        return QRectF(0, 0, self._w, self._h)

    def paint(self, painter, option=None, widget=None) -> None:
        paint_legend(painter, self._items, self._font, self._head)


class _HelpDot(QLabel):
    """A small round '?' whose hover tooltip explains the number(s) next to it (shown through the tooltip manager)."""

    def __init__(self, tip: str = "", parent=None):
        super().__init__("?", parent)
        self.setFixedSize(16, 16)
        self.setAlignment(Qt.AlignCenter)
        self.setCursor(Qt.WhatsThisCursor)
        self.restyle()
        self.setToolTip(tip)

    def restyle(self) -> None:
        self.setStyleSheet(f"QLabel {{ color: {C_TEXT.name()}; border: 1px solid {C_DIM.name()}; border-radius: 8px; "
                           f"font-size: 8pt; font-weight: bold; }}")


# Plain-language help for the coverage summary numbers (the left-column stats box).
_STACK_HELP = (
    "Project metrics are the classifier's own per-taxon numbers, computed once from ALL reads of this node "
    "(not only the reads loaded in this tab).\n\n"
    "• stacking: whether reads pile up on a few short loci (a typical false-positive pattern: a conserved gene). "
    "'not flagged' = no such pile-up; 'present, but supported' = a pile-up exists but enough spread-out evidence remains; "
    "'reference too short to assess' = too short a reference to judge.\n"
    "• concentration = deepest stack / evidence reads. Near 1 = almost every read sits in one stack; low = spread out.\n"
    "• gini = unevenness of depth over 50 bp bins (0 = perfectly even, 1 = everything in one bin). Sparse ancient data "
    "often have high values, which is not a problem by itself.\n"
    "• max depth = the deepest pile of overlapping reads.\n"
    "• top-locus = largest share of one reference's reads that start in the same 10 bp bin (high = clonal pile-up).\n"
    "• best breadth = share of the best-covered reference touched by at least one read."
)
_SCORE_VS_SPOKE = (
    "Cov. score and the RELIC Coverage spoke are different quantities: the score (breadth x evenness) is computed here from "
    "the reads loaded in this tab, so it rises with the number of reads loaded; the spoke is computed by the classifier "
    "from all reads and compares the observed spread with random placement, so use the spoke to compare taxa."
)


def stacking_interpretation(metrics: Optional[dict]) -> str:
    """One plain-language sentence on what the stacking status means for this node ('' when there are no metrics)."""
    if not metrics:
        return ""
    status = metrics.get("stacking_status") or ""
    flags = metrics.get("flags") or []
    if status == "stacking_present_but_supported":
        return "Stacking present: reads pile on a few loci, but enough spread-out evidence remains; check the tracks."
    if status == "short_reference_unassessable":
        return "Stacking not assessable: the reference is too short."
    if "stacked_locus_warning" in flags:
        return "Stacked-locus warning: reads pile on one locus; check the tracks."
    return "Stacking not flagged: reads are spread out, not piled on one spot."


# ─── Coverage graphics views ───────────────────────────────────────────────────

class _HoverTips:
    """Mixin for the QGraphicsViews: hover tooltips for any scene item go through Fillet's bounded, monitor-aware
    popup (tooltip_manager.show_text); ``tooltip_at(pos)`` gives the text under a viewport position."""

    def tooltip_at(self, pos) -> str:
        try:
            for it in self.items(pos):
                tip = it.toolTip()
                if tip:
                    return str(tip)
        except Exception:
            pass
        return ""

    def viewportEvent(self, ev) -> bool:
        if ev.type() == QEvent.ToolTip:
            from .tooltip_manager import show_text, hide_text
            tip = self.tooltip_at(ev.pos())
            if tip:
                show_text(ev.globalPos(), tip, self.viewport())
            else:
                hide_text()
            ev.accept()
            return True
        return super().viewportEvent(ev)


class CoverageSideView(_HoverTips, QGraphicsView):
    """The left (reference details) and right (depth charts) columns: a plain view on a scene that the
    :class:`CoverageGraphicsView` fills; its vertical scroll bar is kept in sync with the middle column."""
    resized = Signal()

    def __init__(self, scene, owner=None, show_vbar: bool = False, parent=None):
        super().__init__(scene, parent)
        self._owner = owner
        self.setRenderHint(QPainter.Antialiasing)
        self.setBackgroundBrush(QBrush(C_BG))
        self.setAlignment(Qt.AlignLeft | Qt.AlignTop)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        # the shared vertical bar is always shown (a bar that pops in and out would change the viewport width and so the
        # chart width, which is what the right column's fixed readable size depends on)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOn if show_vbar else Qt.ScrollBarAlwaysOff)
        self.setFrameShape(QFrame.NoFrame)

    def resizeEvent(self, ev) -> None:
        super().resizeEvent(ev)
        self.resized.emit()

    def wheelEvent(self, event) -> None:
        if (event.modifiers() & Qt.ControlModifier) and self._owner is not None:
            self._owner.wheelEvent(event)     # Ctrl+scroll zooms the middle column from any column
        else:
            super().wheelEvent(event)


class CoverageGraphicsView(_HoverTips, QGraphicsView):
    """Middle column (axis, summary track, depth graph + read track per reference).  It also owns the scenes of the
    left column (``_left_scene``: details per reference) and right column (``_right_scene``: depth charts); all three
    share the same row geometry so rows line up across the columns."""

    _rendering = False
    _render_again = False
    _cancel_draw = False

    def __init__(self, parent=None):
        super().__init__(parent)
        self._scene = QGraphicsScene(self)
        self._left_scene = QGraphicsScene(self)
        self._right_scene = QGraphicsScene(self)
        self.setScene(self._scene)
        self.setRenderHint(QPainter.Antialiasing)
        self.setBackgroundBrush(QBrush(C_BG))
        self.setAlignment(Qt.AlignLeft | Qt.AlignTop)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)   # the right-hand column carries the shared vertical bar
        self.setFrameShape(QFrame.NoFrame)
        self.setTransformationAnchor(QGraphicsView.AnchorUnderMouse)
        self._font_scale: float = 1.0
        self._last_subjects: Optional[List[dict]] = None
        self._last_groups: Optional[list] = None
        self._laid_kind = "single"
        self.read_cap_text: str = f"{_COV_READ_LIMIT:,}"   # W57: set by the panel for the footnote tooltip
        self._last_taxon_name: str = ""
        self._row_geom: Dict[str, tuple] = {}       # W41a: subject_id -> (row y, track width, reference length)
        self._row_ys: List[float] = []              # top y of every drawn reference row (all three columns share it)
        self._row_h: int = _ROW_H
        self._row_h_px: Optional[int] = None        # None = fit the dock (auto); else a user-chosen row height
        self._hl_item = None                         # W41a: highlight rectangle of the alignment window's view
        self._hl_request: Optional[tuple] = None     # (acc, start1, end1), re-applied after every redraw
        self._left_view: Optional[CoverageSideView] = None
        self._right_view: Optional[CoverageSideView] = None
        self._syncing = False
        self._export_notes: List[str] = []
        self._export_scene = None
        self._laid_sig = None
        # draw targets / origins: normal = three scenes; the export builds ONE composite scene (see build_export_scene)
        self._sl, self._sm, self._sr = self._left_scene, self._scene, self._right_scene
        self._xl, self._xm, self._xr = 0.0, float(_MID_PAD), 0.0
        self._lw, self._tw, self._rw = _LABEL_W, 600, _RIGHT_COL_W
        self._update_fonts()

    # ---- wiring --------------------------------------------------------------------------------------------------
    def attach_side_views(self, left: CoverageSideView, right: CoverageSideView) -> None:
        """Register the left/right column views: shares the vertical scroll position and re-lays out on a resize."""
        self._left_view, self._right_view = left, right
        views = (self, left, right)
        for v in views:
            v.verticalScrollBar().valueChanged.connect(lambda val, _v=v: self._sync_vscroll(_v, val))
        left.resized.connect(self._schedule_relayout)
        right.resized.connect(self._schedule_relayout)

    def _sync_vscroll(self, src, val: int) -> None:
        if self._syncing:
            return
        self._syncing = True
        try:
            for v in (self, self._left_view, self._right_view):
                if v is not None and v is not src and v.verticalScrollBar().value() != val:
                    v.verticalScrollBar().setValue(val)
        except RuntimeError:     # a column view is already being destroyed (panel teardown): nothing to sync
            pass
        finally:
            self._syncing = False

    def set_row_height(self, px: Optional[int]) -> None:
        """User row-height choice (None = fit the dock); redraws."""
        self._row_h_px = int(px) if px else None
        self._rerender()

    def set_export_notes(self, lines: List[str]) -> None:
        self._export_notes = [str(x) for x in lines if x]

    # ---- fonts / metrics -----------------------------------------------------------------------------------------
    def _update_fonts(self) -> None:
        s = self._font_scale
        self._label_font = QFont("Segoe UI", max(1, int(9 * s)))
        self._axis_font = QFont("Consolas", max(1, int(8 * s)))
        self._small_font = QFont("Consolas", max(1, int(6 * s)))
        self._bold_font = QFont("Segoe UI", max(1, int(7 * s)), QFont.Bold)
        self._dim_font = QFont("Segoe UI", max(1, int(7 * s)))

    def min_row_height(self) -> int:
        """The smallest row height that still holds the left column's text block (name, cov/reads line, 4 stat lines)."""
        fl, fa = QFontMetrics(self._label_font), QFontMetrics(self._axis_font)
        need = 2 * 3 + fl.height() + 2 + fa.height() + 3 + 4 * fa.height() + 2
        return int(max(_ROW_H, math.ceil(need)))

    def row_height(self, n_rows: int, hdr: float = _HDR_H) -> int:
        """Row height: a user choice, else fitted to the dock (clamped between the minimum and _ROW_H_MAX; more rows than
        fit just scroll)."""
        lo = self.min_row_height()
        if self._row_h_px:
            return int(max(lo, min(int(self._row_h_px), 600)))
        if n_rows <= 0:
            return lo
        avail = self.viewport().height() - hdr - 8
        per = avail / float(n_rows) - _ROW_GAP
        return int(max(lo, min(_ROW_H_MAX, per)))

    def _track_width(self) -> int:
        """Middle-column track width: the viewport minus the y-tick margin; 1 scene unit == 1 px (no horizontal view
        scaling at 1x zoom)."""
        return max(_MIN_TRACK_W, self.viewport().width() - _MID_PAD - _MID_RIGHT)

    def _col_widths(self) -> Tuple[int, int, int]:
        lw = max(_MIN_LEFT_W, self._left_view.viewport().width()) if self._left_view is not None else _LABEL_W
        rw = max(_MIN_RIGHT_W, self._right_view.viewport().width()) if self._right_view is not None else _RIGHT_COL_W
        return int(lw), int(self._track_width()), int(rw)

    # ---- text helper ---------------------------------------------------------------------------------------------
    def _txt(self, scene, text: str, font: QFont, colour, x: float, y: float, tip: str = "",
             elide: Optional[float] = None):
        """A text item with zero document margin (so positions are exact), optionally elided to ``elide`` px (the full
        text becomes the tooltip when elided)."""
        shown = QFontMetrics(font).elidedText(text, Qt.ElideRight, int(elide)) if elide else text
        it = QGraphicsTextItem(shown)
        it.setFont(font)
        it.setDefaultTextColor(colour)
        it.document().setDocumentMargin(0)
        it.setPos(x, y)
        it.setFlag(it.ItemIgnoresTransformations, True)
        it.setZValue(2)
        tip = tip or (text if shown != text else "")
        if tip:
            it.setToolTip(tip)
        scene.addItem(it)
        return it

    def _gutter_item(self, text: str, font: QFont, colour, x: float, y: float, tooltip: str = "",
                     width: float = _TEXT_W):
        """Kept for compatibility: a single-line label elided to ``width`` px (added to the left column)."""
        return self._txt(self._sl, text, font, colour, x, y, tip=tooltip, elide=width)

    def set_font_scale(self, v: float) -> None:
        self._font_scale = v
        self._update_fonts()
        self._rerender()

    def refresh_theme(self) -> None:
        """Re-apply the current C_* palette (backgrounds + rebuild the scenes)."""
        self.setBackgroundBrush(QBrush(C_BG))
        for sv in (self._left_view, self._right_view):
            if sv is not None:
                sv.setBackgroundBrush(QBrush(C_BG))
        self._rerender()

    # ---- resize / relayout ---------------------------------------------------------------------------------------
    def _sig(self) -> tuple:
        lw, tw, rw = self._col_widths()
        return (lw, tw, rw, self.viewport().height() if self._row_h_px is None else 0)

    def _schedule_relayout(self) -> None:
        from qtpy.QtCore import QTimer
        if getattr(self, "_relayout_timer", None) is None:
            self._relayout_timer = QTimer(self)
            self._relayout_timer.setSingleShot(True)
            self._relayout_timer.timeout.connect(self._relayout)
        self._relayout_timer.start(150)

    def resizeEvent(self, ev) -> None:
        super().resizeEvent(ev)
        if self._laid_sig is not None:
            self._schedule_relayout()

    def _relayout(self) -> None:
        try:
            cur, old = self._sig(), self._laid_sig
            if old is None or (self._last_subjects is None and self._last_groups is None):
                return
            if any(abs(a - b) > 8 for a, b in zip(cur, old)):
                self._rerender()
        except RuntimeError:      # the panel is being torn down (a Qt object is already deleted): nothing to redraw
            pass

    def _safe_rerender(self) -> None:
        try:
            self._rerender()
        except RuntimeError:
            pass

    def _rerender(self) -> None:
        if self._laid_kind == "multi" and self._last_groups is not None:
            self.load_coverage_multi(self._last_groups)
        elif self._last_subjects is not None:
            self.load_coverage(self._last_subjects, self._last_taxon_name)

    def wheelEvent(self, event: QWheelEvent) -> None:
        try:
            if event.modifiers() & Qt.ControlModifier:
                delta = event.angleDelta()
                factor = 1.15 if (delta is not None and delta.y() > 0) else 1.0 / 1.15
                # Clamp horizontal zoom to [1x (= fit), 200x]
                cur_sx = self.transform().m11()
                new_sx = cur_sx * factor
                if 1.0 <= new_sx <= 200.0:
                    self.scale(factor, 1.0)
                event.accept()
            else:
                super().wheelEvent(event)
        except Exception:
            super().wheelEvent(event)

    # ---- (re)building the scenes ---------------------------------------------------------------------------------
    def _use_own_scenes(self) -> None:
        self._sl, self._sm, self._sr = self._left_scene, self._scene, self._right_scene
        self._xl, self._xm, self._xr = 0.0, float(_MID_PAD), 0.0

    def _render(self) -> None:
        """Clear + redraw the three column scenes from the remembered data."""
        if getattr(self, "_rendering", False):
            # a draw is in progress (the row loop pumps the event loop): a nested redraw would clear the scenes under it;
            # redo once the running draw is finished instead
            self._render_again = True
            return
        self._rendering = True
        self._render_again = False
        self._cancel_draw = False
        try:
            self._render_once()
        finally:
            self._rendering = False
        self._restart_if_requested()

    def _restart_if_requested(self) -> None:
        """Start the deferred redraw when a render was requested while a draw/export was in progress."""
        if getattr(self, "_render_again", False):
            self._render_again = False
            from qtpy.QtCore import QTimer
            if getattr(self, "_again_timer", None) is None:       # a child timer dies with the view (no stale callback)
                self._again_timer = QTimer(self)
                self._again_timer.setSingleShot(True)
                self._again_timer.timeout.connect(self._safe_rerender)
            self._again_timer.start(0)

    def _render_once(self) -> None:
        self._use_own_scenes()
        scenes = (self._left_scene, self._scene, self._right_scene)
        for sc in scenes:
            sc.clear()
            # 2026-09-22 fix (real freeze reproduced live via py-spy): QGraphicsScene's default BspTreeIndex rebuilds its
            # spatial index on EVERY addItem(); thousands of per-read rectangles made that index the bottleneck.  NoIndex
            # during the bulk add, restored after (Qt's documented fix for this pattern).
            sc.setItemIndexMethod(QGraphicsScene.NoIndex)
        self._row_geom = {}
        self._row_ys = []
        self._hl_item = None
        lw, tw, rw = self._col_widths()
        self._lw, self._tw, self._rw = lw, tw, rw
        self._laid_sig = self._sig()
        total_h = self._draw_all()
        if getattr(self, "_cancel_draw", False):
            # panel.clear() arrived while the row loop pumped events: leave nothing of the abandoned draw on screen
            self._cancel_draw = False
            self.clear_all()
            for sc in scenes:
                sc.setItemIndexMethod(QGraphicsScene.BspTreeIndex)
            return
        self._left_scene.setSceneRect(QRectF(0, 0, lw, total_h))
        self._scene.setSceneRect(QRectF(0, 0, _MID_PAD + tw + _MID_RIGHT, total_h))
        self._right_scene.setSceneRect(QRectF(0, 0, rw, total_h))
        for sc in scenes:
            sc.setItemIndexMethod(QGraphicsScene.BspTreeIndex)
        self.resetTransform()
        self.verticalScrollBar().setValue(0)
        if self._hl_request is not None:
            self.highlight_window(*self._hl_request)

    def _has_data(self) -> bool:
        if self._laid_kind == "multi":
            return bool(self._last_groups)
        return bool(self._last_subjects)

    def clear_all(self) -> None:
        """Empty all three columns (panel.clear())."""
        if getattr(self, "_rendering", False):
            self._cancel_draw = True      # a draw is pumping events right now: it stops at the next row and cleans up
            self._render_again = False
        for sc in (self._left_scene, self._scene, self._right_scene):
            sc.clear()
        self._row_geom = {}
        self._row_ys = []
        self._hl_item = None
        self._hl_request = None
        self._last_subjects = None
        self._last_groups = None
        self._laid_sig = None

    def load_coverage(self, subjects: List[dict], taxon_name: str) -> None:
        self._last_subjects = subjects
        self._last_taxon_name = taxon_name
        self._last_groups = None
        self._laid_kind = "single"
        self._render()

    def load_coverage_multi(
        self,
        groups: List[Tuple],   # (node_name, QColor, subjects_list)
        max_per_node: int = 5,
    ) -> None:
        """Overlay view: show coverage tracks for multiple nodes, separated by colored headers."""
        self._laid_kind = "multi"
        self._last_groups = list(groups) if groups else []
        self._last_subjects = None
        self._multi_max = max_per_node
        self._render()

    def _draw_all(self) -> float:
        return self._draw_multi() if self._laid_kind == "multi" else self._draw_single()

    def _draw_empty(self, text: str) -> float:
        lbl = QGraphicsTextItem(text)
        lbl.setDefaultTextColor(C_DIM)
        lbl.setFont(QFont("Segoe UI", 10))
        lbl.setPos(self._xm, 6)
        self._sm.addItem(lbl)
        return 70.0

    # ---- single node ---------------------------------------------------------------------------------------------
    def _draw_single(self) -> float:
        subjects = self._last_subjects or []
        if not subjects:
            return self._draw_empty("No coverage data\n(requires inspection-format BLAST)")
        max_slen = max((s.get("slen") or 1) for s in subjects)
        self._row_h = row_h = self.row_height(len(subjects))
        tick_xs = self._draw_axis(max_slen, self._tw)
        y = self._draw_summary(subjects, max_slen, self._tw, taxon_name=self._last_taxon_name)
        self._draw_column_titles()
        from qtpy.QtWidgets import QApplication as _QApp
        for i, subj in enumerate(subjects):
            self._draw_row(subj, max_slen, self._tw, y, row_h)
            y += row_h + _ROW_GAP
            if i % 3 == 0:
                _QApp.processEvents()     # keeps the UI responsive for large numbers of rows
                if self._cancel_draw:
                    return y
        total_h = y + 10
        self._draw_grid_lines(tick_xs, total_h)
        return total_h

    @staticmethod
    def _row_reads(subj: dict) -> int:
        slen = int(subj.get("slen") or 0)
        if subj.get("from_cache") and "_prof" in subj:
            return int(subj.get("n_valid") or 0)
        return len(_valid_intervals(subj.get("intervals") or [], slen or 1))

    # ---- overlay (several nodes) ---------------------------------------------------------------------------------
    def _draw_multi(self) -> float:
        groups = self._last_groups or []
        if not groups:
            return self._draw_empty("No coverage data")
        max_per_node = getattr(self, "_multi_max", 5)
        max_slen = 1
        for _, _, subjects in groups:
            for s in (subjects or []):
                max_slen = max(max_slen, s.get("slen") or 1)
        n_rows = sum(max(1, len((s or [])[:max_per_node])) for _, _, s in groups)
        self._row_h = row_h = self.row_height(n_rows, hdr=_AXIS_H)
        tick_xs = self._draw_axis(max_slen, self._tw)
        self._draw_column_titles()
        y = float(_AXIS_H)
        hdr_h = 28.0
        from qtpy.QtWidgets import QApplication as _QApp
        for node_name, color, subjects in groups:
            subjects = (subjects or [])[:max_per_node]
            hdr_bg = QColor(color)
            hdr_bg.setAlphaF(0.18)
            for sc, x0, w in ((self._sl, self._xl, self._lw), (self._sm, 0.0, _MID_PAD + self._tw + _MID_RIGHT),
                              (self._sr, self._xr, self._rw)):
                r = QGraphicsRectItem(x0, y, w, hdr_h)
                r.setBrush(QBrush(hdr_bg))
                r.setPen(QPen(Qt.NoPen))
                sc.addItem(r)
            stripe = QGraphicsRectItem(self._xl, y, 4, hdr_h)
            stripe.setBrush(QBrush(color))
            stripe.setPen(QPen(Qt.NoPen))
            self._sl.addItem(stripe)
            self._txt(self._sl, node_name[:50], self._bold_font, color, self._xl + 8, y + 6, tip=node_name,
                      elide=self._lw - 16)
            y += hdr_h
            if not subjects:
                self._txt(self._sl, "  No coverage data for this node", self._dim_font, C_DIM, self._xl, y + 4)
                y += row_h
            else:
                for i, subj in enumerate(subjects):
                    self._draw_row(subj, max_slen, self._tw, y, row_h)
                    y += row_h + _ROW_GAP
                    if i % 3 == 0:
                        _QApp.processEvents()
                        if self._cancel_draw:
                            return y
            y += 4
        total_h = y + 10
        self._draw_grid_lines(tick_xs, total_h)
        return total_h

    # ---- headers / axis / grid -----------------------------------------------------------------------------------
    def _draw_column_titles(self) -> None:
        """Column captions in the left and right headers (the middle column's header is the axis + summary track)."""
        self._txt(self._sl, "Reference and coverage details", self._axis_font, C_DIM, self._xl + 4, 2,
                  tip="Left column: for every reference, its name and length, mean depth, share of bases at >=1x / >=3x, "
                      "bins, longest gap, the assembly class and the number of reads.", elide=self._lw - 8)
        right_tip = ("Right column: for every reference, the share of its bases covered at depth >= 1x, >= 3x and >= 10x "
                     "(a full bar = 100% of the reference). Rows line up with the references in the middle column.")
        self._txt(self._sr, "Depth coverage by reference", self._axis_font, C_DIM, self._xr + 6, 2, tip=right_tip,
                  elide=self._rw - 10)
        self._txt(self._sr, "Bases covered at depth", self._bold_font, C_TEXT, self._xr + 6, _AXIS_H + 2, tip=right_tip,
                  elide=self._rw - 10)
        self._txt(self._sr, "≥1×  ·  ≥3×  ·  ≥10×  (full bar = 100%)", self._dim_font, C_DIM,
                  self._xr + 6, _AXIS_H + 2 + QFontMetrics(self._bold_font).height() + 2, tip=right_tip,
                  elide=self._rw - 10)

    def _draw_axis(self, slen: int, track_w: int) -> List[float]:
        """Draw x-axis ticks and labels (middle column). Returns tick x positions in scene coords."""
        xm, sm = self._xm, self._sm
        # the axis caption sits at the right edge of the LEFT column's header, level with the tick labels (it used to
        # start at the first tick and ran into the "0" / "2K" labels)
        cap = "genome position (bp) →"
        cap_w = QFontMetrics(self._axis_font).horizontalAdvance(cap)
        self._txt(self._sl, cap, self._axis_font, C_DIM, self._xl + self._lw - cap_w - 6, 15,
                  tip="Position along the reference (bp); all references are drawn to the scale of the longest one. "
                      "Ctrl+scroll zooms horizontally.")
        line = QGraphicsLineItem(xm, _AXIS_H - 4, xm + track_w, _AXIS_H - 4)
        line.setPen(QPen(C_BORDER, 1))
        sm.addItem(line)
        tick = _nice_tick(slen)
        tick_xs: List[float] = []
        pos = 0
        while pos <= slen:
            x = xm + (pos / slen) * track_w
            tick_xs.append(x)
            tick_line = QGraphicsLineItem(x, _AXIS_H - 8, x, _AXIS_H - 4)
            tick_line.setPen(QPen(C_BORDER, 1))
            sm.addItem(tick_line)
            lbl = QGraphicsTextItem(format_bp(pos, bp_unit_for_span(slen)))   # shared with the PDF (bp_format)
            lbl.setFont(self._axis_font)
            lbl.setDefaultTextColor(C_DIM)
            lbl.setPos(x - lbl.boundingRect().width() / 2, 0)
            lbl.setFlag(lbl.ItemIgnoresTransformations, True)
            sm.addItem(lbl)
            pos += tick
        return tick_xs

    def _draw_grid_lines(self, tick_xs: List[float], total_h: float) -> None:
        """Semi-transparent vertical grid lines at each tick (middle column)."""
        from .theme_sync import map_colour as _tc   # W33: scene chrome follows the active theme
        grid_color = QColor(_tc("#2c3a4a"))
        grid_color.setAlpha(60)
        grid_pen = QPen(grid_color, 0.5)
        grid_pen.setStyle(Qt.DotLine)
        for x in tick_xs:
            gl = QGraphicsLineItem(x, _AXIS_H, x, total_h)
            gl.setPen(grid_pen)
            gl.setZValue(-1)   # behind everything else
            self._sm.addItem(gl)

    def _draw_summary(self, subjects: List[dict], total_max_slen: int, track_w: int,
                      taxon_name: str = "") -> float:
        """Summary overview (area chart of all references): the label goes in the left column, the track in the middle.
        Returns the y where the first reference row starts."""
        _SUMM_Y = _AXIS_H + 2
        xm, sm = self._xm, self._sm
        n_refs = len(subjects)
        from .. import tip_details as _td
        tip_text = (
            f"Coverage summary for {taxon_name or 'selected taxon'}: "
            f"{n_refs} reference sequence{'s' if n_refs != 1 else ''}, read depth summed (blue area, scaled to its own "
            "maximum). Stripe colour under the area = read posterior (green high, red low). Press F1 for details."
        )
        self.setProperty("manual_target", _td.anchor("cov_summary"))
        self._txt(self._sl, "Coverage Summary", self._bold_font, C_TEXT, self._xl + 4, _SUMM_Y, tip=tip_text)
        fh = QFontMetrics(self._bold_font).height() + 2
        if taxon_name:
            self._txt(self._sl, taxon_name, self._dim_font, C_DIM, self._xl + 4, _SUMM_Y + fh,
                      tip=taxon_name + "\n\n" + tip_text, elide=self._lw - 10)
        self._txt(self._sl, f"{n_refs} reference sequence{'s' if n_refs != 1 else ''}", self._dim_font, C_DIM,
                  self._xl + 4, _SUMM_Y + fh + QFontMetrics(self._dim_font).height() + 2, tip=tip_text,
                  elide=self._lw - 10)

        bg = QGraphicsRectItem(xm, _SUMM_Y, track_w, _SUMM_H)
        from .theme_sync import map_colour as _tc
        bg.setBrush(QBrush(QColor(_tc("#0d1117"))))
        bg.setPen(QPen(C_BORDER, 0.5))
        bg.setToolTip(tip_text)
        sm.addItem(bg)
        if total_max_slen <= 0:
            return _SUMM_Y + _SUMM_H + 8

        n_bins = max(1, min(1000, int(track_w)))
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
            for iv in subj.get("intervals") or []:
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
        chart_h = _SUMM_H - 6 - 2
        bin_w = track_w / n_bins
        area_path = QPainterPath()
        area_path.moveTo(xm, base_y)
        crest_path = QPainterPath()
        for bi in range(n_bins):
            bx = xm + bi * bin_w
            sy = base_y - (depth[bi] / max_depth) * chart_h
            area_path.lineTo(bx, sy)
            if bi == 0:
                crest_path.moveTo(bx, sy)
            else:
                crest_path.lineTo(bx, sy)
        area_path.lineTo(xm + track_w, base_y)
        area_path.closeSubpath()
        fill_color = QColor(_SUMMARY_BLUE)
        fill_color.setAlphaF(0.6)
        area_item = QGraphicsPathItem(area_path)
        area_item.setBrush(QBrush(fill_color))
        area_item.setPen(QPen(Qt.NoPen))
        area_item.setToolTip("Summary track: read depth summed over all " + str(n_refs) + " shown reference(s), scaled to "
                             f"its own maximum (peak = {max_depth:g} reads in one of {n_bins} bins).\n" + tip_text)
        sm.addItem(area_item)
        crest_item = QGraphicsPathItem(crest_path)
        crest_item.setPen(QPen(C_BLUE, 1.0))
        crest_item.setBrush(QBrush(Qt.NoBrush))
        sm.addItem(crest_item)

        stripe_tip = ("Read stripe: one coloured stripe per read, coloured by the read's posterior "
                      "(green >= 0.90, yellow >= 0.70, orange >= 0.50, red < 0.50).")
        for subj in subjects:
            slen = int(subj.get("slen") or total_max_slen)
            if slen <= 0:
                continue
            for iv in subj.get("intervals") or []:
                try:
                    a = int(iv.get("a") or 0)
                    b = int(iv.get("b") or 0)
                    if a >= b:
                        continue
                    ix = xm + (a / total_max_slen) * track_w
                    iw = max(1.0, (b - a) / total_max_slen * track_w)
                    bar = QGraphicsRectItem(ix, base_y, iw, 6)
                    bar.setBrush(QBrush(_posterior_color(float(iv.get("posterior") or 0))))
                    bar.setPen(QPen(Qt.NoPen))
                    bar.setOpacity(0.75)
                    bar.setToolTip(stripe_tip)
                    sm.addItem(bar)
                except Exception:
                    continue
        return _SUMM_Y + _SUMM_H + 8

    # ---- one reference row ---------------------------------------------------------------------------------------
    def _draw_row(self, subj: dict, max_slen: int, track_w: int, y: float, row_h: Optional[float] = None) -> None:
        row_h = float(row_h or self._row_h)
        xm, sm, sl, sr = self._xm, self._sm, self._sl, self._sr
        lay = row_layout(row_h)
        slen = int(subj.get("slen") or max_slen or 1)
        name = str(subj.get("name") or subj.get("subject_id") or "?")
        intervals = subj.get("intervals") or []
        ref_w = (slen / max_slen) * track_w if max_slen > 0 else track_w
        self._row_geom[str(subj.get("subject_id") or "")] = (y, ref_w, slen)     # W41a: for highlight_window
        self._row_ys.append(y)
        bp_str = f"{slen:,} bp"
        from .theme_sync import map_colour as _tc

        # ── data for all three columns ───────────────────────────────────────────────────────────────────────────
        valid_ivs = _valid_intervals(intervals, slen)
        _cached_row = subj.get("from_cache") and "_prof" in subj          # W63: profile over ALL reads, precomputed
        n_valid_reads = int(subj.get("n_valid") or 0) if _cached_row else len(valid_ivs)
        prof = subj["_prof"] if _cached_row else row_depth_profile(valid_ivs, slen)
        ref_score, ref_breadth, ref_evenness = _coverage_score([subj])
        _genes_txt = subj.get("_genes_text") or ""          # W65: per-gene reads / breadth / depth (stored annotations)

        # ── row backgrounds + separator (left and right columns; the middle keeps the dark plot background) ─────
        row_tip = (f"{name}\n{bp_str}\n{n_valid_reads:,} read{'s' if n_valid_reads != 1 else ''} on this reference "
                   f"(cov={ref_score:.2f})" + (f"\n\n{_genes_txt}" if _genes_txt else ""))
        bg_col = QColor(_tc("#131a28"))
        bg_col.setAlphaF(0.85)
        for sc, x0, w in ((sl, self._xl, self._lw - 2), (sr, self._xr + 2, self._rw - 4)):
            rb = QGraphicsRectItem(x0, y, w, row_h)
            rb.setBrush(QBrush(bg_col))
            rb.setPen(QPen(Qt.NoPen))
            rb.setZValue(1)
            rb.setToolTip(row_tip)
            sc.addItem(rb)
        sep_col = QColor(C_BORDER)
        sep_col.setAlpha(120)
        sep = QGraphicsLineItem(self._xm - _MID_PAD, y + row_h + _ROW_GAP / 2.0 - 0.5,
                                xm + track_w + _MID_RIGHT, y + row_h + _ROW_GAP / 2.0 - 0.5)
        sep.setPen(QPen(sep_col, 0.8))
        sep.setZValue(-1)
        sm.addItem(sep)

        # ── LEFT column: name, cov score + reads, stats block ───────────────────────────────────────────────────
        tw_ = self._lw - 12
        cy = y + lay["pad"]
        self._txt(sl, f"{name} — {bp_str}", self._label_font, C_TEXT, self._xl + 4, cy,
                  tip=f"{name}\n{bp_str}" + (f"\n\n{_genes_txt}" if _genes_txt else ""), elide=tw_)
        cy += QFontMetrics(self._label_font).height() + 2
        score_lbl = self._txt(sl, f"cov={ref_score:.2f}", self._axis_font, QColor(_score_badge_style(ref_score)),
                              self._xl + 4, cy,
                              tip=(f"Per-reference coverage score\n  breadth  = {ref_breadth:.2f}\n"
                                   f"  evenness = {ref_evenness:.2f}\n  score    = {ref_score:.3f}"))
        n_reads = n_valid_reads
        cnt_x = self._xl + 4 + score_lbl.boundingRect().width() + 10
        self._txt(sl, f"{n_reads:,} read{'s' if n_reads != 1 else ''}", self._axis_font, C_DIM, cnt_x, cy,
                  tip=f"{n_reads:,} read{'s' if n_reads != 1 else ''} aligned to this reference in this view.")
        cy += QFontMetrics(self._axis_font).height() + 3

        # ── MIDDLE column: depth graph ───────────────────────────────────────────────────────────────────────────
        # Depth (x) per bin -- the same shared profile as the PDF damage-page panel
        # (coarse_coverage.depth_profile: adaptive bins, Poisson band, cumulative >=1/3/10x).
        depth_x = prof["depth_x"] if prof else []
        n_bins = len(depth_x) or 1
        mean_d = prof["mean_depth"] if prof else 0.0
        band_lo = prof["band_lo"] if prof else 0.0
        band_hi = prof["band_hi"] if prof else 0.0
        y_max = max(max(depth_x, default=0.0), band_hi, 1.15) * 1.12     # 1x reference always visible
        if depth_x:
            k_ = max(1, int(round(len(depth_x) * 0.24)))
            y_max = max(y_max, max(depth_x[-k_:] + [band_hi, 1.0]) / 0.5)
        density_y = y + lay["dens_y"]
        DH = lay["dens_h"]
        bin_w = ref_w / n_bins

        def _yy(v: float) -> float:
            return density_y + DH - min(1.0, v / y_max) * DH

        if prof:
            band = QGraphicsRectItem(xm, _yy(band_hi), ref_w, max(0.5, _yy(band_lo) - _yy(band_hi)))
            band.setBrush(QBrush(QColor(154, 165, 177, 80)))
            band.setPen(QPen(Qt.NoPen))
            band.setToolTip("Grey band: expected depth range (mean ± 2 sd) if the same reads were placed uniformly at "
                            f"random on this reference ({band_lo:.3g}× to {band_hi:.3g}×).")
            sm.addItem(band)
            for bi, d in enumerate(depth_x):          # empty bins shaded red
                if d <= 1e-12:
                    gap = QGraphicsRectItem(xm + bi * bin_w, density_y, bin_w + 0.5, DH)
                    gap.setBrush(QBrush(QColor(217, 83, 79, 55)))
                    gap.setPen(QPen(Qt.NoPen))
                    gap.setToolTip(f"Gap: no read overlaps this {format_bin_width(prof['bin_bp'])} bin of the reference.")
                    sm.addItem(gap)
        depth_color = QColor(_DEPTH_BLUE)
        for bi, d in enumerate(depth_x):
            if d <= 1e-12:
                continue
            bh = max(1.0, (min(d, y_max) / y_max) * DH)
            bar = QGraphicsRectItem(xm + bi * bin_w, density_y + DH - bh, bin_w + 0.5, bh)
            bar.setBrush(QBrush(depth_color))
            bar.setPen(QPen(Qt.NoPen))
            bar.setOpacity(0.7)
            bar.setToolTip(f"Depth {d:.3g}× in this {format_bin_width(prof['bin_bp'])} bin "
                           f"(mean depth of this reference {mean_d:.3g}×).")
            sm.addItem(bar)
        if prof:
            for val, style, col in ((mean_d, Qt.DashLine, QColor("#888888")), (1.0, Qt.DotLine, QColor("#dddddd"))):
                ln = QGraphicsLineItem(xm, _yy(val), xm + ref_w, _yy(val))
                pn = QPen(col, 0.8)
                pn.setStyle(style)
                ln.setPen(pn)
                ln.setToolTip(f"{'Dashed line: mean depth' if val == mean_d else 'Dotted line: 1x'} ({val:.3g}×)")
                sm.addItem(ln)

            # ── LEFT column stats block (4 lines, same wording as the PDF header) ───────────────────────────────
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
            _fm = QFontMetrics(self._axis_font)
            self._txt(sl, "\n".join(_fm.elidedText(_ln, Qt.ElideRight, int(tw_)) for _ln in stats_txt.split("\n")),
                      self._axis_font, C_DIM, self._xl + 4, cy,
                      tip=stats_txt + "\n\n" +
                      "Depth (x) per bin = sum of aligned read bases overlapping the bin / bin width.\n"
                      "Grey band = mean ± 2 sd expected if the same reads were placed uniformly at random.\n"
                      "Dotted line = 1x; dashed line = mean depth.\n"
                      f"{assembly_tier_criterion(tier_)}\n"
                      "(Coverage classes: A >=80% of reference at >=3x; B >=80% at >=1x or >=50% at >=3x; "
                      "C >=50% at >=1x; D below.)\n"
                      + (f"Computed from all {n_valid_reads:,} read(s) of this node (precomputed when the file was written); "
                         "the read bars show an evenly spaced sample of them."
                         if _cached_row else
                         f"Computed from the {len(valid_ivs)} read(s) loaded for this panel (at most "
                         f"{self.read_cap_text} per taxon; raise it or use 'Load entire node' in the header); "
                         "the Assembly tab / PDF use all reads."))

        # ── MIDDLE: baseline, y ticks ────────────────────────────────────────────────────────────────────────────
        base = QGraphicsLineItem(xm, density_y + DH, xm + ref_w, density_y + DH)
        base.setPen(QPen(C_BORDER, 0.5))
        sm.addItem(base)
        _y_ticks = [(0.0, density_y + DH), (1.0, _yy(1.0)), (y_max, density_y)]
        _last_ty = None
        for tick_v, ty in _y_ticks:
            tick_mark = QGraphicsLineItem(xm - 3, ty, xm, ty)
            tick_mark.setPen(QPen(C_BORDER, 0.8))
            sm.addItem(tick_mark)
            # W55: two ticks (0 and the 1x line, on deep rows) < 12 px apart overprinted: keep the mark, drop the number
            if _last_ty is not None and abs(ty - _last_ty) < 12:
                continue
            _last_ty = ty
            tick_lbl = QGraphicsTextItem(f"{tick_v:.2g}" if tick_v else "0")
            tick_lbl.setFont(self._small_font)
            tick_lbl.setDefaultTextColor(C_DIM)
            tick_lbl.setFlag(tick_lbl.ItemIgnoresTransformations, True)
            tick_lbl.setPos(xm - tick_lbl.boundingRect().width() - 3, ty - 6)
            sm.addItem(tick_lbl)

        # ── MIDDLE: reference lane + read bars filling the track ─────────────────────────────────────────────────
        track_y = y + lay["track_y"]
        TH = lay["track_h"]
        lane_col = QColor(C_BORDER)
        lane_col.setAlpha(110)
        lane = QGraphicsRectItem(xm, track_y, ref_w, TH)
        lane.setBrush(QBrush(lane_col))
        lane.setPen(QPen(Qt.NoPen))
        lane.setToolTip(f"Reference sequence {name} ({bp_str}), drawn to scale. Each coloured bar is one read.")
        sm.addItem(lane)
        for iv in valid_ivs:
            try:
                a = int(iv.get("a") or 0)
                b = int(iv.get("b") or 0)
                if a >= b or slen == 0:
                    continue
                x1 = xm + (a / slen) * ref_w
                x2 = xm + (b / slen) * ref_w
                post = float(iv.get("posterior") or 0)
                bar = QGraphicsRectItem(x1, track_y, max(x2 - x1, 1.5), TH)
                bar.setBrush(QBrush(_posterior_color(post)))
                bar.setPen(QPen(Qt.NoPen))
                bar.setOpacity(0.75)
                bar.setToolTip(f"Read {iv.get('read_id') or '?'}\nPos: {a}–{b}\nPosterior: {post:.3f} "
                               f"({_posterior_word(post)})")
                sm.addItem(bar)
            except Exception:
                continue

        # scale bar (lower right of the track), label to its left so it fits the thin strip
        scale_bp = _nice_tick(slen, target_n=5)
        scale_px = (scale_bp / slen) * ref_w if slen > 0 else 0
        if scale_px > 5:
            sx = xm + ref_w - scale_px
            sy = y + lay["scale_y"] + lay["scale_h"] / 2.0
            sbar = QGraphicsLineItem(sx, sy, sx + scale_px, sy)
            sbar.setPen(QPen(C_DIM, 1.5))
            sbar.setToolTip(f"Scale bar: {scale_bp:,} bp")
            sm.addItem(sbar)
            txt = f"{scale_bp // 1000}kb" if scale_bp >= 1000 else f"{scale_bp}bp"
            slbl = QGraphicsTextItem(txt)
            slbl.setFont(self._small_font)
            slbl.setDefaultTextColor(C_DIM)
            slbl.document().setDocumentMargin(0)
            slbl.setPos(sx - slbl.boundingRect().width() - 3, sy - slbl.boundingRect().height() / 2.0)
            slbl.setFlag(slbl.ItemIgnoresTransformations, True)
            slbl.setToolTip(f"Scale bar: {scale_bp:,} bp")
            sm.addItem(slbl)

        # ── RIGHT column: fixed-size depth chart, aligned with this row ─────────────────────────────────────────
        self._draw_right_row(prof, y, row_h, slen, n_valid_reads)

    def _draw_right_row(self, prof, y: float, row_h: float, slen: int, n_reads: int) -> None:
        sr = self._sr
        fm = QFontMetrics(self._axis_font)
        if not prof:
            self._txt(sr, "no reads to chart", self._dim_font, C_DIM, self._xr + 8, y + row_h / 2.0 - 6)
            return
        thr = tuple(CUM_THRESHOLDS)
        label_w = max(fm.horizontalAdvance(f"≥{t}×") for t in thr) + 4
        pct_w = fm.horizontalAdvance("100%") + 6
        x0 = self._xr + 8
        bar_x = x0 + label_w + 4
        bar_w = max(20.0, self._rw - 8 - 10 - label_w - 4 - pct_w - 4)
        top = y + 4
        slot = (row_h - 8) / float(len(thr))
        bar_h = max(6.0, min(slot * 0.58, 20.0))
        for i, t in enumerate(thr):
            frac = float(prof["cum"][t])
            cy = top + i * slot + slot / 2.0
            tip = (f"{fmt_pct(frac)} of this reference's {slen:,} bp is covered at depth ≥{t}× "
                   f"(at least {t} aligned read base{'s' if t != 1 else ''} over the base).\n"
                   f"Full bar = 100% of the reference; {n_reads:,} read(s) in this view.")
            lbl = self._txt(sr, f"≥{t}×", self._axis_font, C_DIM, x0, cy - fm.height() / 2.0, tip=tip)
            bgr = QGraphicsRectItem(bar_x, cy - bar_h / 2.0, bar_w, bar_h)
            bgr.setBrush(QBrush(QColor(228, 232, 236, 90)))
            bgr.setPen(QPen(Qt.NoPen))
            bgr.setToolTip(tip)
            sr.addItem(bgr)
            fg = QGraphicsRectItem(bar_x, cy - bar_h / 2.0, bar_w * max(0.0, min(1.0, frac)), bar_h)
            fg.setBrush(QBrush(QColor(_DEPTH_BLUE)))
            fg.setPen(QPen(Qt.NoPen))
            fg.setZValue(2)
            fg.setToolTip(tip)
            sr.addItem(fg)
            self._txt(sr, fmt_pct(frac), self._axis_font, C_TEXT, bar_x + bar_w + 4, cy - fm.height() / 2.0, tip=tip)

    # ---- alignment-window highlight ------------------------------------------------------------------------------
    def highlight_window(self, acc: str, start1: int, end1: int, scroll: bool = True) -> bool:
        """W41a: mark 1-based ``start1..end1`` of reference ``acc`` (the alignment window's current view) on its row.
        Remembered and re-applied after a redraw; returns False when that reference has no row here (yet)."""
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
        x = _MID_PAD + a * ref_w
        w = max(2.0, (b - a) * ref_w)
        hl = QGraphicsRectItem(x, y, w, self._row_h)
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

    # ---- export --------------------------------------------------------------------------------------------------
    def build_export_scene(self):
        """ONE scene with all three columns side by side (left details | tracks | depth charts), the legend of every
        drawn element under them, and the summary lines of the panel (``set_export_notes``).  Falls back to the middle
        scene when nothing is loaded."""
        if not self._has_data():
            return self._scene
        saved = (self._sl, self._sm, self._sr, self._xl, self._xm, self._xr, self._lw, self._tw, self._rw,
                 self._row_geom, self._row_ys, self._hl_item, self._laid_sig, self._row_h)
        sc = QGraphicsScene()
        sc.setItemIndexMethod(QGraphicsScene.NoIndex)
        # The draw below pumps the event loop; any _render() arriving meanwhile (a node load finishing, a relayout timer)
        # would repoint the draw targets at the on-screen scenes mid-export.  Hold the re-entrancy flag so such a request
        # is only remembered, and replay it after the export has restored the live geometry.
        was_rendering = self._rendering
        self._rendering = True
        try:
            lw, tw, rw = self._col_widths()
            self._sl = self._sm = self._sr = sc
            self._xl, self._xm, self._xr = 0.0, float(lw + _MID_PAD), float(lw + _MID_PAD + tw + _MID_RIGHT)
            self._lw, self._tw, self._rw = lw, tw, rw
            self._row_geom, self._row_ys, self._hl_item = {}, [], None
            total_h = self._draw_all()
            total_w = lw + _MID_PAD + tw + _MID_RIGHT + rw
            y = total_h + 4
            fm = QFontMetrics(self._legend_font())
            fmh = QFontMetrics(self._legend_font(bold=True))
            items, h = _legend_layout(legend_entries(), total_w, fm, fmh)
            li = _LegendItem(items, total_w, h, self._legend_font(), self._legend_font(bold=True))
            li.setPos(0, y)
            sc.addItem(li)
            y += h + 2
            for line in self._export_notes:
                t = QGraphicsTextItem(line)
                t.setFont(self._dim_font)
                t.setDefaultTextColor(C_DIM)
                t.document().setDocumentMargin(0)
                t.setTextWidth(total_w - 8)
                t.setPos(4, y)
                sc.addItem(t)
                y += t.boundingRect().height() + 2
            sc.setSceneRect(QRectF(0, 0, total_w, y + 4))
        finally:
            (self._sl, self._sm, self._sr, self._xl, self._xm, self._xr, self._lw, self._tw, self._rw,
             self._row_geom, self._row_ys, self._hl_item, self._laid_sig, self._row_h) = saved
            sc.setItemIndexMethod(QGraphicsScene.BspTreeIndex)
            self._rendering = was_rendering
        if not was_rendering:
            self._restart_if_requested()
        self._export_scene = sc
        return sc

    def _legend_font(self, bold: bool = False) -> QFont:
        f = QFont("Segoe UI", max(6, int(8 * self._font_scale)))
        f.setBold(bold)
        return f


def _posterior_word(post: float) -> str:
    from ..posterior_zones import READ_HIGH_MIN, READ_MODERATE_MIN, READ_LOW_MIN
    if post >= READ_HIGH_MIN:
        return "high"
    if post >= READ_MODERATE_MIN:
        return "moderate"
    if post >= READ_LOW_MIN:
        return "low"
    return "very low"


# ─── Main panel widget ─────────────────────────────────────────────────────────

class _ElidedLabel(QLabel):
    """A one-line label that shows '...' where its text does not fit (instead of cutting a word in half under the
    neighbouring button); text() still returns the FULL text and the tooltip over an elided label shows it."""

    def __init__(self, text: str = "", parent=None) -> None:
        super().__init__(parent)
        self._full = ""
        self.setText(text)

    def text(self) -> str:
        return self._full

    def setText(self, text: str) -> None:
        self._full = str(text)
        self._apply()

    def _apply(self) -> None:
        w = max(10, self.width() - 6)
        shown = self.fontMetrics().elidedText(self._full, Qt.ElideRight, w) if self.width() > 20 else self._full
        super().setText(shown)

    def is_elided(self) -> bool:
        return QLabel.text(self) != self._full

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._apply()

    def fillet_tooltip_text(self) -> str:
        """Text for the application-wide tooltip popup (gui/tooltip_manager.py, which intercepts hover before
        event()): the full title when elided, followed by the panel help tip."""
        extra = self.toolTip()
        if not self.is_elided():
            return extra
        if not extra:
            return self._full
        if Qt.mightBeRichText(extra):
            import html
            return f"<div style='white-space:normal;'>{html.escape(self._full)}</div><br>{extra}"
        return f"{self._full}\n\n{extra}"

    def event(self, event) -> bool:
        from qtpy.QtCore import QEvent
        if event.type() == QEvent.ToolTip and self.is_elided():
            from qtpy.QtWidgets import QToolTip
            QToolTip.showText(event.globalPos(), self._full, self)
            return True
        return super().event(event)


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
        self._title_label = _ElidedLabel("Coverage tracks")
        # W57: the long title must not push the cap bar / buttons off a narrow dock: it clips instead
        from qtpy.QtWidgets import QSizePolicy as _QSP
        self._title_label.setSizePolicy(_QSP.Ignored, _QSP.Preferred)
        self._title_label.setMinimumWidth(140)
        self._title_label.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic;")
        from .explainer_widgets import set_short_tip
        set_short_tip(self._title_label, "cov_panel")
        self.setProperty("manual_target", "ctl-cov_panel")
        hdr.addWidget(self._title_label, 1)
        hdr.addWidget(ExplainerButton("coverage.plot"))      # W41a

        # W57: read cap (2,000 default, 20,000, 50,000) or the entire node, same control as the Alignment tab.
        self._limit_bar = LoadLimitBar(_COV_CAPS, default=_COV_READ_LIMIT, parent=self, noun="reads")
        self._limit_bar.count_provider = self._count_node_reads
        self._limit_bar.limitRequested.connect(self._reload_with_limit)
        self._limit_bar.cancelRequested.connect(self.cancel_load)
        hdr.addWidget(self._limit_bar)

        # one compact line (elided with '...' when the column is narrow; the full text is the tooltip's first line)
        self._score_badge = _ElidedLabel("")
        self._score_badge.setSizePolicy(_QSP.Ignored, _QSP.Preferred)
        self._score_badge.setStyleSheet("font-weight: bold; font-size: 8pt; padding: 0px 4px;")
        self._score_badge.setToolTip(_score_tooltip(0.0, 0.0, 0.0))
        self._score_badge.hide()      # lives in the left column's summary box (below), not in this header any more
        hdr.addStretch()

        # Row-size control: how tall each reference row is (Auto = fit the dock; more rows than fit scroll).
        from qtpy.QtWidgets import QPushButton as QPushButton_
        self._btn_top = QPushButton_("Summary")
        self._btn_top.setCheckable(True)
        self._btn_top.setChecked(True)
        self._btn_top.setFixedHeight(22)
        self._btn_top.setToolTip("Show or hide the summary box (score, spoke, stacking metrics) and the legend above the "
                                 "columns, to give the plots more height.")
        self._btn_top.toggled.connect(self._toggle_top)
        hdr.addWidget(self._btn_top)
        self._row_combo = QComboBox()
        for _lab, _val in (("Rows: auto", None), ("Rows: compact", 100), ("Rows: medium", 140), ("Rows: tall", 190),
                           ("Rows: extra tall", 250)):
            self._row_combo.addItem(_lab, _val)
        self._row_combo.setToolTip(
            "Height of each reference row. Auto fits the rows to the dock (a node with many references then scrolls); "
            "Compact / Medium / Tall / Extra tall fix the row height (a row never gets smaller than its text needs). "
            "The choice is remembered.")
        self._row_combo.activated.connect(self._row_combo_activated)
        hdr.addWidget(self._row_combo)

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

        # ── Three columns (draggable splitter handles; each column scrolls) ────────────────────────────────────────
        #   LEFT   summary box (score / spoke / stacking metrics + plain-language help), then the per-reference details
        #   MIDDLE legend of every drawn element (always visible), then the axis, summary track and read tracks
        #   RIGHT  caption, then the per-reference depth charts (fixed readable width by default)
        # The three 'top' widgets share one height so the rows below line up across the columns.
        self._view = CoverageGraphicsView()
        self._left_view = CoverageSideView(self._view._left_scene, owner=self._view)
        self._right_view = CoverageSideView(self._view._right_scene, owner=self._view, show_vbar=True)
        self._view.attach_side_views(self._left_view, self._right_view)

        # left top: summary box
        self._stats_widget = QWidget()
        sl = QVBoxLayout(self._stats_widget)
        sl.setContentsMargins(4, 1, 4, 1)
        sl.setSpacing(1)
        _r1 = QHBoxLayout()
        _r1.setSpacing(4)
        _r1.addWidget(self._score_badge, 1)
        self._score_help = _HelpDot(_score_tooltip(0.0, 0.0, 0.0) + "\n\n" + _SCORE_VS_SPOKE)
        _r1.addWidget(self._score_help, 0, Qt.AlignTop)
        self._score_row_widgets = (self._score_help,)
        self._score_help.hide()
        sl.addLayout(_r1)
        _r2 = QHBoxLayout()
        _r2.setSpacing(4)
        _r2.addWidget(self._canon_metrics_label, 1)
        self._stack_help = _HelpDot(_STACK_HELP)
        self._stack_help.hide()
        _r2.addWidget(self._stack_help, 0, Qt.AlignTop)
        sl.addLayout(_r2)
        self._interp_label = QLabel("")
        self._interp_label.setWordWrap(True)
        self._interp_label.setStyleSheet(f"color: {C_TEXT.name()}; font-size: 8pt; font-style: italic;")
        self._interp_label.setToolTip("Plain-language reading of the numbers above; hover the ? marks for what each one means.")
        self._interp_label.hide()
        # the plain-language line is NOT shown in the band (it made the band taller than the legend): its text is kept
        # on this hidden label, shown in the tooltips of the metrics line and the ? dots, and added to exports
        sl.addWidget(self._interp_label)
        sl.addStretch(1)
        self._stats_scroll = QScrollArea()
        self._stats_scroll.setWidget(self._stats_widget)
        self._stats_scroll.setWidgetResizable(True)
        self._stats_scroll.setFrameShape(QFrame.NoFrame)
        self._stats_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)

        # middle top: legend
        self._legend = CoverageLegend()
        self._legend_scroll = QScrollArea()
        self._legend_scroll.setWidget(self._legend)
        self._legend_scroll.setWidgetResizable(True)
        self._legend_scroll.setFrameShape(QFrame.NoFrame)
        self._legend_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)

        # right top: caption
        self._right_top = QLabel("Depth charts: share of each reference covered at ≥1×, ≥3× and ≥10× "
                                 "(hover a bar). Drag the handles to resize.")
        self._right_top.setWordWrap(True)
        self._right_top.setAlignment(Qt.AlignLeft | Qt.AlignTop)
        self._right_top.setContentsMargins(6, 2, 4, 2)
        self._right_top.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
        self._right_top.setToolTip(
            "Right column: per reference, the share covered at depth >= 1x, >= 3x and >= 10x (full bar = 100%). "
            "Drag the splitter handle to resize the column.")

        def _pane(top, view):
            w = QWidget()
            v = QVBoxLayout(w)
            v.setContentsMargins(0, 0, 0, 0)
            v.setSpacing(0)
            v.addWidget(top)
            v.addWidget(view, 1)
            return w

        self._splitter = QSplitter(Qt.Horizontal)
        self._splitter.setChildrenCollapsible(False)
        self._splitter.setHandleWidth(6)
        self._splitter.addWidget(_pane(self._stats_scroll, self._left_view))
        self._splitter.addWidget(_pane(self._legend_scroll, self._view))
        self._splitter.addWidget(_pane(self._right_top, self._right_view))
        self._splitter.setStretchFactor(0, 0)
        self._splitter.setStretchFactor(1, 1)
        self._splitter.setStretchFactor(2, 0)
        self._splitter.widget(0).setMinimumWidth(_MIN_LEFT_W)
        self._splitter.widget(2).setMinimumWidth(_MIN_RIGHT_W)
        self._splitter.widget(1).setMinimumWidth(_MIN_TRACK_W // 2)
        self._splitter.splitterMoved.connect(self._on_splitter_moved)
        layout.addWidget(self._splitter, stretch=1)
        self._saved_cols = self._load_cols()
        self._cols_applied = False
        self._top_syncing = False
        try:
            self._restore_row_choice()
            if str(self._qs().value("coverage/show_top", "1")) == "0":
                self._btn_top.setChecked(False)
        except Exception:
            pass
        for _w in (self._stats_scroll, self._legend_scroll, self._right_top):
            _w.setFixedHeight(48)
        self._left_view.resized.connect(self._sync_top_heights)
        self._legend_scroll.viewport().installEventFilter(self)

    # ── column sizes / row choice (remembered in QSettings) ───────────────────────────────────────────────────────
    @staticmethod
    def _qs():
        from qtpy.QtCore import QSettings
        return QSettings("TackleBox", "Fillet")

    def _load_cols(self) -> Optional[Tuple[int, int]]:
        try:
            v = self._qs().value("coverage/col_widths", "")
            a, b = [int(float(x)) for x in str(v).split(",")]
            return (max(_MIN_LEFT_W, a), max(_MIN_RIGHT_W, b))
        except Exception:
            return None

    def _on_splitter_moved(self, _pos: int = 0, _idx: int = 0) -> None:
        sizes = self._splitter.sizes()
        if len(sizes) == 3 and self._cols_applied:
            self._saved_cols = (int(sizes[0]), int(sizes[2]))
            try:
                self._qs().setValue("coverage/col_widths", f"{sizes[0]},{sizes[2]}")
            except Exception:
                pass
        self._sync_top_heights()

    def apply_default_columns(self) -> None:
        """Set the column widths: the saved ones, else the defaults (left 390, right 236 px, the middle takes the rest)."""
        total = max(self._splitter.width(), 600)
        lw, rw = self._saved_cols if self._saved_cols else (_LABEL_W, _RIGHT_COL_W)
        lw = max(_MIN_LEFT_W, min(lw, total - rw - _MIN_TRACK_W))
        rw = max(_MIN_RIGHT_W, rw)
        self._splitter.setSizes([int(lw), int(max(_MIN_TRACK_W // 2, total - lw - rw - 12)), int(rw)])
        self._cols_applied = True

    def _toggle_top(self, on: bool) -> None:
        """Show / hide the summary box + legend + right caption band (remembered)."""
        for w in (self._stats_scroll, self._legend_scroll, self._right_top):
            w.setVisible(bool(on))
        try:
            self._qs().setValue("coverage/show_top", "1" if on else "0")
        except Exception:
            pass
        self._sync_top_heights()

    def _row_combo_activated(self, _i: int = 0) -> None:
        val = self._row_combo.currentData()
        self._view.set_row_height(val)
        try:
            self._qs().setValue("coverage/row_height", "auto" if val is None else str(int(val)))
        except Exception:
            pass

    def _restore_row_choice(self) -> None:
        v = str(self._qs().value("coverage/row_height", "auto") or "auto")
        for i in range(self._row_combo.count()):
            d = self._row_combo.itemData(i)
            if (v == "auto" and d is None) or (v != "auto" and d is not None and str(d) == v):
                self._row_combo.setCurrentIndex(i)
                self._view._row_h_px = d
                return

    def showEvent(self, ev) -> None:
        super().showEvent(ev)
        if not self._cols_applied:
            self.apply_default_columns()
        self._sync_top_heights()

    def resizeEvent(self, ev) -> None:
        super().resizeEvent(ev)
        self._sync_top_heights()

    def eventFilter(self, obj, ev) -> bool:      # noqa: N802
        if ev.type() == QEvent.Resize:
            self._sync_top_heights()
        return False

    def _sync_top_heights(self) -> None:
        """The three 'top' widgets (summary box, legend, right caption) share one height so the reference rows below
        line up across the columns; the height follows the summary box / legend content, capped to ~38% of the panel."""
        if getattr(self, "_top_syncing", True):
            return
        self._top_syncing = True
        try:
            hi = max(64, int(self.height() * 0.30))
            w_l = max(100, self._stats_scroll.viewport().width() - 4)
            lay = self._stats_widget.layout()
            nat_stats = lay.heightForWidth(w_l) if lay is not None and lay.hasHeightForWidth() else lay.sizeHint().height()
            nat_stats += 4
            nat_leg = self._legend.needed_height(max(100, self._legend_scroll.viewport().width() - 2)) + 4
            m = self._right_top.contentsMargins()
            rt_w = max(100, self._right_top.width() - m.left() - m.right())
            nat_right = self._right_top.fontMetrics().boundingRect(
                0, 0, rt_w, 10000, int(Qt.TextWordWrap), self._right_top.text()).height() + m.top() + m.bottom() + 2
            h = int(max(40, min(hi, max(nat_stats, nat_leg, nat_right))))
            for w in (self._stats_scroll, self._legend_scroll, self._right_top):
                if w.height() != h:
                    w.setFixedHeight(h)
        except Exception:
            pass
        finally:
            self._top_syncing = False

    def highlight_window(self, acc: str, start1: int, end1: int) -> bool:
        """W41a: show the large alignment window's current view on this panel's track for ``acc``."""
        return self._view.highlight_window(acc, start1, end1)

    def _font_bigger(self) -> None:
        self._font_scale = min(2.0, self._font_scale * 1.2)
        self._legend.set_font_scale(self._font_scale)
        self._view.set_font_scale(self._font_scale)
        self._sync_top_heights()

    def _font_smaller(self) -> None:
        self._font_scale = max(0.5, self._font_scale / 1.2)
        self._legend.set_font_scale(self._font_scale)
        self._view.set_font_scale(self._font_scale)
        self._sync_top_heights()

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
        self._refresh_stats_box()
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
        self._view.set_export_notes([])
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
        self._refresh_stats_box()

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
        self._view.clear_all()
        self._title_label.setText("Coverage tracks")
        self._title_label.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic;")
        self._score_badge.hide()
        self._node_metrics = {}
        self._canon_metrics_label.hide()
        self._refresh_stats_box()
        self._view.set_export_notes([])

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
            meaningful = _score_is_meaningful(all_subjects)
            color = _score_badge_style(score) if meaningful else C_DIM.name()
            spoke = _spoke_coverage_value(self._node_metrics, self._spoke_ctx)
            self._score_badge.setText(f"Cov. score {score:.2f} (loaded reads)" if meaningful
                                      else "Cov. score n/a (loaded reads)")
            self._score_badge.setStyleSheet(
                f"font-weight: bold; font-size: 8pt; padding: 0px 4px; color: {color};"
            )
            self._score_badge.setToolTip(_score_tooltip(
                score, breadth, evenness, n_reads=int(n_reads or 0), spoke=spoke,
                all_reads=bool(cov.get("from_cache"))))
            self._score_help.setToolTip(self._score_badge.toolTip() + "\n\n" + _SCORE_VS_SPOKE)
            if spoke is not None:
                self._score_badge.setText(
                    (f"Cov. score {score:.2f} (loaded reads)" if meaningful else "Cov. score n/a (loaded reads)")
                    + f" · RELIC Coverage spoke {spoke:.2f}")
            self._score_badge.show()
        self._title_label.setStyleSheet(f"color: {C_TEXT.name()};")
        self._render_canon_metrics()
        self._refresh_stats_box()
        self._attach_gene_summaries(subjects)
        try:
            self._view.set_export_notes(self._export_note_lines())
            self._view.load_coverage(subjects, name)
        except Exception as exc:
            self._title_label.setText(f"Render error: {exc}")
            self._title_label.setStyleSheet(f"color: {C_RED.name()};")
        finally:
            self.load_finished.emit()

    def _refresh_stats_box(self) -> None:
        """Keep the left column's summary box consistent: the '?' help dots and the one-line interpretation follow the
        score badge / project-metrics label (which tests and callers show / hide), then re-sync the top heights."""
        badge_on = not self._score_badge.isHidden()
        canon_on = not self._canon_metrics_label.isHidden()
        self._score_help.setVisible(badge_on)
        self._stack_help.setVisible(canon_on)
        parts = []
        if canon_on:
            s = stacking_interpretation(self._node_metrics)
            if s:
                parts.append(s)
        if badge_on:
            parts.append("Score (loaded reads) and spoke (all reads) are different quantities; compare taxa with the spoke.")
        interp = "  ".join(parts)
        self._interp_label.setText(interp)
        self._interp_label.setVisible(False)        # compact band: the text lives in the tooltips (and exports)
        base = getattr(self, "_canon_tip_base", "")
        if canon_on and base:
            self._canon_metrics_label.setToolTip(base + (("\n\nIn plain words: " + interp) if interp else ""))
        self._score_help.setToolTip(self._score_help.toolTip().split("\n\nIn plain words: ")[0]
                                    + (("\n\nIn plain words: " + interp) if interp else ""))
        self._sync_top_heights()

    def _export_note_lines(self) -> List[str]:
        """Summary lines added under the legend of an exported figure (the left-column summary box content)."""
        lines = []
        if not self._score_badge.isHidden() and self._score_badge.text():
            lines.append(self._score_badge.text())
        if not self._canon_metrics_label.isHidden() and self._canon_metrics_label.text():
            lines.append(self._canon_metrics_label.text())
        interp = self._interp_label.text()
        if interp:
            lines.append(interp)
        return lines

    def refresh_theme(self) -> None:
        """Re-apply the active palette to this panel's own widgets and redraw the scenes."""
        for _w in (self._score_help, self._stack_help):
            _w.restyle()
        self._interp_label.setStyleSheet(f"color: {C_TEXT.name()}; font-size: 8pt; font-style: italic;")
        self._right_top.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
        self._legend.update()
        self._view.refresh_theme()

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
            f" · concentration={stack_conc:.2f} · gini={gini:.2f}"
            f" · max depth={max_depth} · top-locus={top_locus:.2f}"
            f" · best breadth={best_breadth * 100:.0f}%"
        )
        self._canon_metrics_label.setText(text)
        self._canon_metrics_label.setStyleSheet(
            f"color: {'#c8a010' if concerning else C_DIM.name()}; font-size: 8pt;"
        )
        from .. import tip_details as _td
        self._canon_tip_base = (
            _td.short("cov_stack_metrics") + f"\nstatus: {stacking or '(not assessed)'}. Press F1 for details.\n\n"
            + _STACK_HELP)
        self._canon_metrics_label.setToolTip(self._canon_tip_base)
        self._canon_metrics_label.setProperty("manual_target", _td.anchor("cov_stack_metrics"))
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
        export_scene_themed(lambda: view.build_export_scene(), path, theme, refresh=view.refresh_theme,
                            rect_fn=lambda sc: sc.itemsBoundingRect().adjusted(-10, -10, 10, 10),
                            title="Fillet coverage tracks")
