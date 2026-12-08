"""Native QPainter canvas for the large per-species alignment window.

Virtual rendering only: nothing per read is a Qt object.  The canvas holds the *loaded window*
(read rows from the sidecar index, packed into lanes) and paints just the visible lanes/columns.

Level of detail (px per bp, see :mod:`fillet.alnview.lod`):

* ``< 0.22``      depth bars only (reads are not queried),
* ``0.22 .. 8``   packed read boxes with mismatch/indel ticks (ticks from 2 px/bp),
* ``>= 8``        letters (matches as dots, mismatches as coloured letters).

Coordinates: view ``lo``/``hi`` are 0-based half-open reference offsets (float); a 1-based position
``p`` occupies ``[p-1, p)``.  ``paint_view`` draws into any ``QPainter`` so the same code drives the
screen, PNG and SVG exports.
"""
from __future__ import annotations

import math
import os
import sqlite3
import time
from bisect import bisect_left, bisect_right
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Tuple

from qtpy.QtCore import QPointF, QRectF, QSize, Qt, QTimer, Signal
from qtpy.QtGui import QColor, QFont, QFontMetricsF, QImage, QPainter, QPen, QPolygonF
from qtpy.QtWidgets import QSizePolicy, QToolTip, QWidget

from ..alnview.alignment import MM_CT, MM_DEL, MM_GA, MM_INS, MM_OTHER
from ..alnview.cache import LRU
from ..alnview.lod import (BLOCKS_BELOW_PX_PER_BP, BLOCK_GAP_PX, LOD_DEPTH, LOD_LETTERS, LOD_READS, MIN_VIEW_BP, clamp_span, lod_info,
                           lod_mode)
from ..alnview.packing import pack_lanes
from ..alnview.provider import AlignmentProvider, ReadRow
from .alignment_options import (COLOR_MODES, CONSENSUS_STYLES, DISPLAY_MODES, MISMATCH_STYLES, ROW_PX,  # noqa: F401
                                ViewOptions)
from .alignment_palette import AlnPalette, base_colours, blend, current_palette, ramp

LEFT = 84
RIGHT = 12
TOP = 6
GAP = 6
H_OVERVIEW = 34
H_COV = 58
H_RULER = 22
H_REF = 20
H_GENE = 24
ROW_READS = 7
ROW_LETTERS = 16
LOAD_CAP = 10000            # W68: reads kept per loaded window; a bigger window is a deterministic 1-in-k sample
READ_LIMIT = LOAD_CAP       # (old name)
MAX_BOXES = 3000            # W68: read boxes drawn in ONE paint (more in view = a sampled subset + an on-canvas note)
MAX_LANES = 400             # packed lanes kept per window (the rest are reported as hidden)
LETTER_DECODE_BUDGET = 80   # payload decodes an EXPLICIT caller (consensus_counts(budget=...)) may do; paints never decode
DECODE_VISIBLE_CAP = 600    # W68: reads decoded (in a worker) for the letter view at one time
DECODE_BATCH = 10         # W68: reads per decode job (the view repaints after each batch)
DEBOUNCE_MS = 80            # W68: zoom/pan settle time before a window load is started
WIN_CACHE = 6               # W68: loaded+packed windows kept (key: reference, window bucket, order, gap)
REF_BLOCK = 2048
REF_RETRY_SECS = 30.0       # after a failed reference-letter fetch, wait this long before asking blastdbcmd again
GENE_CACHE = 6
H_CONS = 22
H_LOGO = 44
STRAND_BATCH = 400          # unresolved visible reads handed to one strand-lookup pass (nearest the view centre first)
STRAND_RETRY_SECS = 30.0    # after a failed lookup, wait this long before asking blastdbcmd again
CONS_MAX_READS = 1500       # reads that feed the consensus / logo row


@dataclass
class Loaded:
    acc: str
    lo: int
    hi: int
    rows: List[ReadRow]
    lanes: List[int]
    n_lanes: int
    hidden: int
    truncated: bool
    lane_starts: List[List[int]] = field(default_factory=list)
    lane_ends: List[List[int]] = field(default_factory=list)
    lane_idx: List[List[int]] = field(default_factory=list)
    mm_counts: Dict[int, List[int]] = field(default_factory=dict)   # pos -> [other, ct, ga, ins, del]
    n_unresolved: int = 0
    group_breaks: List[int] = field(default_factory=list)          # lane indices where a new order group starts
    order: str = "Start"
    aln_index: Dict[int, int] = field(default_factory=dict)        # aln_id -> index into rows
    total: int = 0                                                 # W68: reads overlapping the window before sampling
    stride: int = 1                                                # W68: 1 = every read loaded; k = a 1-in-k sample


def _order_groups(rows: List[ReadRow], order: str) -> List[List[int]]:
    """Row indices split into ordered groups (each packed on its own; groups are stacked top to bottom)."""
    n = len(rows)
    idx = list(range(n))
    if order == "Strand":
        by: Dict[int, List[int]] = {1: [], -1: [], 0: []}
        for i in idx:
            by[rows[i].strand if rows[i].strand in (1, -1) else 0].append(i)
        return [g for g in (by[1], by[-1], by[0]) if g]
    if order in ("Identity", "Posterior", "Damage"):
        def key(r: ReadRow) -> float:
            if order == "Identity":
                return -(r.pident if r.pident is not None else -1.0)
            if order == "Posterior":
                return -(r.posterior if r.posterior is not None else -1.0)
            return -float(sum(1 for _p, c in r.events if c in (MM_CT, MM_GA)))
        ranked = sorted(idx, key=lambda i: (key(rows[i]), i))
        ngroups = 5 if n >= 5 else max(1, n)
        size = -(-n // ngroups)
        return [ranked[k:k + size] for k in range(0, n, size)] if n else []
    return [idx]


def build_loaded(acc: str, lo: int, hi: int, rows: List[ReadRow], *, min_gap: int = 1,
                 max_lanes: int = MAX_LANES, truncated: bool = False, order: str = "Start") -> Loaded:
    starts = [r.sstart - 1 for r in rows]
    ends = [r.send for r in rows]
    groups = _order_groups(rows, order)
    if len(groups) <= 1:
        pk = pack_lanes(starts, ends, min_gap=min_gap, max_lanes=max_lanes)
        lanes, n_lanes, hidden_n, breaks = pk.lanes, pk.n_lanes, len(pk.hidden), []
    else:
        lanes = [-1] * len(rows)
        n_lanes, hidden_n, breaks = 0, 0, []
        for g in groups:
            if n_lanes >= max_lanes:
                hidden_n += len(g)
                continue
            gp = pack_lanes([starts[i] for i in g], [ends[i] for i in g], min_gap=min_gap,
                            max_lanes=max_lanes - n_lanes)
            if n_lanes:
                breaks.append(n_lanes)
            for j, i in enumerate(g):
                lanes[i] = gp.lanes[j] + n_lanes if gp.lanes[j] >= 0 else -1
            n_lanes += gp.n_lanes
            hidden_n += len(gp.hidden)

    ld = Loaded(acc, lo, hi, rows, lanes, n_lanes, hidden_n, truncated)
    ld.group_breaks = breaks
    ld.order = order
    ld.aln_index = {r.aln_id: i for i, r in enumerate(rows)}
    ld.lane_starts = [[] for _ in range(n_lanes)]
    ld.lane_ends = [[] for _ in range(n_lanes)]
    ld.lane_idx = [[] for _ in range(n_lanes)]
    by_start = sorted(range(len(rows)), key=lambda i: (starts[i], ends[i], i))
    for i in by_start:
        ln = lanes[i]
        if ln < 0:
            continue
        ld.lane_starts[ln].append(starts[i])
        ld.lane_ends[ln].append(ends[i])
        ld.lane_idx[ln].append(i)
    col = {MM_OTHER: 0, MM_CT: 1, MM_GA: 2, MM_INS: 3, MM_DEL: 4}
    for r in rows:
        if r.strand == 0:
            ld.n_unresolved += 1
        for pos, code in r.events:
            c = ld.mm_counts.setdefault(pos, [0, 0, 0, 0, 0])
            c[col.get(code, 0)] += 1
    return ld


def sampled_message(n_drawn: int, n_in_view: int, exact: bool = True) -> str:
    """The on-canvas note shown when fewer reads are drawn than are in view (W68)."""
    return (f"showing {n_drawn:,} of {n_in_view:,} reads at this zoom; zoom in" if exact else
            f"showing {n_drawn:,} of about {n_in_view:,} reads at this zoom; zoom in")


def nice_step(span_bp: float, width_px: float, min_px: float = 80.0) -> float:
    """Ruler tick spacing (1/2/5 x 10^k) giving at least *min_px* between labels."""
    if span_bp <= 0 or width_px <= 0:
        return 1.0
    raw = span_bp * min_px / width_px
    k = 10 ** math.floor(math.log10(max(raw, 1e-9)))
    for m in (1, 2, 5, 10):
        if m * k >= raw:
            return float(m * k)
    return float(10 * k)


def ruler_label(pos1: int, step: float, units: str = "bp") -> str:
    """Tick label: '12,345' (bp) or '12.35 kb' (kb; decimals follow the tick spacing)."""
    if units != "kb":
        return f"{pos1:,}"
    dec = 0 if step >= 1000 else (1 if step >= 100 else (2 if step >= 10 else 3))
    return f"{pos1 / 1000.0:,.{dec}f} kb"


class AlignmentCanvas(QWidget):
    viewChanged = Signal(str, int, int)      # accession, 1-based start, 1-based end (closed)
    readClicked = Signal(object)             # ReadRow
    hoverText = Signal(str)
    statusText = Signal(str)
    vscrollChanged = Signal(int, int, int)   # maximum, page step, value
    hscrollChanged = Signal(int, int, int)   # W61: maximum, page step, value (bp), bound to the view range
    strandStateChanged = Signal(str, str)    # W61: state ('ok'|'resolving'|'no_db'|'failed'|'unresolvable'), text
    optionsChanged = Signal()                # W61: a view option changed (the window persists them)
    hoverReadChanged = Signal(object)        # W61: ReadRow under the cursor or None
    dbRequested = Signal()                   # W61: the strand banner was clicked (choose the reference DB)
    busyChanged = Signal(str)                # W68: what the window is working on in the background ('' = idle)

    def __init__(self, parent=None, palette_fn: Callable[[Optional[str]], AlnPalette] = current_palette):
        super().__init__(parent)
        # W68: heavy work (window query + packing, decodes, reference letters, genes, depth) runs in JobWorker threads;
        # FILLET_ALN_SYNC_LOAD=1 runs the same job functions inline (the synchronous test harness of the older tests).
        self.sync_load = os.environ.get("FILLET_ALN_SYNC_LOAD", "") == "1"
        self._ctx_gen = 0                              # bumped by set_context: results of older contexts are dropped
        self._jobs: Dict[str, object] = {}             # kind -> running JobWorker (one in flight per kind)
        self._job_again: set = set()                   # kinds that asked to run again while one was in flight
        self._job_meta: Dict[int, tuple] = {}
        self._started: list = []
        self._next_jid = 0
        self._busy: Dict[str, str] = {}                # kind -> status text while it runs
        self._busy_last = ""
        self._load_token = 0
        self._load_timer = QTimer(self)
        self._load_timer.setSingleShot(True)
        self._load_timer.setInterval(DEBOUNCE_MS)
        self._load_timer.timeout.connect(self._start_load)
        self._win_cache = LRU(WIN_CACHE)
        self.load_error: Optional[str] = None
        self.draw_stats: Dict[str, object] = {"drawn": 0, "visible": 0, "estimated": 0, "sampled": False}
        self._hover_global = None
        self._preview: Optional[dict] = None
        self.ref_error: Optional[str] = None
        self._ref_fail: Dict[tuple, float] = {}
        self._ref_pending: set = set()
        self._gene_entries: list = []
        self._gene_pending = False
        self._dec_pending: set = set()
        self.n_decode_pending = 0
        self.n_letter_skipped = 0                      # reads in view beyond DECODE_VISIBLE_CAP (drawn as plain boxes)
        self.n_loads_started = 0                      # (diagnostics / tests)
        self.n_loads_applied = 0
        self.n_stale_dropped = 0
        self._palette_fn = palette_fn
        self.opts = ViewOptions()
        self.hover_aln_id: Optional[int] = None
        self.hover_row: Optional[ReadRow] = None
        self.hover_pos: Optional[int] = None          # 0-based reference offset under the cursor
        self._readid_cache = LRU(512)
        self.strand_state = "ok"
        self.strand_text = ""
        self._banner_rect = None
        self._strand_fail_t = 0.0
        self._cons_cache: Optional[tuple] = None
        self.setMinimumSize(520, 360)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        self.setFocusPolicy(Qt.StrongFocus)
        self.setMouseTracking(True)
        self.provider: Optional[AlignmentProvider] = None
        self.taxid = None
        self.sample: Optional[str] = None
        self.scope = "assigned"
        self.accession: Optional[str] = None
        self.ref_len: Optional[int] = None
        self.lo = 0.0
        self.hi = 1000.0
        self.vscroll = 0
        self.message: Optional[str] = None
        self.loaded: Optional[Loaded] = None
        self.selected_aln_id: Optional[int] = None
        self._overview: Optional[Tuple[list, list]] = None
        self._cov: Optional[dict] = None
        self._aln_cache = LRU(1500)
        self._ref_cache = LRU(32)
        self._press: Optional[tuple] = None
        self._moved = False
        self._repaint_timer = QTimer(self)
        self._repaint_timer.setSingleShot(True)
        self._repaint_timer.setInterval(30)
        self._repaint_timer.timeout.connect(self.update)
        self._last_status = ""
        self.resolving = False                  # W44: strand resolution (blastdbcmd) in flight in a worker
        self._strand_token = 0
        self._strand_workers: list = []

    # ------------------------------------------------------------ view options (W61)
    @property
    def color_mode(self) -> str:
        return self.opts.color_mode

    @color_mode.setter
    def color_mode(self, v: str) -> None:
        self.opts.color_mode = v

    @property
    def damage_colour(self) -> bool:
        return self.opts.damage_colour

    @damage_colour.setter
    def damage_colour(self, v: bool) -> None:
        self.opts.damage_colour = bool(v)

    @property
    def show_genes(self) -> bool:
        return self.opts.show_genes

    @show_genes.setter
    def show_genes(self, v: bool) -> None:
        self.opts.show_genes = bool(v)

    def set_options(self, opts: ViewOptions) -> None:
        """Replace all view options (re-packs when the read order changed) and repaint."""
        self.opts = opts.sanitise()
        self._cons_cache = None
        self._relayout()

    def set_option(self, name: str, value) -> None:
        """Change one option by name (the window's menus call this) and notify listeners."""
        if not hasattr(self.opts, name):
            raise AttributeError(name)
        if getattr(self.opts, name) == value:
            return
        setattr(self.opts, name, value)
        self.opts.sanitise()
        self._cons_cache = None
        self._relayout()                      # a changed read order is picked up by _ensure_loaded (re-pack, off thread)
        self.optionsChanged.emit()

    def _relayout(self) -> None:
        self.vscroll = max(0, min(self.vscroll, self._vmax()))
        self.vscrollChanged.emit(self._vmax(), int(self._layout(self.width(), self.height())["reads"][3]),
                                 self.vscroll)
        self._ensure_loaded()
        self._request_background()
        self.update()

    # ------------------------------------------------------------ background jobs (W68)
    def _set_busy(self, kind: str, text: Optional[str]) -> None:
        if text:
            self._busy[kind] = text
        else:
            self._busy.pop(kind, None)
        msg = "; ".join(self._busy.values())
        if msg != self._busy_last:
            self._busy_last = msg
            self.busyChanged.emit(msg)

    @property
    def is_busy(self) -> bool:
        return bool(self._busy) or self._load_timer.isActive()

    def _run_job(self, kind: str, fn, on_done, busy_text: Optional[str] = None, is_current=None) -> bool:
        """Start *fn(cancelled)* in a JobWorker unless one of this *kind* is already in flight (then it is run again
        when that one finishes, see ``_job_again``).  ``on_done(result, error_text)`` runs on the GUI thread, and only
        while the canvas context is the one that asked.  With ``sync_load`` the job runs inline."""
        gen = self._ctx_gen

        def current() -> bool:
            return gen == self._ctx_gen and (is_current() if is_current is not None else True)
        if self.sync_load:
            try:
                res, err = fn(lambda: not current()), ""
            except Exception as exc:
                res, err = None, f"{type(exc).__name__}: {exc}"
            if current():
                on_done(res, err)
            return True
        if kind in self._jobs and self._jobs[kind].isRunning():
            self._job_again.add(kind)
            return False
        from .alignment_workers import JobWorker
        self._next_jid += 1
        jid = self._next_jid
        self._job_meta[jid] = (kind, gen, on_done, is_current)
        w = JobWorker(kind, jid, fn, is_current=current, parent=None)
        self._jobs[kind] = w
        self._started = [x for x in self._started if x.isRunning()] + [w]   # (closeEvent waits for these)
        self._job_again.discard(kind)
        self._set_busy(kind, busy_text)
        w.done.connect(self._on_job_done)        # a bound method of this widget: always delivered on the GUI thread
        w.start()
        return True

    def _on_job_done(self, kind: str, jid: int, res, err: str) -> None:
        meta = self._job_meta.pop(jid, None)
        if meta is None:
            return
        _k, gen, on_done, is_current = meta
        cur = self._jobs.get(kind)
        if cur is not None and getattr(cur, "token", None) == jid:
            self._jobs.pop(kind, None)
            self._set_busy(kind, None)
        if gen == self._ctx_gen and (is_current() if is_current is not None else True):
            on_done(res, err)
        else:
            self.n_stale_dropped += 1
        if kind in self._job_again and kind not in self._jobs:
            self._job_again.discard(kind)
            self._rerun(kind)

    def _rerun(self, kind: str) -> None:
        """A job of *kind* finished and another request had arrived meanwhile: look at the current view again."""
        try:
            {"load": self._ensure_loaded, "decode": self._request_decodes, "ref": self._request_ref,
             "genes": self._request_genes, "depth": self.update}.get(kind, self.update)()
        except RuntimeError:
            pass

    def wait_for_jobs(self, msecs: int = 5000) -> None:
        """Cancel and wait for every background job (the window calls this before it closes the provider)."""
        self._ctx_gen += 1
        for w in list(self._started):
            try:
                if w.isRunning():
                    w.cancel()
                    w.wait(msecs)
            except RuntimeError:
                pass

    def cancel_jobs(self) -> None:
        """Supersede everything in flight (a new context, or the window is closing): results are dropped."""
        self._ctx_gen += 1
        self._load_timer.stop()
        for w in list(self._jobs.values()):
            try:
                w.cancel()
            except RuntimeError:
                pass
        self._job_again.clear()
        self._jobs.clear()                       # running workers finish on their own (module graveyard); results dropped
        self._dec_pending.clear()
        self._ref_pending.clear()
        self._gene_pending = False
        for k in list(self._busy):
            self._set_busy(k, None)

    # ------------------------------------------------------------------ context
    def set_context(self, provider: Optional[AlignmentProvider], taxid, sample: Optional[str],
                    accession: Optional[str], scope: str = "assigned") -> None:
        self.cancel_jobs()
        self._win_cache.clear()
        self._gene_entries = []
        self._ref_fail.clear()
        self.load_error = None
        self.provider = provider
        self.taxid = taxid
        self.sample = sample
        self.scope = scope
        self.accession = accession
        self.loaded = None
        self._strand_token += 1
        self.resolving = False
        self.strand_state, self.strand_text = "ok", ""
        self._strand_fail_t = 0.0
        self._cons_cache = None
        self.hover_aln_id, self.hover_row = None, None
        self._cov = None
        self._overview = None
        self._aln_cache.clear()
        self._ref_cache.clear()
        self.selected_aln_id = None
        self.vscroll = 0
        self.ref_len = None
        if provider is not None and accession:
            self.ref_len = provider.ref_length(accession) or self._max_end(accession)
        self.fit()

    def _max_end(self, acc: str) -> Optional[int]:
        try:
            con = self.provider._con()
            aid = self.provider._acc_ids.get(acc)
            r = con.execute("SELECT max(send) FROM aln WHERE acc=?", (aid,)).fetchone()
            return int(r[0]) if r and r[0] else None
        except Exception:
            return None

    def set_overview(self, edges: list, depth: list) -> None:
        self._overview = (edges, depth)
        self.update()

    def set_preview(self, ref: dict) -> None:
        """Show the whole-reference depth of *ref* ({'accession','length','depth','n_reads'}, from the precomputed GUI
        cache) in the overview strip while the real index is still being built."""
        self._preview = ref
        self.update()

    def clear_preview(self) -> None:
        self._preview = None

    def _paint_preview(self, p, lay, pal, plot_w) -> None:
        ref = self._preview
        x, y, ww, hh = lay["overview"]
        depth = list(ref.get("depth") or [])
        p.setPen(QPen(pal.border, 1))
        p.drawRect(QRectF(x, y, ww, hh))
        if depth:
            mx = max(max(depth), 1)
            bw = ww / len(depth)
            col = QColor(pal.depth)
            for k, d in enumerate(depth):
                if d > 0:
                    bh = (hh - 2) * d / mx
                    p.fillRect(QRectF(x + k * bw, y + hh - 1 - bh, max(1.0, bw), bh), col)
        p.setPen(pal.text)
        p.drawText(QRectF(x + 3, y + 1, 360, 12), Qt.AlignLeft | Qt.AlignTop,
                   f"{ref.get('accession')}  {int(ref.get('length') or 0):,} bp  (precomputed depth)")

    def set_message(self, msg: Optional[str]) -> None:
        self.message = msg
        self.update()

    # ---------------------------------------------------------------------- view
    @property
    def plot_w(self) -> float:
        return max(10.0, self.width() - LEFT - RIGHT)

    @property
    def span(self) -> float:
        return self.hi - self.lo

    def px_per_bp(self, width: Optional[float] = None) -> float:
        return (self.plot_w if width is None else width) / max(self.span, 1e-9)

    def mode(self) -> str:
        return lod_mode(self.px_per_bp())

    def fit(self) -> None:
        n = self.ref_len or 1000
        self.set_view(0, n)

    def set_view(self, lo: float, hi: float) -> None:
        span = clamp_span(hi - lo, self.ref_len)
        if self.ref_len:
            lo = max(0.0, min(lo, self.ref_len - span))
        else:
            lo = max(0.0, lo)
        self.lo, self.hi = float(lo), float(lo + span)
        self._view_changed()

    def zoom(self, factor: float, centre: Optional[float] = None) -> None:
        c = (self.lo + self.hi) / 2 if centre is None else centre
        f = (c - self.lo) / max(self.span, 1e-9)
        span = clamp_span(self.span / factor, self.ref_len)
        self.set_view(c - f * span, c - f * span + span)

    def pan_bp(self, dbp: float) -> None:
        self.set_view(self.lo + dbp, self.hi + dbp)

    def goto(self, start1: int, end1: Optional[int] = None) -> None:
        """Show 1-based closed [start1, end1]; a single position centres a 100 bp window on it."""
        if end1 is None or end1 < start1:
            end1 = start1 + 49
            start1 = max(1, start1 - 50)
        self.set_view(start1 - 1, end1)

    def set_vscroll(self, v: int) -> None:
        v = max(0, min(int(v), self._vmax()))
        if v != self.vscroll:
            self.vscroll = v
            self.update()

    def _vmax(self) -> int:
        if self.loaded is None or self.mode() == LOD_DEPTH:
            return 0
        area = self._layout(self.width(), self.height())["reads"][3]
        return max(0, int(self.loaded.n_lanes * self._rowh() - area))

    def _rowh(self, mode: Optional[str] = None) -> int:
        reads_px, letters_px = ROW_PX.get(self.opts.row_height, ROW_PX["Normal"])
        return letters_px if (mode or self.mode()) == LOD_LETTERS else reads_px

    def set_hscroll(self, v: int) -> None:
        """Horizontal scroll bar -> view start (bp), keeping the zoom."""
        span = self.span
        self.set_view(float(v), float(v) + span)

    def _hscroll_state(self) -> Tuple[int, int, int]:
        mx = max(0, int((self.ref_len or 0) - self.span)) if self.ref_len else 0
        return mx, max(1, int(self.span)), int(self.lo)

    def _view_changed(self) -> None:
        self._ensure_loaded()
        self.vscroll = max(0, min(self.vscroll, self._vmax()))
        self.vscrollChanged.emit(self._vmax(), int(self._layout(self.width(), self.height())["reads"][3]),
                                 self.vscroll)
        self.hscrollChanged.emit(*self._hscroll_state())
        if self.accession:
            self.viewChanged.emit(self.accession, int(self.lo) + 1, int(math.ceil(self.hi)))
        self._request_background()
        self._emit_status()
        self.update()

    # ------------------------------------------------------------------- loading
    def _covers(self, ld: Optional[Loaded]) -> bool:
        if not (ld is not None and ld.acc == self.accession and ld.lo <= self.lo and ld.hi >= self.hi
                and ld.order == self.opts.read_order):
            return False
        if ld.stride > 1:                      # a sampled window is replaced by a finer (maybe complete) one once the view
            t_lo, t_hi = self._target_window()  # has become much smaller than it
            if (t_hi - t_lo) * 2 <= (ld.hi - ld.lo):
                return False
        return True

    def _target_window(self) -> Tuple[int, int]:
        """The window to load: the view plus >= 50% margin each side, snapped outward to a power-of-two grid so small
        pans/zooms land in a window that is already loaded (and cached) instead of asking the sidecar again."""
        span = max(self.span, 1.0)
        q = 1 << max(8, int(math.ceil(math.log2(max(span / 2.0, 1.0)))))
        lo = max(0, int(math.floor((self.lo - 0.5 * span) / q)) * q)
        hi = int(math.ceil((self.hi + 0.5 * span) / q)) * q
        if self.ref_len:
            hi = min(hi, self.ref_len)
        return lo, max(hi, lo + 1)

    def _win_key(self, lo: int, hi: int) -> tuple:
        return (self.accession, lo, hi, self.opts.read_order, self.taxid, self.sample, self.scope)

    def _ensure_loaded(self) -> None:
        """Make sure the reads of the view are (being) loaded.  Never blocks: a window that is already cached is used at
        once; otherwise a load is started after the zoom/pan has been quiet for DEBOUNCE_MS, and the previous frame stays
        on screen meanwhile."""
        if self.provider is None or not self.accession or self.mode() == LOD_DEPTH:
            self._load_timer.stop()
            return
        if self._covers(self.loaded):
            return
        lo, hi = self._target_window()
        hit = self._win_cache.get(self._win_key(lo, hi))
        if hit is not None:
            self._adopt(hit)
            return
        if self.sync_load:
            self._start_load()
        else:
            self._load_timer.start()                 # restarts: only the last position of a fast zoom is loaded

    def _adopt(self, ld: Loaded) -> None:
        self.loaded = ld
        self._cons_cache = None
        self._request_background()

    def _compute_window(self, lo: int, hi: int, order: str, letters: bool, cancelled) -> Optional[Loaded]:
        """Worker/inline job: count, (sample,) query and PACK one window.  Runs off the GUI thread."""
        prov = self.provider
        kw = dict(sample=self.sample, scope=self.scope)
        total = prov.count_in_window(self.taxid, self.accession, lo, hi, **kw)
        if cancelled():
            return None
        stride = 1 if total <= LOAD_CAP else int(math.ceil(total / float(LOAD_CAP)))
        rows = prov.reads_in_window(self.taxid, self.accession, lo, hi, limit=LOAD_CAP * 2, resolve_strands=False,
                                    stride=stride, **kw)
        if cancelled():
            return None
        ld = build_loaded(self.accession, lo, hi, rows, min_gap=2 if letters else 1, truncated=stride > 1, order=order)
        ld.total, ld.stride = total, stride
        return ld

    def _start_load(self) -> None:
        if self.provider is None or not self.accession or self.mode() == LOD_DEPTH or self._covers(self.loaded):
            return
        lo, hi = self._target_window()
        key = self._win_key(lo, hi)
        hit = self._win_cache.get(key)
        if hit is not None:
            self._adopt(hit)
            return
        self._load_token += 1
        tok = self._load_token
        order, letters = self.opts.read_order, self.mode() == LOD_LETTERS
        self.n_loads_started += 1

        def job(cancelled):
            return self._compute_window(lo, hi, order, letters, cancelled)

        def done(ld, err):
            if tok != self._load_token and not self.sync_load:
                self.n_stale_dropped += 1                    # a newer load request superseded this one
            elif err:
                self.load_error = err
                self.set_message("Could not load reads: " + err)
            elif ld is not None and ld.acc == self.accession:
                self.load_error = None
                self._win_cache.put(key, ld)
                self.n_loads_applied += 1
                self.loaded = ld
                self._cons_cache = None
                self.vscroll = max(0, min(self.vscroll, self._vmax()))
                self.vscrollChanged.emit(self._vmax(), int(self._layout(self.width(), self.height())["reads"][3]),
                                         self.vscroll)
                self._request_background()
                self._last_status = ""
                self._emit_status()
                self.update()
            if not self.sync_load and not self._covers(self.loaded) and self.mode() != LOD_DEPTH:
                self._ensure_loaded()                        # the view moved on while this window was loading
        self._run_job("load", job, done, busy_text="Loading reads ...", is_current=lambda: tok == self._load_token)

    def _request_background(self) -> None:
        """Everything else the current view needs, each in its own worker (nothing runs on the GUI thread)."""
        self._request_strands()
        self._request_decodes()
        self._request_ref()
        self._request_genes()

    # ------------------------------------------------ lazy strand resolution (W61)
    def visible_unresolved(self) -> list:
        """Rows in the VISIBLE range whose strand is unknown and not yet tried (the only reads a lookup is made for)."""
        ld, prov = self.loaded, self.provider
        if ld is None or prov is None:
            return []
        tried = getattr(prov, "_strand_tried", set())
        lo, hi = self.lo, self.hi
        return [r for r in ld.rows if r.strand == 0 and r.send > lo and r.sstart - 1 < hi
                and r.aln_id not in tried]

    def _set_strand_state(self, state: str, text: str = "") -> None:
        self.resolving = state == "resolving"
        self._set_busy("strand", "Resolving strands ..." if self.resolving else None)
        if (state, text) != (self.strand_state, self.strand_text):
            self.strand_state, self.strand_text = state, text
            self.strandStateChanged.emit(state, text)
            self._emit_status()

    def _db_label(self) -> str:
        db = getattr(getattr(self.provider, "refseq", None), "blast_db", None)
        return str(db) if db else ""

    def _request_strands(self) -> None:
        """Resolve strands for the visible reads only, in a worker (never blocks the GUI; results are cached in the
        sidecar and in the provider, so each read is looked up once)."""
        import time
        prov, ld = self.provider, self.loaded
        if prov is None or ld is None or self.mode() == LOD_DEPTH or not self.accession:
            return
        if any(w.isRunning() for w in self._strand_workers):
            return                                      # the completion handler asks again for what is visible then
        vis = self.visible_unresolved()
        if not vis:
            if self.strand_state in ("resolving", "no_db"):
                self._set_strand_state("ok")
            return
        rs = getattr(prov, "refseq", None)
        if not getattr(rs, "blast_db", None):
            self._set_strand_state("no_db", "No reference DB configured: click to set")
            return
        if self._strand_fail_t and time.time() - self._strand_fail_t < STRAND_RETRY_SECS:
            return
        from .alignment_workers import StrandWorker
        self._strand_token += 1
        tok, gen = self._strand_token, self._ctx_gen
        centre = (self.lo + self.hi) / 2.0
        vis = sorted(vis, key=lambda r: abs((r.sstart + r.send) / 2.0 - centre))[:STRAND_BATCH]   # nearest the centre first
        b_lo, b_hi = min(r.sstart - 1 for r in vis), max(r.send for r in vis)

        def still_wanted() -> bool:
            """The pass stops (keeping what it resolved) once the context changed or the view left its reads."""
            return tok == self._strand_token and gen == self._ctx_gen and b_hi > self.lo and b_lo < self.hi
        w = StrandWorker(prov, vis, self.accession, tok, parent=self, is_current=still_wanted)
        w.resolved.connect(lambda tok, acc, rr, w=w: self._strand_resolved(tok, acc, rr, w))
        self._strand_workers.append(w)
        self._set_strand_state("resolving", f"Resolving strands via {self._db_label()} ...")
        w.start()

    def _strand_resolved(self, token: int, acc: str, rows, worker) -> None:
        if worker in self._strand_workers:
            self._strand_workers.remove(worker)
        if token != self._strand_token or acc != self.accession or self.loaded is None:
            self._request_strands()                             # stale (reference changed): ask for what is visible now
            return
        import time
        upd = {r.aln_id: r.strand for r in rows if r.strand}
        rs = getattr(self.provider, "refseq", None)
        err = getattr(rs, "last_error", None)
        if upd:
            ld = self.loaded
            for aid, st in upd.items():              # strands do not move a read: swap rows in place, no re-pack
                i = ld.aln_index.get(aid)
                if i is not None:
                    ld.rows[i] = ld.rows[i]._replace(strand=st)
                    ld.n_unresolved = max(0, ld.n_unresolved - 1)
            self._win_cache.clear()                  # other cached windows still hold strand-0 copies of these reads
            self._win_cache.put(self._win_key(ld.lo, ld.hi), ld)
            self._strand_fail_t = 0.0
            self._cons_cache = None
            self._request_decodes()                  # newly resolved reads can now be decoded for the letter view
        elif err:
            self._strand_fail_t = time.time()
        if err and not upd:
            self._set_strand_state("failed", f"Strand lookup failed: {err} (click to choose another reference DB)")
        else:
            self._set_strand_state("ok")
            if self.visible_unresolved():
                self._request_strands()
            elif any(r.strand == 0 for r in self.loaded.rows if r.send > self.lo and r.sstart - 1 < self.hi):
                self._set_strand_state("unresolvable",
                                       "some reads match neither orientation of the reference "
                                       "(strand left unknown)")
        self._last_status = ""
        self._emit_status()
        self.update()

    def retry_strands(self) -> None:
        """After the reference DB changed: forget the failure and look the visible reads up again."""
        self._strand_fail_t = 0.0
        self._set_strand_state("ok")
        self._request_strands()
        self._last_status = ""
        self._emit_status()
        self.update()

    def wait_for_workers(self, msecs: int = 5000) -> None:
        for w in list(self._strand_workers):
            if w.isRunning():
                w.wait(msecs)

    def _depth_for_view(self) -> Optional[Tuple[list, list, int]]:
        """(edges, depth, bin_width) covering the view; cached on a snapped, enlarged window."""
        if self.provider is None or not self.accession:
            return None
        ppb = self.px_per_bp()
        nb_target = max(1, int(self.plot_w / 3))
        w = 1 if ppb >= 2.0 else max(1, int(math.ceil(self.span / nb_target)))
        c = self._cov
        if (c is not None and c["acc"] == self.accession and c["w"] == w and c["lo"] <= self.lo
                and c["hi"] >= self.hi and c["scope"] == self.scope):
            return c["edges"], c["depth"], w
        q = w * 64
        lo_c = max(0, (int(self.lo - self.span * 0.5) // q) * q)
        hi_c = lo_c + int(math.ceil((self.span * 2.0 + 1) / q)) * q
        if self.ref_len:
            hi_c = min(hi_c, self.ref_len)
        if hi_c <= lo_c:
            return None
        nb = max(1, int(math.ceil((hi_c - lo_c) / w)))
        acc, taxid, sample, scope = self.accession, self.taxid, self.sample, self.scope

        def job(cancelled):
            if cancelled():
                return None
            edges, depth = self.provider.depth_bins(taxid, acc, lo_c, hi_c, nb, sample=sample, scope=scope)
            return {"acc": acc, "w": w, "lo": lo_c, "hi": hi_c, "edges": edges, "depth": depth, "scope": scope}

        def done(res, err):
            if res is not None and res["acc"] == self.accession:
                self._cov = res
                self.update()
        self._run_job("depth", job, done)       # silent: the previous depth stays drawn until the new one arrives
        # W68: never wait for it inside a paint: draw the previous depth (same reference) until the new one arrives
        c = self._cov
        if c is not None and c["acc"] == self.accession and c["scope"] == self.scope:
            return c["edges"], c["depth"], c["w"]
        return None

    def _emit_status(self) -> None:
        if not self.accession:
            txt = self.message or ""
        else:
            ld = self.loaded
            mode = self.mode()
            parts = [f"{self.accession}  {int(self.lo) + 1:,}-{int(math.ceil(self.hi)):,}  ({int(self.span):,} bp)",
                     f"{self.px_per_bp():.2f} px/bp  [{mode}]"]
            if mode != LOD_DEPTH and ld is not None:
                if ld.stride > 1:
                    parts.append(f"{len(ld.rows):,} of {ld.total:,} reads loaded (1 in {ld.stride}): zoom in for all")
                else:
                    parts.append(f"{len(ld.rows):,} reads loaded")
                if ld.hidden:
                    parts.append(f"{ld.hidden:,} hidden (lane cap {MAX_LANES})")
                if self.strand_text:
                    parts.append(self.strand_text)
            elif mode != LOD_DEPTH and self.is_busy:
                parts.append("loading reads ...")
            elif mode == LOD_DEPTH:
                parts.append("zoom in to 0.22 px/bp to see reads")
            txt = "   |   ".join(parts)
        if txt != self._last_status:
            self._last_status = txt
            self.statusText.emit(txt)

    # -------------------------------------------------------------------- layout
    def _layout(self, w: float, h: float) -> Dict[str, tuple]:
        y = TOP
        out = {}
        o = self.opts
        h_cons = H_LOGO if o.consensus_style == "Sequence logo" else H_CONS
        for key, hh, on in (("overview", H_OVERVIEW, o.show_overview), ("cov", H_COV, o.show_coverage),
                            ("ruler", H_RULER, True), ("ref", H_REF, o.show_reference),
                            ("cons", h_cons, o.show_consensus), ("genes", H_GENE, o.show_genes)):
            if not on:
                out[key] = (LEFT, y, w - LEFT - RIGHT, 0)          # hidden track: zero height, no gap
                continue
            out[key] = (LEFT, y, w - LEFT - RIGHT, hh)
            y += hh + GAP
        out["reads"] = (LEFT, y, w - LEFT - RIGHT, max(30.0, h - y - 4))
        return out

    def xof(self, c: float, w: Optional[float] = None) -> float:
        return LEFT + (c - self.lo) * ((self.plot_w if w is None else w) / max(self.span, 1e-9))

    def pos_at_x(self, x: float) -> float:
        return self.lo + (x - LEFT) / self.px_per_bp()

    # ------------------------------------------------------------------ hit test
    def read_at(self, x: float, y: float) -> Optional[ReadRow]:
        ld = self.loaded
        if ld is None or self.mode() == LOD_DEPTH:
            return None
        rx, ry, rw, rh = self._layout(self.width(), self.height())["reads"]
        if not (ry <= y <= ry + rh) or x < LEFT:
            return None
        lane = int((y - ry + self.vscroll) // self._rowh())
        if lane < 0 or lane >= ld.n_lanes:
            return None
        pos = self.pos_at_x(x)
        ends = ld.lane_ends[lane]
        k = bisect_right(ld.lane_starts[lane], pos) - 1
        if k >= 0 and ends[k] >= pos:
            return ld.rows[ld.lane_idx[lane][k]]
        return None

    # ----------------------------------------------------------------- events
    def wheelEvent(self, e):                                         # noqa: N802
        dy = e.angleDelta().y()
        dx = e.angleDelta().x()
        mods = e.modifiers()
        if mods & Qt.ShiftModifier or abs(dx) > abs(dy):
            d = dx if abs(dx) > abs(dy) else dy
            self.pan_bp(-d / 120.0 * self.span * 0.1)
        elif mods & Qt.ControlModifier:
            self.set_vscroll(self.vscroll - int(dy / 120.0 * self._rowh() * 3))
        elif dy:
            pos = self.pos_at_x(e.position().x() if hasattr(e, "position") else e.x())
            self.zoom(1.25 ** (dy / 120.0), pos)
        e.accept()

    def mousePressEvent(self, e):                                    # noqa: N802
        self.setFocus()
        if e.button() == Qt.LeftButton:
            self._press = (e.pos().x(), e.pos().y(), self.lo, self.vscroll)
            self._moved = False

    def mouseMoveEvent(self, e):                                     # noqa: N802
        if self._press is not None and (e.buttons() & Qt.LeftButton):
            x0, y0, lo0, vs0 = self._press
            dx, dy = e.pos().x() - x0, e.pos().y() - y0
            if abs(dx) > 3 or abs(dy) > 3:
                self._moved = True
            if self._moved:
                ov = self._layout(self.width(), self.height())["overview"]
                if ov[1] <= y0 <= ov[1] + ov[3] and self.ref_len:
                    self._centre_on_overview_x(e.pos().x())
                else:
                    span = self.span
                    self.set_view(lo0 - dx / self.px_per_bp(), lo0 - dx / self.px_per_bp() + span)
                    self.set_vscroll(vs0 - dy)
            return
        self.update_hover(e.pos().x(), e.pos().y(), e.globalPosition().toPoint() if hasattr(e, "globalPosition")
                          else e.globalPos())

    # ------------------------------------------------------------------ hover (W61)
    def hover_tooltip(self, rd: ReadRow) -> str:
        st = {1: "+", -1: "-", 0: "?"}[rd.strand]
        pid = f"{rd.pident:.1f}%" if rd.pident is not None else "-"
        return f"{self.read_id_for(rd)}\nidentity {pid}   strand {st}"

    def update_hover(self, x: float, y: float, global_pos=None) -> None:
        """Mouse-over state: the read under the cursor stays highlighted while the pointer is over it."""
        pos = self.pos_at_x(x)
        rd = self.read_at(x, y) if self.opts.hover_highlight else None
        txt = f"position {int(pos) + 1:,}"
        if rd is not None:
            st = {1: "+", -1: "-", 0: "?"}[rd.strand]
            pid = f"  identity {rd.pident:.1f}%" if rd.pident is not None else ""
            txt += f"  |  read {rd.rid} {st} {rd.sstart:,}-{rd.send:,} mm {rd.n_mismatch} gaps {rd.n_gap}{pid}"
        self.hoverText.emit(txt)
        new_id = rd.aln_id if rd is not None else None
        self._hover_global = global_pos
        changed = (new_id != self.hover_aln_id)
        newpos = int(pos) if (x >= LEFT and self.opts.crosshair) else None
        if changed or newpos != self.hover_pos:
            self.hover_aln_id, self.hover_row, self.hover_pos = new_id, rd, newpos
            if changed:
                self.hoverReadChanged.emit(rd)
            self.update()
        if changed:
            if rd is not None and global_pos is not None:
                QToolTip.showText(global_pos, self.hover_tooltip(rd), self)
            else:
                QToolTip.hideText()

    def leaveEvent(self, e):                                         # noqa: N802
        if self.hover_aln_id is not None or self.hover_pos is not None:
            self.hover_aln_id, self.hover_row, self.hover_pos = None, None, None
            self.hoverReadChanged.emit(None)
            self.update()
        QToolTip.hideText()
        super().leaveEvent(e)

    def mouseReleaseEvent(self, e):                                  # noqa: N802
        if e.button() == Qt.LeftButton and self._press is not None:
            if not self._moved:
                lay = self._layout(self.width(), self.height())
                ov = lay["overview"]
                br = getattr(self, "_banner_rect", None)
                if br is not None and br.contains(float(e.pos().x()), float(e.pos().y())):
                    self.dbRequested.emit()                      # the banner says 'click to set': it is a button
                elif ov[1] <= e.pos().y() <= ov[1] + ov[3] and e.pos().x() >= LEFT and self.ref_len:
                    self._centre_on_overview_x(e.pos().x())
                else:
                    rd = self.read_at(e.pos().x(), e.pos().y())
                    if rd is not None:
                        self.selected_aln_id = rd.aln_id
                        self.update()
                        self.readClicked.emit(rd)
            self._press = None

    def _centre_on_overview_x(self, x: float) -> None:
        if not self.ref_len:
            return
        c = (x - LEFT) / self.plot_w * self.ref_len
        s = self.span
        self.set_view(c - s / 2, c + s / 2)

    def keyPressEvent(self, e):                                      # noqa: N802
        k = e.key()
        if k in (Qt.Key_Plus, Qt.Key_Equal):
            self.zoom(1.5)
        elif k in (Qt.Key_Minus, Qt.Key_Underscore):
            self.zoom(1 / 1.5)
        elif k in (Qt.Key_0, Qt.Key_Home):
            self.fit()
        elif k == Qt.Key_Left:
            self.pan_bp(-self.span * 0.2)
        elif k == Qt.Key_Right:
            self.pan_bp(self.span * 0.2)
        elif k == Qt.Key_Up:
            self.set_vscroll(self.vscroll - self._rowh() * 3)
        elif k == Qt.Key_Down:
            self.set_vscroll(self.vscroll + self._rowh() * 3)
        elif k == Qt.Key_PageUp:
            self.set_vscroll(self.vscroll - int(self._layout(self.width(), self.height())["reads"][3]))
        elif k == Qt.Key_PageDown:
            self.set_vscroll(self.vscroll + int(self._layout(self.width(), self.height())["reads"][3]))
        else:
            super().keyPressEvent(e)

    def resizeEvent(self, e):                                        # noqa: N802
        super().resizeEvent(e)
        if self.provider is not None:
            self._view_changed()

    def showEvent(self, e):                                          # noqa: N802
        super().showEvent(e)
        if self.provider is not None:
            self._request_background()

    def sizeHint(self):                                              # noqa: N802
        return QSize(1100, 720)

    def paintEvent(self, e):                                         # noqa: N802
        p = QPainter(self)
        try:
            self.paint_view(p, self.width(), self.height(), self._palette_fn(None))
        except sqlite3.ProgrammingError:
            # W66: a paint that was already queued when the window closed (its provider connection is closed now).
            # An exception escaping paintEvent aborts the whole process under PyQt, so just skip this paint.
            pass
        finally:
            p.end()

    # ------------------------------------------------------------------- export
    def export(self, path: str, theme: Optional[str] = None, size: Optional[Tuple[int, int]] = None) -> None:
        """PNG or SVG (by extension) of the current view on the export theme (light by default)."""
        from ..export_theme import get_export_theme
        theme = theme or get_export_theme()
        pal = self._palette_fn(theme)
        w, h = size or (max(self.width(), 800), max(self.height(), 500))
        if path.lower().endswith(".svg"):
            from qtpy.QtSvg import QSvgGenerator
            gen = QSvgGenerator()
            gen.setFileName(path)
            gen.setSize(QSize(int(w), int(h)))
            gen.setViewBox(QRectF(0, 0, w, h))
            gen.setTitle(f"Fillet alignment {self.accession}")
            gen.setDescription("Generated by Fillet (vector, live text)")
            p = QPainter(gen)
            try:
                self.paint_view(p, w, h, pal, export=True)
            finally:
                p.end()
        else:
            img = QImage(int(w * 2), int(h * 2), QImage.Format_ARGB32)
            img.fill(pal.bg)
            p = QPainter(img)
            try:
                p.scale(2, 2)
                self.paint_view(p, w, h, pal, export=True)
            finally:
                p.end()
            if not img.save(path):
                raise OSError(f"could not write {path}")

    def render_png(self, path: str, size: Tuple[int, int] = (1200, 760)) -> None:
        """Offscreen render with the live theme (used by tests / screenshots)."""
        w, h = size
        img = QImage(w, h, QImage.Format_ARGB32)
        pal = self._palette_fn(None)
        img.fill(pal.bg)
        p = QPainter(img)
        try:
            self.paint_view(p, w, h, pal)
        finally:
            p.end()
        img.save(path)

    # -------------------------------------------------------------------- paint
    def paint_view(self, p: QPainter, w: float, h: float, pal: AlnPalette, export: bool = False) -> None:
        p.setRenderHint(QPainter.Antialiasing, False)
        p.fillRect(QRectF(0, 0, w, h), pal.bg)
        font = QFont("DejaVu Sans", 8)
        p.setFont(font)
        lay = self._layout(w, h)
        plot_w = max(10.0, w - LEFT - RIGHT)
        if not self.accession or self.provider is None:
            if self._preview is not None and not export:          # W68: depth from the GUI cache while the index builds
                self._paint_preview(p, lay, pal, plot_w)
            p.setPen(pal.dim)
            p.drawText(QRectF(0, 0, w, h), Qt.AlignCenter, self.message or "No alignment loaded")
            return
        ppb = plot_w / max(self.span, 1e-9)
        mode = lod_mode(ppb)
        info = lod_info(ppb)
        o = self.opts
        self._label_tracks(p, lay, pal, mode)
        if o.show_overview:
            self._paint_overview(p, lay["overview"], pal, plot_w)
        depth = self._depth_for_view() if (self.provider and (o.show_coverage or mode == LOD_DEPTH)) else None
        if o.show_coverage:
            self._paint_coverage(p, lay["cov"], pal, plot_w, depth, info.mismatch_ticks)
        self._paint_ruler(p, lay["ruler"], pal, plot_w)
        if mode == LOD_DEPTH:
            if o.show_reference:
                self._paint_reference_bar(p, lay["ref"], pal, plot_w, None)
            if o.show_consensus:
                self._paint_consensus(p, lay["cons"], pal, plot_w, None)
            if o.show_genes:
                self._paint_genes(p, lay["genes"], pal, plot_w)
            self._paint_depth_body(p, lay["reads"], pal, plot_w, depth)
        else:
            if o.show_genes:
                self._paint_genes(p, lay["genes"], pal, plot_w)
            self._paint_reads(p, lay["reads"], pal, plot_w, mode)
            if o.show_reference:
                self._paint_reference_bar(p, lay["ref"], pal, plot_w, mode, export)
            if o.show_consensus:
                self._paint_consensus(p, lay["cons"], pal, plot_w, mode)
            self._paint_banner(p, lay["reads"], pal)
        if not export:
            self._paint_hover(p, lay, pal, plot_w, mode)
            self._paint_updating(p, lay, pal, plot_w, mode)
        if self.message:
            p.setPen(pal.dim)
            p.drawText(QRectF(LEFT, lay["reads"][1], plot_w, lay["reads"][3]), Qt.AlignCenter, self.message)

    def _paint_updating(self, p, lay, pal, plot_w, mode) -> None:
        """W68: the previous frame stays on screen while a window loads; a thin line and a small note say it is updating
        (and, when nothing is loaded yet, a centred 'loading reads ...')."""
        stale = mode != LOD_DEPTH and not self._covers(self.loaded) and self.provider is not None
        if not (stale or self.is_busy):
            return
        x, y, ww, hh = lay["reads"]
        p.save()
        col = QColor(pal.highlight)
        p.fillRect(QRectF(x, y - 2, ww, 2), col)
        f = QFont("DejaVu Sans", 8)
        p.setFont(f)
        txt = "; ".join(self._busy.values()) or "updating ..."
        if mode != LOD_DEPTH and self.loaded is None and not self.message:
            p.setPen(pal.dim)
            p.drawText(QRectF(x, y, ww, hh), Qt.AlignCenter, "loading reads ...")
        p.setPen(pal.dim)
        if self.strand_state in ("ok", ""):             # (the strand banner uses the same corner)
            p.drawText(QRectF(x + 6, y + 2, min(ww - 12, 420), 12), Qt.AlignLeft | Qt.AlignVCenter, txt)
        p.restore()

    def _paint_banner(self, p, rect, pal) -> None:
        """One clear line (instead of a bare 'strand unresolved' in every read) while strands are unknown."""
        if self.strand_state in ("ok", "") or not self.strand_text or self.mode() == LOD_DEPTH:
            self._banner_rect = None
            return
        x, y, ww, hh = rect
        p.save()
        f = QFont("DejaVu Sans", 9)
        f.setBold(True)
        p.setFont(f)
        txt = self.strand_text
        w = min(ww - 12, QFontMetricsF(f).horizontalAdvance(txt) + 18)
        r = QRectF(x + 6, y + 4, w, 22)
        self._banner_rect = r
        bg = QColor(pal.panel)
        bg.setAlpha(235)
        p.fillRect(r, bg)
        p.setPen(QPen(pal.highlight if self.strand_state == "resolving" else pal.ct, 1))
        p.drawRect(r)
        p.setPen(pal.text)
        p.drawText(r.adjusted(8, 0, -4, 0), Qt.AlignLeft | Qt.AlignVCenter, txt)
        p.restore()

    def _paint_hover(self, p, lay, pal, plot_w, mode) -> None:
        """Hovered read: row tint + outline; optional crosshair column.  Never drawn into exports."""
        if self.hover_pos is not None and self.opts.crosshair:
            xa = self.xof(self.hover_pos, plot_w)
            ppb = plot_w / max(self.span, 1e-9)
            col = QColor(pal.highlight)
            col.setAlpha(45)
            top = lay["ruler"][1]
            bot = lay["reads"][1] + lay["reads"][3]
            p.fillRect(QRectF(xa, top, max(1.0, ppb), bot - top), col)
            p.setPen(QPen(pal.highlight, 1))
            p.drawLine(QPointF(xa, top), QPointF(xa, bot))
        ld = self.loaded
        if (self.hover_aln_id is None or ld is None or mode == LOD_DEPTH or not self.opts.hover_highlight):
            return
        i = ld.aln_index.get(self.hover_aln_id, -1)
        if i < 0:
            return
        rd = ld.rows[i]
        lane = ld.lanes[i]
        if lane < 0:
            return
        x, y, ww, hh = lay["reads"]
        rowh = self._rowh(mode)
        yy = y + lane * rowh - self.vscroll
        if yy + rowh < y or yy > y + hh:
            return
        p.save()
        p.setClipRect(QRectF(x, y, ww, hh))
        tint = QColor(pal.highlight)
        tint.setAlpha(38)
        p.fillRect(QRectF(x, yy, ww, rowh), tint)
        xa, xb = self.xof(rd.sstart - 1, plot_w), self.xof(rd.send, plot_w)
        p.setPen(QPen(pal.highlight, 2))
        p.setBrush(Qt.NoBrush)
        p.drawRect(QRectF(xa, yy, max(2.0, xb - xa), rowh))
        p.restore()

    def _label_tracks(self, p, lay, pal, mode) -> None:
        p.setPen(pal.dim)
        names = {"overview": "Overview", "cov": "Coverage", "ruler": "Position" if self.opts.ruler_units == "bp"
                 else "Position (kb)", "ref": "Reference", "cons": "Consensus", "genes": "Genes", "reads": "Reads"}
        for k, (x, y, ww, hh) in lay.items():
            if hh <= 0:
                continue
            r = QRectF(2, y, LEFT - 8, hh if k != "reads" else 16)
            p.drawText(r, Qt.AlignRight | Qt.AlignVCenter, names[k])
        # track frames
        p.setPen(QPen(pal.border, 1))
        for k in ("overview", "cov", "genes"):
            x, y, ww, hh = lay[k]
            if hh > 0:
                p.drawRect(QRectF(x, y, ww, hh))

    # overview ------------------------------------------------------------------
    def _paint_overview(self, p, rect, pal, plot_w) -> None:
        x, y, ww, hh = rect
        if self._overview is None or not self.ref_len:
            p.setPen(pal.dim)
            p.drawText(QRectF(x, y, ww, hh), Qt.AlignCenter, "computing whole-reference depth..."
                       if self.ref_len else "reference length unknown")
            return
        edges, depth = self._overview
        mx = max(depth) if depth else 1
        mx = max(mx, 1)
        col = QColor(pal.depth)
        for k, d in enumerate(depth):
            if d <= 0:
                continue
            xa = x + edges[k] / self.ref_len * ww
            xb = x + edges[k + 1] / self.ref_len * ww
            bh = (hh - 2) * d / mx
            p.fillRect(QRectF(xa, y + hh - 1 - bh, max(1.0, xb - xa), bh), col)
        xa = x + self.lo / self.ref_len * ww
        xb = x + min(self.hi, self.ref_len) / self.ref_len * ww
        hl = QColor(pal.highlight)
        hl.setAlpha(70)
        p.fillRect(QRectF(xa, y, max(2.0, xb - xa), hh), hl)
        p.setPen(QPen(pal.highlight, 1))
        p.drawRect(QRectF(xa, y, max(2.0, xb - xa), hh))
        p.setPen(pal.dim)
        p.drawText(QRectF(x + 3, y + 1, 220, 12), Qt.AlignLeft | Qt.AlignTop,
                   f"{self.ref_len:,} bp   max {mx:,}")

    # coverage ------------------------------------------------------------------
    def _paint_coverage(self, p, rect, pal, plot_w, depth, mm_ticks) -> None:
        x, y, ww, hh = rect
        if depth is None:
            return
        edges, dep, bw = depth
        p.save()
        p.setClipRect(QRectF(x, y, ww, hh))
        vis = [(k, d) for k, d in enumerate(dep) if edges[k + 1] > self.lo and edges[k] < self.hi]
        mx = max([d for _k, d in vis] or [1])
        mx = max(mx, 1)
        ld = self.loaded if (mm_ticks and self.loaded is not None) else None
        base = QColor(pal.depth)
        for k, d in vis:
            if d <= 0:
                continue
            xa, xb = self.xof(edges[k], plot_w), self.xof(edges[k + 1], plot_w)
            bh = (hh - 4) * d / mx
            r = QRectF(xa, y + hh - 1 - bh, max(1.0, xb - xa), bh)
            p.fillRect(r, base)
            if ld is not None and bw == 1:
                c = ld.mm_counts.get(int(edges[k]) + 1)
                if c:
                    other, ct, ga = c[0], c[1], c[2]
                    yy = r.bottom()
                    for cnt, colr in ((other, pal.mismatch), (ct if self.damage_colour else 0, pal.ct),
                                      (ga if self.damage_colour else 0, pal.ga),
                                      (0 if self.damage_colour else ct + ga, pal.mismatch)):
                        if cnt:
                            seg = r.height() * min(1.0, cnt / d)
                            p.fillRect(QRectF(r.x(), yy - seg, r.width(), seg), colr)
                            yy -= seg
        p.restore()
        p.setPen(pal.dim)
        p.drawText(QRectF(x + 3, y + 1, 160, 12), Qt.AlignLeft | Qt.AlignTop, f"max {mx:,}")

    # ruler -----------------------------------------------------------------------
    def _paint_ruler(self, p, rect, pal, plot_w) -> None:
        x, y, ww, hh = rect
        step = nice_step(self.span, plot_w)
        p.setPen(QPen(pal.dim, 1))
        p.drawLine(QPointF(x, y + hh - 1), QPointF(x + ww, y + hh - 1))
        first = math.floor(self.lo / step) * step
        c = first
        while c <= self.hi + step:
            xx = self.xof(c, plot_w)
            if x - 1 <= xx <= x + ww + 1:
                p.drawLine(QPointF(xx, y + hh - 6), QPointF(xx, y + hh - 1))
                if xx - 30 >= x and xx + 30 <= x + ww + RIGHT:
                    p.setPen(pal.text)
                    p.drawText(QRectF(xx - 45, y, 90, hh - 7), Qt.AlignHCenter | Qt.AlignVCenter,
                               ruler_label(int(c) + 1, step, self.opts.ruler_units))
                    p.setPen(QPen(pal.dim, 1))
            c += step

    # genes -----------------------------------------------------------------------
    def _gene_entry(self) -> Optional[dict]:
        """The cached annotation entry covering the view (None until the worker delivered it)."""
        lo, hi = int(self.lo), int(math.ceil(self.hi))
        for e in self._gene_entries:
            if e["acc"] == self.accession and e["lo"] <= lo and e["hi"] >= hi:
                return e
        return None

    def clear_gene_cache(self) -> None:
        """Forget cached annotations (the window calls this after a GenBank record was downloaded)."""
        self._gene_entries = []
        self._request_genes()
        self.update()

    def _request_genes(self) -> None:
        prov = self.provider
        if prov is None or not self.accession or not self.opts.show_genes or self._gene_entry() is not None:
            return
        span = max(self.span, 1.0)
        q = 1 << max(10, int(math.ceil(math.log2(span))))
        lo = max(0, int(math.floor((self.lo - 0.5 * span) / q)) * q)
        hi = int(math.ceil((self.hi + 0.5 * span) / q)) * q
        if self.ref_len:
            hi = min(hi, self.ref_len)
        acc = self.accession

        def job(cancelled):
            has = True
            is_cached = getattr(prov.annotations, "is_cached", None)
            if is_cached is not None:
                has = bool(is_cached(acc))
            feats = prov.features(acc, lo, hi) if has else []
            return {"acc": acc, "lo": lo, "hi": hi, "has": has, "feats": list(feats)}

        def done(res, err):
            if res is None:
                res = {"acc": acc, "lo": lo, "hi": hi, "has": False, "feats": []}
            self._gene_entries = ([res] + [e for e in self._gene_entries if e["acc"] != acc or e["hi"] <= res["lo"]
                                           or e["lo"] >= res["hi"]])[:GENE_CACHE]
            self.update()
        self._run_job("genes", job, done)

    def _paint_genes(self, p, rect, pal, plot_w) -> None:
        x, y, ww, hh = rect
        ent = self._gene_entry()
        p.save()
        p.setClipRect(QRectF(x, y, ww, hh))
        if ent is None and self.show_genes:                 # W68: looked up in a worker (it may touch the NFS file)
            p.setPen(pal.dim)
            p.drawText(QRectF(x + 4, y, ww - 8, hh), Qt.AlignLeft | Qt.AlignVCenter, "loading annotations ...")
            p.restore()
            return
        has = True if ent is None else ent["has"]
        if not has or not self.show_genes:
            p.setPen(pal.dim)
            txt = ("gene track hidden" if has else
                   f"no annotation cached for {self.accession}: use 'Fetch annotations' in the Annotations menu "
                   "(downloads only after you confirm)")
            p.drawText(QRectF(x + 4, y, ww - 8, hh), Qt.AlignLeft | Qt.AlignVCenter, txt)
            p.restore()
            return
        lo1, hi1 = int(self.lo) + 1, int(math.ceil(self.hi))
        feats = [f for f in ent["feats"] if f.end >= lo1 and f.start <= hi1]
        tcol = {"CDS": pal.highlight, "gene": pal.gene, "rRNA": pal.minus, "tRNA": pal.insertion,
                "intergenic": pal.border}
        fm = QFontMetricsF(p.font())
        n_draw = 0
        typed = {(f.start, f.end) for f in feats if f.feature_type not in ("gene", "intergenic")}
        for f in feats[:4000]:
            if f.feature_type == "gene" and (f.start, f.end) in typed:
                continue                               # the CDS/RNA drawn for the same span carries the name
            for a, b in f.pieces():
                xa, xb = self.xof(a - 1, plot_w), self.xof(b, plot_w)
                if xb < x or xa > x + ww:
                    continue
                col = QColor(tcol.get(f.feature_type, pal.gene))
                if f.feature_type == "intergenic":
                    col.setAlpha(60)
                r = QRectF(xa, y + 4, max(1.0, xb - xa), hh - 8)
                p.fillRect(r, col)
                n_draw += 1
                vis = r.intersected(QRectF(x, y, ww, hh))
                if vis.width() > 30 and f.feature_type != "intergenic":
                    p.setPen(pal.bg if f.feature_type != "gene" else pal.text)
                    p.drawText(vis.adjusted(2, 0, -2, 0), Qt.AlignLeft | Qt.AlignVCenter,
                               fm.elidedText(f.gene_name or f.feature_type, Qt.ElideRight, int(vis.width() - 4)))
                if f.strand and r.width() > 6 and f.feature_type != "intergenic":
                    ex = r.right() if f.strand > 0 else r.left()
                    d = 4 if f.strand > 0 else -4
                    tri = QPolygonF([QPointF(ex, y + 2), QPointF(ex + d, y + hh / 2), QPointF(ex, y + hh - 2)])
                    p.setPen(Qt.NoPen)
                    p.setBrush(col)
                    p.drawPolygon(tri)
                    p.setBrush(Qt.NoBrush)
        if n_draw == 0:
            p.setPen(pal.dim)
            p.drawText(QRectF(x + 4, y, ww - 8, hh), Qt.AlignLeft | Qt.AlignVCenter, "no features in view")
        p.restore()

    # reference/consensus ------------------------------------------------------------
    def _ref_block(self, lo: int, hi: int) -> Tuple[int, int]:
        a = (lo // REF_BLOCK) * REF_BLOCK
        b = ((hi + REF_BLOCK - 1) // REF_BLOCK) * REF_BLOCK
        if self.ref_len:
            b = min(b, self.ref_len)          # a block past the reference end would be an invalid blastdbcmd range
        return a, max(b, a + 1)

    def _ref_letters(self, lo: int, hi: int) -> str:
        """Reference letters for the view from memory only (cache of fetched blocks, else the letters pinned by decoded
        reads, '?' elsewhere).  Never runs blastdbcmd: ``_request_ref`` fetches the block in a worker."""
        prov = self.provider
        rs = prov.refseq
        if not rs.blast_db:
            return rs.window(self.accession, lo, hi, allow_fetch=False)
        a, b = self._ref_block(lo, hi)
        seq = self._ref_cache.get((self.accession, a, b))
        if seq is not None:
            return seq[lo - a: hi - a]
        return rs.window(self.accession, lo, hi, allow_fetch=False)

    def _ref_state(self) -> str:
        """'' (fine / not needed), 'fetching' or 'failed' for the reference row note."""
        if self.provider is None or not self.provider.refseq.blast_db or self.mode() != LOD_LETTERS:
            return ""
        a, b = self._ref_block(int(self.lo), int(math.ceil(self.hi)))
        if (self.accession, a, b) in self._ref_cache:
            return ""
        if time.time() - self._ref_fail.get((self.accession, a, b), 0.0) < REF_RETRY_SECS:
            return "failed"
        return "fetching"

    def _request_ref(self) -> None:
        """Fetch the reference block of the view (and its neighbours) with blastdbcmd in a worker.  A failure is
        remembered for REF_RETRY_SECS so a slow/unreachable database is not hit again on every repaint."""
        prov = self.provider
        if (prov is None or not prov.refseq.blast_db or not self.accession or self.mode() != LOD_LETTERS
                or not self.isVisible()):            # nothing is painted on screen, so nothing needs the letters
            return
        a, b = self._ref_block(int(self.lo), int(math.ceil(self.hi)))
        acc = self.accession
        want = [(a, b)]
        for k in (b, a - REF_BLOCK):                  # prefetch the neighbours (after the visible block)
            if 0 <= k < (self.ref_len or 1 << 60):
                want.append(self._ref_block(k, k + 1))
        todo = [(x, y) for x, y in want if (acc, x, y) not in self._ref_cache
                and (acc, x, y) not in self._ref_pending
                and time.time() - self._ref_fail.get((acc, x, y), 0.0) >= REF_RETRY_SECS]
        if not todo:
            return
        x, y = todo[0]
        key = (acc, x, y)
        self._ref_pending.add(key)

        def job(cancelled):
            if cancelled():
                return None
            return prov.refseq.fetch(acc, x, y)

        def done(seq, err):
            self._ref_pending.discard(key)
            if seq:
                self._ref_cache.put(key, seq)
                self._ref_fail.pop(key, None)
            else:
                self._ref_fail[key] = time.time()
                self.ref_error = getattr(prov.refseq, "last_error", None) or err or "no sequence returned"
            self._cons_cache = None
            self.update()
            if seq:
                self._request_ref()                     # next neighbour, if any
        if not self._run_job("ref", job, done, busy_text="Fetching reference letters ..."):
            self._ref_pending.discard(key)

    def _paint_reference_bar(self, p, rect, pal, plot_w, mode, export_mode: bool = False) -> None:
        x, y, ww, hh = rect
        p.save()
        p.setClipRect(QRectF(x, y, ww, hh))
        if mode != LOD_LETTERS:
            bar = QColor(pal.border)
            bar.setAlpha(140)
            p.fillRect(QRectF(x, y + 4, ww, hh - 8), bar)
            p.setPen(pal.dim)
            p.drawText(QRectF(x + 4, y, ww - 8, hh), Qt.AlignLeft | Qt.AlignVCenter,
                       "reference letters appear at 8 px/bp")
            p.restore()
            return
        lo, hi = int(self.lo), int(math.ceil(self.hi))
        seq = self._ref_letters(lo, hi)
        ppb = plot_w / self.span
        f = QFont("DejaVu Sans Mono", 1)
        f.setPixelSize(self._letter_px(ppb, 15, 8))
        f.setBold(True)
        p.setFont(f)
        bc = self._bases(pal)
        for i, ch in enumerate(seq):
            xa = self.xof(lo + i, plot_w)
            p.setPen(bc.get(ch, bc["N"]))
            p.drawText(QRectF(xa, y, ppb, hh), Qt.AlignCenter, ch)
        st = self._ref_state() if not export_mode else ""
        if st:
            p.setFont(QFont("DejaVu Sans", 7))
            p.setPen(pal.dim)
            note = ("fetching reference letters in the background ..." if st == "fetching" else
                    f"reference letters not available ({self.ref_error or 'lookup failed'}); only letters seen in reads")
            p.drawText(QRectF(x + 4, y - 1, ww - 8, 10), Qt.AlignRight | Qt.AlignTop, note)
        p.restore()

    def _bases(self, pal: AlnPalette) -> Dict[str, QColor]:
        return base_colours(self.opts.base_scheme, pal.light, pal.text, pal.dim)

    def _letter_px(self, ppb: float, cap: int, floor: int) -> int:
        """Letter pixel size: automatic (fits the column) or the chosen font size (never wider than the column)."""
        fs = self.opts.font_size
        if fs:
            return int(max(5, min(fs, ppb * 0.95)))
        return int(max(floor, min(ppb * 0.8, cap)))

    # consensus / sequence logo ---------------------------------------------------------
    def consensus_counts(self, lo: int, hi: int, budget: Optional[List[int]] = None):
        """Per-position base counts of the decoded reads overlapping [lo, hi): {pos0: [A, C, G, T, gap, ref_letter]}.

        Uses at most CONS_MAX_READS reads and only reads already decoded (or decoded within *budget*), so the row fills
        in as the view is painted; returns (counts, n_reads_used, n_reads_pending)."""
        ld = self.loaded
        if ld is None:
            return {}, 0, 0
        key = (id(ld), lo, hi, len(self._aln_cache))
        if self._cons_cache is not None and self._cons_cache[0] == key:
            return self._cons_cache[1]
        counts: Dict[int, list] = {}
        used = pending = 0
        budget = budget if budget is not None else [LETTER_DECODE_BUDGET]
        idx = {"A": 0, "C": 1, "G": 2, "T": 3, "-": 4}
        for r in ld.rows:
            if r.send <= lo or r.sstart - 1 >= hi:
                continue
            if r.strand == 0:
                continue
            if used + pending >= CONS_MAX_READS:
                break
            d = self._decode(r, budget)
            if d is False:
                pending += 1
                continue
            if d is None or d[0] is None:
                continue
            ar = d[0]
            used += 1
            pos = ar.start
            for rc, qc in zip(ar.ref, ar.read):
                if rc == "-":
                    continue
                c0 = pos - 1
                pos += 1
                if c0 < lo or c0 >= hi:
                    continue
                cell = counts.get(c0)
                if cell is None:
                    cell = counts[c0] = [0, 0, 0, 0, 0, rc]
                if qc in idx:
                    cell[idx[qc]] += 1
        res = (counts, used, pending)
        if not pending:
            self._cons_cache = (key, res)
        return res

    def _paint_consensus(self, p, rect, pal, plot_w, mode) -> None:
        x, y, ww, hh = rect
        if hh <= 0:
            return
        p.save()
        p.setClipRect(QRectF(x, y, ww, hh))
        if mode != LOD_LETTERS:
            bar = QColor(pal.border)
            bar.setAlpha(110)
            p.fillRect(QRectF(x, y + 4, ww, hh - 8), bar)
            p.setPen(pal.dim)
            p.drawText(QRectF(x + 4, y, ww - 8, hh), Qt.AlignLeft | Qt.AlignVCenter,
                       "consensus appears at 8 px/bp (from the reads decoded in view)")
            p.restore()
            return
        lo, hi = int(self.lo), int(math.ceil(self.hi))
        counts, used, pending = self.consensus_counts(lo, hi, budget=[0])     # cache only: the paint never decodes
        ppb = plot_w / self.span
        bc = self._bases(pal)
        logo = self.opts.consensus_style == "Sequence logo"
        f = QFont("DejaVu Sans Mono", 1)
        f.setPixelSize(self._letter_px(ppb, 14, 8))
        f.setBold(True)
        p.setFont(f)
        fm = QFontMetricsF(f)
        for c0, cell in counts.items():
            n = sum(cell[:4])
            if n <= 0:
                continue
            xa = self.xof(c0, plot_w)
            if logo:
                fr = [(cell[i] / n, "ACGT"[i]) for i in range(4) if cell[i]]
                ent = -sum(q * math.log(q, 2) for q, _ in fr)
                info = max(0.0, 2.0 - ent)                      # bits (small-sample correction ignored)
                ybase = y + hh - 1
                for q, ch in sorted(fr):
                    gh = (hh - 2) * q * info / 2.0
                    if gh < 1.0:
                        continue
                    p.save()
                    p.translate(xa, ybase - gh)
                    p.scale(ppb / max(1.0, fm.horizontalAdvance(ch)), gh / max(1.0, fm.ascent()))
                    p.setPen(bc[ch])
                    p.drawText(QPointF(0, fm.ascent()), ch)
                    p.restore()
                    ybase -= gh
            else:
                k = max(range(4), key=lambda i: cell[i])
                ch, frac = "ACGT"[k], cell[k] / n
                col = QColor(bc[ch])
                col.setAlpha(int(90 + 165 * frac))
                p.setPen(col)
                p.drawText(QRectF(xa, y, ppb, hh), Qt.AlignCenter, ch)
                if ch != cell[5]:
                    p.fillRect(QRectF(xa, y + hh - 3, ppb, 2), pal.ct)     # differs from the reference
        p.setPen(pal.dim)
        p.setFont(QFont("DejaVu Sans", 7))
        p.drawText(QRectF(x + ww - 220, y, 216, 11), Qt.AlignRight | Qt.AlignTop,
                   f"{used:,} reads" + (f" (+{pending:,} decoding)" if pending else ""))
        p.restore()

    # depth-only body -----------------------------------------------------------------
    def _paint_depth_body(self, p, rect, pal, plot_w, depth) -> None:
        x, y, ww, hh = rect
        p.save()
        p.setClipRect(QRectF(x, y, ww, hh))
        if depth is None:
            p.restore()
            return
        edges, dep, _bw = depth
        vis = [(k, d) for k, d in enumerate(dep) if edges[k + 1] > self.lo and edges[k] < self.hi]
        mx = max([d for _k, d in vis] or [1])
        mx = max(mx, 1)
        base = QColor(pal.aligned)
        base.setAlpha(210)
        for k, d in vis:
            if d <= 0:
                continue
            xa, xb = self.xof(edges[k], plot_w), self.xof(edges[k + 1], plot_w)
            bh = (hh - 24) * d / mx
            p.fillRect(QRectF(xa, y + hh - 4 - bh, max(1.0, xb - xa), bh), base)
        p.setPen(QPen(pal.border, 1, Qt.DashLine))
        for frac in (0.5, 1.0):
            yy = y + hh - 4 - (hh - 24) * frac
            p.drawLine(QPointF(x, yy), QPointF(x + ww, yy))
            p.fillRect(QRectF(x + 2, yy - 14, 78, 13), pal.bg)
            p.setPen(pal.dim)
            p.drawText(QRectF(x + 3, yy - 14, 78, 13), Qt.AlignLeft | Qt.AlignVCenter, f"{int(mx * frac):,} reads")
            p.setPen(QPen(pal.border, 1, Qt.DashLine))
        p.setPen(pal.dim)
        p.drawText(QRectF(x, y + 2, ww, 16), Qt.AlignCenter,
                   "depth view (< 0.22 px/bp): zoom in (wheel / + key) to see individual reads")
        p.restore()

    # reads ----------------------------------------------------------------------------
    def _read_colour(self, r: ReadRow, pal: AlnPalette) -> QColor:
        m = self.color_mode
        if m == "Identity":
            pid = r.pident if r.pident is not None else 90.0
            return ramp(pal, (pid - 90.0) / 10.0)
        if m == "Posterior":
            return ramp(pal, r.posterior if r.posterior is not None else 0.0)
        if m == "Damage":
            has = any(c in (MM_CT, MM_GA) for _p, c in r.events)
            return QColor(pal.ct if has else pal.aligned)
        return pal.unresolved if r.strand == 0 else (pal.plus if r.strand > 0 else pal.minus)

    def _event_colour(self, code: int, pal: AlnPalette) -> QColor:
        if code == MM_CT and self.damage_colour:
            return pal.ct
        if code == MM_GA and self.damage_colour:
            return pal.ga
        if code == MM_INS:
            return pal.insertion
        if code == MM_DEL:
            return pal.deletion
        return pal.mismatch

    def _decode_row(self, r: ReadRow):
        """Payload point query + alignment decode of one read.  Thread-safe (touches no canvas state)."""
        ar = self.provider.read_alignment(r)
        evm: Dict[int, int] = {}
        if ar is not None:
            for ev in ar.events:
                if ev.code not in (MM_INS, MM_DEL):
                    evm[ev.pos] = ev.code
        return (ar, evm)

    def _decode(self, r: ReadRow, budget: List[int]):
        """Cached decode of *r*, or False when it is not cached and *budget* is spent.  Paints pass ``[0]``: they
        NEVER decode (a decode is a point query into the multi-GB payload table); ``_request_decodes`` fills the cache
        in a worker.  Only explicit callers (tests, scripts) give a positive budget."""
        got = self._aln_cache.get(r.aln_id, False)
        if got is not False:
            return got
        if budget[0] <= 0:
            return False
        budget[0] -= 1
        res = self._decode_row(r)
        self._aln_cache.put(r.aln_id, res)
        return res

    def _request_decodes(self) -> None:
        """Letter view: decode the reads in view (visible lanes first, nearest the centre first) in a worker, a small
        batch at a time, repainting after each batch."""
        ld, prov = self.loaded, self.provider
        if prov is None or ld is None or self.mode() != LOD_LETTERS or not self.accession:
            self.n_decode_pending = 0
            return
        lo, hi = self.lo, self.hi
        rowh = self._rowh(LOD_LETTERS)
        hh = self._layout(self.width(), self.height())["reads"][3]
        lane0, lane1 = int(self.vscroll // rowh), int(math.ceil((self.vscroll + hh) / rowh))
        centre = (lo + hi) / 2.0
        vis = []
        for i, r in enumerate(ld.rows):
            if r.strand == 0 or r.send <= lo or r.sstart - 1 >= hi:
                continue
            lane = ld.lanes[i]
            vis.append((0 if lane0 <= lane < lane1 else 1, abs((r.sstart + r.send) / 2.0 - centre), i))
        vis.sort()
        top = vis[:DECODE_VISIBLE_CAP]                      # at most this many reads get letters at one time
        self.n_letter_skipped = max(0, len(vis) - len(top))
        need = [t for t in top if ld.rows[t[2]].aln_id not in self._aln_cache
                and ld.rows[t[2]].aln_id not in self._dec_pending]
        self.n_decode_pending = len(need)
        if not need:
            return
        batch = [ld.rows[i] for _a, _b, i in need[:DECODE_BATCH]]
        ids = {r.aln_id for r in batch}
        self._dec_pending |= ids

        def job(cancelled):
            out = []
            for r in batch:
                if cancelled():
                    break
                out.append((r.aln_id, self._decode_row(r)))
            return out

        def done(res, err):
            self._dec_pending -= ids
            for aid, dec in (res or []):
                self._aln_cache.put(aid, dec)
            self._cons_cache = None
            self.update()
            if res:
                self._request_decodes()                      # the next batch (or nothing left)
        if not self._run_job("decode", job, done, busy_text=f"Decoding {self.n_decode_pending:,} reads ..."):
            self._dec_pending -= ids

    def read_id_for(self, rd: ReadRow, block: Optional[bool] = None) -> str:
        """Real read id of an indexed hit.  From the cache only on the GUI thread: when it is not cached the id is looked
        up in a worker (the tooltip text updates when it arrives) and 'read (row N)' is shown meanwhile."""
        got = self._readid_cache.get(rd.rid)
        if got is not None:
            return got
        if block is None:
            block = self.sync_load
        if block:
            return self._lookup_read_id(rd.rid)
        self._request_read_id(rd.rid)
        return f"read (row {rd.rid})"

    def _lookup_read_id(self, rid_row: int) -> str:
        rid = f"row {rid_row}"
        try:
            db = self.provider.db
            with db._lock:
                r = db.con.execute("SELECT read_id FROM read_assignment WHERE rowid=?", (rid_row,)).fetchone()
            if r and r[0]:
                rid = str(r[0])
        except Exception:
            pass
        self._readid_cache.put(rid_row, rid)
        return rid

    def _request_read_id(self, rid_row: int) -> None:
        def job(cancelled):
            return self._lookup_read_id(rid_row)

        def done(res, err):
            if self.hover_row is not None and self.hover_row.rid == rid_row:
                QToolTip.showText(self.mapToGlobal(self.rect().center()) if self._hover_global is None
                                  else self._hover_global, self.hover_tooltip(self.hover_row), self)
        self._run_job("rid", job, done)

    def _paint_reads(self, p, rect, pal, plot_w, mode) -> None:
        x, y, ww, hh = rect
        ld = self.loaded
        p.save()
        p.setClipRect(QRectF(x, y, ww, hh))
        if ld is None:
            p.restore()
            return
        ppb = plot_w / self.span
        rowh = self._rowh(mode)
        lane0 = int(self.vscroll // rowh)
        lane1 = int(math.ceil((self.vscroll + hh) / rowh))
        ticks = ppb >= 2.0
        budget = [0]                                     # W68: a paint NEVER decodes (see _decode)
        pending = False
        font_l = QFont("DejaVu Sans Mono", 1)
        font_l.setPixelSize(self._letter_px(ppb, 13, 7))
        if ld.group_breaks:                              # read-order groups: thin separators between them
            p.setPen(QPen(pal.border, 1, Qt.DashLine))
            for gb in ld.group_breaks:
                gy = y + gb * rowh - self.vscroll
                if y <= gy <= y + hh:
                    p.drawLine(QPointF(x, gy), QPointF(x + ww, gy))
        # W68: strict per-paint budget.  Count the boxes first (two bisects per visible lane); when more than MAX_BOXES
        # are in view a deterministic subset (every step-th read of each lane) is drawn and the canvas says so.
        spans = []
        n_vis = 0
        for lane in range(lane0, min(lane1, ld.n_lanes)):
            k0 = bisect_right(ld.lane_ends[lane], self.lo)
            k1 = bisect_left(ld.lane_starts[lane], self.hi)
            if k1 > k0:
                spans.append((lane, k0, k1))
                n_vis += k1 - k0
        blocks = mode == LOD_READS and ppb < BLOCKS_BELOW_PX_PER_BP
        step = 1 if (blocks or n_vis <= MAX_BOXES) else int(math.ceil(n_vis / float(MAX_BOXES)))
        n_drawn = 0
        n_blocks = 0
        if blocks:                                       # coarse per-lane blocks: every read counts, none is dropped
            n_blocks = self._paint_read_blocks(p, spans, y, rowh, plot_w, pal, ld)
            n_drawn = n_vis
        for lane, k0, k1 in ([] if blocks else spans):
            yy = y + lane * rowh - self.vscroll
            idxs = ld.lane_idx[lane]
            for k in range(k0 + (lane % step if step > 1 else 0), k1, step):
                r = ld.rows[idxs[k]]
                n_drawn += 1
                xa, xb = self.xof(r.sstart - 1, plot_w), self.xof(r.send, plot_w)
                bh = rowh - (2 if mode != LOD_LETTERS else 3)
                box = QRectF(xa, yy + 1, max(1.0, xb - xa), bh)
                col = QColor(self._read_colour(r, pal))
                self._paint_clips(p, r, box, ppb, pal)
                if mode == LOD_LETTERS:
                    fillc = QColor(col)
                    if self.opts.identity_shade and r.pident is not None:
                        fr = max(0.0, min(1.0, (r.pident - 90.0) / 10.0))
                        fillc.setAlpha(int(20 + 95 * fr))            # background shading by identity
                    else:
                        fillc.setAlpha(55)
                    p.fillRect(box, fillc)
                    if r.strand == 0:
                        # no letters until the strand is known; the banner above says why and how to fix it
                        p.setPen(QPen(pal.unresolved, 1, Qt.DashLine))
                        p.drawRect(box)
                    else:
                        d = self._decode(r, budget)
                        if d is False:
                            pending = True
                        elif d is not None and d[0] is not None:
                            p.setFont(font_l)
                            self._paint_letters(p, d, box, ppb, pal)
                else:
                    if r.strand == 0:
                        p.fillRect(box, col)
                        p.setPen(QPen(pal.bg, 1, Qt.DotLine))
                        p.drawRect(box)
                    else:
                        p.fillRect(box, col)
                    if ticks:
                        for pos, code in r.events:
                            tx = self.xof(pos if code == MM_INS else pos - 1, plot_w)
                            wd = 2.0 if code == MM_INS else max(1.0, ppb)
                            if code == MM_INS:
                                tx -= 1
                            p.fillRect(QRectF(tx, box.y(), wd, box.height()), self._event_colour(code, pal))
                if r.aln_id == self.selected_aln_id:
                    p.setPen(QPen(pal.highlight, 2))
                    p.setBrush(Qt.NoBrush)
                    p.drawRect(box.adjusted(-1, -1, 1, 1))
        est = n_vis * max(1, ld.stride)                    # reads really in view (the loaded window may be a sample)
        sampled = n_drawn < est
        self.draw_stats = {"drawn": n_drawn, "visible": n_vis, "estimated": est, "sampled": sampled,
                           "step": step, "stride": ld.stride, "block_mode": blocks, "blocks": n_blocks}
        p.setFont(QFont("DejaVu Sans", 8))
        p.setPen(pal.dim)
        y_note = y + hh - 16
        if ld.hidden:
            p.drawText(QRectF(x, y_note, ww - 6, 14), Qt.AlignRight | Qt.AlignVCenter,
                       f"{ld.hidden:,} more reads hidden (lane cap {MAX_LANES}); zoom in")
            y_note -= 15
        if mode == LOD_LETTERS and self.n_letter_skipped > 0:
            p.drawText(QRectF(x, y_note, ww - 6, 14), Qt.AlignRight | Qt.AlignVCenter,
                       f"letters shown for the {DECODE_VISIBLE_CAP:,} reads nearest the centre; "
                       f"{self.n_letter_skipped:,} more are drawn as plain boxes: zoom in")
        if sampled:
            m = sampled_message(n_drawn, est, exact=ld.stride <= 1)
            f = QFont("DejaVu Sans", 9)
            f.setBold(True)
            p.setFont(f)
            wd = QFontMetricsF(f).horizontalAdvance(m) + 16
            r = QRectF(x + ww - wd - 6, y + 4, wd, 20)
            bg = QColor(pal.panel)
            bg.setAlpha(230)
            p.fillRect(r, bg)
            p.setPen(QPen(pal.highlight, 1))
            p.drawRect(r)
            p.setPen(pal.text)
            p.drawText(r, Qt.AlignCenter, m)
        p.restore()

    def _paint_read_blocks(self, p, spans, y: float, rowh: int, plot_w: float, pal: AlnPalette, ld) -> int:
        """Zoomed-out read view: per lane, reads that touch or overlap (within BLOCK_GAP_PX) and share a colour are
        merged into ONE rectangle, so dense stretches read as solid blocks and gaps stay visible instead of a haze of
        1-px slivers.  Linear in the reads in view; one fillRect per block.  Returns the number of blocks drawn."""
        n = 0
        bh = max(1.0, rowh - 2.0)
        sel = self.selected_aln_id
        for lane, k0, k1 in spans:
            yy = y + lane * rowh - self.vscroll + 1
            idxs = ld.lane_idx[lane]
            cur_a = cur_b = None
            cur_c = None
            for k in range(k0, k1):
                r = ld.rows[idxs[k]]
                xa, xb = self.xof(r.sstart - 1, plot_w), self.xof(r.send, plot_w)
                c = self._read_colour(r, pal)
                if cur_a is not None and xa - cur_b <= BLOCK_GAP_PX and c.rgb() == cur_c.rgb():
                    cur_b = max(cur_b, xb)
                else:
                    if cur_a is not None:
                        p.fillRect(QRectF(cur_a, yy, max(1.0, cur_b - cur_a), bh), cur_c)
                        n += 1
                    cur_a, cur_b, cur_c = xa, xb, QColor(c)
                if r.aln_id == sel:
                    p.setPen(QPen(pal.highlight, 2))
                    p.setBrush(Qt.NoBrush)
                    p.drawRect(QRectF(xa - 1, yy - 1, max(1.0, xb - xa) + 2, bh + 2))
            if cur_a is not None:
                p.fillRect(QRectF(cur_a, yy, max(1.0, cur_b - cur_a), bh), cur_c)
                n += 1
        return n

    def _paint_clips(self, p, r: ReadRow, box: QRectF, ppb: float, pal: AlnPalette) -> None:
        if r.read_len is None or r.qstart is None or r.qend is None:
            return
        c5, c3 = max(0, r.qstart - 1), max(0, r.read_len - r.qend)
        if not (c5 or c3):
            return
        left, right = (c5, c3) if r.strand >= 0 else (c3, c5)
        col = QColor(pal.clip)
        col.setAlpha(150)
        if left:
            p.fillRect(QRectF(box.left() - left * ppb, box.y() + box.height() / 3, left * ppb, box.height() / 3), col)
        if right:
            p.fillRect(QRectF(box.right(), box.y() + box.height() / 3, right * ppb, box.height() / 3), col)

    def _paint_letters(self, p, dec, box: QRectF, ppb: float, pal: AlnPalette) -> None:
        ar, evm = dec
        pos = ar.start
        y = box.y()
        hh = box.height()
        dot = max(1.5, min(3.0, ppb * 0.2))
        lo, hi = self.lo, self.hi
        disp = self.opts.display_mode
        mstyle = self.opts.mismatch_style
        bc = self._bases(pal)
        for rc, qc in zip(ar.ref, ar.read):
            if rc == "-":                              # insertion in read: marker between bases
                bx = self.xof(pos - 1)
                if lo - 1 <= pos - 1 <= hi + 1:
                    p.fillRect(QRectF(bx - 1, y, 2, hh), pal.insertion)
                continue
            c0 = pos - 1
            pos += 1
            if c0 + 1 < lo or c0 > hi:
                continue
            xa = self.xof(c0)
            cell = QRectF(xa, y, ppb, hh)
            if qc == "-":
                p.fillRect(QRectF(xa, y + hh / 2 - 1, ppb, 2), pal.deletion)
                continue
            if qc == rc or qc == "N" or rc == "N":
                if disp == "Letters":
                    p.setPen(bc.get(qc, bc["N"]))
                    p.drawText(cell, Qt.AlignCenter, qc)
                elif disp == "Dots for matches":
                    p.fillRect(QRectF(xa + ppb / 2 - dot / 2, y + hh / 2 - dot / 2, dot, dot), pal.dim)
                continue                                      # 'Differences only': matches stay blank
            code = evm.get(c0 + 1, MM_OTHER)
            cc = self._event_colour(code, pal)
            if mstyle == "Highlight cell":
                bg = QColor(cc)
                bg.setAlpha(110)
                p.fillRect(cell, bg)
                p.setPen(pal.text if code == MM_OTHER or not self.damage_colour else cc)
            elif mstyle == "Outline box":
                p.setPen(QPen(cc, 1))
                p.setBrush(Qt.NoBrush)
                p.drawRect(cell.adjusted(0.5, 0.5, -0.5, -0.5))
                p.setPen(bc.get(qc, bc["N"]))
            else:                                               # 'Letter only': coloured by the mismatch class
                p.setPen(cc if (code != MM_OTHER and self.damage_colour) else bc.get(qc, pal.text))
            p.drawText(cell, Qt.AlignCenter, qc)

    # -------------------------------------------------------------- misc helpers
    def decode_for_popup(self, r: ReadRow):
        return self.provider.read_alignment(r)
