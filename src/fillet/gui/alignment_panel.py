"""AlignmentViewerPanel — pairwise BLAST alignment viewer for Fillet GUI."""
from __future__ import annotations

import json
from typing import List, Optional

try:
    from qtpy.QtWidgets import (
        QWidget, QVBoxLayout, QHBoxLayout, QSplitter,
        QTableWidget, QTableWidgetItem, QLabel, QLineEdit,
        QTextEdit, QPushButton, QHeaderView, QAbstractItemView,
        QApplication, QDoubleSpinBox, QSlider,
    )
    from qtpy.QtGui import QFont, QBrush, QColor
    from qtpy.QtCore import Qt, Signal, QThread, QObject
except ImportError:
    raise

from .explainer_widgets import ExplainerButton   # W41a
from .load_guard import keep_alive_until_finished   # W66
from .main_window import C_TEXT, C_DIM, C_GREEN, C_BLUE, C_YELLOW
from .load_limit_bar import LoadLimitBar, TABLE_RENDER_MAX, effective_limit



# ─── Damage pattern computation ───────────────────────────────────────────────

def _compute_damage_pattern(reads: List[dict], n_pos: int = 15) -> Optional[dict]:
    """Compute per-position C→T / G→A rates (mapDamage-style) from loaded reads.

    Thin wrapper around ``relic_lca.compute_damage_pattern`` -- this used to be a
    full, independent reimplementation of the same aligned-pairs/windowing logic
    (confirmed byte-for-byte equivalent by the RELIC-LCA holistic-fix Cluster 3
    investigation, which flagged the duplication as a real, pre-existing
    code-quality issue). Refactored to call the shared implementation directly so
    there is only one place this logic can drift, and so this panel picks up
    soft-clip-recovered damage data (``qseq_ext``/``sseq_ext``, when present) the
    same way ``viewer_sqlite.py`` and ``gui/damage_panel.py`` already do, instead of
    needing a second fix here.

    Preserves this function's own ``None``-when-no-usable-reads contract (its
    existing tests rely on it), unlike ``relic_lca.compute_damage_pattern`` itself,
    which returns an all-zero-rate dict with ``n_reads=0`` in that case.
    """
    from ..relic_lca import compute_damage_pattern as _shared_compute_damage_pattern

    alignments: List[tuple] = []
    for r in reads:
        for hit in (r.get("hits") or []):
            qseq = hit.get("qseq_ext") or hit.get("qseq") or ""
            sseq = hit.get("sseq_ext") or hit.get("sseq") or ""
            if qseq and sseq:
                alignments.append((qseq, sseq))
                break  # best hit only
    pattern = _shared_compute_damage_pattern(alignments, n_pos=n_pos)
    if pattern["n_reads"] == 0:
        return None
    return pattern


def _render_damage_chart_html(pattern: dict) -> str:
    """Render a compact inline damage pattern chart as HTML."""
    ct = pattern["ct_5p"]
    ga = pattern["ga_3p"]
    n_pos = len(ct)
    n_reads = pattern.get("n_reads", 0)
    max_rate = max(max(ct), max(ga), 0.01)

    bar_max_w = 24  # max bar width in pixels

    def bar(rate: float, color: str) -> str:
        w = max(1, int(bar_max_w * rate / max_rate))
        pct = f"{rate * 100:.0f}%"
        return (
            f"<td style='padding:0 1px;'>"
            f"<div style='width:{bar_max_w}px;height:10px;background:#30363d;'>"
            f"<div style='width:{w}px;height:10px;background:{color};'></div>"
            f"</div>"
            f"<div style='font-size:7pt;color:#8b949e;text-align:center;'>{pct}</div>"
            f"</td>"
        )

    # Build table: pos 1..n_pos for C→T (5') and G→A (3')
    rows = []
    rows.append(
        "<table style='border-collapse:collapse; font-size:8pt;'>"
        "<tr>"
        "<td style='color:#4fc3f7; padding-right:8px; vertical-align:top;'>C→T 5':</td>"
    )
    for i in range(n_pos):
        rows.append(bar(ct[i], "#f85149"))
    rows.append("</tr><tr>")
    rows.append("<td style='color:#3fb950; padding-right:8px; vertical-align:top;'>G→A 3':</td>")
    for i in range(n_pos):
        rows.append(bar(ga[i], "#3fb950"))
    rows.append("</tr>")

    # Position labels
    rows.append("<tr><td></td>")
    for i in range(n_pos):
        rows.append(
            f"<td style='font-size:7pt;color:#8b949e;text-align:center;padding:0 1px;'>{i+1}</td>"
        )
    rows.append("</tr></table>")
    rows.append(f"<span style='color:#8b949e;font-size:8pt;'>{n_reads} reads with alignment data</span>")
    return "".join(rows)


class _NumericItem(QTableWidgetItem):
    """QTableWidgetItem that sorts numerically (missing/dash → 0)."""
    def __lt__(self, other):
        def _v(item):
            try:
                return float(item.text().replace("—", "0"))
            except (ValueError, AttributeError):
                return 0.0
        return _v(self) < _v(other)


# ─── Worker ───────────────────────────────────────────────────────────────────

_READ_CAP = 500


class _LoadWorker(QObject):
    finished = Signal(list, int)   # (reads, total_before_sample_filter)
    error    = Signal(str)
    progress = Signal(int, int)    # (current_step, total_steps)

    def __init__(self, db_path: str, taxids: List[str], selected_samples: Optional[List[str]],
                 limit: Optional[int] = None):
        super().__init__()
        self._db_path = db_path
        self._taxids = taxids
        self._selected = selected_samples
        self._limit = _READ_CAP if limit is None else int(limit)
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
        _log = logging.getLogger("fillet.gui.alignment")
        _log.debug("_LoadWorker starting taxids=%s", self._taxids)
        try:
            from ..viewer_sqlite import ViewerDB
            db = ViewerDB(self._db_path)
            self.db_con = db.con
            try:
                self.progress.emit(0, 3)
                # Scope the query to exactly the selected samples (SQL
                # sample_id IN (...)) rather than fetching "__ALL__" under the
                # same global limit and filtering in Python afterward -- the
                # cap is ordered by posterior/read_len, not by sample, so it
                # could still be entirely consumed by OTHER (deselected)
                # samples' higher-scoring reads before reaching a real,
                # populated selected sample, silently showing "no data" for it.
                sample_arg = list(self._selected) if self._selected is not None else "__ALL__"
                reads = db.reads(self._taxids, sample=sample_arg, limit=self._limit, descendants=True)
                self.progress.emit(2, 3)
                total_fetched = len(reads)
                _log.debug("_LoadWorker done: %d reads", len(reads))
                self.progress.emit(3, 3)
                self.finished.emit(reads, total_fetched)
            finally:
                db.con.close()
        except Exception as exc:
            if self._cancelled:
                _log.debug("_LoadWorker cancelled (interrupted) for taxids=%s", self._taxids)
                return
            import traceback as _tb
            _log.error("_LoadWorker error: %s\n%s", exc, _tb.format_exc())
            self.error.emit(str(exc))


# ─── Alignment rendering ──────────────────────────────────────────────────────

def _html_escape(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def _render_alignment_html(read: dict) -> str:
    """Return HTML string for the alignment display area."""
    rid = read.get("read_id") or "?"
    rlen = read.get("read_len") or 0
    post = float(read.get("posterior") or 0)
    dmg = float(read.get("damage_score") or 0)
    sid = read.get("sample_id") or "?"
    assigned = read.get("assigned_name") or read.get("assigned_taxid") or "?"
    status = read.get("status") or ""
    em = read.get("em_refined", False)

    em_tag = " <span style='color:#bc8cff;'>[em_refined]</span>" if em else ""
    status_tag = (
        f"  <span style='color:#d29922;'>{_html_escape(status)}</span>" if status else ""
    )

    lines: List[str] = [
        f"<span style='color:#4fc3f7;'>Read:</span>   {_html_escape(rid)}"
        f" | {rlen}bp"
        f" | posterior=<b>{post:.3f}</b>"
        f" | damage={dmg:.3f}{em_tag}",
        f"<span style='color:#4fc3f7;'>Sample:</span> {_html_escape(sid)}"
        f"  →  {_html_escape(assigned)}{status_tag}",
    ]

    # W60: free-text decision/filter reasons can be hundreds of characters; they wrap in the view (pre-wrap).
    for _rk, _rl in (("filter_reason", "Filter reason"), ("reason", "Reason")):
        _rv = read.get(_rk)
        if _rv:
            lines.append(f"<span style='color:#4fc3f7;'>{_rl}:</span> {_html_escape(str(_rv))}")

    hits = read.get("hits") or []
    if not hits:
        lines.append("")
        lines.append("<span style='color:#8b949e;'>No alignment data (cap40 BLAST format)</span>")
        return "<br>".join(lines)

    n_hits = len(hits)
    for hit_i, hit in enumerate(hits):
        qseq: str = hit.get("qseq") or ""
        sseq: str = hit.get("sseq") or ""

        subj_title = (hit.get("subject_name") or hit.get("stitle") or hit.get("sscinames")
                      or (read.get("best_hit_name") if hit_i == 0 else None)
                      or hit.get("sacc") or hit.get("sseqid") or "?")
        pident = float(hit.get("pident") or (read.get("best_pident") if hit_i == 0 else 0) or 0)
        bitscore = float(hit.get("bitscore") or (read.get("best_bitscore") if hit_i == 0 else 0) or 0)
        strand = hit.get("sstrand") or "plus"
        sstart = int(hit.get("sstart") or (read.get("best_sstart") if hit_i == 0 else 0) or 0)
        send = int(hit.get("send") or (read.get("best_send") if hit_i == 0 else 0) or 0)
        taxon_name = hit.get("taxon_name") or hit.get("sscinames") or ""

        if len(subj_title) > 60:
            subj_title = subj_title[:57] + "..."

        taxon_suffix = f"  [{_html_escape(taxon_name)}]" if taxon_name else ""
        hit_label = (
            f"Hit {hit_i + 1}/{n_hits}" if n_hits > 1 else "Hit"
        )
        sep_color = "#4fc3f7" if hit_i == 0 else "#586e75"
        lines.append(
            f"<span style='color:{sep_color};'>"
            f"─── {hit_label} ───────────────────────</span>"
        )
        lines.append(
            f"<span style='color:#4fc3f7;'>{hit_label}:</span>   "
            f"{_html_escape(subj_title)}{taxon_suffix}"
            f" | pident={pident:.1f}%"
            f" | bs={bitscore:.1f}"
        )
        lines.append(
            f"<span style='color:#4fc3f7;'>Strand:</span> {strand}"
            f" | Ref pos: {sstart}–{send}"
        )

        if not qseq or not sseq:
            lines.append("<span style='color:#8b949e;'>  (no sequence data — cap40 format)</span>")
        else:
            lines.append("")
            lines.extend(_render_pairwise(qseq, sseq))

    return "<br>".join(lines)


def _render_pairwise(qseq: str, sseq: str, width: int = 80) -> List[str]:
    """Render a BLAST pairwise alignment with damage highlighting.

    C→T at 5' (first 10 pos): ref C red, query T cyan.
    G→A at 3' (last 10 pos):  ref G red, query A cyan.
    Returned as a list of HTML strings (one per logical row).
    """
    n = min(len(qseq), len(sseq))
    if n == 0:
        return ["<span style='color:#8b949e;'>Empty alignment</span>"]

    q = qseq[:n].upper()
    s = sseq[:n].upper()

    # Pre-compute damage position sets
    ct5p: set = set()   # positions (0-based) of C→T at 5' end (first 10)
    ga3p: set = set()   # positions (0-based) of G→A at 3' end (last 10)

    for i in range(min(10, n)):
        if s[i] == "C" and q[i] == "T":
            ct5p.add(i)

    for j in range(min(10, n)):
        i = n - 1 - j
        if s[i] == "G" and q[i] == "A":
            ga3p.add(i)

    # Build per-character HTML for ref (sseq) and query (qseq)
    ref_html: List[str] = []
    qry_html: List[str] = []
    mch_html: List[str] = []

    for i in range(n):
        sc = s[i]
        qc = q[i]

        if i in ct5p:
            ref_html.append(f"<span style='color:#f85149;'>{sc}</span>")
            qry_html.append(f"<span style='color:#4fc3f7;'>{qc}</span>")
        elif i in ga3p:
            ref_html.append(f"<span style='color:#f85149;'>{sc}</span>")
            qry_html.append(f"<span style='color:#4fc3f7;'>{qc}</span>")
        else:
            ref_html.append(_html_escape(sc))
            qry_html.append(_html_escape(qc))

        if sc == "-" or qc == "-":
            mch_html.append(" ")
        elif sc == qc:
            mch_html.append("|")
        else:
            mch_html.append(".")

    # Wrap to `width` characters per block
    prefix_ref = "Ref  5'-"
    prefix_mch = "        "
    prefix_qry = "Read 5'-"
    suffix = "-3'"
    indent = " " * len(prefix_ref)
    result_lines: List[str] = []

    for start in range(0, n, width):
        end = min(start + width, n)
        ref_block = "".join(ref_html[start:end])
        mch_block = "".join(mch_html[start:end])
        qry_block = "".join(qry_html[start:end])

        result_lines.append(
            f"<span style='color:#8b949e;'>{prefix_ref}</span>{ref_block}"
            f"<span style='color:#8b949e;'>{suffix}</span>"
        )
        result_lines.append(
            f"<span style='color:#30363d;'>{prefix_mch}</span>"
            f"<span style='color:#8b949e;'>{_html_escape(mch_block)}</span>"
        )
        result_lines.append(
            f"<span style='color:#8b949e;'>{prefix_qry}</span>{qry_block}"
            f"<span style='color:#8b949e;'>{suffix}</span>"
        )
        result_lines.append("")  # blank line between blocks

    # Damage annotation
    dmg_notes: List[str] = []
    if ct5p:
        pos_str = ",".join(str(p + 1) for p in sorted(ct5p))
        dmg_notes.append(f"C→T damage at 5' pos {pos_str}")
    if ga3p:
        pos_str = ",".join(str(n - p) for p in sorted(ga3p, reverse=True))
        dmg_notes.append(f"G→A damage at 3' pos {pos_str}")
    if dmg_notes:
        result_lines.append(
            f"<span style='color:#8b949e;'>{indent}[{'; '.join(dmg_notes)}]</span>"
        )

    return result_lines


# ─── Main panel ───────────────────────────────────────────────────────────────

class AlignmentViewerPanel(QWidget):
    """Pairwise alignment viewer: top = read table, bottom = alignment display."""

    read_selected = Signal(dict)
    load_finished = Signal()
    progress      = Signal(int, int)   # (current_step, total_steps)

    def __init__(self, parent=None):
        super().__init__(parent)

        self._reads: List[dict] = []
        self._filtered: List[dict] = []
        self._thread: Optional[QThread] = None
        self._worker: Optional[_LoadWorker] = None
        # Graveyard: hold references to threads being cancelled/shut down until
        # they actually emit finished -- see the matching comment in
        # coverage_panel.py's CoveragePanel.__init__ for the full rationale.
        self._thread_graveyard: list = []
        self._taxon_name: str = ""
        self._min_damage_filter: float = 0.0
        self._db = None   # set by load_reads; used by find_by_id
        self._total_fetched: int = 0
        # Taxon-level metrics from the tree selection (kept for callers; W56 removed the fragment-length block).
        self._taxon_metrics: dict = {}
        # W56: per-node read cap (500 by default; the LoadLimitBar can raise it or load the whole node) and the
        # arguments of the last load so the bar can reload the SAME node with a different cap.
        self._read_cap: Optional[int] = _READ_CAP
        self._last_load: Optional[tuple] = None
        self._load_gen: int = 0
        self._fill_timer = None
        self._fill_state = None

        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)

        # ── Top controls bar ─────────────────────────────────────────────────
        ctrl = QHBoxLayout()
        ctrl.setSpacing(8)

        self._count_label = QLabel("No reads loaded")
        self._count_label.setStyleSheet(f"color: {C_DIM.name()};")
        self._count_label.setToolTip(
            "Number of reads shown / loaded for this taxon.\n"
            "Only the highest-posterior reads are loaded (500 by default); raise the cap or use 'Load entire node'.\n"
            "The table draws at most 10,000 rows; use the filters to narrow results."
        )
        ctrl.addWidget(self._count_label)

        # W56: visible cap control ("500 reads", 5,000, 50,000, or the entire node).
        self._limit_bar = LoadLimitBar((500, 5000, 50000), default=_READ_CAP, parent=self, noun="reads")
        self._limit_bar.count_provider = self._count_node_reads
        self._limit_bar.limitRequested.connect(self._reload_with_limit)
        self._limit_bar.cancelRequested.connect(self.cancel_load)
        ctrl.addWidget(self._limit_bar)

        ctrl.addStretch()

        self._filter_edit = QLineEdit()
        self._filter_edit.setPlaceholderText("Filter by read ID…")
        self._filter_edit.setFixedWidth(180)
        self._filter_edit.setFixedHeight(26)
        self._filter_edit.setToolTip(
            "Type to filter the read table by partial read ID match.\n"
            "Use 'Find by ID' to search the full database for a specific read."
        )
        self._filter_edit.textChanged.connect(self._apply_filter)
        ctrl.addWidget(self._filter_edit)

        dmg_lbl = QLabel("Min damage:")
        dmg_lbl.setStyleSheet(f"color: {C_DIM.name()};")
        ctrl.addWidget(dmg_lbl)
        self._dmg_spin = QDoubleSpinBox()
        self._dmg_spin.setRange(0.0, 1.0)
        self._dmg_spin.setSingleStep(0.05)
        self._dmg_spin.setDecimals(2)
        self._dmg_spin.setValue(0.0)
        self._dmg_spin.setFixedHeight(26)
        self._dmg_spin.setFixedWidth(70)
        self._dmg_spin.setToolTip("Show only reads with damage ≥ this value (0 = show all)")
        self._dmg_spin.valueChanged.connect(self._on_min_damage_changed)
        ctrl.addWidget(self._dmg_spin)

        self._find_btn = QPushButton("Find by ID…")
        self._find_btn.setFixedHeight(26)
        self._find_btn.setToolTip("Search the database for a read by exact or partial ID")
        self._find_btn.clicked.connect(self._find_read_by_id)
        ctrl.addWidget(self._find_btn)

        self._copy_btn = QPushButton("Copy FASTA")
        self._copy_btn.setFixedHeight(26)
        self._copy_btn.setToolTip(
            "Copy the selected read's sequence to the clipboard in FASTA format."
        )
        self._copy_btn.clicked.connect(self._copy_fasta)
        ctrl.addWidget(self._copy_btn)
        self._copy_details_btn = QPushButton("Copy details")      # W60
        self._copy_details_btn.setFixedHeight(26)
        self._copy_details_btn.setToolTip("Copy the text of the read-detail view below to the clipboard.")
        self._copy_details_btn.clicked.connect(
            lambda _=False: QApplication.clipboard().setText(self._aln_view.toPlainText()))
        ctrl.addWidget(self._copy_details_btn)
        ctrl.addWidget(ExplainerButton("alignment.window"))      # W41a

        layout.addLayout(ctrl)

        # ── Splitter ─────────────────────────────────────────────────────────
        splitter = QSplitter(Qt.Vertical)
        layout.addWidget(splitter, stretch=1)

        # Top half: read table
        self._table = QTableWidget()
        self._table.setColumnCount(9)
        self._table.setHorizontalHeaderLabels(
            ["Sample", "Read ID", "Length", "Assignment", "LCA taxid", "Posterior", "Damage", "Alns", "Status"]
        )
        self._table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self._table.setSelectionMode(QAbstractItemView.SingleSelection)
        self._table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self._table.setAlternatingRowColors(True)
        self._table.setSortingEnabled(True)
        self._table.verticalHeader().setVisible(False)
        self._table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        self._table.horizontalHeader().setSectionResizeMode(3, QHeaderView.Stretch)
        self._table.horizontalHeader().setSectionResizeMode(8, QHeaderView.Stretch)
        # Set tooltips on column headers
        headers = self._table.horizontalHeader()
        _col_tips = [
            "Sample ID this read belongs to",
            "Unique read identifier",
            "Read length (bp)",
            "Taxon name assigned by RELIC-LCA",
            "NCBI taxon ID of the LCA assignment",
            "Posterior probability of the LCA assignment (0–1)",
            "Ancient DNA damage score (C→T / G→A rate)",
            "Number of LAST alignment hits for this read",
            "Assignment status: assigned, conflicted, or unclassified",
        ]
        for i, tip in enumerate(_col_tips):
            item = self._table.horizontalHeaderItem(i)
            if item:
                item.setToolTip(tip)
        self._table.itemSelectionChanged.connect(self._on_row_selected)
        splitter.addWidget(self._table)

        # Bottom half: alignment display
        self._aln_view = QTextEdit()
        self._aln_view.setReadOnly(True)
        self._aln_view.setLineWrapMode(QTextEdit.WidgetWidth)       # W60: long lines wrap, no horizontal scroll
        self._aln_view.setTextInteractionFlags(Qt.TextSelectableByMouse | Qt.TextSelectableByKeyboard)
        self._aln_view.setFont(QFont("Consolas", 9))
        self._aln_view.setStyleSheet("background: #0d1117; color: #e6edf3;")
        self._aln_view.setPlaceholderText("Select a read to view its alignment.")
        self._aln_view.setToolTip(
            "LAST alignment detail for the selected read.\n"
            "Each block shows: read sequence (top), reference sequence (bottom), "
            "match line (middle), score, E-value, identity, and alignment length.\n"
            "Multiple blocks = multiple alignment hits to different references."
        )
        splitter.addWidget(self._aln_view)

        # (W56: the bottom "Fragment length" block -- histogram, min-length slider, cutoff-survival -- was
        # removed; the Damage tab keeps its own fragment-length plot.)
        splitter.setSizes([300, 200])

    # ─── Public API ───────────────────────────────────────────────────────────

    def load_reads(
        self,
        taxids: List[str],
        taxon_name: str,
        db,
        selected_samples: Optional[List[str]] = None,
        limit: Optional[int] = -1,
    ) -> None:
        """Load reads asynchronously; populate table on completion.

        *limit* (W56): ``-1`` (default, what the main window passes on every tree selection) means the default cap
        of 500 and resets the cap control; an int caps the load; ``None`` loads the entire node (bounded by the
        memory ceiling in load_limit_bar)."""
        if limit == -1:
            limit = _READ_CAP
            self._limit_bar.set_limit(limit)
            self._limit_bar.set_node_reads(None)
        self._last_load = (list(taxids), taxon_name, db, selected_samples)
        self._read_cap = limit
        self._start_load(limit)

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
        """Abort the in-flight load (SQL interrupt) and leave the panel usable; Refresh = reload."""
        self._load_gen += 1                      # any late result is now stale
        self._cancel_running()
        self._limit_bar.set_busy(False)
        self._count_label.setText("Load cancelled. Pick a cap (or reselect the taxon) to load again.")
        self.load_finished.emit()

    def _cancel_running(self) -> None:
        # interrupt() aborts the in-flight SQL query right now (requestInterruption() alone is never polled by
        # db.reads(), so the old query would otherwise keep running to completion in the background).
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

    def _start_load(self, limit: Optional[int]) -> None:
        taxids, taxon_name, db, selected_samples = self._last_load
        self._db = db
        self._taxon_name = taxon_name
        self._stop_fill()
        self._count_label.setText("Loading…" if limit is not None and limit <= 5000 else
                                  "Loading… (large load; use Cancel to stop)")
        self._table.setRowCount(0)
        self._aln_view.clear()
        self._reads = []
        self._filtered = []
        self._load_gen += 1
        gen = self._load_gen
        self._cancel_running()
        self._limit_bar.set_busy(limit is None or limit > 5000)

        thread = QThread()                       # W66: unparented + process-wide graveyard (see load_guard)
        keep_alive_until_finished(thread)
        worker = _LoadWorker(db.path, taxids, selected_samples, effective_limit(limit))
        worker.moveToThread(thread)
        thread.started.connect(worker.run)
        # generation-guarded: a result/error from a superseded load is ignored (W56)
        worker.finished.connect(lambda reads, total, _g=gen: self._on_loaded(reads, total) if _g == self._load_gen else None)
        worker.error.connect(lambda msg, _g=gen: self._on_load_error(msg) if _g == self._load_gen else None)
        worker.progress.connect(self.progress)
        worker.finished.connect(thread.quit)
        worker.error.connect(thread.quit)
        thread.finished.connect(lambda _t=thread: self._clear_thread(_t))
        # W66: worker is NOT deleteLater()-ed from the thread (the destructor would run in the worker thread and deadlock on the GIL against a main-thread QObject.connect); Python frees it on the GUI thread
        thread.finished.connect(thread.deleteLater)
        self._thread = thread
        self._worker = worker
        thread.start()

    def _clear_thread(self, thread=None) -> None:
        # only the thread that is still current may clear the refs: a late `finished` from a superseded thread
        # must not drop the NEW thread's reference (W56)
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

    def set_taxon_metrics(self, metrics: dict) -> None:
        """Remember the node's precomputed metrics (called on every tree selection; no DB access).

        W56: the bottom 'Fragment length' block (min-length slider, histogram, cutoff-survival) was removed from
        this tab -- it only re-filtered the already-loaded reads and did not feed anything else.  The Damage tab
        keeps its own fragment-length plot.  The method stays because the main window still calls it."""
        self._taxon_metrics = dict(metrics or {})

    def clear(self) -> None:
        """Clear all data and show placeholder state."""
        self._load_gen += 1
        self._stop_fill()
        try:
            if self._thread is not None and self._thread.isRunning():
                if self._worker is not None:
                    self._worker.cancel()
                self._thread.quit()
                self._thread.wait(1000)
        except RuntimeError:
            pass
        self._thread = None
        self._worker = None
        self._last_load = None
        self._reads = []
        self._filtered = []
        self._taxon_name = ""
        self._min_damage_filter = 0.0
        self._total_fetched = 0
        self._taxon_metrics = {}
        self._limit_bar.set_busy(False)
        self._limit_bar.set_limit(_READ_CAP)
        self._limit_bar.set_node_reads(None)
        self._read_cap = _READ_CAP
        self._table.setRowCount(0)
        self._aln_view.clear()
        self._count_label.setText("No reads loaded")
        self._filter_edit.clear()
        self._dmg_spin.setValue(0.0)

    # ─── Slots ────────────────────────────────────────────────────────────────

    def _on_loaded(self, reads: List[dict], total_fetched: int) -> None:
        reads.sort(key=lambda r: float(r.get("posterior") or 0), reverse=True)
        self._reads = reads
        self._total_fetched = total_fetched
        self._limit_bar.set_busy(False)
        self._apply_filter(self._filter_edit.text())
        self.load_finished.emit()

    def _on_load_error(self, msg: str) -> None:
        self._limit_bar.set_busy(False)
        self._count_label.setText(f"Error: {msg}")
        self.load_finished.emit()

    def _on_min_damage_changed(self, value: float) -> None:
        self._min_damage_filter = value
        self._apply_filter(self._filter_edit.text())

    def _apply_filter(self, text: str) -> None:
        q = text.strip().lower()
        min_dmg = self._min_damage_filter
        self._filtered = [
            r for r in self._reads
            if (not q or q in (r.get("read_id") or "").lower())
            and float(r.get("damage_score") or 0) >= min_dmg
        ]
        self._populate_table()

    _FILL_CHUNK = 1500          # rows per time slice when a big table is filled (keeps the UI responsive)

    def _stop_fill(self) -> None:
        t = self._fill_timer
        if t is not None:
            try:
                t.stop()
            except RuntimeError:
                pass
        self._fill_timer = None
        self._fill_state = None

    def _cap_text(self) -> str:
        cap = self._read_cap
        if cap is None:
            return f" — all {self._total_fetched:,} reads of the node loaded" if self._total_fetched else ""
        if self._total_fetched >= cap:
            return f" — cap {cap:,}; raise it or use Load entire node"
        return ""

    def _populate_table(self) -> None:
        self._stop_fill()
        reads = self._filtered
        name = self._taxon_name or "selected taxon"
        n = len(reads)
        total = len(self._reads)
        cap_suffix = self._cap_text()
        shown = min(n, TABLE_RENDER_MAX)
        render_note = f"; table shows the first {TABLE_RENDER_MAX:,}, filter to narrow" if n > TABLE_RENDER_MAX else ""
        if n == total:
            self._count_label.setText(
                f"{n:,} read{'s' if n != 1 else ''} for {name} (descendants incl.{cap_suffix}{render_note})"
            )
        else:
            self._count_label.setText(
                f"{n:,} of {total:,} read{'s' if total != 1 else ''} for {name} (filtered{cap_suffix}{render_note})"
            )

        self._table.setSortingEnabled(False)
        self._table.setRowCount(shown)
        self._aln_view.clear()
        self._fill_state = {"next": 0, "shown": shown, "reads": reads}
        if shown <= self._FILL_CHUNK:
            self._fill_rows(0, shown, reads)
            self._finish_fill()
            return
        # time-sliced fill so a 10,000-row table does not freeze the window
        from qtpy.QtCore import QTimer
        t = QTimer(self)
        t.setInterval(0)
        t.timeout.connect(self._fill_tick)
        self._fill_timer = t
        t.start()

    def _fill_tick(self) -> None:
        st = self._fill_state
        if not st:
            self._stop_fill()
            return
        a = st["next"]
        b = min(st["shown"], a + self._FILL_CHUNK)
        self._fill_rows(a, b, st["reads"])
        st["next"] = b
        if b >= st["shown"]:
            self._stop_fill()
            self._finish_fill()

    def _finish_fill(self) -> None:
        self._table.setSortingEnabled(True)
        self._table.resizeColumnsToContents()
        self._table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        self._table.horizontalHeader().setSectionResizeMode(3, QHeaderView.Stretch)
        self._table.horizontalHeader().setSectionResizeMode(8, QHeaderView.Stretch)

    def _fill_rows(self, a: int, b: int, reads: List[dict]) -> None:
        for row in range(a, b):
            r = reads[row]
            post = float(r.get("posterior") or 0)
            dmg = float(r.get("damage_score") or 0)
            status = r.get("status") or ""
            read_len = r.get("read_len") or 0

            color = _legible_ink(_read_color(post, dmg, status))     # W41a: bright green/blue on white was ~2.5:1

            n_alns = len(r.get("hits") or [])

            cell_specs = [
                (QTableWidgetItem, r.get("sample_id") or ""),
                (QTableWidgetItem, r.get("read_id") or ""),
                (_NumericItem, str(read_len)),
                (QTableWidgetItem, r.get("assigned_name") or r.get("assigned_taxid") or "?"),
                (QTableWidgetItem, str(r.get("assigned_taxid") or "")),
                (_NumericItem, f"{post:.3f}"),
                (_NumericItem, f"{dmg:.3f}" if dmg > 0 else "—"),
                (_NumericItem, str(n_alns)),
                (QTableWidgetItem, status),
            ]

            for col, (cls, text) in enumerate(cell_specs):
                item = cls(text)
                item.setFlags(Qt.ItemIsSelectable | Qt.ItemIsEnabled)
                item.setForeground(QBrush(color))
                item.setData(Qt.UserRole, r)
                self._table.setItem(row, col, item)

    def _on_row_selected(self) -> None:
        rows = self._table.selectedItems()
        if not rows:
            return
        read = rows[0].data(Qt.UserRole)
        if read is None:
            return
        self.read_selected.emit(read)
        html = _render_alignment_html(read)
        self._aln_view.setHtml(
            f"<html><body style='background:#0d1117; color:#e6edf3; "
            f"font-family:Consolas,monospace; font-size:9pt; white-space:pre-wrap;'>"
            f"{html}</body></html>"
        )

    def find_by_id(self, read_id: str) -> bool:
        """Search already-loaded reads (or, failing that, the DB directly) for
        an exact/partial read_id match and display it -- the non-interactive
        core of _find_read_by_id()'s search, factored out so a caller that
        already knows which read it wants (e.g. simulation_explorer's FP
        Explorer, jumping to a specific FP read) can reuse it without popping
        the "Find read by ID" input dialog. Returns True if a read was found
        and shown, False otherwise (no dialog is ever shown by this method).
        """
        query = (read_id or "").strip().lower()
        if not query:
            return False
        # First search among already-loaded reads
        for r in self._reads:
            if query in (r.get("read_id") or "").lower():
                self._show_read_in_view(r)
                return True
        # Fall back: query DB directly via SQL
        if self._db is None:
            return False
        try:
            rows = self._db.con.execute(
                "SELECT payload_json FROM read_assignment WHERE read_id LIKE ? LIMIT 50",
                (f"%{read_id.strip()}%",),
            ).fetchall()
        except Exception:
            return False
        if not rows:
            return False
        import json as _json
        found = [_json.loads(r[0]) for r in rows]
        # If multiple matches, show all in table; always focus the first one
        # so a jump-to-read caller always lands somewhere.
        if len(found) == 1:
            self._reads = found
            self._filtered = found
            self._populate_table()
        else:
            self._reads = found
            self._apply_filter("")
            self._count_label.setText(f"{len(found)} reads matching '{read_id}'")
        self._show_read_in_view(found[0])
        return True

    def _find_read_by_id(self) -> None:
        """Prompt for a read ID, then delegate to find_by_id()."""
        from qtpy.QtWidgets import QInputDialog, QMessageBox
        if self._db is None:
            QMessageBox.information(self, "No data", "Open a taxon in the alignment viewer first.")
            return
        read_id, ok = QInputDialog.getText(
            self, "Find read by ID", "Enter read ID (exact or partial):"
        )
        if not ok or not read_id.strip():
            return
        if not self.find_by_id(read_id):
            QMessageBox.information(self, "Not found", f"No reads matching '{read_id}' found in database.")

    def _show_read_in_view(self, read: dict) -> None:
        """Select and display a single read in the alignment view."""
        html = _render_alignment_html(read)
        self._aln_view.setHtml(
            f"<html><body style='background:#0d1117; color:#e6edf3; "
            f"font-family:Consolas,monospace; font-size:9pt; white-space:pre-wrap;'>"
            f"{html}</body></html>"
        )
        # Highlight in table if visible
        rid = read.get("read_id") or ""
        for row in range(self._table.rowCount()):
            item = self._table.item(row, 1)
            if item and item.text() == rid:
                self._table.selectRow(row)
                self._table.scrollToItem(item)
                break
        self.read_selected.emit(read)

    def _copy_fasta(self) -> None:
        rows = self._table.selectedItems()
        reads_to_copy = (
            [rows[0].data(Qt.UserRole)]
            if rows and rows[0].data(Qt.UserRole)
            else self._filtered
        )
        if not reads_to_copy:
            return
        lines: List[str] = []
        for r in reads_to_copy:
            rid = r.get("read_id") or "read"
            sid = r.get("sample_id") or ""
            taxid = r.get("assigned_taxid") or ""
            post = float(r.get("posterior") or 0)
            seq = r.get("read_sequence") or ""
            lines.append(
                f">{sid}|{rid}|taxid={taxid}|posterior={post:.4f}"
            )
            lines.append(seq or "N")
        QApplication.clipboard().setText("\n".join(lines))


# ─── Helper ───────────────────────────────────────────────────────────────────

def _legible_ink(color: QColor, minimum: float = 4.5) -> QColor:
    """``color`` darkened/lightened just enough to reach ``minimum``:1 against the table's base colour (per-item
    foreground colours bypass the style sheet, so theme_sync cannot fix them)."""
    try:
        from qtpy.QtWidgets import QApplication
        from .theme_sync import _legible
        base = QApplication.palette().base().color()
        return QColor(_legible(color.name(), base.name(), minimum))
    except Exception:
        return color


def _read_color(posterior: float, damage: float, status: str) -> QColor:
    # "phylo_isolated"/"low_read_support" removed: both are TAXON-level
    # concepts (relic_lca.py's summarize_assignments() sets them on
    # TaxonSummary.flags, computed from cumulative_hard_reads across a whole
    # taxon) -- neither is ever embedded in a per-READ ReadAssignment.status
    # string (grepped every status= assignment site in relic_lca.py), so this
    # branch could never fire; "phylo_isolated" additionally isn't a real
    # flag name anywhere in the codebase (same dead-flag pattern already
    # fixed in tree_graphics.py/main_window.py).
    if "conflicted" in status or "incongruent" in status or "chimeric" in status:
        return QColor("#f0883e")  # C_ORANGE
    from ..posterior_zones import HIGH_MIN, LOW_MIN   # W57: the one posterior scheme (was literal 0.9 / 0.5)
    if posterior >= HIGH_MIN and damage >= 0.1:
        return C_GREEN
    if posterior >= HIGH_MIN:
        return C_BLUE
    if posterior >= LOW_MIN:
        return C_YELLOW
    return C_DIM
