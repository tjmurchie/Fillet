"""AlignmentViewerPanel — pairwise BLAST alignment viewer for Fillet GUI."""
from __future__ import annotations

import json
from typing import Dict, List, Optional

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

from .main_window import C_TEXT, C_DIM, C_GREEN, C_BLUE, C_YELLOW
from .coverage_panel import _coverage_score

_LENGTH_SLIDER_MAX_DEFAULT = 150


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


def _render_length_histogram_html(reads: List[dict]) -> str:
    """Render a read-length histogram as an HTML vertical bar chart."""
    lengths = [int(r.get("read_len") or 0) for r in reads if r.get("read_len")]
    if not lengths:
        return "<span style='color:#8b949e; font-size:8pt;'>No length data</span>"

    # 7 bins: 0-29, 30-59, 60-89, 90-119, 120-149, 150-199, ≥200
    edges = [0, 30, 60, 90, 120, 150, 200]
    labels = ["0", "30", "60", "90", "120", "150", "≥200"]
    bins = [0] * len(edges)
    for ln in lengths:
        idx = len(edges) - 1
        for i, e in enumerate(edges):
            if ln < (edges[i + 1] if i + 1 < len(edges) else 10**9):
                idx = i
                break
        bins[idx] += 1

    max_count = max(bins) if bins else 1
    bar_max_h = 30   # px, height of tallest bar
    bar_w = 14       # px per bar
    col = "#4fc3f7"
    DIM = "#8b949e"

    # Build nested-table bars (outer row = vertical bars, inner table = space + bar)
    cells = []
    for i, count in enumerate(bins):
        bar_h = max(1, int(bar_max_h * count / max_count)) if count > 0 else 0
        space_h = bar_max_h - bar_h
        cells.append(
            f"<td style='width:{bar_w}px; padding:0 1px; vertical-align:bottom;'>"
            f"<table width='{bar_w}' cellpadding='0' cellspacing='0'>"
            f"<tr><td style='height:{space_h}px;'></td></tr>"
            f"<tr><td style='height:{bar_h}px; background:{col};'></td></tr>"
            f"</table></td>"
        )

    label_cells = "".join(
        f"<td style='text-align:center; font-size:6pt; color:{DIM}; padding:0 1px;'>{lbl}</td>"
        for lbl in labels
    )
    count_cells = "".join(
        f"<td style='text-align:center; font-size:6pt; color:{DIM}; padding:0 1px;'>{c}</td>"
        for c in bins
    )

    n = len(lengths)
    mean_len = sum(lengths) // n if n else 0
    return (
        f"<span style='font-size:8pt; color:{DIM};'>Lengths (n={n}, mean={mean_len}bp):</span>"
        f"<table cellpadding='0' cellspacing='0'>"
        f"<tr>{''.join(cells)}</tr>"
        f"<tr>{label_cells}</tr>"
        f"</table>"
    )


def _render_cutoff_survival_html(survival: Dict[str, int]) -> str:
    """Render TaxonSummary.length_cutoff_survival as an HTML bar chart.

    survival: {"<cutoff_bp>": reads_surviving_at_that_min_length}, as produced by
    relic_lca._fragment_length_stats(). Shows how fragile/robust the taxon's read
    support is to a stricter post-hoc minimum-length cutoff.
    """
    if not survival:
        return "<span style='color:#8b949e; font-size:8pt;'>No cutoff-survival data</span>"

    items = sorted(survival.items(), key=lambda kv: int(kv[0]))
    counts = [int(c) for _, c in items]
    labels = [str(k) for k, _ in items]
    max_count = max(counts) if counts else 1
    bar_max_h = 30
    bar_w = 20
    col = "#bc8cff"
    DIM = "#8b949e"

    cells = []
    for count in counts:
        bar_h = max(1, int(bar_max_h * count / max_count)) if max_count and count > 0 else 0
        space_h = bar_max_h - bar_h
        cells.append(
            f"<td style='width:{bar_w}px; padding:0 1px; vertical-align:bottom;'>"
            f"<table width='{bar_w}' cellpadding='0' cellspacing='0'>"
            f"<tr><td style='height:{space_h}px;'></td></tr>"
            f"<tr><td style='height:{bar_h}px; background:{col};'></td></tr>"
            f"</table></td>"
        )
    label_cells = "".join(
        f"<td style='text-align:center; font-size:6pt; color:{DIM}; padding:0 1px;'>{lbl}</td>"
        for lbl in labels
    )
    count_cells = "".join(
        f"<td style='text-align:center; font-size:6pt; color:{DIM}; padding:0 1px;'>{c}</td>"
        for c in counts
    )
    return (
        f"<span style='font-size:8pt; color:{DIM};'>Reads surviving at min-length cutoff (bp):</span>"
        f"<table cellpadding='0' cellspacing='0'>"
        f"<tr>{''.join(cells)}</tr>"
        f"<tr>{count_cells}</tr>"
        f"<tr>{label_cells}</tr>"
        f"</table>"
    )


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

    def __init__(self, db_path: str, taxids: List[str], selected_samples: Optional[List[str]]):
        super().__init__()
        self._db_path = db_path
        self._taxids = taxids
        self._selected = selected_samples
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
                reads = db.reads(self._taxids, sample=sample_arg, limit=_READ_CAP, descendants=True)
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
        # Fragment-length preview state: taxon-level metrics arrive independently of
        # (and faster than) the per-read table load, so they're tracked separately.
        self._taxon_metrics: dict = {}
        self._min_len_cutoff: int = 0

        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)

        # ── Top controls bar ─────────────────────────────────────────────────
        ctrl = QHBoxLayout()
        ctrl.setSpacing(8)

        self._count_label = QLabel("No reads loaded")
        self._count_label.setStyleSheet(f"color: {C_DIM.name()};")
        self._count_label.setToolTip(
            "Number of reads shown / total loaded for this taxon.\n"
            "The table is capped at 10,000 rows; use filters to narrow results."
        )
        ctrl.addWidget(self._count_label)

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

        # Bottom-most: fragment-length preview (histogram, live min-length slider,
        # cutoff-survival curve). Independent of the read-id/damage filters above —
        # it always summarises this taxon's full loaded read set.
        length_section = QWidget()
        len_lay = QVBoxLayout(length_section)
        len_lay.setContentsMargins(2, 2, 2, 2)
        len_lay.setSpacing(2)

        len_hdr = QHBoxLayout()
        self._len_title = QLabel("Fragment length")
        self._len_title.setStyleSheet(f"color: {C_DIM.name()}; font-style: italic; font-size: 8pt;")
        len_hdr.addWidget(self._len_title)
        self._short_frag_lbl = QLabel("")
        self._short_frag_lbl.setStyleSheet("color: #c8a010; font-size: 8pt; font-weight: bold;")
        self._short_frag_lbl.setToolTip(
            "short_fragment_only: >=90% of this taxon's direct reads fall in the "
            "24-30bp band — the least-resolvable length range. Informational only; "
            "does not affect confidence_tier or composite_authenticity."
        )
        self._short_frag_lbl.hide()
        len_hdr.addWidget(self._short_frag_lbl)
        len_hdr.addStretch()
        len_lay.addLayout(len_hdr)

        slider_row = QHBoxLayout()
        slider_lbl = QLabel("Min length cutoff:")
        slider_lbl.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
        slider_row.addWidget(slider_lbl)
        self._len_slider = QSlider(Qt.Horizontal)
        self._len_slider.setRange(0, _LENGTH_SLIDER_MAX_DEFAULT)
        self._len_slider.setValue(0)
        self._len_slider.setEnabled(False)
        self._len_slider.setFixedWidth(220)
        self._len_slider.setToolTip(
            "Client-side preview only: re-filters the reads already loaded for this "
            "taxon by read_len and recomputes survivor count and mean breadth.\n"
            "Does not re-run alignment, LCA, or touch the underlying database."
        )
        self._len_slider.valueChanged.connect(self._on_length_slider_changed)
        slider_row.addWidget(self._len_slider)
        self._len_stats_lbl = QLabel("")
        self._len_stats_lbl.setStyleSheet(f"color: {C_TEXT.name()}; font-size: 8pt;")
        slider_row.addWidget(self._len_stats_lbl)
        slider_row.addStretch()
        len_lay.addLayout(slider_row)

        charts_row = QHBoxLayout()
        self._len_hist_lbl = QLabel("")
        self._len_hist_lbl.setTextFormat(Qt.RichText)
        charts_row.addWidget(self._len_hist_lbl)
        self._len_survival_lbl = QLabel("")
        self._len_survival_lbl.setTextFormat(Qt.RichText)
        charts_row.addWidget(self._len_survival_lbl)
        charts_row.addStretch()
        len_lay.addLayout(charts_row)

        splitter.addWidget(length_section)
        splitter.setSizes([300, 200, 110])

    # ─── Public API ───────────────────────────────────────────────────────────

    def load_reads(
        self,
        taxids: List[str],
        taxon_name: str,
        db,
        selected_samples: Optional[List[str]] = None,
    ) -> None:
        """Load reads asynchronously; populate table on completion."""
        self._db = db
        self._taxon_name = taxon_name
        self._count_label.setText("Loading…")
        self._table.setRowCount(0)
        self._aln_view.clear()
        self._reads = []
        self._filtered = []

        # Cancel any running thread: interrupt() aborts its in-flight SQL query
        # right now (requestInterruption() alone is never polled by db.reads(),
        # so the old query would otherwise keep running to completion in the
        # background even after a newer selection's load has already started).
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

        thread = QThread(self)
        worker = _LoadWorker(db.path, taxids, selected_samples)
        worker.moveToThread(thread)
        thread.started.connect(worker.run)
        worker.finished.connect(self._on_loaded)
        worker.error.connect(self._on_load_error)
        worker.progress.connect(self.progress)
        worker.finished.connect(thread.quit)
        worker.error.connect(thread.quit)
        thread.finished.connect(self._clear_thread)
        thread.finished.connect(worker.deleteLater)
        thread.finished.connect(thread.deleteLater)
        self._thread = thread
        self._worker = worker
        thread.start()

    def _clear_thread(self) -> None:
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
        """Update the taxon-level fragment-length summary (median/min/max, cutoff-survival
        curve, short_fragment_only) from the node's precomputed metrics.

        Called on every tree selection change — cheap, no DB access — independent of
        (and typically arrives before) the per-read table load triggered by load_reads().
        """
        self._taxon_metrics = dict(metrics or {})
        self._short_frag_lbl.setVisible(bool(self._taxon_metrics.get("short_fragment_only")))
        self._short_frag_lbl.setText(
            "⚑ short_fragment_only (≥90% of reads 24–30bp)"
            if self._taxon_metrics.get("short_fragment_only") else ""
        )
        median = self._taxon_metrics.get("median_frag_len")
        lo = self._taxon_metrics.get("min_frag_len")
        hi = self._taxon_metrics.get("max_frag_len")
        if median:
            self._len_title.setText(
                f"Fragment length  (median {float(median):.0f}bp, range {int(lo or 0)}-{int(hi or 0)}bp)"
            )
        else:
            self._len_title.setText("Fragment length")
        survival_raw = self._taxon_metrics.get("length_cutoff_survival") or "{}"
        try:
            survival = json.loads(survival_raw) if isinstance(survival_raw, str) else dict(survival_raw)
        except (ValueError, TypeError):
            survival = {}
        self._len_survival_lbl.setText(_render_cutoff_survival_html(survival))

    def clear(self) -> None:
        """Clear all data and show placeholder state."""
        try:
            if self._thread is not None and self._thread.isRunning():
                self._thread.quit()
                self._thread.wait(1000)
        except RuntimeError:
            pass
        self._thread = None
        self._worker = None
        self._reads = []
        self._filtered = []
        self._taxon_name = ""
        self._min_damage_filter = 0.0
        self._total_fetched = 0
        self._taxon_metrics = {}
        self._min_len_cutoff = 0
        self._table.setRowCount(0)
        self._aln_view.clear()
        self._count_label.setText("No reads loaded")
        self._filter_edit.clear()
        self._dmg_spin.setValue(0.0)
        self._len_slider.blockSignals(True)
        self._len_slider.setValue(0)
        self._len_slider.setRange(0, _LENGTH_SLIDER_MAX_DEFAULT)
        self._len_slider.setEnabled(False)
        self._len_slider.blockSignals(False)
        self._len_stats_lbl.setText("")
        self._len_hist_lbl.setText("")
        self._len_survival_lbl.setText("")
        self._len_title.setText("Fragment length")
        self._short_frag_lbl.hide()

    # ─── Slots ────────────────────────────────────────────────────────────────

    def _on_loaded(self, reads: List[dict], total_fetched: int) -> None:
        reads.sort(key=lambda r: float(r.get("posterior") or 0), reverse=True)
        self._reads = reads
        self._total_fetched = total_fetched
        self._apply_filter(self._filter_edit.text())
        lens = [int(r.get("read_len") or 0) for r in reads if r.get("read_len")]
        slider_max = max(_LENGTH_SLIDER_MAX_DEFAULT, max(lens)) if lens else _LENGTH_SLIDER_MAX_DEFAULT
        self._len_slider.blockSignals(True)
        self._len_slider.setRange(0, slider_max)
        self._len_slider.setValue(0)
        self._len_slider.blockSignals(False)
        self._len_slider.setEnabled(bool(reads))
        self._min_len_cutoff = 0
        self._update_length_preview()
        self.load_finished.emit()

    def _on_length_slider_changed(self, value: int) -> None:
        self._min_len_cutoff = value
        self._update_length_preview()

    def _update_length_preview(self) -> None:
        """Client-side-only recompute of survivor count/pct and mean breadth from the
        reads already loaded for this taxon, filtered by the slider's min-length cutoff.

        Never re-queries the database, re-runs alignment, or touches LCA/scoring —
        pure re-filtering of read_len (and, for breadth, best_subject_id/sstart/send/slen)
        values already sitting in self._reads.
        """
        total = len(self._reads)
        threshold = self._min_len_cutoff
        kept = [r for r in self._reads if int(r.get("read_len") or 0) >= threshold]
        self._len_hist_lbl.setText(_render_length_histogram_html(kept))

        if total == 0:
            self._len_stats_lbl.setText("")
            return

        subjects: Dict[str, dict] = {}
        for r in kept:
            sid = r.get("best_subject_id") or ""
            a, b = r.get("best_sstart"), r.get("best_send")
            if not sid or not a or not b:
                continue
            subj = subjects.setdefault(sid, {"slen": r.get("best_slen") or 0, "intervals": []})
            subj["intervals"].append({"a": min(a, b), "b": max(a, b)})
        _, mean_breadth, _ = _coverage_score(list(subjects.values())) if subjects else (0.0, 0.0, 0.0)

        n_kept = len(kept)
        pct = 100.0 * n_kept / total
        breadth_note = f"  ·  mean breadth {mean_breadth:.3f}" if subjects else ""
        self._len_stats_lbl.setText(
            f"{n_kept:,} / {total:,} reads survive ({pct:.0f}%){breadth_note}"
        )

    def _on_load_error(self, msg: str) -> None:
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

    def _populate_table(self) -> None:
        reads = self._filtered
        name = self._taxon_name or "selected taxon"
        n = len(reads)
        total = len(self._reads)
        cap_suffix = f" — cap {_READ_CAP}" if self._total_fetched >= _READ_CAP else ""
        if n == total:
            self._count_label.setText(
                f"{n} read{'s' if n != 1 else ''} for {name} (descendants incl.{cap_suffix})"
            )
        else:
            self._count_label.setText(
                f"{n} of {total} read{'s' if total != 1 else ''} for {name} (filtered{cap_suffix})"
            )

        self._table.setSortingEnabled(False)
        self._table.setRowCount(n)

        for row, r in enumerate(reads):
            post = float(r.get("posterior") or 0)
            dmg = float(r.get("damage_score") or 0)
            status = r.get("status") or ""
            read_len = r.get("read_len") or 0

            color = _read_color(post, dmg, status)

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

        self._table.setSortingEnabled(True)
        self._table.resizeColumnsToContents()
        self._table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        self._table.horizontalHeader().setSectionResizeMode(3, QHeaderView.Stretch)
        self._table.horizontalHeader().setSectionResizeMode(8, QHeaderView.Stretch)
        self._aln_view.clear()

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
            f"font-family:Consolas,monospace; font-size:9pt; white-space:pre;'>"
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
            f"font-family:Consolas,monospace; font-size:9pt; white-space:pre;'>"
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
    if posterior >= 0.9 and damage >= 0.1:
        return C_GREEN
    if posterior >= 0.9:
        return C_BLUE
    if posterior >= 0.5:
        return C_YELLOW
    return C_DIM
