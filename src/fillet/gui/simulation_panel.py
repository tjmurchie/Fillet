"""Fillet Simulation breakdown panel — per-simulated-taxon FP-proneness table.

Provides the "Simulation" tab inside AnalysisPanel: every taxon that had at
least one ART/gargammel-simulated read graded against ground truth (fillet
score-simulation / --simulation), aggregated across samples unless filtered
to one. The direct "which organisms are most FP-prone" view for a run.

Requires a .fillet db_path; calls ViewerDB.simulation_summary() on demand.
"""
from __future__ import annotations

import html as _html
from typing import Dict, List, Optional

from qtpy.QtWidgets import (
    QWidget, QHBoxLayout, QVBoxLayout, QLabel, QPushButton, QComboBox,
    QTableWidget, QTableWidgetItem, QHeaderView, QSizePolicy, QFileDialog, QApplication,
    QTextEdit,
)
from qtpy.QtCore import Qt, QThread, Signal, QSize
from qtpy.QtGui import QColor, QPalette

from .explainer_widgets import ExplainerButton


def fit_button_width(btn, extra: int = 26) -> None:
    """Never clip a push-button's text: minimum width = the text at the current font + padding (replaces setFixedWidth)."""
    btn.setMinimumWidth(btn.fontMetrics().horizontalAdvance(btn.text()) + extra)
    btn.setSizePolicy(QSizePolicy.Minimum, btn.sizePolicy().verticalPolicy())


def fit_header_widths(table, widths=None, extra: int = 22) -> None:
    """Column widths = max(requested width, the header text at the current font + padding), so no header is elided.
    *widths*: optional {column: requested width}; sections stay user-resizable."""
    hdr = table.horizontalHeader()
    fm = hdr.fontMetrics()
    for col in range(table.columnCount()):
        item = table.horizontalHeaderItem(col)
        text = item.text() if item is not None else ""
        need = fm.horizontalAdvance(text) + extra
        want = (widths or {}).get(col, table.columnWidth(col))
        table.setColumnWidth(col, max(int(want), need))


class _NumericItem(QTableWidgetItem):
    """QTableWidgetItem that sorts numerically using UserRole value."""

    def __lt__(self, other: QTableWidgetItem) -> bool:
        try:
            return float(self.data(Qt.UserRole) or 0) < float(other.data(Qt.UserRole) or 0)
        except (ValueError, TypeError):
            return super().__lt__(other)


# Columns: (header, key into simulation_summary()'s per-taxon dict, width)
_COLUMNS = [
    ("Taxon",         "name",             200),
    ("Simulated",     "n_simulated",       80),
    ("TP exact",      "n_TP_exact",        70),
    ("TP conserv.",   "n_TP_conservative", 75),
    ("pTP",           "n_pTP",             55),
    ("Near TP",       "n_near_TP",         70),
    ("TN",            "n_TN",              55),
    ("FP moderate",   "n_FP_moderate",     90),
    ("FP severe",     "n_FP_severe",       80),
    ("FP mod-species",   "n_FP_moderate_species",   95),
    ("FP mod-ancestral", "n_FP_moderate_ancestral", 100),
    ("FP sev-species",   "n_FP_severe_species",     90),
    ("FP sev-ancestral", "n_FP_severe_ancestral",   95),
    ("Unclassified",  "n_unclassified",    90),
    ("Recall",        "recall",            70),
    ("Divergence",    "divergence",        80),
    ("Mean TAS",      "mean_tas",          80),
]
_FLOAT_KEYS = {"recall", "divergence", "mean_tas"}

# Header tooltips for every column -- "Recall" in particular invites a
# misreading (it only measures whether a read got ANY confident call at all --
# a row can show recall=1.0 with every single call dead wrong; see Mean TAS/
# Divergence for whether the calls were actually correct).
_COLUMN_TOOLTIPS = {
    "Taxon": "The TRUE (simulated ground-truth) taxon name -- not necessarily "
             "what RELIC-LCA actually called reads as.",
    "Simulated": "Total reads simulated for this true taxon across all samples.",
    "TP exact": "Reads correctly classified to the exact true species.",
    "TP conserv.": "Reads correctly classified, but conservatively stopped at "
                   "the parent species (true taxon is below species rank).",
    "pTP": "Partial true positive: a correct but coarser ancestor call "
           "(e.g. correct genus/family, not species).",
    "Near TP": "Genus-level near miss: a sister species or subspecies in the right genus, OR a correct call that "
               "stopped at the genus (or species group), short of the true species.",
    "TN": "True negatives: PCR-duplicate reads correctly recognized as "
          "duplicates and excluded, not scored as a classification call.",
    "FP moderate": "False positives that are off-lineage but stay within the "
                   "same order/class as the true taxon.",
    "FP severe": "False positives that are genuinely wrong -- a different "
                 "phylum/kingdom from the true taxon.",
    "FP mod-species": "Of FP moderate: the call itself is a specific organism claim "
                       "(species/genus-rank) -- a real, actionable wrong claim someone "
                       "could misread ecologically.",
    "FP mod-ancestral": "Of FP moderate: the call itself is vague (family-rank-or-broader, "
                         "no specific organism named) -- mild, since no one could misread "
                         "this ecologically even though it's technically wrong.",
    "FP sev-species": "Of FP severe: the call itself is a specific organism claim "
                       "(species/genus-rank) and very taxonomically distant -- the highest-risk "
                       "category for a misleading ecological interpretation.",
    "FP sev-ancestral": "Of FP severe: the call itself is vague (family-rank-or-broader) "
                         "despite being taxonomically distant -- still mild in practice, since "
                         "the call never claimed a specific organism.",
    "Unclassified": "Reads that never received any confident call at all "
                     "(false negatives).",
    "Recall": (
        "Fraction of this taxon's aligned (eligible) reads that received ANY classification "
        "call, rather than going unclassified. Does NOT mean the calls were correct "
        "-- a taxon can show Recall = 1.0 while every call is FP severe. "
        "See Divergence / Mean TAS for correctness."
    ),
    "Divergence": "Read-count-weighted mean taxonomic distance between this "
                  "taxon's true lineage and its LCA call (0 = exact match, "
                  "higher = a more taxonomically distant wrong call).",
    "Mean TAS": "Taxonomic Accuracy Score: mean of (lineage recall − lineage "
                "divergence) per read for this taxon. Unlike Recall, an "
                "incorrect call actively lowers this score -- the correctness metric.",
}


def aggregate_simulation_summary(summary: Dict[str, Dict[str, object]]) -> Dict[str, float]:
    """Run-level rollup across every simulated taxon: total read counts plus
    n_simulated-weighted recall/divergence/mean_tas. Shared by
    SimulationSummaryPanel's dock text and the Simulation Explorer's
    Scorecard (Item 7 Stage A) so both report identical numbers from one
    formula, not two hand-copied ones that could silently drift apart."""
    n_taxa = len(summary)
    total_sim = sum(int(d.get("n_simulated") or 0) for d in summary.values())
    total_TN = sum(int(d.get("n_TN") or 0) for d in summary.values())
    total_fp = sum(
        int(d.get("n_FP_moderate") or 0) + int(d.get("n_FP_severe") or 0)
        for d in summary.values()
    )
    total_unclass = sum(int(d.get("n_unclassified") or 0) for d in summary.values())
    eligible = total_sim - total_TN
    overall_recall = (eligible - total_unclass) / eligible if eligible > 0 else 0.0
    # Per-taxon recall/divergence/mean_tas are already counted-aggregated across
    # samples (ViewerDB.simulation_summary()), each normalized by THAT taxon's own
    # eligible count (n_simulated - n_TN) -- see simulation.py's summarize_by_true_taxon().
    # Rolling them up must weight/divide by each taxon's eligible count too, not raw
    # n_simulated/total_sim: a taxon with an unusually high duplicate rate (e.g. 92.5%
    # TN observed for Urocitellus parryii in the "up" scenario, vs 14-19% for others)
    # would otherwise be weighted by its full read count while its own mean_tas was
    # computed over a much smaller eligible pool, distorting the aggregate whenever
    # TN rates differ across taxa (found 2026-08-30, Tyler).
    tas_weighted = sum(
        float(d.get("mean_tas") or 0) * (int(d.get("n_simulated") or 0) - int(d.get("n_TN") or 0))
        for d in summary.values()
    )
    div_weighted = sum(
        float(d.get("divergence") or 0) * (int(d.get("n_simulated") or 0) - int(d.get("n_TN") or 0))
        for d in summary.values()
    )
    mean_tas = tas_weighted / eligible if eligible > 0 else 0.0
    mean_div = div_weighted / eligible if eligible > 0 else 0.0
    # SI2: never-aligned reads (a read with no alignment never reaches the assignment table, so the figures above
    # cover ALIGNED, eligible reads only). Present only for files scored with the query FASTA/FASTQ (n_input_reads > 0).
    with_input = [d for d in summary.values() if int(d.get("n_input_reads") or 0) > 0]
    n_input = sum(int(d.get("n_input_reads") or 0) for d in with_input)
    n_never = sum(int(d.get("n_never_aligned") or 0) for d in with_input)
    recall_of_input = (sum(float(d.get("recall_of_input") or 0) * int(d.get("n_input_reads") or 0) for d in with_input)
                       / n_input) if n_input > 0 else 0.0
    tas_of_input = (sum(float(d.get("mean_tas_of_input") or 0) * int(d.get("n_input_reads") or 0) for d in with_input)
                    / n_input) if n_input > 0 else 0.0
    return {
        "n_taxa": n_taxa, "total_sim": total_sim, "total_TN": total_TN, "total_fp": total_fp,
        "total_unclass": total_unclass, "overall_recall": overall_recall,
        "mean_tas": mean_tas, "mean_div": mean_div,
        # SI1: mean LINEAGE recall (shared lineage depth / true depth) = mean TAS + mean divergence, because the TAS of
        # a read is its lineage recall minus its divergence. This, not the classification rate above, is what the
        # "TAS = recall - divergence" contours of the Scorecard assume.
        "mean_recall": max(0.0, min(1.0, mean_tas + mean_div)),
        "n_eligible": eligible, "n_input": n_input, "n_never_aligned": n_never, "has_input": n_input > 0,
        "recall_of_input": recall_of_input, "mean_tas_of_input": tas_of_input,
    }


def _never_aligned_rows(agg: Dict[str, float], row_fn) -> str:
    """SI2: the dock rows for reads that never aligned (empty string when the file has no input-read counts)."""
    if not agg.get("has_input"):
        return ""
    n_in, n_never = int(agg["n_input"]), int(agg["n_never_aligned"])
    pct = 100.0 * n_never / n_in if n_in else 0.0
    return (
        row_fn("Never aligned", f"{n_never:,} ({pct:.1f}%)",
               f"Of {n_in:,} input reads, this many produced no alignment at all, so they are NOT in the figures above "
               "(those cover aligned, eligible reads only).")
        + row_fn("Classification rate of input", f"{agg['recall_of_input']:.3f}",
                 "Like Classification rate, but over ALL input reads: never-aligned reads count as unclassified.")
        + row_fn("TAS of input", f"{agg['mean_tas_of_input']:.3f}",
                 "Like Mean TAS, but over ALL input reads: never-aligned reads count as TAS 0 (lost).")
    )


def lineage_recall_of(row: Dict[str, object]) -> float:
    """Mean lineage recall of one per-taxon summary row: mean_tas + divergence (TAS = lineage recall - divergence),
    clamped to [0, 1]. Unlike the ``recall`` field (the classification rate) this is the x quantity of the TAS contours."""
    try:
        return max(0.0, min(1.0, float(row.get("mean_tas") or 0) + float(row.get("divergence") or 0)))
    except (TypeError, ValueError):
        return 0.0


class _LoadWorker(QThread):
    finished = Signal(dict, dict, str)  # {taxid: row-dict}, metadata dict, error message

    def __init__(self, db_path: str, sample_id: Optional[str]):
        super().__init__()
        self._db_path = db_path
        self._sample_id = sample_id

    def run(self) -> None:
        try:
            from fillet.viewer_sqlite import ViewerDB
            db = ViewerDB(self._db_path)
            summary = db.simulation_summary(sample_id=self._sample_id)
            metadata = db.simulation_metadata()  # Phase F -- run-level, not sample-scoped
            self.finished.emit(summary, metadata, "")
        except Exception as exc:
            self.finished.emit({}, {}, str(exc))


class SimulationBreakdownPanel(QWidget):
    """"Simulation" analysis tab: per-true-taxon severity-category breakdown."""

    # See AssemblyPanel's identical pair -- lets MainWindow drive the shared
    # status-bar loading indicator alongside this panel's own inline label.
    load_started = Signal()
    load_finished = Signal()
    # Emitted when a row is clicked (taxid) -- lets the Simulation Explorer
    # window (Item 7 Stage A) reuse this table as its "Per-Taxon" tab and
    # cross-link row selection to the main tree.
    taxon_selected = Signal(str)
    # Emitted when "Open Explorer" is clicked -- MainWindow owns the actual
    # SimulationExplorerWindow instance, this panel just requests it opens.
    explorer_requested = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._db_path: str = ""
        self._samples: List[str] = []
        self._summary: Dict[str, Dict[str, object]] = {}
        self._worker: Optional[_LoadWorker] = None
        # Keeps strong refs to in-flight workers so a reentrant _refresh()
        # call -- e.g. a queued Refresh/sample-combo signal landing during
        # this method's own QApplication.processEvents() call, before THIS
        # call has assigned self._worker to its own new worker -- can't
        # silently orphan the other dispatch's worker by overwriting
        # self._worker while it's still actually running. Without this,
        # Python drops the only reference to the orphaned worker and Qt
        # aborts with "QThread: Destroyed while thread is still running" the
        # moment it's garbage collected (same bug class as assembly_panel's
        # _LoadWorker/_workers).
        self._workers: List[_LoadWorker] = []
        self._build_ui()
        self.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Preferred)

    def sizeHint(self):
        return QSize(340, 400)

    def minimumSizeHint(self):
        return QSize(200, 160)

    # ── Public API ────────────────────────────────────────────────────────────

    def set_db_path(self, db_path: str) -> None:
        self._db_path = db_path
        self._refresh()

    def set_data(self, tree_data, samples: List[str], sample_colors: Dict[str, QColor],
                 active_samples=None) -> None:
        self._samples = list(samples)
        self._sample_combo.clear()
        self._sample_combo.addItem("All samples")
        for s in self._samples:
            self._sample_combo.addItem(s)
        if self._db_path:
            self._refresh()

    # ── UI construction ───────────────────────────────────────────────────────

    def _build_ui(self) -> None:
        lay = QVBoxLayout(self)
        lay.setContentsMargins(8, 8, 8, 8)
        lay.setSpacing(6)

        filter_row = QHBoxLayout()
        filter_row.setSpacing(6)
        filter_row.addWidget(QLabel("Sample:"))
        self._sample_combo = QComboBox()
        self._sample_combo.addItem("All samples")
        self._sample_combo.setMinimumWidth(140)
        self._sample_combo.currentIndexChanged.connect(self._refresh)
        filter_row.addWidget(self._sample_combo)

        self._refresh_btn = QPushButton("Refresh")
        fit_button_width(self._refresh_btn)
        self._refresh_btn.clicked.connect(self._refresh)
        filter_row.addWidget(self._refresh_btn)
        filter_row.addStretch()

        self._export_btn = QPushButton("Export TSV")
        fit_button_width(self._export_btn)
        self._export_btn.clicked.connect(self._export_tsv)
        filter_row.addWidget(self._export_btn)

        self._explorer_btn = QPushButton("Open Explorer")
        fit_button_width(self._explorer_btn)
        self._explorer_btn.setToolTip(
            "Open the Simulation Explorer -- run-level scorecard figures "
            "(recall/divergence, TAS distribution, read fate) plus this same "
            "per-taxon table, cross-linked to the main tree."
        )
        self._explorer_btn.clicked.connect(self.explorer_requested.emit)
        filter_row.addWidget(self._explorer_btn)
        filter_row.addWidget(ExplainerButton("sim.per_taxon"))
        lay.addLayout(filter_row)

        self._status_lbl = QLabel("")
        self._status_lbl.setStyleSheet("color: #7890a0;")
        lay.addWidget(self._status_lbl)

        self._table = QTableWidget()
        self._table.setColumnCount(len(_COLUMNS))
        self._table.setHorizontalHeaderLabels([c[0] for c in _COLUMNS])
        for col, (header, _, _) in enumerate(_COLUMNS):
            tip = _COLUMN_TOOLTIPS.get(header)
            if tip:
                item = self._table.horizontalHeaderItem(col)
                if item is not None:
                    item.setToolTip(tip)
        self._table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self._table.horizontalHeader().setStretchLastSection(True)
        self._table.setSelectionBehavior(QTableWidget.SelectRows)
        self._table.setEditTriggers(QTableWidget.NoEditTriggers)
        self._table.setAlternatingRowColors(True)
        self._table.setSortingEnabled(True)
        self._table.verticalHeader().setVisible(False)
        self._table.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Expanding)
        for col, (_, _, width) in enumerate(_COLUMNS):
            self._table.setColumnWidth(col, width)
        fit_header_widths(self._table)      # no clipped column headers at larger fonts
        self._table.cellClicked.connect(self._on_cell_clicked)
        lay.addWidget(self._table)

        self._placeholder = QLabel(
            "No simulation data in this run.\nUse --simulation or fillet score-simulation."
        )
        self._placeholder.setAlignment(Qt.AlignCenter)
        self._placeholder.setStyleSheet("color: #666; font-size: 13px;")
        lay.addWidget(self._placeholder)
        self._placeholder.hide()

    # ── Data loading ──────────────────────────────────────────────────────────

    def _refresh(self) -> None:
        if not self._db_path:
            return
        if self._worker and self._worker.isRunning():
            return

        sample_text = self._sample_combo.currentText()
        sample_id = None if sample_text in ("", "All samples") else sample_text

        self._status_lbl.setText("Loading…")
        self._refresh_btn.setEnabled(False)
        self.load_started.emit()
        QApplication.processEvents()

        worker = _LoadWorker(self._db_path, sample_id)
        self._worker = worker
        self._workers.append(worker)
        worker.finished.connect(
            lambda summary, metadata, error, _worker=worker:
                self._on_loaded(summary, metadata, error, _worker)
        )
        worker.start()

    def _on_loaded(self, summary: dict, metadata: dict, error: str,
                   worker: Optional["_LoadWorker"] = None) -> None:
        if worker is not None and worker in self._workers:
            self._workers.remove(worker)
        self._refresh_btn.setEnabled(True)
        self.load_finished.emit()
        if error:
            self._status_lbl.setText(f"Error: {error}")
            return
        self._summary = summary
        self._populate_table(summary)
        count = len(summary)
        self._status_lbl.setText(f"{count} simulated taxon{'a' if count != 1 else ''}")

    def _populate_table(self, summary: Dict[str, Dict[str, object]]) -> None:
        self._table.setSortingEnabled(False)
        self._table.setRowCount(0)

        # Default sort: most FP-prone (moderate+severe) first.
        rows = sorted(
            summary.items(),
            key=lambda kv: -(
                int(kv[1].get("n_FP_moderate") or 0) + int(kv[1].get("n_FP_severe") or 0)
            ),
        )
        if not rows:
            self._table.hide()
            self._placeholder.show()
            return
        self._placeholder.hide()
        self._table.show()
        self._table.setRowCount(len(rows))

        for row, (taxid, d) in enumerate(rows):
            for col, (_, key, _) in enumerate(_COLUMNS):
                val = d.get(key)
                if key == "name":
                    item = QTableWidgetItem(str(val or taxid))
                    item.setTextAlignment(Qt.AlignLeft | Qt.AlignVCenter)
                    item.setData(Qt.UserRole + 1, taxid)
                elif key in _FLOAT_KEYS:
                    fval = float(val or 0)
                    item = _NumericItem(f"{fval:.3f}")
                    item.setData(Qt.UserRole, fval)
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                else:
                    ival = int(val or 0)
                    item = _NumericItem(f"{ival:,}")
                    item.setData(Qt.UserRole, ival)
                    item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self._table.setItem(row, col, item)

        self._table.setSortingEnabled(True)

    def _on_cell_clicked(self, row: int, _col: int) -> None:
        name_col = [i for i, (_, key, _) in enumerate(_COLUMNS) if key == "name"][0]
        item = self._table.item(row, name_col)
        if item is None:
            return
        taxid = item.data(Qt.UserRole + 1)
        if taxid:
            self.taxon_selected.emit(str(taxid))

    # ── Export ────────────────────────────────────────────────────────────────

    def _export_tsv(self) -> None:
        if not self._summary:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Simulation Breakdown", "simulation_breakdown.tsv",
            "Tab-separated (*.tsv);;All files (*)"
        )
        if not path:
            return
        try:
            headers = [c[0] for c in _COLUMNS]
            keys = [c[1] for c in _COLUMNS]
            lines = ["\t".join(headers)]
            for taxid, d in self._summary.items():
                vals = []
                for k in keys:
                    v = d.get(k)
                    if k == "name":
                        vals.append(str(v or taxid))
                    elif k in _FLOAT_KEYS:
                        vals.append(f"{float(v or 0):.4f}")
                    else:
                        vals.append(str(int(v or 0)))
                lines.append("\t".join(vals))
            with open(path, "w") as fh:
                fh.write("\n".join(lines) + "\n")
        except Exception as exc:
            from qtpy.QtWidgets import QMessageBox
            QMessageBox.warning(self, "Export failed", str(exc))


class SimulationSummaryPanel(QWidget):
    """Small dedicated dock panel: run-level simulation summary (simulated
    taxa/reads, TN count, FP burden, classification rate/divergence/mean TAS)
    aggregated across every simulated taxon in the loaded run. Mirrors
    ColorLegendPanel's structure (title label + read-only QTextEdit)."""

    # See AssemblyPanel's identical pair -- lets MainWindow drive the shared
    # status-bar loading indicator. This dock previously showed NO interim
    # state at all while its worker ran -- "No simulation data in this run"
    # (the empty-result text) would flash briefly even on files that DO have
    # simulation data, just not loaded yet (2026-07-23).
    load_started = Signal()
    load_finished = Signal()
    # See SimulationBreakdownPanel's identical signal.
    explorer_requested = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._db_path: str = ""
        self._worker: Optional[_LoadWorker] = None
        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(4)
        hdr = QHBoxLayout()
        lbl = QLabel("Simulation Summary")
        lbl.setStyleSheet("font-weight: bold; font-size: 9pt;")
        hdr.addWidget(lbl)
        hdr.addWidget(ExplainerButton("sim.summary"))
        hdr.addStretch()
        self._explorer_btn = QPushButton("Explorer…")
        self._explorer_btn.setFixedHeight(20)
        self._explorer_btn.setToolTip(
            "Open the Simulation Explorer: scorecard, per-taxon table, FP explorer, severity bands and "
            "cross-scenario comparison, linked to the tree."
        )
        self._explorer_btn.clicked.connect(self.explorer_requested.emit)
        hdr.addWidget(self._explorer_btn)
        layout.addLayout(hdr)
        self._text = QTextEdit()
        self._text.setReadOnly(True)
        self._text.setMinimumWidth(160)
        layout.addWidget(self._text)
        self._render({})

    def set_db_path(self, db_path: str) -> None:
        self._db_path = db_path
        if not db_path:
            self._render({})
            return
        if self._worker and self._worker.isRunning():
            return
        self._text.setHtml('<div style="color:#7890a0; font-style:italic;">Loading…</div>')
        self.load_started.emit()
        self._worker = _LoadWorker(db_path, None)  # sample_id=None: always the whole-run aggregate

        def _on_loaded(summary, metadata, error):
            self.load_finished.emit()
            self._render(summary if not error else {}, metadata if not error else {})

        self._worker.finished.connect(_on_loaded)
        self._worker.start()

    def _render(self, summary: Dict[str, Dict[str, object]],
                metadata: Optional[Dict[str, str]] = None) -> None:
        if not summary:
            self._text.setHtml('<div style="color:#7890a0;">No simulation data in this run.</div>')
            return
        agg = aggregate_simulation_summary(summary)
        n_taxa, total_sim, total_TN, total_fp, total_unclass = (
            agg["n_taxa"], agg["total_sim"], agg["total_TN"], agg["total_fp"], agg["total_unclass"],
        )
        overall_recall, mean_tas, mean_div = agg["overall_recall"], agg["mean_tas"], agg["mean_div"]

        _pal = self._text.palette()
        _fg = _pal.color(QPalette.Text).name()           # follows the active theme (was a fixed light colour)
        _dim = _pal.color(QPalette.PlaceholderText).name()      # muted but readable in light and dark themes

        def _row(label: str, value: str, tip: str = "") -> str:
            tip_attr = f' title="{_html.escape(tip)}"' if tip else ""
            return (
                f'<tr><td style="color:{_dim}; padding-right:8px;"{tip_attr}>{label}</td>'
                f'<td style="color:{_fg}; text-align:right; font-family:Consolas,monospace;"{tip_attr}>'
                f'{value}</td></tr>'
            )

        html = (
            '<table style="font-size:9pt;">'
            + _row("Simulated taxa", f"{n_taxa:,}",
                   "Number of distinct true (ground-truth) taxa simulated in this run.")
            + _row("Simulated reads", f"{total_sim:,}",
                   "Total reads simulated across every ground-truth taxon "
                   "(sum of n_simulated across all taxa).")
            + _row("TN (dedup)", f"{total_TN:,}",
                   "True negatives: PCR-duplicate reads correctly recognized as "
                   "duplicates and excluded, not counted against recall/TAS.")
            + _row("FP (moderate+severe)", f"{total_fp:,}",
                   "False-positive reads: calls landing on the wrong lineage.\n"
                   "Moderate = off-lineage but same order/class.\n"
                   "Severe = genuinely wrong -- different phylum/kingdom.")
            + _row("Classification rate", f"{overall_recall:.3f}",
                   "Fraction of aligned (eligible) reads (excludes TN and never-aligned reads) that received ANY "
                   "call at all, right or wrong. A taxon can score 1.0 "
                   "while every single call is incorrect -- see Mean TAS for "
                   "whether calls were actually correct.")
            + _row("Mean divergence", f"{mean_div:.3f}",
                   "Read-count-weighted mean taxonomic distance between each "
                   "read's true taxon and its LCA call (0 = exact match; higher "
                   "= a more taxonomically distant wrong call).")
            + _row("Mean TAS", f"{mean_tas:.3f}",
                   "Taxonomic Accuracy Score: read-count-weighted mean of "
                   "(lineage recall − lineage divergence) per read. Unlike "
                   "Classification rate, an incorrect call actively lowers TAS -- "
                   "this is the correctness metric. Computed over aligned (eligible) reads.")
            + _never_aligned_rows(agg, _row)
            + "</table>"
            + f'<div style="color:{_dim}; font-size:7pt; margin-top:4px;">'
            'Classification rate = fraction of reads classified at all, not fraction called '
            'correctly (a taxon can score 1.0 while every call is wrong). '
            'Mean TAS is the correctness metric.<br>'
            'On the tree: set Colour tree by to Simulation truth (pie per node) or (dominant outcome) (Legend tab) to colour nodes by '
            'these outcomes. That colour is separate from the evidence-tier symbols (T1 to T6).</div>'
        )
        if metadata:
            from fillet.simulation import simulation_metadata_to_rows
            meta_rows = simulation_metadata_to_rows(metadata)
            html += (
                '<div style="color:#3d5570; font-size:7pt; letter-spacing:1px; '
                'text-transform:uppercase; margin-top:8px;">Simulation Parameters</div>'
                '<table style="font-size:9pt;">'
                # Values (and unrecognized keys' labels) are user-supplied free-form
                # text (Phase F) -- escape before embedding in HTML so a value
                # containing '<'/'>'/'&' can't break the rendered table layout.
                + "".join(_row(_html.escape(r["label"]), _html.escape(r["value"])) for r in meta_rows)
                + "</table>"
            )
        self._text.setHtml(html)
