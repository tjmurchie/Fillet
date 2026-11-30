"""Fillet Read Fate panel — per-stage funnel accounting for every read.

Provides the "Read Fate" tab inside AnalysisPanel.

Shows: Input → preprocessing drops → screening context → LAST alignment → RELIC-LCA
classification. Identifies "novel" reads (aligned but unclassifiable).
"""
from __future__ import annotations

from typing import Dict, List, Optional

from qtpy.QtWidgets import (
    QWidget, QHBoxLayout, QVBoxLayout,
    QLabel, QPushButton, QComboBox, QFrame,
    QTableWidget, QTableWidgetItem, QHeaderView,
    QSizePolicy, QTextEdit,
)
from qtpy.QtCore import Qt, QThread, Signal
from qtpy.QtGui import QColor, QFont

from .explainer_widgets import ExplainerButton, attach_explainer   # W41a

# Fate color coding -- keys must match the REAL ReadFateLine.fate strings
# read_fate.py's _build_report() actually produces (grepped every _line(...)
# call there). The previous key set ("em_demoted", "lca_broad", "rank_capped",
# "novel", "no_hit", "screened_out", "preprocessed_out", "unknown") never
# matched any real fate string except "assigned" -- every other row in the
# table silently fell back to the same default grey color regardless of its
# actual fate.
_FATE_COLORS: Dict[str, str] = {
    # Preprocessing
    "input":                    "#3498db",
    "dropped_dedup":            "#bbbbbb",
    "dropped_adapter":          "#bbbbbb",
    "dropped_short":            "#bbbbbb",
    "dropped_quality":          "#bbbbbb",
    "passed_preprocessing":     "#3498db",
    # Screening (informational only)
    "screen_taxa_found":        "#aaaaaa",
    "screen_no_hit_pct":        "#aaaaaa",
    # Classification
    "assigned":                 "#2ecc71",
    "unclassified_no_hits":     "#95a5a6",
    "unclassified_em_demoted":  "#f39c12",
    "unclassified_lca_broad":   "#e67e22",
    "unclassified_rank_capped": "#e67e22",
    "unclassified_other":       "#888888",
    "contamination_flagged":    "#e74c3c",
    # UI-only key: "novel" is never a real per-line ReadFateLine.fate value
    # (it's precomputed straight into report.totals["novel"], see
    # read_fate.py's _build_report) -- kept here only for the "Novel:"
    # summary-strip label's styling, not for per-row fate-to-color lookup.
    "novel":                    "#3498db",
}

_COLUMNS = [
    ("Stage",          90,  Qt.AlignLeft),
    ("Fate",           110, Qt.AlignLeft),
    ("Label",          180, Qt.AlignLeft),
    ("Reads",          80,  Qt.AlignRight),
    ("% of input",     85,  Qt.AlignRight),
    ("% of stage",     85,  Qt.AlignRight),
    ("Note",           260, Qt.AlignLeft),
]

_COLUMN_TOOLTIPS: Dict[str, str] = {
    "Stage": "Which pipeline stage this row belongs to: preprocessing, screening, "
             "or classification (RELIC-LCA).",
    "Fate": "Short name of what happened to these reads at this stage (for example assigned, "
            "unclassified or dropped). The Label column describes it in words.",
    "Label": "Human-readable description of this fate.",
    "Reads": "Number of reads that ended up with this fate at this stage.",
    "% of input": "This row's read count as a percentage of the TOTAL reads "
                  "that entered the pipeline (before any preprocessing).",
    "% of stage": "This row's read count as a percentage of the reads that "
                  "reached THIS stage (after upstream drops), not the original input.",
    "Note": "Any additional context for this fate (e.g. why reads were dropped).",
}


# ── Background loader ─────────────────────────────────────────────────────────
class _LoadWorker(QThread):
    finished = Signal(list, str)  # list of ReadFateReport, error

    def __init__(self, db_path: str, sample_id: Optional[str]):
        super().__init__()
        self._db = db_path
        self._sample_id = sample_id

    def run(self) -> None:
        try:
            from fillet.read_fate import read_fate_from_sqlite
            reports = read_fate_from_sqlite(self._db, self._sample_id)
            self.finished.emit(reports, "")
        except Exception as exc:
            self.finished.emit([], str(exc))


# ── Panel ─────────────────────────────────────────────────────────────────────
class ReadFatePanel(QWidget):
    """Read Fate tab: funnel view of where every read went through the pipeline."""

    # See AssemblyPanel's identical pair -- lets MainWindow drive the shared
    # status-bar loading indicator alongside this panel's own inline label.
    load_started = Signal()
    load_finished = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._db_path: str = ""
        self._samples: List[str] = []
        self._reports = []
        self._worker: Optional[_LoadWorker] = None
        from .load_guard import LoadSlot
        self._slot = LoadSlot()  # W56
        self._build_ui()

    # ── Public API ────────────────────────────────────────────────────────────

    def set_db_path(self, db_path: str) -> None:
        self._db_path = db_path
        self._sample_combo.clear()
        self._sample_combo.addItem("All samples")
        for s in self._samples:
            self._sample_combo.addItem(s)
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

        # ── Filter bar ────────────────────────────────────────────────────────
        filter_row = QHBoxLayout()
        filter_row.setSpacing(6)

        filter_row.addWidget(QLabel("Sample:"))
        self._sample_combo = QComboBox()
        self._sample_combo.addItem("All samples")
        self._sample_combo.setMinimumWidth(180)
        self._sample_combo.setToolTip("Restrict the read-fate breakdown to one sample, "
                                       "or sum across all samples in this file.")
        filter_row.addWidget(self._sample_combo)

        self._refresh_btn = QPushButton("Refresh")
        self._refresh_btn.setFixedWidth(70)
        self._refresh_btn.setToolTip("Reload read-fate accounting from the database.")
        self._refresh_btn.clicked.connect(self._refresh)
        filter_row.addWidget(self._refresh_btn)
        filter_row.addWidget(ExplainerButton("readfate.funnel"))      # W41a

        filter_row.addStretch()

        self._export_btn = QPushButton("Export TSV")
        self._export_btn.setFixedWidth(80)
        self._export_btn.setToolTip("Save the full read-fate table (all stages/fates/rows) as TSV.")
        self._export_btn.clicked.connect(self._export_tsv)
        filter_row.addWidget(self._export_btn)

        self._ledger_btn = QPushButton("Open Ledger…")
        self._ledger_btn.setFixedWidth(100)
        self._ledger_btn.setToolTip(
            "Per-read drill-down into this sample's read ledger: one line per read saying what "
            "happened to it. Build one first with the --read-ledger option of the metagenome or batch "
            "command, or with `fillet read-fate --rebuild-ledger` for a run that has already finished."
        )
        self._ledger_btn.clicked.connect(self._open_ledger)
        filter_row.addWidget(self._ledger_btn)

        lay.addLayout(filter_row)

        # ── Summary strip ─────────────────────────────────────────────────────
        self._summary_frame = QFrame()
        self._summary_frame.setFrameShape(QFrame.StyledPanel)
        summary_lay = QHBoxLayout(self._summary_frame)
        summary_lay.setContentsMargins(8, 4, 8, 4)
        summary_lay.setSpacing(16)

        lbl_font = QFont("monospace", 10)
        self._lbl_input = QLabel("Input: —")
        self._lbl_input.setFont(lbl_font)
        self._lbl_input.setToolTip("Total reads that entered the pipeline, before any "
                                    "preprocessing/adapter/quality/dedup drops.")
        self._lbl_assigned = QLabel("Assigned: —")
        self._lbl_assigned.setFont(lbl_font)
        self._lbl_assigned.setStyleSheet(f"color: {_FATE_COLORS['assigned']}; font-weight: bold;")
        self._lbl_assigned.setToolTip("Reads that RELIC-LCA successfully assigned to a taxon.")
        self._lbl_novel = QLabel("Novel: —")
        self._lbl_novel.setFont(lbl_font)
        self._lbl_novel.setStyleSheet(f"color: {_FATE_COLORS['novel']}; font-weight: bold;")
        self._lbl_novel.setToolTip("Reads that aligned to a reference but could not be "
                                    "confidently classified to any taxon (novel/divergent sequence).")
        self._lbl_unclassified = QLabel("Unclassified: —")
        self._lbl_unclassified.setFont(lbl_font)
        self._lbl_unclassified.setStyleSheet("color: #95a5a6;")
        self._lbl_unclassified.setToolTip("Reads with no confident classification at all -- "
                                           "no hits, EM-demoted, LCA too broad, or rank-capped.")

        for lbl in (self._lbl_input, self._lbl_assigned, self._lbl_novel, self._lbl_unclassified):
            summary_lay.addWidget(lbl)
        summary_lay.addStretch()

        self._status_lbl = QLabel("")
        self._status_lbl.setStyleSheet("color: #888;")
        summary_lay.addWidget(self._status_lbl)
        lay.addWidget(self._summary_frame)

        # ── Table ─────────────────────────────────────────────────────────────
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
        attach_explainer(self._table.horizontalHeader(), "readfate.fates")      # W41a: F1 on the header
        self._table.setSelectionBehavior(QTableWidget.SelectRows)
        self._table.setEditTriggers(QTableWidget.NoEditTriggers)
        self._table.setAlternatingRowColors(True)
        self._table.setSortingEnabled(False)
        self._table.verticalHeader().setVisible(False)
        self._table.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        for col, (_, width, _) in enumerate(_COLUMNS):
            self._table.setColumnWidth(col, width)
        lay.addWidget(self._table)

        # ── Warnings box ──────────────────────────────────────────────────────
        self._warnings_box = QTextEdit()
        self._warnings_box.setReadOnly(True)
        self._warnings_box.setMaximumHeight(60)
        self._warnings_box.setStyleSheet("color: #e67e22; background: transparent; border: none;")
        self._warnings_box.hide()
        lay.addWidget(self._warnings_box)

        # ── No-data placeholder ───────────────────────────────────────────────
        self._placeholder = QLabel(
            "Open a .fillet database to view read fate accounting.\n\n"
            "Note: preprocessing and screening counts are only available for\n"
            "samples run with Fillet v0.9.0 or later (pipeline_summary.json present)."
        )
        self._placeholder.setAlignment(Qt.AlignCenter)
        self._placeholder.setStyleSheet("color: #666; font-size: 13px;")
        lay.addWidget(self._placeholder)
        self._placeholder.hide()

    # ── Data loading ──────────────────────────────────────────────────────────

    def _refresh(self) -> None:
        if not self._db_path:
            return
        # W56: Refresh always restarts (an older in-flight load is superseded
        # by token; its late result is ignored) -- no silent early-return.
        sample_text = self._sample_combo.currentText()
        sample_id = None if sample_text == "All samples" else sample_text

        self._status_lbl.setText("Loading…")
        self._refresh_btn.setEnabled(True)
        self.load_started.emit()

        worker = _LoadWorker(self._db_path, sample_id)
        self._worker = worker
        token = self._slot.begin(worker)
        worker.finished.connect(
            lambda reports, error, _t=token, _w=worker: self._on_loaded(reports, error, _t, _w))
        worker.start()

    def shutdown(self) -> None:
        self._slot.cancel_all()
        self._slot.wait_all(3000)

    def _on_loaded(self, reports: list, error: str, token=None, worker=None) -> None:
        if worker is not None:
            self._slot.release(worker)
        if token is not None and not self._slot.is_current(token):
            return  # superseded load: newest one owns the UI state
        self._refresh_btn.setEnabled(True)
        self.load_finished.emit()
        if error:
            self._status_lbl.setText(f"Error: {error}")
            return
        self._reports = reports
        self._populate_table(reports)
        n = len(reports)
        self._status_lbl.setText(f"{n} sample{'s' if n != 1 else ''}")

    def _populate_table(self, reports: list) -> None:
        self._table.setRowCount(0)
        self._warnings_box.hide()

        if not reports:
            self._table.hide()
            self._placeholder.show()
            self._lbl_input.setText("Input: —")
            self._lbl_assigned.setText("Assigned: —")
            self._lbl_novel.setText("Novel: —")
            self._lbl_unclassified.setText("Unclassified: —")
            return

        self._placeholder.hide()
        self._table.show()

        # Aggregate across reports for summary strip.
        # NOTE: ReadFateReport.count(fate) looks up an EXACT ReadFateLine.fate
        # string (real values: "assigned", "unclassified_no_hits",
        # "unclassified_em_demoted", "unclassified_lca_broad",
        # "unclassified_rank_capped", "unclassified_other",
        # "contamination_flagged" -- see read_fate.py's _build_report) and
        # returns None if nothing matches. "novel" is NEVER a per-line fate
        # (it's precomputed straight into report.totals) and
        # "em_demoted"/"lca_broad"/"rank_capped"/"no_hit" never match any
        # real fate string either -- this used to make every sum() below
        # raise TypeError (summing None) the moment any report had data,
        # crashing this panel on essentially every real .fillet file.
        total_input = sum(r.totals.get("input", 0) for r in reports)
        total_assigned = sum(r.count("assigned") or 0 for r in reports)
        total_novel = sum(r.totals.get("novel", 0) for r in reports)
        total_unclassified = sum(r.totals.get("unclassified_total", 0) for r in reports)

        def _pct(n, total):
            return f" ({100*n/total:.1f}%)" if total else ""

        self._lbl_input.setText(f"Input: {total_input:,}")
        self._lbl_assigned.setText(
            f"Assigned: {total_assigned:,}{_pct(total_assigned, total_input)}"
        )
        self._lbl_novel.setText(
            f"Novel: {total_novel:,}{_pct(total_novel, total_input)}"
        )
        self._lbl_unclassified.setText(
            f"Unclassified: {total_unclassified:,}{_pct(total_unclassified, total_input)}"
        )

        # Collect all rows
        all_rows = []
        all_warnings = []
        for report in reports:
            prefix = f"[{report.sample_id}] " if len(reports) > 1 else ""
            for line in report.lines:
                all_rows.append((prefix, line))
            all_warnings.extend(report.warnings or [])

        self._table.setRowCount(len(all_rows))

        for row_idx, (prefix, line) in enumerate(all_rows):
            fate = line.fate
            fate_color = QColor(_FATE_COLORS.get(fate, "#888888"))

            vals = [
                line.stage,
                line.fate,
                f"{prefix}{line.label}",
                str(line.count),
                # pct_of_input/pct_of_stage are documented, library-wide as a
                # 0-1 FRACTION (read_fate.py:159-160) -- every other consumer
                # (JSON/TSV/text-format export, read_fate.py:183-184/327/350-351)
                # multiplies by 100 before display; this table was missing that,
                # so the same underlying data read "60.0%" in the summary strip
                # and "0.6%" one row below in this table.
                f"{line.pct_of_input * 100:.1f}%" if line.pct_of_input is not None else "—",
                f"{line.pct_of_stage * 100:.1f}%" if line.pct_of_stage is not None else "—",
                line.note or "",
            ]

            for col, (text, (_, _, align)) in enumerate(zip(vals, _COLUMNS)):
                item = QTableWidgetItem(text)
                item.setTextAlignment(align | Qt.AlignVCenter)

                # Color the fate and label columns by fate type
                if col in (1, 2):
                    item.setForeground(fate_color)

                # Make count bold
                if col == 3:
                    f = item.font()
                    f.setBold(True)
                    item.setFont(f)

                self._table.setItem(row_idx, col, item)

        if all_warnings:
            self._warnings_box.setText("\n".join(f"⚠ {w}" for w in all_warnings))
            self._warnings_box.show()

    # ── Export ────────────────────────────────────────────────────────────────

    def _export_tsv(self) -> None:
        if not self._reports:
            return
        from qtpy.QtWidgets import QFileDialog
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Read Fate", "read_fate.tsv",
            "Tab-separated (*.tsv);;All files (*)"
        )
        if not path:
            return
        try:
            from fillet.read_fate import format_fate_table
            lines = []
            for report in self._reports:
                lines.append(format_fate_table(report, fmt="tsv"))
            with open(path, "w") as fh:
                fh.write("\n".join(lines))
        except Exception as exc:
            from qtpy.QtWidgets import QMessageBox
            QMessageBox.warning(self, "Export failed", str(exc))

    def _open_ledger(self) -> None:
        if not self._db_path:
            return
        from qtpy.QtWidgets import QMessageBox

        sample_id = self._sample_combo.currentText()
        if sample_id == "All samples":
            if len(self._samples) == 1:
                sample_id = self._samples[0]
            else:
                QMessageBox.information(
                    self, "Select a sample",
                    "Select a specific sample from the dropdown above to open its "
                    "read ledger -- the ledger is per-sample, not aggregated."
                )
                return

        from .read_ledger_dialog import ReadLedgerDialog
        dlg = ReadLedgerDialog(self._db_path, sample_id, self)
        dlg.exec()
