"""Fillet Plausibility Audit panel — full record of what ecological-plausibility
gates flagged/penalized, per taxon.

Provides the "Plausibility Audit" tab inside AnalysisPanel. Shows every taxon
whose organelle_gap_flag/eco_implausibility_flag fired (relic_lca.py's
summarize_assignments plausibility_audit_log), regardless of whether the
corresponding enable_* gate is actually on (both default off) or whether the
taxon survives reported output — the "full record of what was penalized" a
user can inspect even when a flagged taxon still appears normally.
"""
from __future__ import annotations

from typing import Dict, List, Optional

from qtpy.QtWidgets import (
    QWidget, QHBoxLayout, QVBoxLayout,
    QLabel, QPushButton, QComboBox, QFrame,
    QTableWidget, QTableWidgetItem, QHeaderView,
    QSizePolicy,
)
from qtpy.QtCore import Qt, QThread, Signal
from qtpy.QtGui import QColor, QFont

from .explainer_widgets import ExplainerButton   # W41a

_COLUMNS = [
    ("Sample",              100, Qt.AlignLeft),
    ("Taxon",               220, Qt.AlignLeft),
    ("Gate",                190, Qt.AlignLeft),
    ("Weight",              70,  Qt.AlignRight),
    ("Composite before",    110, Qt.AlignRight),
    ("Composite after",     110, Qt.AlignRight),
    ("Suppressed",          90,  Qt.AlignCenter),
]

_COLUMN_TOOLTIPS: Dict[str, str] = {
    "Sample": "Which sample this taxon row belongs to.",
    "Taxon": "The flagged taxon's name.",
    "Gate": "Which plausibility check fired: the 'organelle gap' check (the taxon's reference "
            "sequences are thin, judged from several signals) or the 'ecological implausibility' "
            "check (the taxon is far outside its known range, from GBIF and palaeo records).",
    "Weight": "The multiplier this check would apply to the composite evidence score (or did apply, "
              "if the check is switched on).",
    "Composite before": "The taxon's composite evidence score before this check's multiplier.",
    "Composite after": "The composite evidence score after this check's multiplier -- "
                       "identical to 'before' when the check is switched off "
                       "(the common case; both checks are off by default).",
    "Suppressed": "Whether this taxon was ultimately removed from the reported "
                  "output by a later hard filter (for example the minimum composite evidence score).",
}

_GATE_COLORS: Dict[str, str] = {
    "organelle_gap_flag": "#e67e22",
    "eco_implausibility_flag": "#e74c3c",
}


# ── Background loader ─────────────────────────────────────────────────────────
class _LoadWorker(QThread):
    finished = Signal(list, str)  # list of row dicts, error

    def __init__(self, db_path: str, sample_id: Optional[str]):
        super().__init__()
        self._db = db_path
        self._sample_id = sample_id

    def run(self) -> None:
        try:
            from fillet.viewer_sqlite import read_plausibility_audit
            rows = read_plausibility_audit(self._db, self._sample_id)
            self.finished.emit(rows, "")
        except Exception as exc:
            self.finished.emit([], str(exc))


# ── Panel ─────────────────────────────────────────────────────────────────────
class PlausibilityAuditPanel(QWidget):
    """Plausibility Audit tab: every taxon flagged by an ecological-plausibility
    gate, whether or not that gate is enabled or the taxon survives output."""

    # See ReadFatePanel's identical pair -- lets MainWindow drive the shared
    # status-bar loading indicator alongside this panel's own inline label.
    load_started = Signal()
    load_finished = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._db_path: str = ""
        self._samples: List[str] = []
        self._rows: List[dict] = []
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
        self._sample_combo.setToolTip("Restrict the audit trail to one sample, "
                                       "or show all samples in this file.")
        filter_row.addWidget(self._sample_combo)

        self._refresh_btn = QPushButton("Refresh")
        self._refresh_btn.setFixedWidth(70)
        self._refresh_btn.setToolTip("Reload the plausibility audit trail from the database.")
        self._refresh_btn.clicked.connect(self._refresh)
        filter_row.addWidget(self._refresh_btn)
        filter_row.addWidget(ExplainerButton("plausibility.audit"))      # W41a

        filter_row.addStretch()

        self._export_btn = QPushButton("Export TSV")
        self._export_btn.setFixedWidth(80)
        self._export_btn.setToolTip("Save the full audit trail (all rows) as TSV.")
        self._export_btn.clicked.connect(self._export_tsv)
        filter_row.addWidget(self._export_btn)

        lay.addLayout(filter_row)

        # ── Summary strip ─────────────────────────────────────────────────────
        self._summary_frame = QFrame()
        self._summary_frame.setFrameShape(QFrame.StyledPanel)
        summary_lay = QHBoxLayout(self._summary_frame)
        summary_lay.setContentsMargins(8, 4, 8, 4)
        summary_lay.setSpacing(16)

        lbl_font = QFont("monospace", 10)
        self._lbl_flagged = QLabel("Flagged: —")
        self._lbl_flagged.setFont(lbl_font)
        self._lbl_flagged.setToolTip("Total taxa with at least one plausibility check flagged.")
        self._lbl_suppressed = QLabel("Suppressed: —")
        self._lbl_suppressed.setFont(lbl_font)
        self._lbl_suppressed.setStyleSheet("color: #e74c3c; font-weight: bold;")
        self._lbl_suppressed.setToolTip("Flagged taxa that were ultimately removed from "
                                         "reported output by a later hard filter.")
        self._lbl_surviving = QLabel("Surviving: —")
        self._lbl_surviving.setFont(lbl_font)
        self._lbl_surviving.setStyleSheet("color: #2ecc71; font-weight: bold;")
        self._lbl_surviving.setToolTip("Flagged taxa that still appear in reported output "
                                        "-- e.g. because the check is switched off, "
                                        "which is the default for both checks.")

        for lbl in (self._lbl_flagged, self._lbl_suppressed, self._lbl_surviving):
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
        self._table.setSelectionBehavior(QTableWidget.SelectRows)
        self._table.setEditTriggers(QTableWidget.NoEditTriggers)
        self._table.setAlternatingRowColors(True)
        self._table.setSortingEnabled(False)
        self._table.verticalHeader().setVisible(False)
        self._table.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        for col, (_, width, _) in enumerate(_COLUMNS):
            self._table.setColumnWidth(col, width)
        lay.addWidget(self._table)

        # ── No-data placeholder ───────────────────────────────────────────────
        self._placeholder = QLabel(
            "Open a .fillet database to view the ecological-plausibility audit trail.\n\n"
            "Note: this is empty unless the organelle-gap check or the ecological-implausibility\n"
            "check flagged at least one taxon during classification."
        )
        self._placeholder.setAlignment(Qt.AlignCenter)
        self._placeholder.setStyleSheet("color: #666; font-size: 13px;")
        lay.addWidget(self._placeholder)
        self._placeholder.hide()

    # ── Data loading ──────────────────────────────────────────────────────────

    def _refresh(self) -> None:
        if not self._db_path:
            return
        # W56: Refresh always restarts (see load_guard.LoadSlot).
        sample_text = self._sample_combo.currentText()
        sample_id = None if sample_text == "All samples" else sample_text

        self._status_lbl.setText("Loading…")
        self._refresh_btn.setEnabled(True)
        self.load_started.emit()

        worker = _LoadWorker(self._db_path, sample_id)
        self._worker = worker
        token = self._slot.begin(worker)
        worker.finished.connect(
            lambda rows, error, _t=token, _w=worker: self._on_loaded(rows, error, _t, _w))
        worker.start()

    def shutdown(self) -> None:
        self._slot.cancel_all()
        self._slot.wait_all(3000)

    def _on_loaded(self, rows: list, error: str, token=None, worker=None) -> None:
        if worker is not None:
            self._slot.release(worker)
        if token is not None and not self._slot.is_current(token):
            return
        self._refresh_btn.setEnabled(True)
        self.load_finished.emit()
        if error:
            self._status_lbl.setText(f"Error: {error}")
            return
        self._rows = rows
        self._populate_table(rows)
        n = len(rows)
        self._status_lbl.setText(f"{n} row{'s' if n != 1 else ''}")

    def _populate_table(self, rows: list) -> None:
        self._table.setRowCount(0)

        if not rows:
            self._table.hide()
            self._placeholder.show()
            self._lbl_flagged.setText("Flagged: —")
            self._lbl_suppressed.setText("Suppressed: —")
            self._lbl_surviving.setText("Surviving: —")
            return

        self._placeholder.hide()
        self._table.show()

        n_flagged = len(rows)
        n_suppressed = sum(1 for r in rows if r.get("suppressed"))
        n_surviving = n_flagged - n_suppressed
        self._lbl_flagged.setText(f"Flagged: {n_flagged:,}")
        self._lbl_suppressed.setText(f"Suppressed: {n_suppressed:,}")
        self._lbl_surviving.setText(f"Surviving: {n_surviving:,}")

        self._table.setRowCount(len(rows))
        for row_idx, r in enumerate(rows):
            gate = r.get("plausibility_category", "")
            gate_color = QColor(_GATE_COLORS.get(gate, "#888888"))
            suppressed = bool(r.get("suppressed"))

            def _fmt(v):
                return f"{v:.4f}" if isinstance(v, (int, float)) else "—"

            vals = [
                r.get("sample_id", ""),
                r.get("name", ""),
                gate,
                _fmt(r.get("weight")),
                _fmt(r.get("composite_before")),
                _fmt(r.get("composite_after")),
                "Yes" if suppressed else "No",
            ]

            for col, (text, (_, _, align)) in enumerate(zip(vals, _COLUMNS)):
                item = QTableWidgetItem(text)
                item.setTextAlignment(align | Qt.AlignVCenter)
                if col == 2:
                    item.setForeground(gate_color)
                if col == 6 and suppressed:
                    item.setForeground(QColor("#e74c3c"))
                    f = item.font()
                    f.setBold(True)
                    item.setFont(f)
                self._table.setItem(row_idx, col, item)

    # ── Export ────────────────────────────────────────────────────────────────

    def _export_tsv(self) -> None:
        if not self._rows:
            return
        from qtpy.QtWidgets import QFileDialog
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Plausibility Audit", "plausibility_audit.tsv",
            "Tab-separated (*.tsv);;All files (*)"
        )
        if not path:
            return
        try:
            import csv
            fields = ["sample_id", "taxid", "name", "plausibility_category", "weight",
                      "composite_before", "composite_after", "suppressed"]
            with open(path, "w", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
                writer.writeheader()
                writer.writerows(self._rows)
        except Exception as exc:
            from qtpy.QtWidgets import QMessageBox
            QMessageBox.warning(self, "Export failed", str(exc))
