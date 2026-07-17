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
from qtpy.QtGui import QColor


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
    ("Unclassified",  "n_unclassified",    90),
    ("Recall",        "recall",            70),
    ("Divergence",    "divergence",        80),
    ("Mean TAS",      "mean_tas",          80),
]
_FLOAT_KEYS = {"recall", "divergence", "mean_tas"}

# Header tooltips for columns whose plain-English name invites a misreading.
# "Recall" here only measures whether a read got ANY confident call at all --
# a row can show recall=1.0 with every single call dead wrong (see Mean TAS/
# Divergence for whether the calls were actually correct).
_COLUMN_TOOLTIPS = {
    "Recall": (
        "Fraction of this taxon's eligible reads that received ANY classification "
        "call, rather than going unclassified. Does NOT mean the calls were correct "
        "-- a taxon can show Recall = 1.0 while every call is FP severe. "
        "See Divergence / Mean TAS for correctness."
    ),
}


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

    def __init__(self, parent=None):
        super().__init__(parent)
        self._db_path: str = ""
        self._samples: List[str] = []
        self._summary: Dict[str, Dict[str, object]] = {}
        self._worker: Optional[_LoadWorker] = None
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
        self._refresh_btn.setFixedWidth(70)
        self._refresh_btn.clicked.connect(self._refresh)
        filter_row.addWidget(self._refresh_btn)
        filter_row.addStretch()

        self._export_btn = QPushButton("Export TSV")
        self._export_btn.setFixedWidth(80)
        self._export_btn.clicked.connect(self._export_tsv)
        filter_row.addWidget(self._export_btn)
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
        QApplication.processEvents()

        self._worker = _LoadWorker(self._db_path, sample_id)
        self._worker.finished.connect(self._on_loaded)
        self._worker.start()

    def _on_loaded(self, summary: dict, metadata: dict, error: str) -> None:
        self._refresh_btn.setEnabled(True)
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
    taxa/reads, TN count, FP burden, overall recall/divergence/mean TAS)
    aggregated across every simulated taxon in the loaded run. Mirrors
    ColorLegendPanel's structure (title label + read-only QTextEdit)."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._db_path: str = ""
        self._worker: Optional[_LoadWorker] = None
        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(4)
        lbl = QLabel("Simulation Summary")
        lbl.setStyleSheet("font-weight: bold; font-size: 9pt;")
        layout.addWidget(lbl)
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
        self._worker = _LoadWorker(db_path, None)  # sample_id=None: always the whole-run aggregate
        self._worker.finished.connect(
            lambda summary, metadata, error: self._render(
                summary if not error else {}, metadata if not error else {}
            )
        )
        self._worker.start()

    def _render(self, summary: Dict[str, Dict[str, object]],
                metadata: Optional[Dict[str, str]] = None) -> None:
        if not summary:
            self._text.setHtml('<div style="color:#7890a0;">No simulation data in this run.</div>')
            return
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
        # samples (ViewerDB.simulation_summary()); weight by n_simulated to roll them
        # up across taxa the same way, rather than a naive per-taxon average.
        tas_weighted = sum(
            float(d.get("mean_tas") or 0) * int(d.get("n_simulated") or 0) for d in summary.values()
        )
        div_weighted = sum(
            float(d.get("divergence") or 0) * int(d.get("n_simulated") or 0) for d in summary.values()
        )
        mean_tas = tas_weighted / total_sim if total_sim > 0 else 0.0
        mean_div = div_weighted / total_sim if total_sim > 0 else 0.0

        def _row(label: str, value: str) -> str:
            return (
                f'<tr><td style="color:#7890a0; padding-right:8px;">{label}</td>'
                f'<td style="color:#e6edf3; text-align:right; font-family:Consolas,monospace;">'
                f'{value}</td></tr>'
            )

        html = (
            '<table style="font-size:9pt;">'
            + _row("Simulated taxa", f"{n_taxa:,}")
            + _row("Simulated reads", f"{total_sim:,}")
            + _row("TN (dedup)", f"{total_TN:,}")
            + _row("FP (moderate+severe)", f"{total_fp:,}")
            + _row("Overall recall", f"{overall_recall:.3f}")
            + _row("Mean divergence", f"{mean_div:.3f}")
            + _row("Mean TAS", f"{mean_tas:.3f}")
            + "</table>"
            + '<div style="color:#5a7090; font-size:7pt; margin-top:4px;">'
            'Recall = fraction of reads classified at all, not fraction called '
            'correctly (a taxon can score Recall=1.0 while every call is wrong). '
            'Mean TAS is the correctness metric.</div>'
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
