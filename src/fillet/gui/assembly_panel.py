"""Fillet Assembly Candidates panel — identifies taxa with sufficient depth/breadth for assembly.

Provides the "Assembly Candidates" tab inside AnalysisPanel.

Requires a .fillet db_path; calls assembly_readiness.get_assembly_candidates() on demand.
"""
from __future__ import annotations

from typing import Dict, List, Optional

from qtpy.QtWidgets import (
    QWidget, QHBoxLayout, QVBoxLayout,
    QLabel, QPushButton, QComboBox, QFrame,
    QTableWidget, QTableWidgetItem, QHeaderView,
    QSizePolicy, QFileDialog, QApplication,
)
from qtpy.QtCore import Qt, QThread, Signal, QSize  # noqa: F401 (QSize used in sizeHint)
from qtpy.QtCore import Qt, QThread, Signal
from qtpy.QtGui import QColor, QFont

# ── Tier display ──────────────────────────────────────────────────────────────
_TIER_COLORS: Dict[str, str] = {
    "A": "#2ecc71",
    "B": "#f39c12",
    "C": "#e67e22",
    "D": "#e74c3c",
    "COMPETITIVE": "#9b59b6",
}
_TIER_ORDER = ["A", "B", "C", "D", "COMPETITIVE"]
# Display labels shown in the dropdown, mapped to the real kingdom strings
# assembly_readiness._kingdom_from_taxon_map() actually produces ("bacteria",
# "archaea", "fungi", "plants", "animals", "eukaryotes", "other"). An earlier
# version of this list used "Bacteria"/"Archaea" (wrong case) and "Eukaryota"/
# "Viridiplantae"/"Metazoa" (NCBI clade names that the backend never emits at
# all -- it maps those exact taxids to "animals"/"plants" strings instead), so
# selecting almost any kingdom filter here always returned zero candidates.
_KINGDOM_OPTIONS = ["All kingdoms", "Bacteria", "Archaea", "Fungi", "Plants", "Animals"]
_KINGDOM_FILTER_MAP: Dict[str, str] = {
    "Bacteria": "bacteria",
    "Archaea": "archaea",
    "Fungi": "fungi",
    "Plants": "plants",
    "Animals": "animals",
}
# Real genome_type values (assembly_readiness._genome_type_from_context()) are
# "mito"/"chloroplast"/"bacteria"/"nuclear" -- an earlier version of this list
# had "cp" instead of "chloroplast", which never matched any real candidate.
_GENOME_TYPE_OPTIONS = ["All types", "bacteria", "mito", "chloroplast", "nuclear"]
_MIN_TIER_OPTIONS = ["Any tier", "A only", "A or B", "A, B, or C"]
_MIN_TIER_MAP = {
    "Any tier": "D",
    "A only": "A",
    "A or B": "B",
    "A, B, or C": "C",
}

# Columns: (header, attr, width, alignment)
_COLUMNS = [
    ("Taxon",          "taxon_name",               200, Qt.AlignLeft),
    ("Rank",           "taxon_rank",                70, Qt.AlignCenter),
    ("Kingdom",        "kingdom",                   90, Qt.AlignCenter),
    ("Genome type",    "genome_type",               85, Qt.AlignCenter),
    ("Tier",           "tier",                      55, Qt.AlignCenter),
    ("Direct reads",   "direct_reads",              90, Qt.AlignRight),
    ("Est. depth",     "est_depth",                 80, Qt.AlignRight),
    ("Est. breadth%",  "est_breadth_pct",           90, Qt.AlignRight),
    ("Windows",        "n_covered_windows",         70, Qt.AlignRight),
    ("Stk conc.",      "stack_concentration",        70, Qt.AlignRight),
    ("Comp. auth.",    "composite_authenticity",    80, Qt.AlignRight),
    ("Notes",          "tier_reason",              200, Qt.AlignLeft),
]


# ── Background loader ─────────────────────────────────────────────────────────
class _LoadWorker(QThread):
    finished = Signal(list, str)  # candidates list, error message

    def __init__(self, db_path: str, sample_id: Optional[str],
                 kingdom: Optional[str], genome_type: Optional[str],
                 min_tier: str):
        super().__init__()
        self._db = db_path
        self._sample_id = sample_id
        self._kingdom = kingdom
        self._genome_type = genome_type
        self._min_tier = min_tier

    def run(self) -> None:
        try:
            from fillet.assembly_readiness import get_assembly_candidates
            candidates = get_assembly_candidates(
                self._db,
                sample_id=self._sample_id,
                kingdom_filter=self._kingdom,
                min_tier=self._min_tier,
                genome_type_filter=self._genome_type,
            )
            self.finished.emit(candidates, "")
        except Exception as exc:
            self.finished.emit([], str(exc))


# ── Panel ─────────────────────────────────────────────────────────────────────
class AssemblyPanel(QWidget):
    """Assembly Candidates tab: shows tier-ranked taxa ready for genome assembly."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._db_path: str = ""
        self._samples: List[str] = []
        self._candidates = []
        self._worker: Optional[_LoadWorker] = None
        self._build_ui()
        # Prevent the wide table from forcing the right dock to expand on first load.
        self.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Preferred)

    def sizeHint(self):
        return QSize(340, 400)

    def minimumSizeHint(self):
        return QSize(200, 160)

    # ── Public API ────────────────────────────────────────────────────────────

    def set_db_path(self, db_path: str) -> None:
        self._db_path = db_path
        self._sample_combo.clear()
        self._sample_combo.addItem("All samples")
        if self._samples:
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
        self._sample_combo.setMinimumWidth(140)
        filter_row.addWidget(self._sample_combo)

        filter_row.addWidget(QLabel("Kingdom:"))
        self._kingdom_combo = QComboBox()
        for opt in _KINGDOM_OPTIONS:
            self._kingdom_combo.addItem(opt)
        filter_row.addWidget(self._kingdom_combo)

        filter_row.addWidget(QLabel("Genome type:"))
        self._genome_type_combo = QComboBox()
        for opt in _GENOME_TYPE_OPTIONS:
            self._genome_type_combo.addItem(opt)
        filter_row.addWidget(self._genome_type_combo)

        filter_row.addWidget(QLabel("Min tier:"))
        self._min_tier_combo = QComboBox()
        for opt in _MIN_TIER_OPTIONS:
            self._min_tier_combo.addItem(opt)
        filter_row.addWidget(self._min_tier_combo)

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

        # ── Summary strip ─────────────────────────────────────────────────────
        self._summary_frame = QFrame()
        self._summary_frame.setFrameShape(QFrame.StyledPanel)
        summary_lay = QHBoxLayout(self._summary_frame)
        summary_lay.setContentsMargins(8, 4, 8, 4)
        summary_lay.setSpacing(16)
        self._tier_labels: Dict[str, QLabel] = {}
        for tier in _TIER_ORDER:
            lbl = QLabel(f"Tier {tier}: —")
            lbl.setFont(QFont("monospace", 10))
            color = _TIER_COLORS.get(tier, "#aaaaaa")
            lbl.setStyleSheet(f"color: {color}; font-weight: bold;")
            summary_lay.addWidget(lbl)
            self._tier_labels[tier] = lbl
        summary_lay.addStretch()
        self._status_lbl = QLabel("")
        self._status_lbl.setStyleSheet("color: #888;")
        summary_lay.addWidget(self._status_lbl)
        lay.addWidget(self._summary_frame)

        # ── Table ─────────────────────────────────────────────────────────────
        self._table = QTableWidget()
        self._table.setColumnCount(len(_COLUMNS))
        self._table.setHorizontalHeaderLabels([c[0] for c in _COLUMNS])
        self._table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self._table.horizontalHeader().setStretchLastSection(True)
        self._table.setSelectionBehavior(QTableWidget.SelectRows)
        self._table.setEditTriggers(QTableWidget.NoEditTriggers)
        self._table.setAlternatingRowColors(True)
        self._table.setSortingEnabled(True)
        self._table.verticalHeader().setVisible(False)
        self._table.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Expanding)
        self._table.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        for col, (_, _, width, _) in enumerate(_COLUMNS):
            self._table.setColumnWidth(col, width)
        lay.addWidget(self._table)

        # ── No-data placeholder ───────────────────────────────────────────────
        self._placeholder = QLabel(
            "Open a .fillet database to view assembly candidates."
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
        sample_id = None if sample_text == "All samples" else sample_text

        kingdom_text = self._kingdom_combo.currentText()
        kingdom = _KINGDOM_FILTER_MAP.get(kingdom_text) if kingdom_text != "All kingdoms" else None

        gtype_text = self._genome_type_combo.currentText()
        genome_type = None if gtype_text == "All types" else gtype_text

        min_tier = _MIN_TIER_MAP.get(self._min_tier_combo.currentText(), "D")

        self._status_lbl.setText("Loading…")
        self._refresh_btn.setEnabled(False)
        QApplication.processEvents()

        self._worker = _LoadWorker(
            self._db_path, sample_id, kingdom, genome_type, min_tier
        )
        self._worker.finished.connect(self._on_loaded)
        self._worker.start()

    def _on_loaded(self, candidates: list, error: str) -> None:
        self._refresh_btn.setEnabled(True)
        if error:
            self._status_lbl.setText(f"Error: {error}")
            return
        self._candidates = candidates
        self._populate_table(candidates)
        self._update_summary(candidates)
        count = len(candidates)
        self._status_lbl.setText(f"{count} candidate{'s' if count != 1 else ''}")

    def _populate_table(self, candidates: list) -> None:
        self._table.setSortingEnabled(False)
        self._table.setRowCount(0)

        if not candidates:
            self._table.hide()
            self._placeholder.show()
            return

        self._placeholder.hide()
        self._table.show()
        self._table.setRowCount(len(candidates))

        for row, cand in enumerate(candidates):
            tier = cand.tier
            tier_color = QColor(_TIER_COLORS.get(tier, "#aaaaaa"))

            for col, (_, attr, _, align) in enumerate(_COLUMNS):
                val = getattr(cand, attr, "")
                if isinstance(val, float):
                    if attr in ("est_depth",):
                        text = f"{val:.1f}×"
                    elif attr in ("est_breadth_pct",):
                        text = f"{val:.1f}%"
                    elif attr in ("stack_concentration", "composite_authenticity"):
                        text = f"{val:.3f}"
                    else:
                        text = f"{val:.2f}"
                elif val is None:
                    text = "—"
                else:
                    text = str(val)

                item = QTableWidgetItem(text)
                item.setTextAlignment(align | Qt.AlignVCenter)

                # Tier column: colored badge
                if attr == "tier":
                    item.setForeground(tier_color)
                    f = item.font()
                    f.setBold(True)
                    item.setFont(f)

                # Competitive flag: prefix taxon name
                if attr == "taxon_name" and getattr(cand, "competitive_flag", False):
                    item.setText(f"⚠ {text}")
                    item.setToolTip("Competitive mapping: multiple species in same genus — "
                                    "do not assemble independently.")

                # DB scope note as tooltip on genome_type column
                if attr == "genome_type" and getattr(cand, "db_scope_note", ""):
                    item.setToolTip(cand.db_scope_note)

                # Assembly notes tooltip on Notes column
                if attr == "tier_reason":
                    notes = getattr(cand, "assembly_notes", [])
                    if notes:
                        item.setToolTip("\n".join(notes))

                self._table.setItem(row, col, item)

        self._table.setSortingEnabled(True)
        self._table.sortByColumn(4, Qt.AscendingOrder)  # sort by tier

    def _update_summary(self, candidates: list) -> None:
        # AssemblyCandidate.tier is only ever "A"/"B"/"C"/"D"/"?" — a candidate
        # flagged competitive keeps its A/B tier and sets competitive_flag=True
        # instead (see _detect_competitive()), so "COMPETITIVE" must be counted
        # from that flag, not from .tier.
        counts: Dict[str, int] = {t: 0 for t in _TIER_ORDER if t != "COMPETITIVE"}
        n_competitive = 0
        for c in candidates:
            if c.tier in counts:
                counts[c.tier] += 1
            if getattr(c, "competitive_flag", False):
                n_competitive += 1
        for tier, lbl in self._tier_labels.items():
            n = n_competitive if tier == "COMPETITIVE" else counts.get(tier, 0)
            label = "COMP" if tier == "COMPETITIVE" else f"Tier {tier}"
            lbl.setText(f"{label}: {n}")

    # ── Export ────────────────────────────────────────────────────────────────

    def _export_tsv(self) -> None:
        if not self._candidates:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Assembly Candidates", "assembly_candidates.tsv",
            "Tab-separated (*.tsv);;All files (*)"
        )
        if not path:
            return
        try:
            from fillet.assembly_readiness import format_candidates_table
            text = format_candidates_table(self._candidates, fmt="tsv")
            with open(path, "w") as fh:
                fh.write(text)
        except Exception as exc:
            from qtpy.QtWidgets import QMessageBox
            QMessageBox.warning(self, "Export failed", str(exc))
