"""Fillet Assembly Candidates panel — identifies taxa with sufficient depth/breadth for assembly.

Provides the "Assembly Candidates" tab inside AnalysisPanel.

Requires a .fillet db_path; calls assembly_readiness.get_assembly_candidates() on demand.
"""
from __future__ import annotations

from typing import Dict, List, Optional

from qtpy.QtWidgets import (
    QWidget, QHBoxLayout, QVBoxLayout,
    QLabel, QPushButton, QComboBox, QFrame,
    QTreeWidget, QTreeWidgetItem, QHeaderView,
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

# Header tooltips, one per column above.
_COLUMN_TOOLTIPS: Dict[str, str] = {
    "Taxon": "Taxon name this candidate refers to.",
    "Rank": "Taxonomic rank of this candidate (species, subspecies, strain, etc.).",
    "Kingdom": "Broad kingdom grouping used to filter candidates "
               "(bacteria/archaea/fungi/plants/animals).",
    "Genome type": "Genome compartment this candidate's reads/reference map to: "
                   "mito, chloroplast, bacteria, or nuclear.",
    "Tier": "Assembly-readiness tier, worst to best: D (de novo-ready: high depth "
            "+ breadth) > A (strong: reads/windows/stacking all pass) > B (looser "
            "thresholds than A) > C (some direct reads, below B) > ? (no direct reads). "
            "Hover a Tier cell for the specific reason THIS candidate got its tier.",
    "Direct reads": "Reads assigned directly to this taxon (not via a broader "
                    "ancestor/LCA call).",
    "Est. depth": "Estimated mean sequencing depth (coverage ×) across the "
                  "reference for this candidate.",
    "Est. breadth%": "Estimated percent of the reference genome/sequence covered "
                     "by at least one read.",
    "Windows": "Number of distinct genomic windows with read coverage -- a proxy "
               "for how evenly reads are distributed rather than stacked.",
    "Stk conc.": "Stack concentration: fraction of reads piled at the single most "
                "covered position. High values suggest reads are stacked at one "
                "locus rather than spread across the reference (possible false positive).",
    "Comp. auth.": "Composite authenticity score for this candidate "
                   "(combines breadth, damage, posterior, and other signals).",
    "Notes": "The specific reason this candidate received its tier (thresholds it "
             "did or didn't meet), plus any competitive-mapping or DB-scope caveats.",
}

# Per-tier tooltips for the summary-strip labels (Tier A: N, Tier B: N, ...) --
# same wording as the "Tier" column header tooltip above and the competitive-
# mapping note used on the Taxon column, just split one-tier-at-a-time so it
# reads naturally as a single-tier tooltip instead of re-deriving new wording
# that could drift out of sync with the per-candidate/per-column text.
_TIER_SUMMARY_TOOLTIPS: Dict[str, str] = {
    "A": "Tier A -- strong: reads, windows, and stacking concentration all pass thresholds.",
    "B": "Tier B -- looser thresholds than A, but still assembly-viable.",
    "C": "Tier C -- some direct reads, but below Tier B's thresholds.",
    "D": "Tier D -- de novo assembly-ready: high sequencing depth and reference breadth.",
    "COMPETITIVE": "Competitive mapping: multiple species in the same genus compete for "
                   "reads -- do not assemble independently.",
}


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
                # `summary` stores an independent row per rank an LCA call ever
                # landed on (species, genus, family, ...) -- without this,
                # non-species rows (e.g. plant clade "lamiids") leak into the
                # candidate list (2026-07-23).
                species_only=True,
            )
            self.finished.emit(candidates, "")
        except Exception as exc:
            self.finished.emit([], str(exc))


# ── Panel ─────────────────────────────────────────────────────────────────────
class AssemblyPanel(QWidget):
    """Assembly Candidates tab: shows tier-ranked taxa ready for genome assembly."""

    # Emitted around the background _LoadWorker so MainWindow can drive the
    # shared status-bar loading indicator in addition to this panel's own
    # inline "Loading…" label (2026-07-23: the inline label alone was easy to
    # miss, making a slow load look like a broken/blank tab).
    load_started = Signal()
    load_finished = Signal()
    taxon_selected = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._db_path: str = ""
        self._samples: List[str] = []
        self._candidates = []
        self._worker: Optional[_LoadWorker] = None
        self._current_sample_id: Optional[str] = None
        self._build_ui()
        # Prevent the wide table from forcing the right dock to expand on first load.
        self.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Preferred)

    def sizeHint(self):
        # Was 340px -- too narrow for the filter/summary row to lay out without
        # the status label ("155 candidates...") overflowing its container
        # (2026-07-23 text-overrun finding).
        return QSize(720, 420)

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

        # No separate "Sample:"/"Kingdom:"/"Genome type:"/"Min tier:" labels --
        # each combo's own default entry ("All samples"/"All kingdoms"/"All
        # types"/"Any tier") already conveys what it filters, so a standalone
        # label was pure redundancy and the literal cause of header overlap
        # at narrower panel widths (2026-07-24 finding). The meaning is still
        # discoverable via tooltip for anyone who wants it spelled out.
        self._sample_combo = QComboBox()
        self._sample_combo.addItem("All samples")
        self._sample_combo.setMinimumWidth(140)
        self._sample_combo.setToolTip("Filter assembly candidates to one sample, or show all samples combined.")
        filter_row.addWidget(self._sample_combo)

        self._kingdom_combo = QComboBox()
        for opt in _KINGDOM_OPTIONS:
            self._kingdom_combo.addItem(opt)
        self._kingdom_combo.setToolTip("Filter assembly candidates by kingdom.")
        filter_row.addWidget(self._kingdom_combo)

        self._genome_type_combo = QComboBox()
        for opt in _GENOME_TYPE_OPTIONS:
            self._genome_type_combo.addItem(opt)
        self._genome_type_combo.setToolTip(
            "Filter by reference genome type (mitochondrial, chloroplast, bacterial, nuclear)."
        )
        filter_row.addWidget(self._genome_type_combo)

        self._min_tier_combo = QComboBox()
        for opt in _MIN_TIER_OPTIONS:
            self._min_tier_combo.addItem(opt)
        self._min_tier_combo.setToolTip("Only show candidates at or above this assembly-readiness tier.")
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
            tip = _TIER_SUMMARY_TOOLTIPS.get(tier)
            if tip:
                lbl.setToolTip(tip)
            summary_lay.addWidget(lbl)
            self._tier_labels[tier] = lbl
        summary_lay.addStretch()
        self._status_lbl = QLabel("")
        self._status_lbl.setStyleSheet("color: #888;")
        # Was a single unwrapped line -- "155 candidates..." overflowed its
        # container at typical dock widths (2026-07-23 text-overrun finding).
        self._status_lbl.setWordWrap(True)
        self._status_lbl.setMinimumWidth(0)
        summary_lay.addWidget(self._status_lbl, 1)
        lay.addWidget(self._summary_frame)

        # ── Tree ──────────────────────────────────────────────────────────────
        # QTreeWidget (not QTableWidget) so each species-level candidate can
        # expand to reveal genus/family lineage stats as child rows (2026-07-23:
        # "within the species level candidate, you can click on it, and a few
        # sub rows appear below showing the stats for reads to the species,
        # genus, and family ranks"). Genus/family stats are fetched lazily on
        # first expand (_on_item_expanded), not eagerly for every row up front.
        self._table = QTreeWidget()
        self._table.setColumnCount(len(_COLUMNS))
        self._table.setHeaderLabels([c[0] for c in _COLUMNS])
        for col, (header, _, _, _) in enumerate(_COLUMNS):
            tip = _COLUMN_TOOLTIPS.get(header)
            if tip:
                self._table.headerItem().setToolTip(col, tip)
        header = self._table.header()
        header.setSectionResizeMode(QHeaderView.Interactive)
        header.setStretchLastSection(True)
        # Elide overflowing header/cell text with "…" instead of silently
        # clipping/overlapping the next column (2026-07-23 text-overrun finding).
        self._table.setTextElideMode(Qt.ElideRight)
        self._table.setSelectionBehavior(QTreeWidget.SelectRows)
        self._table.setEditTriggers(QTreeWidget.NoEditTriggers)
        self._table.setAlternatingRowColors(True)
        self._table.setSortingEnabled(True)
        self._table.setRootIsDecorated(True)  # show expand arrows
        self._table.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Expanding)
        self._table.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        for col, (_, _, width, _) in enumerate(_COLUMNS):
            self._table.setColumnWidth(col, width)
        self._table.itemExpanded.connect(self._on_item_expanded)
        self._table.itemClicked.connect(self._on_item_clicked)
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
        self._current_sample_id = sample_id  # reused by _on_item_expanded's lazy lineage fetch

        kingdom_text = self._kingdom_combo.currentText()
        kingdom = _KINGDOM_FILTER_MAP.get(kingdom_text) if kingdom_text != "All kingdoms" else None

        gtype_text = self._genome_type_combo.currentText()
        genome_type = None if gtype_text == "All types" else gtype_text

        min_tier = _MIN_TIER_MAP.get(self._min_tier_combo.currentText(), "D")

        self._status_lbl.setText("Loading…")
        self._refresh_btn.setEnabled(False)
        self.load_started.emit()
        QApplication.processEvents()

        self._worker = _LoadWorker(
            self._db_path, sample_id, kingdom, genome_type, min_tier
        )
        self._worker.finished.connect(self._on_loaded)
        self._worker.start()

    def _on_loaded(self, candidates: list, error: str) -> None:
        self._refresh_btn.setEnabled(True)
        self.load_finished.emit()
        if error:
            self._status_lbl.setText(f"Error: {error}")
            return
        self._candidates = candidates
        self._populate_table(candidates)
        self._update_summary(candidates)
        count = len(candidates)
        self._status_lbl.setText(f"{count} candidate{'s' if count != 1 else ''}")

    def _populate_tree_item(self, item, cand) -> None:
        """Fill in one QTreeWidgetItem's columns from an AssemblyCandidate --
        shared by top-level species rows and genus/family lineage sub-rows."""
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

            item.setText(col, text)
            item.setTextAlignment(col, align | Qt.AlignVCenter)

            # Tier column: colored badge, tooltip = this candidate's REAL
            # reason for its tier (not generic boilerplate -- tier_reason is
            # computed per-candidate against its own genome-type thresholds).
            if attr == "tier":
                item.setForeground(col, tier_color)
                f = item.font(col)
                f.setBold(True)
                item.setFont(col, f)
                reason = getattr(cand, "tier_reason", "")
                if reason:
                    item.setToolTip(col, f"Tier {tier}: {reason}")

            # Competitive flag: prefix taxon name
            if attr == "taxon_name" and getattr(cand, "competitive_flag", False):
                item.setText(col, f"⚠ {text}")
                item.setToolTip(col, "Competitive mapping: multiple species in same genus — "
                                "do not assemble independently.")

            # DB scope note as tooltip on genome_type column
            if attr == "genome_type" and getattr(cand, "db_scope_note", ""):
                item.setToolTip(col, cand.db_scope_note)

            # Assembly notes tooltip on Notes column
            if attr == "tier_reason":
                notes = getattr(cand, "assembly_notes", [])
                if notes:
                    item.setToolTip(col, "\n".join(notes))

    def _populate_table(self, candidates: list) -> None:
        self._table.setSortingEnabled(False)
        self._table.clear()

        if not candidates:
            self._table.hide()
            self._placeholder.show()
            return

        self._placeholder.hide()
        self._table.show()

        taxon_col = [i for i, (_, attr, _, _) in enumerate(_COLUMNS) if attr == "taxon_name"][0]
        for cand in candidates:
            item = QTreeWidgetItem(self._table)
            self._populate_tree_item(item, cand)
            # Species candidate's own taxid, for the lazy genus/family fetch on
            # expand -- distinct from the lineage sub-rows' own data below.
            item.setData(taxon_col, Qt.UserRole, cand.taxon_id)
            item.setData(taxon_col, Qt.UserRole + 1, "species")
            # A dummy child makes the expand arrow appear without eagerly
            # querying genus/family stats for every candidate up front --
            # real data replaces it the first time this row is expanded.
            dummy = QTreeWidgetItem(["Loading…"])
            dummy.setData(taxon_col, Qt.UserRole + 1, "dummy")
            item.addChild(dummy)

        self._table.setSortingEnabled(True)
        self._table.sortByColumn(4, Qt.AscendingOrder)  # sort by tier

    def _on_item_expanded(self, item) -> None:
        """Lazily fetch genus/family lineage stats for a species row the
        FIRST time it's expanded -- replaces the dummy "Loading…" child.
        Genus/family stats already exist as their own `summary` rows (the
        same mechanism species_only= filters OUT of the main list), so this
        is a lookup, not new aggregation -- see get_lineage_assembly_stats()."""
        taxon_col = [i for i, (_, attr, _, _) in enumerate(_COLUMNS) if attr == "taxon_name"][0]
        taxid = item.data(taxon_col, Qt.UserRole)
        level = item.data(taxon_col, Qt.UserRole + 1)
        if level != "species" or not taxid or not self._db_path:
            return
        # Only the un-resolved dummy child ("dummy" marker) triggers a fetch --
        # already-resolved rows (real genus/family children, or the
        # "no data"/error placeholder) must not be re-queried on every
        # collapse/re-expand.
        if item.childCount() != 1 or item.child(0).data(taxon_col, Qt.UserRole + 1) != "dummy":
            return
        item.child(0).setData(taxon_col, Qt.UserRole + 1, "fetching")  # guard against re-entrancy
        try:
            from fillet.assembly_readiness import get_lineage_assembly_stats
            stats = get_lineage_assembly_stats(
                self._db_path, taxid, sample_id=self._current_sample_id,
            )
        except Exception as exc:
            item.takeChildren()
            err_item = QTreeWidgetItem([f"Error loading lineage stats: {exc}"])
            item.addChild(err_item)
            return

        item.takeChildren()
        for level_name, cand in (("genus", stats.get("genus")), ("family", stats.get("family"))):
            if cand is None:
                continue
            child = QTreeWidgetItem()
            self._populate_tree_item(child, cand)
            child.setText(taxon_col, f"↳ {level_name.title()}: {cand.taxon_name}")
            child.setData(taxon_col, Qt.UserRole, cand.taxon_id)
            child.setData(taxon_col, Qt.UserRole + 1, level_name)
            item.addChild(child)
        if item.childCount() == 0:
            no_data = QTreeWidgetItem(["No genus/family-level data for this lineage"])
            item.addChild(no_data)

    def _on_item_clicked(self, item, _column: int) -> None:
        """Clicking any species/genus/family row selects that same taxon in
        the main tree (2026-07-24: Assembly Candidates was one of the few
        panels not wired to _show_taxid_in_tree, unlike top_table/krona/
        detail/top_taxa/bookmarks)."""
        taxon_col = [i for i, (_, attr, _, _) in enumerate(_COLUMNS) if attr == "taxon_name"][0]
        taxid = item.data(taxon_col, Qt.UserRole)
        if taxid:
            self.taxon_selected.emit(str(taxid))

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
