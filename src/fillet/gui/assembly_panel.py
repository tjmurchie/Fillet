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
from qtpy.QtGui import QColor, QFont

from .explainer_widgets import ExplainerButton   # W41a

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
# "Assembly readiness" (A-D) is a different thing from the evidence tier (the T badge, tiers 1-6): it says whether a taxon
# has enough reads to try assembling a genome, not how strong the evidence for the call is.
_MIN_TIER_OPTIONS = ["Any readiness", "A only", "A or B", "A, B, or C"]
_MIN_TIER_MAP = {
    "Any readiness": "D",
    "Any tier": "D",   # legacy label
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
    ("Readiness",      "tier",                      70, Qt.AlignCenter),
    ("Direct reads",   "direct_reads",              90, Qt.AlignRight),
    ("Est. depth",     "est_depth",                 80, Qt.AlignRight),
    ("Est. breadth%",  "est_breadth_pct",           90, Qt.AlignRight),
    ("Windows",        "n_covered_windows",         70, Qt.AlignRight),
    ("Stk conc.",      "stack_concentration",        70, Qt.AlignRight),
    ("Comp. auth.",    "composite_authenticity",    80, Qt.AlignRight),
    ("Notes",          "tier_reason",              200, Qt.AlignLeft),
]

# Columns whose values are real numbers, not text -- used by _NumericTreeItem
# below to sort numerically instead of lexicographically ('1000' < '9' as
# strings), defeating this panel's main use case (finding the best assembly
# candidates by depth/breadth/read count). Same bug class, same fix pattern
# (a QTreeWidgetItem.__lt__ override comparing a stashed UserRole numeric
# value) already proven in main_window.py's TaxaDataTable._render()/
# _NumericItem for the equivalent QTableWidget case.
_NUMERIC_COLUMNS = frozenset(
    i for i, (_, attr, _, _) in enumerate(_COLUMNS)
    if attr in ("direct_reads", "est_depth", "est_breadth_pct",
                "n_covered_windows", "stack_concentration", "composite_authenticity")
)


class _NumericTreeItem(QTreeWidgetItem):
    """QTreeWidgetItem that sorts numeric columns (see _NUMERIC_COLUMNS)
    using their stashed Qt.UserRole value instead of lexicographic text."""

    def __lt__(self, other: QTreeWidgetItem) -> bool:
        tree = self.treeWidget()
        col = tree.sortColumn() if tree is not None else 0
        if col in _NUMERIC_COLUMNS:
            try:
                return float(self.data(col, Qt.UserRole) or 0) < float(other.data(col, Qt.UserRole) or 0)
            except (ValueError, TypeError):
                pass
        return super().__lt__(other)

# Header tooltips, one per column above.
_COLUMN_TOOLTIPS: Dict[str, str] = {
    "Taxon": "Taxon name this candidate refers to.",
    "Rank": "Taxonomic rank of this candidate (species, subspecies, strain, etc.).",
    "Kingdom": "Broad kingdom grouping used to filter candidates "
               "(bacteria/archaea/fungi/plants/animals).",
    "Genome type": "Genome compartment this candidate's reads/reference map to: "
                   "mito, chloroplast, bacteria, or nuclear.",
    "Readiness": "Assembly readiness (A-D): can a genome be assembled from this taxon's reads? Not the evidence tier "
                 "(T badge, tiers 1-6), which rates the evidence for the call. Judged from the exact base-level coverage of the primary "
                 "reference (all of this taxon's direct reads): A = at least 80% of the reference covered "
                 "at >=3x depth; B = >=80% at >=1x or >=50% at >=3x (not A); C = >=50% at >=1x (not A or B); "
                 "D = less than 50% at >=1x (not a candidate); ? = coverage not evaluated. "
                 "Hover a Readiness cell for the specific numbers THIS candidate got.",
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
    "Comp. auth.": "Composite evidence score for this candidate "
                   "(combines breadth, damage, posterior, and other signals). A guide, not a verdict on whether the DNA is ancient.",
    "Notes": "The specific reason this candidate received its readiness grade (thresholds it "
             "did or didn't meet), plus any competitive-mapping or DB-scope caveats.",
}

# Per-tier tooltips for the summary-strip labels (Readiness A: N, Readiness B: N, ...) --
# same wording as the "Tier" column header tooltip above and the competitive-
# mapping note used on the Taxon column, just split one-tier-at-a-time so it
# reads naturally as a single-tier tooltip instead of re-deriving new wording
# that could drift out of sync with the per-candidate/per-column text.
_TIER_SUMMARY_TOOLTIPS: Dict[str, str] = {
    "A": "Assembly readiness A: >=80% of the reference covered at >=3x depth.",
    "B": "Assembly readiness B: >=80% of the reference at >=1x, or >=50% at >=3x (not A).",
    "C": "Assembly readiness C: >=50% of the reference at >=1x (not A/B).",
    "D": "Assembly readiness D: <50% of the reference covered at >=1x (not a candidate).",
    "COMPETITIVE": "Competitive mapping: multiple species in the same genus compete for "
                   "reads -- do not assemble independently.",
}


# ── Background loader ─────────────────────────────────────────────────────────
class _LoadWorker(QThread):
    finished = Signal(list, str)  # candidates list, error message
    # W59: cache state (before the load), lazy-path progress and streamed rows.
    cache_state = Signal(dict)
    progress = Signal(int, int, str)        # done, total, note
    rows_ready = Signal(list, str)          # candidates, stage ("provisional" | "refined")

    def __init__(self, db_path: str, sample_id: Optional[str],
                 kingdom: Optional[str], genome_type: Optional[str],
                 min_tier: str):
        super().__init__()
        self._db = db_path
        self._sample_id = sample_id
        self._kingdom = kingdom
        self._genome_type = genome_type
        self._min_tier = min_tier
        self._cancelled = False

    def cancel(self) -> None:
        """Cooperative cancel (W56): polled by the SQL progress handler."""
        self._cancelled = True

    def run(self) -> None:
        try:
            from fillet.assembly_readiness import (
                get_assembly_candidates, LoadCancelled, assembly_cache_status)
            # W59: tell the panel at once whether a precomputed cache is available (banner).
            try:
                self.cache_state.emit(assembly_cache_status(self._db))
            except Exception:
                self.cache_state.emit({"state": "absent", "reason": "cache state unavailable"})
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
                cancel_check=lambda: self._cancelled,
                progress_cb=lambda d, t, n: self.progress.emit(d, t, n),
                row_cb=lambda rows, stage: self.rows_ready.emit(rows, stage),
            )
            self.finished.emit(candidates, "")
        except Exception as exc:  # incl. LoadCancelled (stale result is ignored by the panel)
            self.finished.emit([], f"{type(exc).__name__}: {exc}" if str(exc) else type(exc).__name__)


class _BuildCacheWorker(QThread):
    """Runs the same builder as `fillet add-gui-cache FILE --only assembly` (sidecar) in the background."""
    progress = Signal(int, int, str)
    done = Signal(str, str)     # status ("built"/"skipped"/"error"/...), message

    def __init__(self, db_path: str, force: bool = True):
        super().__init__()
        self._db = db_path
        self._force = force
        import threading
        self._cancel = threading.Event()

    def cancel(self) -> None:
        self._cancel.set()

    def run(self) -> None:
        try:
            from fillet import gui_cache
            rep = gui_cache.build_assembly_from_file(
                self._db, gui_cache.BuildOptions(threads=2, force=self._force),
                progress=lambda d, t, n: self.progress.emit(d, t, n), cancel=self._cancel)
            if rep.status == "built" and not self._cancel.is_set():
                # the Alignment tab's top-500 lists are index-only and cheap: build them in the same click
                try:
                    gui_cache.build_topn_from_file(
                        self._db, gui_cache.BuildOptions(force=self._force),
                        progress=lambda d, t, n: self.progress.emit(d, t, n), cancel=self._cancel)
                except Exception:
                    pass
            self.done.emit(rep.status, rep.message)
        except Exception as exc:
            self.done.emit("error", f"{type(exc).__name__}: {exc}")


class _LineageLoadWorker(QThread):
    """Background worker for the lazy genus/family lineage lookup fired by
    expanding a species row (see AssemblyPanel._on_item_expanded). Mirrors
    _LoadWorker's shape so the same load_started/load_finished wiring covers
    both -- without this, expanding a row called get_lineage_assembly_stats()
    synchronously on the Qt main thread and froze the whole GUI for however
    long that lookup took, with no "Loading…" cue at all (2026-09-12)."""
    finished = Signal(dict, str)  # lineage stats dict ({"genus": ..., "family": ...}), error message

    def __init__(self, db_path: str, taxid, sample_id: Optional[str]):
        super().__init__()
        self._db = db_path
        self._taxid = taxid
        self._sample_id = sample_id

    def run(self) -> None:
        try:
            from fillet.assembly_readiness import get_lineage_assembly_stats
            stats = get_lineage_assembly_stats(
                self._db, self._taxid, sample_id=self._sample_id,
            )
            self.finished.emit(stats, "")
        except Exception as exc:
            self.finished.emit({}, str(exc))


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
        # Keeps strong refs to in-flight main-load workers so they aren't
        # garbage-collected mid-run if `self._worker` gets reassigned to a
        # newer dispatch before an older one has actually finished -- mirrors
        # `_lineage_workers` below (2026-09-14: a reentrant _refresh() call,
        # triggered from inside another _refresh()'s own processEvents() call
        # -- e.g. a queued Refresh click for a different sample landing mid-
        # load -- can overwrite `self._worker` while the superseded worker is
        # still actually running; with no other reference kept, Qt aborts
        # with "QThread: Destroyed while thread is still running" the moment
        # the orphaned wrapper is garbage-collected -- reproduced directly).
        self._workers: List[_LoadWorker] = []
        from .load_guard import LoadSlot
        self._slot = LoadSlot()  # W56: supersede/cancel bookkeeping
        self._loading = False
        self._current_sample_id: Optional[str] = None
        # Cache of the full (unfiltered-by-kingdom/genome_type/min_tier)
        # per-sample candidate list, keyed by sample_id -- those 3 filters
        # never alter the SQL query (only sample_id does), so re-filtering
        # a cache hit in memory avoids re-dispatching the whole worker/query
        # just because a filter dropdown changed (see _refresh/M23 2026-09-12).
        self._full_candidates_by_sample: Dict[Optional[str], list] = {}
        self._pending_sample_id: Optional[str] = None
        # Keeps strong refs to in-flight lineage workers so they aren't
        # garbage-collected mid-run; multiple species rows can be expanded
        # (and thus fetching) concurrently.
        self._lineage_workers: List[_LineageLoadWorker] = []
        # Bumped by _populate_table() every time the tree is rebuilt. A
        # lineage worker started via _on_item_expanded() captures the
        # generation active when IT started; if the tree gets rebuilt
        # (Refresh, a filter/sample change, set_data()/set_db_path()) while
        # that worker is still in flight, Qt deletes the C++-side
        # QTreeWidgetItem the worker's finished-callback closure holds --
        # touching it afterward would raise "wrapped C/C++ object ... has
        # been deleted" (2026-09-13 regression found in C2's own review,
        # made easier to hit in practice by M23's caching making refreshes
        # faster). The callback checks its captured generation against the
        # current one and no-ops if the tree has since moved on.
        self._tree_generation: int = 0
        # W59: cache banner + streaming state.
        self._cache_state: Dict = {}
        self._stream_items: Dict[str, object] = {}
        self._streaming = False
        self._build_worker: Optional[_BuildCacheWorker] = None
        self._build_workers: List[_BuildCacheWorker] = []
        self._build_ui()
        # Prevent the wide table from forcing the right dock to expand on first load.
        self.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Preferred)

    def shutdown(self) -> None:
        """Cancel every in-flight load and wait briefly (teardown/tests)."""
        self._slot.cancel_all()
        self._slot.wait_all(3000)
        for w in list(self._build_workers):
            try:
                w.cancel()
                w.wait(3000)
            except Exception:
                pass
        for w in list(self._lineage_workers):
            try:
                w.wait(3000)
            except Exception:
                pass

    def sizeHint(self):
        # Was 340px -- too narrow for the filter/summary row to lay out without
        # the status label ("155 candidates...") overflowing its container
        # (2026-07-23 text-overrun finding).
        # 1.1.1: the preferred width must not drive the Taxon-details dock (it was 720 px = the whole dock at startup);
        # the panel scrolls/elides below this, and minimumSizeHint() still guards the filter row.
        return QSize(360, 420)

    def minimumSizeHint(self):
        return QSize(200, 160)

    # ── Public API ────────────────────────────────────────────────────────────

    def set_db_path(self, db_path: str) -> None:
        self._db_path = db_path
        # A (possibly different) database invalidates any previously cached
        # per-sample candidate lists -- a same-named sample_id in a new db
        # could refer to completely different data.
        self._full_candidates_by_sample = {}
        self._sample_combo.clear()
        self._sample_combo.addItem("All samples")
        if self._samples:
            for s in self._samples:
                self._sample_combo.addItem(s)
        self._refresh()

    def set_data(self, tree_data, samples: List[str], sample_colors: Dict[str, QColor],
                 active_samples=None) -> None:
        self._samples = list(samples)
        # New tree data can mean the underlying stats changed too -- don't
        # keep serving a stale cached candidate list (see set_db_path above).
        self._full_candidates_by_sample = {}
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
        self._min_tier_combo.setToolTip("Only show candidates at or above this assembly readiness (A is best; see the Readiness column header).")
        filter_row.addWidget(self._min_tier_combo)
        filter_row.addWidget(ExplainerButton("assembly.readiness"))      # W41a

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

        # ── Cache banner (W59) ────────────────────────────────────────────────
        self._cache_banner = QFrame()
        self._cache_banner.setFrameShape(QFrame.StyledPanel)
        self._cache_banner.setStyleSheet("QFrame { background: #3a3320; } QLabel { color: #f0d890; }")
        _bl = QHBoxLayout(self._cache_banner)
        _bl.setContentsMargins(8, 4, 8, 4)
        self._cache_banner_lbl = QLabel("")
        self._cache_banner_lbl.setWordWrap(True)
        _bl.addWidget(self._cache_banner_lbl, 1)
        self._build_cache_btn = QPushButton("Build cache (sidecar)")
        self._build_cache_btn.setToolTip(
            "Precompute this tab's table once (same as `fillet add-gui-cache FILE`) into a "
            "'<file>.guicache' sidecar next to the .fillet. The original file is not modified; "
            "next time this tab opens instantly.")
        self._build_cache_btn.clicked.connect(self._on_build_cache_clicked)
        _bl.addWidget(self._build_cache_btn)
        lay.addWidget(self._cache_banner)
        self._cache_banner.hide()

        # ── Summary strip ─────────────────────────────────────────────────────
        self._summary_frame = QFrame()
        self._summary_frame.setFrameShape(QFrame.StyledPanel)
        summary_lay = QHBoxLayout(self._summary_frame)
        summary_lay.setContentsMargins(8, 4, 8, 4)
        summary_lay.setSpacing(16)
        self._tier_labels: Dict[str, QLabel] = {}
        for tier in _TIER_ORDER:
            lbl = QLabel(f"{'COMP' if tier == 'COMPETITIVE' else 'Readiness ' + tier}: —")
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
        # W56: NEVER bail out because an older worker is still running (that
        # made Refresh a silent no-op after an abandoned long load).  A
        # refresh always supersedes: the old worker is cancelled (cooperative,
        # SQL progress handler) and its late result is ignored by token.

        sample_text = self._sample_combo.currentText()
        sample_id = None if sample_text == "All samples" else sample_text
        self._current_sample_id = sample_id  # reused by _on_item_expanded's lazy lineage fetch

        kingdom_text = self._kingdom_combo.currentText()
        kingdom = _KINGDOM_FILTER_MAP.get(kingdom_text) if kingdom_text != "All kingdoms" else None

        gtype_text = self._genome_type_combo.currentText()
        genome_type = None if gtype_text == "All types" else gtype_text

        min_tier = _MIN_TIER_MAP.get(self._min_tier_combo.currentText(), "D")

        # kingdom/genome_type/min_tier are pure Python post-filters applied
        # over the SAME per-sample candidate rows -- get_assembly_candidates's
        # SQL query only varies with sample_id (see assembly_readiness.
        # get_assembly_candidates). So if we already fetched the full
        # (unfiltered-by-these-3) list for this sample_id, just re-filter it
        # in memory instead of re-dispatching the worker; only a genuinely
        # new sample_id needs a real re-fetch (M23, 2026-09-12).
        if sample_id in self._full_candidates_by_sample:
            if self._loading:
                self._loading = False
                # A load for another selection is still in flight: abandon it
                # (W56) so its late result can't repaint over this cached view.
                self._slot.cancel_all()
                self._worker = None
                self._refresh_btn.setEnabled(True)
                self.load_finished.emit()
            self._apply_filters_and_display(
                self._full_candidates_by_sample[sample_id], kingdom, genome_type, min_tier
            )
            return

        self._status_lbl.setText("Loading…")
        self._status_lbl.setToolTip("Large files can take a few minutes. Refresh restarts the load; "
                                    "switching samples or tabs does not lose it.")
        # Refresh stays ENABLED (W56): clicking it restarts a fresh load.
        self._refresh_btn.setEnabled(True)
        self.load_started.emit()
        QApplication.processEvents()

        self._pending_sample_id = sample_id
        worker = _LoadWorker(
            # Always fetch the loosest kingdom/genome_type/min_tier so the
            # result is the FULL per-sample candidate list -- narrower
            # selections are applied in memory afterward (see
            # _apply_filters_and_display and the cache check above).
            self._db_path, sample_id, None, None, "D"
        )
        self._worker = worker
        self._workers.append(worker)
        self._slot.begin(worker)  # cancels the previous worker, bumps the token
        self._loading = True
        # Captures THIS dispatch's own sample_id/worker instead of relying on
        # `self._on_loaded` reading back `self._pending_sample_id`/
        # `self._worker` later -- both are shared, mutable instance state
        # that a later reentrant/queued _refresh() call (e.g. a queued
        # Refresh click for a different sample landing inside THIS call's
        # own processEvents() above) can reassign before this worker's
        # finished signal actually arrives. Reading the shared state back at
        # that point mis-files this worker's results under the WRONG (now-
        # current) sample_id; and since the reassignment also drops the only
        # reference to this worker from `self._worker`, letting it be
        # dropped from `self._workers` too would abort with "QThread:
        # Destroyed while thread is still running" if it's still actually
        # running at that point (2026-09-14, reproduced directly).
        worker.finished.connect(
            lambda candidates, error, _sample_id=sample_id, _worker=worker:
                self._on_loaded(candidates, error, _sample_id, _worker)
        )
        # W59: cache state / progress / streamed rows -- all ignored unless THIS worker is still the
        # current one (a superseded load must never repaint).
        self._stream_items = {}
        self._streaming = False
        worker.cache_state.connect(lambda st, _w=worker: self._on_cache_state(st, _w))
        worker.progress.connect(lambda d, t, n, _w=worker: self._on_progress(d, t, n, _w))
        worker.rows_ready.connect(lambda rows, stage, _w=worker: self._on_stream_rows(rows, stage, _w))
        worker.start()

    # ── W59: cache banner, progress, streaming ────────────────────────────────

    def _on_cache_state(self, st: dict, worker=None) -> None:
        if worker is not None and worker is not self._worker:
            return
        self._cache_state = dict(st or {})
        state = self._cache_state.get("state")
        if state == "present":
            self._cache_banner.hide()
            where = "in the file" if self._cache_state.get("where") == "main" else "sidecar"
            self._status_lbl.setToolTip(f"Precomputed assembly cache ({where}): instant load.")
            return
        reason = self._cache_state.get("reason") or ""
        extra = f" ({reason})" if state in ("stale", "partial") and reason else ""
        self._cache_banner_lbl.setText(
            f"No precomputed assembly cache for this file{extra}: computing... "
            "taxa appear as they are read, largest first.")
        self._build_cache_btn.setText("Build cache (sidecar)")
        self._build_cache_btn.setEnabled(True)
        self._cache_banner.show()

    def _on_progress(self, done: int, total: int, note: str, worker=None) -> None:
        if worker is not None and worker is not self._worker:
            return
        if self._cache_banner.isVisible() and self._build_worker is None:
            self._cache_banner_lbl.setText(
                f"No precomputed assembly cache for this file: computing... {note} {done:,}/{total:,} taxa. "
                "Refresh restarts; the whole table is re-sorted when the load completes.")

    def _passes_current_filters(self, cand, pending_ok: bool = False) -> bool:
        from fillet.assembly_readiness import _passes_min_tier
        if pending_ok and cand.tier == "?":
            min_tier_ok = True
        else:
            min_tier_ok = None
        kingdom_text = self._kingdom_combo.currentText()
        kingdom = _KINGDOM_FILTER_MAP.get(kingdom_text) if kingdom_text != "All kingdoms" else None
        gtype_text = self._genome_type_combo.currentText()
        genome_type = None if gtype_text == "All types" else gtype_text
        min_tier = _MIN_TIER_MAP.get(self._min_tier_combo.currentText(), "D")
        if min_tier_ok is None:
            min_tier_ok = _passes_min_tier(cand.tier, min_tier)
        return ((not kingdom or cand.kingdom == kingdom) and (not genome_type or cand.genome_type == genome_type)
                and min_tier_ok)

    def _on_stream_rows(self, rows: list, stage: str, worker=None) -> None:
        """Partial results while the lazy path runs: "provisional" = every taxon at once from the summary
        table (tier only where the file stores coverage), then "refined" batches as each taxon's reference and
        exact coverage are read (largest first).  Upserts rows in place; the final result replaces the table."""
        if worker is not None and worker is not self._worker:
            return
        if stage == "provisional" or not self._streaming:
            self._tree_generation += 1
            self._table.setSortingEnabled(False)
            self._table.clear()
            self._stream_items = {}
            self._streaming = True
        taxon_col = [i for i, (_, attr, _, _) in enumerate(_COLUMNS) if attr == "taxon_name"][0]
        self._placeholder.hide()
        self._table.show()
        for cand in rows:
            if not self._passes_current_filters(cand, pending_ok=(stage == "provisional")):
                it = self._stream_items.pop(cand.taxon_id, None)
                if it is not None:
                    idx = self._table.indexOfTopLevelItem(it)
                    if idx >= 0:
                        self._table.takeTopLevelItem(idx)
                continue
            item = self._stream_items.get(cand.taxon_id)
            if item is None:
                item = self._add_candidate_item(cand)
                self._stream_items[cand.taxon_id] = item
            else:
                self._populate_tree_item(item, cand)
        n = len(self._stream_items)
        self._status_lbl.setText(f"{n} candidate{'s' if n != 1 else ''} so far "
                                 f"({'provisional' if stage == 'provisional' else 'refining'}...)")

    def _on_build_cache_clicked(self) -> None:
        """Build (or cancel building) the sidecar cache in a worker, then reload."""
        if not self._db_path:
            return
        if self._build_worker is not None:
            self._build_worker.cancel()
            self._build_cache_btn.setEnabled(False)
            return
        w = _BuildCacheWorker(self._db_path, force=True)
        self._build_worker = w
        self._build_workers.append(w)
        self._build_cache_btn.setText("Cancel build")
        self._cache_banner_lbl.setText("Building the assembly cache (sidecar)... 0%")
        w.progress.connect(self._on_build_progress)
        w.done.connect(lambda status, msg, _w=w: self._on_build_done(status, msg, _w))
        self.load_started.emit()
        w.start()

    def _on_build_progress(self, done: int, total: int, note: str) -> None:
        pct = 100.0 * done / max(1, total)
        self._cache_banner_lbl.setText(f"Building the assembly cache (sidecar)... {note} {pct:.0f}%")

    def _on_build_done(self, status: str, message: str, worker=None) -> None:
        if worker in self._build_workers:
            self._build_workers.remove(worker)
        if worker is self._build_worker:
            self._build_worker = None
        self.load_finished.emit()
        self._build_cache_btn.setEnabled(True)
        self._build_cache_btn.setText("Build cache (sidecar)")
        if status == "built":
            self._cache_banner.hide()
            self._full_candidates_by_sample = {}
            self._refresh()          # now reads the cache: instant
        else:
            self._cache_banner_lbl.setText(f"Cache build {status}: {message}")
            self._cache_banner.show()

    def _on_loaded(self, candidates: list, error: str,
                    sample_id: Optional[str] = None,
                    worker: Optional[_LoadWorker] = None) -> None:
        if worker is not None and worker in self._workers:
            self._workers.remove(worker)
        # `sample_id`/`worker` are what THIS callback was actually dispatched
        # for (captured in _refresh() above) -- unlike reading back
        # `self._pending_sample_id`/`self._worker`, this stays correct even
        # if a newer _refresh() call has since superseded this one.
        is_current = worker is None or worker is self._worker
        if worker is not None:
            self._slot.release(worker)
            if not is_current:
                # Superseded/cancelled load: ignore its result entirely.  The
                # newest load owns the status label, the button and the
                # load_finished signal (W56).  A clean, complete result still
                # pre-warms the per-sample cache.
                if not error:
                    self._full_candidates_by_sample.setdefault(sample_id, candidates)
                return
        self._loading = False
        self._refresh_btn.setEnabled(True)
        self.load_finished.emit()
        if error:
            if is_current:
                self._status_lbl.setText(f"Error: {error}")
            return
        cache_key = sample_id if worker is not None else self._pending_sample_id
        self._full_candidates_by_sample[cache_key] = candidates
        if not is_current:
            # A newer dispatch now owns the visible table -- still worth
            # caching this result (harmless, pre-warms `cache_key` for
            # later), but repainting the table with it now would show the
            # wrong sample's candidates under the CURRENTLY selected sample.
            return

        kingdom_text = self._kingdom_combo.currentText()
        kingdom = _KINGDOM_FILTER_MAP.get(kingdom_text) if kingdom_text != "All kingdoms" else None
        gtype_text = self._genome_type_combo.currentText()
        genome_type = None if gtype_text == "All types" else gtype_text
        min_tier = _MIN_TIER_MAP.get(self._min_tier_combo.currentText(), "D")
        self._apply_filters_and_display(candidates, kingdom, genome_type, min_tier)

    def _apply_filters_and_display(self, full_candidates: list, kingdom: Optional[str],
                                    genome_type: Optional[str], min_tier: str) -> None:
        """Re-filter an already-fetched full candidate list by kingdom/
        genome_type/min_tier -- the same post-filter logic
        get_assembly_candidates() applies server-side, just run locally so
        a filter-only change doesn't need a fresh worker/query (M23)."""
        from fillet.assembly_readiness import _passes_min_tier
        filtered = [
            c for c in full_candidates
            if (not kingdom or c.kingdom == kingdom)
            and (not genome_type or c.genome_type == genome_type)
            and _passes_min_tier(c.tier, min_tier)
        ]
        self._candidates = filtered
        self._populate_table(filtered)
        self._update_summary(filtered)
        count = len(filtered)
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
            if col in _NUMERIC_COLUMNS:
                item.setData(col, Qt.UserRole, val if val is not None else 0)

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
                    item.setToolTip(col, f"Assembly readiness {tier}: {reason}")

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

    def _add_candidate_item(self, cand):
        """Create one top-level species row (shared by the final table and the W59 streaming path)."""
        taxon_col = [i for i, (_, attr, _, _) in enumerate(_COLUMNS) if attr == "taxon_name"][0]
        item = _NumericTreeItem(self._table)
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
        return item

    def _populate_table(self, candidates: list) -> None:
        self._tree_generation += 1
        self._streaming = False
        self._stream_items = {}
        self._table.setSortingEnabled(False)
        self._table.clear()

        if not candidates:
            self._table.hide()
            self._placeholder.show()
            return

        self._placeholder.hide()
        self._table.show()

        for cand in candidates:
            self._add_candidate_item(cand)

        self._table.setSortingEnabled(True)
        self._table.sortByColumn(4, Qt.AscendingOrder)  # sort by tier

    def _on_item_expanded(self, item) -> None:
        """Lazily fetch genus/family lineage stats for a species row the
        FIRST time it's expanded -- replaces the dummy "Loading…" child.
        Genus/family stats already exist as their own `summary` rows (the
        same mechanism species_only= filters OUT of the main list), so this
        is a lookup, not new aggregation -- see get_lineage_assembly_stats().

        Runs on a _LineageLoadWorker QThread (not the Qt main thread) --
        this used to call get_lineage_assembly_stats() synchronously and
        could freeze the whole GUI for minutes with zero visual cue (C2,
        2026-09-12). Wired to the same load_started/load_finished signals
        _refresh() already uses, with a processEvents() call before starting
        so the "Loading…" placeholder can actually paint."""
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

        # Captured BEFORE load_started.emit()/processEvents() -- if that
        # processEvents() call reenters and dispatches a queued event that
        # rebuilds the tree (e.g. a queued Refresh click, trivially fast via
        # M23's cache), `item` is already stale by the time this function
        # continues. Capturing the generation only after processEvents()
        # would match the POST-rebuild generation instead of the one `item`
        # actually belongs to, defeating the whole guard (2026-09-13,
        # independently reproduced regression in adversarial re-review).
        _generation = self._tree_generation

        self.load_started.emit()
        QApplication.processEvents()

        worker = _LineageLoadWorker(self._db_path, taxid, self._current_sample_id)
        self._lineage_workers.append(worker)

        def _on_finished(stats: dict, error: str, _item=item, _worker=worker, _generation=_generation) -> None:
            if _worker in self._lineage_workers:
                self._lineage_workers.remove(_worker)
            self.load_finished.emit()
            if _generation != self._tree_generation:
                # The tree was rebuilt (Refresh, filter/sample change, a
                # set_data()/set_db_path() reload) while this lineage fetch
                # was still in flight -- Qt has already deleted the C++-side
                # QTreeWidgetItem _item points at. Touching it now would
                # raise "wrapped C/C++ object of type QTreeWidgetItem has
                # been deleted"; the result is simply stale, so drop it.
                return
            if error:
                _item.takeChildren()
                err_item = QTreeWidgetItem([f"Error loading lineage stats: {error}"])
                _item.addChild(err_item)
                return

            _item.takeChildren()
            for level_name, cand in (("genus", stats.get("genus")), ("family", stats.get("family"))):
                if cand is None:
                    continue
                child = _NumericTreeItem()
                self._populate_tree_item(child, cand)
                child.setText(taxon_col, f"↳ {level_name.title()}: {cand.taxon_name}")
                child.setData(taxon_col, Qt.UserRole, cand.taxon_id)
                child.setData(taxon_col, Qt.UserRole + 1, level_name)
                _item.addChild(child)
            if _item.childCount() == 0:
                no_data = QTreeWidgetItem(["No genus/family-level data for this lineage"])
                _item.addChild(no_data)

        worker.finished.connect(_on_finished)
        worker.start()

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
            label = "COMP" if tier == "COMPETITIVE" else f"Readiness {tier}"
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
