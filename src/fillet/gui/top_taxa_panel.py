"""TopTaxaPanel — kingdom-grouped top-taxa drill-down for the right detail dock.

Shows an expandable family -> genus -> species tree per kingdom, cross-linked
with the tree view. Populated from the in-memory tree payload whenever a DB is
loaded or the selection changes; a species-level row's own genus/family
assembly-readiness lineage stats (assembly_readiness.get_lineage_assembly_stats)
are fetched lazily on first expand, mirroring gui/assembly_panel.py's
identical species-row expand mechanic one tier deeper.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Set, Tuple

try:
    from qtpy.QtWidgets import (
        QWidget, QVBoxLayout, QHBoxLayout, QLabel, QScrollArea, QFrame,
        QLineEdit, QSizePolicy, QPushButton, QComboBox, QGridLayout,
        QTreeWidget, QTreeWidgetItem, QHeaderView, QAbstractItemView, QApplication,
        QSlider,
    )
    from qtpy.QtGui import QColor, QFont, QBrush, QCursor
    from qtpy.QtCore import Qt, Signal, QTimer, QObject, QThread, QEvent, QSettings
except ImportError:
    raise


class _AsmStatsWorker(QObject):
    """Runs get_lineage_assembly_stats off the GUI thread (it opens its own read-only connection)."""
    done = Signal(int, object, str)       # token, stats dict | None, error text

    def __init__(self, db_path: str, taxid: str, token: int):
        super().__init__()
        self._db_path, self._taxid, self._token = db_path, taxid, token

    def run(self) -> None:
        try:
            from fillet.assembly_readiness import get_lineage_assembly_stats
            stats = get_lineage_assembly_stats(self._db_path, self._taxid)
            self.done.emit(self._token, stats, "")
        except Exception as exc:          # reported on the row, never raised into the event loop
            self.done.emit(self._token, None, str(exc))

from .explainer_widgets import ExplainerButton   # W41a
from .tree_graphics import _AUTH_TIER_COLORS
from ..authenticity_spokes import TIER_SHORT as _TIER_SHORT, node_tier_short as _node_tier_short
from ..tier_symbols import TEXT_GLYPHS as _TEXT_GLYPHS, tier_icon as _tier_icon

# ── taxonomy helpers ──────────────────────────────────────────────────────────

# Superkingdom / sub-kingdom taxids (order = display order)
_KINGDOMS: List[Tuple[str, str, str]] = [
    # (display_name, taxid, colour_hex)
    ("Bacteria",         "2",     "#2ecc71"),
    ("Animals",          "33208", "#e87030"),  # Metazoa
    ("Plants",           "33090", "#44bb88"),  # Viridiplantae
    ("Fungi",            "4751",  "#cc8833"),  # Fungi
    ("Eukaryota",        "2759",  "#3498e0"),  # other eukaryotes (protists etc.)
    ("Archaea",          "2157",  "#c8a010"),
    ("Viruses",          "10239", "#e03838"),
    ("Other",            "",      "#7890a0"),  # catch-all
]

# The rank-cutoff tree ladder: each entry is (display label, matching ranks).
# A taxon's tier is the first entry (walking family -> genus -> species) whose
# rank set contains its own rank -- the DFS in _collect_tier_children() stops
# descending the moment it finds a match, so deeper structure (e.g. a genus
# nested under a family via an intervening subfamily/tribe node) is resolved
# lazily on expand rather than eagerly walked up front.
_RANK_TIERS: List[Tuple[str, Set[str]]] = [
    ("Family", {"family"}),
    ("Genus", {"genus", "subgenus"}),
    ("Species", {
        "species group", "species subgroup", "species", "subspecies",
        "varietas", "forma", "strain", "biotype", "serotype", "serogroup", "morph",
    }),
]

# Reuses the canonical tier palette (tree_graphics.py's _AUTH_TIER_COLORS,
# also matched by analysis_panel.py's own _TIER_COLORS) instead of a separate
# inline dict -- that dict had tier 0 ("Rejected") and tier 5 ("Uncertain")
# swapped relative to every other tier-colour consumer in the GUI, so a
# flagged taxon's row showed a neutral grey badge instead of red.
_TIER_COLORS: Dict[int, "QColor"] = _AUTH_TIER_COLORS
_TIER_BADGES: Dict[int, str] = dict(_TEXT_GLYPHS)   # text fallback (hexagon, pentagon, square, diamond, triangle, X); 6 = flagged (c6), 0 = flagged (c5/legacy)

_C_BG    = "#131a28"
_C_HDR   = "#192030"
_C_TEXT  = "#e6edf3"
_C_DIM   = "#7890a0"
_C_BDR   = "#2c3a4a"
_MAX_PER_KINGDOM = 10
_MAX_CHILDREN = 15  # per expanded parent -- keeps a single expand from dumping hundreds of rows

_COL_HEADERS = ["Name", "Rank", "Reads", "T"]   # "T" = evidence tier badge
_COL_TOOLTIPS = [
    "Taxon name -- click a row to show it in the tree; expand to drill down.",
    "Taxonomic rank (species, genus, family, etc.).",
    "Clade read count: reads assigned to this taxon plus all of its descendants.",
    "T = evidence tier badge (hexagon 1, pentagon 2, square 3, diamond 4, triangle 5, X 6): a yes/no tally of "
    "evidence lines (tier 1 = every assessable line met, strongest; tier 6 = flagged; older files: 0 = flagged). Not an authenticity verdict; "
    "see the spider chart's C and A. Sub-rows show assembly readiness A-D instead (a different scale).",
]

# Column-width sliders (2026-12-07).  Per column: (slider min, slider max, slider value shown while the column is automatic).
# Name is "Stretch" by default and rank/reads/T are "ResizeToContents"; moving a slider overrides that column with a fixed width
# (Name then still grows to fill the dock when the dock is wider than the width asked for), Reset returns every column to automatic.
_COL_SLIDER_RANGES: List[Tuple[int, int, int]] = [(60, 400, 160), (30, 160, 60), (30, 120, 50), (18, 60, 28)]
_COL_WIDTHS_KEY = "topTaxa/columnWidths"        # "name=200,rank=70" -- only the columns the user has overridden


def _encode_widths(widths: Dict[int, int]) -> str:
    return ",".join(f"{_COL_HEADERS[c].lower()}={int(w)}" for c, w in sorted(widths.items()) if 0 <= c < len(_COL_HEADERS))


def _decode_widths(text) -> Dict[int, int]:
    out: Dict[int, int] = {}
    names = [h.lower() for h in _COL_HEADERS]
    for part in str(text or "").split(","):
        key, _, val = part.partition("=")
        key = key.strip().lower()
        try:
            w = int(val)
        except ValueError:
            continue
        if key in names:
            col = names.index(key)
            lo, hi, _d = _COL_SLIDER_RANGES[col]
            out[col] = max(lo, min(hi, w))
    return out


class _NameFillFilter(QObject):
    """Keeps the Name column at max(chosen width, whatever is left of the viewport) so it still stretches when the dock grows."""

    def __init__(self, panel, tree):
        super().__init__(tree)
        self._panel, self._tree = panel, tree

    def eventFilter(self, obj, ev):
        if ev.type() == QEvent.Resize:
            try:
                self._panel._fit_name_column(self._tree)
            except Exception:
                pass
        return False


# ── panel ─────────────────────────────────────────────────────────────────────

class TopTaxaPanel(QWidget):
    """Kingdom-organised, rank-drilldown top-taxa panel.

    Signals
    -------
    navigate_requested(taxid: str)
        Emitted when the user clicks a row (family/genus/species, or a
        genus/family assembly-stat sub-row) to show it in the tree.
    """

    navigate_requested = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._tree_data: Optional[dict]  = None
        self._samples:   List[str]       = []
        self._filter_text: str           = ""
        self._db_path: str               = ""
        self._rank_cutoff_idx: int       = 0  # index into _RANK_TIERS -- default "Family"
        self._all_rows: Dict[str, List[dict]] = {}   # kingdom → sorted top-level rows
        self._taxid_node_map: Dict[str, dict] = {}   # taxid → raw tree node (for lazy structural expand)
        self.large_reads: int = 20_000               # 2026-12-07: expand guard threshold (main window sets it)
        self._mode_provider = lambda: "always"
        self._stats_token: int = 0
        self._stats_jobs: dict = {}
        self._stats_items: dict = {}
        self._trees: list = []                       # live kingdom trees (column-width sliders resize their headers)
        self._col_widths: Dict[int, int] = {}        # user-chosen fixed widths; absent column = automatic
        self._col_sliders: list = []
        try:
            self._col_widths = _decode_widths(QSettings("TackleBox", "Fillet").value(_COL_WIDTHS_KEY, ""))
        except Exception:
            self._col_widths = {}
        self._build_ui()

    # ── public API ─────────────────────────────────────────────────────────

    def load_tree(self, tree: Optional[dict], samples: List[str]) -> None:
        self._tree_data = tree
        self._samples   = samples or []
        self._taxid_node_map = {}
        if tree:
            _index_nodes_by_taxid(tree, self._taxid_node_map)
        self._rebuild_rows()
        self._refresh_display()

    def set_db_path(self, db_path: str) -> None:
        """Enables the species-tier expand's genus/family assembly-readiness
        lookup (get_lineage_assembly_stats) -- structural family/genus/species
        nesting itself only needs the in-memory tree, not the DB."""
        self._db_path = db_path or ""

    def clear(self) -> None:
        self._tree_data = None
        self._samples   = []
        self._all_rows  = {}
        self._taxid_node_map = {}
        self._refresh_display()

    # ── UI construction ─────────────────────────────────────────────────────

    def _build_ui(self) -> None:
        self.setStyleSheet(f"background: {_C_BG};")
        outer = QVBoxLayout(self)
        outer.setContentsMargins(4, 4, 4, 4)
        outer.setSpacing(4)

        # Rank-cutoff combo + search bar. No standalone "Filter:" label -- the
        # combo's own current value ("Family"/"Genus"/"Species") already says
        # what it controls, same label-collapsing pattern used for Assembly
        # Candidates' Sample/Kingdom/Genome-type combos.
        search_row = QHBoxLayout()
        search_row.setSpacing(4)
        self._rank_combo = QComboBox()
        for label, _ranks in _RANK_TIERS:
            self._rank_combo.addItem(label)
        self._rank_combo.setCurrentIndex(self._rank_cutoff_idx)
        self._rank_combo.setToolTip(
            "Highest rank shown as a top-level row in each kingdom section -- "
            "expand a row to drill down toward species."
        )
        self._rank_combo.setMinimumWidth(80)
        self._rank_combo.currentIndexChanged.connect(self._on_rank_cutoff_changed)
        search_row.addWidget(self._rank_combo)

        self._search = QLineEdit()
        self._search.setPlaceholderText("search top taxa…")
        self._search.setStyleSheet(
            f"background: #192030; color: {_C_TEXT}; border: 1px solid {_C_BDR}; "
            "border-radius: 3px; font-size: 8pt; padding: 2px 4px;"
        )
        self._search.textChanged.connect(self._on_search)
        search_row.addWidget(self._search, 1)
        self._cols_btn = QPushButton("Columns")
        self._cols_btn.setCheckable(True)
        self._cols_btn.setToolTip("Show sliders to set the width of each column (you can also drag the header edges).")
        self._cols_btn.setStyleSheet(
            f"QPushButton {{ background: {_C_HDR}; color: {_C_TEXT}; border: 1px solid {_C_BDR}; border-radius: 3px; "
            "font-size: 8pt; padding: 2px 6px; } "
            f"QPushButton:checked {{ background: {_C_BDR}; }}"
        )
        self._cols_btn.toggled.connect(lambda on: self._cols_row.setVisible(bool(on)))
        search_row.addWidget(self._cols_btn)
        search_row.addWidget(ExplainerButton("toptaxa.table"))      # W41a
        outer.addLayout(search_row)

        # Collapsible column-width row: one slider per column + Reset.
        self._cols_row = QFrame()
        self._cols_row.setStyleSheet(
            f"QFrame {{ background: {_C_HDR}; border: 1px solid {_C_BDR}; border-radius: 3px; }} "
            f"QLabel {{ color: {_C_DIM}; font-size: 7pt; border: none; background: transparent; }}"
        )
        grid = QGridLayout(self._cols_row)
        grid.setContentsMargins(4, 2, 4, 2)
        grid.setSpacing(4)
        for col, (lo, hi, dflt) in enumerate(_COL_SLIDER_RANGES):
            lbl = QLabel(_COL_HEADERS[col])
            lbl.setToolTip(_COL_TOOLTIPS[col])
            sl = QSlider(Qt.Horizontal)
            sl.setRange(lo, hi)
            sl.setValue(self._col_widths.get(col, dflt))
            sl.setToolTip(f"Width of the {_COL_HEADERS[col]} column in pixels ({lo}-{hi}). Reset returns it to automatic.")
            sl.setMinimumWidth(30)
            sl.valueChanged.connect(lambda v, c=col: self._on_col_slider(c, v))
            grid.addWidget(lbl, col // 2, (col % 2) * 2)
            grid.addWidget(sl, col // 2, (col % 2) * 2 + 1)
            self._col_sliders.append(sl)
        self._reset_btn = QPushButton("Reset")
        self._reset_btn.setToolTip("Return every column to its automatic width.")
        self._reset_btn.setStyleSheet(
            f"QPushButton {{ background: {_C_BG}; color: {_C_TEXT}; border: 1px solid {_C_BDR}; border-radius: 3px; "
            "font-size: 7pt; padding: 1px 5px; }"
        )
        self._reset_btn.clicked.connect(self.reset_column_widths)
        grid.addWidget(self._reset_btn, 0, 4, 2, 1)
        self._cols_row.setVisible(bool(self._col_widths))
        self._cols_btn.setChecked(bool(self._col_widths))
        outer.addWidget(self._cols_row)

        # Scroll area contains kingdom sections
        self._scroll = QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._scroll.setFrameShape(QFrame.NoFrame)
        self._scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self._scroll.setStyleSheet("background: transparent;")
        outer.addWidget(self._scroll)

        # Initial placeholder
        self._content = QWidget()
        self._content.setStyleSheet(f"background: {_C_BG};")
        self._scroll.setWidget(self._content)
        self._show_placeholder("Load a database to see top taxa.")

    # ── data building ───────────────────────────────────────────────────────

    def _on_rank_cutoff_changed(self, idx: int) -> None:
        self._rank_cutoff_idx = idx
        self._rebuild_rows()
        self._refresh_display()

    def _rebuild_rows(self) -> None:
        """Flatten tree -> per-kingdom lists of the CURRENT rank-cutoff tier's
        top-level nodes (default: family). Deeper structure (genus/species)
        is resolved lazily per-row on expand -- see _on_tree_item_expanded."""
        self._all_rows = {k[0]: [] for k in _KINGDOMS}
        if not self._tree_data:
            return

        sk_map: Dict[str, str] = {k[1]: k[0] for k in _KINGDOMS if k[1]}
        top_ranks = _RANK_TIERS[self._rank_cutoff_idx][1]
        flat: List[dict] = []
        _collect_tier_children(self._tree_data, top_ranks, sk_map, "Other", flat)

        buckets: Dict[str, List[dict]] = {k[0]: [] for k in _KINGDOMS}
        for row in flat:
            kname = row.get("_kingdom", "Other")
            buckets.setdefault(kname, []).append(row)

        for kname in buckets:
            sorted_rows = sorted(
                buckets[kname],
                key=lambda r: int((r.get("metrics") or {}).get("hard_reads") or 0),
                reverse=True,
            )
            self._all_rows[kname] = sorted_rows[:_MAX_PER_KINGDOM]

    def _on_search(self, text: str) -> None:
        self._filter_text = text.strip().lower()
        QTimer.singleShot(50, self._refresh_display)

    def _refresh_display(self) -> None:
        self._trees = []
        content = QWidget()
        content.setStyleSheet(f"background: {_C_BG};")
        vbox = QVBoxLayout(content)
        vbox.setContentsMargins(0, 0, 0, 4)
        vbox.setSpacing(2)

        has_any = False
        for kname, ktaxid, kcolor in _KINGDOMS:
            rows = self._all_rows.get(kname, [])
            if self._filter_text:
                rows = [r for r in rows
                        if self._filter_text in (r.get("name") or "").lower()
                        or self._filter_text in (r.get("rank") or "").lower()]
            if not rows:
                continue
            has_any = True
            # Kingdom header
            hdr = self._make_header(kname, kcolor, len(rows))
            vbox.addWidget(hdr)
            # Drill-down tree
            tree = self._make_tree(rows, self._rank_cutoff_idx)
            vbox.addWidget(tree)

        if not has_any:
            if not self._tree_data:
                self._show_placeholder("Load a database to see top taxa.")
            else:
                lbl = QLabel("No taxa match the filter." if self._filter_text
                             else "No taxa found at this rank.")
                lbl.setStyleSheet(f"color: {_C_DIM}; font-style: italic; font-size: 9pt; padding: 8px;")
                vbox.addWidget(lbl)

        vbox.addStretch()
        self._content = content
        self._scroll.setWidget(content)

    def _show_placeholder(self, msg: str) -> None:
        content = QWidget()
        content.setStyleSheet(f"background: {_C_BG};")
        vb = QVBoxLayout(content)
        lbl = QLabel(msg)
        lbl.setStyleSheet(f"color: {_C_DIM}; font-style: italic; font-size: 9pt; padding: 12px;")
        lbl.setWordWrap(True)
        vb.addWidget(lbl)
        vb.addStretch()
        self._content = content
        self._scroll.setWidget(content)

    # ── widget builders ─────────────────────────────────────────────────────

    def _make_header(self, kingdom: str, color: str, n: int) -> QWidget:
        w = QWidget()
        w.setStyleSheet(
            f"background: {_C_HDR}; border-left: 3px solid {color}; "
            "border-radius: 2px; margin: 2px 0 0 0;"
        )
        row = QHBoxLayout(w)
        row.setContentsMargins(8, 3, 8, 3)
        row.setSpacing(6)
        name_lbl = QLabel(kingdom)
        name_lbl.setStyleSheet(
            f"color: {color}; font-size: 9pt; font-weight: bold; background: transparent; border: none;"
        )
        count_lbl = QLabel(f"top {n}")
        count_lbl.setStyleSheet(f"color: {_C_DIM}; font-size: 8pt; background: transparent; border: none;")
        row.addWidget(name_lbl)
        row.addStretch()
        row.addWidget(count_lbl)
        return w

    def _make_tree(self, rows: List[dict], tier_idx: int) -> QTreeWidget:
        tree = QTreeWidget()
        tree.setColumnCount(len(_COL_HEADERS))
        tree.setHeaderLabels(_COL_HEADERS)
        for col, tip in enumerate(_COL_TOOLTIPS):
            tree.headerItem().setToolTip(col, tip)
        tree.setEditTriggers(QAbstractItemView.NoEditTriggers)
        tree.setSelectionBehavior(QAbstractItemView.SelectRows)
        tree.setSelectionMode(QAbstractItemView.SingleSelection)
        tree.setAlternatingRowColors(True)
        tree.setRootIsDecorated(True)
        tree.header().setSectionResizeMode(0, QHeaderView.Stretch)
        tree.header().setSectionResizeMode(1, QHeaderView.ResizeToContents)
        tree.header().setSectionResizeMode(2, QHeaderView.ResizeToContents)
        tree.header().setSectionResizeMode(3, QHeaderView.ResizeToContents)
        tree.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        # W55: this was bare declarations followed by a rule with a literal "}}" -> Qt: "Could not parse stylesheet"
        # (the whole sheet, header styling included, was dropped).  Properly selector-scoped now.
        tree.setStyleSheet(
            f"QTreeWidget {{ font-size: 8pt; color: {_C_TEXT}; background: {_C_BG}; "
            f"alternate-background-color: {_C_HDR}; border: none; }} "
            f"QHeaderView::section {{ background: {_C_HDR}; color: {_C_DIM}; "
            "font-size: 7pt; border: none; padding: 2px; }"
        )
        tree.setUniformRowHeights(True)
        tree.viewport().installEventFilter(_NameFillFilter(self, tree))
        self._trees.append(tree)
        self._apply_widths_to_tree(tree)

        for node in rows:
            item = QTreeWidgetItem(tree)
            self._fill_item(item, node)
            item.setData(0, Qt.UserRole + 1, _RANK_TIERS[tier_idx][0].lower())
            self._add_dummy_child(item)

        tree.itemExpanded.connect(lambda it, ti=tier_idx: self._on_tree_item_expanded(it, ti))
        tree.itemClicked.connect(self._on_row_clicked)
        tree.itemDoubleClicked.connect(self._on_row_dbl_clicked)
        tree.setMinimumHeight(min(len(rows), _MAX_PER_KINGDOM) * 21 + 26)
        return tree

    # ── column-width sliders ─────────────────────────────────────────────────

    def column_widths(self) -> Dict[int, int]:
        """User-chosen fixed widths (column index -> px); columns not listed are automatic."""
        return dict(self._col_widths)

    def _apply_widths_to_tree(self, tree: QTreeWidget) -> None:
        hdr = tree.header()
        for col in range(len(_COL_HEADERS)):
            if col in self._col_widths:
                hdr.setSectionResizeMode(col, QHeaderView.Interactive)
                hdr.resizeSection(col, self._col_widths[col])
            else:
                hdr.setSectionResizeMode(col, QHeaderView.Stretch if col == 0 else QHeaderView.ResizeToContents)
        self._fit_name_column(tree)

    def _fit_name_column(self, tree: QTreeWidget) -> None:
        """With a fixed Name width, let the column still absorb spare viewport width (the Stretch behaviour)."""
        if 0 not in self._col_widths:
            return
        hdr = tree.header()
        others = sum(hdr.sectionSize(c) for c in range(1, hdr.count()))
        want = max(self._col_widths[0], tree.viewport().width() - others)
        if hdr.sectionSize(0) != want:
            hdr.resizeSection(0, want)

    def _on_col_slider(self, col: int, value: int) -> None:
        self._col_widths[col] = int(value)
        self._trees = [t for t in self._trees if _alive(t)]
        for tree in self._trees:
            self._apply_widths_to_tree(tree)
        self._save_widths()

    def reset_column_widths(self) -> None:
        self._col_widths = {}
        for col, sl in enumerate(self._col_sliders):
            sl.blockSignals(True)
            sl.setValue(_COL_SLIDER_RANGES[col][2])
            sl.blockSignals(False)
        self._trees = [t for t in self._trees if _alive(t)]
        for tree in self._trees:
            self._apply_widths_to_tree(tree)
        self._save_widths()

    def _save_widths(self) -> None:
        try:
            st = QSettings("TackleBox", "Fillet")
            if self._col_widths:
                st.setValue(_COL_WIDTHS_KEY, _encode_widths(self._col_widths))
            else:
                st.remove(_COL_WIDTHS_KEY)
            st.sync()
        except Exception:
            pass

    def _add_dummy_child(self, item: QTreeWidgetItem) -> None:
        dummy = QTreeWidgetItem(["Loading…"])
        dummy.setData(0, Qt.UserRole + 1, "dummy")
        item.addChild(dummy)

    def _fill_item(self, item: QTreeWidgetItem, node: dict) -> None:
        """Fill in one row's 4 columns (Name/Rank/Reads/Tier) from a raw tree
        node -- shared by every structural tier (family/genus/species)."""
        m    = node.get("metrics") or {}
        name = node.get("name") or str(node.get("taxid") or "?")
        rank = node.get("rank") or "no rank"
        tid  = str(node.get("taxid") or "")
        reads = int(m.get("hard_reads") or 0)
        tier  = m.get("authenticity_tier")
        badge = _TIER_BADGES.get(tier, "") if tier is not None else ""
        tcol  = _TIER_COLORS.get(tier, _C_DIM) if tier is not None else _C_DIM

        item.setText(0, name)
        item.setToolTip(0, f"taxid {tid} — click to show in tree, expand to drill down")
        item.setData(0, Qt.UserRole, tid)
        item.setText(1, rank)
        item.setText(2, _fmt_reads(reads))
        item.setData(0, Qt.UserRole + 2, reads)          # raw read count for the large-expand guard
        item.setTextAlignment(2, Qt.AlignRight | Qt.AlignVCenter)
        # The painted tier symbol (shared tier_symbols painter: MetaMerge shapes, black outline + fill) is the icon;
        # the cell text stays empty for a symbol-only column except a plain-text fallback when no icon is possible.
        if tier is not None:
            try:
                item.setIcon(3, _tier_icon(int(tier), 14))
                item.setText(3, "")
            except Exception:
                item.setText(3, badge)
        else:
            item.setText(3, "")
        item.setData(3, Qt.UserRole, int(tier) if tier is not None else None)
        item.setForeground(3, QBrush(QColor(tcol)))
        item.setTextAlignment(3, Qt.AlignCenter)
        try:   # W41b: the node's own scheme wording + the reason (cap / unmet line); blank rows say 'blank control (not graded)'
            _short = _node_tier_short(dict(m, authenticity_tier=tier), None) if tier is not None else ""
        except Exception:
            _short = _TIER_SHORT.get(tier, "") if tier is not None else ""
        item.setToolTip(3, (f"Evidence tier {tier}: {_short}" if tier is not None
                            else "No evidence tier recorded"))

    # ── expand / drill-down ──────────────────────────────────────────────────

    def _on_tree_item_expanded(self, item: QTreeWidgetItem, tier_idx: int) -> None:
        if item.childCount() != 1 or item.child(0).data(0, Qt.UserRole + 1) != "dummy":
            return  # already resolved -- collapse/re-expand must not re-fetch/re-walk
        item.child(0).setData(0, Qt.UserRole + 1, "fetching")  # guard against re-entrancy

        level = item.data(0, Qt.UserRole + 1)
        taxid = item.data(0, Qt.UserRole)
        if level == "species" or tier_idx >= len(_RANK_TIERS) - 1:
            self._expand_species_assembly_stats(item, taxid)
            return

        node = self._taxid_node_map.get(str(taxid))
        if node is None:
            item.takeChildren()
            item.addChild(QTreeWidgetItem(["No data"]))
            return

        next_tier_idx = tier_idx + 1
        next_label, next_ranks = _RANK_TIERS[next_tier_idx]
        children_rows: List[dict] = []
        _collect_tier_children(node, next_ranks, {}, "", children_rows)
        children_rows.sort(
            key=lambda r: int((r.get("metrics") or {}).get("hard_reads") or 0), reverse=True,
        )
        children_rows = children_rows[:_MAX_CHILDREN]

        item.takeChildren()
        if not children_rows:
            item.addChild(QTreeWidgetItem([f"No {next_label.lower()}-level data"]))
            return
        for child_node in children_rows:
            child_item = QTreeWidgetItem()
            self._fill_item(child_item, child_node)
            child_item.setData(0, Qt.UserRole + 1, next_label.lower())
            self._add_dummy_child(child_item)
            item.addChild(child_item)

    def _expand_species_assembly_stats(self, item: QTreeWidgetItem, taxid: Optional[str]) -> None:
        """Species-tier leaf: lazily fetch its genus/family assembly-readiness
        lineage stats -- reuses assembly_readiness.get_lineage_assembly_stats()
        exactly as gui/assembly_panel.py's own species-row expand does, one
        tier deeper in this panel's family -> genus -> species tree."""
        if not taxid or not self._db_path:
            item.takeChildren()
            item.addChild(QTreeWidgetItem(["Open a .fillet database to see assembly-readiness stats"]))
            return
        # 2026-12-07: a very large taxon (e.g. ~73K reads) used to freeze the GUI on expand.  Above the threshold the
        # lookup runs on a worker thread (Always / Manual) or waits for a click on its row (Ask); the row itself is the
        # Start / Stop control.  Small taxa keep the original synchronous path.
        reads = int(item.data(0, Qt.UserRole + 2) or 0)
        if reads > self.large_reads:
            self._guard_large_expand(item, str(taxid), reads)
            return
        self._fill_species_stats(item, str(taxid))

    # ── large-row guard (2026-12-07) ────────────────────────────────────────

    def set_load_policy(self, mode_provider, large_reads: int = 20_000) -> None:
        """``mode_provider()`` -> 'always' | 'ask' | 'manual' (the main window's node-click loading mode)."""
        self._mode_provider = mode_provider
        self.large_reads = int(large_reads)

    def _load_mode(self) -> str:
        try:
            return str(self._mode_provider() or "always")
        except Exception:
            return "always"

    def _guard_large_expand(self, item: QTreeWidgetItem, taxid: str, reads: int) -> None:
        item.takeChildren()
        if self._load_mode() == "ask":
            self._set_action_child(item, "asm-ask", f"Large taxon ({reads:,} reads): click here to load its genus/family "
                                                    f"assembly stats (or just leave it collapsed).")
        else:
            self._start_background_stats(item, taxid)

    def _set_action_child(self, item: QTreeWidgetItem, kind: str, text: str) -> None:
        item.takeChildren()
        child = QTreeWidgetItem([text])
        child.setData(0, Qt.UserRole + 1, kind)
        child.setForeground(0, QBrush(QColor(_C_DIM)))
        item.addChild(child)

    def _start_background_stats(self, item: QTreeWidgetItem, taxid: str) -> None:
        self._set_action_child(item, "asm-stop", "Loading assembly stats... (click here to stop)")
        self._stats_token += 1
        token = self._stats_token
        worker = _AsmStatsWorker(self._db_path, taxid, token)
        thread = QThread()
        worker.moveToThread(thread)
        thread.started.connect(worker.run)
        self._stats_items[token] = item
        worker.done.connect(self._on_stats_signal)      # bound QObject slot: delivered on the GUI thread
        worker.done.connect(thread.quit)
        from .load_guard import keep_alive_until_finished
        keep_alive_until_finished(thread)
        self._stats_jobs[token] = (thread, worker)
        thread.finished.connect(lambda tok=token: self._stats_jobs.pop(tok, None))
        thread.start()

    def stop_background_stats(self) -> None:
        """Abandon any assembly-stats lookup in flight (its result is ignored when it arrives)."""
        self._stats_token += 1

    def _on_stats_signal(self, token: int, stats, err: str) -> None:
        item = self._stats_items.pop(token, None)
        if item is not None:
            self._on_stats_done(item, "", token, stats, err)

    def _on_stats_done(self, item, taxid: str, token: int, stats, err) -> None:
        if token != self._stats_token:
            return                                   # stopped or superseded
        try:
            if item.treeWidget() is None:
                return
        except RuntimeError:
            return
        if err:
            self._set_action_child(item, "asm-retry", f"Error loading assembly stats: {err} (click to retry)")
            return
        self._show_species_stats(item, stats)

    def _fill_species_stats(self, item: QTreeWidgetItem, taxid: str) -> None:
        try:
            from fillet.assembly_readiness import get_lineage_assembly_stats
            stats = get_lineage_assembly_stats(self._db_path, str(taxid))
        except Exception as exc:
            item.takeChildren()
            item.addChild(QTreeWidgetItem([f"Error loading assembly stats: {exc}"]))
            return
        self._show_species_stats(item, stats)

    def _show_species_stats(self, item: QTreeWidgetItem, stats: dict) -> None:
        item.takeChildren()
        from fillet.gui.assembly_panel import _TIER_COLORS as _ASM_TIER_COLORS
        added = False
        for level_name, cand in (("genus", stats.get("genus")), ("family", stats.get("family"))):
            if cand is None:
                continue
            added = True
            child = QTreeWidgetItem()
            child.setText(0, f"↳ {level_name.title()}: {cand.taxon_name}")
            child.setToolTip(
                0, f"Assembly readiness {cand.tier} · est. depth {cand.est_depth:.1f}× · "
                   f"est. breadth {cand.est_breadth_pct:.0f}%",
            )
            child.setData(0, Qt.UserRole, cand.taxon_id)
            child.setData(0, Qt.UserRole + 1, f"asm-{level_name}")
            child.setText(1, level_name)
            child.setText(2, _fmt_reads(int(cand.direct_reads)))
            child.setTextAlignment(2, Qt.AlignRight | Qt.AlignVCenter)
            child.setText(3, cand.tier)
            child.setForeground(3, QBrush(QColor(_ASM_TIER_COLORS.get(cand.tier, "#aaaaaa"))))
            child.setTextAlignment(3, Qt.AlignCenter)
            child.setToolTip(3, f"Assembly readiness {cand.tier} (A-D: how ready the taxon's reads are for genome assembly; not the evidence tier)")
            item.addChild(child)
        if not added:
            item.addChild(QTreeWidgetItem(["No genus/family assembly-readiness data for this lineage"]))

    # ── selection ────────────────────────────────────────────────────────────

    def _on_row_clicked(self, item: QTreeWidgetItem, _column: int) -> None:
        kind = item.data(0, Qt.UserRole + 1)
        parent = item.parent()
        if kind in ("asm-ask", "asm-retry") and parent is not None:      # Start / Load
            self._start_background_stats(parent, str(parent.data(0, Qt.UserRole)))
            return
        if kind == "asm-stop" and parent is not None:                    # Stop
            self.stop_background_stats()
            self._set_action_child(parent, "asm-ask", "Stopped. Click here to load the assembly stats.")
            return
        tid = item.data(0, Qt.UserRole)
        if tid:
            self.navigate_requested.emit(str(tid))

    def _on_row_dbl_clicked(self, item: QTreeWidgetItem, _column: int) -> None:
        tid = item.data(0, Qt.UserRole)
        if tid:
            self.navigate_requested.emit(str(tid))


# ── helpers ───────────────────────────────────────────────────────────────────

def _collect_tier_children(node: dict, target_ranks: Set[str], sk_map: Dict[str, str],
                            current_sk: str, out: List[dict]) -> None:
    """DFS collecting the first descendant along each branch whose rank is in
    target_ranks -- does not descend past a match (any deeper structure is
    resolved lazily on expand, see TopTaxaPanel._on_tree_item_expanded).

    Kingdom tracking is taxid-driven (not rank-driven), mirroring the
    superkingdom/sub-kingdom override behaviour this module has always used:
    Metazoa/Viridiplantae/Fungi override the parent Eukaryota assignment as
    we descend. Reused for BOTH the top-level (whole-tree, sk_map populated)
    and lazy per-node (single subtree, sk_map={}) collection passes.
    """
    if not node:
        return
    rank  = (node.get("rank") or "").lower()
    taxid = str(node.get("taxid") or "")

    if taxid in sk_map:
        current_sk = sk_map[taxid]

    if rank in target_ranks:
        row = dict(node)
        row["_kingdom"] = current_sk
        out.append(row)
        return

    for child in node.get("children") or []:
        _collect_tier_children(child, target_ranks, sk_map, current_sk, out)


def _index_nodes_by_taxid(node: dict, out: Dict[str, dict]) -> None:
    """One-time DFS caching every tree node by taxid, so lazy expand can look
    up a node's own subtree without re-walking from the tree root each time."""
    if not node:
        return
    taxid = str(node.get("taxid") or "")
    if taxid:
        out[taxid] = node
    for child in node.get("children") or []:
        _index_nodes_by_taxid(child, out)


def _alive(widget) -> bool:
    try:
        widget.objectName()
        return True
    except RuntimeError:
        return False


def _fmt_reads(n: int) -> str:
    if n >= 1_000_000:
        return f"{n/1_000_000:.1f}M"
    if n >= 1_000:
        return f"{n/1_000:.1f}K"
    return str(n)
