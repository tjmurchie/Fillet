"""TopTaxaPanel — kingdom-grouped top-taxa list for the right detail dock.

Shows up to 10 taxa per kingdom (family-level or below), cross-linked with
the tree view.  Populated from the in-memory tree payload whenever a DB is
loaded or the selection changes.
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Tuple

try:
    from qtpy.QtWidgets import (
        QWidget, QVBoxLayout, QHBoxLayout, QLabel, QScrollArea, QFrame,
        QLineEdit, QSizePolicy, QPushButton, QTableWidget, QTableWidgetItem,
        QHeaderView, QAbstractItemView, QApplication,
    )
    from qtpy.QtGui import QColor, QFont, QBrush, QCursor
    from qtpy.QtCore import Qt, Signal, QTimer
except ImportError:
    raise

# ── taxonomy helpers ──────────────────────────────────────────────────────────

# NCBI ranks considered "family or below"
_FAMILY_AND_BELOW = {
    "family", "subfamily", "tribe", "subtribe",
    "genus", "subgenus", "species group", "species subgroup",
    "species", "subspecies", "varietas", "forma",
    "strain", "biotype", "serotype", "serogroup", "morph",
}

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

_TIER_COLORS: Dict[int, str] = {
    1: "#1a9850", 2: "#3498e0", 3: "#c8a010", 4: "#e08028", 5: "#e03838", 0: "#555555",
}
_TIER_BADGES: Dict[int, str] = {1: "★", 2: "●", 3: "◆", 4: "▲", 5: "○", 0: "✕"}

_C_BG    = "#131a28"
_C_HDR   = "#192030"
_C_TEXT  = "#e6edf3"
_C_DIM   = "#7890a0"
_C_BDR   = "#2c3a4a"
_MAX_PER_KINGDOM = 10


# ── panel ─────────────────────────────────────────────────────────────────────

class TopTaxaPanel(QWidget):
    """Kingdom-organised top-taxa panel.

    Signals
    -------
    navigate_requested(taxid: str)
        Emitted when the user clicks "Show in tree" for a row.
    """

    navigate_requested = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._tree_data: Optional[dict]  = None
        self._samples:   List[str]       = []
        self._filter_text: str           = ""
        self._all_rows: Dict[str, List[dict]] = {}   # kingdom → sorted rows
        self._build_ui()

    # ── public API ─────────────────────────────────────────────────────────

    def load_tree(self, tree: Optional[dict], samples: List[str]) -> None:
        self._tree_data = tree
        self._samples   = samples or []
        self._rebuild_rows()
        self._refresh_display()

    def clear(self) -> None:
        self._tree_data = None
        self._samples   = []
        self._all_rows  = {}
        self._refresh_display()

    # ── UI construction ─────────────────────────────────────────────────────

    def _build_ui(self) -> None:
        self.setStyleSheet(f"background: {_C_BG};")
        outer = QVBoxLayout(self)
        outer.setContentsMargins(4, 4, 4, 4)
        outer.setSpacing(4)

        # Search bar
        search_row = QHBoxLayout()
        search_row.setSpacing(4)
        lbl = QLabel("Filter:")
        lbl.setStyleSheet(f"color: {_C_DIM}; font-size: 8pt;")
        lbl.setFixedWidth(38)
        self._search = QLineEdit()
        self._search.setPlaceholderText("search top taxa…")
        self._search.setStyleSheet(
            f"background: #192030; color: {_C_TEXT}; border: 1px solid {_C_BDR}; "
            "border-radius: 3px; font-size: 8pt; padding: 2px 4px;"
        )
        self._search.textChanged.connect(self._on_search)
        search_row.addWidget(lbl)
        search_row.addWidget(self._search, 1)
        outer.addLayout(search_row)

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

    def _rebuild_rows(self) -> None:
        """Flatten tree → per-kingdom lists of family-and-below nodes by reads."""
        self._all_rows = {k[0]: [] for k in _KINGDOMS}
        if not self._tree_data:
            return

        # Map taxid → display name for all named kingdoms + sub-kingdoms
        sk_map: Dict[str, str] = {k[1]: k[0] for k in _KINGDOMS if k[1]}
        flat: List[dict] = []
        _flatten(self._tree_data, flat, sk_map, current_sk="Other")

        # Bucket into kingdoms
        buckets: Dict[str, List[dict]] = {k[0]: [] for k in _KINGDOMS}
        for row in flat:
            kname = row.get("_kingdom", "Other")
            buckets.setdefault(kname, []).append(row)

        # Sort each bucket by reads, keep top _MAX_PER_KINGDOM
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
            # Rows table
            tbl = self._make_table(rows)
            vbox.addWidget(tbl)

        if not has_any:
            if not self._tree_data:
                self._show_placeholder("Load a database to see top taxa.")
            else:
                lbl = QLabel("No taxa match the filter." if self._filter_text
                             else "No family-level taxa found.")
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

    def _make_table(self, rows: List[dict]) -> QTableWidget:
        tbl = QTableWidget(len(rows), 4)
        tbl.setHorizontalHeaderLabels(["Name", "Rank", "Reads", "T"])
        tbl.verticalHeader().setVisible(False)
        tbl.setEditTriggers(QAbstractItemView.NoEditTriggers)
        tbl.setSelectionBehavior(QAbstractItemView.SelectRows)
        tbl.setSelectionMode(QAbstractItemView.SingleSelection)
        tbl.setAlternatingRowColors(True)
        tbl.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        tbl.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeToContents)
        tbl.horizontalHeader().setSectionResizeMode(2, QHeaderView.ResizeToContents)
        tbl.horizontalHeader().setSectionResizeMode(3, QHeaderView.ResizeToContents)
        tbl.setStyleSheet(
            f"font-size: 8pt; color: {_C_TEXT}; background: {_C_BG}; "
            f"alternate-background-color: {_C_HDR}; border: none;"
            f"QHeaderView::section {{ background: {_C_HDR}; color: {_C_DIM}; "
            "font-size: 7pt; border: none; padding: 2px; }}"
        )
        tbl.setShowGrid(False)
        tbl.setWordWrap(False)

        max_reads = max(
            (int((r.get("metrics") or {}).get("hard_reads") or 0) for r in rows),
            default=1,
        )

        for ri, node in enumerate(rows):
            m    = node.get("metrics") or {}
            name = node.get("name") or str(node.get("taxid") or "?")
            rank = node.get("rank") or "no rank"
            tid  = str(node.get("taxid") or "")
            reads = int(m.get("hard_reads") or 0)
            tier  = m.get("authenticity_tier")
            badge = _TIER_BADGES.get(tier, "") if tier is not None else ""
            tcol  = _TIER_COLORS.get(tier, _C_DIM)  if tier is not None else _C_DIM

            it_name  = QTableWidgetItem(name)
            it_name.setToolTip(f"taxid {tid} — click to show in tree")
            it_name.setData(Qt.UserRole, tid)
            it_rank  = QTableWidgetItem(rank)
            it_reads = QTableWidgetItem(_fmt_reads(reads))
            it_reads.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            it_tier  = QTableWidgetItem(badge)
            it_tier.setForeground(QBrush(QColor(tcol)))
            it_tier.setTextAlignment(Qt.AlignCenter)
            it_tier.setToolTip(f"Tier {tier}" if tier is not None else "No tier")

            tbl.setItem(ri, 0, it_name)
            tbl.setItem(ri, 1, it_rank)
            tbl.setItem(ri, 2, it_reads)
            tbl.setItem(ri, 3, it_tier)

            tbl.setRowHeight(ri, 20)

        tbl.setMinimumHeight(len(rows) * 21 + 26)
        tbl.setMaximumHeight(len(rows) * 21 + 26)
        tbl.itemClicked.connect(self._on_row_clicked)
        tbl.itemDoubleClicked.connect(self._on_row_dbl_clicked)
        return tbl

    def _on_row_clicked(self, item: QTableWidgetItem) -> None:
        tid = item.data(Qt.UserRole)
        if tid:
            self.navigate_requested.emit(str(tid))

    def _on_row_dbl_clicked(self, item: QTableWidgetItem) -> None:
        tid = item.data(Qt.UserRole)
        if tid:
            self.navigate_requested.emit(str(tid))


# ── helpers ───────────────────────────────────────────────────────────────────

def _flatten(node: dict, out: List[dict], sk_map: Dict[str, str],
             current_sk: str) -> None:
    """DFS over tree; collect nodes at family-and-below rank.

    Kingdom tracking is taxid-driven (not rank-driven) so that sub-kingdom
    groups like Metazoa/Viridiplantae/Fungi override the parent Eukaryota
    assignment as we descend.
    """
    if not node:
        return
    rank  = (node.get("rank") or "").lower()
    taxid = str(node.get("taxid") or "")

    # Update kingdom/sub-kingdom whenever we pass through a named taxid
    if taxid in sk_map:
        current_sk = sk_map[taxid]

    if rank in _FAMILY_AND_BELOW:
        row = dict(node)
        row["_kingdom"] = current_sk
        out.append(row)

    for child in node.get("children") or []:
        _flatten(child, out, sk_map, current_sk)


def _fmt_reads(n: int) -> str:
    if n >= 1_000_000:
        return f"{n/1_000_000:.1f}M"
    if n >= 1_000:
        return f"{n/1_000:.1f}K"
    return str(n)
