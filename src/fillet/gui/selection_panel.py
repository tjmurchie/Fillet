"""SelectionPanel — dedicated taxon selection manager for the Fillet GUI.

Shows current multi-selection, saved named selections, and quick-select tools.
All selection operations go through the TaxonGraphicsTree signal interface.
"""
from __future__ import annotations

from typing import Dict, List

try:
    from qtpy.QtWidgets import (
        QWidget, QVBoxLayout, QHBoxLayout, QLabel, QPushButton,
        QListWidget, QListWidgetItem, QLineEdit, QFrame, QSplitter,
        QMessageBox, QInputDialog, QToolButton, QMenu, QSizePolicy,
        QScrollArea,
    )
    from qtpy.QtCore import Qt, Signal, QSize
    from qtpy.QtGui import QColor, QIcon, QFont
except ImportError:
    raise

from .main_window import C_PANEL, C_BORDER, C_TEXT, C_DIM


class SelectionPanel(QWidget):
    """Panel for managing taxon selections — current selection, saved, quick-select."""

    # Emitted when the user wants a new selection applied
    selection_changed = Signal(list)    # list of taxid strings
    # Emitted when user requests a save
    save_requested    = Signal(str, list)  # name, taxids
    # Emitted when user requests load by settings key
    load_requested    = Signal(str)        # QSettings key

    def __init__(self, parent=None):
        super().__init__(parent)
        self._current_taxids: List[str] = []
        self._node_map: Dict[str, dict] = {}
        self._settings = None   # set via set_settings()
        self._db_hash: str = "global"
        self._build_ui()

    def set_settings(self, settings) -> None:
        self._settings = settings

    def set_db_hash(self, db_hash: str) -> None:
        self._db_hash = db_hash
        self._refresh_saved_list()

    def set_node_map(self, node_map: Dict[str, dict]) -> None:
        self._node_map = node_map

    # ── UI ────────────────────────────────────────────────────────────────────

    def _build_ui(self) -> None:
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(6)

        # ── Current selection ─────────────────────────────────────────────────
        sel_hdr = QHBoxLayout()
        self._sel_count_lbl = QLabel("No selection")
        self._sel_count_lbl.setStyleSheet(f"color: {C_DIM.name()}; font-size: 9pt; font-style: italic;")
        sel_hdr.addWidget(self._sel_count_lbl)
        sel_hdr.addStretch()

        btn_clear = QPushButton("Clear")
        btn_clear.setFixedHeight(22)
        btn_clear.setToolTip("Clear the current selection")
        btn_clear.clicked.connect(lambda: self.selection_changed.emit([]))
        sel_hdr.addWidget(btn_clear)

        btn_save = QPushButton("Save…")
        btn_save.setFixedHeight(22)
        btn_save.setToolTip("Save the current selection with a name")
        btn_save.clicked.connect(self._save_current)
        sel_hdr.addWidget(btn_save)

        layout.addLayout(sel_hdr)

        # Filter / search within current selection
        self._filter_edit = QLineEdit()
        self._filter_edit.setPlaceholderText("Filter current selection…")
        self._filter_edit.textChanged.connect(self._filter_current_list)
        self._filter_edit.setStyleSheet(
            f"background: {C_PANEL.name()}; color: {C_TEXT.name()}; border: 1px solid {C_BORDER.name()}; "
            "border-radius: 3px; padding: 2px 4px;"
        )
        layout.addWidget(self._filter_edit)

        # Current selection list
        self._current_list = QListWidget()
        self._current_list.setMaximumHeight(160)
        self._current_list.setStyleSheet(
            f"QListWidget {{ background: {C_PANEL.name()}; color: {C_TEXT.name()}; "
            f"border: 1px solid {C_BORDER.name()}; }}"
            f"QListWidget::item:selected {{ background: #2c3a4a; }}"
        )
        self._current_list.setSelectionMode(QListWidget.ExtendedSelection)
        layout.addWidget(self._current_list)

        # Remove selected from multi-selection button
        btn_remove = QPushButton("Remove selected from selection")
        btn_remove.setFixedHeight(22)
        btn_remove.setToolTip("Remove the highlighted items from the active selection")
        btn_remove.clicked.connect(self._remove_highlighted)
        layout.addWidget(btn_remove)

        layout.addWidget(self._separator())

        # ── Quick-select ──────────────────────────────────────────────────────
        qs_lbl = QLabel("Quick-select")
        qs_lbl.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt; font-weight: bold;")
        layout.addWidget(qs_lbl)

        qs_row1 = QHBoxLayout()
        for label, tip, cb in [
            ("All", "Select all nodes in the tree", self._qs_all),
            ("Leaves", "Select leaf nodes (species with no children)", self._qs_leaves),
            ("Direct", "Select nodes with direct reads assigned", self._qs_direct_reads),
            ("Clade", "Select nodes with any clade reads", self._qs_clade_reads),
        ]:
            btn = QPushButton(label)
            btn.setFixedHeight(22)
            btn.setToolTip(tip)
            btn.clicked.connect(cb)
            qs_row1.addWidget(btn)
        layout.addLayout(qs_row1)

        qs_row2 = QHBoxLayout()
        for label, tip, cb in [
            ("Invert", "Invert the current selection", self._qs_invert),
            ("Top 10", "Select top 10 taxa by reads", lambda: self._qs_top_n(10)),
            ("Top 25", "Select top 25 taxa by reads", lambda: self._qs_top_n(25)),
            ("Top 50", "Select top 50 taxa by reads", lambda: self._qs_top_n(50)),
        ]:
            btn = QPushButton(label)
            btn.setFixedHeight(22)
            btn.setToolTip(tip)
            btn.clicked.connect(cb)
            qs_row2.addWidget(btn)
        layout.addLayout(qs_row2)

        # By rank
        rank_row = QHBoxLayout()
        rank_lbl = QLabel("By rank:")
        rank_lbl.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
        rank_row.addWidget(rank_lbl)
        for rank in ("species", "genus", "family", "order"):
            btn = QPushButton(rank.capitalize())
            btn.setFixedHeight(22)
            btn.setToolTip(f"Select all {rank}-level nodes")
            btn.clicked.connect(lambda _c=False, r=rank: self._qs_by_rank(r))
            rank_row.addWidget(btn)
        layout.addLayout(rank_row)

        # By reads threshold
        thresh_row = QHBoxLayout()
        thresh_lbl = QLabel("Min reads:")
        thresh_lbl.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt;")
        thresh_row.addWidget(thresh_lbl)
        self._min_reads_edit = QLineEdit("10")
        self._min_reads_edit.setFixedWidth(55)
        self._min_reads_edit.setStyleSheet(
            f"background: {C_PANEL.name()}; color: {C_TEXT.name()}; border: 1px solid {C_BORDER.name()}; "
            "border-radius: 2px; padding: 1px 3px;"
        )
        thresh_row.addWidget(self._min_reads_edit)
        btn_thresh = QPushButton("Select")
        btn_thresh.setFixedHeight(22)
        btn_thresh.setToolTip("Select all nodes with at least this many clade reads")
        btn_thresh.clicked.connect(self._qs_by_reads_threshold)
        thresh_row.addWidget(btn_thresh)
        thresh_row.addStretch()
        layout.addLayout(thresh_row)

        layout.addWidget(self._separator())

        # ── Saved selections ──────────────────────────────────────────────────
        saved_hdr = QHBoxLayout()
        saved_lbl = QLabel("Saved selections")
        saved_lbl.setStyleSheet(f"color: {C_DIM.name()}; font-size: 8pt; font-weight: bold;")
        saved_hdr.addWidget(saved_lbl)
        saved_hdr.addStretch()
        btn_refresh = QPushButton("↺")
        btn_refresh.setFixedSize(22, 22)
        btn_refresh.setToolTip("Refresh saved selections list")
        btn_refresh.clicked.connect(self._refresh_saved_list)
        saved_hdr.addWidget(btn_refresh)
        layout.addLayout(saved_hdr)

        self._saved_list = QListWidget()
        self._saved_list.setStyleSheet(
            f"QListWidget {{ background: {C_PANEL.name()}; color: {C_TEXT.name()}; "
            f"border: 1px solid {C_BORDER.name()}; }}"
            f"QListWidget::item:selected {{ background: #2c3a4a; }}"
        )
        self._saved_list.setContextMenuPolicy(Qt.CustomContextMenu)
        self._saved_list.customContextMenuRequested.connect(self._saved_context_menu)
        self._saved_list.itemDoubleClicked.connect(self._load_saved_item)
        layout.addWidget(self._saved_list, 1)

        saved_btn_row = QHBoxLayout()
        btn_load_saved = QPushButton("Load selected")
        btn_load_saved.setFixedHeight(22)
        btn_load_saved.setToolTip("Load the highlighted saved selection")
        btn_load_saved.clicked.connect(self._load_highlighted_saved)
        saved_btn_row.addWidget(btn_load_saved)

        btn_delete_saved = QPushButton("Delete")
        btn_delete_saved.setFixedHeight(22)
        btn_delete_saved.setToolTip("Delete the highlighted saved selection")
        btn_delete_saved.clicked.connect(self._delete_highlighted_saved)
        saved_btn_row.addWidget(btn_delete_saved)
        layout.addLayout(saved_btn_row)

    def _separator(self) -> QFrame:
        line = QFrame()
        line.setFrameShape(QFrame.HLine)
        line.setStyleSheet(f"color: {C_BORDER.name()};")
        return line

    # ── Public API ────────────────────────────────────────────────────────────

    def update_selection(self, taxids: List[str]) -> None:
        """Called by MainWindow when the tree's multi-selection changes."""
        self._current_taxids = list(taxids)
        self._rebuild_current_list()

    # ── Current list ──────────────────────────────────────────────────────────

    def _rebuild_current_list(self) -> None:
        n = len(self._current_taxids)
        self._sel_count_lbl.setText(
            f"{n} taxon{'a' if n != 1 else ''} selected" if n else "No selection"
        )
        self._sel_count_lbl.setStyleSheet(
            f"color: {C_TEXT.name() if n else C_DIM.name()}; font-size: 9pt;"
            + (" font-weight: bold;" if n else " font-style: italic;")
        )
        filter_text = self._filter_edit.text().lower()
        self._current_list.clear()
        for tid in self._current_taxids:
            node = self._node_map.get(tid) or {}
            name = node.get("name") or f"taxid {tid}"
            reads = int((node.get("metrics") or {}).get("hard_reads") or 0)
            label = f"{name}  ({reads:,} reads)"
            if filter_text and filter_text not in name.lower():
                continue
            item = QListWidgetItem(label)
            item.setData(Qt.UserRole, tid)
            item.setToolTip(f"Taxid: {tid}")
            self._current_list.addItem(item)

    def _filter_current_list(self, text: str) -> None:
        self._rebuild_current_list()

    def _remove_highlighted(self) -> None:
        to_remove = {item.data(Qt.UserRole) for item in self._current_list.selectedItems()}
        new_sel = [t for t in self._current_taxids if t not in to_remove]
        self.selection_changed.emit(new_sel)

    # ── Save / load ───────────────────────────────────────────────────────────

    def _save_current(self) -> None:
        if not self._current_taxids:
            QMessageBox.information(self, "Save selection", "Nothing is currently selected.")
            return
        name, ok = QInputDialog.getText(self, "Save selection",
                                        "Enter a name for this selection:")
        if not ok or not name.strip():
            return
        name = name.strip()
        self.save_requested.emit(name, list(self._current_taxids))
        self._refresh_saved_list()

    def _refresh_saved_list(self) -> None:
        self._saved_list.clear()
        if self._settings is None:
            return
        prefix = f"selections/{self._db_hash}/"
        keys = [k for k in self._settings.allKeys() if k.startswith(prefix)]
        for key in sorted(keys):
            label = key[len(prefix):]
            raw = self._settings.value(key, [])
            n = len(raw) if isinstance(raw, list) else 0
            item = QListWidgetItem(f"{label}  ({n} taxa)")
            item.setData(Qt.UserRole, key)
            item.setToolTip(key)
            self._saved_list.addItem(item)
        if not keys:
            placeholder = QListWidgetItem("(no saved selections)")
            placeholder.setFlags(Qt.NoItemFlags)
            placeholder.setForeground(QColor(C_DIM))
            self._saved_list.addItem(placeholder)

    def _load_highlighted_saved(self) -> None:
        items = self._saved_list.selectedItems()
        if items:
            self._load_saved_item(items[0])

    def _load_saved_item(self, item: QListWidgetItem) -> None:
        key = item.data(Qt.UserRole)
        if key:
            self.load_requested.emit(key)

    def _delete_highlighted_saved(self) -> None:
        items = self._saved_list.selectedItems()
        if not items:
            return
        key = items[0].data(Qt.UserRole)
        if not key or self._settings is None:
            return
        label = key.split("/")[-1]
        ret = QMessageBox.question(self, "Delete selection",
                                   f"Delete saved selection '{label}'?",
                                   QMessageBox.Yes | QMessageBox.No)
        if ret == QMessageBox.Yes:
            self._settings.remove(key)
            self._refresh_saved_list()

    def _saved_context_menu(self, pos) -> None:
        item = self._saved_list.itemAt(pos)
        if not item or not item.data(Qt.UserRole):
            return
        menu = QMenu(self)
        act_load = menu.addAction("Load selection")
        act_load.triggered.connect(lambda: self._load_saved_item(item))
        act_del = menu.addAction("Delete selection")
        act_del.triggered.connect(lambda: (
            self._saved_list.setCurrentItem(item),
            self._delete_highlighted_saved()
        ))
        menu.exec(self._saved_list.mapToGlobal(pos))

    # ── Quick-select helpers ──────────────────────────────────────────────────

    def _emit_taxids(self, taxids: List[str]) -> None:
        self.selection_changed.emit(taxids)

    def _real_nodes(self) -> List[tuple]:
        """(taxid, node) pairs excluding virtual/pseudo-taxon nodes (the
        __unclassified__ branch and its children, root passthrough rows, etc.
        -- is_virtual_node is set at tree-build time, viewer_sqlite.py, and is
        the same flag tree_graphics.py checks throughout). Quick-selects are
        "select these taxa" actions; the virtual buckets roll up huge read
        totals and would otherwise dominate every read-based selection."""
        return [(tid, nd) for tid, nd in self._node_map.items() if not nd.get("is_virtual_node")]

    def _qs_all(self) -> None:
        self._emit_taxids([tid for tid, _ in self._real_nodes()])

    def _qs_leaves(self) -> None:
        ids = [tid for tid, nd in self._real_nodes()
               if not (nd.get("children") or [])]
        self._emit_taxids(ids)

    def _qs_direct_reads(self) -> None:
        ids = [tid for tid, nd in self._real_nodes()
               if int((nd.get("metrics") or {}).get("direct_hard_reads") or 0) > 0]
        self._emit_taxids(ids)

    def _qs_clade_reads(self) -> None:
        ids = [tid for tid, nd in self._real_nodes()
               if int((nd.get("metrics") or {}).get("hard_reads") or 0) > 0]
        self._emit_taxids(ids)

    def _qs_invert(self) -> None:
        current_set = set(self._current_taxids)
        inverted = [tid for tid, _ in self._real_nodes() if tid not in current_set]
        self._emit_taxids(inverted)

    def _qs_top_n(self, n: int) -> None:
        # Without the virtual filter "Top N by reads" on real aDNA data
        # returned almost entirely pseudo-nodes instead of real taxa.
        nodes = self._real_nodes()
        nodes.sort(key=lambda kv: int((kv[1].get("metrics") or {}).get("hard_reads") or 0),
                   reverse=True)
        self._emit_taxids([tid for tid, _ in nodes[:n]])

    def _qs_by_rank(self, rank: str) -> None:
        ids = [tid for tid, nd in self._node_map.items()
               if (nd.get("rank") or "").lower() == rank]
        self._emit_taxids(ids)

    def _qs_by_reads_threshold(self) -> None:
        try:
            threshold = int(self._min_reads_edit.text())
        except ValueError:
            return
        ids = [tid for tid, nd in self._real_nodes()
               if int((nd.get("metrics") or {}).get("hard_reads") or 0) >= threshold]
        self._emit_taxids(ids)
