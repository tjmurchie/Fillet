"""A window to look at and hand-edit a large delimited table (the plausibility tables of a run).

The data work is in :mod:`fillet.wizard.bigtable` (row index, edit overlay, filters, saving). This module is the window:
a virtual table model (only the rows on screen are parsed), a filter bar, column show/hide, frozen first columns, a size
warning before a big file is opened, a loading indicator with Cancel, and Save / Save as / Export view / Reload.

The original file is never changed by an edit. *Save as* offers a sibling file with ``_edited`` in its name; *Save* replaces
the opened file only after a clearly worded confirmation. Dialog questions are methods (``ask_size_choice``,
``choose_save_path``, ``confirm_overwrite``, ``choose_export_path``, ``confirm_discard``, ``inform``) so tests can replace them.
"""
from __future__ import annotations

import os
import threading
from typing import Any, Dict, List, Optional

from qtpy.QtCore import QAbstractTableModel, QModelIndex, QObject, Qt, QTimer, Signal
from qtpy.QtGui import QBrush, QColor, QKeySequence
from qtpy.QtWidgets import (QApplication, QComboBox, QDialog, QFileDialog, QFrame, QHBoxLayout, QLabel, QLineEdit, QMenu,
                            QMessageBox, QProgressBar, QPushButton, QShortcut, QSpinBox, QTableView, QToolButton, QVBoxLayout,
                            QWidget)

from fillet.wizard import bigtable as bt

from ..style import SPACE_S, SPACE_XS, set_property, style_table
from .help_header import ROLE_HELP

EDITED_COLOUR = QColor(255, 235, 160)
ADDED_COLOUR = QColor(200, 236, 200)
FILTER_DELAY_MS = 400
MAX_FROZEN = 4
SAMPLE_ROWS_FOR_WIDTH = 150
MIN_COL, MAX_COL = 70, 320
CHAR_WIDTH = 8

_ASK_OPEN, _ASK_PREVIEW, _ASK_CANCEL = "open", "preview", "cancel"


class _Bridge(QObject):
    """Carries results from worker threads to the window's thread (a signal emitted off-thread is queued)."""

    loaded = Signal(int, object, object)          # job id, table or None, error text or None
    progress = Signal(int, int)                   # job id, rows so far
    view_done = Signal(int, object, object)       # job id, row ids or None, error text or None


class BigTableModel(QAbstractTableModel):
    """The virtual model of a :class:`~fillet.wizard.bigtable.BigTable`: cells are read on demand."""

    edit_rejected = Signal(str)
    edited = Signal()

    def __init__(self, table: Optional[bt.BigTable] = None, parent: Optional[QObject] = None) -> None:
        super().__init__(parent)
        self.table = table
        self.editable = True

    def set_table(self, table: Optional[bt.BigTable]) -> None:
        self.beginResetModel()
        self.table = table
        self.endResetModel()

    def reset_view(self) -> None:
        self.beginResetModel()
        self.endResetModel()

    def rowCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: N802
        return 0 if parent.isValid() or self.table is None else len(self.table.view)

    def columnCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: N802
        return 0 if parent.isValid() or self.table is None else self.table.ncols

    def data(self, index: QModelIndex, role: int = Qt.ItemDataRole.DisplayRole) -> Any:
        t = self.table
        if t is None or not index.isValid():
            return None
        rid = t.view[index.row()]
        if role in (Qt.ItemDataRole.DisplayRole, Qt.ItemDataRole.EditRole):
            return t.cell(rid, index.column())
        if role == Qt.ItemDataRole.BackgroundRole:
            if rid in t.added:
                return QBrush(ADDED_COLOUR)
            if t.is_edited(rid, index.column()):
                return QBrush(EDITED_COLOUR)
        if role == Qt.ItemDataRole.ToolTipRole:
            if rid in t.added:
                return "A row you added."
            if t.is_edited(rid, index.column()):
                return "Changed from: %s" % t._orig_cell(rid, index.column())
        return None

    def headerData(self, section: int, orientation: Any, role: int = Qt.ItemDataRole.DisplayRole) -> Any:  # noqa: N802
        t = self.table
        if t is None:
            return None
        if orientation == Qt.Orientation.Horizontal:
            if section >= t.ncols:
                return None
            name = t.columns[section]
            if role == Qt.ItemDataRole.DisplayRole:
                return name
            if role == Qt.ItemDataRole.ToolTipRole:
                return bt.column_help(name) or "A column the run does not read by name."
            if role == ROLE_HELP:
                return "**%s**\n\n%s" % (name, bt.column_help(name) or "A column the run does not read by name; it is kept as it is.")
            return None
        if role == Qt.ItemDataRole.DisplayRole and section < len(t.view):
            rid = t.view[section]
            return "+" if rid in t.added else str(rid + 1)
        return None

    def flags(self, index: QModelIndex) -> Any:
        base = Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEnabled
        return base | Qt.ItemFlag.ItemIsEditable if self.editable else base

    def setData(self, index: QModelIndex, value: Any, role: int = Qt.ItemDataRole.EditRole) -> bool:  # noqa: N802
        t = self.table
        if t is None or role != Qt.ItemDataRole.EditRole or not index.isValid() or not self.editable:
            return False
        problem = t.set_cell(t.view[index.row()], index.column(), "" if value is None else str(value))
        if problem:
            self.edit_rejected.emit(problem)
            return False
        self.dataChanged.emit(index, index)
        self.edited.emit()
        return True

    def view_position(self, rid: int) -> int:
        try:
            return self.table.view.index(rid) if self.table is not None else -1
        except ValueError:
            return -1


class FreezableTableView(QTableView):
    """A table whose first columns stay in place while the rest scrolls sideways (an overlay view on the same model)."""

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._frozen: Optional[QTableView] = None
        self._frozen_count = 0

    def frozen_count(self) -> int:
        return self._frozen_count

    def frozen_view(self) -> Optional[QTableView]:
        return self._frozen

    def set_frozen_count(self, count: int) -> None:
        self._frozen_count = max(0, int(count))
        if self._frozen_count and self._frozen is None:
            self._make_frozen()
        self.refresh_frozen()

    def _make_frozen(self) -> None:
        view = QTableView(self)
        view.setModel(self.model())
        view.setSelectionModel(self.selectionModel())
        view.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        view.verticalHeader().hide()
        view.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        view.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        view.setAlternatingRowColors(True)
        view.setWordWrap(False)
        view.setObjectName("frozenColumns")
        view.setToolTip("The frozen first columns stay in view while the other columns scroll sideways.")
        style_table(view, min_section=60)
        view.horizontalHeader().setStretchLastSection(False)
        view.setStyleSheet("QTableView#frozenColumns { border: none; border-right: 2px solid palette(mid); }")
        self.viewport().stackUnder(view)
        self.horizontalHeader().sectionResized.connect(self._section_resized)
        self.model().modelReset.connect(self.refresh_frozen)
        self.verticalScrollBar().valueChanged.connect(view.verticalScrollBar().setValue)
        view.verticalScrollBar().valueChanged.connect(self.verticalScrollBar().setValue)
        self._frozen = view

    def _section_resized(self, logical: int, _old: int, new: int) -> None:
        if self._frozen is not None:
            self._frozen.setColumnWidth(logical, new)
            self._update_geometry()

    def _visible_logical(self) -> List[int]:
        header = self.horizontalHeader()
        return [c for c in range(header.count()) if not self.isColumnHidden(c)]

    def refresh_frozen(self) -> None:
        view = self._frozen
        if view is None:
            return
        keep = set(self._visible_logical()[:self._frozen_count]) if self._frozen_count else set()
        for c in range(self.horizontalHeader().count()):
            view.setColumnHidden(c, c not in keep)
            view.setColumnWidth(c, self.columnWidth(c))
        view.setVisible(bool(keep))
        self._update_geometry()

    def _update_geometry(self) -> None:
        view = self._frozen
        if view is None or view.isHidden():
            return
        width = sum(view.columnWidth(c) for c in range(view.horizontalHeader().count()) if not view.isColumnHidden(c))
        view.setGeometry(self.verticalHeader().width() + self.frameWidth(), self.frameWidth(), width,
                         self.viewport().height() + self.horizontalHeader().height())

    def resizeEvent(self, event: Any) -> None:  # noqa: N802
        super().resizeEvent(event)
        self._update_geometry()


def _fmt(n: int) -> str:
    return "{:,}".format(n)


class TableViewerDialog(QDialog):
    """Non-modal, resizable window onto one table file."""

    saved = Signal(str, str)           # path that was open, path that was written

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Table viewer")
        self.setModal(False)
        self.setSizeGripEnabled(True)
        self.resize(1180, 720)
        self.table: Optional[bt.BigTable] = None
        self.plan: Optional[bt.LoadPlan] = None
        self.source_path = ""
        self._job = 0
        self._cancel_load: Optional[threading.Event] = None
        self._view_job: Optional[bt.ViewJob] = None
        self._view_id = 0
        self._busy_load = False
        self._busy_view = False
        self._sort: Optional[bt.SortSpec] = None
        self._row_limit: Optional[int] = None
        self._message = ""
        self.bridge = _Bridge(self)
        self.bridge.loaded.connect(self._on_loaded)
        self.bridge.progress.connect(self._on_progress)
        self.bridge.view_done.connect(self._on_view_done)
        self._filter_timer = QTimer(self)
        self._filter_timer.setSingleShot(True)
        self._filter_timer.setInterval(FILTER_DELAY_MS)
        self._filter_timer.timeout.connect(self.apply_filter)
        self._build()

    # ================================================================== layout

    def _build(self) -> None:
        lay = QVBoxLayout(self)
        lay.setContentsMargins(SPACE_S, SPACE_S, SPACE_S, SPACE_S)
        lay.setSpacing(SPACE_S)
        self.path_label = QLabel("")
        self.path_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.path_label.setToolTip("The file shown. Edits stay in this window until you save them to a file.")
        lay.addWidget(self.path_label)
        self.banner = QLabel("")
        self.banner.setWordWrap(True)
        self.banner.setProperty("role", "warn")
        self.banner.setToolTip("Shown when only the first rows of a large table are open.")
        self.banner.hide()
        lay.addWidget(self.banner)

        bar = QHBoxLayout()
        bar.setSpacing(SPACE_S)
        self.column_combo = QComboBox()
        self.column_combo.setAccessibleName("Filter column")
        self.column_combo.setToolTip("Limits the filter text to one column. 'All columns' tests every column.")
        self.column_combo.currentIndexChanged.connect(lambda _i: self._filter_timer.start())
        self.filter_edit = QLineEdit()
        self.filter_edit.setAccessibleName("Filter rows")
        self.filter_edit.setPlaceholderText("Filter rows: text, column:text, weight>=0.5 (join terms with &&)")
        self.filter_edit.setClearButtonEnabled(True)
        self.filter_edit.setToolTip(
            "Shows only the rows that match. Plain text matches any column. 'column:text' matches inside one column; "
            "'weight>=0.5' compares numbers (also <, <=, >, =, !=); 'column:' finds empty cells; join terms with &&.")
        self.filter_edit.textChanged.connect(lambda _t: self._filter_timer.start())
        self.filter_edit.returnPressed.connect(self.apply_filter)
        self.stop_button = QPushButton("Stop")
        self.stop_button.setToolTip("Stops the filter or sort that is running and keeps the rows shown so far.")
        self.stop_button.clicked.connect(lambda _c=False: self.stop_view())
        self.stop_button.setAutoDefault(False)
        self.stop_button.hide()
        self.columns_button = QToolButton()
        self.columns_button.setText("Columns")
        self.columns_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.columns_button.setToolTip("Shows or hides columns. Hiding a column does not remove it from the file.")
        self.columns_menu = QMenu(self.columns_button)
        self.columns_button.setMenu(self.columns_menu)
        self.freeze_spin = QSpinBox()
        self.freeze_spin.setRange(0, MAX_FROZEN)
        self.freeze_spin.setValue(1)
        self.freeze_spin.setPrefix("Frozen columns: ")
        self.freeze_spin.setAccessibleName("Frozen columns")
        self.freeze_spin.setToolTip("How many first columns stay in view while the others scroll sideways.")
        self.freeze_spin.valueChanged.connect(self._on_freeze)
        bar.addWidget(self.column_combo)
        bar.addWidget(self.filter_edit, 1)
        bar.addWidget(self.stop_button)
        bar.addWidget(self.columns_button)
        bar.addWidget(self.freeze_spin)
        lay.addLayout(bar)

        self.loading = QFrame()
        load_lay = QHBoxLayout(self.loading)
        self.loading_label = QLabel("Reading the table ...")
        self.loading_label.setToolTip("Reading the row positions of the file. Nothing is changed in the file.")
        self.loading_bar = QProgressBar()
        self.loading_bar.setRange(0, 0)
        self.loading_bar.setToolTip("Working. The time depends on the size of the file.")
        self.loading_cancel = QPushButton("Cancel")
        self.loading_cancel.setToolTip("Stops reading the table and closes this window.")
        self.loading_cancel.setAutoDefault(False)
        self.loading_cancel.clicked.connect(lambda _c=False: self.cancel_loading())
        load_lay.addWidget(self.loading_label)
        load_lay.addWidget(self.loading_bar, 1)
        load_lay.addWidget(self.loading_cancel)
        self.loading.hide()
        lay.addWidget(self.loading)

        self.model = BigTableModel(None, self)
        self.model.edit_rejected.connect(self._on_rejected)
        self.model.edited.connect(self._refresh_status)
        self.view = FreezableTableView()
        self.view.setModel(self.model)
        self.view.setToolTip("Double-click a cell to edit it. Edited cells are shaded; added rows are green. Click a column "
                             "header to sort.")
        self.view.setSelectionBehavior(QTableView.SelectionBehavior.SelectItems)
        self.view.setSelectionMode(QTableView.SelectionMode.ExtendedSelection)
        self.view.setWordWrap(False)
        self.view.setTextElideMode(Qt.TextElideMode.ElideRight)
        style_table(self.view, min_section=MIN_COL, help_header=True)
        self.view.horizontalHeader().setSectionsClickable(True)
        self.view.horizontalHeader().setSortIndicatorShown(True)
        self.view.horizontalHeader().setSortIndicator(-1, Qt.SortOrder.AscendingOrder)
        self.view.horizontalHeader().sectionClicked.connect(self._on_header_clicked)
        self.view.horizontalHeader().setStretchLastSection(False)
        self.view.selectionModel().currentChanged.connect(self._on_current)
        lay.addWidget(self.view, 1)

        self.help_label = QLabel("")
        self.help_label.setWordWrap(True)
        self.help_label.setProperty("role", "dim")
        self.help_label.setToolTip("What the column of the selected cell means to a run.")
        lay.addWidget(self.help_label)

        row = QHBoxLayout()
        row.setSpacing(SPACE_S)
        self.undo_button = self._button(row, "Undo", "Undoes the last change (Ctrl+Z).", self.undo)
        self.redo_button = self._button(row, "Redo", "Redoes the change you undid (Ctrl+Y).", self.redo)
        self.insert_button = self._button(row, "Insert row", "Adds an empty row below the selected row. Type the cells into it.",
                                          self.insert_row)
        self.delete_button = self._button(row, "Delete rows", "Removes the selected rows from the saved file (Undo brings them back).",
                                          self.delete_selected)
        self.check_button = self._button(row, "Check values", "Checks every weight, taxid and age cell against what a run accepts.",
                                         self.check_values)
        row.addStretch(1)
        self.reload_button = self._button(row, "Reload", "Reads the file again from disk. Unsaved edits are lost after you confirm.",
                                          self.reload)
        self.export_button = self._button(row, "Export view...", "Writes the rows you see now (filtered and sorted, with edits) to a new file.",
                                          self.export_view)
        self.save_as_button = self._button(row, "Save as...", "Writes the table with your edits to a new file. The suggested name "
                                           "ends in _edited and leaves the original alone.", self.save_as)
        self.save_button = self._button(row, "Save", "Replaces the opened file with the edited table after you confirm. "
                                        "Use Save as to keep the original.", self.save)
        self.close_button = self._button(row, "Close", "Closes this window. Unsaved edits are lost after you confirm.", self.close)
        lay.addLayout(row)

        self.status = QLabel("")
        self.status.setToolTip("Rows shown, rows in the file and the number of cells you changed.")
        lay.addWidget(self.status)
        for seq, slot in (("Ctrl+Z", self.undo), ("Ctrl+Y", self.redo), ("Ctrl+Shift+Z", self.redo)):
            QShortcut(QKeySequence(seq), self.view, activated=slot)
        self._update_buttons()

    def _button(self, layout: QHBoxLayout, text: str, tip: str, slot: Any) -> QPushButton:
        b = QPushButton(text)
        b.setToolTip(tip)
        b.setAutoDefault(False)
        b.clicked.connect(lambda _c=False, s=slot: s())
        layout.addWidget(b)
        return b

    # ================================================================== dialog hooks (replaced in tests)

    def ask_size_choice(self, plan: bt.LoadPlan) -> str:
        box = QMessageBox(self)
        box.setWindowTitle("Large table")
        box.setIcon(QMessageBox.Icon.Warning)
        box.setText(plan.message)
        open_b = box.addButton("Open", QMessageBox.ButtonRole.AcceptRole)
        prev_b = box.addButton("Open a preview (first %s rows)" % _fmt(plan.preview_rows), QMessageBox.ButtonRole.ActionRole)
        cancel_b = box.addButton("Cancel", QMessageBox.ButtonRole.RejectRole)
        open_b.setToolTip("Reads the whole table. Scrolling stays quick afterwards; opening takes the time stated.")
        prev_b.setToolTip("Opens at once with the first rows only. Saving keeps the rest of the file unchanged.")
        cancel_b.setToolTip("Does not open the table.")
        box.setDefaultButton(prev_b)
        box.exec()
        clicked = box.clickedButton()
        return _ASK_OPEN if clicked is open_b else _ASK_PREVIEW if clicked is prev_b else _ASK_CANCEL

    def choose_save_path(self, default: str) -> Optional[str]:
        path, _f = QFileDialog.getSaveFileName(self, "Save the edited table as", default, "Tables (*.tsv *.csv *.txt *.gz);;All files (*)")
        return path or None

    def confirm_overwrite(self, path: str) -> bool:
        answer = QMessageBox.question(
            self, "Replace the original file?",
            "This replaces the file\n\n%s\n\nwith your edited table. The original content cannot be recovered afterwards. "
            "Use Save as to keep the original. Replace it?" % path,
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No, QMessageBox.StandardButton.No)
        return answer == QMessageBox.StandardButton.Yes

    def choose_export_path(self, default: str) -> Optional[str]:
        path, _f = QFileDialog.getSaveFileName(self, "Export the rows in view", default, "Tables (*.tsv *.csv *.txt *.gz);;All files (*)")
        return path or None

    def confirm_discard(self, text: str) -> bool:
        answer = QMessageBox.question(self, "Unsaved changes", text,
                                      QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No, QMessageBox.StandardButton.No)
        return answer == QMessageBox.StandardButton.Yes

    def inform(self, title: str, text: str) -> None:
        QMessageBox.information(self, title, text)

    # ================================================================== opening

    def open_path(self, path: str, *, ask: bool = True) -> bool:
        """Look at the file, warn when it is big, then read it on a worker. False when it was not opened."""
        try:
            stat = bt.stat_file(path)
        except OSError as exc:
            self.inform("Cannot open the table", "%s could not be read: %s" % (path, exc))
            return False
        self.plan = bt.plan_load(stat)
        limit: Optional[int] = None
        if ask and self.plan.warn:
            choice = self.ask_size_choice(self.plan)
            if choice == _ASK_CANCEL:
                return False
            if choice == _ASK_PREVIEW:
                limit = self.plan.preview_rows
        self.source_path = str(path)
        self._row_limit = limit
        self.path_label.setText(self.source_path)
        self._start_load(limit)
        return True

    def _start_load(self, limit: Optional[int]) -> None:
        self._job += 1
        job = self._job
        cancel = threading.Event()
        self._cancel_load = cancel
        self._busy_load = True
        self.loading_label.setText("Reading the table ...")
        self.loading.show()
        self.view.setEnabled(False)
        self._update_buttons()
        path = self.source_path
        bridge = self.bridge

        def work() -> None:
            try:
                table = bt.BigTable.open(path, row_limit=limit, cancel=cancel, progress=lambda n: bridge.progress.emit(job, n))
            except bt.Cancelled:
                bridge.loaded.emit(job, None, None)
            except Exception as exc:                                   # noqa: BLE001 - reported in the window
                bridge.loaded.emit(job, None, "%s: %s" % (type(exc).__name__, exc))
            else:
                bridge.loaded.emit(job, table, None)

        threading.Thread(target=work, name="bigtable-load", daemon=True).start()

    def cancel_loading(self) -> None:
        if self._cancel_load is not None:
            self._cancel_load.set()

    def _on_progress(self, job: int, rows: int) -> None:
        if job == self._job and self._busy_load:
            self.loading_label.setText("Reading the table ... %s rows so far" % _fmt(rows))

    def _on_loaded(self, job: int, table: Any, error: Optional[str]) -> None:
        if job != self._job:
            if table is not None:
                table.close()
            return
        self._busy_load = False
        self.loading.hide()
        self.view.setEnabled(True)
        if error is not None:
            self.inform("Cannot open the table", error)
            self._update_buttons()
            return
        if table is None:                       # cancelled
            if self.table is None:
                self.close()
            self._update_buttons()
            return
        if self.table is not None:
            self.table.close()
        self.table = table
        self._sort = None
        self.view.horizontalHeader().setSortIndicator(-1, Qt.SortOrder.AscendingOrder)
        self.model.set_table(table)
        self._fill_columns()
        self._fit_columns()
        self.view.set_frozen_count(self.freeze_spin.value())
        if table.truncated:
            self.banner.setText("Preview: only the first %s rows are open. Saving keeps the rest of the file unchanged."
                                % _fmt(table.nbase))
            self.banner.show()
        else:
            self.banner.hide()
        self._message = ""
        self._refresh_status()
        self._update_buttons()

    def is_busy(self) -> bool:
        return self._busy_load or self._busy_view

    def wait_until_idle(self, timeout: float = 20.0) -> bool:
        """Process events until the load and any filter job finished (used by tests and scripts)."""
        import time
        end = time.monotonic() + timeout
        while self.is_busy() and time.monotonic() < end:
            QApplication.processEvents()
            time.sleep(0.005)
        QApplication.processEvents()
        return not self.is_busy()

    def _fill_columns(self) -> None:
        assert self.table is not None
        self.column_combo.blockSignals(True)
        self.column_combo.clear()
        self.column_combo.addItem("All columns")
        for name in self.table.columns:
            self.column_combo.addItem(name)
        self.column_combo.blockSignals(False)
        self.columns_menu.clear()
        show_all = self.columns_menu.addAction("Show all columns")
        show_all.triggered.connect(lambda _c=False: self.show_all_columns())
        self.columns_menu.addSeparator()
        self._column_actions = []
        for c, name in enumerate(self.table.columns):
            act = self.columns_menu.addAction(name)
            act.setCheckable(True)
            act.setChecked(True)
            act.setToolTip(bt.column_help(name))
            act.toggled.connect(lambda on, col=c: self.set_column_visible(col, on))
            self._column_actions.append(act)

    def _fit_columns(self) -> None:
        t = self.table
        if t is None:
            return
        for c, name in enumerate(t.columns):
            width = len(name) + 4
            for i in range(min(SAMPLE_ROWS_FOR_WIDTH, t.nbase)):
                width = max(width, len(t.cell(i, c)) + 2)
            self.view.setColumnWidth(c, max(MIN_COL, min(MAX_COL, width * CHAR_WIDTH)))

    def set_column_visible(self, col: int, visible: bool) -> None:
        self.view.setColumnHidden(col, not visible)
        self.view.refresh_frozen()

    def show_all_columns(self) -> None:
        for c, act in enumerate(getattr(self, "_column_actions", [])):
            act.blockSignals(True)
            act.setChecked(True)
            act.blockSignals(False)
            self.view.setColumnHidden(c, False)
        self.view.refresh_frozen()

    def hidden_columns(self) -> List[str]:
        t = self.table
        return [] if t is None else [name for c, name in enumerate(t.columns) if self.view.isColumnHidden(c)]

    def _on_freeze(self, n: int) -> None:
        self.view.set_frozen_count(n)

    def _on_current(self, current: QModelIndex, _previous: QModelIndex) -> None:
        t = self.table
        if t is None or not current.isValid() or current.column() >= t.ncols:
            self.help_label.setText("")
            return
        name = t.columns[current.column()]
        self.help_label.setText("%s: %s" % (name, bt.column_help(name) or "A column the run does not read by name."))

    # ================================================================== filter and sort

    def current_filters(self) -> List[bt.Filter]:
        t = self.table
        text = self.filter_edit.text().strip()
        if t is None or not text:
            return []
        idx = self.column_combo.currentIndex() - 1
        if idx < 0:
            return bt.parse_filter_text(text, t.columns)
        out: List[bt.Filter] = []
        for term in text.split("&&"):
            term = term.strip()
            if not term:
                continue
            parsed = bt._FILTER_RE.match("x" + term) if term[:1] in "<>=!" else None
            if parsed and parsed.group("op") != ":" and parsed.group("col") == "x":
                out.append(bt.Filter(idx, bt._OP_NAMES[parsed.group("op")], parsed.group("val")))
            else:
                out.append(bt.Filter(idx, "contains", term))
        return out

    def apply_filter(self) -> None:
        """Compute the filtered and sorted view on a worker thread (a running job is cancelled first)."""
        self._filter_timer.stop()
        t = self.table
        if t is None or self._busy_load:
            return
        self.stop_view()
        filters = self.current_filters()
        if not filters and self._sort is None:
            t.view = t.natural_order()
            self.model.reset_view()
            self._refresh_status()
            return
        self._view_id += 1
        vid = self._view_id
        bridge = self.bridge
        self._busy_view = True
        self.model.editable = False
        self.stop_button.show()
        self._message = "Working ..."
        self._refresh_status()
        self._view_job = bt.ViewJob(t, filters, self._sort, lambda rows, err, v=vid: bridge.view_done.emit(v, rows, err)).start()

    def stop_view(self) -> None:
        if self._view_job is not None:
            self._view_job.cancel()
            self._view_job.join(5.0)
            self._view_job = None
        if self._busy_view:
            self._busy_view = False
            self._view_id += 1                                     # a late result is ignored
            self.model.editable = True
            self.stop_button.hide()
            self._message = "Stopped."
            self._refresh_status()

    def _on_view_done(self, vid: int, rows: Any, error: Optional[str]) -> None:
        if vid != self._view_id or self.table is None:
            return
        self._busy_view = False
        self._view_job = None
        self.model.editable = True
        self.stop_button.hide()
        if error is not None:
            self._message = "Could not filter: %s" % error
        elif rows is not None:
            self.table.view = rows
            self.model.reset_view()
            self._message = ""
        self._refresh_status()

    def _on_header_clicked(self, col: int) -> None:
        """Sort cycle: ascending, descending, back to file order."""
        header = self.view.horizontalHeader()
        if self._sort is not None and self._sort.column == col:
            if not self._sort.descending:
                self._sort = bt.SortSpec(col, True)
                header.setSortIndicator(col, Qt.SortOrder.DescendingOrder)
            else:
                self._sort = None
                header.setSortIndicator(-1, Qt.SortOrder.AscendingOrder)
        else:
            self._sort = bt.SortSpec(col, False)
            header.setSortIndicator(col, Qt.SortOrder.AscendingOrder)
        self.apply_filter()

    def sort_by(self, col: int, descending: bool = False) -> None:
        self._sort = bt.SortSpec(col, descending)
        self.view.horizontalHeader().setSortIndicator(col, Qt.SortOrder.DescendingOrder if descending else Qt.SortOrder.AscendingOrder)
        self.apply_filter()

    # ================================================================== editing

    def _selected_positions(self) -> List[int]:
        sel = self.view.selectionModel()
        rows = {i.row() for i in sel.selectedIndexes()}
        cur = self.view.currentIndex()
        if not rows and cur.isValid():
            rows.add(cur.row())
        return sorted(rows)

    def insert_row(self) -> None:
        t = self.table
        if t is None or self._busy_view or self._busy_load:
            return
        rows = self._selected_positions()
        pos = rows[-1] if rows else len(t.view) - 1
        t.insert_row(pos)
        self.model.reset_view()
        self.view.setCurrentIndex(self.model.index(min(pos + 1, len(t.view) - 1), 0))
        self._refresh_status()

    def delete_selected(self) -> None:
        t = self.table
        if t is None or self._busy_view or self._busy_load:
            return
        if t.delete_rows(self._selected_positions()):
            self.model.reset_view()
            self._refresh_status()

    def undo(self) -> None:
        self._undo_redo(True)

    def redo(self) -> None:
        self._undo_redo(False)

    def _undo_redo(self, undo: bool) -> None:
        t = self.table
        if t is None or self._busy_view or self._busy_load:
            return
        cmd = t.undo() if undo else t.redo()
        if cmd is None:
            return
        if cmd[0] == "set":
            pos = self.model.view_position(cmd[1])
            if pos >= 0:
                idx = self.model.index(pos, cmd[2])
                self.model.dataChanged.emit(idx, idx)
        else:
            self.model.reset_view()
        self._refresh_status()

    def _on_rejected(self, text: str) -> None:
        self._message = "Not changed: %s" % text
        self._refresh_status(error=True)

    def check_values(self) -> None:
        t = self.table
        if t is None:
            return
        problems = t.validate_all()
        if not problems:
            self._message = "Every weight, taxid and age value is acceptable."
        else:
            rid, col, text = problems[0]
            self._message = "%d problem%s found. First: row %d, %s: %s" % (
                len(problems), "" if len(problems) == 1 else "s", rid + 1, t.columns[col], text)
        self._refresh_status()

    # ================================================================== saving

    def save_as(self) -> Optional[str]:
        t = self.table
        if t is None or self._busy_load:
            return None
        path = self.choose_save_path(bt.edited_sibling(self.source_path))
        if not path:
            return None
        same = os.path.abspath(path) == os.path.abspath(self.source_path)
        if os.path.exists(path):
            if not self.confirm_overwrite(path):
                return None
            return self._write(path, overwrite=True)
        return self._write(path, overwrite=same)

    def save(self) -> Optional[str]:
        t = self.table
        if t is None or self._busy_load:
            return None
        if not self.confirm_overwrite(self.source_path):
            return None
        return self._write(self.source_path, overwrite=True)

    def _write(self, path: str, *, overwrite: bool) -> Optional[str]:
        t = self.table
        assert t is not None
        opened = self.source_path
        try:
            t.save(path, overwrite=overwrite)
        except (OSError, bt.Cancelled) as exc:
            self.inform("Could not save", "The table was not saved: %s" % exc)
            return None
        self._message = "Saved %s." % path
        self.status.setToolTip(os.path.abspath(path))
        self.saved.emit(opened, path)
        self.source_path = path
        self.path_label.setText(path)
        self._start_load(self._row_limit)                       # show the file as written, with no edits pending
        return path

    def export_view(self) -> Optional[str]:
        t = self.table
        if t is None or self._busy_load or self._busy_view:
            return None
        base = bt.edited_sibling(self.source_path).replace("_edited", "_view")
        path = self.choose_export_path(base)
        if not path:
            return None
        if os.path.exists(path):
            self.inform("Not exported", "%s already exists. Choose a name that does not exist yet; an export never replaces a file." % path)
            return None
        try:
            n = t.export_view(path)
        except OSError as exc:
            self.inform("Could not export", "The rows were not exported: %s" % exc)
            return None
        self._message = "Exported %s rows to %s." % (_fmt(n), path)
        self._refresh_status()
        self.status.setToolTip(os.path.abspath(path))
        return path

    def reload(self) -> None:
        t = self.table
        if t is None or self._busy_load:
            return
        if t.is_dirty and not self.confirm_discard("Reloading drops the %d changed cell%s and any added or deleted rows. Reload anyway?"
                                                   % (t.edited_cells, "" if t.edited_cells == 1 else "s")):
            return
        self._start_load(self._row_limit)

    def closeEvent(self, event: Any) -> None:  # noqa: N802
        t = self.table
        if t is not None and t.is_dirty and not getattr(self, "_force_close", False):
            if not self.confirm_discard("This window has unsaved edits (%d changed cell%s). Close and lose them?"
                                        % (t.edited_cells, "" if t.edited_cells == 1 else "s")):
                event.ignore()
                return
        self.cancel_loading()
        self.stop_view()
        super().closeEvent(event)

    def close_forced(self) -> None:
        self._force_close = True
        self.close()

    # ================================================================== status

    def _update_buttons(self) -> None:
        t = self.table
        busy = self._busy_load
        have = t is not None and not busy
        self.undo_button.setEnabled(have and t.can_undo())
        self.redo_button.setEnabled(have and t.can_redo())
        for b in (self.insert_button, self.delete_button, self.check_button, self.reload_button, self.export_button,
                  self.save_as_button, self.save_button):
            b.setEnabled(have)

    def _refresh_status(self, error: bool = False) -> None:
        t = self.table
        if t is None:
            self.status.setText(self._message)
            return
        parts = ["Showing %s of %s rows." % (_fmt(len(t.view)), _fmt(t.total_rows))]
        extra = []
        if t.edited_cells:
            extra.append("edited %s cell%s" % (_fmt(t.edited_cells), "" if t.edited_cells == 1 else "s"))
        if t.added:
            extra.append("added %s row%s" % (_fmt(len(t.added)), "" if len(t.added) == 1 else "s"))
        if t.deleted:
            extra.append("deleted %s row%s" % (_fmt(len(t.deleted)), "" if len(t.deleted) == 1 else "s"))
        parts.append((", ".join(extra).capitalize() + ".") if extra else "No edits.")
        if self._message:
            parts.append(self._message)
        self.status.setText(" ".join(parts))
        set_property(self.status, "role", "error" if error else "")
        self._update_buttons()

    def edited_count_text(self) -> str:
        return self.status.text()


def open_table_viewer(parent: Optional[QWidget], path: str, *, on_saved: Any = None, ask: bool = True,
                      dialog_class: Any = None) -> Optional[TableViewerDialog]:
    """Open the table at *path* in a non-modal viewer window; ``on_saved(opened_path, written_path)`` is called after each save.

    Returns the window (kept alive by *parent*), or ``None`` when the table was not opened.
    """
    dlg = (dialog_class or TableViewerDialog)(parent)
    if on_saved is not None:
        dlg.saved.connect(on_saved)
    if not dlg.open_path(path, ask=ask):
        dlg.deleteLater()
        return None
    holder = parent if parent is not None else QApplication.instance()
    if holder is not None:
        keep = getattr(holder, "_table_viewers", None)
        if keep is None:
            keep = []
            try:
                holder._table_viewers = keep
            except AttributeError:
                pass
        keep.append(dlg)
    dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, False)
    dlg.show()
    return dlg
