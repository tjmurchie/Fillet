"""The full metadata workspace of the Samples page: every column of the sheet in a large table with column help, a
summary of what the plausibility step can use, column filter and show/hide, frozen first columns and a pop-out window.

The view shows the *same* sheet as the library table: it owns a peer :class:`~.sample_table.SheetModel` (own column set,
shared sheet, undo history and problems), so an edit made here appears in the other table and the other way round.
"""
from __future__ import annotations

from typing import Any, List, Optional, Set

from qtpy.QtCore import QTimer, Qt, Signal
from qtpy.QtWidgets import (QCheckBox, QDialog, QFrame, QHBoxLayout, QLabel, QLineEdit, QMenu,
                            QPushButton, QSpinBox, QTableView, QToolButton, QVBoxLayout, QWidget)

from fillet.wizard import metahelp
from fillet.wizard.emit import Sheet

from ..style import GLYPH_OK, GLYPH_WARNING, SPACE_S, SPACE_XS, auto_fit_columns, repolish, style_table
from ..workers import TaskRunner
from .flow_layout import FlowLayout
from .help_header import CUE_COLOURS, CUE_NAMES
from .sample_table import LARGE_SHEET_ROWS, SheetDelegate, SheetModel, SheetView


def legend_html() -> str:
    """One line explaining the header colour bands (and the diamond) of the Full metadata table."""
    chips = " &nbsp; ".join('<span style="color:%s">&#9632;</span> %s' % (CUE_COLOURS[k], CUE_NAMES[k])
                            for k in ("essential", "feature", "ghost"))
    return "<b>Header colours:</b> %s &nbsp; (&#9670; = read by the plausibility step; click ? for help)" % chips

SUMMARY_DELAY_MS = 500
SUMMARY_DELAY_LARGE_MS = 1500
MAX_FROZEN = 6


class FreezableSheetView(SheetView):
    """A sheet view whose first columns can stay in place while the rest scrolls sideways (an overlay view that shares
    the model and the selection)."""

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
        view.setItemDelegate(SheetDelegate(view))
        view.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        view.verticalHeader().hide()
        view.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        view.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        view.setAlternatingRowColors(True)
        view.setWordWrap(False)
        view.setTextElideMode(Qt.TextElideMode.ElideMiddle)
        view.setSelectionMode(QTableView.SelectionMode.ExtendedSelection)
        view.setObjectName("frozenColumns")
        view.setToolTip("The frozen first columns stay in view while the other columns scroll sideways.")
        style_table(view, min_section=60)
        view.horizontalHeader().setStretchLastSection(False)
        view.horizontalHeader().setSectionResizeMode(view.horizontalHeader().ResizeMode.Fixed)
        view.setStyleSheet("QTableView#frozenColumns { border: none; border-right: 2px solid palette(mid); }")
        self.viewport().stackUnder(view)
        self.horizontalHeader().sectionResized.connect(self._section_resized)
        self.model().modelReset.connect(self.refresh_frozen)        # connected after the overlay's own reset, so it runs last
        self.verticalScrollBar().valueChanged.connect(view.verticalScrollBar().setValue)
        view.verticalScrollBar().valueChanged.connect(self.verticalScrollBar().setValue)
        self._frozen = view

    def _section_resized(self, logical: int, _old: int, new: int) -> None:
        if self._frozen is not None:
            self._frozen.setColumnWidth(logical, new)
            self._update_frozen_geometry()

    def visible_logical(self) -> List[int]:
        header = self.horizontalHeader()
        return [c for c in range(header.count()) if not self.isColumnHidden(c)]

    def refresh_frozen(self) -> None:
        view = self._frozen
        if view is None:
            return
        n = self._frozen_count
        keep = set(self.visible_logical()[:n]) if n else set()
        for c in range(self.horizontalHeader().count()):
            view.setColumnHidden(c, c not in keep)
            view.setColumnWidth(c, self.columnWidth(c))
        view.setVisible(bool(keep))
        self._update_frozen_geometry()

    def _update_frozen_geometry(self) -> None:
        view = self._frozen
        if view is None or view.isHidden():
            return
        width = sum(view.columnWidth(c) for c in range(view.horizontalHeader().count()) if not view.isColumnHidden(c))
        view.setGeometry(self.verticalHeader().width() + self.frameWidth(), self.frameWidth(), width,
                         self.viewport().height() + self.horizontalHeader().height())

    def resizeEvent(self, event: Any) -> None:  # noqa: N802
        super().resizeEvent(event)
        self._update_frozen_geometry()


class PlausibilityStrip(QFrame):
    """One line that says how many libraries give the plausibility step a place and an age, with a way to find the rest
    and to open the Plausibility page. The count is made on a worker from a copy of the sheet."""

    jump_requested = Signal()
    select_requested = Signal(object)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setObjectName("plausibilityStrip")
        self.setFrameShape(QFrame.Shape.StyledPanel)
        self._sheet_getter: Any = None
        self.summary = metahelp.InputSummary()
        self._tasks = TaskRunner(self)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(SUMMARY_DELAY_MS)
        self._timer.timeout.connect(self.refresh)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(SPACE_S, SPACE_XS, SPACE_S, SPACE_XS)
        outer.setSpacing(SPACE_XS)
        row = QHBoxLayout()
        row.setSpacing(SPACE_S)
        outer.addLayout(row)
        title = QLabel("<b>Plausibility inputs</b>")
        title.setToolTip("Which libraries have the place and age that the plausibility step reads: latitude, longitude and age_BP.")
        self.label = QLabel("")
        self.label.setWordWrap(True)
        self.label.setTextFormat(Qt.TextFormat.PlainText)
        self.label.setAccessibleName("Plausibility inputs summary")
        self.select_button = QPushButton("Select rows without coordinates")
        self.select_button.setToolTip("Select the rows that have no usable latitude and longitude in the table, so you can fill them in. "
                                      "Those libraries use the run-wide plausibility table instead of one of their own.")
        self.select_button.setAutoDefault(False)
        self.select_button.clicked.connect(lambda _c=False: self.select_requested.emit(list(self.summary.missing_rows)))
        self.jump_button = QPushButton("Go to Plausibility")
        self.jump_button.setToolTip("Open the Plausibility page, where the plausibility table is built from these coordinates and ages. "
                                    "Everything entered so far is kept.")
        self.jump_button.setAutoDefault(False)
        self.jump_button.clicked.connect(lambda _c=False: self.jump_requested.emit())
        row.addWidget(title, 0, Qt.AlignmentFlag.AlignTop)
        row.addWidget(self.label, 1)
        buttons = QHBoxLayout()
        buttons.setSpacing(SPACE_S)
        buttons.addStretch(1)
        buttons.addWidget(self.select_button)
        buttons.addWidget(self.jump_button)
        outer.addLayout(buttons)
        self.select_button.setEnabled(False)

    def set_sheet_getter(self, getter: Any) -> None:
        self._sheet_getter = getter

    def schedule(self, large: bool = False) -> None:
        self._timer.setInterval(SUMMARY_DELAY_LARGE_MS if large else SUMMARY_DELAY_MS)
        self._timer.start()

    def refresh(self) -> None:
        sheet = self._sheet_getter() if self._sheet_getter is not None else None
        if sheet is None or not sheet.columns:
            self._apply(metahelp.InputSummary(), None)
            return
        snap = Sheet(columns=list(sheet.columns), rows=[list(r) for r in sheet.rows], edited=False, source=None)
        self._tasks.submit("summary", lambda: metahelp.summarise_inputs(snap), self._on_summary)

    def _on_summary(self, result: Any, error: Optional[str]) -> None:
        self._apply(result if error is None and result is not None else metahelp.InputSummary(), error)

    def _apply(self, summary: Any, error: Optional[str]) -> None:
        self.summary = summary
        if error:
            self.label.setText("%s the summary could not be made: %s" % (GLYPH_WARNING, error))
        else:
            good = summary.n_rows > 0 and summary.n_missing == 0
            self.label.setText("%s %s" % (GLYPH_OK if good else GLYPH_WARNING, summary.text()))
        self.label.setToolTip("\n".join(summary.problems) if summary.problems else "")
        self.select_button.setEnabled(bool(summary.missing_rows))
        repolish(self.label)


class FullMetadataView(QWidget):
    """Every column of the sheet, with column help and the tools to work with a wide table."""

    jump_requested = Signal()
    edited = Signal()
    popout_requested = Signal()

    def __init__(self, main_model: SheetModel, parent: Optional[QWidget] = None, *, popout_button: bool = True) -> None:
        super().__init__(parent)
        self._model = main_model.make_peer("All", parent=self, catalogue=True)   # + ghost columns of the catalogue
        self._model.mark_plausibility = True
        self._hidden: Set[str] = set()
        self._filter = ""
        self._model.edited.connect(self.edited)
        main_model.history_changed.connect(self._update_buttons)
        self._model.dataChanged.connect(self._schedule_summary)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, SPACE_S, 0, 0)
        lay.setSpacing(SPACE_S)

        self.strip = PlausibilityStrip(self)
        self.strip.set_sheet_getter(self._model.sheet)
        self.strip.jump_requested.connect(self.jump_requested)
        self.strip.select_requested.connect(self.select_rows)
        lay.addWidget(self.strip)

        self.size_label = QLabel("")
        self.size_label.setWordWrap(True)
        self.size_label.setProperty("role", "warning")
        self.size_label.setAccessibleName("Large sheet warning")
        self.size_label.setVisible(False)
        lay.addWidget(self.size_label)

        self.legend = QLabel(legend_html())
        self.legend.setTextFormat(Qt.TextFormat.RichText)
        self.legend.setWordWrap(True)
        self.legend.setAccessibleName("Column colour legend")
        self.legend.setToolTip("Blue band: Essential, the column is needed for the run. Green: filling it enables a feature (hover the header). "
                               "Grey: not in your sheet yet. Click the ? in a header for details.")
        lay.addWidget(self.legend)

        self._build_toolbar(lay, popout_button)

        self.table = FreezableSheetView()
        self.table.setModel(self._model)
        self.table.setItemDelegate(SheetDelegate(self.table))
        self.table.setSelectionBehavior(QTableView.SelectionBehavior.SelectItems)
        self.table.setSelectionMode(QTableView.SelectionMode.ExtendedSelection)
        self.table.setAlternatingRowColors(True)
        self.table.setWordWrap(False)
        self.table.setTextElideMode(Qt.TextElideMode.ElideMiddle)
        style_table(self.table, min_section=60, help_header=True)
        self.table.horizontalHeader().setStretchLastSection(False)
        self.table.horizontalHeader().setDefaultSectionSize(150)
        self.table.setAccessibleName("Full metadata table")
        self.table.setMinimumHeight(300)
        self.table.horizontalHeader().setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.table.horizontalHeader().customContextMenuRequested.connect(self._header_menu)
        self.table.context_builder = self._cell_menu
        self.table.message.connect(self._show_message)
        self.table.find_requested.connect(lambda: self.find_edit.setFocus())
        self.table.horizontalHeader().sectionResized.connect(lambda *_a: None)
        self._model.history_changed.connect(self._update_buttons)
        sel = self.table.selectionModel()
        if sel is not None:
            sel.currentColumnChanged.connect(lambda *_a: self._show_column_help())
        lay.addWidget(self.table, 1)

        self.help_label = QLabel("")
        self.help_label.setWordWrap(True)
        self.help_label.setTextFormat(Qt.TextFormat.PlainText)
        self.help_label.setAccessibleName("Column help")
        self.help_label.setProperty("role", "dim")
        lay.addWidget(self.help_label)
        self._model.modelReset.connect(self._after_reset)           # after the table's own reset handling
        self._after_reset()

    # ------------------------------------------------------------------ construction

    def _build_toolbar(self, lay: QVBoxLayout, popout_button: bool) -> None:
        def button(text: str, tip: str, slot: Any, row: QHBoxLayout) -> QPushButton:
            b = QPushButton(text)
            b.setToolTip(tip)
            b.setAutoDefault(False)
            b.clicked.connect(lambda _c=False: slot())
            row.addWidget(b)
            return b

        row = FlowLayout(v_spacing=SPACE_S)         # wraps on a narrow page instead of being cut off
        row.setSpacing(SPACE_S)
        self.undo_button = button("Undo", "Undo the last change to the sheet (Ctrl+Z). The history is shared with the library table.", self.undo, row)
        self.redo_button = button("Redo", "Redo the change you undid (Ctrl+Y).", self.redo, row)
        self.copy_button = button("Copy", "Copy the selected cells as tab-separated text that spreadsheets can paste (Ctrl+C).",
                                  lambda: self.table.copy_selection(), row)
        self.paste_button = button("Paste", "Paste copied cells with their top-left cell at the selected cell (Ctrl+V).",
                                   lambda: self.table.paste_clipboard(), row)
        self.fill_down_button = button("Fill down", "Copy the first selected cell of each column into the cells below it in the selection (Ctrl+D).",
                                       lambda: self.table.fill_down(), row)
        self.insert_row_button = button("Insert row", "Insert an empty row above the selected row, or at the end when nothing is selected.",
                                        self.insert_row, row)
        self.delete_rows_button = button("Delete rows", "Delete the rows of the selected cells from the sheet (Undo brings them back).",
                                         self.delete_selected_rows, row)
        row.addStretch(1)
        lay.addLayout(row)
        row = QHBoxLayout()
        row.setSpacing(SPACE_S)
        row.addWidget(QLabel("Set selected cells to:"))
        self.value_edit = QLineEdit()
        self.value_edit.setPlaceholderText("value for the selected cells")
        self.value_edit.setAccessibleName("Value for the selected cells (full metadata)")
        self.value_edit.setToolTip("Text to put into every selected cell; press Enter or Apply.")
        self.value_edit.returnPressed.connect(self.apply_value)
        row.addWidget(self.value_edit, 1)
        self.apply_button = button("Apply", "Put the typed value into every selected cell.", self.apply_value, row)
        self.popout_button = QPushButton("Open in a large window")
        self.popout_button.setToolTip("Show the full sheet in a resizable window of its own. It is the same sheet: edits made there and "
                                      "here appear in both.")
        self.popout_button.setAutoDefault(False)
        self.popout_button.clicked.connect(lambda _c=False: self.popout_requested.emit())
        self.popout_button.setVisible(popout_button)
        row.addWidget(self.popout_button)
        lay.addLayout(row)

        row = FlowLayout(v_spacing=SPACE_S)
        row.setSpacing(SPACE_S)
        row.addWidget(QLabel("Filter columns:"))
        self.filter_edit = QLineEdit()
        self.filter_edit.setPlaceholderText("part of a column name")
        self.filter_edit.setAccessibleName("Column filter")
        self.filter_edit.setClearButtonEnabled(True)
        self.filter_edit.setMinimumWidth(80)
        self.value_edit.setMinimumWidth(80)
        self.filter_edit.setToolTip("Only columns whose name contains this text are shown (not case sensitive). Clear it to show them all again.")
        self.filter_edit.textChanged.connect(self.set_column_filter)
        row.addWidget(self.filter_edit, 1)
        self.columns_button = QToolButton()
        self.columns_button.setText("Columns")
        self.columns_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.columns_button.setToolTip("Choose which columns are shown. The data of a hidden column stays in the sheet and in saved files.")
        self.columns_menu = QMenu(self.columns_button)
        self.columns_menu.aboutToShow.connect(self._fill_columns_menu)
        self.columns_button.setMenu(self.columns_menu)
        row.addWidget(self.columns_button)
        row.addWidget(QLabel("Freeze first"))
        self.freeze_spin = QSpinBox()
        self.freeze_spin.setRange(0, MAX_FROZEN)
        self.freeze_spin.setValue(1)
        self.freeze_spin.setSuffix(" columns")
        self.freeze_spin.setAccessibleName("Frozen columns")
        self.freeze_spin.setToolTip("Keep this many columns, counted from the left of the shown ones, in view while the others scroll "
                                    "sideways, so the library id stays visible. 0 turns it off.")
        self.freeze_spin.valueChanged.connect(self.set_frozen_columns)
        row.addWidget(self.freeze_spin)
        self.plaus_only = QCheckBox("Only plausibility columns")
        self.plaus_only.setToolTip("Show only the columns the plausibility step reads (marked with a diamond), plus the library id.")
        self.plaus_only.toggled.connect(lambda _on: self._apply_columns())
        lay.addLayout(row)
        row = QHBoxLayout()
        row.setSpacing(SPACE_S)
        row.addWidget(self.plaus_only)
        row.addWidget(QLabel("Find:"))
        self.find_edit = QLineEdit()
        self.find_edit.setPlaceholderText("find in the table")
        self.find_edit.setAccessibleName("Find in the full table")
        self.find_edit.setToolTip("Text to look for in the shown columns; Enter selects the next match.")
        self.find_edit.returnPressed.connect(self.find_next)
        self.find_edit.setMinimumWidth(80)
        row.addWidget(self.find_edit, 1)
        self.find_label = QLabel("")
        self.find_label.setProperty("role", "dim")
        self.find_label.setAccessibleName("Find result (full metadata)")
        row.addWidget(self.find_label)
        row.addStretch(1)
        lay.addLayout(row)

        self.message_label = QLabel("")
        self.message_label.setProperty("role", "dim")
        self.message_label.setAccessibleName("Edit message (full metadata)")
        lay.addWidget(self.message_label)

    # ------------------------------------------------------------------ access

    def model(self) -> SheetModel:
        return self._model

    def _show_message(self, text: str) -> None:
        self.message = text
        self.message_label.setText(text)

    message = ""

    # ------------------------------------------------------------------ columns: filter, show/hide, freeze

    def column_names(self) -> List[str]:
        return [self._model.column_name(c) for c in range(self._model.columnCount())]

    def hidden_columns(self) -> List[str]:
        return [n for c, n in enumerate(self.column_names()) if self.table.isColumnHidden(c)]

    def shown_columns(self) -> List[str]:
        return [n for c, n in enumerate(self.column_names()) if not self.table.isColumnHidden(c)]

    def _wanted(self, name: str) -> bool:
        if name in self._hidden:
            return False
        if self._filter and self._filter.lower() not in name.lower():
            return False
        if self.plaus_only.isChecked():
            return metahelp.feeds_plausibility(name) or metahelp.column_help(name).canonical == "library_id"
        return True

    def _apply_columns(self) -> None:
        for c, name in enumerate(self.column_names()):
            self.table.setColumnHidden(c, not self._wanted(name))
        self.table.set_frozen_count(self.freeze_spin.value())

    def set_column_filter(self, text: str) -> None:
        self._filter = text.strip()
        self._apply_columns()

    def set_column_hidden(self, name: str, hidden: bool) -> None:
        (self._hidden.add if hidden else self._hidden.discard)(name)
        self._apply_columns()

    def show_all_columns(self) -> None:
        self._hidden.clear()
        self.filter_edit.setText("")
        self.plaus_only.setChecked(False)
        self._apply_columns()

    def set_frozen_columns(self, n: int) -> None:
        if self.freeze_spin.value() != n:
            self.freeze_spin.setValue(n)
            return
        self.table.set_frozen_count(n)

    def _fill_columns_menu(self) -> None:
        menu = self.columns_menu
        menu.clear()
        menu.addAction("Show all columns", self.show_all_columns)
        menu.addAction("Show only plausibility columns", lambda: self.plaus_only.setChecked(True))
        menu.addSeparator()
        for c, name in enumerate(self.column_names()):
            act = menu.addAction(metahelp.mark(name).replace("&", "&&"))
            act.setCheckable(True)
            act.setChecked(not self.table.isColumnHidden(c))
            act.toggled.connect(lambda on, n=name: self.set_column_hidden(n, not on))
        if not self._model.columnCount():
            menu.addAction("No columns yet").setEnabled(False)

    def _header_menu(self, pos: Any) -> None:
        header = self.table.horizontalHeader()
        section = header.logicalIndexAt(pos)
        if section < 0:
            return
        name = self._model.column_name(section)
        self.table.selectColumn(section)
        menu = QMenu(self)
        menu.addAction("Hide this column", lambda: self.set_column_hidden(name, True))
        menu.addAction("Show all columns", self.show_all_columns)
        menu.addSeparator()
        menu.addAction("Sort ascending", lambda: self.sort_by(section, False))
        menu.addAction("Sort descending", lambda: self.sort_by(section, True))
        menu.exec_(header.mapToGlobal(pos))

    def _cell_menu(self, menu: QMenu) -> None:
        add = menu.addAction
        add("Cut\tCtrl+X", lambda: self.table.cut_selection())
        add("Copy\tCtrl+C", lambda: self.table.copy_selection())
        add("Paste\tCtrl+V", lambda: self.table.paste_clipboard())
        add("Clear contents\tDel", lambda: self.table.clear_selection())
        menu.addSeparator()
        add("Fill down\tCtrl+D", lambda: self.table.fill_down())
        add("Fill right\tCtrl+R", lambda: self.table.fill_right())
        add("Fill series\tCtrl+Shift+D", lambda: self.table.fill_series())
        menu.addSeparator()
        add("Insert row above", lambda: self.insert_row())
        add("Delete row(s)", lambda: self.delete_selected_rows())

    def _after_reset(self) -> None:
        self._hidden &= set(self.column_names())
        auto_fit_columns(self.table, min_width=80)
        self._apply_columns()
        self._update_buttons()
        self._update_size_warning()
        self._schedule_summary()
        self._show_column_help()

    # ------------------------------------------------------------------ help, size, summary

    def current_column_name(self) -> str:
        cur = self.table.currentIndex()
        return self._model.column_name(cur.column()) if cur.isValid() and cur.column() < self._model.columnCount() else ""

    def _show_column_help(self) -> None:
        name = self.current_column_name()
        if not name:
            self.help_label.setText("Select a cell to see what its column means, which values are allowed and whether the "
                                    "plausibility step reads it. Columns marked with a diamond feed plausibility.")
            return
        h = metahelp.column_help(name)
        text = "%s: %s Allowed: %s." % (name, h.meaning, h.allowed)
        if h.feeds == metahelp.FEEDS_YES:
            text += " Feeds plausibility: %s" % h.plausibility
        elif h.feeds == metahelp.FEEDS_PARTLY:
            text += " Partly used by plausibility: %s" % h.plausibility
        else:
            text += " Not read by the plausibility step."
        self.help_label.setText(text)

    def _update_size_warning(self) -> None:
        n = len(self._model.sheet().rows)
        large = n > LARGE_SHEET_ROWS
        if large:
            self.size_label.setText("%s Large sheet: %d rows. To keep editing responsive the undo history is limited to 10 steps and the "
                                    "plausibility summary refreshes after a pause. Sorting, filling or pasting into a whole column can "
                                    "take a few seconds." % (GLYPH_WARNING, n))
        self.size_label.setVisible(large)

    def _schedule_summary(self, *_args: Any) -> None:
        self.strip.schedule(self._model.is_large())

    def _update_buttons(self) -> None:
        has = bool(self._model.sheet().columns)
        self.undo_button.setEnabled(self._model.can_undo())
        self.redo_button.setEnabled(self._model.can_redo())
        for b in (self.copy_button, self.paste_button, self.fill_down_button, self.insert_row_button, self.delete_rows_button, self.apply_button):
            b.setEnabled(has)
        self._update_size_warning()

    # ------------------------------------------------------------------ editing (all through the shared model)

    def undo(self) -> bool:
        done = self._model.undo()
        self._show_message("Undone" if done else "")
        return done

    def redo(self) -> bool:
        done = self._model.redo()
        self._show_message("Redone" if done else "")
        return done

    def apply_value(self, value: Optional[str] = None) -> int:
        text = self.value_edit.text() if not isinstance(value, str) else value
        n = self.table.apply_value(text)
        self._show_message("Set %d cell%s" % (n, "" if n == 1 else "s"))
        return n

    def insert_row(self) -> List[int]:
        rows = self.table.selection_rows()
        at = rows[0] if rows else self._model.rowCount()
        added = self._model.insert_rows(at)
        if added and self._model.columnCount():
            self.table.select_block(added[0], 0, 1, self._model.columnCount())
        return added

    def delete_selected_rows(self) -> int:
        rows, _cols = self.table._target()
        n = self._model.remove_rows(rows)
        if n:
            self._show_message("Deleted %d row%s" % (n, "" if n == 1 else "s"))
        return n

    def sort_by(self, vcol: int, descending: bool = False) -> bool:
        done = self._model.sort_by(vcol, descending)
        self._show_message("Sorted by %s%s" % (self._model.column_name(vcol), " (descending)" if descending else "") if done else "Already in order")
        return done

    def select_rows(self, rows: Any) -> int:
        """Select whole rows (sheet row numbers, 0-based) and scroll to the first."""
        rows = [r for r in rows if 0 <= r < self._model.rowCount()]
        if not rows or not self._model.columnCount():
            return 0
        from qtpy.QtCore import QItemSelection, QItemSelectionModel
        sel = QItemSelection()
        last = self._model.columnCount() - 1
        for r in rows:
            sel.select(self._model.index(r, 0), self._model.index(r, last))
        sm = self.table.selectionModel()
        sm.select(sel, QItemSelectionModel.SelectionFlag.ClearAndSelect)
        sm.setCurrentIndex(self._model.index(rows[0], 0), QItemSelectionModel.SelectionFlag.NoUpdate)
        self.table.scrollTo(self._model.index(rows[0], 0))
        self._show_message("Selected %d row%s" % (len(rows), "" if len(rows) == 1 else "s"))
        return len(rows)

    def find_next(self) -> Optional[tuple]:
        query = self.find_edit.text()
        if not query:
            self.find_label.setText("")
            return None
        hits = [(r, c) for r, c in self._model.find(query) if not self.table.isColumnHidden(c)]
        self.find_label.setText("%d match%s" % (len(hits), "" if len(hits) == 1 else "es") if hits else "no matches")
        if not hits:
            return None
        cur = self.table.currentIndex()
        here = (cur.row(), cur.column()) if cur.isValid() else (-1, -1)
        nxt = next((h for h in hits if h > here), hits[0])
        self.table.select_block(nxt[0], nxt[1], 1, 1)
        self.table.scrollTo(self._model.index(nxt[0], nxt[1]))
        return nxt


class MetadataDialog(QDialog):
    """The full sheet in a window of its own (same sheet as the page: edits are live in both)."""

    jump_requested = Signal()
    edited = Signal()

    def __init__(self, main_model: SheetModel, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Sample metadata")
        self.setModal(False)
        self.setSizeGripEnabled(True)
        self.resize(1280, 760)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(SPACE_S, SPACE_S, SPACE_S, SPACE_S)
        self.view = FullMetadataView(main_model, parent=self, popout_button=False)
        self.view.jump_requested.connect(self.jump_requested)
        self.view.edited.connect(self.edited)
        lay.addWidget(self.view, 1)
        row = QHBoxLayout()
        row.addStretch(1)
        self.close_button = QPushButton("Close")
        self.close_button.setToolTip("Close this window. The sheet and your edits stay as they are.")
        self.close_button.setAutoDefault(False)
        self.close_button.clicked.connect(self.close)
        row.addWidget(self.close_button)
        lay.addLayout(row)
