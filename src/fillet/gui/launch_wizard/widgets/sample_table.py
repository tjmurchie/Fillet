"""The batch-sheet table: a lazy ``QAbstractTableModel`` over the sheet the emitter and validator share.

The model shows the cells of an :class:`fillet.wizard.emit.Sheet` as they are (every original column, in its original
order, aliases such as ``age_years_bp`` and unknown columns included); a *column set* only chooses which columns are
visible. Editing writes the text back into the sheet and sets ``sheet.edited``. Rows are never reordered or reformatted,
and the model does not parse anything: it asks :mod:`fillet.wizard.sheetops` for how a column is edited.

Check boxes are used for the yes/no columns (``include``, ``is_control``, the ``skip_*`` flags). Unticking writes
``FALSE`` and ticking ``TRUE``; a cell the user did not touch keeps its original text (``yes``, ``0``, ...).

Per-row problems come from the validator: ``set_issues`` takes (sheet row, column name or None, severity, text) and the
model tints the cell (or the library cell when no column is named), puts a glyph in the row header and a tooltip on the
cells.
"""
from __future__ import annotations

from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

from qtpy.QtCore import QAbstractTableModel, QItemSelection, QItemSelectionModel, QModelIndex, QPoint, Qt, Signal
from qtpy.QtGui import QBrush, QColor
from qtpy.QtWidgets import (QApplication, QComboBox, QFileDialog, QHBoxLayout, QLineEdit, QMenu, QStyledItemDelegate,
                            QTableView, QToolButton, QWidget)

from fillet.wizard import columninfo, metahelp, sheetedit, sheetops
from fillet.wizard.emit import Sheet

from ..style import GLYPH_ERROR, GLYPH_OK, GLYPH_WARNING, style_table
from .help_header import ROLE_CUE, ROLE_HELP

#: sheet-column numbers from here up are "ghost" catalogue columns: not in the sheet until something is typed in them
GHOST_BASE = 1_000_000

def _rv(enum_value: Any) -> int:
    """Integer value of a Qt enum member (PyQt6 enums are not ints)."""
    return int(getattr(enum_value, "value", enum_value))


R_DISPLAY = _rv(Qt.ItemDataRole.DisplayRole)
R_EDIT = _rv(Qt.ItemDataRole.EditRole)
R_CHECK = _rv(Qt.ItemDataRole.CheckStateRole)
R_TOOLTIP = _rv(Qt.ItemDataRole.ToolTipRole)
R_BACKGROUND = _rv(Qt.ItemDataRole.BackgroundRole)
R_FOREGROUND = _rv(Qt.ItemDataRole.ForegroundRole)
ROLE_COLUMN_KIND = _rv(Qt.ItemDataRole.UserRole) + 1
ROLE_CHOICES = _rv(Qt.ItemDataRole.UserRole) + 2
ROLE_RAW = _rv(Qt.ItemDataRole.UserRole) + 3
_TRUE_WORDS = ("true", "yes", "1", "t", "y")
_FALSE_WORDS = ("false", "no", "0", "f", "n")


def _is_checked(text: str, column: str) -> bool:
    low = text.strip().lower()
    if not low:
        return column == "include"          # a blank include means "include"
    return low in _TRUE_WORDS


def _check_value(value: Any) -> bool:
    raw = getattr(value, "value", value)
    try:
        return int(raw) == 2
    except (TypeError, ValueError):
        return bool(value)


LARGE_SHEET_ROWS = 5000                      # above this the table keeps a short undo history and the page warns
LARGE_UNDO_LIMIT = 10
NORMAL_UNDO_LIMIT = 100


class _Core:
    """What all views of one sheet share: the sheet, its undo history, its problems and its on-disk baseline."""

    def __init__(self, sheet: Sheet) -> None:
        self.sheet = sheet
        self.undo = sheetedit.UndoStack()
        self.baseline: Optional[Tuple[List[str], List[List[str]]]] = None
        self.cell_issues: Dict[Tuple[int, int], Tuple[str, List[str]]] = {}
        self.row_issues: Dict[int, Tuple[str, List[str]]] = {}
        self.path_status: Dict[str, str] = {}
        self.local: Dict[Tuple[int, int], Tuple[str, List[str]]] = {}
        self.models: List[Any] = []              # weak references to the models that show this sheet
        self.notifying = False


class SheetModel(QAbstractTableModel):
    """See the module docstring.

    Several models can show the same sheet (:meth:`make_peer`): each has its own column set, but the sheet, the undo history
    and the problems are shared, and a change made through one is announced to the others, so every view stays current.
    """

    edited = Signal()
    history_changed = Signal()

    def __init__(self, sheet: Optional[Sheet] = None, parent: Optional[QWidget] = None, *, _core: Optional[_Core] = None) -> None:
        super().__init__(parent)
        fresh = _core is None
        self._core: _Core = _core if _core is not None else _Core(sheet if sheet is not None else Sheet(columns=[], rows=[], edited=False, source=None))
        self._set = "All"
        self._visible: List[int] = []
        self.mark_plausibility = False           # header text carries a diamond on columns the plausibility step reads
        self.catalogue = False                   # also show catalogue columns that are not in the sheet yet (ghost columns)
        self._ghosts: List[str] = []
        self.header_help = True                  # answer the header help/cue roles
        if fresh:
            self._set_baseline()
        self._rebuild_visible()
        if fresh:
            self._recheck(emit=False)
        self._link_to_peers()

    # shared state lives in the core so that peers see one sheet
    @property
    def _sheet(self) -> Sheet:
        return self._core.sheet

    @_sheet.setter
    def _sheet(self, value: Sheet) -> None:
        self._core.sheet = value

    @property
    def _undo(self) -> "sheetedit.UndoStack":
        return self._core.undo

    @property
    def _baseline(self) -> Optional[Tuple[List[str], List[List[str]]]]:
        return self._core.baseline

    @_baseline.setter
    def _baseline(self, value: Optional[Tuple[List[str], List[List[str]]]]) -> None:
        self._core.baseline = value

    @property
    def _cell_issues(self) -> Dict[Tuple[int, int], Tuple[str, List[str]]]:
        return self._core.cell_issues

    @property
    def _row_issues(self) -> Dict[int, Tuple[str, List[str]]]:
        return self._core.row_issues

    @property
    def _path_status(self) -> Dict[str, str]:
        return self._core.path_status

    @_path_status.setter
    def _path_status(self, value: Dict[str, str]) -> None:
        self._core.path_status = value

    @property
    def _local(self) -> Dict[Tuple[int, int], Tuple[str, List[str]]]:
        return self._core.local

    @_local.setter
    def _local(self, value: Dict[Tuple[int, int], Tuple[str, List[str]]]) -> None:
        self._core.local = value

    # ------------------------------------------------------------------ peers

    def make_peer(self, column_set: str = "All", parent: Optional[QWidget] = None, *, catalogue: bool = False) -> "SheetModel":
        """A second model over the same sheet (own column set; edits, undo and problems are shared). With *catalogue* it
        also lists the catalogue columns the sheet does not have yet as ghost columns (added on first use)."""
        peer = SheetModel(parent=parent, _core=self._core)
        peer._set = column_set
        peer.catalogue = catalogue
        peer._rebuild_visible()
        return peer

    def _link_to_peers(self) -> None:
        import weakref
        live = []
        for ref in self._core.models:
            other = ref()
            if other is None:
                continue
            try:
                other.modelReset.connect(self._peer_reset)
                self.modelReset.connect(other._peer_reset)
                other.dataChanged.connect(self._peer_data)
                self.dataChanged.connect(other._peer_data)
                other.headerDataChanged.connect(self._peer_header)
                self.headerDataChanged.connect(other._peer_header)
            except RuntimeError:                  # the other model was deleted by Qt
                continue
            live.append(ref)
        live.append(weakref.ref(self))
        self._core.models = live

    def _peer_reset(self) -> None:
        core = self._core
        if core.notifying:
            return
        core.notifying = True
        try:
            self.beginResetModel()
            self._rebuild_visible()
            self.endResetModel()
        finally:
            core.notifying = False

    def _peer_data(self, top_left: QModelIndex, bottom_right: QModelIndex, roles: Any = None) -> None:
        core = self._core
        if core.notifying or not self.rowCount() or not self.columnCount():
            return
        core.notifying = True
        try:
            r0 = max(0, min(top_left.row(), self.rowCount() - 1))
            r1 = max(r0, min(bottom_right.row(), self.rowCount() - 1))
            self.dataChanged.emit(self.index(r0, 0), self.index(r1, self.columnCount() - 1), roles if roles is not None else [])
        finally:
            core.notifying = False

    def _peer_header(self, orientation: Any, first: int, last: int) -> None:
        core = self._core
        if core.notifying:
            return
        core.notifying = True
        try:
            if orientation == Qt.Orientation.Vertical:
                self.headerDataChanged.emit(orientation, first, last)
        finally:
            core.notifying = False

    # ------------------------------------------------------------------ sheet and column set

    def sheet(self) -> Sheet:
        return self._sheet

    def set_sheet(self, sheet: Optional[Sheet]) -> None:
        self.beginResetModel()
        self._sheet = sheet if sheet is not None else Sheet(columns=[], rows=[], edited=False, source=None)
        self._cell_issues.clear()
        self._row_issues.clear()
        self._undo.clear()
        self._undo.limit = LARGE_UNDO_LIMIT if len(self._sheet.rows) > LARGE_SHEET_ROWS else NORMAL_UNDO_LIMIT
        self._set_baseline()
        self._rebuild_visible()
        self._recheck(emit=False)
        self.endResetModel()
        self.history_changed.emit()

    def is_large(self) -> bool:
        return len(self._sheet.rows) > LARGE_SHEET_ROWS

    def _set_baseline(self) -> None:
        """Remember the table as it is on disk (None for a table that exists only here), so an undo back to it is not an edit."""
        s = self._sheet
        self._baseline = None if s.edited else (list(s.columns), [list(r) for r in s.rows])

    def mark_saved(self) -> None:
        """The table now equals its file: it is no longer edited."""
        self._sheet.edited = False
        self._set_baseline()

    def _sync_edited(self) -> None:
        if self._baseline is not None:
            s = self._sheet
            s.edited = not (list(s.columns) == self._baseline[0] and [list(r) for r in s.rows] == self._baseline[1])

    def column_set(self) -> str:
        return self._set

    def set_column_set(self, name: str) -> None:
        if name == self._set:
            return
        self.beginResetModel()
        self._set = name
        self._rebuild_visible()
        self.endResetModel()

    def _rebuild_visible(self) -> None:
        self._visible = sheetops.visible_columns(self._sheet, self._set)
        self._ghosts = []
        if self.catalogue and self._set == "All":
            have = {sheetops.canonical(c) for c in self._sheet.columns}
            self._ghosts = [n for n in columninfo.catalogue_columns() if n not in have]
            self._visible = self._visible + [GHOST_BASE + k for k in range(len(self._ghosts))]

    def is_ghost_column(self, col: int) -> bool:
        return 0 <= col < len(self._visible) and self._visible[col] >= GHOST_BASE

    def ghost_names(self) -> List[str]:
        return list(self._ghosts)

    def _name_of(self, sheet_col: int) -> str:
        return self._ghosts[sheet_col - GHOST_BASE] if sheet_col >= GHOST_BASE else self._sheet.columns[sheet_col]

    def _materialise(self, sheet_col: int) -> int:
        """Real sheet column for *sheet_col*; a ghost column is added to the sheet now (first use)."""
        if sheet_col < GHOST_BASE:
            return sheet_col
        return self.add_column(self._ghosts[sheet_col - GHOST_BASE])

    def _resolve(self, sheet_cols: Sequence[int]) -> List[int]:
        """Real sheet columns for a list that may hold ghosts. Names are read first because adding a column renumbers
        the ghosts; real columns keep their numbers (a new column goes to the end)."""
        named = [(c, self._ghosts[c - GHOST_BASE] if c >= GHOST_BASE else None) for c in sheet_cols]
        return [c if name is None else self.add_column(name) for c, name in named]

    def refresh_columns(self) -> None:
        """Re-read the sheet's columns (after a column was added) keeping the column set."""
        self.beginResetModel()
        self._rebuild_visible()
        self.endResetModel()

    def visible_columns(self) -> List[int]:
        return list(self._visible)

    def column_name(self, col: int) -> str:
        return self._name_of(self._visible[col])

    def sheet_column(self, col: int) -> int:
        return self._visible[col]

    def visible_index_of(self, sheet_col: int) -> Optional[int]:
        return self._visible.index(sheet_col) if sheet_col in self._visible else None

    def column_kind(self, col: int) -> str:
        return sheetops.column_kind(self.column_name(col))

    def column_choices(self, col: int) -> Tuple[str, ...]:
        return sheetops.column_choices(sheetops.canonical(self.column_name(col)))

    # ------------------------------------------------------------------ model protocol

    def rowCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: N802
        return 0 if parent.isValid() else len(self._sheet.rows)

    def columnCount(self, parent: QModelIndex = QModelIndex()) -> int:  # noqa: N802
        return 0 if parent.isValid() else len(self._visible)

    def _text(self, row: int, sheet_col: int) -> str:
        if sheet_col >= GHOST_BASE:
            return ""
        values = self._sheet.rows[row]
        return values[sheet_col] if sheet_col < len(values) else ""

    def data(self, index: QModelIndex, role: Any = R_DISPLAY) -> Any:  # noqa: N802
        if not index.isValid():
            return None
        role = _rv(role)
        row, col = index.row(), index.column()
        sheet_col = self._visible[col]
        text = self._text(row, sheet_col)
        cname = self._name_of(sheet_col)
        kind = sheetops.column_kind(cname)
        if role == R_DISPLAY:
            if kind == "bool":
                return ""
            if kind == "path" and text.strip():
                glyph = {"ok": GLYPH_OK, "missing": GLYPH_ERROR, "wrong_type": GLYPH_WARNING}.get(self._path_status.get(text.strip(), ""), "")
                return ("%s %s" % (glyph, text)) if glyph else text
            return text
        if role == R_EDIT or role == ROLE_RAW:
            return text
        if role == R_CHECK and kind == "bool":
            checked = _is_checked(text, sheetops.canonical(cname))
            return Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked
        if role == R_TOOLTIP:
            issue = self._issue_at(row, sheet_col)
            if issue:
                return "\n".join(issue[1])
            return text or None
        if role == R_BACKGROUND:
            issue = self._issue_at(row, sheet_col)
            if issue is not None:
                return QBrush(QColor("#6b2020" if issue[0] == "error" else "#5c4a10"))
            return None
        if role == R_FOREGROUND:
            if self._issue_at(row, sheet_col) is not None:
                return QBrush(QColor("#ffffff"))
            return None
        if role == ROLE_COLUMN_KIND:
            return kind
        if role == ROLE_CHOICES:
            return list(sheetops.column_choices(sheetops.canonical(cname)))
        return None

    def setData(self, index: QModelIndex, value: Any, role: Any = R_EDIT) -> bool:  # noqa: N802
        if not index.isValid():
            return False
        role = _rv(role)
        row, sheet_col = index.row(), self._visible[index.column()]
        if role == R_CHECK:
            new = "TRUE" if _check_value(value) else "FALSE"
        elif role == R_EDIT:
            new = "" if value is None else str(value)
        else:
            return False
        if sheet_col >= GHOST_BASE:
            if not new.strip():
                return True                         # typing nothing in a ghost column does not add it
            sheet_col = self._materialise(sheet_col)
        self._undo.push(self._sheet)
        if sheetops.set_cell(self._sheet, row, sheet_col, new):
            self.dataChanged.emit(index, index)
            self._after_edit()
        else:
            self._undo.discard_last()
        return True

    def flags(self, index: QModelIndex) -> Any:
        if not index.isValid():
            return Qt.ItemFlag.NoItemFlags
        base = Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
        if self.column_kind(index.column()) == "bool":
            return base | Qt.ItemFlag.ItemIsUserCheckable
        return base | Qt.ItemFlag.ItemIsEditable

    def column_cue(self, section: int) -> str:
        """Header cue of a visible column: essential / feature / ghost / '' (see :mod:`help_header`)."""
        if not (0 <= section < len(self._visible)):
            return ""
        name = self._name_of(self._visible[section])
        if self._visible[section] >= GHOST_BASE:
            return "ghost"
        if columninfo.is_essential(name):
            return "essential"
        if columninfo.is_feature_enabling(name):
            return "feature"
        return ""

    def headerData(self, section: int, orientation: Any, role: Any = R_DISPLAY) -> Any:  # noqa: N802
        role = _rv(role)
        if orientation == Qt.Orientation.Horizontal:
            if section >= len(self._visible):
                return None
            name = self._name_of(self._visible[section])
            ghost = self._visible[section] >= GHOST_BASE
            if role == R_DISPLAY:
                return metahelp.mark(name) if self.mark_plausibility else name
            if role == R_TOOLTIP:
                extra = ("\nEssential: needed for the run." if columninfo.is_essential(name) else
                         "\nEnables: %s" % columninfo.enables_text(name) if columninfo.is_feature_enabling(name) else "")
                return metahelp.tooltip_text(name) + extra + ("\nNot in your sheet yet: it is added when you type a value here." if ghost else "")
            if role == ROLE_HELP and self.header_help:
                return columninfo.help_markdown(name)
            if role == ROLE_CUE and self.header_help:
                return self.column_cue(section)
            return None
        if role == R_DISPLAY:
            issue = self._row_issues.get(section)
            glyph = ""
            if issue:
                glyph = (GLYPH_ERROR if issue[0] == "error" else GLYPH_WARNING) + " "
            return "%s%d" % (glyph, section + 1)
        if role == R_TOOLTIP:
            issue = self._row_issues.get(section)
            return "\n".join(issue[1]) if issue else None
        return None

    # ------------------------------------------------------------------ editing operations

    def _after_edit(self) -> None:
        self._recheck()
        self.history_changed.emit()
        self.edited.emit()

    def _issue_at(self, row: int, sheet_col: int) -> Optional[Tuple[str, List[str]]]:
        """Problem of a cell: the validator's and the immediate checks' texts together (errors win), else the row's problem for the library cell."""
        if sheet_col >= GHOST_BASE:
            return None
        checked = self._cell_issues.get((row, sheet_col))
        local = self._local.get((row, sheet_col))
        if checked is None and local is None:
            if sheetops.norm_col(self._sheet.columns[sheet_col]) == "library_id":
                return self._row_issues.get(row)
            return None
        parts = [p for p in (checked, local) if p is not None]
        severity = "error" if any(p[0] == "error" for p in parts) else "warning"
        return severity, [t for p in parts for t in p[1]]

    def _recheck(self, emit: bool = True) -> None:
        """Recompute the immediate cell checks (ranges, numbers, required values, repeated ids, missing files)."""
        self._local = {}
        for p in sheetedit.cell_problems(self._sheet, self._path_status):
            sev, texts = self._local.get((p.row, p.col), ("warning", []))
            self._local[(p.row, p.col)] = ("error" if "error" in (sev, p.severity) else "warning", texts + [p.text])
        if emit and self.rowCount() and self.columnCount():
            self.dataChanged.emit(self.index(0, 0), self.index(self.rowCount() - 1, self.columnCount() - 1),
                                  [R_BACKGROUND, R_FOREGROUND, R_TOOLTIP])

    def local_problem_count(self) -> Tuple[int, int]:
        """(errors, warnings) among the immediate cell checks."""
        errors = sum(1 for sev, _t in self._local.values() if sev == "error")
        return errors, len(self._local) - errors

    def header_problems(self) -> List[str]:
        return sheetedit.column_problems(self._sheet)

    def _mutate(self, fn: Callable[[Sheet], Any], *, structural: bool = True) -> Any:
        """Run one sheet edit with undo: *fn* returns a count (or a list) that is empty/zero when nothing changed."""
        self._undo.push(self._sheet)
        if structural:
            self.beginResetModel()
        try:
            result = fn(self._sheet)
        except Exception:
            if structural:
                self._rebuild_visible()
                self.endResetModel()
            self._undo.discard_last()
            raise
        if structural:
            self._cell_issues.clear()
            self._row_issues.clear()
            self._rebuild_visible()
            self.endResetModel()
        if result:
            if not structural and self.rowCount() and self.columnCount():
                self.dataChanged.emit(self.index(0, 0), self.index(self.rowCount() - 1, self.columnCount() - 1))
            self._after_edit()
        else:
            self._undo.discard_last()
        return result

    def add_fastq_rows(self, pairs: Sequence[sheetops.FastqPair]) -> List[int]:
        columns_before = len(self._sheet.columns)
        first = len(self._sheet.rows)

        added_rows: List[int] = []

        def wrapped(sheet: Sheet) -> Any:
            added_rows.extend(sheetops.add_fastq_rows(sheet, pairs))
            return added_rows or len(sheet.columns) != columns_before or len(sheet.rows) != first

        self._mutate(wrapped)
        return added_rows

    def remove_rows(self, rows: Sequence[int]) -> int:
        return int(self._mutate(lambda s: sheetops.remove_rows(s, rows)) or 0)

    def fill_column(self, sheet_col: int, value: str, rows: Optional[Sequence[int]] = None) -> int:
        return int(self._mutate(lambda s: sheetops.fill_column(s, sheet_col, value, rows), structural=False) or 0)

    def set_coordinates(self, assignments: Dict[int, Optional[Tuple[float, float]]]) -> int:
        """Write ``{sheet row: (lat, lon)}`` into the latitude/longitude cells as one undoable edit (``None`` empties the
        row's pair). The columns are added when the sheet has none. Returns the number of cells changed."""
        from fillet.wizard import mapmodel
        structural = not mapmodel.sheet_has_coordinate_columns(self._sheet)
        return int(self._mutate(lambda s: mapmodel.set_coordinates(s, assignments), structural=structural) or 0)

    def add_column(self, name: str) -> int:
        found: List[int] = []

        def run(sheet: Sheet) -> bool:
            before = len(sheet.columns)
            found.append(sheetops.ensure_column(sheet, name))
            return len(sheet.columns) != before

        self._mutate(run)
        return found[0]

    def append_sheet(self, other: Sheet) -> int:
        return int(self._mutate(lambda s: sheetops.append_sheet(s, other) or bool(other.columns)) or 0)

    # ------------------------------------------------------------------ spreadsheet editing (visible-column coordinates)

    def _cols(self, vcols: Sequence[int]) -> List[int]:
        return self._resolve([self._visible[c] for c in sorted({c for c in vcols if 0 <= c < len(self._visible)})])

    def can_undo(self) -> bool:
        return self._undo.can_undo()

    def can_redo(self) -> bool:
        return self._undo.can_redo()

    def undo(self) -> bool:
        self.beginResetModel()
        done = self._undo.undo(self._sheet)
        self._cell_issues.clear()
        self._row_issues.clear()
        self._sync_edited()
        self._rebuild_visible()
        self._recheck(emit=False)
        self.endResetModel()
        if done:
            self.history_changed.emit()
            self.edited.emit()
        return done

    def redo(self) -> bool:
        self.beginResetModel()
        done = self._undo.redo(self._sheet)
        self._cell_issues.clear()
        self._row_issues.clear()
        self._sync_edited()
        self._rebuild_visible()
        self._recheck(emit=False)
        self.endResetModel()
        if done:
            self.history_changed.emit()
            self.edited.emit()
        return done

    def copy_text(self, rows: Sequence[int], vcols: Sequence[int]) -> str:
        rows = [r for r in sorted(set(rows)) if 0 <= r < len(self._sheet.rows)]
        return sheetedit.format_clipboard(sheetedit.copy_block(self._sheet, rows, self._cols(vcols)))

    def paste_text(self, text: str, row: int, vcol: int, selection_rows: Sequence[int] = (), selection_vcols: Sequence[int] = ()) -> Tuple[int, int, int]:
        """Paste clipboard text with its top-left cell at (*row*, visible column *vcol*). One value pasted onto a larger
        selection fills the whole selection. Returns (cells changed, rows added, columns added)."""
        grid = sheetedit.parse_clipboard(text)
        self.last_paste = None
        if not grid:
            return 0, 0, 0
        if len(grid) >= 1 and sheetedit.detect_header(grid, self._sheet.columns) and (len(grid) > 1 or len(grid[0]) > 1):
            outcome_h: List[Any] = []

            def run_header(sheet: Sheet) -> int:
                res_h = sheetedit.paste_by_header(sheet, grid, row)
                outcome_h.append(res_h)
                return res_h.cells + res_h.rows_added + res_h.columns_added

            self._mutate(run_header)
            self.last_paste = outcome_h[0]
            return self.last_paste.cells, self.last_paste.rows_added, self.last_paste.columns_added
        if not self._visible:
            return 0, 0, 0
        sel_rows = sorted({r for r in selection_rows if 0 <= r < len(self._sheet.rows)})
        sel_cols = self._cols(selection_vcols)
        if len(grid) == 1 and len(grid[0]) == 1 and len(sel_rows) * len(sel_cols) > 1:
            n = self.set_value(sel_rows, selection_vcols, grid[0][0])
            return n, 0, 0
        cols = [self._visible[c] for c in range(max(0, vcol), len(self._visible))]
        if self._set != "All":                      # a focused column set does not grow: extra columns are left out
            grid = [list(line[:len(cols)]) for line in grid]
        if any(c >= GHOST_BASE for c in cols):      # only ghost columns the pasted block reaches are added to the sheet
            width = max(len(line) for line in grid)
            cols = self._resolve(cols[:width]) if width <= len(cols) else self._resolve(cols)
        outcome: List[Any] = []

        def run(sheet: Sheet) -> int:
            res = sheetedit.paste_block(sheet, grid, row, cols)
            outcome.append(res)
            return res.cells + res.rows_added + res.columns_added

        self._mutate(run)
        res = outcome[0]
        return res.cells, res.rows_added, res.columns_added

    def clear_cells(self, rows: Sequence[int], vcols: Sequence[int]) -> int:
        cols = self._cols(vcols)
        return int(self._mutate(lambda s: sheetedit.clear_cells(s, rows, cols), structural=False) or 0)

    def set_value(self, rows: Sequence[int], vcols: Sequence[int], value: str) -> int:
        cols = self._cols(vcols)
        return int(self._mutate(lambda s: sheetedit.set_cells(s, rows, cols, value), structural=False) or 0)

    def fill_down(self, rows: Sequence[int], vcols: Sequence[int]) -> int:
        cols = self._cols(vcols)
        return int(self._mutate(lambda s: sheetedit.fill_down(s, rows, cols), structural=False) or 0)

    def fill_right(self, rows: Sequence[int], vcols: Sequence[int]) -> int:
        cols = self._cols(vcols)
        left = None
        if len(cols) == 1 and cols[0] in self._visible and self._visible.index(cols[0]) > 0:
            left = self._visible[self._visible.index(cols[0]) - 1]
            if left >= GHOST_BASE:
                left = None
        return int(self._mutate(lambda s: sheetedit.fill_right(s, rows, cols, left), structural=False) or 0)

    def fill_series(self, rows: Sequence[int], vcols: Sequence[int]) -> int:
        cols = self._cols(vcols)
        return int(self._mutate(lambda s: sheetedit.fill_series(s, rows, cols), structural=False) or 0)

    def insert_rows(self, at: int, count: int = 1) -> List[int]:
        return list(self._mutate(lambda s: sheetedit.insert_rows(s, at, count)) or [])

    def insert_column(self, vat: int, name: Optional[str] = None) -> int:
        """Insert an empty column before visible column *vat* (at the end when out of range); the column set shows it."""
        at = self._visible[vat] if 0 <= vat < len(self._visible) else len(self._sheet.columns)
        if at >= GHOST_BASE:
            at = len(self._sheet.columns)
        made: List[int] = []

        def run(sheet: Sheet) -> bool:
            made.append(sheetedit.insert_column(sheet, at, name))
            return True

        self._mutate(run)
        return made[0]

    def delete_columns(self, vcols: Sequence[int]) -> int:
        cols = self._cols(vcols)
        return int(self._mutate(lambda s: sheetedit.delete_columns(s, cols)) or 0)

    def rename_column(self, vcol: int, name: str) -> bool:
        if not (0 <= vcol < len(self._visible)):
            return False
        col = self._visible[vcol]
        if col >= GHOST_BASE:
            return False
        return bool(self._mutate(lambda s: sheetedit.rename_column(s, col, name)))

    def sort_by(self, vcol: int, descending: bool = False) -> bool:
        if not (0 <= vcol < len(self._visible)):
            return False
        col = self._visible[vcol]
        if col >= GHOST_BASE:
            return False
        return bool(self._mutate(lambda s: sheetedit.sort_rows(s, col, descending)))

    def find(self, query: str, *, case: bool = False, whole: bool = False, regex: bool = False) -> List[Tuple[int, int]]:
        """Matching cells as (row, visible column), in reading order (hidden columns are not searched)."""
        hits = sheetedit.find_cells(self._sheet, query, case=case, whole=whole, regex=regex,
                                 cols=[c for c in self._visible if c < GHOST_BASE])
        out = []
        for r, c in hits:
            vis = self.visible_index_of(c)
            if vis is not None:
                out.append((r, vis))
        return out

    def replace(self, query: str, replacement: str, cells: Optional[Sequence[Tuple[int, int]]] = None, *,
                case: bool = False, whole: bool = False, regex: bool = False) -> int:
        """Replace in the given (row, visible column) cells, or in every matching cell when *cells* is None."""
        sheet_cells = None if cells is None else [(r, self._visible[v]) for r, v in cells
                                                  if 0 <= v < len(self._visible) and self._visible[v] < GHOST_BASE]
        if sheet_cells is None:
            sheet_cells = [(r, self._visible[v]) for r, v in self.find(query, case=case, whole=whole, regex=regex)]
        return int(self._mutate(lambda s: sheetedit.replace_cells(s, query, replacement, case=case, whole=whole,
                                                                    regex=regex, cells=sheet_cells), structural=False) or 0)

    # ------------------------------------------------------------------ issues and path status

    def set_issues(self, issues: Sequence[Tuple[int, Optional[str], str, str]]) -> None:
        """Replace the per-row problems: (sheet row, column name or None, severity, text)."""
        self._cell_issues.clear()
        self._row_issues.clear()
        for row, column, severity, text in issues:
            if not (0 <= row < len(self._sheet.rows)):
                continue
            sev, texts = self._row_issues.get(row, ("warning", []))
            self._row_issues[row] = ("error" if "error" in (sev, severity) else "warning", texts + [text])
            col = sheetops.column_index(self._sheet, column) if column else None
            if col is not None:
                csev, ctexts = self._cell_issues.get((row, col), ("warning", []))
                self._cell_issues[(row, col)] = ("error" if "error" in (csev, severity) else "warning", ctexts + [text])
        if self.rowCount():
            self.dataChanged.emit(self.index(0, 0), self.index(self.rowCount() - 1, max(0, self.columnCount() - 1)))
            self.headerDataChanged.emit(Qt.Orientation.Vertical, 0, self.rowCount() - 1)

    def issue_rows(self) -> Dict[int, str]:
        return {r: sev for r, (sev, _t) in self._row_issues.items()}

    def issue_texts(self, row: int) -> List[str]:
        return list(self._row_issues.get(row, ("", []))[1])

    def path_values(self) -> List[str]:
        """Distinct non-empty cells of the path columns (what a status check should look at)."""
        out: List[str] = []
        seen = set()
        for sheet_col, name in enumerate(self._sheet.columns):
            if sheetops.column_kind(name) != "path":
                continue
            for r in range(len(self._sheet.rows)):
                text = self._text(r, sheet_col).strip()
                if text and text not in seen:
                    seen.add(text)
                    out.append(text)
        return out

    def set_path_status(self, status: Dict[str, str]) -> None:
        self._path_status = dict(status)
        self._recheck(emit=False)
        if self.rowCount() and self.columnCount():
            self.dataChanged.emit(self.index(0, 0), self.index(self.rowCount() - 1, self.columnCount() - 1),
                                  [R_DISPLAY, R_BACKGROUND, R_FOREGROUND, R_TOOLTIP])


READS_FILTER = "Reads (*.fastq *.fq *.fastq.gz *.fq.gz *.fasta *.fa *.fna *.gz);;All files (*)"
FILE_FILTERS = {"r1_path": READS_FILTER, "r2_path": READS_FILTER, "bam_path": "BAM (*.bam);;All files (*)",
                "maf_path": "MAF (*.maf *.maf.gz *.gz);;All files (*)"}


def pick_file(parent: Any, current: str, column: str) -> str:
    """Ask for a file for a path cell of *column* (replaced in tests)."""
    import os
    start = os.path.dirname(os.path.expanduser(current)) if current else os.getcwd()
    chosen, _ = QFileDialog.getOpenFileName(parent, "Choose a file for %s" % column, start,
                                            FILE_FILTERS.get(sheetops.canonical(column), "All files (*)"))
    return chosen


class PathCellEditor(QWidget):
    """Editor of a file-path cell: a line edit (paste or type a path) and a ``...`` button that opens a file chooser."""

    chosen = Signal()

    def __init__(self, column: str, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.column = column
        self.setAutoFillBackground(True)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)
        self.edit = QLineEdit()
        self.browse = QToolButton()
        self.browse.setText("...")
        self.browse.setToolTip("Choose a file for this cell")
        self.browse.setAccessibleName("Choose file for %s" % column)
        self.browse.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.browse.clicked.connect(self._browse)
        lay.addWidget(self.edit, 1)
        lay.addWidget(self.browse)
        self.setFocusProxy(self.edit)

    def _browse(self) -> None:
        path = pick_file(self, self.edit.text().strip(), self.column)
        if path:
            self.edit.setText(path)
            self.chosen.emit()


class SheetDelegate(QStyledItemDelegate):
    """Combo boxes for the choice columns (editable, so an unknown value in the sheet survives), a text box with a file
    chooser button for the path columns; text elsewhere."""

    def createEditor(self, parent: QWidget, option: Any, index: QModelIndex) -> QWidget:  # noqa: N802
        if index.data(ROLE_COLUMN_KIND) == "path":
            editor = PathCellEditor(str(index.model().headerData(index.column(), Qt.Orientation.Horizontal) or "path"), parent)
            editor.chosen.connect(lambda e=editor: (self.commitData.emit(e), self.closeEditor.emit(e)))
            return editor
        if index.data(ROLE_COLUMN_KIND) == "choice":
            combo = QComboBox(parent)
            combo.setEditable(True)
            combo.addItem("")
            combo.addItems([str(c) for c in (index.data(ROLE_CHOICES) or [])])
            combo.setInsertPolicy(QComboBox.InsertPolicy.NoInsert)
            return combo
        return super().createEditor(parent, option, index)

    def setEditorData(self, editor: QWidget, index: QModelIndex) -> None:  # noqa: N802
        if isinstance(editor, PathCellEditor):
            editor.edit.setText(str(index.data(Qt.ItemDataRole.EditRole) or ""))
        elif isinstance(editor, QComboBox):
            editor.setCurrentText(str(index.data(Qt.ItemDataRole.EditRole) or ""))
        else:
            super().setEditorData(editor, index)

    def setModelData(self, editor: QWidget, model: Any, index: QModelIndex) -> None:  # noqa: N802
        if isinstance(editor, PathCellEditor):
            model.setData(index, editor.edit.text().strip(), Qt.ItemDataRole.EditRole)
        elif isinstance(editor, QComboBox):
            model.setData(index, editor.currentText(), Qt.ItemDataRole.EditRole)
        else:
            super().setModelData(editor, model, index)


class SheetView(QTableView):
    """The table with spreadsheet keys: Ctrl+C/X/V copy, cut and paste a block as tab-separated text, Delete clears the
    selection, Ctrl+Z and Ctrl+Y undo and redo, Ctrl+D fills down, Ctrl+R fills right, Ctrl+Shift+D continues a series
    and Ctrl+F opens find and replace. All of it goes through :class:`SheetModel`, so every change can be undone."""

    find_requested = Signal()
    message = Signal(str)
    files_dropped = Signal(list)                      # local file paths dropped anywhere on the table
    path_cell_dropped = Signal(int, int, str)         # row, visible column, path: one file dropped on a path cell

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.context_builder: Optional[Callable[[QMenu], None]] = None
        self.setAcceptDrops(True)
        self.viewport().setAcceptDrops(True)

    @staticmethod
    def _local_paths(event: Any) -> List[str]:
        mime = event.mimeData()
        if mime is None or not mime.hasUrls():
            return []
        return [u.toLocalFile() for u in mime.urls() if u.isLocalFile() and u.toLocalFile()]

    def dragEnterEvent(self, event: Any) -> None:  # noqa: N802
        if self._local_paths(event):
            event.acceptProposedAction()
        else:
            super().dragEnterEvent(event)

    def dragMoveEvent(self, event: Any) -> None:  # noqa: N802
        if self._local_paths(event):
            event.acceptProposedAction()
        else:
            super().dragMoveEvent(event)

    def dropEvent(self, event: Any) -> None:  # noqa: N802
        paths = self._local_paths(event)
        if not paths:
            super().dropEvent(event)
            return
        pos = event.pos()
        idx = self.indexAt(pos)
        model = self.model()
        if idx.isValid() and len(paths) == 1 and model is not None and model.column_kind(idx.column()) == "path":
            self.path_cell_dropped.emit(idx.row(), idx.column(), paths[0])
        else:
            self.files_dropped.emit(paths)
        event.acceptProposedAction()

    # ---- selection

    def selection_rows(self) -> List[int]:
        sel = self.selectionModel()
        return sorted({i.row() for i in sel.selectedIndexes()}) if sel is not None else []

    def selection_columns(self) -> List[int]:
        sel = self.selectionModel()
        return sorted({i.column() for i in sel.selectedIndexes()}) if sel is not None else []

    def _target(self) -> Tuple[List[int], List[int]]:
        """Rows and visible columns to act on: the selection, else the current cell."""
        rows, cols = self.selection_rows(), self.selection_columns()
        if not rows or not cols:
            cur = self.currentIndex()
            if cur.isValid():
                return [cur.row()], [cur.column()]
            return [], []
        return rows, cols

    def select_block(self, row: int, col: int, n_rows: int, n_cols: int) -> None:
        model = self.model()
        if model is None or not model.rowCount() or not model.columnCount():
            return
        r1, c1 = min(row + n_rows - 1, model.rowCount() - 1), min(col + n_cols - 1, model.columnCount() - 1)
        r0, c0 = min(row, model.rowCount() - 1), min(col, model.columnCount() - 1)
        sel = QItemSelection(model.index(r0, c0), model.index(max(r0, r1), max(c0, c1)))
        self.selectionModel().setCurrentIndex(model.index(r0, c0), QItemSelectionModel.SelectionFlag.NoUpdate)
        self.selectionModel().select(sel, QItemSelectionModel.SelectionFlag.ClearAndSelect)

    # ---- clipboard and editing commands (also used by the page's buttons and menus)

    def copy_selection(self) -> bool:
        rows, cols = self._target()
        if not rows:
            return False
        QApplication.clipboard().setText(self.model().copy_text(rows, cols))
        self.message.emit("Copied %d x %d cells" % (len(rows), len(cols)))
        return True

    def cut_selection(self) -> bool:
        if not self.copy_selection():
            return False
        rows, cols = self._target()
        self.model().clear_cells(rows, cols)
        return True

    def paste_clipboard(self) -> bool:
        text = QApplication.clipboard().text()
        rows, cols = self._target()
        model = self.model()
        if not rows and (model.columnCount() or not model.sheet().columns):
            rows, cols = [0], [0]                   # an empty table: paste at its first cell
        if not text or not rows:
            return False
        row, col = rows[0], cols[0]
        grid = sheetedit.parse_clipboard(text)
        cells, added_rows, added_cols = model.paste_text(text, row, col, rows, cols)
        last = getattr(model, "last_paste", None)
        if last is not None and last.by_header:
            n_rows = max(0, len(grid) - 1)
            self.message.emit("Pasted %d row%s by column name (%d column%s matched, %d added)"
                              % (n_rows, "" if n_rows == 1 else "s", last.matched, "" if last.matched == 1 else "s", last.added))
            return True
        if len(grid) == 1 and len(grid[0]) == 1 and len(rows) * len(cols) > 1:
            self.message.emit("Filled %d cells" % cells)
            return True
        self.select_block(row, col, len(grid), max(len(line) for line in grid))
        extra = []
        if added_rows:
            extra.append("%d rows added" % added_rows)
        if added_cols:
            extra.append("%d columns added" % added_cols)
        self.message.emit("Pasted %d cells%s" % (cells, (" (%s)" % ", ".join(extra)) if extra else ""))
        return True

    def clear_selection(self) -> int:
        rows, cols = self._target()
        return self.model().clear_cells(rows, cols) if rows else 0

    def fill_down(self) -> int:
        rows, cols = self._target()
        return self.model().fill_down(rows, cols) if rows else 0

    def fill_right(self) -> int:
        rows, cols = self._target()
        return self.model().fill_right(rows, cols) if rows else 0

    def fill_series(self) -> int:
        rows, cols = self._target()
        return self.model().fill_series(rows, cols) if rows else 0

    def apply_value(self, value: str) -> int:
        """Put *value* into every selected cell."""
        rows, cols = self._target()
        return self.model().set_value(rows, cols, value) if rows else 0

    def keyPressEvent(self, event: Any) -> None:  # noqa: N802
        mods = event.modifiers()
        ctrl = bool(mods & Qt.KeyboardModifier.ControlModifier)
        shift = bool(mods & Qt.KeyboardModifier.ShiftModifier)
        key = event.key()
        K = Qt.Key
        if ctrl and key == K.Key_C:
            self.copy_selection()
        elif ctrl and key == K.Key_X:
            self.cut_selection()
        elif ctrl and key == K.Key_V:
            self.paste_clipboard()
        elif ctrl and key == K.Key_Z and not shift:
            self.model().undo()
        elif ctrl and (key == K.Key_Y or (key == K.Key_Z and shift)):
            self.model().redo()
        elif ctrl and key == K.Key_D and shift:
            self.fill_series()
        elif ctrl and key == K.Key_D:
            self.fill_down()
        elif ctrl and key == K.Key_R:
            self.fill_right()
        elif ctrl and key == K.Key_F:
            self.find_requested.emit()
        elif key in (K.Key_Delete, K.Key_Backspace) and not ctrl:
            self.clear_selection()
        else:
            super().keyPressEvent(event)
            return
        event.accept()

    def contextMenuEvent(self, event: Any) -> None:  # noqa: N802
        if self.context_builder is None:
            super().contextMenuEvent(event)
            return
        idx = self.indexAt(event.pos())
        if idx.isValid() and idx not in self.selectionModel().selectedIndexes():
            self.setCurrentIndex(idx)
        menu = QMenu(self)
        self.context_builder(menu)
        menu.exec_(event.globalPos())


def make_table_view(model: SheetModel, parent: Optional[QWidget] = None) -> QTableView:
    view = SheetView(parent)
    view.setModel(model)
    view.setItemDelegate(SheetDelegate(view))
    view.setSelectionBehavior(QTableView.SelectionBehavior.SelectItems)
    view.setSelectionMode(QTableView.SelectionMode.ExtendedSelection)
    view.setAlternatingRowColors(True)
    view.setWordWrap(False)
    view.setTextElideMode(Qt.TextElideMode.ElideMiddle)
    style_table(view, min_section=60, help_header=True)
    view.horizontalHeader().setStretchLastSection(False)
    view.horizontalHeader().setDefaultSectionSize(150)
    view.setAccessibleName("Batch sheet table")
    from ..style import auto_fit_columns
    auto_fit_columns(view)
    return view
