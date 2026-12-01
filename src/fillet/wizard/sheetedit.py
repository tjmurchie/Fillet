"""Spreadsheet-style editing of a batch sheet (no Qt): clipboard blocks, fill, insert/delete, sort, find/replace, undo.

Everything works on the :class:`fillet.wizard.emit.Sheet` the emitter and validator share and on plain row and column
*indices* of that sheet, so the Qt table only has to translate a selection into indices. Functions that change the sheet
return how many cells (or rows, columns) changed and set ``sheet.edited``; a call that changes nothing leaves the sheet
untouched. :class:`UndoStack` keeps whole-sheet snapshots, which covers every kind of edit with one mechanism.

Also here: column-aware cell checks (:func:`cell_problems`), the site table for the map (:func:`site_points`), in-memory
templates (:func:`template_sheet`) and :func:`save_sheet`, which writes the metadata file a profile points to.
"""
from __future__ import annotations

import csv
import io
import os
import re
from dataclasses import dataclass
from typing import Callable, Dict, Iterable, List, NamedTuple, Optional, Sequence, Tuple

from . import sheetops
from .emit import Sheet, SheetError

# ------------------------------------------------------------------------------------------ undo / redo

Snapshot = Tuple[List[str], List[List[str]], bool]


def snapshot(sheet: Sheet) -> Snapshot:
    return list(sheet.columns), [list(r) for r in sheet.rows], bool(sheet.edited)


def restore(sheet: Sheet, snap: Snapshot) -> None:
    """Put a snapshot back into *sheet* in place (other holders of the same object see the change)."""
    sheet.columns[:] = list(snap[0])
    sheet.rows[:] = [list(r) for r in snap[1]]
    sheet.edited = snap[2]


class UndoStack:
    """Snapshot undo/redo. Call :meth:`push` *before* changing the sheet; :meth:`discard_last` when nothing changed."""

    def __init__(self, limit: int = 100) -> None:
        self.limit = max(1, int(limit))
        self._undo: List[Snapshot] = []
        self._redo: List[Snapshot] = []

    def clear(self) -> None:
        self._undo.clear()
        self._redo.clear()

    def push(self, sheet: Sheet) -> None:
        self._undo.append(snapshot(sheet))
        if len(self._undo) > self.limit:
            del self._undo[0]
        self._redo.clear()

    def discard_last(self) -> None:
        if self._undo:
            self._undo.pop()

    def can_undo(self) -> bool:
        return bool(self._undo)

    def can_redo(self) -> bool:
        return bool(self._redo)

    def undo(self, sheet: Sheet) -> bool:
        if not self._undo:
            return False
        self._redo.append(snapshot(sheet))
        restore(sheet, self._undo.pop())
        return True

    def redo(self, sheet: Sheet) -> bool:
        if not self._redo:
            return False
        self._undo.append(snapshot(sheet))
        restore(sheet, self._redo.pop())
        return True


# ----------------------------------------------------------------------------------------------- clipboard

def format_clipboard(grid: Sequence[Sequence[str]]) -> str:
    """Rows of text as tab-separated text (cells with tabs, quotes or line breaks are quoted, as Excel does)."""
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    for row in grid:
        writer.writerow(list(row))
    return buf.getvalue()


def parse_clipboard(text: str) -> List[List[str]]:
    """Tab-separated clipboard text as rows of cells (one trailing line break is ignored; quoted cells are unquoted)."""
    if not text:
        return []
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    if text.endswith("\n"):
        text = text[:-1]
    if text == "":
        return [[""]]
    return [list(row) for row in csv.reader(io.StringIO(text), delimiter="\t")]


def copy_block(sheet: Sheet, rows: Sequence[int], cols: Sequence[int]) -> List[List[str]]:
    """The cells at (*rows* x *cols*) as a grid of text."""
    out: List[List[str]] = []
    for r in rows:
        values = sheet.rows[r]
        out.append([values[c] if c < len(values) else "" for c in cols])
    return out


@dataclass
class PasteResult:
    cells: int = 0
    rows_added: int = 0
    columns_added: int = 0
    matched: int = 0            # header paste: header columns that matched a sheet column
    added: int = 0              # header paste: header columns that became new sheet columns
    by_header: bool = False


def _unique_column_name(sheet: Sheet, base: str = "column") -> str:
    taken = {sheetops.norm_col(c) for c in sheet.columns}
    n = len(sheet.columns) + 1
    while sheetops.norm_col("%s_%d" % (base, n)) in taken:
        n += 1
    return "%s_%d" % (base, n)


def _pad_all(sheet: Sheet) -> None:
    width = len(sheet.columns)
    for row in sheet.rows:
        if len(row) < width:
            row.extend([""] * (width - len(row)))


def paste_block(sheet: Sheet, grid: Sequence[Sequence[str]], row: int, cols: Sequence[int]) -> PasteResult:
    """Write *grid* with its top-left cell at sheet row *row* and column ``cols[0]``.

    ``cols`` lists the target sheet column of each pasted grid column in order (the visible columns from the cursor on).
    Pasting past the last row appends rows; pasting more columns than ``cols`` holds appends new columns named
    ``column_N``. Returns what was added; ``sheet.edited`` is set when anything changed.
    """
    result = PasteResult()
    if not grid or not cols:
        return result
    width = max((len(r) for r in grid), default=0)
    # A trailing all-empty clipboard column (Excel often copies one) never adds a new sheet column.
    while width > len(cols) and all(len(line) < width or not line[width - 1] for line in grid):
        width -= 1
    targets = list(cols[:width])
    while len(targets) < width:
        sheet.columns.append(_unique_column_name(sheet))
        targets.append(len(sheet.columns) - 1)
        result.columns_added += 1
    if result.columns_added:
        _pad_all(sheet)
    for i, line in enumerate(grid):
        r = row + i
        while r >= len(sheet.rows):
            sheet.rows.append(sheetops.blank_row(sheet))
            result.rows_added += 1
        for j, value in enumerate(line[:width]):
            if sheetops.set_cell(sheet, r, targets[j], value):
                result.cells += 1
    if result.cells or result.rows_added or result.columns_added:
        sheet.edited = True
    return result


def detect_header(grid: Sequence[Sequence[str]], columns: Sequence[str] = ()) -> bool:
    """True when the first clipboard row looks like column names (Excel copy with its header row): at least half of its
    non-empty cells name a Fillet column (or alias) or a column already in the sheet, compared case-insensitively."""
    if len(grid) < 1 or not grid[0]:
        return False
    names = [str(c).strip() for c in grid[0] if str(c).strip()]
    if not names:
        return False
    have = {sheetops.norm_col(c) for c in columns}
    hits = sum(1 for n in names if sheetops.canonical(n) or sheetops.norm_col(n) in have)
    return hits * 2 >= len(names) and hits >= 1


def paste_by_header(sheet: Sheet, grid: Sequence[Sequence[str]], row: int) -> PasteResult:
    """Paste *grid* whose first row holds column names: each column goes into the sheet column of the same name (Fillet
    aliases such as ``age_years_bp`` count), unknown names become new columns, and the header row itself is not pasted.
    Data rows start at *row* (at 0 when the sheet holds only blank rows). ``result.matched`` and ``result.added`` count
    the header columns that were found and created."""
    result = PasteResult(by_header=True)
    if len(grid) < 1:
        return result
    header = [str(c).strip() for c in grid[0]]
    body = [list(line) for line in grid[1:]]
    targets: List[int] = []
    for name in header:
        if not name:
            targets.append(-1)
            continue
        idx = sheetops.column_index(sheet, name)
        if idx is None:
            sheet.columns.append(name)
            _pad_all(sheet)
            idx = len(sheet.columns) - 1
            result.columns_added += 1
            result.added += 1
        else:
            result.matched += 1
        targets.append(idx)
    if all(not any(str(v).strip() for v in r) for r in sheet.rows):
        row = 0
    for i, line in enumerate(body):
        r = row + i
        while r >= len(sheet.rows):
            sheet.rows.append(sheetops.blank_row(sheet))
            result.rows_added += 1
        for j, value in enumerate(line[:len(targets)]):
            if targets[j] >= 0 and sheetops.set_cell(sheet, r, targets[j], value):
                result.cells += 1
    if result.cells or result.rows_added or result.columns_added:
        sheet.edited = True
    return result


def clear_cells(sheet: Sheet, rows: Iterable[int], cols: Iterable[int]) -> int:
    changed = 0
    cols = list(cols)
    for r in sorted({r for r in rows if 0 <= r < len(sheet.rows)}):
        for c in cols:
            if c < len(sheet.columns) and sheetops.set_cell(sheet, r, c, ""):
                changed += 1
    return changed


def set_cells(sheet: Sheet, rows: Iterable[int], cols: Iterable[int], value: str) -> int:
    """The same text into every cell of (*rows* x *cols*)."""
    changed = 0
    cols = list(cols)
    for r in sorted({r for r in rows if 0 <= r < len(sheet.rows)}):
        for c in cols:
            if c < len(sheet.columns) and sheetops.set_cell(sheet, r, c, value):
                changed += 1
    return changed


# ------------------------------------------------------------------------------------------------- filling

def fill_down(sheet: Sheet, rows: Sequence[int], cols: Sequence[int]) -> int:
    """Copy the top selected row into the rows below it; for a one-row selection copy the row above into it."""
    rows = sorted({r for r in rows if 0 <= r < len(sheet.rows)})
    if not rows:
        return 0
    if len(rows) == 1:
        if rows[0] == 0:
            return 0
        source, targets = rows[0] - 1, rows
    else:
        source, targets = rows[0], rows[1:]
    changed = 0
    for c in cols:
        values = sheet.rows[source]
        text = values[c] if c < len(values) else ""
        for r in targets:
            if sheetops.set_cell(sheet, r, c, text):
                changed += 1
    return changed


def fill_right(sheet: Sheet, rows: Sequence[int], cols: Sequence[int], left_col: Optional[int] = None) -> int:
    """Copy the left selected column into the columns to its right; for a one-column selection copy *left_col* into it."""
    cols = sorted({c for c in cols if 0 <= c < len(sheet.columns)})
    if not cols:
        return 0
    if len(cols) == 1:
        if left_col is None:
            return 0
        source, targets = left_col, cols
    else:
        source, targets = cols[0], cols[1:]
    changed = 0
    for r in sorted({r for r in rows if 0 <= r < len(sheet.rows)}):
        values = sheet.rows[r]
        text = values[source] if source < len(values) else ""
        for c in targets:
            if sheetops.set_cell(sheet, r, c, text):
                changed += 1
    return changed


_TRAILING_NUMBER = re.compile(r"^(?P<pre>.*?)(?P<num>\d+)$")


def _as_number(text: str) -> Optional[float]:
    try:
        value = float(str(text).strip())
    except (TypeError, ValueError):
        return None
    return value if value == value and abs(value) != float("inf") else None


def _number_text(value: float) -> str:
    if abs(value - round(value)) < 1e-9:
        return str(int(round(value)))
    return ("%.10g" % value)


def series_values(seed: Sequence[str], count: int) -> Optional[List[str]]:
    """Continue a series from its first two values: numbers (15000, 14000 ...) or text ending in a number (lib01, lib02 ...).

    Returns *count* values that follow the two seed values, or None when the seed is not a series.
    """
    if len(seed) < 2:
        return None
    a, b = _as_number(seed[0]), _as_number(seed[1])
    if a is not None and b is not None:
        step = b - a
        return [_number_text(b + step * (i + 1)) for i in range(count)]
    ma, mb = _TRAILING_NUMBER.match(str(seed[0]).strip()), _TRAILING_NUMBER.match(str(seed[1]).strip())
    if ma and mb and ma.group("pre") == mb.group("pre"):
        na, nb = int(ma.group("num")), int(mb.group("num"))
        step = nb - na
        width = len(mb.group("num")) if len(mb.group("num")) == len(ma.group("num")) and mb.group("num").startswith("0") else 0
        out = []
        for i in range(count):
            n = nb + step * (i + 1)
            if n < 0:
                return None
            out.append("%s%s" % (mb.group("pre"), str(n).zfill(width) if width else str(n)))
        return out
    return None


def fill_series(sheet: Sheet, rows: Sequence[int], cols: Sequence[int]) -> int:
    """Per column: the first two selected cells set the pattern and the cells below them are filled to continue it.

    A column that is not a number or numbered-text series repeats its two first cells; those two are never changed.
    """
    rows = sorted({r for r in rows if 0 <= r < len(sheet.rows)})
    if len(rows) < 2:
        return 0
    changed = 0
    for c in cols:
        seed = [sheet.rows[r][c] if c < len(sheet.rows[r]) else "" for r in rows[:2]]
        rest = rows[2:]
        values = series_values(seed, len(rest)) if rest else None
        if values is None:                      # not a series: repeat the two seed cells; the seeds themselves stay as they are
            values = [seed[i % 2] for i in range(len(rest))]
        targets = rest
        for r, text in zip(targets, values):
            if sheetops.set_cell(sheet, r, c, text):
                changed += 1
    return changed


# ------------------------------------------------------------------------------- insert, delete, rename, sort

def insert_rows(sheet: Sheet, at: int, count: int = 1) -> List[int]:
    """Insert *count* blank rows so the first one is at row *at* (clamped to the table). Returns the new row numbers."""
    at = max(0, min(int(at), len(sheet.rows)))
    count = max(0, int(count))
    for i in range(count):
        sheet.rows.insert(at + i, sheetops.blank_row(sheet))
    if count:
        sheet.edited = True
    return list(range(at, at + count))


def insert_column(sheet: Sheet, at: int, name: Optional[str] = None) -> int:
    """Insert an empty column at index *at* (clamped). Returns its index. Raises ValueError for a repeated name."""
    at = max(0, min(int(at), len(sheet.columns)))
    name = (name or "").strip() or _unique_column_name(sheet)
    if any(sheetops.norm_col(c) == sheetops.norm_col(name) for c in sheet.columns):
        raise ValueError("the sheet already has a column named %s" % name)
    sheet.columns.insert(at, name)
    for row in sheet.rows:
        if len(row) < at:
            row.extend([""] * (at - len(row)))
        row.insert(at, "")
    _pad_all(sheet)
    sheet.edited = True
    return at


def delete_columns(sheet: Sheet, cols: Iterable[int]) -> int:
    drop = sorted({c for c in cols if 0 <= c < len(sheet.columns)}, reverse=True)
    for c in drop:
        del sheet.columns[c]
        for row in sheet.rows:
            if c < len(row):
                del row[c]
    if drop:
        sheet.edited = True
    return len(drop)


def rename_column(sheet: Sheet, col: int, new_name: str) -> bool:
    """Rename a column. Raises ValueError for a blank name or one another column already has; False when unchanged."""
    new_name = (new_name or "").strip()
    if not new_name:
        raise ValueError("a column needs a name")
    if not (0 <= col < len(sheet.columns)):
        return False
    if sheet.columns[col] == new_name:
        return False
    if any(i != col and sheetops.norm_col(c) == sheetops.norm_col(new_name) for i, c in enumerate(sheet.columns)):
        raise ValueError("the sheet already has a column named %s" % new_name)
    sheet.columns[col] = new_name
    sheet.edited = True
    return True


def _natural(text: str) -> Tuple[Tuple[int, int, str], ...]:
    return tuple((0, int(p), "") if p.isdigit() else (1, 0, p.lower()) for p in re.split(r"(\d+)", text) if p != "")


def sort_key(text: str) -> Tuple[int, Tuple]:
    """Numbers sort by value and before text; text sorts case-insensitively with embedded numbers in numeric order."""
    value = _as_number(text)
    if value is not None:
        return (0, (value,))
    return (1, _natural(str(text).strip()))


def sort_rows(sheet: Sheet, col: int, descending: bool = False) -> bool:
    """Stable, numeric-aware sort of the rows by column *col*; blank cells always go last. True when the order changed."""
    if not (0 <= col < len(sheet.columns)) or len(sheet.rows) < 2:
        return False
    def text(row: List[str]) -> str:
        return row[col].strip() if col < len(row) else ""
    filled = [r for r in sheet.rows if text(r)]
    blank = [r for r in sheet.rows if not text(r)]
    ordered = sorted(filled, key=lambda r: sort_key(text(r)), reverse=descending) + blank
    if all(a is b for a, b in zip(ordered, sheet.rows)):
        return False
    sheet.rows[:] = ordered
    sheet.edited = True
    return True


# ------------------------------------------------------------------------------------------ find, replace

def _matcher(query: str, case: bool, whole: bool, regex: bool) -> Callable[[str], Optional["re.Match[str]"]]:
    if not query:
        raise ValueError("nothing to find")
    pattern = query if regex else re.escape(query)
    if whole:
        pattern = "^(?:%s)$" % pattern
    try:
        rx = re.compile(pattern, 0 if case else re.IGNORECASE)
    except re.error as exc:
        raise ValueError("not a valid pattern: %s" % exc) from exc
    return rx.search


def find_cells(sheet: Sheet, query: str, *, case: bool = False, whole: bool = False, regex: bool = False,
               rows: Optional[Iterable[int]] = None, cols: Optional[Iterable[int]] = None) -> List[Tuple[int, int]]:
    """Cells (row, column) whose text matches *query*, in reading order. Raises ValueError for an empty or invalid query."""
    search = _matcher(query, case, whole, regex)
    row_list = range(len(sheet.rows)) if rows is None else sorted({r for r in rows if 0 <= r < len(sheet.rows)})
    col_list = list(range(len(sheet.columns))) if cols is None else sorted({c for c in cols if 0 <= c < len(sheet.columns)})
    out = []
    for r in row_list:
        values = sheet.rows[r]
        for c in col_list:
            if c < len(values) and search(values[c]):
                out.append((r, c))
    return out


def replace_cells(sheet: Sheet, query: str, replacement: str, *, case: bool = False, whole: bool = False,
                  regex: bool = False, cells: Optional[Iterable[Tuple[int, int]]] = None) -> int:
    """Replace the match in each cell (every cell that matches when *cells* is None). Returns the cells changed."""
    flags = 0 if case else re.IGNORECASE
    pattern = query if regex else re.escape(query)
    if whole:
        pattern = "^(?:%s)$" % pattern
    _matcher(query, case, whole, regex)                     # validates
    rx = re.compile(pattern, flags)
    repl = replacement if regex else replacement.replace("\\", "\\\\")
    targets = find_cells(sheet, query, case=case, whole=whole, regex=regex) if cells is None else list(cells)
    changed = 0
    for r, c in targets:
        if not (0 <= r < len(sheet.rows)) or c >= len(sheet.rows[r]):
            continue
        new = rx.sub(repl, sheet.rows[r][c])
        if sheetops.set_cell(sheet, r, c, new):
            changed += 1
    return changed


# ------------------------------------------------------------------------------------- cell checks

class CellProblem(NamedTuple):
    row: int
    col: int                # sheet column index
    severity: str           # "error" | "warning"
    text: str


_AGE_UNITS = (("kya", 1000.0), ("kyr", 1000.0), ("ka", 1000.0), ("mya", 1e6), ("ma", 1e6), ("cal bp", 1.0), ("calbp", 1.0),
              ("bp", 1.0), ("years", 1.0), ("year", 1.0), ("yrs", 1.0), ("yr", 1.0), ("y", 1.0))
_AGE_TEXT = re.compile(r"^\s*(?P<num>[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)\s*(?P<unit>[A-Za-z ]*)\s*$")


def parse_age(text: str) -> Tuple[Optional[float], str]:
    """Years before present from an age cell and a note: ``("15000", "")`` -> 15000; ``"15 ka"`` -> 15000 with a note.

    The note is empty for a plain number, a hint for text with a unit and an explanation when no age can be read.
    """
    raw = str(text).strip()
    if not raw:
        return None, ""
    plain = _as_number(raw)
    if plain is not None:
        return plain, ""
    hit = _AGE_TEXT.match(raw)
    if hit:
        unit = hit.group("unit").strip().lower()
        for name, factor in _AGE_UNITS:
            if unit == name:
                value = float(hit.group("num")) * factor
                return value, "write the age as plain years before present (%s) without the unit" % _number_text(value)
    return None, "the age is not a number (use years before present, e.g. 15000)"


_RANGES = {"latitude": (-90.0, 90.0), "longitude": (-180.0, 180.0)}


def _local_col(sheet: Sheet, name: str) -> Optional[int]:
    return sheetops.column_index(sheet, name)


def column_problems(sheet: Sheet) -> List[str]:
    """Problems with the header: Fillet columns the run needs that the sheet does not have."""
    out: List[str] = []
    if not sheet.columns:
        return out
    if _local_col(sheet, "library_id") is None:
        out.append("the sheet has no library_id column")
    if _local_col(sheet, "r1_path") is None and _local_col(sheet, "bam_path") is None:
        out.append("the sheet has no r1_path (or bam_path) column")
    if _local_col(sheet, "platform") is None:
        out.append("the sheet has no platform column")
    return out


def cell_problems(sheet: Sheet, path_status: Optional[Dict[str, str]] = None) -> List[CellProblem]:
    """Immediate, offline checks of the cell values by column type.

    * latitude within -90..90 and longitude within -180..180 (numbers);
    * age_BP, age_uncertainty and eco_radius_km are numbers (an age with a unit is flagged: write plain years);
    * rows that have content need a library id, a read file (r1_path or bam_path) and a platform;
    * a library id is used once (every repeat is an error);
    * a read-file cell whose path is known not to exist (*path_status* maps a path to ``missing``, ``ok``, ``wrong_type``).
    Rows with ``include`` = FALSE are not checked for missing values.
    """
    out: List[CellProblem] = []
    path_status = path_status or {}
    lib = _local_col(sheet, "library_id")
    r1 = _local_col(sheet, "r1_path")
    bam = _local_col(sheet, "bam_path")
    plat = _local_col(sheet, "platform")
    inc = _local_col(sheet, "include")
    typed: List[Tuple[int, str]] = []                       # (column, canonical) of every column of a checked type
    for c, name in enumerate(sheet.columns):
        canon = sheetops.canonical(name)
        if canon in sheetops.NUMBER_COLUMNS or canon in sheetops.PATH_COLUMNS:
            typed.append((c, canon))

    def text(row: List[str], c: Optional[int]) -> str:
        return row[c].strip() if c is not None and c < len(row) else ""

    seen: Dict[str, List[int]] = {}
    for r, row in enumerate(sheet.rows):
        if not any(str(v).strip() for v in row):
            continue
        skipped = inc is not None and not sheetops._bool_text(text(row, inc) or "TRUE")
        if lib is not None and text(row, lib):
            seen.setdefault(text(row, lib), []).append(r)
        if not skipped:
            if lib is not None and not text(row, lib):
                out.append(CellProblem(r, lib, "warning", "library_id is empty: this row is skipped by the run"))
            elif lib is None:
                pass
            if text(row, lib) or lib is None:
                if (r1 is not None or bam is not None) and not text(row, r1) and not text(row, bam):
                    c = r1 if r1 is not None else bam
                    out.append(CellProblem(r, c, "warning", "no read file: give r1_path (or bam_path)"))
                if plat is not None and not text(row, plat):
                    out.append(CellProblem(r, plat, "warning", "platform is empty (required)"))
        for c, canon in typed:
            value = text(row, c)
            if not value:
                continue
            if canon in ("latitude", "longitude"):
                number = _as_number(value)
                lo, hi = _RANGES[canon]
                if number is None:
                    out.append(CellProblem(r, c, "error", "%s must be a number in decimal degrees" % canon))
                elif not lo <= number <= hi:
                    out.append(CellProblem(r, c, "error", "%s must be between %g and %g" % (canon, lo, hi)))
            elif canon == "age_BP":
                age, note = parse_age(value)
                if age is None:
                    out.append(CellProblem(r, c, "error", note))
                elif note:                      # a unit: the run reads plain years only, so this must be fixed
                    out.append(CellProblem(r, c, "error", "enter plain years before present without a unit (%s); "
                                                          "the run cannot read an age with a unit" % _number_text(age)))
                elif age < 0:
                    out.append(CellProblem(r, c, "warning", "negative age: years before present are normally positive"))
            elif canon in ("age_uncertainty", "eco_radius_km"):
                number = _as_number(value)
                if number is None:
                    out.append(CellProblem(r, c, "error", "%s must be a number" % canon))
                elif number < 0:
                    out.append(CellProblem(r, c, "error", "%s cannot be negative" % canon))
            elif canon in ("r1_path", "r2_path", "bam_path") and path_status.get(value) == "missing":
                out.append(CellProblem(r, c, "error", "file not found: %s" % value))
    for name, hit_rows in seen.items():
        if len(hit_rows) > 1:
            for r in hit_rows:
                out.append(CellProblem(r, lib, "error", "library_id %s is used %d times; each library needs its own id" % (name, len(hit_rows))))
    return out


# ------------------------------------------------------------------------------------------ site points

class SitePoint(NamedTuple):
    sample: str                     # sample_id, else library_id
    lat: Optional[float]            # None when missing or invalid
    lon: Optional[float]
    age_years: Optional[float]      # years before present, None when missing or unreadable
    problems: Tuple[str, ...]       # plain-language problems with this row's location or age


def site_points(sheet: Sheet, *, include_without_coordinates: bool = False) -> List[SitePoint]:
    """One entry per library the run would load that has a latitude or longitude cell (all loaded libraries when asked).

    Meant for a map and an age window. Invalid or out-of-range coordinates come back as None with a problem text.
    """
    out: List[SitePoint] = []
    for r in sheetops.loaded_row_map(sheet):
        lat_text, lon_text = sheetops.cell(sheet, r, "latitude"), sheetops.cell(sheet, r, "longitude")
        age_text = sheetops.cell(sheet, r, "age_BP")
        if not (lat_text or lon_text) and not include_without_coordinates:
            continue
        problems: List[str] = []
        values: List[Optional[float]] = []
        for label, raw in (("latitude", lat_text), ("longitude", lon_text)):
            if not raw:
                values.append(None)
                problems.append("%s is empty" % label)
                continue
            number = _as_number(raw)
            lo, hi = _RANGES[label]
            if number is None:
                values.append(None)
                problems.append("%s is not a number" % label)
            elif not lo <= number <= hi:
                values.append(None)
                problems.append("%s %g is outside %g..%g" % (label, number, lo, hi))
            else:
                values.append(number)
        if not (lat_text or lon_text):
            problems = []
        age, note = parse_age(age_text)
        if note:
            problems.append(note)
        sample = sheetops.cell(sheet, r, "sample_id") or sheetops.cell(sheet, r, "library_id")
        out.append(SitePoint(sample, values[0], values[1], age, tuple(problems)))
    return out


# ---------------------------------------------------------------------------------------------- templates

TEMPLATE_KINDS = ("Essential", "Ecology", "Full")


def template_columns(kind: str = "Essential") -> List[str]:
    """The standard Fillet metadata columns: ``Essential`` (what nearly every run needs), ``Ecology`` (adds age, site,
    coordinates and plausibility settings) or ``Full`` (every column Fillet reads), in the order of the file template."""
    headers = sheetops.template_headers()
    if kind == "Full":
        return list(headers)
    essential = [c for c in sheetops.NEW_SHEET_COLUMNS]
    if kind == "Ecology":
        extra = ["include", "batch_id", "library_type", "sample_age_type", "material_type", "age_BP", "age_uncertainty",
                 "site_name", "context", "latitude", "longitude", "country", "region", "eco_precision", "eco_radius_km",
                 "eco_taxa"]
        wanted = set(essential) | set(extra)
        return [h for h in headers if h in wanted]
    return [h for h in headers if h in set(essential)]


def template_sheet(kind: str = "Essential") -> Sheet:
    """An empty, editable sheet with the standard columns (nothing is written to disk)."""
    return sheetops.new_sheet(template_columns(kind))


# ---------------------------------------------------------------------------------------------- saving

def save_sheet(sheet: Sheet, path: str) -> str:
    """Write *sheet* to *path* as the metadata file a run reads (TSV, CSV or XLSX by extension), replacing it when it exists.

    Written to a temporary file first and moved into place, so a failure cannot leave a half-written file. Raises
    :class:`SheetError` for an unwritable location. Returns the absolute path.
    """
    target = os.path.abspath(os.path.expanduser(path))
    folder = os.path.dirname(target)
    if not os.path.isdir(folder):
        raise SheetError("the folder %s does not exist" % folder)
    base, ext = os.path.splitext(os.path.basename(target))
    tmp = os.path.join(folder, ".%s.saving%s" % (base, ext))
    copy = Sheet(columns=list(sheet.columns), rows=[list(r) for r in sheet.rows], edited=False, source=None)
    try:
        sheetops.export_sheet(copy, tmp)
        os.replace(tmp, target)
    except OSError as exc:
        raise SheetError("cannot write %s: %s" % (target, exc)) from exc
    finally:
        if os.path.exists(tmp):
            try:
                os.unlink(tmp)
            except OSError:
                pass
    return target
