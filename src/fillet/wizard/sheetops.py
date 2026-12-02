"""Batch-sheet operations for the launch wizard (no Qt): everything the Samples page does to a sheet.

A sheet is the :class:`fillet.wizard.emit.Sheet` the emitter and validator already use: the column names exactly as
written, the rows as lists of text, an ``edited`` flag and the source path. Nothing here renames a column, drops an
unknown column or rewrites a value that the user did not change, so a sheet that is read and written back is the same
sheet (see ``export_sheet``). The original file is never overwritten.

Row numbers: the validator reports a row as an index into the *loaded* libraries (blank rows, ``include = FALSE`` rows
and rows without a library id are dropped by ``load_batch_metadata``). :func:`loaded_row_map` turns that index back into
a row of the sheet.
"""
from __future__ import annotations

import csv
import functools
import os
import re
from dataclasses import dataclass
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from .emit import Sheet, SheetError, read_sheet, sheet_to_tsv

# ------------------------------------------------------------------------------------------ columns

# Spellings that mean a template column (the loader reads them the same way). Keys are normalised names.
ALIASES: Dict[str, str] = {"age_years_bp": "age_BP", "site_country": "country"}

BOOL_COLUMNS = frozenset(("include", "is_control", "skip_adapter_trim", "skip_merge", "skip_dedup", "skip_build_db"))
PATH_COLUMNS = frozenset(("r1_path", "r2_path", "bam_path", "maf_path", "taxid_file"))
NUMBER_COLUMNS = frozenset(("age_BP", "age_uncertainty", "latitude", "longitude", "eco_radius_km"))

UDG_CHOICES = ("none", "full", "partial", "unknown")
SEQUENCING_TYPES = ("PE", "SE")
LIBRARY_TYPES = ("shotgun", "enriched", "amplicon")
SAMPLE_AGE_TYPES = ("ancient", "modern")
ECO_PRECISIONS = ("precise", "site", "local", "region")
SAMPLE_TYPES = ("sample", "bone", "coprolite", "dental_calculus", "peat", "permafrost", "sediment",
                "extraction_blank", "field_blank", "library_blank", "positive_ctrl")

COLUMN_SETS = ("Essential", "Ecology", "Controls", "All")
#: kept in step with ``columninfo.ESSENTIAL_COLUMNS`` (a test checks it). ``material_type`` was dropped from it: no
#: analysis reads it, it only groups samples in the community panel.
_ESSENTIAL = ("include", "library_id", "sample_id", "platform", "sequencing_type", "r1_path", "r2_path", "bam_path",
              "udg_treatment", "sample_type", "is_control", "control_type")
_ECOLOGY = ("library_id", "age_BP", "age_uncertainty", "latitude", "longitude", "country", "region", "site_name",
            "context", "eco_precision", "eco_radius_km", "eco_taxa")
_CONTROLS = ("library_id", "is_control", "control_type", "sample_type", "batch_id", "merged_sample", "group", "notes")
_SETS = {"Essential": _ESSENTIAL, "Ecology": _ECOLOGY, "Controls": _CONTROLS}
# Columns a brand-new sheet starts with (mandatory first, then the ones nearly every run needs).
NEW_SHEET_COLUMNS = ("library_id", "sample_id", "platform", "sequencing_type", "r1_path", "r2_path", "udg_treatment",
                     "sample_type", "is_control", "control_type")


def norm_col(name: str) -> str:
    """The loader's column normalisation (strip, lower case, spaces and hyphens to underscores)."""
    return str(name).strip().lower().replace(" ", "_").replace("-", "_")


def _template_headers() -> List[str]:
    from fillet import batchmeta
    return list(batchmeta._TEMPLATE_HEADERS)


def template_headers() -> List[str]:
    return _template_headers()


@functools.lru_cache(maxsize=4096)
def canonical(name: str) -> str:
    """Template column that *name* stands for ('' for an unknown column): ``age_years_bp`` is ``age_BP``."""
    key = norm_col(name)
    for header in _template_headers():
        if norm_col(header) == key:
            return header
    return ALIASES.get(key, "")


def column_choices(canon: str) -> Tuple[str, ...]:
    """Allowed values of a choice column (empty tuple for a free-text column)."""
    from fillet import batchmeta
    table = {
        "platform": tuple(batchmeta.PLATFORMS),
        "udg_treatment": UDG_CHOICES,
        "control_type": tuple(batchmeta.CONTROL_TYPES),
        "sample_type": SAMPLE_TYPES,
        "sequencing_type": SEQUENCING_TYPES,
        "library_type": LIBRARY_TYPES,
        "sample_age_type": SAMPLE_AGE_TYPES,
        "material_type": tuple(batchmeta.MATERIAL_CATEGORY),
        "eco_precision": ECO_PRECISIONS,
    }
    return table.get(canon, ())


def column_kind(name: str) -> str:
    """How a column is edited: ``bool``, ``choice``, ``path`` or ``text``."""
    canon = canonical(name)
    if canon in BOOL_COLUMNS:
        return "bool"
    if canon in PATH_COLUMNS:
        return "path"
    if column_choices(canon):
        return "choice"
    return "text"


def visible_columns(sheet: Sheet, column_set: str) -> List[int]:
    """Indices of the columns shown for *column_set* (sheet order; ``All`` shows everything, unknown columns included)."""
    if column_set not in _SETS:
        return list(range(len(sheet.columns)))
    wanted = {norm_col(c) for c in _SETS[column_set]} | {norm_col(a) for a, b in ALIASES.items() if b in _SETS[column_set]}
    shown = [i for i, c in enumerate(sheet.columns) if norm_col(c) in wanted]
    # The library id is always the first column of a focused view.
    lib = [i for i, c in enumerate(sheet.columns) if norm_col(c) == "library_id"]
    return lib + [i for i in shown if i not in lib]


def missing_template_columns(sheet: Sheet) -> List[str]:
    have = {canonical(c) for c in sheet.columns}
    return [h for h in _template_headers() if h not in have]


# ------------------------------------------------------------------------------------- reading rows

def _bool_text(value: str) -> bool:
    from fillet import batchmeta
    return bool(batchmeta._normalise_bool(value))


def column_index(sheet: Sheet, name: str) -> Optional[int]:
    """Index of the column that the loader would read as *name* (the last one when it is repeated), else None."""
    wanted = {norm_col(name)}
    canon = canonical(name)
    if canon:
        wanted |= {norm_col(canon)} | {a for a, b in ALIASES.items() if b == canon}
    found = None
    for i, c in enumerate(sheet.columns):
        if norm_col(c) in wanted:
            found = i
    return found


def cell(sheet: Sheet, row: int, name: str) -> str:
    idx = column_index(sheet, name)
    if idx is None:
        return ""
    values = sheet.rows[row]
    return values[idx].strip() if idx < len(values) else ""


def loaded_row_map(sheet: Sheet) -> List[int]:
    """Sheet rows that ``load_batch_metadata`` turns into libraries, in order (validator row n is ``map[n]``)."""
    out: List[int] = []
    inc = column_index(sheet, "include")
    lib = column_index(sheet, "library_id")
    for r, values in enumerate(sheet.rows):
        if not any(str(v).strip() for v in values):
            continue
        if inc is not None:
            text = values[inc].strip() if inc < len(values) else ""
            if not _bool_text(text or "TRUE"):
                continue
        if lib is None or lib >= len(values) or not values[lib].strip():
            continue
        out.append(r)
    return out


def sheet_row_for_validator_row(sheet: Sheet, row: int) -> Optional[int]:
    rows = loaded_row_map(sheet)
    return rows[row] if 0 <= row < len(rows) else None


def summarise(sheet: Sheet) -> str:
    """One line for the status strip: libraries, controls, platforms and merged groups."""
    rows = loaded_row_map(sheet)
    controls = sum(1 for r in rows if _bool_text(cell(sheet, r, "is_control") or "FALSE"))
    platforms = sorted({cell(sheet, r, "platform") for r in rows if cell(sheet, r, "platform")})
    groups = {cell(sheet, r, "merged_sample") or cell(sheet, r, "library_id") for r in rows}
    n_lib = len(rows)
    text = "%d %s, %d control%s, %s" % (
        n_lib, "library" if n_lib == 1 else "libraries", controls, "" if controls == 1 else "s",
        ("platform %s" % ", ".join(platforms)) if platforms else "no platform set")
    if len(groups) < n_lib:                       # only when several libraries are merged into one sample
        text += ", %d merged group%s" % (len(groups), "" if len(groups) == 1 else "s")
    return text


# ------------------------------------------------------------------------------------ edit helpers

def new_sheet(columns: Sequence[str] = NEW_SHEET_COLUMNS) -> Sheet:
    return Sheet(columns=list(columns), rows=[], edited=True, source=None)


def ensure_column(sheet: Sheet, name: str) -> int:
    """Index of the column for *name*, appending an empty column (and marking the sheet edited) when absent."""
    idx = column_index(sheet, name)
    if idx is not None:
        return idx
    sheet.columns.append(name)
    width = len(sheet.columns)
    for row in sheet.rows:
        row.extend([""] * (width - len(row)))
    sheet.edited = True
    return width - 1


def blank_row(sheet: Sheet) -> List[str]:
    return [""] * len(sheet.columns)


def remove_rows(sheet: Sheet, rows: Iterable[int]) -> int:
    drop = sorted({r for r in rows if 0 <= r < len(sheet.rows)}, reverse=True)
    for r in drop:
        del sheet.rows[r]
    if drop:
        sheet.edited = True
    return len(drop)


def fill_column(sheet: Sheet, col: int, value: str, rows: Optional[Iterable[int]] = None) -> int:
    """Put *value* into column *col* of *rows* (all rows by default). Returns the number of cells changed."""
    targets = range(len(sheet.rows)) if rows is None else sorted({r for r in rows if 0 <= r < len(sheet.rows)})
    changed = 0
    for r in targets:
        values = sheet.rows[r]
        if len(values) <= col:
            values.extend([""] * (col + 1 - len(values)))
        if values[col] != value:
            values[col] = value
            changed += 1
    if changed:
        sheet.edited = True
    return changed


def set_cell(sheet: Sheet, row: int, col: int, value: str) -> bool:
    values = sheet.rows[row]
    if len(values) <= col:
        values.extend([""] * (col + 1 - len(values)))
    if values[col] == value:
        return False
    values[col] = value
    sheet.edited = True
    return True


def append_sheet(sheet: Sheet, other: Sheet) -> int:
    """Append the rows of *other*, matching columns by normalised name; columns only *other* has are added at the end."""
    mapping: List[int] = []
    for name in other.columns:
        idx = column_index(sheet, name)
        if idx is None:
            sheet.columns.append(name)
            width = len(sheet.columns)
            for row in sheet.rows:
                row.extend([""] * (width - len(row)))
            idx = width - 1
        mapping.append(idx)
    width = len(sheet.columns)
    added = 0
    for values in other.rows:
        row = [""] * width
        for src, dst in enumerate(mapping):
            if src < len(values):
                row[dst] = values[src]
        sheet.rows.append(row)
        added += 1
    if added or other.columns:
        sheet.edited = True
    return added


# ------------------------------------------------------------------------------------ FASTQ pairing

_FASTQ_EXT = r"(?:\.fastq|\.fq)(?:\.gz)?"
# <prefix><separator>[R]<1|2><optional _001><extension>
_PAIR = re.compile(r"^(?P<pre>.+?)(?P<sep>[._-])(?P<r>R?)(?P<n>[12])(?P<mid>(?:[._-]\d{3})?)(?P<ext>" + _FASTQ_EXT + r")$",
                   re.IGNORECASE)
_ILLUMINA_TAIL = re.compile(r"_S\d+(?:_L\d{3})?$")
_SUFFIXES = (".fastq.gz", ".fastq", ".fq.gz", ".fq", ".fasta.gz", ".fasta", ".fa.gz", ".fa", ".fna.gz", ".fna", ".bam", ".gz")


def infer_library_id(path: str) -> str:
    """A library id for a read file: the file name without its extension (and without a trailing R1/R2 token)."""
    name = os.path.basename(path)
    hit = _PAIR.match(name)
    if hit:
        return _ILLUMINA_TAIL.sub("", hit.group("pre")) or hit.group("pre")
    for suffix in _SUFFIXES:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return os.path.splitext(name)[0]


@dataclass
class FastqPair:
    library_id: str
    r1: str
    r2: Optional[str] = None


def pair_fastqs(paths: Sequence[str]) -> List[FastqPair]:
    """Group read files into R1/R2 pairs by their names (``_R1``/``_R2``, ``_1``/``_2``, ``.R1.``/``.R2.``, ``-R1``/``-R2``).

    A file without a mate becomes a single-end entry. Order follows the first appearance of each library.
    """
    groups: Dict[Tuple[str, str, str, str, str], Dict[str, str]] = {}
    order: List[Tuple[Any, ...]] = []
    singles: Dict[Tuple[Any, ...], str] = {}
    for path in paths:
        name = os.path.basename(path)
        hit = _PAIR.match(name)
        if hit:
            key = (os.path.dirname(path), hit.group("pre"), hit.group("sep"), hit.group("r").upper(),
                   hit.group("mid") + hit.group("ext").lower())
            if key not in groups:
                groups[key] = {}
                order.append(key)
            groups[key].setdefault(hit.group("n"), path)
        else:
            key = ("single", path)
            singles[key] = path
            order.append(key)
    out: List[FastqPair] = []
    used: Dict[str, int] = {}

    def unique(base: str) -> str:
        count = used.get(base, 0) + 1
        used[base] = count
        return base if count == 1 else "%s_%d" % (base, count)

    for key in order:
        if key in singles:
            out.append(FastqPair(unique(infer_library_id(singles[key])), singles[key], None))
            continue
        pair = groups[key]
        r1, r2 = pair.get("1"), pair.get("2")
        first = r1 or r2 or ""
        lib = unique(infer_library_id(first))
        if r1 and r2:
            out.append(FastqPair(lib, r1, r2))
        elif r1:
            out.append(FastqPair(lib, r1, None))
        else:                                   # only the R2 file was given: keep it as the read file, not a silent R1
            out.append(FastqPair(lib, r2 or "", None))
    return out


def add_fastq_rows(sheet: Sheet, pairs: Sequence[FastqPair]) -> List[int]:
    """Append one row per pair (library id made unique within the sheet). Returns the new row numbers."""
    lib_col = ensure_column(sheet, "library_id")
    r1_col = ensure_column(sheet, "r1_path")
    r2_col = ensure_column(sheet, "r2_path")
    seq_col = column_index(sheet, "sequencing_type")
    existing = {row[lib_col].strip() for row in sheet.rows if lib_col < len(row)}
    added: List[int] = []
    for pair in pairs:
        lib = pair.library_id or "library"
        base, n = lib, 1
        while lib in existing:
            n += 1
            lib = "%s_%d" % (base, n)
        existing.add(lib)
        row = blank_row(sheet)
        row[lib_col], row[r1_col] = lib, pair.r1
        if pair.r2:
            row[r2_col] = pair.r2
        if seq_col is not None:
            row[seq_col] = "PE" if pair.r2 else "SE"
        sheet.rows.append(row)
        added.append(len(sheet.rows) - 1)
    if added:
        sheet.edited = True
    return added


# --------------------------------------------------------------------------------- template, import

def new_from_template(path: str) -> Sheet:
    """Write the batch template to *path* (TSV unless the path ends in .xlsx and openpyxl exists) and return it as
    an editable sheet. The template's description row is dropped; the example row is kept so the columns make sense."""
    from fillet import batchmeta
    use_excel = path.lower().endswith((".xlsx", ".xls"))
    if use_excel:
        try:
            import openpyxl  # noqa: F401
        except ImportError:
            raise SheetError("writing an Excel template needs the optional openpyxl package; choose a .tsv file name") from None
    batchmeta.write_metadata_template(path, use_excel=use_excel)
    sheet = read_sheet(path)
    descriptions = set(batchmeta._TEMPLATE_DESCRIPTIONS.values())
    lib = column_index(sheet, "library_id")
    sheet.rows = [r for r in sheet.rows if not (lib is not None and lib < len(r) and r[lib] in descriptions)]
    sheet.edited = True
    return sheet


def import_sheet(path: str) -> Sheet:
    """Read a TSV, CSV or XLSX file as a sheet (a copy: the file is never changed)."""
    return read_sheet(path)


# ----------------------------------------------------------------------------------------- export

def _write_xlsx(sheet: Sheet, path: str) -> None:
    import openpyxl
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter
    from fillet import batchmeta

    fills = {
        "mandatory": (PatternFill("solid", fgColor="1F3864"), Font(bold=True, color="FFFFFF", size=10)),
        "recommended": (PatternFill("solid", fgColor="1F6B6B"), Font(bold=True, color="FFFFFF", size=10)),
        "optional": (PatternFill("solid", fgColor="D9D9D9"), Font(bold=True, color="000000", size=10)),
    }
    thin = Side(style="thin", color="AAAAAA")
    border = Border(left=thin, right=thin, top=thin, bottom=thin)
    book = openpyxl.Workbook()
    ws = book.active
    ws.title = "Samples"
    ws.append(list(sheet.columns))
    width = len(sheet.columns)
    for c, name in enumerate(sheet.columns, start=1):
        canon = canonical(name)
        tier = ("mandatory" if canon in batchmeta._TEMPLATE_MANDATORY else
                "recommended" if canon in batchmeta._TEMPLATE_RECOMMENDED else "optional")
        fill, font = fills[tier]
        cell_ = ws.cell(row=1, column=c)
        cell_.fill, cell_.font, cell_.border = fill, font, border
        cell_.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        ws.column_dimensions[get_column_letter(c)].width = max(12, min(40, len(str(name)) + 4))
    for values in sheet.rows:
        ws.append([str(v) for v in list(values)[:width]] + [""] * (width - len(values)))
    ws.freeze_panes = "A2"
    book.save(path)


def export_sheet(sheet: Sheet, path: str, *, protect: Sequence[str] = ()) -> str:
    """Write *sheet* to *path* (``.xlsx`` with the template's header colours, ``.csv`` comma separated, else TSV).

    Refuses to overwrite the sheet's own source file or any path in *protect*: the user's original is never touched.
    Cell values are written as text exactly as held, so a TSV written here reads back to the same columns and rows.
    """
    target = os.path.abspath(os.path.expanduser(path))
    guarded = {os.path.abspath(p) for p in protect if p}
    if sheet.source:
        guarded.add(os.path.abspath(sheet.source))
    if target in guarded:
        raise SheetError("%s is the original sheet; choose another file name (the original is never overwritten)" % target)
    lower = target.lower()
    if lower.endswith((".xlsx", ".xlsm")):
        try:
            _write_xlsx(sheet, target)
        except ImportError:
            raise SheetError("writing an Excel file needs the optional openpyxl package; use a .tsv file name") from None
    elif lower.endswith(".csv"):
        with open(target, "w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, lineterminator="\n")
            writer.writerow(sheet.columns)
            for values in sheet.rows:
                writer.writerow(list(values) + [""] * (len(sheet.columns) - len(values)))
    else:
        with open(target, "w", encoding="utf-8", newline="") as fh:
            fh.write(sheet_to_tsv(sheet))
    return target


def sheets_equal(a: Sheet, b: Sheet) -> bool:
    """Same columns and the same cell text (short rows count as padded with empty cells)."""
    if list(a.columns) != list(b.columns) or len(a.rows) != len(b.rows):
        return False
    width = len(a.columns)
    pad = lambda row: list(row) + [""] * (width - len(row))
    return all(pad(x) == pad(y) for x, y in zip(a.rows, b.rows))
