"""Large table support for the wizard's table viewer (no Qt).

The plausibility tables a run reads are plain delimited text files: the regional taxa table (``--regional-taxa``, one
row per taxon, a few hundred thousand rows in a big region), the per-sample tables written to the plausibility cache,
the fossil table, and the researcher lists (plausible taxa, never-implausible, captive-prone). This module reads such
a file without loading it into memory:

* :func:`stat_file` looks at the file (size, an estimate of the number of rows from a sample) and :func:`plan_load`
  classifies it as ``small``, ``large`` or ``very_large`` and estimates how long opening it takes, so a window can warn
  before it starts;
* :class:`BigTable` indexes the byte offset of every row once (a memory map for plain files, a list of lines for
  ``.gz``), parses a row only when it is shown, and keeps every edit in an overlay (a dict of changed cells, added rows,
  deleted rows). The original file is never changed by an edit: :meth:`BigTable.save` streams a new file, copying
  untouched rows byte for byte;
* :func:`compute_view` sorts and filters (substring, per-column, numeric comparison) with a cancel flag, so a window can
  run it on a worker thread;
* edits are validated against what the run needs from a column (:func:`validate_value`) and can be undone and redone.
"""
from __future__ import annotations

import csv
import gzip
import io
import math
import mmap
import os
import re
import threading
from array import array
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, Iterable, Iterator, List, Optional, Sequence, Tuple

# ----------------------------------------------------------------------------------------------- size classes

SMALL_MAX_BYTES = 5 * 1024 * 1024            # up to this size a table opens at once
LARGE_MAX_BYTES = 50 * 1024 * 1024           # above SMALL and up to this: large (a warning is shown)
VERY_LARGE_ROWS = 200_000                    # more rows than this makes a table very large whatever its size
PREVIEW_ROWS = 5000                          # rows of a preview
SAMPLE_BYTES = 256 * 1024                    # sampled to estimate the row count
INDEX_BYTES_PER_SECOND = 100 * 1024 * 1024   # indexing speed of a plain file (a conservative figure for a network disk)
GZIP_BYTES_PER_SECOND = 10 * 1024 * 1024     # decompression speed of a .gz file (uncompressed bytes per second)
DEFAULT_GZIP_RATIO = 6.0                     # uncompressed / compressed when the sample cannot tell
PARSE_CACHE_ROWS = 4096
SMALL, LARGE, VERY_LARGE = "small", "large", "very_large"
COMMENT_PREFIX = "#"
MAX_PROBLEMS = 200


class Cancelled(Exception):
    """A long step was cancelled by the user."""


def is_gzip(path: str) -> bool:
    return str(path).lower().endswith(".gz")


def _base_name(path: str) -> str:
    low = str(path).lower()
    return low[:-3] if low.endswith(".gz") else low


def guess_delimiter(path: str, first_line: str = "") -> str:
    """Tab for ``.tsv``/``.tab``/``.txt``, a comma for ``.csv``; otherwise whichever the header line has more of."""
    base = _base_name(path)
    if base.endswith(".csv"):
        return ","
    if base.endswith((".tsv", ".tab")):
        return "\t"
    return "\t" if first_line.count("\t") >= first_line.count(",") else ","


@dataclass
class FileStat:
    path: str
    size: int                    # bytes on disk
    gzipped: bool
    delimiter: str
    est_bytes: int               # uncompressed size (estimated for .gz)
    est_rows: int                # data rows (an estimate unless the whole file was sampled)
    exact: bool                  # the whole file fitted in the sample
    columns: List[str] = field(default_factory=list)


@dataclass
class LoadPlan:
    stat: FileStat
    size_class: str
    est_seconds: float
    warn: bool                   # show the size warning before opening
    message: str
    preview_rows: int = PREVIEW_ROWS


def classify_size(est_bytes: int, est_rows: int) -> str:
    """``small`` (< 5 MB), ``large`` (5-50 MB) or ``very_large`` (> 50 MB or > 200 000 rows)."""
    if est_bytes > LARGE_MAX_BYTES or est_rows > VERY_LARGE_ROWS:
        return VERY_LARGE
    if est_bytes > SMALL_MAX_BYTES:
        return LARGE
    return SMALL


def _open_text_sample(path: str) -> Tuple[bytes, int]:
    """The first :data:`SAMPLE_BYTES` of the (decompressed) file and the number of bytes read from disk for them."""
    if is_gzip(path):
        with open(path, "rb") as raw:
            gz = gzip.GzipFile(fileobj=raw)
            data = gz.read(SAMPLE_BYTES)
            return data, raw.tell()
    with open(path, "rb") as fh:
        data = fh.read(SAMPLE_BYTES)
    return data, len(data)


def _split_preamble(lines: Sequence[bytes]) -> int:
    """Number of leading comment or blank lines before the header."""
    n = 0
    for raw in lines:
        if raw.strip() == b"" or raw.lstrip().startswith(COMMENT_PREFIX.encode()):
            n += 1
        else:
            break
    return n


def _gzip_isize(path: str, size: int, sampled: int, consumed: int) -> int:
    """Uncompressed size of a ``.gz`` file: the length stored in its last four bytes (exact for one member under 4 GB),
    else the sample's compression ratio."""
    try:
        with open(path, "rb") as fh:
            fh.seek(-4, os.SEEK_END)
            isize = int.from_bytes(fh.read(4), "little")
        if isize >= sampled:
            return isize
    except OSError:
        pass
    ratio = (sampled / consumed) if consumed else DEFAULT_GZIP_RATIO
    return int(size * max(ratio, 1.0))


def stat_file(path: str) -> FileStat:
    """Look at *path* cheaply: size, delimiter, header and an estimate of the number of data rows."""
    size = os.path.getsize(path)
    gz = is_gzip(path)
    data, consumed = _open_text_sample(path)
    lines = data.split(b"\n")
    exact = len(data) < SAMPLE_BYTES
    if not exact:
        lines = lines[:-1]                      # the last line of a sample is cut off
    pre = _split_preamble(lines)
    header = lines[pre].decode("utf-8", "replace").rstrip("\r") if pre < len(lines) else ""
    header = header.lstrip("﻿")
    delim = guess_delimiter(path, header)
    columns = _split_line(header, delim) if header else []
    body = [ln for ln in lines[pre + 1:] if ln.strip()]
    if exact:
        est_bytes, est_rows = len(data), len(body)
    else:
        est_bytes = _gzip_isize(path, size, len(data), consumed) if gz else size
        sampled_bytes = sum(len(ln) + 1 for ln in body) or 1
        per_row = sampled_bytes / max(1, len(body))
        est_rows = int(max(0, est_bytes - sum(len(ln) + 1 for ln in lines[:pre + 1])) / per_row)
    if gz and exact:
        est_bytes = len(data)
    return FileStat(path=str(path), size=size, gzipped=gz, delimiter=delim, est_bytes=est_bytes, est_rows=est_rows,
                    exact=exact, columns=columns)


def estimate_seconds(stat: FileStat) -> float:
    rate = GZIP_BYTES_PER_SECOND if stat.gzipped else INDEX_BYTES_PER_SECOND
    return stat.est_bytes / rate


def _format_bytes(n: float) -> str:
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024 or unit == "GB":
            return ("%d %s" % (n, unit)) if unit == "B" else ("%.1f %s" % (n, unit))
        n /= 1024.0
    return "%d B" % n


def plan_load(stat: FileStat) -> LoadPlan:
    """The size class of *stat*, an estimate of the opening time and the wording of the size warning."""
    cls = classify_size(stat.est_bytes, stat.est_rows)
    seconds = estimate_seconds(stat)
    rows = ("about " if not stat.exact else "") + "{:,}".format(stat.est_rows)
    if cls == SMALL:
        msg = "This table has %s rows (%s)." % (rows, _format_bytes(stat.size))
    else:
        shown = max(1, int(round(seconds))) if seconds >= 1 else 1
        msg = ("This table has %s rows (%s on disk); opening may take about %d second%s. A preview of the first %s rows opens at "
               "once." % (rows, _format_bytes(stat.size), shown, "" if shown == 1 else "s", "{:,}".format(PREVIEW_ROWS)))
    return LoadPlan(stat=stat, size_class=cls, est_seconds=seconds, warn=cls != SMALL, message=msg)


# ----------------------------------------------------------------------------------------------- parsing

def _split_line(line: str, delim: str) -> List[str]:
    line = line.rstrip("\r\n")
    if delim == "\t":
        return line.split("\t")
    return next(csv.reader([line], delimiter=delim), [])


def _join_row(cells: Sequence[str], delim: str) -> str:
    if delim == "\t":
        return "\t".join(cells)
    buf = io.StringIO()
    csv.writer(buf, delimiter=delim, lineterminator="").writerow(list(cells))
    return buf.getvalue()


# ----------------------------------------------------------------------------------------------- validation

NEVER_CLASSES = ("domesticate", "crop", "introduced", "wild_or_human")     # palaeo_geo.NEVER_CLASSES

COLUMN_HELP: Dict[str, str] = {
    "name": "Scientific name of the taxon. A run matches a classified taxon to its row by name, or by taxid when the row has one.",
    "taxon": "Scientific name or taxid of the taxon (the fossil table also accepts the taxid in this column).",
    "scientific_name": "Scientific name of the taxon. Matched like the name column.",
    "taxid": "NCBI taxonomy id (a whole number). A row with a taxid is matched by it before the name.",
    "tax_id": "NCBI taxonomy id (a whole number). A row with a taxid is matched by it before the name.",
    "weight": ("Score multiplier for hits of this taxon: a hit's score is multiplied by weight raised to the regional prior "
               "weight setting. Above 1 favours the taxon (native 1.25, nearby 0.875 and broad 0.55 in tables built by "
               "Fillet; an implausible taxon gets a low value). A number of 0 or more."),
    "plausibility_source": "Where the row's evidence came from (for example gbif, palaeo or palaeo_geo).",
    "plausibility_category": ("How the taxon fits the site. extant_in_region, fossil_native and fossil_<period> are native; the "
                              "_nearby and _broad variants are nearby and broad; a name starting with implausible marks a taxon "
                              "that does not belong; genus_only and neutral_ names carry no evidence either way."),
    "category": "Same as plausibility_category.",
    "kingdom": "Kingdom of the taxon (Animalia, Plantae, Fungi, Bacteria, Archaea). It stops a name shared by unrelated organisms from matching.",
    "phylum": "Phylum of the taxon. Used to tell apart a shared name when the kingdom is blank.",
    "region": "Region the evidence covers (for example global or a landmass name).",
    "period": "Period the evidence covers (for example late Pleistocene).",
    "eco_support": "True when the taxon is confirmed for the site, which lets a classified taxon count as ecologically supported.",
    "palaeo_min_km": "Distance in kilometres to the nearest fossil record, written by the build.",
    "palaeo_min_same_landmass_km": "Distance in kilometres to the nearest fossil record on the same landmass, written by the build.",
    "palaeo_far_cells": "Number of far fossil records, written by the build.",
    "palaeo_sources": "The fossil databases that contributed records, written by the build.",
    "palaeo_window_ka": "The age window in thousands of years used for the fossil records, written by the build.",
    "gbif_occurrences": "Number of modern GBIF records, written by the build.",
    "evidence_basis": "Kind of fossil evidence (local, or pollen which is regional only), written by the build.",
    "status": "Presence status of the taxon in the region.",
    "presence": "Presence status of the taxon in the region.",
    "habitat": "Habitat note for the taxon.",
    "notes": "Free notes. They do not change how the row is used.",
    "site_name": "Site the record belongs to. Blank means every site.",
    "age_min_bp": "Younger age bound of the record in years before present. Blank means no bound.",
    "age_max_bp": "Older age bound of the record in years before present. Blank means no bound.",
    "evidence_type": "Kind of evidence (for example macrofossil).",
    "source": "Where the record comes from.",
    "reason": "Why the taxon is on the list (for example domesticate or human).",
    "class": "domesticate, crop or introduced taxa have their fossil support capped to neutral; wild_or_human taxa keep it.",
    "plausible_from_ka_BP": ("Blank: plausible at any age. A number: plausible only in runs whose sample age is no older than "
                             "that many thousand years before present."),
}

_FLOAT_COLUMNS = {"weight", "age_min_bp", "age_max_bp", "plausible_from_ka_bp", "palaeo_min_km", "palaeo_min_same_landmass_km"}
_BLANK_OK = {"age_min_bp", "age_max_bp", "plausible_from_ka_bp", "palaeo_min_km", "palaeo_min_same_landmass_km"}
_INT_COLUMNS = {"taxid", "tax_id", "palaeo_far_cells", "gbif_occurrences"}


def column_help(name: str) -> str:
    """Help for a column name (case-insensitive), or an empty text for a column the run does not know."""
    return COLUMN_HELP.get(name) or COLUMN_HELP.get(name.strip().lower(), "")


def validate_value(column: str, value: str) -> Optional[str]:
    """Why *value* is not acceptable in *column*, or ``None``. Only the columns whose type the run depends on are checked."""
    key = column.strip().lower()
    text = value.strip()
    if "\n" in value or "\r" in value:
        return "A cell cannot contain a line break."
    if key in _FLOAT_COLUMNS:
        if not text:
            return None if key in _BLANK_OK else "%s must be a number." % column
        try:
            number = float(text)
        except ValueError:
            return "%s must be a number." % column
        if not math.isfinite(number):
            return "%s must be a finite number." % column
        if key == "weight" and number < 0:
            return "weight must be 0 or more."
        return None
    if key in _INT_COLUMNS:
        if not text:
            return None
        if not re.fullmatch(r"\d+", text):
            return "%s must be a whole number." % column
        return None
    if key == "class" and text and text not in NEVER_CLASSES:
        return "class must be one of: %s." % ", ".join(NEVER_CLASSES)
    return None


# ----------------------------------------------------------------------------------------------- filters

OPS = (">=", "<=", "!=", "==", "=", ">", "<", ":")
_FILTER_RE = re.compile(r"^\s*(?P<col>[^<>=!:]+?)\s*(?P<op>>=|<=|!=|==|=|>|<|:)\s*(?P<val>.*?)\s*$")


@dataclass(frozen=True)
class Filter:
    column: Optional[int]        # None: any column
    op: str                      # contains, equals, not_equals, startswith, empty, gt, ge, lt, le
    value: str = ""


_OP_NAMES = {">=": "ge", "<=": "le", ">": "gt", "<": "lt", "=": "equals", "==": "equals", "!=": "not_equals", ":": "contains"}


def parse_filter_text(text: str, columns: Sequence[str]) -> List[Filter]:
    """Turn a filter bar text into filters.

    Terms are separated by ``&&``. ``column:text`` is a substring test in that column, ``column>=0.5`` (also ``<``, ``<=``,
    ``>``, ``=``, ``!=``) a numeric or text comparison, ``column:`` an empty cell test; anything else is a substring test over
    every column. A column is matched by name, case-insensitively, or by its number.
    """
    out: List[Filter] = []
    lowered = [c.strip().lower() for c in columns]
    for part in text.split("&&"):
        part = part.strip()
        if not part:
            continue
        match = _FILTER_RE.match(part)
        col_idx: Optional[int] = None
        if match:
            name = match.group("col").strip().lower()
            if name in lowered:
                col_idx = lowered.index(name)
            elif name.isdigit() and 1 <= int(name) <= len(columns):
                col_idx = int(name) - 1
        if match and col_idx is not None:
            op, val = match.group("op"), match.group("val")
            if op == ":" and val == "":
                out.append(Filter(col_idx, "empty"))
            elif op == ":":
                out.append(Filter(col_idx, "contains", val))
            else:
                out.append(Filter(col_idx, _OP_NAMES[op], val))
        else:
            out.append(Filter(None, "contains", part))
    return out


def _to_float(text: str) -> Optional[float]:
    try:
        v = float(text)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _cell_matches(f: Filter, cell: str) -> bool:
    if f.op == "contains":
        return f.value.lower() in cell.lower()
    if f.op == "empty":
        return cell.strip() == ""
    if f.op in ("equals", "not_equals"):
        a, b = _to_float(cell), _to_float(f.value)
        same = (a == b) if (a is not None and b is not None) else cell.strip().lower() == f.value.strip().lower()
        return same if f.op == "equals" else not same
    a, b = _to_float(cell), _to_float(f.value)
    if a is None or b is None:
        return False
    return {"gt": a > b, "ge": a >= b, "lt": a < b, "le": a <= b}[f.op]


def row_matches(filters: Sequence[Filter], cells: Sequence[str]) -> bool:
    for f in filters:
        if f.column is None:
            if not any(_cell_matches(f, c) for c in cells):
                return False
        else:
            cell = cells[f.column] if f.column < len(cells) else ""
            if not _cell_matches(f, cell):
                return False
    return True


@dataclass(frozen=True)
class SortSpec:
    column: int
    descending: bool = False


# ----------------------------------------------------------------------------------------------- the table

_MISSING = object()


class BigTable:
    """A delimited text file opened for viewing and editing without reading it all into memory."""

    def __init__(self) -> None:
        self.path = ""
        self.delimiter = "\t"
        self.columns: List[str] = []
        self.preamble: List[bytes] = []
        self.gzipped = False
        self.truncated = False               # only the first rows were indexed (a preview)
        self.nbase = 0
        self._mm: Optional[mmap.mmap] = None
        self._fh: Any = None
        self._offsets: "array[int]" = array("q")
        self._lines: List[bytes] = []        # .gz files: the data lines
        self._tail_start = 0                 # byte offset of the first row that was not indexed (plain preview)
        self.edits: Dict[int, Dict[int, str]] = {}                # base row id -> {column: new value}
        self.added: Dict[int, Tuple[int, int, List[str]]] = {}    # id -> (anchor base id or -1, sequence, cells)
        self.deleted: set = set()
        self._next_added = 0
        self._seq = 0
        self.undo_stack: List[Tuple] = []
        self.redo_stack: List[Tuple] = []
        self.view: List[int] = []
        self._cache: Dict[int, List[str]] = {}
        self.dirty_baseline = 0

    # ---- opening

    @classmethod
    def open(cls, path: str, *, row_limit: Optional[int] = None, cancel: Optional[threading.Event] = None,
             progress: Optional[Callable[[int], None]] = None) -> "BigTable":
        """Open *path* and index its rows. *row_limit* keeps only the first rows (a preview). Raises :class:`Cancelled`."""
        t = cls()
        t.path = str(path)
        t.gzipped = is_gzip(t.path)
        if t.gzipped:
            t._open_gzip(row_limit, cancel, progress)
        else:
            t._open_plain(row_limit, cancel, progress)
        t.view = list(range(t.nbase))
        return t

    def _read_header(self, lines_iter: Iterator[bytes]) -> Tuple[List[bytes], bytes]:
        pre: List[bytes] = []
        for raw in lines_iter:
            if raw.strip() == b"" or raw.lstrip().startswith(COMMENT_PREFIX.encode()):
                pre.append(raw)
                continue
            return pre, raw
        return pre, b""

    def _set_header(self, pre: List[bytes], header: bytes) -> None:
        self.preamble = pre
        text = header.decode("utf-8", "replace").lstrip("﻿").rstrip("\r\n")
        self.delimiter = guess_delimiter(self.path, text)
        self.columns = _split_line(text, self.delimiter) if text else []

    def _open_plain(self, row_limit: Optional[int], cancel: Optional[threading.Event], progress: Optional[Callable[[int], None]]) -> None:
        size = os.path.getsize(self.path)
        self._fh = open(self.path, "rb")
        if size == 0:
            return
        self._mm = mmap.mmap(self._fh.fileno(), 0, access=mmap.ACCESS_READ)
        mm = self._mm
        pos = 0
        pre: List[bytes] = []
        header = b""
        while pos < size:                                    # preamble and header
            end = mm.find(b"\n", pos)
            end = size if end < 0 else end + 1
            raw = mm[pos:end]
            pos = end
            if raw.strip() == b"" or raw.lstrip().startswith(COMMENT_PREFIX.encode()):
                pre.append(raw)
                continue
            header = raw
            break
        self._set_header(pre, header)
        offsets = self._offsets
        count = 0
        while pos < size:
            if cancel is not None and (count & 0x3FFF) == 0 and cancel.is_set():
                raise Cancelled()
            if row_limit is not None and count >= row_limit:
                self.truncated = True
                self._tail_start = pos
                break
            end = mm.find(b"\n", pos)
            end = size if end < 0 else end + 1
            if mm[pos:end].strip() != b"":                   # blank lines are not rows
                offsets.append(pos)
                offsets.append(end)
                count += 1
                if progress is not None and (count & 0x3FFF) == 0:
                    progress(count)
            pos = end
        self.nbase = count
        self._tail_start = pos if self.truncated else size

    def _open_gzip(self, row_limit: Optional[int], cancel: Optional[threading.Event], progress: Optional[Callable[[int], None]]) -> None:
        with gzip.open(self.path, "rb") as fh:
            it = iter(fh)
            pre, header = self._read_header(it)
            self._set_header(pre, header)
            count = 0
            consumed = len(pre) + (1 if header else 0)       # raw lines read so far, blank ones included
            for raw in it:
                if cancel is not None and (count & 0x3FFF) == 0 and cancel.is_set():
                    raise Cancelled()
                if raw.strip() == b"":
                    consumed += 1
                    continue
                if row_limit is not None and count >= row_limit:
                    self.truncated = True
                    self._gz_tail_line = consumed
                    break
                consumed += 1
                self._lines.append(raw)
                count += 1
                if progress is not None and (count & 0x3FFF) == 0:
                    progress(count)
            self.nbase = count

    def close(self) -> None:
        if self._mm is not None:
            self._mm.close()
            self._mm = None
        if self._fh is not None:
            self._fh.close()
            self._fh = None

    # ---- reading

    def _raw(self, i: int) -> bytes:
        if self.gzipped:
            return self._lines[i]
        assert self._mm is not None
        return self._mm[self._offsets[2 * i]:self._offsets[2 * i + 1]]

    def _base_cells(self, i: int) -> List[str]:
        hit = self._cache.get(i)
        if hit is not None:
            return hit
        cells = _split_line(self._raw(i).decode("utf-8", "replace"), self.delimiter)
        if len(self._cache) >= PARSE_CACHE_ROWS:
            self._cache.clear()
        self._cache[i] = cells
        return cells

    @property
    def ncols(self) -> int:
        return len(self.columns)

    def row_cells(self, rid: int) -> List[str]:
        """The cells of row *rid* with edits applied, padded to the number of columns."""
        if rid in self.added:
            cells = list(self.added[rid][2])
        else:
            cells = list(self._base_cells(rid))
            for c, v in self.edits.get(rid, {}).items():
                while len(cells) <= c:
                    cells.append("")
                cells[c] = v
        if len(cells) < self.ncols:
            cells.extend([""] * (self.ncols - len(cells)))
        return cells

    def _row_edits(self, rid: int) -> Dict[int, str]:
        return self.edits.get(rid, {})

    def cell(self, rid: int, col: int) -> str:
        if rid in self.added:
            cells = self.added[rid][2]
            return cells[col] if col < len(cells) else ""
        v = self.edits.get(rid, {}).get(col)
        if v is not None:
            return v
        cells = self._base_cells(rid)
        return cells[col] if col < len(cells) else ""

    def raw_lower(self, rid: int) -> bytes:
        return self._raw(rid).lower()

    def is_edited(self, rid: int, col: int) -> bool:
        if rid in self.added:
            return True
        return col in self.edits.get(rid, {})

    def natural_order(self) -> List[int]:
        """Every live row id in file order (added rows after the row they were inserted below)."""
        anchors: Dict[int, List[Tuple[int, int]]] = {}
        for rid, (anchor, seq, _c) in self.added.items():
            if rid not in self.deleted:
                anchors.setdefault(anchor, []).append((seq, rid))
        for lst in anchors.values():
            lst.sort()
        out: List[int] = [r for _s, r in anchors.get(-1, [])]
        for i in range(self.nbase):
            if i not in self.deleted:
                out.append(i)
            if anchors:
                out.extend(r for _s, r in anchors.get(i, []))
        return out

    def is_added(self, rid: int) -> bool:
        return rid in self.added

    @property
    def total_rows(self) -> int:
        return self.nbase + len(self.added) - len(self.deleted)

    @property
    def edited_cells(self) -> int:
        return sum(len(v) for v in self.edits.values())

    @property
    def is_dirty(self) -> bool:
        return bool(self.edits or self.added or self.deleted)

    # ---- editing

    def set_cell(self, rid: int, col: int, value: str) -> Optional[str]:
        """Change one cell. Returns the reason when the value is not acceptable (nothing is changed)."""
        if col < 0 or col >= self.ncols:
            return "There is no such column."
        value = value.replace("\t", " ") if self.delimiter == "\t" else value
        problem = validate_value(self.columns[col], value)
        if problem:
            return problem
        old = self.cell(rid, col)
        if old == value:
            return None
        self._apply_set(rid, col, value)
        self.undo_stack.append(("set", rid, col, old, value))
        self.redo_stack.clear()
        return None

    def _apply_set(self, rid: int, col: int, value: str) -> None:
        if rid in self.added:
            anchor, seq, cells = self.added[rid]
            while len(cells) <= col:
                cells.append("")
            cells[col] = value
            return
        original = self._orig_cell(rid, col)
        if value == original:
            row = self.edits.get(rid)
            if row is not None:
                row.pop(col, None)
                if not row:
                    del self.edits[rid]
        else:
            self.edits.setdefault(rid, {})[col] = value

    def _orig_cell(self, rid: int, col: int) -> str:
        cells = self._base_cells(rid)
        return cells[col] if col < len(cells) else ""

    def insert_row(self, view_pos: int, cells: Optional[Sequence[str]] = None) -> int:
        """Add an empty row after the row at *view_pos* of the view (the top when negative). Returns its id."""
        anchor = -1
        if 0 <= view_pos < len(self.view):
            prev = self.view[view_pos]
            anchor = self.added[prev][0] if prev in self.added else prev
        rid = self.nbase + self._next_added
        self._next_added += 1
        self._seq += 1
        row = list(cells) if cells is not None else [""] * self.ncols
        self.added[rid] = (anchor, self._seq, row)
        pos = min(max(view_pos + 1, 0), len(self.view))
        self.view.insert(pos, rid)
        self.undo_stack.append(("add", rid, pos, self.added[rid]))
        self.redo_stack.clear()
        return rid

    def delete_rows(self, view_positions: Iterable[int]) -> int:
        """Delete the rows at the given view positions. Returns how many were deleted."""
        positions = sorted({p for p in view_positions if 0 <= p < len(self.view)})
        if not positions:
            return 0
        removed = [(p, self.view[p]) for p in positions]
        for _p, rid in removed:
            self.deleted.add(rid)
        gone = {rid for _p, rid in removed}
        self.view = [r for r in self.view if r not in gone]
        self.undo_stack.append(("del", removed))
        self.redo_stack.clear()
        return len(removed)

    def can_undo(self) -> bool:
        return bool(self.undo_stack)

    def can_redo(self) -> bool:
        return bool(self.redo_stack)

    def undo(self) -> Optional[Tuple]:
        """Undo the last edit; returns it (so a window can refresh) or ``None``."""
        if not self.undo_stack:
            return None
        cmd = self.undo_stack.pop()
        kind = cmd[0]
        if kind == "set":
            self._apply_set(cmd[1], cmd[2], cmd[3])
        elif kind == "add":
            rid = cmd[1]
            self.added.pop(rid, None)
            if rid in self.view:
                self.view.remove(rid)
        elif kind == "del":
            for p, rid in cmd[1]:
                self.deleted.discard(rid)
                self.view.insert(min(p, len(self.view)), rid)
        self.redo_stack.append(cmd)
        return cmd

    def redo(self) -> Optional[Tuple]:
        if not self.redo_stack:
            return None
        cmd = self.redo_stack.pop()
        kind = cmd[0]
        if kind == "set":
            self._apply_set(cmd[1], cmd[2], cmd[4])
        elif kind == "add":
            rid, pos = cmd[1], cmd[2]
            self.added[rid] = cmd[3]
            self.view.insert(min(pos, len(self.view)), rid)
        elif kind == "del":
            gone = {rid for _p, rid in cmd[1]}
            self.deleted.update(gone)
            self.view = [r for r in self.view if r not in gone]
        self.undo_stack.append(cmd)
        return cmd

    def edited_rows_of_view(self) -> int:
        return sum(1 for r in self.view if r in self.added or r in self.edits)

    # ---- writing

    def _iter_output_rows(self) -> Iterator[Tuple[Optional[int], Optional[List[str]]]]:
        """Rows in file order: ``(base id, None)`` for a stored row, ``(None, cells)`` for an added or changed row."""
        by_anchor: Dict[int, List[Tuple[int, int]]] = {}
        for rid, (anchor, seq, _cells) in self.added.items():
            if rid not in self.deleted:
                by_anchor.setdefault(anchor, []).append((seq, rid))
        for lst in by_anchor.values():
            lst.sort()
        edited_rows = set(self.edits)
        for _seq, rid in by_anchor.get(-1, []):
            yield None, list(self.added[rid][2])
        for i in range(self.nbase):
            if i not in self.deleted:
                yield (None, self.row_cells(i)) if i in edited_rows else (i, None)
            for _seq, rid in by_anchor.get(i, []):
                yield None, list(self.added[rid][2])

    def _write_rows(self, out: Any, rows: Iterable[Tuple[Optional[int], Optional[List[str]]]], *,
                    cancel: Optional[threading.Event] = None, cells_only: bool = False) -> int:
        n = 0
        for base, cells in rows:
            if cancel is not None and (n & 0x3FFF) == 0 and cancel.is_set():
                raise Cancelled()
            if base is not None:
                out.write(self._raw(base).rstrip(b"\r\n") + b"\n")
            else:
                out.write(_join_row(cells or [], self.delimiter).encode("utf-8") + b"\n")
            n += 1
        return n

    @staticmethod
    def _open_out(path: str, *, gz: bool) -> Any:
        return gzip.open(path, "wb") if gz else open(path, "wb")

    def _write_head(self, out: Any) -> None:
        for raw in self.preamble:
            out.write(raw.rstrip(b"\r\n") + b"\n")
        out.write(_join_row(self.columns, self.delimiter).encode("utf-8") + b"\n")

    def _write_tail(self, out: Any) -> None:
        """A preview keeps the rows it did not index: they are copied unchanged after the indexed ones."""
        if not self.truncated:
            return
        if self.gzipped:
            first = getattr(self, "_gz_tail_line", len(self.preamble) + 1 + self.nbase)
            with gzip.open(self.path, "rb") as fh:
                for i, raw in enumerate(fh):
                    if i >= first:
                        out.write(raw.rstrip(b"\r\n") + b"\n")
        elif self._mm is not None:
            pos = self._tail_start
            size = len(self._mm)
            while pos < size:
                end = min(size, pos + (8 << 20))
                out.write(self._mm[pos:end])
                pos = end

    def save(self, path: str, *, overwrite: bool = False, cancel: Optional[threading.Event] = None) -> str:
        """Write the table, with every edit, to *path*; the original file is not touched unless *path* is it and
        *overwrite* is true. Returns the path written. Raises ``FileExistsError`` for an existing target without *overwrite*.
        """
        path = str(path)
        if os.path.exists(path) and not overwrite:
            raise FileExistsError(path)
        if os.path.abspath(path) == os.path.abspath(self.path) and not overwrite:
            raise FileExistsError(path)
        tmp = path + ".writing"
        try:
            with self._open_out(tmp, gz=is_gzip(path)) as out:
                self._write_head(out)
                self._write_rows(out, self._iter_output_rows(), cancel=cancel)
                self._write_tail(out)
            os.replace(tmp, path)
        finally:
            if os.path.exists(tmp):
                os.unlink(tmp)
        return path

    def export_view(self, path: str, *, cancel: Optional[threading.Event] = None) -> int:
        """Write the rows of the current view (filtered and sorted, with edits) to *path*. Returns the row count."""
        path = str(path)
        if os.path.exists(path):
            raise FileExistsError(path)
        rows = ((None, self.row_cells(rid)) if (rid in self.added or rid in self.edits) else (rid, None)
                for rid in list(self.view))
        tmp = path + ".writing"
        try:
            with self._open_out(tmp, gz=is_gzip(path)) as out:
                self._write_head(out)
                n = self._write_rows(out, rows, cancel=cancel)
            os.replace(tmp, path)
        finally:
            if os.path.exists(tmp):
                os.unlink(tmp)
        return n

    # ---- checks

    def validate_all(self, cancel: Optional[threading.Event] = None) -> List[Tuple[int, int, str]]:
        """Problems in the whole table as ``(row id, column, text)`` (at most :data:`MAX_PROBLEMS`)."""
        checked = [(c, name) for c, name in enumerate(self.columns)
                   if name.strip().lower() in (_FLOAT_COLUMNS | _INT_COLUMNS | {"class", "weight"})]
        out: List[Tuple[int, int, str]] = []
        for rid in range(self.nbase + self._next_added):
            if cancel is not None and (rid & 0x3FFF) == 0 and cancel.is_set():
                raise Cancelled()
            if rid in self.deleted:
                continue
            for c, name in checked:
                problem = validate_value(name, self.cell(rid, c))
                if problem:
                    out.append((rid, c, problem))
                    if len(out) >= MAX_PROBLEMS:
                        return out
        return out


# ----------------------------------------------------------------------------------------------- views

def _numeric_column(table: BigTable, col: int, rids: Sequence[int], cancel: Optional[threading.Event]) -> bool:
    for n, rid in enumerate(rids):
        if cancel is not None and (n & 0x3FFF) == 0 and cancel.is_set():
            raise Cancelled()
        v = table.cell(rid, col).strip()
        if v and _to_float(v) is None:
            return False
    return True


def compute_view(table: BigTable, filters: Sequence[Filter] = (), sort: Optional[SortSpec] = None, *,
                 cancel: Optional[threading.Event] = None, progress: Optional[Callable[[int], None]] = None) -> List[int]:
    """The row ids to show: every row that passes *filters*, in the order of *sort* (file order without one).

    Meant for a worker thread: *cancel* is checked every few thousand rows (raises :class:`Cancelled`). The table is not
    changed; assign the result to ``table.view``.
    """
    all_ids = table.natural_order()
    kept: List[int] = []
    # a global substring filter alone can be answered from the raw bytes of untouched rows
    fast_needle: Optional[bytes] = None
    if len(filters) == 1 and filters[0].column is None and filters[0].op == "contains":
        fast_needle = filters[0].value.lower().encode("utf-8")
    edited_rows = set(table.edits)
    for n, rid in enumerate(all_ids):
        if cancel is not None and (n & 0x3FFF) == 0:
            if cancel.is_set():
                raise Cancelled()
            if progress is not None:
                progress(n)
        if not filters:
            kept.append(rid)
        elif fast_needle is not None and rid < table.nbase and rid not in edited_rows:
            if fast_needle in table.raw_lower(rid):
                kept.append(rid)
        elif row_matches(filters, table.row_cells(rid)):
            kept.append(rid)
    if sort is not None and 0 <= sort.column < table.ncols:
        col = sort.column
        numeric = _numeric_column(table, col, kept, cancel)
        if numeric:
            keyed = []
            for rid in kept:
                v = _to_float(table.cell(rid, col).strip())
                keyed.append((v is None, v if v is not None else 0.0, rid))
            if sort.descending:
                keyed.sort(key=lambda t: (t[0], -t[1]))          # blanks stay last
            else:
                keyed.sort(key=lambda t: (t[0], t[1]))
            kept = [t[2] for t in keyed]
        else:
            kept.sort(key=lambda rid: table.cell(rid, col).casefold(), reverse=sort.descending)
    return kept


class ViewJob:
    """Runs :func:`compute_view` on a thread; ``cancel()`` stops it. *on_done* gets ``(rows or None, error or None)`` on the
    worker thread (a window must hand it to its own thread, for example with a Qt signal)."""

    def __init__(self, table: BigTable, filters: Sequence[Filter], sort: Optional[SortSpec],
                 on_done: Callable[[Optional[List[int]], Optional[str]], None]) -> None:
        self.table, self.filters, self.sort, self.on_done = table, list(filters), sort, on_done
        self.cancel_event = threading.Event()
        self.thread = threading.Thread(target=self._run, name="bigtable-view", daemon=True)

    def start(self) -> "ViewJob":
        self.thread.start()
        return self

    def cancel(self) -> None:
        self.cancel_event.set()

    def join(self, timeout: Optional[float] = None) -> None:
        self.thread.join(timeout)

    def _run(self) -> None:
        try:
            rows = compute_view(self.table, self.filters, self.sort, cancel=self.cancel_event)
        except Cancelled:
            self.on_done(None, None)
        except Exception as exc:                                  # noqa: BLE001 - reported to the window
            self.on_done(None, "%s: %s" % (type(exc).__name__, exc))
        else:
            self.on_done(rows, None)


def edited_sibling(path: str) -> str:
    """The default 'Save as' target: a sibling file with ``_edited`` before the extension, numbered when it exists."""
    folder, name = os.path.split(str(path))
    low = name.lower()
    gz = low.endswith(".gz")
    core = name[:-3] if gz else name
    stem, ext = os.path.splitext(core)
    tail = ".gz" if gz else ""
    candidate = os.path.join(folder, "%s_edited%s%s" % (stem, ext, tail))
    n = 2
    while os.path.exists(candidate):
        candidate = os.path.join(folder, "%s_edited%d%s%s" % (stem, n, ext, tail))
        n += 1
    return candidate
