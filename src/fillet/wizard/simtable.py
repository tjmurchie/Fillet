"""Simulation truth table for the wizard (no Qt): the record of a simulated community, its checks and the files it writes.

A simulation run grades Fillet's calls against what the reads really were. The reads of a simulation made with gargammel or
ART carry the accession of the reference sequence they were cut from in their header
(``<accession>:<strand>:<start>:<end>:<frag>/<mate>``), so the engine needs a map from those ACCESSIONS to the true taxa. This
module keeps that map, plus a fuller record of the community, as one table:

====================  ==========================================================================================
library_id            the library the row belongs to; empty or ``*``: every library of the run (optional)
scientific_name       the true taxon, by name (written to the manifest as ``spp``)
taxid                 the NCBI taxid of the true taxon (written to the manifest as ``taxid``)
group                 what kind of source it is: tissue, plant, bacterium, environmental, control ... (free text)
accessions            the reference accession(s) the reads of this taxon were simulated from, one or more, separated
                      by ``;``, ``,`` or spaces. One manifest row is written per accession.
read_pairs            how many read pairs were simulated for this taxon (optional)
pct_of_library        the share of the library, in percent (optional)
damage                ``on`` when the reads were given ancient-DNA damage, ``off`` when not (optional)
notes                 free text
====================  ==========================================================================================

Two files are written from the table:

* the ground-truth MANIFEST (``accession,spp,taxid``, one row per accession): exactly what
  ``--simulation-ground-truth-manifest`` reads (:func:`fillet.simulation.load_ground_truth_manifest`);
* the DESIGN table (all columns, tab-separated): the full record, kept next to the manifest. The engine ignores it.

The table is a :class:`fillet.wizard.emit.Sheet`, so the spreadsheet editing of the Samples page works on it unchanged.
"""
from __future__ import annotations

import csv
import io
import os
import re
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from .emit import Sheet, SheetError, read_sheet
from .fossiltable import Problem, TaxonIndex

# ------------------------------------------------------------------------------------------------ format

COLUMNS: Tuple[str, ...] = ("library_id", "scientific_name", "taxid", "group", "accessions", "read_pairs", "pct_of_library",
                            "damage", "notes")
#: suggestions for the group column (free text is accepted)
GROUPS: Tuple[str, ...] = ("tissue", "plant", "bacterium", "fungus", "environmental", "background", "control", "other")
DAMAGE_CHOICES: Tuple[str, ...] = ("on", "off")
MANIFEST_HEADER: Tuple[str, ...] = ("accession", "spp", "taxid")
MANIFEST_SUFFIX = "_ground_truth_manifest.csv"
DESIGN_SUFFIX = "_simulation_design.tsv"
PCT_TOLERANCE = 0.5

#: header text (normalised: lower case, spaces and hyphens to underscores) -> the table column it fills
ALIASES: Dict[str, str] = {}
for _col, _names in {
    "library_id": ("library_id", "library", "lib", "lib_id"),
    "scientific_name": ("scientific_name", "spp", "species", "name", "sci_name", "organism", "taxon", "taxon_name", "taxname"),
    "taxid": ("taxid", "tax_id", "taxonomy_id", "ncbi_taxid", "taxonid"),
    "group": ("group", "kind", "role", "type", "category", "role_in_library"),
    "accessions": ("accessions", "source_accessions", "reference_accessions", "reference_accession", "accession", "acc",
                   "accession.version", "accver", "sequence_id", "seqid", "seq_id"),
    "read_pairs": ("read_pairs", "sim_read_pairs", "reads", "read_count", "n_reads", "count"),
    "pct_of_library": ("pct_of_library", "percent", "pct", "percentage"),
    "damage": ("damage", "damage_regime", "deaminated"),
    "notes": ("notes", "note", "comment", "comments"),
}.items():
    for _n in _names:
        ALIASES[_n] = _col
#: headers that hold a fraction between 0 and 1 (converted to percent on reading)
FRACTION_ALIASES = frozenset(("proportion", "fraction", "prop"))
#: manifest-style headers: ONE accession per row (rows of one taxon are merged into one table row on reading)
SINGLE_ACCESSION = frozenset(("accession", "acc", "accession.version", "accver", "sequence_id", "seqid", "seq_id"))

ACCESSION_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.\-]*$")
_SPLIT = re.compile(r"[;,\s|]+")
_TRUE = ("on", "yes", "true", "1", "y", "t", "damaged", "deaminated")
_FALSE = ("off", "no", "false", "0", "n", "f", "none", "undamaged")
_NUMBER = re.compile(r"^[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$")


class SimTableError(Exception):
    """The table cannot be written as it is (no accession, a conflicting accession, an unwritable place)."""


def norm(name: str) -> str:
    """Normal form of a column header: stripped, lower case, spaces and hyphens as underscores."""
    return str(name).strip().lower().replace(" ", "_").replace("-", "_")


def column_of(columns: Sequence[str], name: str) -> Optional[int]:
    """Index of the column called *name* (after :func:`norm`), else None."""
    found = None
    for i, c in enumerate(columns):
        if norm(c) == name:
            found = i
    return found


def _cell(sheet: Sheet, row: int, col: Optional[int]) -> str:
    if col is None:
        return ""
    values = sheet.rows[row]
    return str(values[col]).strip() if col < len(values) else ""


def new_table() -> Sheet:
    """An empty, editable table with the standard columns (nothing is written to disk)."""
    return Sheet(columns=list(COLUMNS), rows=[], edited=True, source=None)


def example_row() -> List[str]:
    """The row a template shows."""
    return ["", "Bison bison", "9901", "tissue", "NC_012346.1", "100000", "50", "on",
            "Example row: replace it or delete it. Use the accession the reads were simulated from."]


def blank_row() -> List[str]:
    return [""] * len(COLUMNS)


def split_accessions(text: str) -> List[str]:
    """The accessions in a cell (separated by ``;``, ``,``, ``|`` or white space), in order, without repeats."""
    seen: List[str] = []
    for part in _SPLIT.split(str(text or "").strip()):
        if part and part not in seen:
            seen.append(part)
    return seen


def normalise_damage(text: str) -> str:
    """``on`` or ``off`` for the usual spellings, the text unchanged otherwise (the check flags it)."""
    low = str(text).strip().lower()
    if low in _TRUE:
        return "on"
    if low in _FALSE:
        return "off"
    return str(text).strip()


def row_is_blank(values: Sequence[Any]) -> bool:
    return not any(str(v).strip() for v in values)


def content_rows(sheet: Sheet) -> List[int]:
    """Numbers of the rows that hold something."""
    return [r for r, v in enumerate(sheet.rows) if not row_is_blank(v)]


# ------------------------------------------------------------------------------------------------ reading

def _fields_in(line: str, delim: str) -> int:
    try:
        rows = list(csv.reader([line], delimiter=delim))
    except csv.Error:
        return 1
    return len(rows[0]) if rows else 1


def _delimiter(first_line: str, sample: str = "") -> str:
    """Tab, semicolon or comma. A tab wins; otherwise csv.Sniffer reads a sample of the text (restricted to those three), and when it
    cannot decide, or finds fewer fields in the first line than the plainest count does, the delimiter with the most fields in the first
    line is used (a tie is a comma). A semicolon inside a cell is how several accessions are listed, so the count, not the mere
    presence of a semicolon, decides."""
    if "\t" in first_line:
        return "\t"
    counted = max((",", ";"), key=lambda d: (_fields_in(first_line, d), d == ","))
    try:
        sniffed = csv.Sniffer().sniff(sample or first_line, delimiters=",;").delimiter
    except csv.Error:
        return counted
    return sniffed if _fields_in(first_line, sniffed) >= _fields_in(first_line, counted) else counted


def _raw_rows(text: str) -> List[List[str]]:
    """The rows of delimited text. The whole text goes to the csv reader, so a quoted cell that holds a line break stays one cell."""
    text = text.lstrip("﻿")
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if not lines:
        return []
    delim = _delimiter(lines[0], "\n".join(lines[:5]))
    rows = csv.reader(io.StringIO(text, newline=""), delimiter=delim)
    return [[c.strip() for c in row] for row in rows if any(c.strip() for c in row)]


def from_raw(header: Optional[Sequence[str]], rows: Sequence[Sequence[str]]) -> Tuple[Sheet, List[str]]:
    """Table with the standard columns from a raw table. *header* None: no header line, the cells are taken in the order
    scientific_name, taxid, group, accessions, read_pairs, pct_of_library, damage, notes.

    Returns the table and notes (columns that were dropped, a fraction column turned into percent, rows merged).
    A name cell that is only digits is a taxid. Rows of a manifest (one accession per row) of the same taxon become one row.
    """
    notes: List[str] = []
    out_cols = list(COLUMNS)
    if header is None:
        order = [c for c in COLUMNS if c != "library_id"]
        src = [(i, c, False, False) for i, c in enumerate(order)]
        single = False
        dropped: List[str] = []
    else:
        src = []
        dropped = []
        single = False
        used: Dict[str, int] = {}
        for i, h in enumerate(header):
            key = norm(h)
            col = ALIASES.get(key)
            frac = False
            if col is None and key in FRACTION_ALIASES:
                col, frac = "pct_of_library", True
            if col is None or col in used:
                if str(h).strip():
                    dropped.append(str(h).strip())
                continue
            used[col] = i
            src.append((i, col, frac, key in SINGLE_ACCESSION))
            if key in SINGLE_ACCESSION:
                single = True
        if dropped:
            notes.append("Columns not used here were left out: %s." % ", ".join(dropped))
        if any(frac for _i, _c, frac, _s in src):
            notes.append("The proportion column was read as a fraction and converted to percent.")
    body: List[List[str]] = []
    for raw in rows:
        values = {c: "" for c in out_cols}
        for i, col, frac, _single in src:
            cell = str(raw[i]).strip() if i < len(raw) else ""
            if frac and cell and _NUMBER.match(cell):
                cell = _fmt_number(float(cell) * 100.0)
            values[col] = cell
        if values["scientific_name"].isdigit() and not values["taxid"]:
            values["taxid"], values["scientific_name"] = values["scientific_name"], ""
        if values["damage"]:
            values["damage"] = normalise_damage(values["damage"])
        if values["accessions"]:
            values["accessions"] = "; ".join(split_accessions(values["accessions"]))
        if row_is_blank(list(values.values())):
            continue
        body.append([values[c] for c in out_cols])
    if single:
        merged: Dict[Tuple[str, str], List[str]] = {}
        order_keys: List[Tuple[str, str]] = []
        for row in body:
            lib, name, taxid = row[0], row[1], row[2]
            key = (lib, taxid or name.lower())
            if key in merged:
                have = split_accessions(merged[key][4]) + split_accessions(row[4])
                merged[key][4] = "; ".join(dict.fromkeys(have))
            else:
                merged[key] = list(row)
                order_keys.append(key)
        if len(merged) != len(body):
            notes.append("%d accession rows were merged into %d taxa (one table row per taxon, accessions listed together)."
                         % (len(body), len(merged)))
        body = [merged[k] for k in order_keys]
    return Sheet(columns=out_cols, rows=body, edited=True, source=None), notes


def parse_text(text: str) -> Tuple[Sheet, List[str]]:
    """Table from pasted or loaded text (tab- or comma-separated, with or without a header line). See :func:`from_raw`."""
    raw = _raw_rows(text)
    if not raw:
        raise SheetError("there is nothing to read: the text is empty")
    first = [norm(c) for c in raw[0]]
    known = set(ALIASES) | FRACTION_ALIASES
    filled = [c for c in first if c]
    if filled and sum(1 for c in filled if c in known) * 2 >= len(filled):      # a header line: most of its cells name a column
        return from_raw(raw[0], raw[1:])
    return from_raw(None, raw)


def read_table(path: str) -> Tuple[Sheet, List[str]]:
    """Read a design table or a ground-truth manifest (TSV, CSV or XLSX) as a table with the standard columns.

    A manifest of the engine's own layout (``accession,spp,taxid`` and any aliases it accepts) loads unchanged. Raises
    :class:`SheetError` for an unreadable or empty file, or one with no column that names a taxon.
    """
    real = os.path.expanduser(path)
    if real.lower().endswith((".xlsx", ".xlsm")):
        sheet = read_sheet(real)
        raw_header, raw_rows = sheet.columns, sheet.rows
    else:
        try:
            with open(real, encoding="utf-8-sig") as fh:
                text = fh.read()
        except OSError as exc:
            raise SheetError("cannot read %s: %s" % (real, exc)) from exc
        raw = _raw_rows(text)
        if not raw:
            raise SheetError("%s is empty" % real)
        raw_header, raw_rows = raw[0], raw[1:]
    keys = {norm(c) for c in raw_header}
    if not keys & (set(ALIASES) | FRACTION_ALIASES):
        raise SheetError("%s has no header line the table knows: add one with scientific_name or taxid and accessions" % real)
    table, notes = from_raw(raw_header, raw_rows)
    cols = {ALIASES.get(k) for k in keys} | ({"pct_of_library"} if keys & FRACTION_ALIASES else set())
    if "scientific_name" not in cols and "taxid" not in cols:
        raise SheetError("%s has no column that names a taxon (scientific_name, spp, species, taxid ...)" % real)
    table.source = os.path.abspath(real)
    return table, notes


# ------------------------------------------------------------------------------------------------ numbers and totals

def _fmt_number(value: float) -> str:
    text = ("%.6f" % value).rstrip("0").rstrip(".")
    return text or "0"


def _number(text: str) -> Optional[float]:
    t = str(text).strip().replace(",", "") if re.match(r"^\d{1,3}(,\d{3})+(\.\d+)?$", str(text).strip()) else str(text).strip()
    return float(t) if _NUMBER.match(t) else None


def totals(sheet: Sheet) -> Dict[str, Any]:
    """Counts for the status line: taxa, accessions, read pairs, and the proportion total of each library."""
    c = {n: column_of(sheet.columns, n) for n in COLUMNS}
    rows = content_rows(sheet)
    accs: List[str] = []
    reads = 0.0
    have_reads = False
    pct: Dict[str, float] = {}
    for r in rows:
        accs += split_accessions(_cell(sheet, r, c["accessions"]))
        rp = _number(_cell(sheet, r, c["read_pairs"]))
        if rp is not None:
            reads += rp
            have_reads = True
        p = _number(_cell(sheet, r, c["pct_of_library"]))
        if p is not None:
            lib = _cell(sheet, r, c["library_id"])
            lib = "" if lib == "*" else lib
            pct[lib] = pct.get(lib, 0.0) + p
    return {"taxa": len(rows), "accessions": len(set(accs)), "read_pairs": reads if have_reads else None, "pct": pct}


def summarise(sheet: Sheet) -> str:
    """A one-line description for the status label, with the visible totals."""
    t = totals(sheet)
    if not t["taxa"]:
        return "No taxa yet."
    parts = ["%d taxa, %d reference accession%s" % (t["taxa"], t["accessions"], "" if t["accessions"] == 1 else "s")]
    if t["read_pairs"] is not None:
        parts.append("%s read pairs in total" % format(int(round(t["read_pairs"])), ","))
    pct = t["pct"]
    if len(pct) == 1 and "" in pct:
        parts.append("proportions add up to %s%%" % _fmt_number(pct[""]))
    elif pct:
        parts.append("proportions per library: %s" % "; ".join("%s %s%%" % (k or "(all)", _fmt_number(v)) for k, v in sorted(pct.items())))
    return ", ".join(parts) + "."


# ------------------------------------------------------------------------------------------------ checks

def _acc_key(acc: str) -> str:
    """Accessions are compared as the engine does: no version suffix, no RefSeq NZ_ prefix."""
    bare = acc.strip().split(".", 1)[0]
    return bare[3:] if bare.startswith("NZ_") else bare


def validate(sheet: Sheet, *, index: Optional[TaxonIndex] = None, libraries: Sequence[str] = (),
             note_unchecked: bool = True) -> List[Problem]:
    """Problems of the table, in plain language (row numbers are 0-based, like the table).

    Errors (the table cannot be written or the truth would be wrong): a row with no taxon; a taxid that is not a number; a
    taxon the loaded NCBI taxonomy does not know; an accession that is not shaped like one (no colon, no white space); an
    accession listed for two different taxa (the engine would silently keep the last).
    Warnings: a name and a taxid that disagree; a repeated taxon; no accession in a row (it is not in the manifest); a read
    count or proportion that is not a plain number; the proportions of a library not adding up to 100 +- 0.5; a library that
    is not in the sample sheet; taxa not checked because the taxonomy is not loaded.
    """
    out: List[Problem] = []
    if not sheet.columns:
        return out
    c = {n: column_of(sheet.columns, n) for n in COLUMNS}
    name_col = lambda n: sheet.columns[c[n]] if c[n] is not None else None  # noqa: E731
    if c["scientific_name"] is None and c["taxid"] is None:
        return [Problem(None, None, "error", "the table has no scientific_name or taxid column")]
    rows = content_rows(sheet)
    checked = index is not None and index.ready
    seen: Dict[Tuple[str, str], int] = {}
    acc_owner: Dict[str, Tuple[int, str, str]] = {}
    pct_sum: Dict[str, float] = {}
    pct_missing: Dict[str, int] = {}
    pct_rows: Dict[str, int] = {}
    lib_set = set(libraries)
    any_accession = False
    for r in rows:
        name, taxid = _cell(sheet, r, c["scientific_name"]), _cell(sheet, r, c["taxid"])
        lib = _cell(sheet, r, c["library_id"])
        if not name and not taxid:
            out.append(Problem(r, name_col("scientific_name") or name_col("taxid"), "error",
                               "this row has no taxon: give a scientific name or an NCBI taxid"))
            continue
        if taxid and not taxid.isdigit():
            out.append(Problem(r, name_col("taxid"), "error", "'%s' is not an NCBI taxid (a whole number)" % taxid))
        elif checked:
            if taxid:
                info = index.info(taxid)
                if info is None:
                    out.append(Problem(r, name_col("taxid"), "error", "taxid %s is not in the loaded NCBI taxonomy" % taxid))
                elif name and info[0].lower() != name.lower():
                    out.append(Problem(r, name_col("scientific_name"), "warning",
                                       "taxid %s is %s in the taxonomy, not %s" % (taxid, info[0], name)))
            elif name:
                if index.resolve(name) is None:
                    if not index.knows(name):
                        out.append(Problem(r, name_col("scientific_name"), "error",
                                           "'%s' is not in the loaded NCBI taxonomy: check the spelling or give the taxid" % name))
                    else:
                        out.append(Problem(r, name_col("scientific_name"), "warning",
                                           "'%s' matches more than one taxon: give the taxid" % name))
        if lib and lib != "*" and lib_set and lib not in lib_set:
            out.append(Problem(r, name_col("library_id"), "warning", "library '%s' is not in the sample sheet" % lib))
        key = (lib, taxid or name.lower())
        if key in seen:
            out.append(Problem(r, name_col("scientific_name") or name_col("taxid"), "warning",
                               "repeats row %d (same taxon in the same library)" % (seen[key] + 1)))
        else:
            seen[key] = r
        accs = split_accessions(_cell(sheet, r, c["accessions"]))
        if not accs:
            out.append(Problem(r, name_col("accessions"), "warning",
                               "no reference accession: this taxon is not written to the manifest, so its reads can only "
                               "be graded through the NT accession index"))
        for acc in accs:
            if not ACCESSION_RE.match(acc):
                out.append(Problem(r, name_col("accessions"), "error",
                                   "'%s' is not an accession (letters, digits, '_', '.', '-'; no colon or spaces)" % acc))
                continue
            any_accession = True
            k = _acc_key(acc)
            prev = acc_owner.get(k)
            if prev is None:
                acc_owner[k] = (r, taxid, name.lower())
            elif _conflict((prev[1], prev[2]), (taxid, name.lower())):
                out.append(Problem(r, name_col("accessions"), "error",
                                   "accession %s is already used for %s (row %d): one accession can name only one taxon"
                                   % (acc, prev[1] or prev[2], prev[0] + 1)))
        rp = _cell(sheet, r, c["read_pairs"])
        if rp:
            v = _number(rp)
            if v is None or v <= 0 or v != int(v):
                out.append(Problem(r, name_col("read_pairs"), "warning", "read_pairs should be a whole number above 0"))
        pc = _cell(sheet, r, c["pct_of_library"])
        grp = "" if lib == "*" else lib
        pct_rows[grp] = pct_rows.get(grp, 0) + 1
        if pc:
            v = _number(pc)
            if v is None or v < 0 or v > 100:
                out.append(Problem(r, name_col("pct_of_library"), "warning", "pct_of_library is a percent from 0 to 100"))
            else:
                pct_sum[grp] = pct_sum.get(grp, 0.0) + v
        else:
            pct_missing[grp] = pct_missing.get(grp, 0) + 1
        dm = _cell(sheet, r, c["damage"])
        if dm and normalise_damage(dm) not in DAMAGE_CHOICES:
            out.append(Problem(r, name_col("damage"), "warning", "damage is on or off (not '%s')" % dm))
    for grp, total in sorted(pct_sum.items()):
        label = "the library '%s'" % grp if grp else "the library"
        if abs(total - 100.0) > PCT_TOLERANCE:
            out.append(Problem(None, name_col("pct_of_library"), "warning",
                               "the proportions of %s add up to %s%%, not 100%% (+- %s)" % (label, _fmt_number(total), _fmt_number(PCT_TOLERANCE))))
        elif pct_missing.get(grp):
            out.append(Problem(None, name_col("pct_of_library"), "warning",
                               "%d row%s of %s have no proportion" % (pct_missing[grp], "" if pct_missing[grp] == 1 else "s", label)))
    if rows and not any_accession:
        out.append(Problem(None, name_col("accessions"), "warning",
                           "no row has a reference accession, so no manifest is written; grading then needs the NT accession index"))
    if rows and not checked and note_unchecked:
        out.append(Problem(None, None, "warning",
                           "the taxa were not checked against the NCBI taxonomy (it is not loaded): names and taxids are written as typed"))
    return out


def _conflict(a: Tuple[str, str], b: Tuple[str, str]) -> bool:
    """True when two (taxid, lower-case name) pairs name different taxa."""
    if a[0] and b[0]:
        return a[0] != b[0]
    if not a[0] and not b[0]:
        return a[1] != b[1]
    return False


def error_count(problems: Sequence[Problem]) -> int:
    return sum(1 for p in problems if p.severity == "error")


# ------------------------------------------------------------------------------------------------ files

def manifest_rows(sheet: Sheet) -> Tuple[List[Tuple[str, str, str]], List[str]]:
    """``(accession, scientific name, taxid)`` per accession in table order, and a note for each accession that two taxa claim.

    A repeated accession of the same taxon is written once. A row with no taxon is skipped.
    """
    c = {n: column_of(sheet.columns, n) for n in COLUMNS}
    rows: List[Tuple[str, str, str]] = []
    owner: Dict[str, Tuple[str, str, int]] = {}
    conflicts: List[str] = []
    for r in content_rows(sheet):
        name, taxid = _cell(sheet, r, c["scientific_name"]), _cell(sheet, r, c["taxid"])
        if not name and not taxid:
            continue
        for acc in split_accessions(_cell(sheet, r, c["accessions"])):
            if not ACCESSION_RE.match(acc):
                continue
            k = _acc_key(acc)
            if k in owner:
                if _conflict((owner[k][1], owner[k][0].lower()), (taxid, name.lower())):
                    conflicts.append("accession %s is listed for two taxa (rows %d and %d)" % (acc, owner[k][2] + 1, r + 1))
                continue
            owner[k] = (name, taxid, r)
            rows.append((acc, name, taxid))
    return rows, conflicts


def manifest_text(sheet: Sheet) -> str:
    """The manifest as the engine reads it: header ``accession,spp,taxid``, one row per accession."""
    rows, conflicts = manifest_rows(sheet)
    if conflicts:
        raise SimTableError("the manifest cannot be written: " + "; ".join(conflicts))
    if not rows:
        raise SimTableError("no row has a taxon and a reference accession, so there is nothing to write to the manifest")
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(MANIFEST_HEADER)
    for acc, name, taxid in rows:
        w.writerow([acc, name, taxid])
    return buf.getvalue()


def design_text(sheet: Sheet) -> str:
    """The design table as tab-separated text (all columns, standard order)."""
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(list(sheet.columns))
    for r in content_rows(sheet):
        values = [str(v) for v in sheet.rows[r]]
        w.writerow(values + [""] * (len(sheet.columns) - len(values)))
    return buf.getvalue()


def _atomic_write(path: str, text: str) -> str:
    target = os.path.abspath(os.path.expanduser(path))
    folder = os.path.dirname(target)
    if not os.path.isdir(folder):
        raise SimTableError("the folder %s does not exist" % folder)
    tmp = os.path.join(folder, ".%s.saving" % os.path.basename(target))
    try:
        with open(tmp, "w", encoding="utf-8", newline="") as fh:
            fh.write(text)
        os.replace(tmp, target)
    except OSError as exc:
        raise SimTableError("cannot write %s: %s" % (target, exc)) from exc
    finally:
        if os.path.exists(tmp):
            try:
                os.unlink(tmp)
            except OSError:
                pass
    return target


def safe_base(run_name: str) -> str:
    base = re.sub(r"[^A-Za-z0-9._-]+", "_", str(run_name or "").strip()).strip("._-")
    return base or "run"


def default_paths(folder: str, run_name: str = "") -> Tuple[str, str]:
    """``(manifest path, design path)`` for a run in *folder*."""
    base = safe_base(run_name)
    folder = os.path.expanduser(folder)
    return os.path.join(folder, base + MANIFEST_SUFFIX), os.path.join(folder, base + DESIGN_SUFFIX)


def paths_for_manifest(manifest_path: str) -> Tuple[str, str]:
    """``(manifest path, design path)`` for a manifest file name the user typed: the design table is written next to it
    under the same stem (``<stem>_simulation_design.tsv``; a ``_ground_truth_manifest`` ending of the stem is dropped)."""
    manifest_path = os.path.abspath(os.path.expanduser(manifest_path))
    stem = os.path.splitext(os.path.basename(manifest_path))[0]
    if stem.endswith("_ground_truth_manifest") and len(stem) > len("_ground_truth_manifest"):
        stem = stem[:-len("_ground_truth_manifest")]
    return manifest_path, os.path.join(os.path.dirname(manifest_path), safe_base(stem) + DESIGN_SUFFIX)


def write_files(sheet: Sheet, folder: str, run_name: str = "", paths: Optional[Tuple[str, str]] = None) -> Dict[str, Any]:
    """Write the manifest (when any row has an accession) and the design table into *folder*.

    Returns ``{"manifest": path or "", "design": path, "manifest_rows": n}``. The manifest of a table with no accession at
    all is not written (``manifest`` is ``""``). Raises :class:`SimTableError` for a conflicting accession or an unwritable
    folder, before anything is replaced.
    """
    mpath, dpath = paths if paths else default_paths(folder, run_name)
    rows, conflicts = manifest_rows(sheet)
    if conflicts:
        raise SimTableError("the files were not written: " + "; ".join(conflicts))
    mtext = manifest_text(sheet) if rows else ""
    dtext = design_text(sheet)
    written = {"manifest": "", "design": "", "manifest_rows": len(rows)}
    written["design"] = _atomic_write(dpath, dtext)
    if rows:
        written["manifest"] = _atomic_write(mpath, mtext)
    return written


# ------------------------------------------------------------------------------------------------ profile table

def table_to_state(sheet: Sheet, *, folder: str = "", manifest: str = "", design: str = "") -> Dict[str, Any]:
    """The ``[simulation]`` table of the profile: where the files went and every taxon row as ``[simulation.taxa.NNN]``
    (empty cells left out). An empty table gives an empty mapping, or just the chosen folder."""
    rows = content_rows(sheet)
    if not rows:
        return {"folder": folder} if folder else {}
    width = max(3, len(str(len(rows))))
    taxa: Dict[str, Dict[str, str]] = {}
    for n, r in enumerate(rows, start=1):
        values = list(sheet.rows[r]) + [""] * (len(sheet.columns) - len(sheet.rows[r]))
        taxa[str(n).zfill(width)] = {sheet.columns[i]: str(v) for i, v in enumerate(values) if str(v).strip()}
    out: Dict[str, Any] = {}
    for key, value in (("folder", folder), ("manifest", manifest), ("design_table", design)):
        if value:
            out[key] = value
    out["taxa"] = taxa
    return out


def table_from_state(table: Mapping[str, Any]) -> Sheet:
    """The table of a ``[simulation]`` profile table (an empty table when it holds none)."""
    sheet = new_table()
    taxa = table.get("taxa") if isinstance(table, Mapping) else None
    if not isinstance(taxa, Mapping):
        return sheet
    def order(k: str) -> Tuple[int, str]:
        return (int(k), k) if str(k).isdigit() else (10 ** 9, str(k))
    for key in sorted(taxa, key=order):
        row = taxa[key]
        if isinstance(row, Mapping):
            sheet.rows.append([str(row.get(col, "")) for col in sheet.columns])
    sheet.edited = False
    return sheet
