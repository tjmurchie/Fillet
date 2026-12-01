"""Fossil table for the wizard (no Qt): row model, reading and writing, checks and an offline taxon lookup.

What a run reads (``fillet.io.read_fossil_table_structured``): a TSV, CSV or XLSX file, or a plain text list with one
taxid or name per line. Columns, matched in lower case: ``taxon`` (else ``taxid``, ``tax_id``, ``name``,
``scientific_name``: the first one that is filled in is the row's taxon), ``site_name``, ``age_min_bp`` (older bound),
``age_max_bp`` (younger bound), ``evidence_type``, ``source`` and ``notes``. Any other column is ignored by the run, so
this module keeps its own helper columns in the file: ``taxname``, ``rank``, ``scope`` and ``applies_to``.

A taxon (a taxid or a name) supports every classified taxon below it, so a row for a family or genus covers its species.
The run has no per-sample scope: a record applies to every sample whose site name equals ``site_name`` (blank or ``*``:
every sample) and, when the sample has an age, whose age lies between the two bounds. A *sample* row is therefore written
as the sample's site name plus the sample's own age as both bounds, one row per sample; ``applies_to`` records which
sample the row was made for.

The table is a :class:`fillet.wizard.emit.Sheet`, so the spreadsheet editing of the Samples page works on it unchanged.
"""
from __future__ import annotations

import os
import re
from bisect import bisect_left
from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Mapping, NamedTuple, Optional, Sequence, Tuple

from . import sheetedit, sheetops
from .emit import Sheet, SheetError, read_sheet

# ------------------------------------------------------------------------------------------------ format

#: header written for a new table; the run reads taxon, site_name, the two ages, evidence_type, source and notes
STANDARD_COLUMNS: Tuple[str, ...] = ("taxon", "taxname", "rank", "scope", "applies_to", "site_name", "age_min_bp", "age_max_bp",
                                     "evidence_type", "source", "notes")
#: columns the run does not read; they are kept in the file for the editor
HELPER_COLUMNS: Tuple[str, ...] = ("taxname", "rank", "scope", "applies_to")
#: columns the run reads, in the order it prefers them for the taxon
TAXON_COLUMNS: Tuple[str, ...] = ("taxon", "taxid", "tax_id", "name", "scientific_name")
READ_COLUMNS: Tuple[str, ...] = TAXON_COLUMNS + ("site_name", "age_min_bp", "age_max_bp", "evidence_type", "source", "notes")
SCOPE_SITE, SCOPE_SAMPLE = "Site", "Sample"
SCOPES: Tuple[str, ...] = (SCOPE_SITE, SCOPE_SAMPLE)
EVIDENCE_TYPES: Tuple[str, ...] = ("bone", "macrofossil", "archaeozoological", "palaeontological", "palynological", "excavation record")
TABLE_SUFFIXES = (".tsv", ".csv", ".tab", ".xlsx", ".xls", ".txt")
LARGE_FILE_BYTES = 5 * 1024 * 1024
LARGE_ROW_COUNT = 5000

#: ranks a taxon can be given, from species up to order (what an excavation record usually names)
LOOKUP_RANKS: Tuple[str, ...] = ("subspecies", "species", "species group", "species subgroup", "subgenus", "genus", "subtribe", "tribe",
                                 "subfamily", "family", "superfamily", "infraorder", "suborder", "order")
#: ranks above order are accepted but flagged: they would support most of a kingdom
BROAD_RANKS: Tuple[str, ...] = ("superorder", "subclass", "class", "superclass", "subphylum", "phylum", "superphylum", "kingdom",
                                "superkingdom", "domain", "clade", "no rank")
KNOWN_RANKS = frozenset(LOOKUP_RANKS + BROAD_RANKS + ("forma", "varietas", "strain", "isolate", "serotype", "biotype", "pathogroup",
                                                    "forma specialis", "genotype", "morph", "cohort", "subcohort", "parvorder",
                                                    "section", "subsection", "series", "subseries", "infraclass"))


def norm(name: str) -> str:
    """The run's column normalisation for this table: strip and lower case."""
    return str(name).strip().lower()


def column_of(columns: Sequence[str], name: str) -> Optional[int]:
    """Index of the column the run reads as *name* (the last one when it is repeated), else None."""
    found = None
    for i, c in enumerate(columns):
        if norm(c) == name:
            found = i
    return found


def _cell(sheet: Sheet, row: int, col: Optional[int]) -> str:
    if col is None:
        return ""
    values = sheet.rows[row]
    return values[col].strip() if col < len(values) else ""


def taxon_of_row(sheet: Sheet, row: int) -> str:
    """The taxon the run would take from *row* (taxon, taxid, tax_id, name or scientific_name: the first that is filled in)."""
    for name in TAXON_COLUMNS:
        text = _cell(sheet, row, column_of(sheet.columns, name))
        if text:
            return text
    return ""


def ensure_column(sheet: Sheet, name: str) -> int:
    """Index of column *name*, appended (and the rows padded) when the table has none."""
    idx = column_of(sheet.columns, name)
    if idx is not None:
        return idx
    sheet.columns.append(name)
    for values in sheet.rows:
        values.extend([""] * (len(sheet.columns) - len(values)))
    sheet.edited = True
    return len(sheet.columns) - 1


def new_table(columns: Sequence[str] = STANDARD_COLUMNS) -> Sheet:
    """An empty, editable table (nothing is written to disk)."""
    return Sheet(columns=list(columns), rows=[], edited=True, source=None)


def example_row() -> List[str]:
    """The row a template shows (the genus Bison, NCBI taxid 9900), written with the standard columns."""
    values = {"taxon": "9900", "taxname": "Bison", "rank": "genus", "scope": SCOPE_SITE, "applies_to": "", "site_name": "Example site",
              "age_min_bp": "", "age_max_bp": "", "evidence_type": "bone", "source": "Excavation report (example)",
              "notes": "Example row: replace it or delete it. A genus or family supports every species below it."}
    return [values[c] for c in STANDARD_COLUMNS]


def template_sheet() -> Sheet:
    """The empty template: the standard header and one example row."""
    return Sheet(columns=list(STANDARD_COLUMNS), rows=[example_row()], edited=True, source=None)


# ------------------------------------------------------------------------------------------------ files

def read_table(path: str) -> Sheet:
    """Read a fossil file as a table: TSV, CSV or XLSX with a header, or a plain list (one taxid or name per line).

    A file whose first line is not a header the run knows is read as a plain list and gets a ``taxon`` column. Raises
    :class:`SheetError` for an unreadable or empty file.
    """
    real = os.path.expanduser(path)
    lower = real.lower()
    if not lower.endswith((".xlsx", ".xlsm")):
        try:
            with open(real, encoding="utf-8-sig") as fh:
                first = ""
                for line in fh:
                    if line.strip():
                        first = line.rstrip("\n").rstrip("\r")
                        break
        except OSError as exc:
            raise SheetError("cannot read %s: %s" % (real, exc)) from exc
        delim = "," if lower.endswith(".csv") else "\t"
        header = {norm(c) for c in first.split(delim)}
        if not header & set(READ_COLUMNS):
            return _read_plain_list(real)
    sheet = read_sheet(real)
    if not {norm(c) for c in sheet.columns} & set(TAXON_COLUMNS):
        raise SheetError("%s has no taxon column: add a column named taxon, taxid, name or scientific_name" % real)
    for row in sheet.rows:
        row.extend([""] * (len(sheet.columns) - len(row)))
    return sheet


def run_reader_mismatch(path: str, sheet: Sheet) -> str:
    """Text describing a difference between the table shown and what the run reads from *path*, or "" when they agree.

    The run chooses how to read a fossil file by its suffix (a table for .tsv, .csv, .tab, .xlsx and .xls, a plain list
    for anything else), while the table view looks at the content, so a file can look right here and be read differently.
    """
    try:
        from fillet.io import read_fossil_table_structured
        n_run = len(read_fossil_table_structured(os.path.expanduser(path)))
    except Exception as exc:  # unreadable by the run's reader: say so
        return "the run could not read this file (%s)" % exc
    cols = [norm(c) for c in sheet.columns]
    idx = [cols.index(c) for c in ("taxon", "taxid", "tax_id", "name", "scientific_name") if c in cols]
    n_shown = 0
    for row in sheet.rows:
        for i in idx:
            val = row[i].strip() if i < len(row) else ""
            if val:
                if not val.startswith("#"):
                    n_shown += 1
                break
    if n_run == n_shown:
        return ""
    return ("the run would read %d record%s from this file, not the %d shown (its suffix decides how it is read: "
            ".tsv, .csv, .tab, .xlsx and .xls are read as tables, other suffixes as plain lists)"
            % (n_run, "" if n_run == 1 else "s", n_shown))


def _read_plain_list(path: str) -> Sheet:
    rows: List[List[str]] = []
    try:
        with open(path, encoding="utf-8-sig") as fh:
            for line in fh:
                text = line.strip()
                if text and not text.startswith("#"):
                    rows.append([text])
    except OSError as exc:
        raise SheetError("cannot read %s: %s" % (path, exc)) from exc
    if not rows:
        raise SheetError("%s is empty" % path)
    return Sheet(columns=["taxon"], rows=rows, edited=False, source=os.path.abspath(path))


def save_table(sheet: Sheet, path: str) -> str:
    """Write *sheet* to *path* (TSV, CSV or XLSX by extension; TSV for anything else) and return the absolute path.

    A TSV or CSV written here reads back to the same columns and rows. Raises :class:`SheetError` for an unwritable place.
    """
    target = os.path.abspath(os.path.expanduser(path))
    if not target.lower().endswith((".tsv", ".csv", ".xlsx", ".xlsm")):
        target += ".tsv"
    return sheetedit.save_sheet(sheet, target)


def write_template(path: str) -> str:
    """Write an empty template (the standard header and one example row) to *path*; returns the absolute path."""
    return save_table(template_sheet(), path)


def size_warning(path: str, rows: Optional[int] = None) -> str:
    """A sentence when the file is large enough that editing it here will be slow (empty text otherwise)."""
    try:
        size = os.path.getsize(os.path.expanduser(path))
    except OSError:
        size = 0
    if size >= LARGE_FILE_BYTES or (rows is not None and rows >= LARGE_ROW_COUNT):
        return ("This is a large fossil table (%s). It can be used as it is, but editing it here may be slow; "
                "edit it in a spreadsheet program instead." % (("%d rows" % rows) if rows is not None else "%.1f MB" % (size / 1048576.0)))
    return ""


# ------------------------------------------------------------------------------------------------ sites and samples

@dataclass
class SiteInfo:
    """One site of the sample sheet: its name, the libraries at it and their ages (years before present)."""

    name: str
    samples: List[str] = field(default_factory=list)
    ages: Dict[str, Optional[float]] = field(default_factory=dict)


def sites_from_sheet(sheet: Optional[Sheet]) -> List[SiteInfo]:
    """The sites of the metadata sheet (column ``site_name``) with the libraries the run loads at each, in sheet order."""
    out: Dict[str, SiteInfo] = {}
    if sheet is None or not sheet.columns:
        return []
    for r in sheetops.loaded_row_map(sheet):
        site = sheetops.cell(sheet, r, "site_name")
        sample = sheetops.cell(sheet, r, "library_id")
        if not site or not sample:
            continue
        info = out.setdefault(site, SiteInfo(site))
        info.samples.append(sample)
        age, note = sheetedit.parse_age(sheetops.cell(sheet, r, "age_BP"))
        info.ages[sample] = age if age is not None and not note else None
    return list(out.values())


def _number_text(value: float) -> str:
    return ("%d" % value) if float(value).is_integer() else ("%g" % value)


class Entry(NamedTuple):
    """What to add: a taxon (taxid and name when known; free text goes in ``name`` with an empty ``taxid``) and its context."""

    taxid: str = ""
    name: str = ""
    rank: str = ""
    evidence_type: str = ""
    source: str = ""
    notes: str = ""


def add_rows(sheet: Sheet, entry: Entry, *, scope: str = SCOPE_SITE, site: str = "", samples: Sequence[SiteInfo] = (),
             sample_ids: Sequence[str] = (), ages: Optional[Mapping[str, Optional[float]]] = None,
             age_min: str = "", age_max: str = "") -> List[int]:
    """Add the rows for *entry* to *sheet* (creating helper columns as needed) and return the new row numbers.

    Site scope: one row; ``site_name`` is *site* (blank: every site). Sample scope: one row per id in *sample_ids*, each
    with that sample's site (looked up in *samples*) and, when its age is known (*ages*), the age as both bounds.
    """
    if not (entry.taxid or entry.name):
        raise ValueError("a taxon is needed")
    taxid_cols = [c for c in ("taxon", "taxid", "tax_id") if column_of(sheet.columns, c) is not None]
    name_cols = [c for c in ("taxon", "name", "scientific_name") if column_of(sheet.columns, c) is not None]
    if entry.taxid:
        id_col = ensure_column(sheet, taxid_cols[0] if taxid_cols else "taxon")
    else:
        id_col = ensure_column(sheet, name_cols[0] if name_cols else "taxon")
    cols = {c: ensure_column(sheet, c) for c in ("taxname", "rank", "scope", "applies_to", "site_name", "age_min_bp", "age_max_bp",
                                                 "evidence_type", "source", "notes")}
    site_of = {s: info.name for info in samples for s in info.samples}
    ids = list(sample_ids) if scope == SCOPE_SAMPLE else [""]
    added: List[int] = []
    for sid in ids:
        values = [""] * len(sheet.columns)
        values[id_col] = entry.taxid or entry.name
        if entry.taxid or entry.name:
            values[cols["taxname"]] = entry.name if entry.taxid else ""
        values[cols["rank"]] = entry.rank
        values[cols["scope"]] = scope
        values[cols["evidence_type"]] = entry.evidence_type
        values[cols["source"]] = entry.source
        values[cols["notes"]] = entry.notes
        if scope == SCOPE_SAMPLE:
            values[cols["applies_to"]] = sid
            values[cols["site_name"]] = site_of.get(sid, "")
            age = (ages or {}).get(sid)
            if age is not None:
                values[cols["age_min_bp"]] = values[cols["age_max_bp"]] = _number_text(age)
        else:
            values[cols["site_name"]] = site
            values[cols["age_min_bp"]] = age_min
            values[cols["age_max_bp"]] = age_max
        sheet.rows.append(values)
        added.append(len(sheet.rows) - 1)
    if added:
        sheet.edited = True
    return added


# ------------------------------------------------------------------------------------------------ checks

class Problem(NamedTuple):
    row: Optional[int]          # None: the whole table
    column: Optional[str]       # column name (as in the table) or None
    severity: str               # "error" or "warning"
    text: str


_NUMBER = re.compile(r"^[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$")


def _number(text: str) -> Optional[float]:
    return float(text) if _NUMBER.match(text.strip()) else None


def validate(sheet: Sheet, *, sites: Sequence[SiteInfo] = (), index: Optional["TaxonIndex"] = None) -> List[Problem]:
    """Problems that stop a row doing what the author means, in plain language.

    Errors: no taxon column; a row with content but no taxon (the run skips it); a Sample row without a sample or without a
    site (it would apply to every site); a scope other than Site or Sample; an age that is not a number. Warnings: a repeated
    row; a rank this module does not know; a rank above order; a site name no sample has; an older bound younger than the younger
    bound; a taxon the loaded taxonomy does not know.
    """
    out: List[Problem] = []
    if not sheet.columns:
        return out
    if not {norm(c) for c in sheet.columns} & set(TAXON_COLUMNS):
        out.append(Problem(None, None, "error", "the table has no taxon column (taxon, taxid, name or scientific_name)"))
        return out
    site_names = {s.name for s in sites}
    sample_site = {sid: s.name for s in sites for sid in s.samples}
    c_rank, c_scope = column_of(sheet.columns, "rank"), column_of(sheet.columns, "scope")
    c_apply, c_site = column_of(sheet.columns, "applies_to"), column_of(sheet.columns, "site_name")
    c_min, c_max = column_of(sheet.columns, "age_min_bp"), column_of(sheet.columns, "age_max_bp")

    def name_of(c: Optional[int]) -> Optional[str]:
        return sheet.columns[c] if c is not None else None

    seen: Dict[Tuple[str, ...], int] = {}
    taxon_col_name = next((sheet.columns[column_of(sheet.columns, n)] for n in TAXON_COLUMNS if column_of(sheet.columns, n) is not None), None)
    for r, values in enumerate(sheet.rows):
        if not any(str(v).strip() for v in values):
            continue
        taxon = taxon_of_row(sheet, r)
        if not taxon:
            out.append(Problem(r, taxon_col_name, "error", "this row has no taxon: the run skips it"))
            continue
        rank = _cell(sheet, r, c_rank).lower()
        if rank and rank not in KNOWN_RANKS:
            out.append(Problem(r, name_of(c_rank), "warning", "'%s' is not a rank Fillet knows (use species, genus, family, order ...)" % rank))
        elif rank in BROAD_RANKS:
            out.append(Problem(r, name_of(c_rank), "warning", "a rank above order supports a very large part of the tree"))
        scope = _cell(sheet, r, c_scope)
        site = _cell(sheet, r, c_site)
        if scope and scope.lower() not in {s.lower() for s in SCOPES}:
            out.append(Problem(r, name_of(c_scope), "error", "scope must be Site or Sample"))
        if scope.lower() == SCOPE_SAMPLE.lower():
            sample = _cell(sheet, r, c_apply)
            if not sample:
                out.append(Problem(r, name_of(c_apply), "error", "a Sample row needs the sample it applies to"))
            if not site:
                out.append(Problem(r, name_of(c_site), "error", "a Sample row needs the site of that sample; without it the row applies to every site"))
            elif sample and sites and sample_site.get(sample) not in (None, site):
                out.append(Problem(r, name_of(c_site), "warning", "sample %s is at site '%s' in the sample sheet" % (sample, sample_site[sample])))
        if site and site != "*" and sites and site not in site_names:
            out.append(Problem(r, name_of(c_site), "warning", "no sample in the sample sheet is at site '%s': this row matches no sample" % site))
        lo = hi = None
        for c, label in ((c_min, "older bound (age_min_bp)"), (c_max, "younger bound (age_max_bp)")):
            text = _cell(sheet, r, c)
            if text:
                value = _number(text)
                if value is None:
                    out.append(Problem(r, name_of(c), "error", "%s must be a plain number of years before present" % label))
                elif c == c_min:
                    lo = value
                else:
                    hi = value
        if lo is not None and hi is not None and lo < hi:
            out.append(Problem(r, name_of(c_min), "warning", "age_min_bp is the older bound and should not be smaller than age_max_bp"))
        key = (taxon.lower(), site, _cell(sheet, r, c_apply), _cell(sheet, r, c_min), _cell(sheet, r, c_max))
        if key in seen:
            out.append(Problem(r, taxon_col_name, "warning", "repeats row %d (same taxon, site, sample and ages)" % (seen[key] + 1)))
        else:
            seen[key] = r
        if index is not None and index.ready:
            if not index.knows(taxon):
                out.append(Problem(r, taxon_col_name, "warning", "'%s' is not in the loaded NCBI taxonomy" % taxon))
    return out


def summarise(sheet: Sheet) -> str:
    """A one-line description for a status label."""
    rows = [r for r, v in enumerate(sheet.rows) if any(str(x).strip() for x in v)]
    c_site = column_of(sheet.columns, "site_name")
    c_scope = column_of(sheet.columns, "scope")
    sites = {_cell(sheet, r, c_site) for r in rows if _cell(sheet, r, c_site) and _cell(sheet, r, c_site) != "*"}
    whole = sum(1 for r in rows if _cell(sheet, r, c_site) in ("", "*"))
    samples = sum(1 for r in rows if _cell(sheet, r, c_scope).lower() == SCOPE_SAMPLE.lower())
    return "%d record%s: %d for the whole run, %d for %d named site%s, %d made for single samples" % (
        len(rows), "" if len(rows) == 1 else "s", whole, len(rows) - whole, len(sites), "" if len(sites) == 1 else "s", samples)


# ------------------------------------------------------------------------------------------------ taxon lookup

#: frequent excavation names: common name -> (scientific name in the NCBI taxonomy, rank it is expected to have, note).
#: A row is offered only when the loaded taxonomy has that scientific name; the taxid always comes from the taxonomy.
COMMON_NAMES: Dict[str, Tuple[str, str, str]] = {
    "bison": ("Bison", "genus", "bison"),
    "american bison": ("Bison bison", "species", ""),
    "steppe bison": ("Bison priscus", "species", ""),
    "bovid": ("Bovidae", "family", "cattle, bison, sheep, goats, antelope"),
    "bovids": ("Bovidae", "family", "cattle, bison, sheep, goats, antelope"),
    "horse": ("Equus", "genus", "horses, asses and zebras"),
    "mammoth": ("Mammuthus", "genus", "mammoths"),
    "woolly mammoth": ("Mammuthus primigenius", "species", ""),
    "mastodon": ("Mammut americanum", "species", "American mastodon"),
    "jefferson's ground sloth": ("Megalonyx jeffersonii", "species", "Jefferson's ground sloth"),
    "jeffersons ground sloth": ("Megalonyx jeffersonii", "species", "Jefferson's ground sloth"),
    "sloth": ("Folivora", "suborder", "sloths, including the ground sloths"),
    "water snake": ("Nerodia", "genus", "North American water snakes"),
    "water snakes": ("Nerodia", "genus", "North American water snakes"),
    "caribou": ("Rangifer tarandus", "species", "reindeer and caribou"),
    "reindeer": ("Rangifer tarandus", "species", "reindeer and caribou"),
    "deer": ("Cervidae", "family", "deer, elk, moose and caribou"),
    "muskox": ("Ovibos moschatus", "species", ""),
    "saiga": ("Saiga tatarica", "species", ""),
    "camel": ("Camelidae", "family", "camels and llamas"),
    "wolf": ("Canis lupus", "species", "grey wolf"),
    "bear": ("Ursidae", "family", "bears"),
    "brown bear": ("Ursus arctos", "species", ""),
    "lion": ("Panthera leo", "species", ""),
    "sabre-toothed cat": ("Smilodon", "genus", "sabre-toothed cats"),
    "saber-toothed cat": ("Smilodon", "genus", "sabre-toothed cats"),
    "hare": ("Lepus", "genus", "hares"),
    "grass": ("Poaceae", "family", "grasses"),
    "grasses": ("Poaceae", "family", "grasses"),
    "sedge": ("Cyperaceae", "family", "sedges"),
    "sedges": ("Cyperaceae", "family", "sedges"),
    "willow": ("Salix", "genus", "willows"),
    "birch": ("Betula", "genus", "birches"),
    "pine": ("Pinus", "genus", "pines"),
    "spruce": ("Picea", "genus", "spruces"),
    "coho salmon": ("Oncorhynchus kisutch", "species", ""),
    "atlantic salmon": ("Salmo salar", "species", ""),
}


class TaxonHit(NamedTuple):
    taxid: str
    name: str                   # scientific name
    rank: str
    matched: str                # the name that matched (a common name, synonym or the scientific name)
    via: str                    # "scientific", "common name", "synonym" or "built-in"
    lineage: str                # a short path, e.g. "Mammalia > Artiodactyla > Bovidae"

    def label(self) -> str:
        common = self.matched[:1].upper() + self.matched[1:]
        shown = self.name if self.matched.lower() == self.name.lower() else "%s (%s)" % (common, self.name)
        return "%s  [%s, taxid %s]" % (shown, self.rank, self.taxid)


@dataclass
class TaxonomyFiles:
    nodes: str
    names: str

    def key(self) -> Tuple[str, str, float, float]:
        def mtime(p: str) -> float:
            try:
                return os.path.getmtime(p)
            except OSError:
                return 0.0
        return (self.nodes, self.names, mtime(self.nodes), mtime(self.names))


def taxonomy_files(options: Mapping[str, Any], *, use_user_paths: bool = False) -> Optional[TaxonomyFiles]:
    """The NCBI taxonomy files named by the run (options ``nodes`` and ``names``); with *use_user_paths* the user's configured
    taxdb folder fills in whichever is missing.

    Returns None when the files do not exist on disk.
    """
    nodes = str(options.get("nodes") or "")
    names = str(options.get("names") or "")
    if use_user_paths and not (nodes and names):
        try:
            from . import userconfig
            pre = userconfig.prefill_options("batch")
            nodes, names = nodes or pre.get("nodes", ""), names or pre.get("names", "")
        except Exception:                                   # a broken user file must not stop the page
            pass
    nodes, names = os.path.expanduser(nodes), os.path.expanduser(names)
    if nodes and names and os.path.isfile(nodes) and os.path.isfile(names):
        return TaxonomyFiles(nodes, names)
    return None


_CACHE: Dict[Tuple[str, str, float, float], "TaxonIndex"] = {}


class TaxonIndex:
    """Offline name lookup over NCBI ``nodes.dmp`` and ``names.dmp``, loaded once with :func:`fillet.taxonomy.Taxonomy.from_ncbi`.

    Searching is by the start of a scientific name, common name or synonym, for the ranks species to order (and subspecies,
    subgenus ...), plus the built-in common names of :data:`COMMON_NAMES` whose scientific name is in the taxonomy. Use
    :meth:`for_files` to share one loaded index between pages; ``ready`` is False until :meth:`load` has run (it can take a minute
    on the full NCBI files, so call it on a worker).
    """

    def __init__(self, files: Optional[TaxonomyFiles] = None, taxonomy: Any = None) -> None:
        self.files = files
        self.tax: Any = taxonomy
        self._db: Any = None                                            # a taxindex.DbTaxonomy when the index came from the disk cache
        self.ready = False
        self.error = ""
        self._keys: List[str] = []
        self._by_key: Dict[str, List[Tuple[str, str]]] = {}          # key -> [(taxid, via)]
        self._builtin: Dict[str, List[str]] = {}                        # common key -> [taxid]
        if taxonomy is not None:
            self._index()

    @classmethod
    def for_files(cls, files: TaxonomyFiles) -> "TaxonIndex":
        return _CACHE.setdefault(files.key(), cls(files))

    @classmethod
    def from_taxonomy(cls, taxonomy: Any) -> "TaxonIndex":
        return cls(None, taxonomy)

    def load(self) -> "TaxonIndex":
        """Read the taxonomy files and build the index (idempotent). Sets ``error`` instead of raising.

        The wizard's default is the on-disk cache built in a subprocess (:mod:`fillet.wizard.taxindex`: nothing is parsed in this
        process); ``FILLET_TAXINDEX_MODE=inprocess`` (the default under pytest) parses the files here, as before."""
        if self.ready:
            return self
        try:
            if self.tax is None:
                if self.files is None:
                    raise ValueError("no taxonomy files")
                from . import taxindex
                if taxindex.mode() == "process":
                    self._db = taxindex.open_index(self.files.nodes, self.files.names)
                    self.tax = self._db
                    self._index_db()
                    return self
                from fillet.taxonomy import Taxonomy
                self.tax = Taxonomy.from_ncbi(self.files.nodes, self.files.names, load_synonyms=True)
            self._index()
        except Exception as exc:                                # unreadable files: free text still works
            self.error = "the taxonomy could not be read: %s" % exc
            self.ready = False
        return self

    def _index(self) -> None:
        tax = self.tax
        by_key: Dict[str, List[Tuple[str, str]]] = {}
        allowed = set(LOOKUP_RANKS)
        for taxid, t in tax.taxa.items():
            if t.rank in allowed and t.name and t.name != taxid:
                by_key.setdefault(t.name.lower(), []).append((taxid, "scientific"))
        for key, ids in getattr(tax, "_synonym_index", {}).items():
            for taxid in ids:
                t = tax.taxa.get(taxid)
                if t is not None and t.rank in allowed:
                    by_key.setdefault(key, []).append((taxid, "common name"))
        builtin: Dict[str, List[str]] = {}
        for common, (sci, rank, _note) in COMMON_NAMES.items():
            ids = [i for i, via in by_key.get(sci.lower(), []) if via == "scientific"]
            ranked = [i for i in ids if tax.taxa[i].rank == rank]
            ids = ranked or ids
            if ids:
                builtin[common] = ids
                by_key.setdefault(common, [])
        self._by_key = by_key
        self._builtin = builtin
        self._keys = sorted(by_key)
        self.ready = True

    def _index_db(self) -> None:
        """The disk-cached index needs only the built-in common names resolved up front (everything else is queried)."""
        builtin: Dict[str, List[str]] = {}
        for common, (sci, rank, _note) in COMMON_NAMES.items():
            ids = self._db.scientific_ids(sci.lower())
            ranked = [i for i in ids if self._db.rank(i) == rank]
            ids = ranked or ids
            if ids:
                builtin[common] = ids
        self._builtin = builtin
        self.ready = True

    def _scan(self, key: str, budget: int) -> List[Tuple[str, List[Tuple[str, str]], List[str]]]:
        """(name key, [(taxid, via)], built-in taxids) for the name keys that start with *key*, in key order, stopping once
        *budget* entries were seen (a key is always taken whole)."""
        groups: List[Tuple[str, List[Tuple[str, str]], List[str]]] = []
        if self._db is None:
            i = bisect_left(self._keys, key)
            while i < len(self._keys) and self._keys[i].startswith(key) and budget > 0:
                k = self._keys[i]
                i += 1
                budget -= len(self._by_key[k])
                groups.append((k, self._by_key[k], self._builtin.get(k, [])))
            return groups
        by_name: Dict[str, List[Tuple[str, str]]] = {}
        for k, taxid, via in self._db.prefix_entries(key, budget):
            by_name.setdefault(k, []).append((taxid, via))
        for common in self._builtin:
            if common.startswith(key):
                by_name.setdefault(common, [])
        for k in sorted(by_name):
            if budget <= 0:
                break
            budget -= len(by_name[k])
            groups.append((k, by_name[k], self._builtin.get(k, [])))
        return groups

    # ---- queries

    def knows(self, text: str) -> bool:
        """True when *text* is a taxid or a scientific name of the taxonomy (any rank)."""
        text = text.strip()
        if not text or self.tax is None:
            return not text
        if self._db is not None:
            return self._db.knows(text)
        if text.isdigit():
            return self.tax.exists(text)
        try:
            return self.tax.name_to_taxid(text) is not None
        except ValueError:                                  # an ambiguous name is still a known name
            return True

    def lineage_text(self, taxid: str, depth: int = 4) -> str:
        """The last few ranked ancestors (class, order, family, genus), e.g. ``Mammalia > Artiodactyla > Bovidae``."""
        names = [self.tax.name(a) for a in self.tax.lineage(taxid)[:-1]
                 if self.tax.rank(a) in ("class", "order", "suborder", "family", "subfamily", "genus", "phylum", "kingdom")]
        return " > ".join(names[-depth:])

    def info(self, taxid: str) -> Optional[Tuple[str, str]]:
        """(scientific name, rank) of *taxid*, or None."""
        if self.tax is None or not self.tax.exists(taxid):
            return None
        return self.tax.name(taxid), self.tax.rank(taxid)

    def hit(self, taxid: str, matched: str = "", via: str = "scientific") -> TaxonHit:
        name, rank = self.tax.name(taxid), self.tax.rank(taxid)
        return TaxonHit(str(taxid), name, rank, matched or name, via, self.lineage_text(taxid))

    def search(self, text: str, limit: int = 25) -> List[TaxonHit]:
        """Taxa whose scientific name, common name or built-in common name starts with *text* (exact matches first).

        Within each group a built-in common name comes first, then higher ranks before lower ones, then alphabetical order.
        A numeric *text* is a taxid lookup.
        """
        if not self.ready:
            return []
        key = " ".join(text.strip().lower().split())
        if not key:
            return []
        if key.isdigit():
            return [self.hit(key)] if self.tax.exists(key) else []
        found: List[Tuple[int, int, str, str, str, str]] = []
        rank_order = {r: i for i, r in enumerate(reversed(LOOKUP_RANKS))}
        seen: set = set()
        for k, entries, builtin in self._scan(key, max(limit * 40, 400)):
            for taxid, via in entries:
                if (taxid, k) in seen:
                    continue
                seen.add((taxid, k))
                rank = self.tax.rank(taxid)
                found.append((0 if k == key else 1, rank_order.get(rank, 99), k, taxid, via, rank))
            for taxid in builtin:
                if (taxid, k) not in seen:
                    seen.add((taxid, k))
                    found.append((0 if k == key else 1, -1, k, taxid, "built-in", self.tax.rank(taxid)))
        found.sort(key=lambda f: (f[0], f[1], len(f[2]), f[2], f[3]))
        out: List[TaxonHit] = []
        shown: set = set()
        for f in found:                                     # one entry per taxon: its best-matching name
            if f[3] in shown:
                continue
            shown.add(f[3])
            out.append(self.hit(f[3], f[2], f[4]))
            if len(out) >= limit:
                break
        return out

    def resolve(self, text: str) -> Optional[TaxonHit]:
        """The single best exact match for *text* (a taxid, scientific name or common name), or None when absent or ambiguous."""
        hits = [h for h in self.search(text, limit=10) if h.matched.lower() == " ".join(text.strip().lower().split())]
        if text.strip().isdigit():
            return hits[0] if hits else None
        if not hits:
            return None
        if len({h.taxid for h in hits}) == 1:
            return hits[0]
        return None


def entry_from_hit(hit: TaxonHit, *, evidence_type: str = "", source: str = "", notes: str = "") -> Entry:
    """The :class:`Entry` for a lookup hit."""
    return Entry(hit.taxid, hit.name, hit.rank, evidence_type, source, notes)


def entry_from_text(text: str, *, evidence_type: str = "", source: str = "", notes: str = "", rank: str = "",
                    index: Optional[TaxonIndex] = None) -> Tuple[Entry, str]:
    """An :class:`Entry` for typed text: a unique match of *index* when there is one, else the text as it is.

    Returns the entry and a warning ('' when the text was found or an index was not available to ask).
    """
    text = text.strip()
    if index is not None and index.ready:
        hit = index.resolve(text)
        if hit is not None:
            return entry_from_hit(hit, evidence_type=evidence_type, source=source, notes=notes), ""
        return Entry("", text, rank, evidence_type, source, notes), "'%s' was not found in the taxonomy; it is added as typed" % text
    return Entry("", text, rank, evidence_type, source, notes), ""
