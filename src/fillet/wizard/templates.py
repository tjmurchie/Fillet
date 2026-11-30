"""Template files for the wizard's tables (no Qt): one registry, one writer, one checker.

A template is an empty table with the real column names of a file a run reads, optionally with one example row, plus an
optional text file that explains every column. The wizard writes it, the user fills it in with a spreadsheet program and
loads it back; :func:`check_filled` tells the user, in plain words, whether the file is something a run can read.

Templates: ``metadata`` (the batch sheet; variants Essential, Ecology and Full), ``fossil`` (the fossil table),
``plausible-taxa``, ``never-implausible``, ``captive-prone`` (the researcher lists) and ``regional-taxa`` (a regional
table). The first line of every file is the header, so a spreadsheet program shows the column names at once.

A file is never overwritten: :func:`unique_path` adds ``_1``, ``_2`` ... before the extension.
"""
from __future__ import annotations

import csv
import io
import os
import re
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from . import fossiltable as ft
from . import sheetedit, sheetops

#: marks the example row in the notes column; the checker warns when a loaded file still has it
EXAMPLE_MARK = "Example row"
EXAMPLE_LIBRARY = "Example-Lib1"                 # the library id of the metadata example row (the Essential sheet has no notes column)
EXAMPLE_TEXT = EXAMPLE_MARK + ": replace it or delete it before use."
FILL_IN_TEXT = "Fill it in with a spreadsheet program, save it as a tab-separated file, then use Load a filled template."
README_SUFFIX = "_columns.txt"
TEXT_SUFFIXES = (".tsv", ".txt", ".tab")
VERY_LARGE_BYTES = 50 * 1024 * 1024


class TemplateError(ValueError):
    """The template could not be written (unknown template, unwritable place)."""


# ---------------------------------------------------------------------------------------------- the registry

@dataclass(frozen=True)
class Template:
    """What one template is: its id, the option it fills, its variants and how its file reads."""

    id: str
    title: str                                   # "Metadata sheet"
    option_id: str                               # the profile option the filled file is used for
    file_name: str                               # default file name
    summary: str                                 # one sentence for the README and the tooltips
    live_hint: str                               # "Or fill it in live in this window" text for this page
    variants: Tuple[str, ...] = ("",)
    expected_any: Tuple[str, ...] = ()           # a loaded file needs at least one of these columns
    columns: Callable[[str], List[str]] = field(default=lambda variant: [], repr=False)
    example: Callable[[str], List[str]] = field(default=lambda variant: [], repr=False)
    help: Callable[[str], List[Tuple[str, str, str]]] = field(default=lambda variant: [], repr=False)
    notes: Tuple[str, ...] = ()

    def default_variant(self) -> str:
        return self.variants[0]


def _norm(name: str) -> str:
    return str(name).strip().lower().replace(" ", "_").replace("-", "_")


# ---- metadata

def _meta_columns(variant: str) -> List[str]:
    return sheetedit.template_columns(variant or "Essential")


def _meta_example(variant: str) -> List[str]:
    from fillet import batchmeta
    row = dict(batchmeta._TEMPLATE_EXAMPLE)
    row.update({"library_id": EXAMPLE_LIBRARY, "sample_id": "Example-1", "site_name": "Example site", "notes": EXAMPLE_TEXT})
    return [row.get(c, "") for c in _meta_columns(variant)]


_META_REQUIRED = {"library_id": "required", "platform": "required", "r1_path": "required (or bam_path)", "bam_path": "optional"}


def _meta_help(variant: str) -> List[Tuple[str, str, str]]:
    from fillet import batchmeta
    out = []
    for col in _meta_columns(variant):
        out.append((col, batchmeta._TEMPLATE_DESCRIPTIONS.get(col, "Free text."), _META_REQUIRED.get(col, "optional")))
    return out


# ---- fossil

_FOSSIL_HELP = {
    "taxon": ("The organism found: a scientific name or an NCBI taxid. A family or genus supports every taxon below it.", "required"),
    "taxname": ("The scientific name of the taxon, for the person reading the file. A run ignores it.", "optional"),
    "rank": ("The rank of the taxon (species, genus, family ...). A run ignores it.", "optional"),
    "scope": ("Site (a site or the whole run) or Sample (chosen samples). A run ignores it.", "optional"),
    "applies_to": ("The sample the row was made for when the scope is Sample. A run ignores it.", "optional"),
    "site_name": ("The site the record belongs to; it must equal the site_name of the samples it should support. Blank or * means every sample.", "optional"),
    "age_min_bp": ("Older age bound of the record in years before present. Blank means no bound.", "optional"),
    "age_max_bp": ("Younger age bound of the record in years before present. Blank means no bound.", "optional"),
    "evidence_type": ("Kind of evidence: bone, macrofossil, archaeozoological, palaeontological, palynological or excavation record.", "optional"),
    "source": ("Where the record comes from, for example a report or paper.", "optional"),
    "notes": ("Free notes. They do not change how the record is used.", "optional"),
}


def _fossil_example(variant: str) -> List[str]:
    row = ft.example_row()
    row[list(ft.STANDARD_COLUMNS).index("notes")] = EXAMPLE_TEXT + " A genus or family supports every species below it."
    return row


# ---- researcher lists and the regional table

_LISTS: Dict[str, Tuple[Tuple[str, ...], List[str], List[Tuple[str, str, str]]]] = {
    "plausible-taxa": (
        ("name", "plausible_from_ka_BP", "notes"),
        ["Zea mays", "1.5", EXAMPLE_TEXT],
        [("name", "Scientific name of a taxon you know is plausible at your site. The taxon and everything below it count as plausible.", "required"),
         ("plausible_from_ka_BP", "Blank: plausible at any age. A number: plausible only in samples no older than that many thousand years before present (1.5 means 1500 years).", "optional"),
         ("notes", "Free notes. They do not change how the row is used.", "optional")]),
    "never-implausible": (
        ("name", "reason", "class", "notes"),
        ["Canis lupus familiaris", "domesticate", "domesticate", EXAMPLE_TEXT],
        [("name", "Scientific name of a taxon that should never be judged implausible for the site. The taxon and everything below it are covered.", "required"),
         ("reason", "Why the taxon is on the list, for example domesticate, crop, commensal or human.", "optional"),
         ("class", "domesticate, crop, introduced or wild_or_human. The first three also cap fossil support to neutral; wild_or_human keeps it. Blank: taken from the reason.", "optional"),
         ("notes", "Free notes. They do not change how the row is used.", "optional")]),
    "captive-prone": (
        ("taxon", "rank", "reason", "note"),
        ["Ginkgo", "genus", "ornamental", EXAMPLE_TEXT],
        [("taxon", "Scientific name of a taxon whose modern records mostly come from zoos, gardens or plantings. The taxon and everything below it are covered.", "required"),
         ("rank", "The rank of the taxon (species, genus, family ...). For the reader; a run ignores it.", "optional"),
         ("reason", "Why the taxon is on the list, for example zoo, botanic garden, ornamental or forestry. Every entry needs a reason.", "required"),
         ("note", "Free notes. They do not change how the row is used.", "optional")]),
    "regional-taxa": (
        ("name", "taxid", "weight", "plausibility_category", "plausibility_source", "kingdom", "phylum", "region", "period", "notes"),
        ["Bison bison", "9901", "1.25", "extant_in_region", "gbif", "Animalia", "Chordata", "", "", EXAMPLE_TEXT],
        [("name", "Scientific name of the taxon. A classified taxon is matched to its row by taxid when there is one, else by name.", "required (or taxid)"),
         ("taxid", "NCBI taxonomy id (a whole number).", "optional"),
         ("weight", "Score multiplier for hits of this taxon, raised to the regional prior weight setting. Above 1 favours the taxon, below 1 down-weights it; a number of 0 or more.", "recommended"),
         ("plausibility_category", "How the taxon fits the site, for example extant_in_region, fossil_native or implausible_decoy_congener. A name starting with implausible marks a taxon that does not belong.", "recommended"),
         ("plausibility_source", "Where the evidence came from, for example gbif or palaeo.", "optional"),
         ("kingdom", "Kingdom of the taxon. It stops a name shared by unrelated organisms from matching.", "optional"),
         ("phylum", "Phylum of the taxon. Used when the kingdom is blank.", "optional"),
         ("region", "Region the evidence covers.", "optional"),
         ("period", "Period the evidence covers.", "optional"),
         ("notes", "Free notes. They do not change how the row is used.", "optional")]),
}


def _list_columns(tid: str) -> Callable[[str], List[str]]:
    return lambda variant: list(_LISTS[tid][0])


def _list_example(tid: str) -> Callable[[str], List[str]]:
    return lambda variant: list(_LISTS[tid][1])


def _list_help(tid: str) -> Callable[[str], List[Tuple[str, str, str]]]:
    return lambda variant: list(_LISTS[tid][2])


_REPLACES = ("A file you give here replaces the list that comes with Fillet; it does not add to it. Keep the rows of the "
             "bundled list you still want.")

TEMPLATES: Dict[str, Template] = {
    "metadata": Template(
        "metadata", "Metadata sheet", "metadata", "batch_metadata_template.tsv",
        "The batch sheet: one row per sequencing library with its files, sample type, age and place.",
        "Or fill it in live in this window with the table below.",
        variants=sheetedit.TEMPLATE_KINDS, expected_any=("library_id",),
        columns=_meta_columns, example=_meta_example, help=_meta_help,
        notes=("Essential has the columns nearly every run needs, Ecology adds age, site and coordinates for the plausibility "
               "check, and Full has every column Fillet reads.",
               "Latitude and longitude are decimal degrees; age_BP is in years before present.")),
    "fossil": Template(
        "fossil", "Fossil table", "fossil-table", "fossil_table_template.tsv",
        "Fossil and excavation records of taxa known from your site; they support the same taxa in the plausibility check.",
        "Or add the records live in this window with the taxon box and the table below.",
        expected_any=ft.TAXON_COLUMNS, columns=lambda v: list(ft.STANDARD_COLUMNS), example=_fossil_example,
        help=lambda v: [(c, _FOSSIL_HELP[c][0], _FOSSIL_HELP[c][1]) for c in ft.STANDARD_COLUMNS],
        notes=("A record applies to every sample whose site_name equals the record's site_name and, when the sample has an age, "
               "whose age lies between the two bounds.",)),
    "plausible-taxa": Template(
        "plausible-taxa", "Plausible taxa", "plausible-taxa", "plausible_taxa_template.tsv",
        "Taxa you know are plausible at your site, optionally only from a certain age on.",
        "Or point this setting at a file you already have.",
        expected_any=("name", "taxon", "taxid"), columns=_list_columns("plausible-taxa"),
        example=_list_example("plausible-taxa"), help=_list_help("plausible-taxa"),
        notes=("One row per taxon.", "A reviewed plausibility sheet written by an earlier run can be used here as it is.")),
    "never-implausible": Template(
        "never-implausible", "Never-implausible taxa", "never-implausible", "never_implausible_template.tsv",
        "Taxa that must never be judged implausible for the site, such as humans, domesticates and contaminants of the run.",
        "Or point this setting at a file you already have.",
        expected_any=("name",), columns=_list_columns("never-implausible"),
        example=_list_example("never-implausible"), help=_list_help("never-implausible"), notes=(_REPLACES,)),
    "captive-prone": Template(
        "captive-prone", "Captive and cultivated taxa", "captive-prone", "captive_prone_template.tsv",
        "Taxa whose modern records mostly come from zoos, gardens and plantings, so a record count alone is weak evidence.",
        "Or point this setting at a file you already have.",
        expected_any=("taxon", "name"), columns=_list_columns("captive-prone"),
        example=_list_example("captive-prone"), help=_list_help("captive-prone"), notes=(_REPLACES,)),
    "regional-taxa": Template(
        "regional-taxa", "Regional taxa table", "regional-taxa", "regional_taxa_template.tsv",
        "A table of taxa with a weight for the whole batch; the plausibility step reads it instead of building one per sample.",
        "Or build a table for your site with Set up a site and register it.",
        expected_any=("taxid", "tax_id", "scientific_name", "name", "taxon"), columns=_list_columns("regional-taxa"),
        example=_list_example("regional-taxa"), help=_list_help("regional-taxa"),
        notes=("A table built by Fillet has more columns; any column you do not need can be left out.",)),
}

#: the profile option of every template, for the pages
OPTION_TEMPLATES: Dict[str, str] = {t.option_id: t.id for t in TEMPLATES.values()}
#: the override files of the Plausibility page, in the order shown
OVERRIDE_IDS: Tuple[str, ...] = ("plausible-taxa", "never-implausible", "captive-prone", "regional-taxa")


def get(template_id: str) -> Template:
    try:
        return TEMPLATES[template_id]
    except KeyError:
        raise TemplateError("unknown template %r" % template_id) from None


def all_templates() -> List[Template]:
    return list(TEMPLATES.values())


def template_for_option(option_id: str) -> Optional[Template]:
    tid = OPTION_TEMPLATES.get(option_id)
    return TEMPLATES[tid] if tid else None


# ---------------------------------------------------------------------------------------------- writing

def default_folder(profile_path: Optional[str] = None, remembered: Optional[str] = None, documents: Optional[str] = None) -> str:
    """Where a template goes by default: the folder of the run's profile, else a folder the user chose before, else the
    Documents folder, else the home folder. A folder that does not exist is skipped."""
    candidates = []
    if profile_path:
        candidates.append(os.path.dirname(os.path.abspath(os.path.expanduser(profile_path))))
    candidates += [remembered or "", documents if documents is not None else os.path.join(os.path.expanduser("~"), "Documents"),
                   os.path.expanduser("~")]
    for c in candidates:
        if c and os.path.isdir(os.path.expanduser(c)):
            return os.path.abspath(os.path.expanduser(c))
    return os.getcwd()


def unique_path(path: str) -> str:
    """*path* when nothing is there, else the first of ``name_1.ext``, ``name_2.ext`` ... that is free."""
    target = os.path.abspath(os.path.expanduser(path))
    if not os.path.lexists(target):
        return target
    base, ext = os.path.splitext(target)
    n = 1
    while os.path.lexists("%s_%d%s" % (base, n, ext)):
        n += 1
    return "%s_%d%s" % (base, n, ext)


def readme_path_for(path: str) -> str:
    """The name of the column guide that belongs to a template file (``<name>_columns.txt``)."""
    base, _ext = os.path.splitext(path)
    return base + README_SUFFIX


def _as_tsv_name(path: str) -> str:
    target = os.path.abspath(os.path.expanduser(path))
    base, ext = os.path.splitext(target)
    return target if ext.lower() in TEXT_SUFFIXES else (base if ext.lower() in (".csv", ".xlsx", ".xls") else target) + ".tsv"


def _create(path: str, text: str) -> str:
    """Write *text* to the first free name derived from *path* (never replaces a file); returns the name used."""
    target = unique_path(path)
    for _ in range(1000):
        try:
            with open(target, "x", encoding="utf-8", newline="") as fh:
                fh.write(text)
            return target
        except FileExistsError:
            target = unique_path(target)
        except OSError as exc:
            raise TemplateError("cannot write %s: %s" % (target, exc)) from exc
    raise TemplateError("cannot find a free file name near %s" % path)


def render(template_id: str, variant: str = "", with_example: bool = True) -> str:
    """The text of the template file: the header line, then the example row when asked."""
    tpl = get(template_id)
    variant = variant or tpl.default_variant()
    if variant not in tpl.variants:
        raise TemplateError("unknown variant %r of the %s template" % (variant, tpl.title.lower()))
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    writer.writerow(tpl.columns(variant))
    if with_example:
        writer.writerow(tpl.example(variant))
    return buf.getvalue()


def readme_text(template_id: str, variant: str = "") -> str:
    """The column guide: what the file is for, how to fill it in and what every column means."""
    tpl = get(template_id)
    variant = variant or tpl.default_variant()
    lines = ["%s template" % tpl.title, "", tpl.summary, "", "How to fill it in",
             "  1. Open the file in a spreadsheet program (the first line holds the column names).",
             "  2. Add one row per entry and delete the example row if there is one.",
             "  3. Save it as a tab-separated text file (TSV).",
             "  4. In the wizard, use Load a filled template to check it and use it.", ""]
    for note in tpl.notes:
        lines.append(note)
    if tpl.notes:
        lines.append("")
    lines.append("Columns")
    width = max(len(name) for name, _t, _r in tpl.help(variant))
    for name, text, need in tpl.help(variant):
        lines.append("  %s  (%s)" % (name.ljust(width), need))
        lines.append("      %s" % text)
    return "\n".join(lines) + "\n"


def write(template_id: str, path: str, variant: str = "", with_example: bool = True, readme: bool = False) -> str:
    """Write the template to *path* (tab-separated; a name that is taken gets ``_1``, ``_2`` ...) and return the final path.

    With *readme* a column guide is written next to it (never over an existing file); it is named after the template file, so
    :func:`readme_path_for` on the result gives its path unless that name was taken (then it has a ``_1`` suffix too).
    """
    text = render(template_id, variant, with_example)
    final = _create(_as_tsv_name(path), text)
    if readme:
        _create(readme_path_for(final), readme_text(template_id, variant))
    return final


def write_in_folder(template_id: str, folder: str, variant: str = "", with_example: bool = True, readme: bool = False,
                    file_name: str = "") -> str:
    """:func:`write` into *folder* under the template's default file name (or *file_name*)."""
    if not os.path.isdir(os.path.expanduser(folder)):
        raise TemplateError("the folder %s does not exist" % folder)
    return write(template_id, os.path.join(os.path.expanduser(folder), file_name or get(template_id).file_name), variant,
                 with_example, readme)


# ---------------------------------------------------------------------------------------------- checking a filled file

@dataclass
class CheckResult:
    """The outcome of looking at a filled file: errors stop it from being used, warnings and notes do not."""

    path: str
    errors: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)
    columns: List[str] = field(default_factory=list)
    rows: int = 0
    large: bool = False
    has_example: bool = False

    @property
    def ok(self) -> bool:
        return not self.errors

    def text(self) -> str:
        """A short plain-language summary."""
        if self.errors:
            return " ".join(self.errors)
        out = ["%d row%s read." % (self.rows, "" if self.rows == 1 else "s")]
        out += self.warnings + self.notes
        return " ".join(out)


def _size_note(path: str) -> Tuple[str, bool]:
    try:
        from . import bigtable
        plan = bigtable.plan_load(bigtable.stat_file(path))
        return (plan.message if plan.warn else ""), bool(plan.warn)
    except Exception:                                    # noqa: BLE001 - only an optional size hint
        try:
            big = os.path.getsize(path) > VERY_LARGE_BYTES
        except OSError:
            big = False
        return ("This is a large file; opening it may take a while." if big else ""), big


def _first_line(path: str) -> str:
    with open(path, encoding="utf-8-sig") as fh:
        for line in fh:
            if line.strip() and not line.lstrip().startswith("#"):
                return line.rstrip("\r\n")
    return ""


def _friendly(exc: BaseException) -> str:
    text = str(exc).strip() or type(exc).__name__
    return text if text.endswith((".", "?")) else text + "."


def check_filled(template_id: str, path: str, variant: str = "") -> CheckResult:
    """Look at a filled template: it exists, has the expected header and is read by the run's own reader.

    Large files only get the header check and a size note; a very large file is not read in full.
    """
    tpl = get(template_id)
    real = os.path.abspath(os.path.expanduser(path or ""))
    res = CheckResult(path=real)
    if not path or not os.path.isfile(real):
        res.errors.append("The file %s does not exist." % (path or "(none chosen)"))
        return res
    lower = real.lower()
    excel = lower.endswith((".xlsx", ".xlsm", ".xls"))
    if not excel:
        try:
            first = _first_line(real)
        except (OSError, UnicodeDecodeError) as exc:
            res.errors.append("The file cannot be read: %s" % _friendly(exc))
            return res
        if not first:
            res.errors.append("The file is empty. It needs a first line with the column names.")
            return res
        delim = "," if lower.endswith(".csv") else "\t"
        if "\t" not in first and ("," in first or ";" in first) and not lower.endswith(".csv"):
            res.errors.append("The first line has no tab. Save the file as tab-separated text (TSV) from your spreadsheet program.")
            return res
        res.columns = [c.strip() for c in first.split(delim)]
        have = {_norm(c) for c in res.columns}
        # a fossil table may also be a plain list with one taxon per line, so it has no header to check
        if template_id != "fossil" and not have & {_norm(c) for c in tpl.expected_any}:
            res.errors.append("The first line has none of the expected columns (%s). Check that the first line holds the column names."
                              % ", ".join(tpl.expected_any))
            return res
        if template_id == "metadata":
            canon = {sheetops.canonical(c) for c in res.columns}
            missing = [c for c in ("platform",) if c not in canon]
            if "r1_path" not in canon and "bam_path" not in canon:
                missing.append("r1_path")
            if missing:
                res.warnings.append("Columns a run needs are missing: %s." % ", ".join(missing))
    note, big = _size_note(real) if not excel else ("", False)
    res.large = big
    if note:
        res.notes.append(note)
    try:
        if big and os.path.getsize(real) > VERY_LARGE_BYTES:
            return res                                    # not read in full: the header was checked
    except OSError:
        pass
    try:
        _read_with_the_run(template_id, real, res)
    except Exception as exc:                              # noqa: BLE001 - every loader reports a bad file in its own way
        res.errors.append(_friendly(exc))
    return res


def _example_in(rows: Sequence[Sequence[str]]) -> bool:
    for row in rows:
        for cell in row:
            text = str(cell).strip()
            if text.lower().startswith(EXAMPLE_MARK.lower()) or text == EXAMPLE_LIBRARY:
                return True
    return False


def _read_with_the_run(template_id: str, path: str, res: CheckResult) -> None:
    if template_id == "metadata":
        from fillet.batchmeta import load_batch_metadata
        from .emit import read_sheet
        sheet = read_sheet(path)
        res.columns = list(sheet.columns)
        res.rows = len(sheet.rows)
        res.has_example = _example_in(sheet.rows)
        if res.rows == 0:
            res.errors.append("The file has a header but no rows yet. Add one row per library.")
            return
        load_batch_metadata(path)
    elif template_id == "fossil":
        from fillet import io as fio
        sheet = ft.read_table(path)
        res.columns = list(sheet.columns)
        res.rows = len(sheet.rows)
        res.has_example = _example_in(sheet.rows)
        records = fio.read_fossil_table_structured(path)
        if not records:
            res.errors.append("The file has no fossil records yet. Add one row per taxon.")
    elif template_id == "plausible-taxa":
        from fillet import palaeo_geo
        taxa = palaeo_geo.load_plausible_taxa(path)
        res.rows = len(taxa)
        res.has_example = _example_in(_data_rows(path))
    elif template_id == "never-implausible":
        from fillet import palaeo_geo
        classes = palaeo_geo.load_never_classes(path)
        palaeo_geo.load_name_list(path)
        res.rows = len(classes)
        res.has_example = _example_in(_data_rows(path))
    elif template_id == "captive-prone":
        from fillet import palaeo_geo
        res.rows = len(palaeo_geo.load_captive_prone(path))
        res.has_example = _example_in(_data_rows(path))
    elif template_id == "regional-taxa":
        from fillet import io as fio
        rows = _data_rows(path) if not path.lower().endswith((".xlsx", ".xls")) else []
        table = fio.read_regional_taxa(path)
        res.rows = len(rows) if rows else len(table)
        res.has_example = _example_in(rows)
        if not table:
            res.errors.append("The file has no taxa yet. Add one row per taxon.")
        elif res.columns and "weight" not in {_norm(c) for c in res.columns}:
            res.warnings.append("There is no weight column, so a taxon of this table gets no score change.")
    if res.has_example:
        res.warnings.append("The example row is still in the file; a run would use it. Delete it unless it is a real entry.")
    if template_id in ("never-implausible", "captive-prone") and res.rows:
        res.notes.append("This list replaces the one that comes with Fillet.")


def _data_rows(path: str) -> List[List[str]]:
    out: List[List[str]] = []
    with open(path, encoding="utf-8-sig", newline="") as fh:
        lines = [ln for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
    delim = "," if path.lower().endswith(".csv") else "\t"
    for row in csv.reader(lines[1:], delimiter=delim):
        out.append(row)
    return out
