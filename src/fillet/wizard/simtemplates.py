"""Templates and quick checks for the two simulation files a simulated-data run reads.

Everything here is derived from the engine's own readers, so a file made from a template loads through them:

* the ground-truth manifest (``--simulation-ground-truth-manifest``) is read by
  :func:`fillet.simulation.load_ground_truth_manifest`: a CSV or TSV with a header row, one accession column, and a taxid column
  and/or a species-name column (header names matched case-insensitively against aliases). It has no comment syntax, so the
  explanation of a template goes in a README next to it;
* the simulation metadata (``--simulation-metadata``) is read by :func:`fillet.simulation.parse_simulation_metadata_file`: ``key<TAB>value``
  lines, ``#`` comment lines and blank lines skipped, every key optional. The template explains itself in comments;
* the simulation design table is the Simulation step's own table (:mod:`fillet.wizard.simtable`).

No Qt in this module.
"""
from __future__ import annotations

import csv
import io
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from . import simmeta as sm
from . import simtable as st

MANIFEST = "manifest"
METADATA = "metadata"
DESIGN = "design"
KINDS = (MANIFEST, METADATA, DESIGN)

MANIFEST_TEMPLATE_NAME = "ground_truth_manifest_TEMPLATE.csv"
METADATA_TEMPLATE_NAME = "simulation_metadata_TEMPLATE.tsv"
DESIGN_TEMPLATE_NAME = "simulation_design_TEMPLATE.tsv"
DEFAULT_NAMES = {MANIFEST: MANIFEST_TEMPLATE_NAME, METADATA: METADATA_TEMPLATE_NAME, DESIGN: DESIGN_TEMPLATE_NAME}
FILE_FILTERS = {MANIFEST: "Manifest (*.csv *.tsv);;All files (*)", METADATA: "Simulation metadata (*.tsv *.txt);;All files (*)",
                DESIGN: "Design table (*.tsv *.csv);;All files (*)"}
TITLES = {MANIFEST: "Ground-truth manifest", METADATA: "Simulation metadata", DESIGN: "Simulation design table"}

#: well-known mitochondrial genomes (real accessions and NCBI taxids), shown as example rows to replace
EXAMPLE_MANIFEST_ROWS: Tuple[Tuple[str, str, str], ...] = (
    ("NC_007596.2", "Mammuthus primigenius", "37349"),
    ("NC_003427.1", "Ursus arctos", "9644"),
)

#: example values for the metadata template (uncommented lines); the rest of the keys are listed as comments
EXAMPLE_METADATA: Dict[str, str] = {
    "sim_tool": "gargammel",
    "read_layout": "paired",
    "read_length": "75",
    "frag_length_dist": "lognormal",
    "damage_model": "Briggs-Johnson",
    "sim_age_bp": "10000",
}


# ------------------------------------------------------------------------------------------------ the manifest

def manifest_template_text(delimiter: str = ",") -> str:
    """The manifest template: the header the wizard itself writes (``accession,spp,taxid``) and two example rows."""
    buf = io.StringIO()
    w = csv.writer(buf, delimiter=delimiter, lineterminator="\n")
    w.writerow(st.MANIFEST_HEADER)
    for row in EXAMPLE_MANIFEST_ROWS:
        w.writerow(row)
    return buf.getvalue()


def manifest_readme_text(file_name: str = MANIFEST_TEMPLATE_NAME) -> str:
    return "\n".join([
        "Ground-truth manifest: what to put in %s" % file_name,
        "",
        "What it is. The list that tells Fillet which organism each simulated read really came from, so it can grade its calls.",
        "Used with: --simulation-ground-truth-manifest <file>   (or the box on the Samples step of the launch wizard).",
        "",
        "Format. A CSV or a TSV (tab-separated) file with a header row (the delimiter is taken from the extension; a .csv file whose",
        "header line contains a tab is read as TSV). No comment lines: every line is a header or a data row.",
        "",
        "Columns (header names are matched ignoring upper/lower case):",
        "  accession  REQUIRED. The reference accession the reads were simulated from, as it appears in the read names",
        "             (with or without .version). Accepted header names: %s." % ", ".join(sorted(_aliases("accession"))),
        "  taxid      OPTIONAL if a species column is present. The NCBI taxid of the true organism.",
        "             Accepted header names: %s." % ", ".join(sorted(_aliases("taxid"))),
        "  spp        OPTIONAL if a taxid column is present. The true scientific name.",
        "             Accepted header names: %s." % ", ".join(sorted(_aliases("species"))),
        "  You need an accession column and at least one of taxid / species. Each row needs an accession and a taxid or a name.",
        "  Only one column may match each role (two columns that both mean 'accession' is an error).",
        "",
        "Rules. One row per accession. An accession listed twice with different taxids is reported (the later row is used).",
        "The NT accession index is tried first; this manifest resolves the accessions the index does not. A taxid is used when the",
        "taxonomy knows it; with only a name (or a deleted taxid), the name is looked up in the taxonomy.",
        "Extra columns are ignored.",
        "",
        "The two rows in the template are real examples (mammoth and brown bear mitochondrial genomes). Replace or delete them.",
        "The wizard can also build this file for you: the Simulation step has a table that writes it.",
        "",
    ])


def _aliases(role: str) -> frozenset:
    from fillet import simulation as sim
    return {"accession": sim._MANIFEST_ACCESSION_ALIASES, "taxid": sim._MANIFEST_TAXID_ALIASES,
            "species": sim._MANIFEST_SPECIES_ALIASES}[role]


# ------------------------------------------------------------------------------------------------ the metadata

def metadata_template_text() -> str:
    """The metadata template: ``key<TAB>value`` lines the reader accepts, with every known key described in comments."""
    lines = [
        "# Simulation metadata (read with --simulation-metadata). Descriptive only: it never changes a score.",
        "# Format: one key<TAB>value pair per line (a TAB between them). Lines starting with # and blank lines are ignored.",
        "# Every key is OPTIONAL. Keys Fillet knows get a label in the report; any other key is kept and shown as typed.",
        "# The uncommented lines below are examples: change them, or delete them and uncomment the keys you want.",
        "",
    ]
    for f in sm.FIELDS:
        note = "%s. %s" % (f.label, f.help) if f.help else f.label
        if f.hint:
            note += " (%s)" % f.hint
        if f.key in sm.FIELD_BY_KEY and f.choices:
            # some choices contain commas themselves, so the list is separated by semicolons
            note += " Choices (type one exactly as written, separated here by semicolons): %s." % "; ".join(f.choices)
        lines.append("# %s" % note)
        if f.key in EXAMPLE_METADATA:
            lines.append("%s\t%s" % (f.key, EXAMPLE_METADATA[f.key]))
        else:
            lines.append("#%s\t" % f.key)
    return "\n".join(lines) + "\n"


# ------------------------------------------------------------------------------------------------ the design table

def design_template_text() -> str:
    """The Simulation step's own table with its example row (what *Load file* reads)."""
    sheet = st.new_table()
    sheet.rows.append(st.example_row())
    return st.design_text(sheet)


# ------------------------------------------------------------------------------------------------ writing

def template_text(kind: str, path: str = "") -> str:
    suffix = Path(path).suffix.lower()
    if kind == MANIFEST:
        return manifest_template_text("\t" if suffix in (".tsv", ".tab") else ",")
    if kind == METADATA:
        return metadata_template_text()
    if kind == DESIGN:
        return design_template_text()
    raise ValueError("unknown template kind %r" % kind)


def write_template(kind: str, path: str) -> Dict[str, str]:
    """Write the template of *kind* to *path* (and, for the manifest, ``README_<name>.txt`` beside it).

    Returns ``{"file": path, "readme": path or ""}``. Raises :class:`fillet.wizard.simtable.SimTableError` for an unwritable place.
    """
    target = st._atomic_write(path, template_text(kind, path))
    readme = ""
    if kind == MANIFEST:
        stem = Path(target).stem
        readme = st._atomic_write(os.path.join(os.path.dirname(target), "README_%s.txt" % stem), manifest_readme_text(os.path.basename(target)))
    return {"file": target, "readme": readme}


# ------------------------------------------------------------------------------------------------ checking a picked file

@dataclass
class FileCheck:
    ok: bool
    message: str
    missing: List[str] = field(default_factory=list)         # the columns the file lacks (names the template provides)

    @property
    def offers_template(self) -> bool:
        return not self.ok


def _header_of(path: str) -> List[str]:
    p = Path(path)
    with open(p, "r", encoding="utf-8-sig", errors="replace") as fh:
        first = fh.readline().rstrip("\r\n")
    delim = "\t" if p.suffix.lower() in (".tsv", ".tab") or "\t" in first else ","
    return [h.strip() for h in first.split(delim)]


def check_manifest_file(path: str) -> FileCheck:
    """Run the engine's own loader on a manifest the user picked and say what is wrong in plain words."""
    from fillet import simulation as sim
    path = os.path.expanduser(str(path or "").strip())
    if not path:
        return FileCheck(True, "")
    if not os.path.isfile(path):
        return FileCheck(False, "The manifest file does not exist yet. Use the template button to start one.")
    try:
        man = sim.load_ground_truth_manifest(path)
    except (ValueError, OSError) as exc:
        text = str(exc)
        missing: List[str] = []
        try:
            header = [h.lower() for h in _header_of(path)]
        except OSError:
            header = []
        has_acc = any(h in sim._MANIFEST_ACCESSION_ALIASES for h in header)
        has_tax = any(h in sim._MANIFEST_TAXID_ALIASES for h in header)
        has_name = any(h in sim._MANIFEST_SPECIES_ALIASES for h in header)
        if header and not has_acc:
            missing.append("accession")
        if header and not (has_tax or has_name):
            missing.append("taxid or spp (species name)")
        if missing:
            return FileCheck(False, "This manifest is missing: %s. Needed: an accession column and a taxid and/or species-name column. "
                                    "Header found: %s. Use the template button for the exact format." % (", ".join(missing), ", ".join(header) or "(none)"),
                             missing)
        return FileCheck(False, "%s Use the template button for the exact format." % text.split(": ", 1)[-1].strip())
    note = "%d accession(s) read" % len(man.accessions)
    if man.conflicts:
        return FileCheck(True, "%s; %d accession(s) listed with conflicting truth (the later row is used)." % (note, len(man.conflicts)))
    return FileCheck(True, note + ".")


def check_metadata_file(path: str) -> FileCheck:
    """Run the engine's own reader on a simulation-metadata file the user picked."""
    from fillet import simulation as sim
    path = os.path.expanduser(str(path or "").strip())
    if not path:
        return FileCheck(True, "")
    if not os.path.isfile(path):
        return FileCheck(False, "The metadata file does not exist yet. Use the template button to start one.")
    try:
        data = sim.parse_simulation_metadata_file(path)
    except (ValueError, OSError) as exc:
        return FileCheck(False, "%s Each line needs a key, a TAB, then the value. Use the template button for the exact format." %
                         str(exc).split(": ", 1)[-1].strip(), ["key<TAB>value lines"])
    known = sum(1 for k in data if k in sim.SIMULATION_METADATA_FIELDS)
    return FileCheck(True, "%d key(s) read, %d with a report label." % (len(data), known))


def check_file(kind: str, path: str) -> FileCheck:
    return check_manifest_file(path) if kind == MANIFEST else check_metadata_file(path)


# ------------------------------------------------------------------------------------------------ format help

def format_help_markdown() -> str:
    """The format help of the two files (used by the Format help buttons and written into the Simulation help page)."""
    acc = ", ".join(sorted(_aliases("accession")))
    tax = ", ".join(sorted(_aliases("taxid")))
    spp = ", ".join(sorted(_aliases("species")))
    return "\n".join([
        "## Ground-truth manifest (`--simulation-ground-truth-manifest`)",
        "",
        "**Purpose.** Says which organism each simulated read came from, so the run can grade its calls.",
        "",
        "**Format.** CSV or TSV with a header row; no comment lines. Header names are matched ignoring case.",
        "",
        "| Column | Required | Meaning | Accepted header names |",
        "| --- | --- | --- | --- |",
        "| accession | yes | the reference accession the reads were simulated from (with or without .version) | %s |" % acc,
        "| taxid | one of taxid / species | the NCBI taxid of the true organism | %s |" % tax,
        "| spp | one of taxid / species | the true scientific name | %s |" % spp,
        "",
        "**Resolving.** Each accession is looked up in the NT accession index first; the manifest resolves the accessions the "
        "index does not. A manifest taxid is used when the taxonomy knows it (a merged taxid becomes the current one); with no "
        "taxid, or a deleted one, the species name is looked up in the taxonomy. An accession listed twice with different truth "
        "is reported and the later row is used.",
        "",
        "**Check the simulation** reads the table, resolves every accession and can preview the read names of a reads file.",
        "",
        "## Simulation metadata (`--simulation-metadata`)",
        "",
        "**Purpose.** Records how the reads were made. Descriptive only: it never changes a score.",
        "",
        "**Format.** One `key<TAB>value` pair per line; lines starting with `#` and blank lines are ignored. Every key is optional; "
        "unknown keys are kept and shown as typed. Known keys: %s." % ", ".join("`%s`" % k for k in sm.FIELD_KEYS),
        "",
        "## Templates and the table editor",
        "",
        "The template buttons write a ready-to-edit file with example rows (the manifest template also gets a README that explains the "
        "columns). The Simulation step's table can build both files from scratch: add the taxa and accessions, then Write files.",
    ])


def format_help_html() -> str:
    """The format help as simple HTML (a dialog needs no markdown renderer)."""
    import html
    out: List[str] = []
    table: List[str] = []
    for line in format_help_markdown().splitlines():
        if line.startswith("|"):
            cells = [c.strip() for c in line.strip("|").split("|")]
            if set("".join(cells)) <= set("- "):
                continue
            tag = "th" if not table else "td"
            table.append("<tr>%s</tr>" % "".join("<%s>%s</%s>" % (tag, _inline(c), tag) for c in cells))
            continue
        if table:
            out.append("<table border='1' cellspacing='0' cellpadding='4'>%s</table>" % "".join(table))
            table = []
        if line.startswith("## "):
            out.append("<h3>%s</h3>" % html.escape(line[3:]))
        elif line.strip():
            out.append("<p>%s</p>" % _inline(line))
    if table:
        out.append("<table border='1' cellspacing='0' cellpadding='4'>%s</table>" % "".join(table))
    return "\n".join(out)


def _inline(text: str) -> str:
    import html
    import re
    t = html.escape(text)
    t = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", t)
    t = re.sub(r"`(.+?)`", r"<code>\1</code>", t)
    return t
