"""Per-column help for the sample metadata sheet (no Qt): what a column means, which values are allowed and whether the
plausibility step reads it.

The meanings come from the metadata schema in :mod:`fillet.batchmeta` (its template descriptions); the allowed values come
from :mod:`fillet.wizard.sheetops`. Which columns feed the plausibility step is stated here, from how
``fillet batch`` builds the per-sample plausibility table (latitude, longitude, age_BP and the three ``eco_*`` columns) and
how it labels and matches fossil records (``site_name``).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

from . import sheetops

FEEDS_YES = "yes"
FEEDS_PARTLY = "partly"
FEEDS_NO = "no"

# Columns the plausibility step reads, with what it does with them.
PLAUSIBILITY_NOTES: Dict[str, Tuple[str, str]] = {
    "latitude": (FEEDS_YES, "Place of the sample. A row needs both latitude and longitude to get its own plausibility table."),
    "longitude": (FEEDS_YES, "Place of the sample. A row needs both latitude and longitude to get its own plausibility table."),
    "age_BP": (FEEDS_YES, "Decides whether fossil records are used (only for samples older than 500 years) and which "
                          "records fit the age. A sample without an age gets modern records only."),
    "eco_precision": (FEEDS_YES, "How far around the place the plausibility search reaches when no radius is given "
                                 "(blank is read as site)."),
    "eco_radius_km": (FEEDS_YES, "Search radius around the place; replaces eco_precision when set."),
    "eco_taxa": (FEEDS_YES, "Which groups of organisms the table covers (blank is read as animals,plants)."),
    "site_name": (FEEDS_PARTLY, "Used to match fossil records to the sample and to label it in the reports; it does not "
                                "move the search area (the coordinates do)."),
}

# Extra explanation and allowed-value text where the schema text is terse.
_EXTRA: Dict[str, Tuple[str, str]] = {
    "library_id": ("Unique id of this sequencing library. Required; a row without one is skipped.", "any text, unique per row"),
    "sample_id": ("The biological sample the library came from; several libraries may share one.", "any text"),
    "latitude": ("Latitude of the sampling place in decimal degrees (WGS84).", "a number from -90 to 90"),
    "longitude": ("Longitude of the sampling place in decimal degrees (WGS84).", "a number from -180 to 180"),
    "age_BP": ("Estimated age in years before present (the column may also be named age_years_bp).",
               "plain years, for example 15000; no unit"),
    "age_uncertainty": ("Plus or minus years on age_BP. Kept for the reports.", "a number of years, 0 or more"),
    "site_name": ("Site or locality name.", "any text"),
    "context": ("Stratigraphic or sampling context, for example Layer 3A.", "any text"),
    "country": ("Country of the site (the column may also be named site_country).", "any text"),
    "region": ("Region, province or state of the site.", "any text"),
    "notes": ("Free-text notes. They are carried to the reports and change nothing in the analysis.", "any text"),
    "group": ("Analysis group label used when results of several runs are combined.", "any text"),
    "merged_sample": ("Name of the merged group this library belongs to; libraries with the same name are analysed together.",
                      "any text; blank means not merged"),
    "batch_id": ("Sequencing batch identifier, used to group libraries and their controls.", "any text"),
    "include": ("Whether the run uses this row.", "TRUE or FALSE; blank means TRUE"),
    "is_control": ("Marks a control library (blank or negative control).", "TRUE or FALSE"),
    "eco_precision": ("How well the coordinates are known.", "precise, site, local or region; blank means site"),
    "eco_radius_km": ("Exact search radius in km. Replaces eco_precision.", "a number of km, 0 or more"),
    "eco_taxa": ("Comma-separated groups of organisms the plausibility table covers.",
                 "for example animals,plants; blank means animals,plants"),
    "r1_path": ("Path to the R1 reads (FASTQ, optionally gzipped). Required unless bam_path is given.", "a file path"),
    "r2_path": ("Path to the R2 reads; leave blank for single-end libraries.", "a file path"),
    "bam_path": ("Path to a BAM file as the input instead of FASTQ.", "a file path"),
    "platform": ("Sequencer model; decides adapters and poly-G trimming. Required.", ""),
}


@dataclass(frozen=True)
class ColumnHelp:
    name: str                 # the name as written in the sheet
    canonical: str            # the Fillet column it stands for ("" for a column Fillet does not read)
    meaning: str
    allowed: str
    feeds: str                # FEEDS_YES, FEEDS_PARTLY or FEEDS_NO
    plausibility: str         # what the plausibility step does with it ("" when it does not read it)

    @property
    def feeds_plausibility(self) -> bool:
        return self.feeds in (FEEDS_YES, FEEDS_PARTLY)

    @property
    def known(self) -> bool:
        return bool(self.canonical)


def _description(canon: str) -> str:
    from fillet import batchmeta
    return str(batchmeta._TEMPLATE_DESCRIPTIONS.get(canon, ""))


def allowed_text(canon: str) -> str:
    """Allowed values of a column as one phrase ('' when anything goes)."""
    choices = sheetops.column_choices(canon)
    if choices:
        return ", ".join(choices)
    if canon in sheetops.BOOL_COLUMNS:
        return "TRUE or FALSE"
    return ""


def column_help(name: str) -> ColumnHelp:
    canon = sheetops.canonical(name)
    if not canon:
        return ColumnHelp(name, "", "This is not a Fillet column: it is kept in the sheet and its exports, but the run does not read it.",
                          "any text", FEEDS_NO, "")
    meaning, allowed = _EXTRA.get(canon, ("", ""))
    if not meaning:
        meaning = _description(canon) or canon
    if not allowed:
        allowed = allowed_text(canon) or ("a file path" if canon in sheetops.PATH_COLUMNS else
                                          "a number" if canon in sheetops.NUMBER_COLUMNS else "any text")
    feeds, note = PLAUSIBILITY_NOTES.get(canon, (FEEDS_NO, ""))
    return ColumnHelp(name, canon, meaning, allowed, feeds, note)


def tooltip_text(name: str) -> str:
    """Plain header tooltip: name, meaning, allowed values and whether plausibility reads the column."""
    h = column_help(name)
    lines = ["%s%s" % (name, (" (read as %s)" % h.canonical) if h.canonical and h.canonical != name else ""), h.meaning,
             "Allowed: %s" % h.allowed]
    if h.feeds == FEEDS_YES:
        lines.append("Feeds plausibility: %s" % h.plausibility)
    elif h.feeds == FEEDS_PARTLY:
        lines.append("Partly used by plausibility: %s" % h.plausibility)
    else:
        lines.append("Not read by the plausibility step.")
    return "\n".join(lines)


def plausibility_columns() -> List[str]:
    """Fillet columns the plausibility step reads (fully or partly), in the order of the metadata template."""
    return [h for h in sheetops.template_headers() if h in PLAUSIBILITY_NOTES]


def feeds_plausibility(name: str) -> bool:
    return column_help(name).feeds_plausibility


# ------------------------------------------------------------------------------- plausibility input summary

@dataclass
class InputSummary:
    n_rows: int = 0               # libraries the run would load
    n_with_coordinates: int = 0   # usable latitude and longitude
    n_missing: int = 0            # loaded rows without usable coordinates
    n_with_age: int = 0           # located rows with an age
    n_palaeo: int = 0             # located rows older than the fossil-layer threshold
    n_sites: int = 0
    problems: Tuple[str, ...] = ()
    missing_rows: Tuple[int, ...] = ()      # sheet rows (0-based) of loaded libraries without usable coordinates
    no_age_rows: Tuple[int, ...] = ()       # sheet rows that have coordinates but no usable age

    def text(self) -> str:
        if self.n_rows == 0:
            return "No libraries yet: add rows with a latitude, longitude and age to give each sample its own plausibility table."
        base = "%d of %d librar%s with usable coordinates (%d site%s); %d with an age" % (
            self.n_with_coordinates, self.n_rows, "y" if self.n_rows == 1 else "ies", self.n_sites,
            "" if self.n_sites == 1 else "s", self.n_with_age)
        if self.n_palaeo:
            base += ", %d older than 500 years (fossil records apply)" % self.n_palaeo
        if self.n_missing:
            base += "; %d without usable coordinates fall back to the run-wide table" % self.n_missing
        return base + "."


def summarise_inputs(sheet: object) -> InputSummary:
    """Count the rows of *sheet* that give the plausibility step a place and an age (see ``sheetedit.site_points``)."""
    from . import metasites, sheetedit
    columns = getattr(sheet, "columns", None)
    if not columns:
        return InputSummary()
    rows = sheetops.loaded_row_map(sheet)                             # type: ignore[arg-type]
    points = sheetedit.site_points(sheet, include_without_coordinates=True)       # type: ignore[arg-type]
    d = metasites.derive(points)
    missing, no_age = [], []
    for r, p in zip(rows, points):                                    # one point per loaded row, in the same order
        if p.lat is None or p.lon is None:
            missing.append(r)
        elif p.age_years is None:
            no_age.append(r)
    located = len(d.markers)
    return InputSummary(n_rows=len(rows), n_with_coordinates=located, n_missing=max(0, len(rows) - located),
                        n_with_age=d.n_with_age, n_palaeo=d.n_palaeo, n_sites=d.n_sites, problems=tuple(d.problems[:20]),
                        missing_rows=tuple(missing), no_age_rows=tuple(no_age))


def mark(name: str) -> str:
    """Header text for a column that feeds plausibility (a diamond in front)."""
    return "◆ %s" % name if feeds_plausibility(name) else name
