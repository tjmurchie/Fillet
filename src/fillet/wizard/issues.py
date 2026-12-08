"""Issue and report model shared by the validation layer, the runner and the terminal wizard.

An :class:`Issue` is one finding: a severity, a stable code, a plain-language message and, where
possible, the wizard page and option (or sheet column) it belongs to. Codes are listed once in
:data:`CODES`; :func:`issue` refuses an unknown code, so the list cannot drift from the checks.

Severity policy: ``error`` means the run would fail or silently do something different from what is
shown (blocks Run, never blocks Save); ``warning`` means valid but likely a mistake or not part of the
validated settings (needs acknowledgement before Run); ``info`` is a fact.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

SEVERITIES = ("error", "warning", "info")
_SEVERITY_RANK = {name: i for i, name in enumerate(SEVERITIES)}

TIER_CHEAP = "cheap"
TIER_MEDIUM = "medium"
TIER_HEAVY = "heavy"
ALL_TIERS = (TIER_CHEAP, TIER_MEDIUM, TIER_HEAVY)
DEFAULT_TIERS = (TIER_CHEAP, TIER_MEDIUM)

PAGES = (
    "welcome", "mode", "samples", "databases", "prepare_dbs", "site", "simulation", "plausibility",
    "key-decisions", "advanced", "compute", "review", "launch",
)

# code -> (default severity, what it means)
CODES: Dict[str, Tuple[str, str]] = {
    # command line and profile
    "ARGV_BUILD_ERROR": ("error", "the settings cannot be turned into a command"),
    "ARGV_PARSE_ERROR": ("error", "the command line is rejected by Fillet's own argument parser"),
    "ARGV_NOTE": ("warning", "a setting was left out of the command"),
    "PROFILE_READ_ONLY": ("warning", "the profile was written by a newer Fillet and is read-only"),
    "PROFILE_NOTE": ("info", "a note made while loading the profile"),
    "PROFILE_WARNING": ("warning", "a problem found while loading the profile"),
    "PROFILE_ERROR": ("error", "a value in the profile cannot be used"),
    "PROFILE_UNKNOWN_KEY": ("warning", "a profile key is not a Fillet setting"),
    "DEFAULTS_CHANGED": ("warning", "the installed default settings differ from the ones the profile was saved with"),
    "RESUME_STATE": ("info", "the output folder already holds results that a resumed run will reuse"),
    # shared argument guards (fillet.preflight_guards)
    "INPUT_REQUIRED": ("error", "a required option is missing"),
    "INPUT_COUNT": ("error", "the input files given do not fit together"),
    "SAMPLE_ID_INVALID": ("error", "a sample id cannot be used as a folder name"),
    "CONFLICT_SHARED_DB_ONLY": ("error", "an option only works with a shared reference database"),
    "PLAUSIBILITY_INPUT_INVALID": ("error", "a plausibility input file or value cannot be read"),
    "PLAUSIBILITY_REGIONAL_NO_TABLE": ("warning", "the regional plausibility mode is selected but no regional table is chosen"),
    "THREADS_PER_SAMPLE_UNWIRED": ("warning", "--threads-per-sample has no effect in batch"),
    "GUARD_ERROR": ("error", "an argument check of the command failed"),
    "GUARD_WARNING": ("warning", "an argument check of the command raised a warning"),
    # options (catalogue rules)
    "OPTION_UNKNOWN": ("error", "an option is not in the catalogue"),
    "OPTION_NOT_FOR_WORKFLOW": ("warning", "an option does not apply to this workflow"),
    "OPTION_TYPE": ("error", "an option has a value of the wrong kind"),
    "OPTION_RANGE": ("error", "a number is outside its allowed range"),
    "OPTION_CHOICE": ("error", "a value is not one of the allowed choices"),
    "OPTION_UNWIRED": ("warning", "an option has no effect in this build"),
    "OPTION_EXPERIMENTAL": ("warning", "an option is experimental"),
    "OPTION_OPT_IN": ("info", "an option is not part of the validated settings"),
    "OPTION_DEPRECATED": ("warning", "an option is set that has been superseded by another setting"),
    "OPTION_RISKY_VALUE": ("warning", "an option is set to a value that is likely to cause false identifications or lost results"),
    "OPTION_DEPENDS": ("warning", "an option has no effect unless another option is set"),
    "OPTION_CONFLICT": ("error", "two options cannot be used together"),
    "OPTION_LIMIT": ("warning", "an option breaks a limit set by another option"),
    "OPTION_REQUIRES": ("error", "an option needs another option"),
    "OPTION_PATH_MISSING": ("error", "a file or folder given for an option does not exist"),
    "OPTION_PATH_KIND": ("error", "a path is a file where a folder is needed, or the reverse"),
    "OPTION_PATH_UNREADABLE": ("error", "a file or folder cannot be read"),
    "THREADS_INVALID": ("error", "the thread setting is not valid"),
    "THREADS_ABOVE_80PCT": ("warning", "more than 80 percent of this computer's CPUs are requested"),
    "UNIQUENESS_INDEX_IS_NT_INDEX": ("error", "--uniqueness-index points at the NT accession index"),
    # config files
    "CONFIG_FILE_UNREADABLE": ("error", "a config file cannot be read"),
    "CONFIG_UNKNOWN_KEY": ("error", "a config key is not a Fillet setting"),
    "CONFIG_BAD_VALUE": ("error", "a config value has the wrong kind"),
    "CONFIG_QUICK_KEY_TRAP": ("warning", "a config value is always overridden by the command-line default"),
    # batch sheet
    "SHEET_MISSING": ("error", "the batch sheet does not exist"),
    "SHEET_UNREADABLE": ("error", "the batch sheet cannot be read"),
    "SHEET_EMPTY": ("error", "the batch sheet has no libraries"),
    "SHEET_ERROR": ("error", "a row of the batch sheet is invalid"),
    "SHEET_BAD_ID": ("error", "a library id cannot be used as a folder name"),
    "SHEET_DUPLICATE_ID": ("error", "two rows have the same library id"),
    "SHEET_NO_INPUT": ("error", "a row has neither reads nor a BAM file"),
    "SHEET_FILE_MISSING": ("error", "a file named in the sheet does not exist"),
    "SHEET_NO_PLATFORM": ("error", "a row has no sequencing platform"),
    "SHEET_PLATFORM_UNKNOWN": ("warning", "a platform name is not one Fillet knows"),
    "SHEET_CONTROL_TYPE": ("error", "a control row has no control type"),
    "SHEET_SAMPLE_TYPE": ("error", "a row has an unknown sample type"),
    "SHEET_UDG": ("error", "a row has an unknown UDG treatment"),
    "SHEET_SKIP_FLAG": ("error", "a skip column holds something other than TRUE or FALSE"),
    "SHEET_STAGE_OVERRIDE": ("error", "a per-library stage override cannot be used"),
    "SHEET_WARNING": ("warning", "a warning raised while checking the sheet"),
    "SHEET_NO_CONTROLS": ("warning", "the batch has no negative controls"),
    "SHEET_UDG_MISSING": ("info", "some libraries do not say whether they were UDG treated"),
    "SHEET_NO_COORDS": ("info", "some libraries have no coordinates"),
    "SHEET_NO_AGE": ("info", "some libraries have no age"),
    "SHEET_AGE_NOT_NUMERIC": ("error", "an age is not a plain number of years before present"),
    "SHEET_LAT_RANGE": ("error", "a latitude is outside -90 to 90"),
    "SHEET_LON_RANGE": ("error", "a longitude is outside -180 to 180"),
    "SHEET_COORD_PARTIAL": ("warning", "a row has only one of latitude and longitude"),
    "SHEET_COORD_NOT_NUMBER": ("warning", "a coordinate is not a number"),
    "SHEET_AGE_RANGE": ("error", "an age is negative"),
    "SHEET_AGE_NOT_NUMBER": ("warning", "an age is not a number"),
    "SHEET_AGE_LARGE": ("warning", "an age is above one million years"),
    "SHEET_DUPLICATE_READS": ("warning", "two rows use the same read file"),
    "SHEET_PER_SAMPLE_PLAUSIBILITY_IDLE": ("info", "per-sample plausibility is on but no row has coordinates"),
    "SHEET_ANCIENT_UDG_FULL": ("warning", "damage mode 'ancient' is set but libraries are fully UDG treated"),
    # reads
    "FASTQ_MISSING": ("error", "a read file does not exist"),
    "FASTQ_NOT_A_FILE": ("error", "a read path is not a file"),
    "FASTQ_UNREADABLE": ("error", "a read file cannot be opened"),
    "FASTQ_EMPTY": ("error", "a read file is empty"),
    "FASTQ_BAD_GZIP": ("error", "a read file is not valid gzip"),
    "FASTQ_GZIP_NAME": ("warning", "a read file is gzip but its name does not end in .gz"),
    "FASTQ_BAD_RECORD": ("error", "the first record of a read file is not valid FASTQ"),
    "FASTQ_SAME_FILE": ("error", "R1 and R2 are the same file"),
    "FASTQ_PAIR_NAMES": ("warning", "the R1 and R2 file names do not look like a pair"),
    "FASTQ_PAIR_READ_IDS": ("warning", "the first reads of R1 and R2 do not have matching names"),
    # databases
    "DB_NODES_MISSING": ("error", "nodes.dmp does not exist"),
    "DB_NAMES_MISSING": ("error", "names.dmp does not exist"),
    "DB_NODES_FORMAT": ("warning", "nodes.dmp does not look like an NCBI taxonomy file"),
    "DB_NAMES_NODES_FOLDER_DIFFER": ("warning", "nodes.dmp and names.dmp are in different folders"),
    "DB_BLAST_DIR_MISSING": ("error", "the NT BLAST folder does not exist"),
    "DB_BLAST_NO_VOLUMES": ("warning", "no NT BLAST volumes were found in the folder"),
    "DB_KRAKEN_MISSING": ("error", "the screening database folder does not exist"),
    "DB_KRAKEN_LAYOUT": ("error", "the screening database folder lacks the files the screener needs"),
    "DB_KRAKEN_SCREENER_MISMATCH": ("error", "the screening database was built for the other screener"),
    "DB_LAST_PREFIX_MISSING": ("error", "no LAST database was found at the prefix"),
    "DB_LAST_PREFIX_INCOMPLETE": ("error", "the LAST database at the prefix is missing files"),
    "DB_DATE_MISMATCH": ("warning", "the taxonomy, NT and screening database dates do not agree"),
    "DB_DATE_FOLDER_DISAGREES": ("warning", "a database folder name and its manifest give different dates"),
    "DB_DATE_UNKNOWN": ("info", "a database date could not be determined"),
    "DB_NT_INDEX_MISSING": ("info", "no NT accession index was found next to the NT folder"),
    "LAST_DB_MEMORY": ("info", "the alignment database is larger than the memory available for caching"),
    "LAST_DB_NETWORK_COLD": ("info", "the alignment database is on a network file system and not in memory"),
    # output, disk, host, tools
    "OUTDIR_IS_FILE": ("error", "the output path is a file"),
    "OUTDIR_PARENT_NOT_WRITABLE": ("error", "the output folder cannot be created or written"),
    "OUTDIR_NONEMPTY_NO_RESUME": ("warning", "the output folder is not empty and resume is off"),
    "OUTDIR_IN_LAUNCH_STATE": ("error", "the output folder is inside the launch state folder"),
    "DISK_LOW": ("warning", "little free disk space where results will be written"),
    "DISK_UNKNOWN": ("info", "free disk space could not be read"),
    "HOST_LOAD_HIGH": ("warning", "this computer is already busy"),
    "HOST_RAM_LOW": ("warning", "this computer has little free memory"),
    "TOOL_MISSING": ("error", "a program the run needs was not found"),
    "TOOL_OPTIONAL_MISSING": ("warning", "an optional program was not found"),
    # heavy tier
    "NT_SNAPSHOT_DATE": ("info", "the NT snapshot date read from the BLAST database"),
    "NT_SNAPSHOT_UNRESOLVED": ("warning", "the NT snapshot date could not be read"),
    "NT_SNAPSHOT_DISAGREES": ("warning", "the NT snapshot date read from the database differs from the folder name or manifest"),
    "VERSIONS_COLLECTED": ("info", "tool versions that will be recorded"),
    "VERSIONS_FAILED": ("warning", "tool versions could not be collected"),
    "CHECK_INTERNAL_ERROR": ("error", "a check itself failed; the result is not trustworthy"),
    # site (plausibility table for one site)
    "SITE_NAME_EMPTY": ("error", "the site has no name"),
    "SITE_MODE": ("error", "the site is neither a point nor a bounding box"),
    "SITE_LAT_RANGE": ("error", "a site latitude is missing or outside -90 to 90"),
    "SITE_LON_RANGE": ("error", "a site longitude is missing or outside -180 to 180"),
    "SITE_RADIUS": ("error", "the site search radius is not above 0"),
    "SITE_PRECISION": ("error", "the site precision is not one Fillet knows"),
    "SITE_BBOX_ORDER": ("error", "the site bounding box is incomplete or its edges are in the wrong order"),
    "SITE_BBOX_ANTIMERIDIAN": ("info", "the site bounding box crosses the 180 degree line"),
    "SITE_AGE_RANGE": ("error", "the site age is not a number of years, 0 or more"),
    "SITE_TAXA_EMPTY": ("error", "no organism group is chosen for the site"),
    "SITE_TAXA_UNKNOWN": ("warning", "an organism group is not one the table builder knows"),
    "SITE_TAXONOMY_PAIR": ("error", "only one of the taxonomy nodes and names files is given"),
    "SITE_NO_TAXONOMY": ("info", "without taxonomy files the table cannot mark taxa as out of range"),
    "SITE_NO_SOURCES": ("error", "both the modern and the fossil records are switched off"),
    "SITE_PALAEO_YOUNG": ("warning", "the fossil layer is skipped for samples this young"),
    "SITE_GBIF_UNAVAILABLE": ("warning", "modern records cannot be fetched; the table will use fossil records only"),
    # simulation (the truth table of a simulated dataset)
    "SIM_TABLE_ERROR": ("error", "a row of the simulation truth table has an error"),
    "SIM_TABLE_WARNING": ("warning", "a row of the simulation truth table needs a look"),
    "SIM_TABLE_EMPTY": ("warning", "the data are marked as simulated but the truth table is empty"),
    "SIM_NOT_WRITTEN": ("warning", "the simulation truth table has not been written to files, so the run cannot use it"),
    "SIM_BLIND_NO_TRUTH": ("warning", "a blind simulation has no manifest and no NT index, so there is nothing to grade with later"),
    "SIM_TAXA_UNCHECKED": ("info", "the taxon names of the simulation table have not been checked against the taxonomy yet"),
    "SIM_META_WARNING": ("warning", "a field of the simulation metadata form needs a look"),
    "SIM_META_NOT_WRITTEN": ("warning", "the simulation metadata has not been written to a file, so the run cannot use it"),
}


@dataclass(frozen=True)
class Issue:
    """One validation finding."""

    severity: str
    code: str
    message: str
    page: str = "review"
    field: Optional[str] = None
    row: Optional[int] = None
    fix: Optional[str] = None
    source: str = ""

    def line(self) -> str:
        """Single-line text form (also what ``fillet run --check`` prints)."""
        where = []
        if self.page:
            where.append(self.page)
        if self.field:
            where.append(self.field)
        if self.row is not None:
            where.append("row %d" % self.row)
        text = "%s %s [%s]: %s" % (self.severity, self.code, ", ".join(where), self.message)
        if self.fix:
            text += " (%s)" % self.fix
        return text

    def to_dict(self) -> Dict[str, Any]:
        return {
            "severity": self.severity, "code": self.code, "message": self.message, "page": self.page,
            "field": self.field, "row": self.row, "fix": self.fix, "source": self.source,
        }


def issue(
    code: str,
    message: str,
    *,
    page: str = "review",
    field: Optional[str] = None,
    row: Optional[int] = None,
    fix: Optional[str] = None,
    source: str = "",
    severity: Optional[str] = None,
) -> Issue:
    """Build an :class:`Issue`; the code must be listed in :data:`CODES`."""
    if code not in CODES:
        raise KeyError("unknown issue code %r (add it to fillet.wizard.issues.CODES)" % code)
    sev = severity or CODES[code][0]
    if sev not in SEVERITIES:
        raise ValueError("unknown severity %r" % sev)
    return Issue(sev, code, message, page, field, row, fix, source)


def sort_key(item: Issue) -> Tuple[int, int, str, int, str, str]:
    page_rank = PAGES.index(item.page) if item.page in PAGES else len(PAGES)
    return (_SEVERITY_RANK[item.severity], page_rank, item.field or "", item.row if item.row is not None else -1,
            item.code, item.message)


@dataclass
class Report:
    """The result of one validation run."""

    issues: List[Issue] = field(default_factory=list)
    checked_at: str = ""
    tiers_run: Tuple[str, ...] = ()
    fingerprint: str = ""
    timings: Dict[str, float] = field(default_factory=dict)
    argv: List[str] = field(default_factory=list)

    @property
    def errors(self) -> List[Issue]:
        return [i for i in self.issues if i.severity == "error"]

    @property
    def warnings(self) -> List[Issue]:
        return [i for i in self.issues if i.severity == "warning"]

    @property
    def infos(self) -> List[Issue]:
        return [i for i in self.issues if i.severity == "info"]

    @property
    def ok(self) -> bool:
        """True when nothing blocks a run (warnings may remain)."""
        return not self.errors

    def counts(self) -> Dict[str, int]:
        return {"error": len(self.errors), "warning": len(self.warnings), "info": len(self.infos)}

    def codes(self) -> List[str]:
        return [i.code for i in self.issues]

    def by_page(self) -> Dict[str, List[Issue]]:
        out: Dict[str, List[Issue]] = {}
        for item in self.issues:
            out.setdefault(item.page, []).append(item)
        return out

    def for_field(self, field_id: str) -> List[Issue]:
        return [i for i in self.issues if i.field == field_id]

    def lines(self) -> List[str]:
        return [i.line() for i in self.issues]

    def format(self) -> str:
        """Grouped text report: errors, then warnings, then notes."""
        out: List[str] = []
        titles = (("error", "Errors"), ("warning", "Warnings"), ("info", "Notes"))
        for severity, title in titles:
            group = [i for i in self.issues if i.severity == severity]
            if not group:
                continue
            out.append("%s (%d)" % (title, len(group)))
            out.extend("  " + i.line() for i in group)
            out.append("")
        counts = self.counts()
        out.append("%d error(s), %d warning(s), %d note(s)" % (counts["error"], counts["warning"], counts["info"]))
        return "\n".join(out)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "issues": [i.to_dict() for i in self.issues], "checked_at": self.checked_at,
            "tiers_run": list(self.tiers_run), "fingerprint": self.fingerprint, "counts": self.counts(),
        }


def make_report(issues: Iterable[Issue], tiers: Sequence[str], fingerprint_parts: Sequence[str] = (),
                timings: Optional[Dict[str, float]] = None, argv: Optional[List[str]] = None) -> Report:
    """Sort and de-duplicate *issues* into a :class:`Report`."""
    seen = set()
    unique: List[Issue] = []
    for item in sorted(issues, key=sort_key):
        key = (item.code, item.message, item.field, item.row, item.page)
        if key in seen:
            continue
        seen.add(key)
        unique.append(item)
    digest = hashlib.sha1("\x00".join(fingerprint_parts).encode("utf-8", "replace")).hexdigest()
    return Report(unique, _dt.datetime.now().replace(microsecond=0).isoformat(), tuple(tiers), digest,
                  dict(timings or {}), list(argv or []))
