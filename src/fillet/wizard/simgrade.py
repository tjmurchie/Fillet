"""Simulation grading for the wizard (no Qt): when to grade, the NT index status, the checker and the later-grading command.

Three pieces live here, all used by the Simulation page and none of them runs anything heavy on its own:

* **Grading mode.** ``now`` (default): the run grades its calls at the end, as ``--simulation`` does. ``blind``: the run is made
  WITHOUT any grading option (:func:`strip_for_blind_run` removes them from the command, the saved settings keep them), so
  nobody who looks at the run's output can see the truth; the exact ``fillet score-simulation`` command that grades it later is
  built by :func:`score_command` and written next to the manifest by :func:`write_command_file`.
* **NT index status** (:func:`nt_index_status`): the path, whether it exists and how big it is, or that it is not built.
* **The checker** (:func:`check_truth`, :func:`preview_read_names`): resolve the table's accessions with the engine's own
  :func:`fillet.simulation.preflight_ground_truth` and :func:`~fillet.simulation.resolve_accessions_to_taxid`, and read the first
  read names of a reads file with the engine's own :func:`~fillet.simulation.parse_accession_from_read_id`. Nothing is re-implemented.
"""
from __future__ import annotations

import contextlib
import io
import itertools
import os
import shlex
import tempfile
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

from . import simtable as st
from .emit import Sheet

GRADING_NOW = "now"
GRADING_BLIND = "blind"
GRADING_KEY = "grading"                                  # key of the [simulation] profile table
SIM_OPTION = "simulation"
MANIFEST_OPTION = "simulation-ground-truth-manifest"
NT_INDEX_OPTION = "simulation-nt-index"
FRACTION_OPTION = "simulation-min-resolution-fraction"
STRICT_OPTION = "simulation-strict"
METADATA_OPTION = "simulation-metadata"
GRADING_OPTIONS = (SIM_OPTION, MANIFEST_OPTION, NT_INDEX_OPTION, METADATA_OPTION, FRACTION_OPTION, STRICT_OPTION)
NT_INDEX_NAME = "nt_accession_index.tsv.gz"
DEFAULT_FRACTION = 0.5                                   # the engine's default (--min-resolution-fraction)
PREVIEW_READS = 2000
INPUT_PLACEHOLDER = "LIBRARY.fillet"
SAMPLE_PLACEHOLDER = "SAMPLE_ID"
QUERY_PLACEHOLDER = "QUERY_FASTA"
READS_KEY = "reads"                                      # [simulation.reads.NNN] = {library, path}: the reads files chosen in the checker block
COMMAND_FILE_SUFFIX = "_grade_later.txt"
#: styles of a checker result line (the wizard's label roles): neutral/green for OK, amber for a warning, red only for an error
ROLE_OK, ROLE_WARN, ROLE_ERROR, ROLE_DIM = "ok", "warn", "error", "dim"
_SEVERITY = {ROLE_OK: 0, ROLE_DIM: 0, ROLE_WARN: 1, ROLE_ERROR: 2}


def worst_role(roles: Sequence[str]) -> str:
    """The most serious of *roles* (``ok`` for none)."""
    worst = ROLE_OK
    for r in roles:
        if _SEVERITY.get(r, 0) > _SEVERITY[worst]:
            worst = r
    return worst

#: What "blind" protects and what it does not (one wording, used on the page, in the file written for the run and in the manual).
BLIND_PROTECTS = ("Grading later (blind mode) means the run does not read or apply the truth: the truth manifest is not an input of the run, and the run is "
                  "made without any grading option.")
BLIND_DOES_NOT_PROTECT = ("This is not a blind benchmark. It does not hide the truth from someone who looks at the output: the read names carry the accession the read "
                          "was cut from (<accession>:<strand>:...), and they are stored in the run's tables and .fillet files.")
GRADE_LATER_CAVEAT = ("Grading later is approximate and is not comparable with grading at the end of the run: fillet score-simulation grades only the "
                      "raw calls (before the final filters), it does not write the final-gated tables, and it cannot grade the reads dropped as "
                      "duplicates, because the run only writes that list when it is made with --simulation. Recall and TAS from a later "
                      "grade differ from the inline numbers and from the paper.")
#: Result lines carry a prefix besides their colour: "OK" for fine, "!" for a warning, "x" for an error (a dim note has none).
ROLE_MARKS = {ROLE_OK: "OK", ROLE_WARN: "!", ROLE_ERROR: "x"}


def mark(role: str, text: str) -> str:
    """*text* with the role's prefix (an existing "!", "x" or "OK" prefix is replaced, so the prefix always matches the role)."""
    body = text
    for prefix in ("! ", "x ", "OK "):
        if body.startswith(prefix):
            body = body[len(prefix):]
            break
    sign = ROLE_MARKS.get(role)
    return ("%s %s" % (sign, body)) if sign else body


EXPLORER_NOTE = ("To look at the grades afterwards, run the command once per library (--sample stores the grades in that library's "
                 ".fillet file; a .fillet in the zip container only gets the tables), open the .fillet file in the Fillet viewer "
                 "(fillet gui), choose the Simulation Summary tab and press Explorer. That opens the Simulation Explorer.")


# ------------------------------------------------------------------------------------------------ grading mode

def grading_of(table: Optional[Mapping[str, Any]]) -> str:
    """``blind`` or ``now`` for a ``[simulation]`` table (anything but ``blind`` means grade at the end of the run)."""
    return GRADING_BLIND if isinstance(table, Mapping) and str(table.get(GRADING_KEY, "")).strip().lower() == GRADING_BLIND else GRADING_NOW


def is_blind(state: Any) -> bool:
    """True when the run is marked as a simulation and is to be graded later (blind)."""
    return bool(state.options.get(SIM_OPTION)) and grading_of(getattr(state, "simulation", None)) == GRADING_BLIND


def strip_for_blind_run(values: Dict[str, Any], state: Any) -> List[str]:
    """Remove every grading option from *values* (the option values the command is built from) for a blind run.

    Returns the ids removed. The state keeps them: they are what :func:`score_command` uses later."""
    if not is_blind(state):
        return []
    gone = [k for k in list(values) if k in GRADING_OPTIONS]
    for k in gone:
        values.pop(k, None)
    return gone


def with_grading(table: Mapping[str, Any], grading: str) -> Dict[str, Any]:
    """*table* with the grading mode recorded (``now`` is the default and is not written)."""
    out = {k: v for k, v in dict(table).items() if k != GRADING_KEY}
    if grading == GRADING_BLIND:
        out[GRADING_KEY] = GRADING_BLIND
    return out


# ------------------------------------------------------------------------------------------------ the later command

def _manifest_path(state: Any) -> str:
    sim = getattr(state, "simulation", None) or {}
    return str(state.options.get(MANIFEST_OPTION) or sim.get("manifest") or "")


def reads_of(table: Optional[Mapping[str, Any]]) -> List[Tuple[str, str]]:
    """``[(library, path)]`` of the reads files recorded in a ``[simulation]`` table (library ``""`` is the whole run)."""
    block = table.get(READS_KEY) if isinstance(table, Mapping) else None
    out: List[Tuple[str, str]] = []
    if isinstance(block, Mapping):
        def order(k: Any) -> Tuple[int, str]:
            return (int(k), str(k)) if str(k).isdigit() else (10 ** 9, str(k))
        for key in sorted(block, key=order):
            row = block[key]
            if isinstance(row, Mapping) and str(row.get("path") or "").strip():
                lib = str(row.get("library") or "")
                out.append(("" if lib == "*" else lib, str(row["path"])))
    return out


def with_reads(table: Mapping[str, Any], reads: Mapping[str, str]) -> Dict[str, Any]:
    """*table* with the reads files recorded (``{library: path}``; empty paths are left out)."""
    out = {k: v for k, v in dict(table).items() if k != READS_KEY}
    rows = [(lib, p) for lib, p in reads.items() if str(p).strip()]
    if rows:
        out[READS_KEY] = {str(n).zfill(3): {"library": lib or "*", "path": p} for n, (lib, p) in enumerate(rows, start=1)}
    return out


def score_argv(state: Any) -> List[str]:
    """The ``fillet score-simulation`` command that grades this run later, as tokens (``INPUT`` is a placeholder token).

    Taken from ``fillet score-simulation --help``: INPUT is a ``*.read_assignments.tsv`` or a ``.fillet`` file; at least one of
    ``--nt-index`` and ``--manifest``; a taxonomy (``--nodes`` with ``--names``, or ``--taxonomy-tsv``); optional
    ``--min-resolution-fraction``, ``--strict`` and ``--simulation-metadata``."""
    o = state.options
    argv = ["fillet", "score-simulation", INPUT_PLACEHOLDER, "--sample", SAMPLE_PLACEHOLDER]
    manifest = _manifest_path(state)
    index = str(o.get(NT_INDEX_OPTION) or "")
    if manifest:
        argv += ["--manifest", manifest]
    if index:
        argv += ["--nt-index", index]
    if not manifest and not index:
        argv += ["--manifest", "MANIFEST.csv"]
    if o.get("taxonomy-tsv"):
        argv += ["--taxonomy-tsv", str(o["taxonomy-tsv"])]
    else:
        argv += ["--nodes", str(o.get("nodes") or "NODES.dmp"), "--names", str(o.get("names") or "NAMES.dmp")]
    fraction = o.get(FRACTION_OPTION)
    if fraction not in (None, "", False):
        argv += ["--min-resolution-fraction", "%g" % float(fraction)]
    if o.get(STRICT_OPTION):
        argv += ["--strict"]
    if o.get(METADATA_OPTION):
        argv += ["--simulation-metadata", str(o[METADATA_OPTION])]
    if reads_of(getattr(state, "simulation", None)):
        # --query-fasta is ONE file per call and must be the POST-dedup file the run aligned (<sample>.dedup.fasta), never the raw
        # simulator output: score-simulation --help says the raw file badly under-reports recall_of_input. So it is a placeholder.
        argv += ["--query-fasta", QUERY_PLACEHOLDER]
    return argv


def score_command(state: Any) -> str:
    """One-line shell text of :func:`score_argv` (the placeholder is left unquoted)."""
    keep = (INPUT_PLACEHOLDER, SAMPLE_PLACEHOLDER, QUERY_PLACEHOLDER)
    return " ".join(t if t in keep else shlex.quote(t) for t in score_argv(state))


def command_file_path(folder: str, run_name: str = "") -> str:
    return os.path.join(os.path.expanduser(folder), st.safe_base(run_name) + COMMAND_FILE_SUFFIX)


def command_file_text(state: Any) -> str:
    """The small README written next to the manifest of a blind run: what was left out and the command that grades it."""
    outdir = str(state.options.get("outdir") or "")
    where = ("%s/Libraries/" % outdir.rstrip("/")) if outdir else "the run's Libraries folder"
    reads = reads_of(getattr(state, "simulation", None))
    lines = [
        "Blind simulation run: grade it later (approximate; not comparable with inline grading)",
        "",
        "This run was set up as BLIND. Its command carries no grading option. " + BLIND_PROTECTS,
        BLIND_DOES_NOT_PROTECT + " The truth is in the manifest named below.",
        "",
        GRADE_LATER_CAVEAT,
        "",
        "When the run has finished, grade it with this command. With --sample the grades are written INTO the library's .fillet file "
        "(the tables are written next to the input, inside the Libraries folder, unless you add --output):",
        "",
        score_command(state),
        "",
        "Replace %s with a library's .fillet file (found in %s) and %s with that library's sample id; give the command once per "
        "library." % (INPUT_PLACEHOLDER, where, SAMPLE_PLACEHOLDER),
        "The .fillet file keeps the run's calls, so nothing has to be classified again.",
        "Add --output PREFIX to choose where the grading tables go (default: next to the input).",
    ]
    if reads:
        lines += [
            "",
            "--query-fasta: give it the library's POST-dedup reads file, the one the run aligned (<sample>.dedup.fasta in the run's "
            "preprocessing folder), one file per library. Do not give the raw simulator output: score-simulation then under-reports "
            "recall. If the post-dedup file is gone, leave --query-fasta out; recall and TAS are then computed only over reads that "
            "produced a call, which inflates them.",
            "The reads files named in the wizard (raw, for reference only):",
        ] + ["  %s: %s" % (lib or "the run", path) for lib, path in reads]
    lines += ["", EXPLORER_NOTE, ""]
    return "\n".join(lines)


def write_command_file(state: Any, folder: str, run_name: str = "") -> str:
    """Write :func:`command_file_text` into *folder*; returns the path. Raises :class:`~fillet.wizard.simtable.SimTableError`."""
    return st._atomic_write(command_file_path(folder, run_name), command_file_text(state))


# ------------------------------------------------------------------------------------------------ NT index status

@dataclass
class NtIndexStatus:
    path: str = ""                      # the index the option names, else the one found next to the NT folder
    kind: str = "none"                  # set-found | set-missing | found-unset | not-built | none
    size: int = 0
    text: str = ""
    found: bool = False


def _human_size(n: int) -> str:
    size = float(n)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if size < 1024 or unit == "TB":
            return ("%d %s" % (size, unit)) if unit == "B" else ("%.1f %s" % (size, unit))
        size /= 1024.0
    return "%d B" % n


def nt_index_status(options: Mapping[str, Any]) -> NtIndexStatus:
    """Where the NT accession index is and whether it exists. Looks at the files only (a stat), nothing is read."""
    named = os.path.expanduser(str(options.get(NT_INDEX_OPTION) or ""))
    if named:
        try:
            size = os.stat(named).st_size
        except OSError:
            return NtIndexStatus(named, "set-missing", 0,
                                 "Not found: %s. The run would stop or grade only from the manifest. Check the path, or build the "
                                 "index." % named, False)
        return NtIndexStatus(named, "set-found", size, "Found: %s (%s)." % (named, _human_size(size)), True)
    blast = os.path.expanduser(str(options.get("blast-db-dir") or ""))
    if blast:
        candidate = os.path.join(blast, NT_INDEX_NAME)
        if os.path.isfile(candidate):
            size = os.path.getsize(candidate)
            return NtIndexStatus(candidate, "found-unset", size,
                                 "Not set for grading. An index exists next to the NT folder: %s (%s). Use it, or grade from the "
                                 "manifest alone." % (candidate, _human_size(size)), True)
        return NtIndexStatus(candidate, "not-built", 0,
                             "Not built: there is no %s in %s. Build it in the Set up databases mode (step 3, build the NT accession "
                             "index), then name it here." % (NT_INDEX_NAME, blast), False)
    return NtIndexStatus("", "none", 0,
                         "Not set, and no NT folder is chosen on the Databases step, so no index can be found. The manifest "
                         "written from the table is enough when every taxon has an accession.", False)


# ------------------------------------------------------------------------------------------------ the checker

@dataclass
class LibraryResolution:
    library: str                                        # "" is every library
    accessions: int = 0
    resolved: int = 0
    unresolved: Dict[str, str] = field(default_factory=dict)       # accession -> reason

    @property
    def fraction(self) -> float:
        return (self.resolved / self.accessions) if self.accessions else 1.0

    def label(self) -> str:
        return self.library or "all libraries"


@dataclass
class IndexDisagreement:
    accession: str
    table_taxid: str
    index_taxid: str


@dataclass
class TruthCheck:
    """Result of :func:`check_truth`."""

    libraries: List[LibraryResolution] = field(default_factory=list)
    used_index: bool = False                            # the NT accession index was consulted
    index_path: str = ""
    index_known: int = 0                                # accessions the index knows
    index_disagrees: List[IndexDisagreement] = field(default_factory=list)
    taxonomy_used: bool = False
    stderr: str = ""                                    # what the engine printed (its own warnings)
    error: str = ""
    min_fraction: float = DEFAULT_FRACTION
    run_index: str = ""                                 # the index the run (and the grade-later command) will use ("" = none)
    unused_index: str = ""                              # an index that exists next to the NT folder but is not set for grading

    @property
    def total(self) -> int:
        return sum(l.accessions for l in self.libraries)

    @property
    def resolved(self) -> int:
        return sum(l.resolved for l in self.libraries)

    @property
    def fraction(self) -> float:
        return (self.resolved / self.total) if self.total else 1.0

    @property
    def unresolved(self) -> Dict[str, str]:
        out: Dict[str, str] = {}
        for lib in self.libraries:
            out.update(lib.unresolved)
        return out

    @property
    def ok(self) -> bool:
        return not self.error and not self.unresolved and not self.index_disagrees and self.total > 0

    def summary_items(self, strict: bool = False) -> List[Tuple[str, str]]:
        """``[(role, text)]`` of the result, role one of ``ok`` (everything resolves), ``warn`` (something is left out, the run still grades),
        ``error`` (the run would refuse to grade, or the truth would be wrong) and ``dim`` (a note). With *strict* an unresolved
        accession is an error too, because strict mode stops the run."""
        if self.error:
            return [(ROLE_ERROR, mark(ROLE_ERROR, "Could not check: %s" % self.error))]
        if not self.total:
            return [(ROLE_WARN, mark(ROLE_WARN, "Nothing to check: no row has a reference accession."))]
        loose = ROLE_ERROR if strict else ROLE_WARN
        items: List[Tuple[str, str]] = []
        for lib in self.libraries:
            items.append((ROLE_OK if not lib.unresolved else loose, "%s %s: %d of %d accession%s resolve (%.0f%%)" % (
                "OK" if not lib.unresolved else "!", lib.label(), lib.resolved, lib.accessions,
                "" if lib.accessions == 1 else "s", 100.0 * lib.fraction)))
        if self.fraction < self.min_fraction:
            items.append((ROLE_ERROR, "! Overall %.0f%% resolve, below the minimum resolution fraction %.2f: the run would refuse to grade."
                          % (100.0 * self.fraction, self.min_fraction)))
        if self.used_index:
            items.append((ROLE_DIM, "NT accession index used: %s. It knows %d of %d accession%s." % (
                self.index_path, self.index_known, self.total, "" if self.total == 1 else "s")))
            if self.run_index and os.path.expanduser(self.run_index) != self.index_path:
                items.append((ROLE_WARN, "! The run will use a different NT index (%s) than this check did." % self.run_index))
            elif not self.run_index:
                items.append((ROLE_WARN, "! The run is not set to use an NT index, so it will grade from the manifest alone."))
        else:
            items.append((ROLE_DIM, "No NT accession index was used (none is set for grading): accessions were resolved from the table's "
                                    "own taxids and names, as the run will do."))
        if self.unused_index:
            items.append((ROLE_WARN, "! An index exists next to the NT folder (%s) but is not set for grading, so neither this check nor the "
                                     "run uses it." % self.unused_index))
        for acc, why in list(self.unresolved.items())[:20]:
            items.append((loose, "! Unresolved: %s (%s)" % (acc, why)))
        if len(self.unresolved) > 20:
            items.append((loose, "! ... and %d more unresolved" % (len(self.unresolved) - 20)))
        for d in self.index_disagrees[:10]:
            items.append((ROLE_ERROR, "! %s is taxid %s in the NT index but %s in the table: check the accession." % (
                d.accession, d.index_taxid, d.table_taxid)))
        if len(self.index_disagrees) > 10:
            items.append((ROLE_ERROR, "! ... and %d more disagreements" % (len(self.index_disagrees) - 10)))
        return [(role, mark(role, text)) for role, text in items]

    def summary_lines(self) -> List[str]:
        return [text for _role, text in self.summary_items()]


def _rows_by_library(sheet: Sheet) -> Dict[str, List[Tuple[str, str, str]]]:
    """``library -> [(accession, name, taxid)]`` (library ``""``: every library), first occurrence of each accession."""
    c = {n: st.column_of(sheet.columns, n) for n in st.COLUMNS}
    out: Dict[str, List[Tuple[str, str, str]]] = {}
    seen: Dict[str, set] = {}                            # per library: the accessions already listed (a set, so 50k rows stay linear)
    for r in st.content_rows(sheet):
        lib = st._cell(sheet, r, c["library_id"])
        lib = "" if lib == "*" else lib
        name, taxid = st._cell(sheet, r, c["scientific_name"]), st._cell(sheet, r, c["taxid"])
        if not name and not taxid:
            continue
        for acc in st.split_accessions(st._cell(sheet, r, c["accessions"])):
            if st.ACCESSION_RE.match(acc):
                bucket = out.setdefault(lib, [])
                known = seen.setdefault(lib, set())
                if acc not in known:
                    known.add(acc)
                    bucket.append((acc, name, taxid))
    return out


def listed_accession_keys(sheet: Sheet) -> set:
    """The table's accessions as the read-name preview compares them (version suffix and NZ_ prefix ignored). Compute it once per
    check and pass it to :func:`preview_read_names` for every reads file."""
    return {st._acc_key(a) for rows in _rows_by_library(sheet).values() for a, _n, _t in rows}


def check_truth(sheet: Sheet, nt_index_path: Optional[str], taxonomy: Any = None, *, min_fraction: float = DEFAULT_FRACTION,
                progress: Optional[Callable[[str, int, int], None]] = None, run_index: str = "", unused_index: str = "") -> TruthCheck:
    """Resolve every accession of the table the way the run would, and report the resolved fraction per library.

    Uses :func:`fillet.simulation.preflight_ground_truth` on the manifest the table writes (the table's own taxids and names, then the
    NT accession index for what is left, with *taxonomy* checking the taxids) and, when the index exists,
    :func:`fillet.simulation.resolve_accessions_to_taxid` to see which accessions the index knows and whether its taxid agrees with
    the table's. *progress(message, done, total)* is called between the steps. Never raises: a failure is in ``error``."""
    from fillet import simulation as sim

    result = TruthCheck(min_fraction=min_fraction, taxonomy_used=taxonomy is not None, run_index=run_index, unused_index=unused_index)
    tick = progress or (lambda *_a: None)
    try:
        by_lib = _rows_by_library(sheet)
        rows, conflicts = st.manifest_rows(sheet)
        if conflicts:
            result.error = "; ".join(conflicts)
            return result
        if not rows:
            return result
        index = os.path.expanduser(nt_index_path) if nt_index_path else ""
        use_index = bool(index) and os.path.isfile(index)
        result.index_path = index if use_index else ""
        result.used_index = use_index
        tick("Resolving the accessions", 0, 3)
        with tempfile.TemporaryDirectory(prefix="fillet_simcheck_") as tmp:
            path = os.path.join(tmp, "manifest.csv")
            with open(path, "w", encoding="utf-8", newline="") as fh:
                fh.write(st.manifest_text(sheet))
            captured = io.StringIO()
            with contextlib.redirect_stderr(captured):
                unresolved = sim.preflight_ground_truth(path, index if use_index else None, taxonomy, strict=False,
                                                        source_desc="simulation table")
            result.stderr = captured.getvalue()
        wanted_taxid = {acc: taxid for acc, _n, taxid in rows}
        if use_index:
            tick("Looking the accessions up in the NT index (this reads the index)", 1, 3)
            known = sim.resolve_accessions_to_taxid([a for a, _n, _t in rows], index)
            result.index_known = len(known)
            for acc, index_taxid in known.items():
                mine = wanted_taxid.get(acc, "")
                if mine and index_taxid and str(index_taxid) != str(mine):
                    result.index_disagrees.append(IndexDisagreement(acc, str(mine), str(index_taxid)))
        tick("Collecting the result", 2, 3)
        for lib in sorted(by_lib, key=lambda x: (x == "", x)):
            accs = [a for a, _n, _t in by_lib[lib]]
            bad = {a: unresolved[a] for a in accs if a in unresolved}
            result.libraries.append(LibraryResolution(lib, len(accs), len(accs) - len(bad), bad))
        tick("Done", 3, 3)
    except Exception as exc:                            # noqa: BLE001 - shown to the user, never raised into the GUI thread
        result.error = "%s: %s" % (type(exc).__name__, exc)
    return result


# ------------------------------------------------------------------------------------------------ read-name preview

@dataclass
class ReadPreview:
    path: str
    library: str = ""
    n_reads: int = 0
    n_with_accession: int = 0            # headers in the form the engine reads (accession before the first colon)
    n_in_table: int = 0                  # of those, accession listed in the table
    examples_missing: List[str] = field(default_factory=list)       # accessions seen in reads but not in the table
    example_header: str = ""
    error: str = ""

    @property
    def fraction_in_table(self) -> float:
        return (self.n_in_table / self.n_reads) if self.n_reads else 0.0

    @property
    def fraction_with_accession(self) -> float:
        return (self.n_with_accession / self.n_reads) if self.n_reads else 0.0

    @property
    def role(self) -> str:
        """``ok`` when 90% or more of the read names have their accession in the table, ``warn`` from 50%, else ``error`` (also for a
        file that cannot be read, is empty or carries no accession)."""
        if self.error or not self.n_reads or not self.n_with_accession:
            return ROLE_ERROR
        if self.fraction_in_table >= 0.9:
            return ROLE_OK
        return ROLE_WARN if self.fraction_in_table >= 0.5 else ROLE_ERROR

    def line(self) -> str:
        """The result line, prefixed to match :attr:`role` (``OK``, ``!`` for a warning, ``x`` for an error)."""
        return mark(self.role, self._body())

    def _body(self) -> str:
        who = self.library or "reads"
        if self.error:
            return "! %s: %s" % (who, self.error)
        if not self.n_reads:
            return "! %s: the file has no reads." % who
        if not self.n_with_accession:
            return ("! %s: none of the first %d read names carries an accession (the engine expects "
                    "<accession>:<strand>:<start>:<end>:<frag>/<mate>; the first name is %r)." % (who, self.n_reads, self.example_header))
        text = "%s %s: %.0f%% of the first %d read names have their accession in the table" % (
            "OK" if self.fraction_in_table >= 0.9 else "!", who, 100.0 * self.fraction_in_table, self.n_reads)
        if self.n_with_accession < self.n_reads:
            text += "; %.0f%% carry an accession at all" % (100.0 * self.fraction_with_accession)
        if self.examples_missing:
            text += ". Not in the table: %s" % ", ".join(self.examples_missing[:5])
        return text + "."


def preview_read_names(path: str, sheet: Sheet, *, library: str = "", limit: int = PREVIEW_READS,
                       listed: Optional[set] = None) -> ReadPreview:
    """Read the first *limit* read names of a FASTQ or FASTA file (gzip is read transparently) and count how many carry an accession
    that is in the table. The accession is taken from the name as the engine does it
    (:func:`fillet.simulation.parse_accession_from_read_id`); the match ignores the version suffix and the RefSeq NZ_ prefix, as
    the engine does. *listed* is :func:`listed_accession_keys` of the sheet when the caller has it already (one pass per check, not
    per reads file). Never raises."""
    from fillet import simulation as sim

    out = ReadPreview(path=path, library=library)
    try:
        if listed is None:
            listed = listed_accession_keys(sheet)
        missing: List[str] = []
        for read_id in itertools.islice(sim.iter_read_ids(os.path.expanduser(path)), max(1, int(limit))):
            out.n_reads += 1
            if not out.example_header:
                out.example_header = read_id[:80]
            acc = sim.parse_accession_from_read_id(read_id)
            if acc is None:
                continue
            out.n_with_accession += 1
            if st._acc_key(acc) in listed:
                out.n_in_table += 1
            elif acc not in missing and len(missing) < 20:
                missing.append(acc)
        out.examples_missing = missing
    except (OSError, ValueError, EOFError) as exc:
        out.error = str(exc) or type(exc).__name__
    return out
