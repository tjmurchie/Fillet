"""Turn a wizard state into the exact command line (and side files) that runs it.

:func:`build_invocation` is the single place where a :class:`~fillet.wizard.state.WizardState`
becomes an ordinary ``python -m fillet.cli <workflow> ...`` argument list, an optional ``--config``
TOML and an optional edited batch sheet. The launch script, the README and ``fillet run`` all use
its result, so they cannot disagree.

Rules (see the wizard design, sections 3.1 to 3.4 and 5.6):

* only options that differ from the default (the state already holds just those) are emitted;
* CLI-surfaced options become flags (a boolean that is switched away from its default uses the
  inverse flag), TOML-only keys go to the config TOML, and quick-LCA keys never go to the TOML;
* ``threads = "auto"`` emits no flag, ``"NN%"`` emits the placeholder ``${FILLET_THREADS}`` that the
  launch script (or ``fillet run``) resolves, an integer emits ``--threads N``;
* ``{outdir}`` and ``{name}`` are expanded and paths are made absolute;
* flags come out in catalogue order so the text is stable.
"""
from __future__ import annotations

import csv
import io
import os
import re
import shlex
import sys
from dataclasses import dataclass, field
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from . import tomlw
from . import sitegeo
from .catalogue import PREPARE_WORKFLOW, RUN_WORKFLOWS, SITE_WORKFLOW, Record
from .defaults import code_only_default
from .profile import _nest_config
from .state import WizardState, parse_threads, values_equal

THREADS_ENV = "FILLET_THREADS"
NODES_ENV = "FILLET_NODES"
THREADS_PLACEHOLDER = "${%s}" % THREADS_ENV
NODES_PLACEHOLDER = "${%s}" % NODES_ENV
PLACEHOLDERS = (THREADS_PLACEHOLDER, NODES_PLACEHOLDER)
MIN_PERCENT_THREADS = 4
FILLET_MODULE_ARGS = ("-m", "fillet.cli")

LAUNCH_METHODS = ("screen", "nohup", "terminal", "foreground", "none")
# Methods whose default run has nobody to answer a confirmation prompt.
DETACHED_METHODS = ("screen", "nohup", "none")

# String-typed options that hold a file or folder (the catalogue type is only a heuristic).
_PATH_STR_IDS = frozenset((
    "maf", "fastq-r1", "fastq-r2", "generate-template", "acc2taxid", "benchmark-output", "bam", "query",
))


# Options the type heuristic calls paths although they are file-name fragments (kept as typed).
_NOT_PATH_IDS = frozenset(("prefix", "prepare.db-name-prefix"))


class EmitError(ValueError):
    """The state cannot be turned into a command (for example an empty database-preparation plan)."""


# ------------------------------------------------------------------------------- data classes

@dataclass
class Step:
    """One command of the database-preparation chain."""

    key: str                         # taxonomy | nt | index | check | kraken
    title: str
    subcommand: str
    groups: List[List[str]]
    target: str = ""                 # folder the step writes into (disk check, "already present" test)
    extra: Dict[str, str] = field(default_factory=dict)

    @property
    def argv(self) -> List[str]:
        return list(FILLET_MODULE_ARGS) + [self.subcommand] + [tok for g in self.groups for tok in g]


@dataclass
class Invocation:
    """Everything needed to run (or reproduce) one wizard state."""

    workflow: str
    argv: List[str]                                  # without the interpreter: -m fillet.cli <workflow> <flags>
    config_toml: Optional[str] = None
    sheet_tsv: Optional[str] = None
    env: Dict[str, str] = field(default_factory=dict)
    threads_intent: Any = "auto"
    # Extras used by the launch builders and tests.
    groups: List[List[str]] = field(default_factory=list)    # one entry per flag, value tokens attached
    python: str = ""
    name: str = ""
    folder: str = ""
    outdir: str = ""
    config_path: Optional[str] = None
    sheet_path: Optional[str] = None
    # The Map step's plausibility region (a file next to the launch script) and the optional pre-step that builds the
    # plausibility tables for it before the run (a jobs file read by ``python -m fillet.wizard.prebuild``).
    region_json: Optional[str] = None
    region_path: Optional[str] = None
    prestep_json: Optional[str] = None
    prestep_path: Optional[str] = None
    steps: List[Step] = field(default_factory=list)          # prepare-databases only
    warnings: List[str] = field(default_factory=list)

    @property
    def cli_args(self) -> List[str]:
        """Arguments for ``fillet.cli.main`` (``[workflow, flags...]``)."""
        return list(self.argv[len(FILLET_MODULE_ARGS):])

    @property
    def uses_thread_placeholder(self) -> bool:
        return any(THREADS_PLACEHOLDER in g for g in self.all_groups())

    def all_groups(self) -> List[List[str]]:
        if self.steps:
            return [g for s in self.steps for g in s.groups]
        return self.groups


# ----------------------------------------------------------------------------- name and folders

_SAFE = re.compile(r"[^A-Za-z0-9._-]+")


def safe_name(name: str) -> str:
    """File-system and screen-session safe form of a run name."""
    cleaned = _SAFE.sub("_", (name or "").strip()).strip("._")
    return cleaned or "fillet_run"


def artifact_folder(state: WizardState) -> str:
    """Default artifact folder: next to the profile, else the output folder's parent."""
    folder = state.launch.get("folder")
    if folder:
        return os.path.abspath(str(folder))
    if state.profile_path:
        return os.path.dirname(os.path.abspath(state.profile_path))
    outdir = state.options.get("outdir")
    if outdir:
        return os.path.dirname(os.path.abspath(os.path.expanduser(str(outdir)).rstrip("/")))
    return os.getcwd()


def launch_python(state: WizardState) -> str:
    return str(state.launch.get("python") or sys.executable)


def launch_method(state: WizardState) -> str:
    method = str(state.launch.get("method") or "screen")
    return method if method in LAUNCH_METHODS else "screen"


AFTER_LAUNCH_CHOICES = ("close", "keep")


def default_after_launch(workflow: str, method: str) -> str:
    """What the window does once a run has started: 'close' for Fillet runs and database set-up that run detached,
    'keep' for the quick site table build, for a run inside the window, and when nothing was started."""
    if method not in ("screen", "nohup", "terminal") or workflow == SITE_WORKFLOW:
        return "keep"
    return "close"


def after_launch(state: WizardState) -> str:
    """The chosen 'after starting' behaviour ('close' or 'keep'); the default when none was chosen.

    A run inside the window always keeps the window open, whatever is stored."""
    method = launch_method(state)
    if method == "foreground":
        return "keep"
    chosen = str(state.launch.get("after") or "")
    return chosen if chosen in AFTER_LAUNCH_CHOICES else default_after_launch(state.workflow, method)


def session_name(state: WizardState) -> str:
    """The screen session the generated script starts (a chosen name wins; database and site chains say so in the default)."""
    chosen = state.launch.get("session")
    if chosen:
        return str(chosen)
    if state.workflow in (PREPARE_WORKFLOW, SITE_WORKFLOW):
        return "fillet_prepare_%s" % safe_name(state.name)
    return "fillet_%s" % safe_name(state.name)


# ------------------------------------------------------------------------------------- shell text

def shell_quote(token: str) -> str:
    """shlex.quote, except that the thread/nodes placeholders stay expandable."""
    if token in PLACEHOLDERS:
        return '"%s"' % token
    return shlex.quote(token)


def _chunks(python: str, env: Mapping[str, str], head: Sequence[str], groups: Sequence[Sequence[str]]) -> List[str]:
    lines: List[str] = []
    if env:
        lines.append("env")
        lines.extend(shlex.quote("%s=%s" % (k, v)) for k, v in env.items())
    lines.append(shlex.quote(python))
    lines.append(" ".join(shell_quote(t) for t in head))
    lines.extend(" ".join(shell_quote(t) for t in g) for g in groups)
    return lines


def _join_continued(chunks: Sequence[str]) -> str:
    out = []
    for i, chunk in enumerate(chunks):
        prefix = "" if i == 0 else "  "
        suffix = " \\" if i < len(chunks) - 1 else ""
        out.append(prefix + chunk + suffix)
    return "\n".join(out)


def shell_command_text(inv: Invocation, python: Optional[str] = None) -> str:
    """The command as copy-pasteable shell text: one flag per line, backslash continuations."""
    python = python or inv.python or sys.executable
    if inv.steps:
        blocks = []
        for step in inv.steps:
            chunks = _chunks(python, inv.env, FILLET_MODULE_ARGS + (step.subcommand,), step.groups)
            blocks.append("# %s\n%s" % (step.title, _join_continued(chunks)))
        return "\n\n".join(blocks)
    head = list(inv.argv[:len(FILLET_MODULE_ARGS) + 1])
    return _join_continued(_chunks(python, inv.env, head, inv.groups))


def resolve_thread_percent(percent: int, cpu_count: int) -> int:
    """Threads for ``percent`` of *cpu_count* CPUs, never below four (same rule as the launch script)."""
    return max(MIN_PERCENT_THREADS, (int(cpu_count) * int(percent)) // 100)


def resolve_placeholders(argv: Sequence[str], threads: Optional[int] = None, nodes: Optional[str] = None) -> List[str]:
    """Replace the thread/nodes placeholders in *argv* (used by ``fillet run``)."""
    table = {THREADS_PLACEHOLDER: None if threads is None else str(threads), NODES_PLACEHOLDER: nodes}
    out = []
    for tok in argv:
        if tok in table:
            if table[tok] is None:
                raise EmitError("placeholder %s has no value" % tok)
            out.append(table[tok])
        else:
            out.append(tok)
    return out


# ------------------------------------------------------------------------------------ batch sheet

class SheetError(Exception):
    """The metadata sheet could not be read."""


@dataclass
class Sheet:
    """A batch metadata sheet kept exactly as read (column names, order, unknown columns)."""

    columns: List[str]
    rows: List[List[str]]
    edited: bool = False
    source: Optional[str] = None


def read_sheet(path: str) -> Sheet:
    """Read a TSV or CSV sheet (xlsx when openpyxl is installed) without renaming anything."""
    lower = path.lower()
    if lower.endswith((".xlsx", ".xlsm")):
        try:
            import openpyxl  # type: ignore
        except ImportError:
            raise SheetError("reading Excel sheets needs the optional openpyxl package") from None
        book = openpyxl.load_workbook(path, read_only=True, data_only=True)
        table = [["" if v is None else str(v) for v in row] for row in book.active.iter_rows(values_only=True)]
    else:
        delimiter = "," if lower.endswith(".csv") else "\t"
        try:
            with open(path, newline="", encoding="utf-8-sig") as fh:
                table = [list(row) for row in csv.reader(fh, delimiter=delimiter)]
        except OSError as exc:
            raise SheetError("cannot read %s: %s" % (path, exc)) from exc
    table = [row for row in table if any(cell.strip() for cell in row)]
    if not table:
        raise SheetError("%s is empty" % path)
    return Sheet(columns=table[0], rows=table[1:], edited=False, source=os.path.abspath(path))


def sheet_to_tsv(sheet: Sheet) -> str:
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    writer.writerow(sheet.columns)
    width = len(sheet.columns)
    for row in sheet.rows:
        writer.writerow(list(row) + [""] * (width - len(row)))
    return buf.getvalue()


# ----------------------------------------------------------------------------------- flag building

class _Ctx:
    """Values shared by the flag builders: where relative paths start and how tokens expand."""

    def __init__(self, state: WizardState, base_dir: str) -> None:
        self.base = base_dir
        self.name = state.name
        outdir = state.options.get("outdir")
        self.outdir = self.absolute(str(outdir)) if outdir else ""

    def absolute(self, value: str) -> str:
        value = os.path.expanduser(value)
        if not os.path.isabs(value):
            value = os.path.join(self.base, value)
        return os.path.normpath(value)

    def expand(self, text: str) -> str:
        if "{" not in text:
            return text
        return text.replace("{outdir}", self.outdir).replace("{name}", self.name)

    def text(self, value: Any, is_path: bool) -> str:
        if isinstance(value, bool):
            raise EmitError("a yes/no value was given for a setting that takes text")
        if isinstance(value, float):
            text = repr(value)
        else:
            text = str(value)
        text = self.expand(text)
        if is_path and text and text not in PLACEHOLDERS:
            text = self.absolute(text)
        return text


def _is_path(rec: Record) -> bool:
    if rec.id in _NOT_PATH_IDS:
        return False
    return rec.type in ("path", "path_list") or rec.id in _PATH_STR_IDS


def _flags_for(rec: Record, workflow: str) -> List[str]:
    per = rec.cli.get("per_command", {}).get(workflow)
    return list(per["flags"]) if per else list(rec.cli["flags"])


def _bool_flag(rec: Record, workflow: str, value: bool) -> Optional[str]:
    flags = _flags_for(rec, workflow)
    wanted = rec.cli.get("positive_flag") if value else rec.cli.get("inverse")
    if not wanted:
        return None
    return wanted if wanted in flags else flags[0]


def _threads_tokens(intent: Any) -> Optional[List[str]]:
    intent = parse_threads(intent)
    if intent == "auto":
        return None
    if isinstance(intent, str):
        return [THREADS_PLACEHOLDER]
    return [str(intent)]


def _groups_for_option(
    rec: Record, workflow: str, value: Any, ctx: _Ctx, warnings: List[str],
) -> List[List[str]]:
    """Flag groups for one option value (an empty list when it needs no flag)."""
    flag = _flags_for(rec, workflow)[0]
    if rec.type == "threads":
        tokens = _threads_tokens(value)
        return [[flag] + tokens] if tokens else []
    if rec.type == "bool":
        chosen = _bool_flag(rec, workflow, bool(value))
        if chosen is None:
            if not values_equal(bool(value), rec.cli.get("bool_default")):
                warnings.append("--%s cannot be set to %s: the command line has no flag for that" % (rec.id, bool(value)))
            return []
        return [[chosen]]
    is_path = _is_path(rec)
    if isinstance(value, (list, tuple)):
        items = [ctx.text(v, is_path) for v in value]
        if not items:
            return []
        if rec.cli["action"] == "append":
            return [[flag, item] for item in items]
        return [[flag] + items]
    return [[flag, ctx.text(value, is_path)]]


def _catalogue_order(state: WizardState) -> Dict[str, int]:
    return {r.id: i for i, r in enumerate(state.catalogue.records)}


# ---------------------------------------------------------------------------------- config TOML

def _config_comment(state: WizardState, section: str, key: str) -> str:
    rec = state.catalogue.by_config(section, key)
    if rec is not None:
        default = state.defaults().get(rec.id)
        default_text = tomlw.format_value(default.value) if default is not None and default.value is not None else "not set"
        reason = rec.label or rec.user_status_note or rec.id
        return "%s: default %s; changed in this run" % (reason, default_text)
    default_text = tomlw.format_value(code_only_default(key)) if code_only_default(key) is not None else "not set"
    return "%s: default %s; changed in this run" % (key, default_text)


def build_config_toml(state: WizardState, fillet_version: str = "", defaults_sha256: str = "") -> Optional[str]:
    """The ``--config`` file for the TOML-only keys that differ from the defaults (None when none do)."""
    changed = state.changed_config()
    if not changed:
        return None
    comments: Dict[Tuple[str, ...], str] = {}
    cat = state.catalogue
    for section, values in changed.items():
        for key in values:
            rec = cat.by_config(section, key)
            if rec is not None and (rec.cli is not None or rec.is_quick_lca):
                raise EmitError("`%s.%s` has a command-line flag and must not be written to a config file" % (section, key))
            comments[tuple(section.split(".")) + (key,)] = _config_comment(state, section, key)
    header = ["Fillet settings that differ from the shipped defaults (default_config.toml)."]
    if fillet_version:
        header.append("Fillet version: %s" % fillet_version)
    if defaults_sha256:
        header.append("default_config.toml sha256: %s" % defaults_sha256)
    header.append("Generated by the Fillet launch wizard from the run profile; edit the profile, not this file.")
    return tomlw.dumps(_nest_config(changed), header="\n".join(header), comments=comments)


# --------------------------------------------------------------------------------- main builder

def _fillet_facts() -> Tuple[str, str]:
    from . import provenance
    facts = provenance.static_facts()
    return facts["fillet_version"], facts["defaults_sha256"]


def build_invocation(
    state: WizardState,
    *,
    folder: Optional[str] = None,
    sheet: Optional[Sheet] = None,
    force_yes: Optional[bool] = None,
    base_dir: Optional[str] = None,
) -> Invocation:
    """The command for *state*.

    *folder* is where the generated files will live (it names the ``--config`` and edited-sheet
    paths); *base_dir* is what relative paths in the state resolve against (default: the profile's
    folder, else *folder*). *force_yes* overrides the rule "detached launch methods pass --yes".
    """
    workflow = state.workflow
    folder = os.path.abspath(folder) if folder else artifact_folder(state)
    base = base_dir or (os.path.dirname(os.path.abspath(state.profile_path)) if state.profile_path else folder)
    ctx = _Ctx(state, base)
    name = safe_name(state.name)
    env = {str(k): str(v) for k, v in dict(state.launch.get("env") or {}).items()}
    python = launch_python(state)
    if workflow == PREPARE_WORKFLOW:
        return _build_prepare(state, ctx, folder, name, env, python)
    if workflow == SITE_WORKFLOW:
        return _build_site(state, ctx, folder, name, env, python)
    if workflow not in RUN_WORKFLOWS:
        raise EmitError("unknown workflow %r" % workflow)

    inv = Invocation(workflow=workflow, argv=[], env=env, python=python, name=name, folder=folder, outdir=ctx.outdir)
    cat = state.catalogue
    values: Dict[str, Any] = dict(state.options)
    from . import simgrade
    simgrade.strip_for_blind_run(values, state)           # a blind simulation run is made without the truth (graded later)
    # Detached runs have nobody to confirm a prompt, so --yes is part of the command.
    want_yes = force_yes if force_yes is not None else launch_method(state) in DETACHED_METHODS
    yes_rec = cat.find("yes")
    if want_yes and yes_rec is not None and yes_rec.applies_to(workflow):
        values["yes"] = True
    inv.config_toml = build_config_toml(state, *_fillet_facts())
    if inv.config_toml is not None:
        inv.config_path = os.path.join(folder, "%s.config.toml" % name)
        if values.get("config") not in (None, inv.config_path):
            inv.warnings.append("the --config file chosen in the wizard is replaced by the generated settings file")
        values["config"] = inv.config_path
    if sheet is not None and sheet.edited and workflow == "batch":
        inv.sheet_tsv = sheet_to_tsv(sheet)
        inv.sheet_path = os.path.join(folder, "%s.batch_metadata.tsv" % name)
        values["metadata"] = inv.sheet_path
    if workflow == "batch":
        _add_region(state, inv, values, sheet, folder, name)

    order = _catalogue_order(state)
    for rid in sorted(values, key=lambda k: (order.get(k, 10 ** 9), k)):
        rec = cat.find(rid)
        if rec is None or rec.scope != "run" or rec.cli is None:
            continue
        if not rec.applies_to(workflow):
            inv.warnings.append("--%s does not apply to %s and was left out" % (rec.id, workflow))
            continue
        inv.groups.extend(_groups_for_option(rec, workflow, values[rid], ctx, inv.warnings))
    inv.threads_intent = parse_threads(state.options.get("threads", "auto"))
    inv.argv = list(FILLET_MODULE_ARGS) + [workflow] + [tok for g in inv.groups for tok in g]
    return inv


def _add_region(state: WizardState, inv: Invocation, values: Dict[str, Any], sheet: Optional[Sheet],
                folder: str, name: str) -> None:
    """The Map step's region: write it next to the script, pass it with --plausibility-region and (when wanted) plan the
    plausibility pre-step. A region that is saved but switched off, or has a blocking problem, adds nothing."""
    from . import mapmodel, prebuild
    saved = mapmodel.saved_region(state)
    region = mapmodel.region_in_use(state)
    if region is None:
        if saved is not None and values.get("plausibility-region") is None:
            why = "switched off" if not state.wizard_ui.get(mapmodel.UI_USE_REGION, True) else "not usable (%s)" % " ".join(
                saved.problems_blocking())
            inv.warnings.append("the plausibility region saved on the Map step is %s, so each sample keeps its own point and radius" % why)
        return
    if values.get("plausibility-region") not in (None, ""):
        inv.warnings.append("the --plausibility-region file chosen in the wizard is replaced by the region drawn on the Map step")
    table = None
    if sheet is not None:
        table = (list(sheet.columns), [list(r) for r in sheet.rows])
    else:
        path = state.options.get("metadata")
        try:
            if path and os.path.isfile(os.path.expanduser(str(path))):
                read = read_sheet(os.path.expanduser(str(path)))
                table = (list(read.columns), [list(r) for r in read.rows])
        except (SheetError, OSError):
            table = None
    if table is not None:
        try:
            mapmodel.attach_check_points(state, region, *table)
        except Exception:                          # noqa: BLE001 - without the sites the shape is simply not cross-checked
            region.check_points = []
    note = region.wkt_note()
    if note:
        inv.warnings.append(note)
    inv.region_json = mapmodel.region_file_text(region)
    inv.region_path = os.path.join(folder, mapmodel.region_file_name(name))
    values["plausibility-region"] = inv.region_path
    if not mapmodel.prestep_wanted(state):
        return
    if table is None:
        inv.warnings.append("the plausibility pre-step was left out: the sample sheet could not be read")
        return
    try:
        jobs = mapmodel.prestep_jobs(state, *table)
    except Exception as exc:                       # noqa: BLE001 - a bad optional pre-step must not block the save
        inv.warnings.append("the plausibility pre-step was left out: %s" % exc)
        return
    if not jobs:
        return
    inv.prestep_path = os.path.join(folder, mapmodel.default_jobs_name(name))
    inv.prestep_json = prebuild.jobs_text(jobs)


# ------------------------------------------------------------------------------------ prepare

# Approximate free space (GB) a step needs on the target folder; planning numbers, shown to the user.
PREPARE_DISK_GB = {"taxonomy": 5, "nt": 700, "index": 20, "check": 0}
KRAKEN_DISK_GB = {"workstation": 400, "server": 1400, "hpc": 1500}


def _prepare_value(state: WizardState, option: str) -> Any:
    return state.get_option("prepare." + option)


def _build_prepare(state: WizardState, ctx: _Ctx, folder: str, name: str, env: Dict[str, str], python: str) -> Invocation:
    def path(option: str) -> Optional[str]:
        value = state.options.get("prepare." + option)
        return ctx.text(value, True) if value not in (None, "") else None

    tax, nt, kdb = path("taxonomy-outdir"), path("outdir"), path("db-dir")
    steps: List[Step] = []
    index_file = path("output") or ((nt + "/nt_accession_index.tsv.gz") if nt else None)

    if tax and not _prepare_value(state, "skip-taxonomy"):
        groups = [["--outdir", tax]]
        if not _prepare_value(state, "date-subdir"):
            groups.append(["--no-date-subdir"])
        if _prepare_value(state, "keep-tarball"):
            groups.append(["--keep-tarball"])
        steps.append(Step("taxonomy", "Step 1: download the NCBI taxonomy", "update-taxonomy", groups, target=tax))
    if nt:
        steps.append(Step("nt", "Step 2: download the NT BLAST database", "download-nt", [
            ["--outdir", nt], ["--skip-taxonomy"], ["--skip-index"], ["--skip-healthcheck"]], target=nt))
        if not _prepare_value(state, "skip-index"):
            groups = [["--blast-db-dir", nt]]
            if path("output"):
                groups.append(["--output", path("output") or ""])
            steps.append(Step("index", "Step 3: build the NT accession index", "build-nt-index", groups, target=nt,
                              extra={"file": index_file or ""}))
        if not _prepare_value(state, "skip-healthcheck"):
            groups = [["--blast-db-dir", nt]]
            if path("accession-index"):
                groups.append(["--accession-index", path("accession-index") or ""])
            for option in ("db-name", "sample-size", "mismatch-threshold", "seed", "per-volume-samples", "volume-workers"):
                if ("prepare." + option) in state.options:
                    groups.append(["--" + option, str(state.options["prepare." + option])])
            steps.append(Step("check", "Step 4: check the NT database for damaged volumes", "check-db", groups, target=nt))
    if kdb:
        blast = path("blast-db-dir") or nt
        accession = path("accession-index") or index_file
        nodes = path("nodes") or NODES_PLACEHOLDER
        if nodes == NODES_PLACEHOLDER and not tax:
            raise EmitError("building the Kraken database needs a taxonomy folder or the path to nodes.dmp")
        if not blast or not accession:
            raise EmitError("building the Kraken database needs the NT folder (or --blast-db-dir and --accession-index)")
        tier = str(_prepare_value(state, "build-tier") or "server")
        groups = [["--db-dir", kdb], ["--blast-db-dir", blast], ["--nodes", nodes], ["--accession-index", accession],
                  ["--build-tier", tier]]
        kraken_extra = {"tier": tier, "nodes_dir": tax or ""}
        if _prepare_value(state, "auto-name-db-dir"):
            groups.append(["--auto-name-db-dir"])
            kraken_extra["auto_name"] = "1"
            kraken_extra["blast_dir"] = blast
        for option, flag in (("db-name-prefix", "--db-name-prefix"), ("db-name-suffix", "--db-name-suffix")):
            if state.options.get("prepare." + option):
                expanded = ctx.expand(str(state.options["prepare." + option]))
                groups.append([flag, expanded])
                kraken_extra[option.split("-")[-1]] = expanded          # "prefix" / "suffix"
        tokens = _threads_tokens(state.options.get("prepare.threads", "auto"))
        if tokens:
            groups.append(["--threads"] + tokens)
        if not _prepare_value(state, "work-on-disk"):
            groups.append(["--no-work-on-disk"])
        if _prepare_value(state, "force"):
            groups.append(["--force"])
        steps.append(Step("kraken", "Step 5: build the KrakenUniq screening database", "build-kraken-db", groups,
                          target=kdb, extra=kraken_extra))
    if not steps:
        raise EmitError("no database-preparation step is selected: give at least a taxonomy, NT or Kraken folder")
    inv = Invocation(workflow=PREPARE_WORKFLOW, argv=[], env=env, python=python, name=name, folder=folder,
                     outdir=nt or kdb or tax or "", steps=steps)
    inv.threads_intent = parse_threads(state.options.get("prepare.threads", "auto"))
    return inv


# ---------------------------------------------------------------------------------------------- site

# Catalogue options of the site command that the site model itself writes (everything else is passed through).
_SITE_MODEL_IDS = frozenset((
    "site.point", "site.bbox", "site.precision", "site.radius-km", "site.age-years", "site.taxa", "site.out",
    "site.gbif", "site.palaeo", "site.nodes", "site.names",
))


def site_spec(state: WizardState, base_dir: str = "") -> "sitegeo.SiteSpec":
    """The :class:`~fillet.wizard.sitegeo.SiteSpec` a site-preparation state describes.

    The taxonomy files come from the site options, else from the profile's database choice (``nodes`` / ``names``).
    """
    ctx = _Ctx(state, base_dir or artifact_folder(state))

    def path(*ids: str) -> Optional[str]:
        for rid in ids:
            value = state.options.get(rid)
            if value not in (None, ""):
                return ctx.text(value, True)
        return None

    table = dict(state.site)
    if not str(table.get("name") or "").strip():
        table["name"] = state.name
    spec = sitegeo.spec_from_table(table, nodes=path("site.nodes", "nodes"), names=path("site.names", "names"))
    use_gbif = spec.use_gbif and bool(state.options.get("site.gbif", True))
    use_palaeo = spec.use_palaeo and bool(state.options.get("site.palaeo", True))
    return spec.replace(use_gbif=use_gbif, use_palaeo=use_palaeo)


def _build_site(state: WizardState, ctx: _Ctx, folder: str, name: str, env: Dict[str, str], python: str) -> Invocation:
    try:
        spec = site_spec(state, ctx.base)
    except (TypeError, ValueError) as exc:
        raise EmitError("the site description cannot be read: %s" % exc) from None
    paths = sitegeo.output_paths(folder, spec.name or name)
    warnings: List[str] = []
    extra: List[List[str]] = []
    cat = state.catalogue
    order = _catalogue_order(state)
    for rid in sorted(state.options, key=lambda k: (order.get(k, 10 ** 9), k)):
        rec = cat.find(rid)
        if rec is None or rec.scope != "site" or rec.id in _SITE_MODEL_IDS or rec.cli is None:
            continue
        extra.extend(_groups_for_option(rec, "plausibility", state.options[rid], ctx, warnings))
    try:
        groups = sitegeo.plausibility_groups(spec, paths["table"], extra)
    except ValueError as exc:
        raise EmitError(str(exc)) from None
    step = Step("site", "Build the site plausibility table", "plausibility", groups, target=folder,
                extra={"table": paths["table"], "name": sitegeo.slug(spec.name or name), "id": sitegeo.registry_id(spec.name or name),
                       "note": sitegeo.registry_note(spec)})
    inv = Invocation(workflow=SITE_WORKFLOW, argv=[], env=env, python=python, name=name, folder=folder,
                     outdir=folder, steps=[step], warnings=warnings)
    return inv
