"""Validation of a wizard state: one function, three tiers, one report.

``validate(state, tiers)`` composes Fillet's own checks rather than re-implementing them:

* the command line is built with :func:`fillet.wizard.emit.build_invocation` and parsed with the real
  argparse tree (parse errors become an issue, nothing is printed);
* the argument guards of ``fillet batch`` / ``metagenome`` / ``classify`` come from
  :mod:`fillet.preflight_guards`, the batch sheet is read with ``load_batch_metadata`` and checked with
  ``validate_batch_metadata`` and ``batch.validate_sample_options``, plausibility inputs with
  ``palaeo_geo.validate_researcher_inputs`` (through the guards);
* option-level rules (types, ranges, choices, ``depends_on``, ``conflicts`` and the ``rules`` list) are read
  from the catalogue, so help text and checks cannot drift apart;
* files, databases, dates, disk, host and tools are checked by :mod:`fillet.wizard.preflight`.

Tiers: ``cheap`` (no file reads beyond stat), ``medium`` (reads sheets and file heads, inspects database
folders and manifests) and ``heavy`` (runs ``blastdbcmd`` and the version probe; only on request).
Nothing here is interactive and nothing is written: a sheet edited in memory is parsed from a temporary
file that is removed again.

Catalogue ``rules`` grammar (one string each): ``exists``, ``is_file``, ``is_dir``, ``readable``,
``writable_parent``, ``fastq``, ``kraken_db``, ``last_db_prefix``, ``not_nt_index``, ``no_check`` (path
options that may legitimately not exist yet), ``le:<id>``, ``ge:<id>``, ``requires:<id>[|<id>...]`` (at
least one of them must have a value) and ``warn_if:<test>`` with test ``set``, ``==<value>`` or
``!=<value>``. ``depends_on`` and ``conflicts`` entries carry ``{id, when}`` (``when`` is ``true``,
``false``, ``set``, ``unset``, ``==<value>`` or ``!=<value>``) and conflicts a ``message``.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import copy
import functools
import os
import re
import tempfile
import time
import warnings
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

from . import preflight, sitegeo
from .catalogue import PREPARE_WORKFLOW, PREPARE_WORKFLOWS, SITE_WORKFLOW, Catalogue, Record
from .emit import (EmitError, artifact_folder, site_spec, Invocation, Sheet, build_invocation, read_sheet, resolve_placeholders, resolve_thread_percent,
                   sheet_to_tsv)
from .issues import (  # noqa: F401  (re-exported: the documented public names)
    ALL_TIERS, CODES, DEFAULT_TIERS, PAGES, TIER_CHEAP, TIER_HEAVY, TIER_MEDIUM, Issue, Report, issue, make_report,
)
from .state import ImportMessage, WizardState, parse_threads, thread_warnings

# Input files and folders whose existence is checked for every option that is set. Output paths and
# names that are created by the run (outdir, log file, prefixes, caches) are deliberately absent.
EXISTS_IDS = frozenset((
    "bam", "depth-file", "input", "query", "query-fasta", "sample-sheet", "config", "custom-ref-fasta",
    "custom-ref-taxid-map", "nt-index", "taxid-file", "taxonomy-tsv", "fossil-table", "regional-taxa",
    "last-train-file", "palynology-table", "contaminants-file", "simulation-ground-truth-manifest",
    "simulation-metadata", "simulation-nt-index", "maf", "acc2taxid", "plausible-taxa", "never-implausible",
    "captive-prone", "fastq-r1", "fastq-r2", "metadata", "nodes", "names",
))
# These have their own, richer checks elsewhere in the module.
_HANDLED_ELSEWHERE = frozenset(("metadata", "nodes", "names", "fastq-r1", "fastq-r2", "plausible-taxa",
                                "never-implausible", "captive-prone"))
HEAVY_TIMEOUT_S = 90

_STATUS_NOTE_FALLBACK = "this setting is not part of the validated Fillet settings"


# ------------------------------------------------------------------------------------- helpers

def _page_of(rec: Optional[Record], default: str = "advanced") -> str:
    return (rec.page if rec is not None and rec.page else default) or default


def _empty(value: Any) -> bool:
    return value is None or value == "" or value == [] or value == ()


def _truthy_set(value: Any) -> bool:
    return not _empty(value) and value is not False


def _literal(text: str) -> Any:
    low = text.strip().lower()
    if low in ("true", "false"):
        return low == "true"
    try:
        return int(text)
    except ValueError:
        pass
    try:
        return float(text)
    except ValueError:
        return text.strip()


def _same(value: Any, wanted: Any) -> bool:
    if isinstance(wanted, bool) or isinstance(value, bool):
        return isinstance(value, bool) and isinstance(wanted, bool) and value == wanted
    if isinstance(wanted, (int, float)) and isinstance(value, (int, float)):
        return float(value) == float(wanted)
    return str(value) == str(wanted)


def matches(value: Any, when: str) -> bool:
    """Evaluate a ``when`` test (see the module docstring) against an option value."""
    test = (when or "true").strip()
    low = test.lower()
    if low == "true":
        return value is True
    if low == "false":
        return value is False
    if low == "set":
        return _truthy_set(value)
    if low == "unset":
        return not _truthy_set(value)
    if test.startswith("=="):
        return _same(value, _literal(test[2:]))
    if test.startswith("!="):
        return not _same(value, _literal(test[2:]))
    raise ValueError("unknown condition %r" % when)


def _value_problem(rec: Record, value: Any) -> Tuple[Optional[str], Optional[str]]:
    """(issue code, explanation) when *value* cannot be a value of *rec*, else (None, None)."""
    kind = rec.type
    if kind == "bool":
        return (None, None) if isinstance(value, bool) else ("OPTION_TYPE", "expected yes or no")
    if kind in ("int", "float"):
        ok = isinstance(value, (int, float)) and not isinstance(value, bool)
        if kind == "int" and ok and isinstance(value, float) and not value.is_integer():
            ok = False
        if not ok:
            return "OPTION_TYPE", "expected a %s" % ("whole number" if kind == "int" else "number")
        rng = rec.range or {}
        if "min" in rng and value < rng["min"]:
            return "OPTION_RANGE", "%s is below the minimum %s" % (value, rng["min"])
        if "max" in rng and value > rng["max"]:
            return "OPTION_RANGE", "%s is above the maximum %s" % (value, rng["max"])
        return None, None
    if kind == "choice":
        if rec.choices and value not in rec.choices:
            return "OPTION_CHOICE", "%r is not one of: %s" % (value, ", ".join(str(c) for c in rec.choices))
        return None, None
    if kind in ("str_list", "path_list"):
        return (None, None) if isinstance(value, (list, tuple)) else ("OPTION_TYPE", "expected a list")
    if kind in ("str", "path"):
        # A few options take one value in one command and several in another, so a list of text is accepted too.
        ok = isinstance(value, str) or (isinstance(value, (list, tuple)) and all(isinstance(v, str) for v in value))
        return (None, None) if ok else ("OPTION_TYPE", "expected text")
    return None, None


@functools.lru_cache(maxsize=1)
def _quiet_parser() -> argparse.ArgumentParser:
    """The real argparse tree with ``error``/``exit`` turned into exceptions and printing disabled."""
    from fillet import cli

    parser = cli.build_parser()

    def _error(message: str) -> None:
        raise _ParseRejected(message)

    def _exit(status: int = 0, message: Optional[str] = None) -> None:
        raise _ParseRejected((message or "").strip() or "the arguments were rejected")

    def _quiet(self: Any, *args: Any, **kwargs: Any) -> None:
        return None

    stack = [parser]
    while stack:
        node = stack.pop()
        node.error = _error          # type: ignore[assignment]
        node.exit = _exit            # type: ignore[assignment]
        node._print_message = _quiet.__get__(node)   # type: ignore[assignment]
        for action in node._actions:
            if isinstance(action, argparse._SubParsersAction):
                stack.extend(action.choices.values())
    return parser


class _ParseRejected(Exception):
    """argparse refused the command line (message is argparse's own text)."""


def parse_cli_args(cli_args: Sequence[str]) -> argparse.Namespace:
    """Parse *cli_args* (``[workflow, flags...]``) with the real parser; raises :class:`_ParseRejected`."""
    from fillet import cli
    parser = _quiet_parser()
    try:
        return parser.parse_args(cli._normalize_negative_valued_args(list(cli_args)))
    except SystemExit as exc:  # pragma: no cover - error/exit are replaced, this is a safety net
        raise _ParseRejected("the arguments were rejected (exit %s)" % exc.code) from exc


def _resolve_for_parse(argv: Sequence[str], threads_intent: Any = None, cpu_count: Optional[int] = None) -> List[str]:
    """Replace the thread/nodes placeholders so the parser sees ordinary values.

    A percentage thread setting is resolved the way ``fillet run`` resolves it on this computer, so
    the shared guards (for example the ``--threads-per-sample`` no-effect warning) see the real count.
    """
    threads = 4
    text = str(threads_intent if threads_intent is not None else "").strip()
    if text.endswith("%") and text[:-1].isdigit():
        threads = resolve_thread_percent(int(text[:-1]), cpu_count or os.cpu_count() or 1)
    return resolve_placeholders(argv, threads=threads, nodes="nodes.dmp")


# ------------------------------------------------------------------------- profile + options

def _profile_issues(state: WizardState) -> List[Issue]:
    out: List[Issue] = []
    if state.read_only:
        out.append(issue("PROFILE_READ_ONLY", "this profile was written by a newer Fillet (spec %s) and is read-only" % state.spec_version,
                         source="profile"))
    for msg in state.messages:
        out.append(_message_issue(msg, state))
    recorded = state.provenance.get("defaults_sha256")
    if recorded and recorded != "unknown":
        from . import provenance
        now = provenance.defaults_sha256()
        if now != "unknown" and now != recorded:
            out.append(issue("DEFAULTS_CHANGED",
                             "the installed default settings (default_config.toml) differ from the ones this profile was saved with; "
                             "settings the profile leaves at their default may now behave differently",
                             source="profile", fix="review the changed settings on the Review page"))
    return out


def _message_issue(msg: ImportMessage, state: WizardState) -> Issue:
    text = msg.message
    if msg.code == "unknown_key":
        code = "CONFIG_UNKNOWN_KEY" if "is not a Fillet setting" in text else "PROFILE_UNKNOWN_KEY"
        return issue(code, text, page="advanced", field=msg.key, source="profile",
                     severity="warning", fix=("did you mean `%s`?" % msg.suggestion) if msg.suggestion else None)
    if msg.code == "bad_value":
        return issue("PROFILE_ERROR", text, page="advanced", field=msg.key, source="profile")
    if msg.code == "composite_trap":
        return issue("CONFIG_QUICK_KEY_TRAP", text, page="key-decisions", field="min-composite-authenticity", source="profile")
    sev = {"error": "PROFILE_ERROR", "warning": "PROFILE_WARNING"}.get(msg.severity, "PROFILE_NOTE")
    return issue(sev, text, page="review", source="profile")


def _effective(state: WizardState, ns: Optional[argparse.Namespace], rec: Record) -> Any:
    """Effective value of *rec* in the wizard's own terms (yes/no options use the positive meaning).

    Paths come from the parsed command line, where they are already absolute; everything else comes
    from the state, which resolves the effective default.
    """
    if ns is not None and rec.cli is not None and rec.type in ("path", "path_list"):
        dest = rec.dest_for(state.workflow)
        if dest and hasattr(ns, dest):
            return getattr(ns, dest)
    try:
        return state.get_option(rec.id)
    except KeyError:
        return None


def _paths_of(value: Any) -> List[str]:
    if _empty(value):
        return []
    if isinstance(value, (list, tuple)):
        return [str(v) for v in value if not _empty(v)]
    return [str(value)]


def _path_rule_issues(rec: Record, rule: str, paths: Sequence[str], tiers: Sequence[str], state: WizardState,
                      ns: Optional[argparse.Namespace]) -> List[Issue]:
    out: List[Issue] = []
    page = _page_of(rec)
    for path in paths:
        if rule in ("exists", "is_file", "is_dir", "readable"):
            if not os.path.exists(path):
                out.append(issue("OPTION_PATH_MISSING", "%s does not exist" % path, page=page, field=rec.id, source="catalogue"))
                continue
            if rule == "is_file" and not os.path.isfile(path):
                out.append(issue("OPTION_PATH_KIND", "%s is not a file" % path, page=page, field=rec.id, source="catalogue"))
            elif rule == "is_dir" and not os.path.isdir(path):
                out.append(issue("OPTION_PATH_KIND", "%s is not a folder" % path, page=page, field=rec.id, source="catalogue"))
            elif rule == "readable" and not os.access(path, os.R_OK):
                out.append(issue("OPTION_PATH_UNREADABLE", "%s cannot be read" % path, page=page, field=rec.id, source="catalogue"))
        elif rule == "writable_parent":
            anchor = preflight.nearest_existing_parent(path)
            if not os.access(anchor, os.W_OK | os.X_OK):
                out.append(issue("OUTDIR_PARENT_NOT_WRITABLE", "%s cannot be created because %s is not writable" % (path, anchor),
                                 page=page, field=rec.id, source="catalogue"))
        elif rule == "not_nt_index":
            out.extend(preflight.check_uniqueness_index(path, field=rec.id))
        elif rule == "fastq" and TIER_MEDIUM in tiers:
            out.extend(preflight.check_fastq(path, field=rec.id))
        elif rule == "kraken_db" and TIER_MEDIUM in tiers:
            screener = _screener(state, ns)
            out.extend(preflight.check_kraken_db(path, screener, field=rec.id))
        elif rule == "last_db_prefix" and TIER_MEDIUM in tiers:
            out.extend(preflight.check_last_db_prefix(path, field=rec.id))
    return out


def _screener(state: WizardState, ns: Optional[argparse.Namespace]) -> str:
    value = getattr(ns, "screener", None) if ns is not None else None
    if not value:
        try:
            value = state.get_option("screener")
        except KeyError:
            value = None
    return str(value or "auto")


def _numeric(value: Any) -> Optional[float]:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    return float(value)


def _option_issues(state: WizardState, ns: Optional[argparse.Namespace], tiers: Sequence[str]) -> List[Issue]:
    """Catalogue-driven checks of every option the user set."""
    cat = state.catalogue
    workflow = state.workflow
    out: List[Issue] = []
    for rid, value in state.options.items():
        rec = cat.find(rid)
        if rec is None or rec.scope == "sample":
            out.append(issue("OPTION_UNKNOWN", "`%s` is not a Fillet option" % rid, page="advanced", field=rid, source="catalogue"))
            continue
        page = _page_of(rec)
        if not rec.applies_to(workflow):
            out.append(issue("OPTION_NOT_FOR_WORKFLOW", "--%s does not apply to %s and is left out of the command" % (rec.id, workflow),
                             page=page, field=rec.id, source="catalogue"))
            continue
        if rec.type == "threads":
            continue
        code, why = _value_problem(rec, value)
        if code:
            out.append(issue(code, "--%s: %s" % (rec.id, why), page=page, field=rec.id, source="catalogue"))
            continue
        out.extend(_status_issues(rec, value, page, workflow))
        out.extend(_relation_issues(state, ns, cat, rec, value, page))
        rules = list(rec.rules or [])
        paths = _paths_of(_effective(state, ns, rec)) if rec.type in ("path", "path_list") else []
        if rec.type in ("path", "path_list") and rec.id in EXISTS_IDS and rec.id not in _HANDLED_ELSEWHERE \
                and "no_check" not in rules and not any(r in ("exists", "is_file", "is_dir") for r in rules):
            rules.append("exists")
        for rule in rules:
            out.extend(_rule_issues(state, ns, cat, rec, value, rule, paths, tiers, page))
    return out


def _status_issues(rec: Record, value: Any, page: str, workflow: str = "") -> List[Issue]:
    out: List[Issue] = []
    note = rec.user_status_note or _STATUS_NOTE_FALLBACK
    if workflow and workflow in (rec.inert_in or []):
        out.append(issue("OPTION_UNWIRED", "--%s has no effect in %s: %s" % (rec.id, workflow, note), page=page, field=rec.id,
                         source="catalogue"))
    elif rec.status == "unwired":
        if rec.id == "threads-per-sample":
            return out    # reported by the shared guard with its own wording
        out.append(issue("OPTION_UNWIRED", "--%s has no effect: %s" % (rec.id, note), page=page, field=rec.id, source="catalogue"))
    elif rec.status == "experimental":
        out.append(issue("OPTION_EXPERIMENTAL", "--%s is experimental: %s" % (rec.id, note), page=page, field=rec.id, source="catalogue"))
    elif rec.status == "deprecated":
        out.append(issue("OPTION_DEPRECATED", "--%s is set but deprecated: %s" % (rec.id, note), page=page, field=rec.id,
                         source="catalogue", fix="remove it from the run (reset it to the default) unless you need the old behaviour"))
    elif rec.status == "opt-in":
        out.append(issue("OPTION_OPT_IN", "--%s is not part of the validated settings" % rec.id, page=page, field=rec.id, source="catalogue"))
    return out


def _relation_issues(state: WizardState, ns: Optional[argparse.Namespace], cat: Catalogue, rec: Record, value: Any,
                     page: str) -> List[Issue]:
    out: List[Issue] = []
    for dep in rec.depends_on or []:
        other = cat.find(dep.get("id", ""))
        if other is None:
            continue
        if not matches(_effective(state, ns, other), dep.get("when", "true")):
            out.append(issue("OPTION_DEPENDS", "--%s has no effect unless --%s is %s" % (rec.id, other.id, dep.get("when", "true")),
                             page=page, field=rec.id, source="catalogue"))
    for con in rec.conflicts or []:
        other = cat.find(con.get("id", ""))
        if other is None:
            continue
        if matches(_effective(state, ns, other), con.get("when", "true")):
            message = con.get("message") or "--%s cannot be used together with --%s" % (rec.id, other.id)
            out.append(issue("OPTION_CONFLICT", message, page=page, field=rec.id, source="catalogue"))
    return out


def _rule_issues(state: WizardState, ns: Optional[argparse.Namespace], cat: Catalogue, rec: Record, value: Any, rule: str,
                 paths: Sequence[str], tiers: Sequence[str], page: str) -> List[Issue]:
    if rule.startswith(("le:", "ge:")):
        other = cat.find(rule[3:])
        if other is None:
            return []
        if rule.startswith("ge:") and other.id in state.options and ("le:" + rec.id) in (other.rules or []):
            return []    # the other option's own le: rule reports this pair
        mine, theirs = _numeric(_effective(state, ns, rec)), _numeric(_effective(state, ns, other))
        if mine is None or theirs is None:
            return []
        broken = mine > theirs if rule.startswith("le:") else mine < theirs
        if broken:
            word = "at most" if rule.startswith("le:") else "at least"
            return [issue("OPTION_LIMIT", "--%s (%s) must be %s --%s (%s)" % (rec.id, mine, word, other.id, theirs),
                          page=page, field=rec.id, source="catalogue")]
        return []
    if rule.startswith("requires:"):
        from . import simgrade
        if rec.id in simgrade.GRADING_OPTIONS and simgrade.is_blind(state):
            return []         # a blind run is made without the grading options; they are used later by score-simulation
        wanted = [cat.find(x) for x in rule[9:].split("|")]
        wanted = [w for w in wanted if w is not None]
        if wanted and not any(_truthy_set(_effective(state, ns, w)) for w in wanted):
            names = " or ".join("--" + w.id for w in wanted)
            return [issue("OPTION_REQUIRES", "--%s needs %s" % (rec.id, names), page=page, field=rec.id, source="catalogue")]
        return []
    if rule.startswith("warn_if:"):
        test = rule[8:]
        if matches(value, test):
            reason = rec.risk or rec.user_status_note or _STATUS_NOTE_FALLBACK
            return [issue("OPTION_RISKY_VALUE", "--%s: %s" % (rec.id, reason), page=page, field=rec.id, source="catalogue")]
        return []
    if rule in ("exists", "is_file", "is_dir", "readable", "writable_parent", "not_nt_index", "fastq", "kraken_db",
                "last_db_prefix"):
        return _path_rule_issues(rec, rule, paths, tiers, state, ns)
    if rule == "no_check":
        return []
    return [issue("CHECK_INTERNAL_ERROR", "--%s has the unknown rule %r in the catalogue" % (rec.id, rule),
                  page=page, field=rec.id, source="catalogue")]


def _threads_issues(state: WizardState, cpu_count: Optional[int]) -> List[Issue]:
    out: List[Issue] = []
    for rid in ("threads", "prepare.threads"):
        if rid not in state.options:
            continue
        try:
            intent = parse_threads(state.options[rid])
        except ValueError as exc:
            out.append(issue("THREADS_INVALID", str(exc), page="compute", field=rid, source="catalogue"))
            continue
        for text in thread_warnings(intent, cpu_count):
            out.append(issue("THREADS_ABOVE_80PCT", text, page="compute", field=rid, source="catalogue",
                             fix="leave threads on auto, or choose a lower number or percentage"))
    return out


# ---------------------------------------------------------------------------- command line + guards

_REQUIRED_FIELDS = {"--metadata": ("metadata", "samples"), "--outdir": ("outdir", "compute"), "--nodes": ("nodes", "databases")}


def _classify_guard(text: str, plaus: Optional[str]) -> Issue:
    """Give a guard message its stable code, page and field (the message text is left exactly as the guard wrote it)."""
    if plaus is not None and text == plaus:
        return issue("PLAUSIBILITY_INPUT_INVALID", text, page="plausibility", source="guards")
    first_flag = re.match(r"^(--[a-z0-9-]+)", text)
    flag = first_flag.group(1) if first_flag else None
    if text.endswith(" is required"):
        field, page = _REQUIRED_FIELDS.get(flag or "", (None, "review"))
        return issue("INPUT_REQUIRED", text, page=page, field=field, source="guards")
    if "cannot be used as a folder name" in text:
        return issue("SAMPLE_ID_INVALID", text, page="samples", field="sample-id", source="guards")
    if text.startswith("provide one of") or "mutually exclusive" in text:
        return issue("INPUT_COUNT", text, page="samples", source="guards")
    if "shared LAST DB" in text or "shared-DB build path" in text:
        field = flag[2:] if flag else None
        return issue("CONFLICT_SHARED_DB_ONLY", text, page="advanced", field=field, source="guards")
    return issue("GUARD_ERROR", text, source="guards")


def _guard_issues(workflow: str, ns: argparse.Namespace, tiers: Sequence[str]) -> List[Issue]:
    from fillet import preflight_guards as pg
    probe = ns
    if TIER_MEDIUM not in tiers:
        probe = copy.copy(ns)
        for attr, empty in (("plausible_taxa_path", None), ("captive_prone_path", None), ("never_implausible_path", None),
                            ("plausible_taxon", [])):
            if hasattr(probe, attr):
                setattr(probe, attr, empty)
    func = {"batch": pg.batch_guard_errors, "metagenome": pg.metagenome_guard_errors,
            "classify": pg.classify_guard_errors}[workflow]
    errors, warns = func(probe)
    plaus = pg.plausibility_input_error(probe) if TIER_MEDIUM in tiers else None
    out = [_classify_guard(text, plaus) for text in errors]
    for text in warns:
        if "--threads-per-sample" in text:
            out.append(issue("THREADS_PER_SAMPLE_UNWIRED", text, page="advanced", field="threads-per-sample", source="guards"))
        else:
            out.append(issue("GUARD_WARNING", text, source="guards"))
    if TIER_MEDIUM in tiers and plaus is not None and workflow != "batch":
        out.append(issue("PLAUSIBILITY_INPUT_INVALID", plaus, page="plausibility", source="guards"))
    return out


# ------------------------------------------------------------------------------------------ sheet

def _known_platforms() -> frozenset:
    from fillet import batchmeta
    norm = lambda s: s.lower().replace(" ", "").replace("-", "")
    return frozenset(norm(p) for p in list(batchmeta.PLATFORMS) + list(batchmeta._TWO_COLOR))


_SHEET_PATTERNS: Tuple[Tuple[str, str, str], ...] = (
    (r"^(library_id|merged_sample) .* cannot be used as a folder name", "SHEET_BAD_ID", "sheet.library_id"),
    (r"^Duplicate library_id", "SHEET_DUPLICATE_ID", "sheet.library_id"),
    (r"r1_path or bam_path is required", "SHEET_NO_INPUT", "sheet.r1_path"),
    (r"(r1_path|r2_path|bam_path) not found", "SHEET_FILE_MISSING", ""),
    (r"platform is not set", "SHEET_NO_PLATFORM", "sheet.platform"),
    (r"control_type is blank", "SHEET_CONTROL_TYPE", "sheet.control_type"),
    (r"unknown sample_type", "SHEET_SAMPLE_TYPE", "sheet.sample_type"),
    (r"unknown udg_treatment", "SHEET_UDG", "sheet.udg_treatment"),
    (r"must be TRUE/FALSE", "SHEET_SKIP_FLAG", ""),
)


def _sheet_error_issue(text: str, index: Dict[str, int]) -> Issue:
    code, field = "SHEET_ERROR", None
    for pattern, c, f in _SHEET_PATTERNS:
        hit = re.search(pattern, text)
        if hit:
            code, field = c, f or None
            if not f and hit.groups():
                col = hit.group(1)
                field = "sheet." + col
            break
    if code == "SHEET_SKIP_FLAG":
        hit = re.search(r"(skip_\w+) must", text)
        field = "sheet." + hit.group(1) if hit else None
    lid = re.match(r"^([^:]+):", text)
    row = index.get(lid.group(1)) if lid else None
    if code == "SHEET_BAD_ID":
        bad = re.match(r"^(?:library_id|merged_sample) '(.*)' cannot be used as a folder name", text)
        row = index.get(bad.group(1)) if bad else row
    if code == "SHEET_DUPLICATE_ID":
        dup = re.search(r"Duplicate library_id: (.*)$", text)
        row = index.get(dup.group(1)) if dup else None
    return issue(code, text, page="samples", field=field, row=row, source="sheet")


def _load_sheet_file(path: str, sheet: Optional[Sheet]) -> Tuple[Optional[List[Dict[str, Any]]], List[Issue], Optional[str]]:
    """Load the batch sheet (from memory if *sheet* was edited). Returns (samples, issues, path actually read)."""
    from fillet.batchmeta import load_batch_metadata
    issues: List[Issue] = []
    read_path = path
    tmp: Optional[tempfile.TemporaryDirectory] = None
    try:
        if sheet is not None and sheet.edited:
            tmp = tempfile.TemporaryDirectory(prefix="fillet_wizard_sheet_")
            read_path = os.path.join(tmp.name, "sheet.tsv")
            with open(read_path, "w", encoding="utf-8", newline="") as fh:
                fh.write(sheet_to_tsv(sheet))
        elif not os.path.exists(path):
            return None, [issue("SHEET_MISSING", "the batch sheet %s does not exist" % path, page="samples", field="metadata",
                                source="sheet")], None
        samples = load_batch_metadata(read_path)
        return samples, issues, read_path
    except ValueError as exc:
        text = str(exc)
        code = "SHEET_EMPTY" if text.startswith("No data rows") else "SHEET_UNREADABLE"
        return None, [issue(code, "the batch sheet %s: %s" % (path, text), page="samples", field="metadata", source="sheet")], None
    except Exception as exc:  # malformed files can raise anything (short rows, bad Excel, encoding)
        return None, [issue("SHEET_UNREADABLE", "the batch sheet %s cannot be read: %s: %s" % (path, type(exc).__name__, exc),
                            page="samples", field="metadata", source="sheet")], None
    finally:
        if tmp is not None:
            tmp.cleanup()


def _sheet_issues(state: WizardState, ns: argparse.Namespace, sheet: Optional[Sheet], tiers: Sequence[str],
                  stats: Dict[str, float]) -> List[Issue]:
    """Everything that needs the batch sheet (medium tier); ``stats["input_gb"]`` receives the size of the reads."""
    from fillet.batchmeta import validate_batch_metadata
    path = getattr(ns, "metadata", None)
    if not path:
        return []
    samples, out, _read = _load_sheet_file(str(path), sheet)
    if samples is None:
        return out
    if not samples:
        return out + [issue("SHEET_EMPTY", "the batch sheet %s lists no libraries (all rows excluded or blank)" % path,
                            page="samples", field="metadata", source="sheet")]
    first: Dict[str, int] = {}
    for i, s in enumerate(samples):
        first.setdefault(s["library_id"], i)
    stats["input_gb"] = preflight.total_size_gb(
        p for s in samples for p in (s.get("r1_path"), s.get("r2_path"), s.get("bam_path")) if p)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            errors = validate_batch_metadata(samples)
        except Exception as exc:
            errors = []
            out.append(issue("SHEET_ERROR", "the sheet could not be validated: %s: %s" % (type(exc).__name__, exc),
                             page="samples", field="metadata", source="sheet"))
    for text in errors:
        if text.startswith("Duplicate library_id"):
            dup = text.split(": ", 1)[1]
            positions = [i for i, s in enumerate(samples) if s["library_id"] == dup]
            out.append(issue("SHEET_DUPLICATE_ID", text, page="samples", field="sheet.library_id",
                             row=positions[1] if len(positions) > 1 else positions[0] if positions else None, source="sheet"))
        else:
            out.append(_sheet_error_issue(text, first))
    for w in caught:
        out.append(issue("SHEET_WARNING", str(w.message), page="samples", source="sheet"))
    try:
        from fillet.batch import validate_sample_options
        errs, warns = validate_sample_options(samples, getattr(ns, "outdir", None) or ".", bool(getattr(ns, "use_shared_db", True)))
        out.extend(issue("SHEET_STAGE_OVERRIDE", t, page="samples", source="sheet") for t in errs)
        out.extend(issue("SHEET_WARNING", t, page="samples", source="sheet") for t in warns)
    except Exception as exc:
        out.append(issue("CHECK_INTERNAL_ERROR", "per-library stage overrides could not be checked: %s: %s" % (type(exc).__name__, exc),
                         page="samples", source="sheet"))
    out.extend(_sheet_content_issues(samples, ns, sheet if (sheet is not None and sheet.edited) else str(path)))
    if TIER_MEDIUM in tiers:
        out.extend(_sheet_read_issues(samples))
    return out


def _sheet_content_issues(samples: List[Dict[str, Any]], ns: argparse.Namespace, source: Any) -> List[Issue]:
    out: List[Issue] = []
    known = _known_platforms()
    norm = lambda s: s.lower().replace(" ", "").replace("-", "")
    for i, s in enumerate(samples):
        plat = s.get("platform") or ""
        if plat and norm(plat) not in known:
            out.append(issue("SHEET_PLATFORM_UNKNOWN",
                             "%s: platform %r is not one Fillet knows, so poly-G trimming is not switched on automatically" % (s["library_id"], plat),
                             page="samples", field="sheet.platform", row=i, source="sheet",
                             fix="use one of the platform names in the sheet template"))
        # a non-numeric age is reported below as an error (the run cannot read it), not as the geography warning
        out.extend(g for g in preflight.check_row_geography(s, i) if g.code != "SHEET_AGE_NOT_NUMBER")
        age = s.get("age_BP")
        if age not in (None, ""):
            from .sheetedit import parse_age
            value, note = parse_age(str(age))
            if value is None or note:
                out.append(issue("SHEET_AGE_NOT_NUMERIC",
                                 "%s: age_BP %r must be plain years before present (for example 15000), without a unit "
                                 "or text; the run cannot read it" % (s["library_id"], age),
                                 page="samples", field="sheet.age_BP", row=i, source="sheet",
                                 fix="enter the age as plain years before present without a unit (for example 15000)"))
    if not any(s.get("is_control") for s in samples):
        out.append(issue("SHEET_NO_CONTROLS", "no row is marked as a negative control; blank controls help to remove contaminants",
                         page="samples", field="sheet.is_control", source="sheet"))
    per_sample = bool(getattr(ns, "per_sample_plausibility", True))
    with_coords = [s for s in samples if s.get("latitude") not in (None, "") and s.get("longitude") not in (None, "")]
    if per_sample:
        if not with_coords:
            out.append(issue("SHEET_PER_SAMPLE_PLAUSIBILITY_IDLE", "per-sample plausibility is on but no row has coordinates, so it has nothing to do",
                             page="plausibility", field="per-sample-plausibility", source="sheet"))
        elif len(with_coords) < len(samples):
            missing = len(samples) - len(with_coords)
            out.append(issue("SHEET_NO_COORDS", "%d of %d libraries %s no coordinates and %s skipped by per-sample plausibility" % (
                missing, len(samples), "has" if missing == 1 else "have", "is" if missing == 1 else "are"),
                page="samples", field="sheet.latitude", source="sheet"))
        no_age = [s for s in samples if s.get("age_BP") in (None, "")]
        if no_age and with_coords:
            out.append(issue("SHEET_NO_AGE", "%d of %d libraries %s no age, so the palaeo layer is skipped for %s" % (
                len(no_age), len(samples), "has" if len(no_age) == 1 else "have", "it" if len(no_age) == 1 else "them"),
                             page="samples", field="sheet.age_BP", source="sheet"))
    udg_blank = _udg_blank_count(source)
    if udg_blank:
        out.append(issue("SHEET_UDG_MISSING", ("1 library does not say whether it was UDG treated; it is scored as untreated" if udg_blank == 1 else
                                               "%d libraries do not say whether they were UDG treated; they are scored as untreated" % udg_blank),
                         page="samples", field="sheet.udg_treatment", source="sheet"))
    damage = getattr(ns, "damage_mode", None)
    if damage == "ancient" and any(str(s.get("udg_treatment")).lower() == "full" for s in samples):
        out.append(issue("SHEET_ANCIENT_UDG_FULL", "damage mode 'ancient' is set but some libraries are fully UDG treated, which removes most damage signal",
                         page="key-decisions", field="damage-mode", source="sheet"))
    seen: Dict[str, int] = {}
    for i, s in enumerate(samples):
        r1 = s.get("r1_path")
        if not r1:
            continue
        key = os.path.abspath(r1)
        if key in seen:
            out.append(issue("SHEET_DUPLICATE_READS", "%s uses the same R1 file as row %d (%s)" % (s["library_id"], seen[key], r1),
                             page="samples", field="sheet.r1_path", row=i, source="sheet"))
        else:
            seen[key] = i
    return out


def _udg_blank_count(source: Any) -> int:
    """Libraries whose UDG column is blank (or absent); *source* is a sheet path or an in-memory Sheet."""
    try:
        sheet = source if isinstance(source, Sheet) else read_sheet(str(source))
    except Exception:
        return 0
    cols = [c.strip().lower() for c in sheet.columns]
    if "udg_treatment" not in cols:
        return len([r for r in sheet.rows if any(c.strip() for c in r)])
    pos = cols.index("udg_treatment")
    inc = cols.index("include") if "include" in cols else None
    count = 0
    for row in sheet.rows:
        if inc is not None and inc < len(row) and row[inc].strip().lower() in ("false", "no", "0", "f", "n"):
            continue
        cell = row[pos].strip() if pos < len(row) else ""
        if not cell and any(c.strip() for c in row):
            count += 1
    return count


def _sheet_read_issues(samples: List[Dict[str, Any]]) -> List[Issue]:
    out: List[Issue] = []
    for i, s in enumerate(samples):
        label = s["library_id"]
        r1, r2 = s.get("r1_path"), s.get("r2_path")
        if r1 and os.path.exists(r1):
            out.extend(preflight.check_fastq(r1, field="sheet.r1_path", row=i, label=label))
        if r2 and os.path.exists(r2):
            out.extend(preflight.check_fastq(r2, field="sheet.r2_path", row=i, label=label))
        if r1 and r2 and os.path.exists(r1) and os.path.exists(r2):
            out.extend(preflight.check_fastq_pair(r1, r2, field="sheet.r2_path", row=i, label=label))
    return out


# ---------------------------------------------------------------------------- other medium checks

def _config_file_issues(state: WizardState, ns: Optional[argparse.Namespace]) -> List[Issue]:
    """Keys of a user-supplied ``--config`` file, checked against the catalogue."""
    path = getattr(ns, "config", None) if ns is not None else state.options.get("config")
    if not path:
        return []
    if not os.path.isfile(path):
        return []        # reported by the exists rule
    from .profile import ProfileError, import_config_toml
    scratch = WizardState(workflow=state.workflow)
    try:
        messages = import_config_toml(scratch, str(path))
    except ProfileError as exc:
        return [issue("CONFIG_FILE_UNREADABLE", str(exc), page="advanced", field="config", source="config")]
    out: List[Issue] = []
    for m in messages:
        if m.code == "unknown_key":
            out.append(issue("CONFIG_UNKNOWN_KEY", m.message, page="advanced", field="config", source="config",
                             fix=("did you mean `%s`?" % m.suggestion) if m.suggestion else None))
        elif m.code == "bad_value":
            out.append(issue("CONFIG_BAD_VALUE", m.message, page="advanced", field="config", source="config"))
        elif m.code == "composite_trap":
            out.append(issue("CONFIG_QUICK_KEY_TRAP", m.message, page="key-decisions", field="min-composite-authenticity", source="config"))
        elif m.severity == "error":
            out.append(issue("CONFIG_BAD_VALUE", m.message, page="advanced", field="config", source="config"))
    return out


def _required_tools(state: WizardState, ns: argparse.Namespace) -> Tuple[Dict[str, Sequence[str]], Dict[str, Sequence[str]]]:
    required: Dict[str, Sequence[str]] = {}
    optional: Dict[str, Sequence[str]] = {}
    if state.workflow not in ("batch", "metagenome"):
        return required, optional
    from_stage = getattr(ns, "from_stage", None)
    if from_stage != "classify":
        required["the LAST aligner (lastal)"] = ["lastal"]
        required["the LAST database builder (lastdb)"] = ["lastdb"]
        pre = getattr(ns, "preprocess_tool", "auto") or "auto"
        query_only = state.workflow == "metagenome" and bool(getattr(ns, "query", None))
        if not query_only and not from_stage:
            required["a read cleaner (fastp or AdapterRemoval)"] = ["fastp", "AdapterRemoval"] if pre == "auto" else [pre]
    if getattr(ns, "kraken_db", None):
        scr = getattr(ns, "screener", "auto") or "auto"
        required["the screening program"] = ["krakenuniq", "kraken2"] if scr == "auto" else [scr]
    if getattr(ns, "blast_db_dir", None):
        required["blastdbcmd (BLAST+)"] = ["blastdbcmd"]
    return required, optional


def _database_issues(state: WizardState, ns: argparse.Namespace) -> List[Issue]:
    out: List[Issue] = []
    nodes, names = getattr(ns, "nodes", None), getattr(ns, "names", None)
    blast, kraken = getattr(ns, "blast_db_dir", None), getattr(ns, "kraken_db", None)
    out.extend(preflight.check_taxonomy(nodes, names))
    simulation = bool(getattr(ns, "simulation", False))
    out.extend(preflight.check_nt_dir(blast, require_index=simulation))
    if kraken:
        out.extend(preflight.check_kraken_db(kraken, _screener(state, ns)))
    prefix = getattr(ns, "last_db_prefix", None)
    if prefix:
        out.extend(preflight.check_last_db_prefix(prefix, must_exist=True))
    base = getattr(ns, "last_db_prefix_base", None)
    skip_build = bool(getattr(ns, "skip_build_db", False))
    if base and skip_build:
        # --last-db-prefix-base is a FOLDER, not a file prefix (batch.py): with the shared database the files are
        # <base>/batch_shared.*; without it each library has <base>/<library>/<library>.* (checked at run time).
        if bool(getattr(ns, "use_shared_db", True)):
            out.extend(preflight.check_last_db_prefix(os.path.join(base, "batch_shared"), field="last-db-prefix-base",
                                                      must_exist=True))
        elif not os.path.isdir(base):
            out.append(issue("DB_LAST_PREFIX_MISSING", "the folder %s for the per-library LAST databases does not exist" % base,
                             page="databases", field="last-db-prefix-base", source="preflight"))
    elif skip_build and not prefix and not base:
        out.append(issue("DB_LAST_PREFIX_MISSING", "--skip-build-db is set but no LAST database prefix is given",
                         page="databases", field="skip-build-db", source="catalogue"))
    # Memory / network-storage warnings (never errors) for a LAST database that already exists: reused with
    # --last-db-prefix, or the shared database in --last-db-prefix-base / <outdir>/shared_last_db. A database that is
    # still to be built has no size to judge, so nothing is said about it.
    if prefix:
        out.extend(preflight.check_last_db_memory(prefix))
    elif bool(getattr(ns, "use_shared_db", True)):
        shared_dir = base or (os.path.join(str(getattr(ns, "outdir", "")), "shared_last_db") if getattr(ns, "outdir", None) else None)
        if shared_dir:
            out.extend(preflight.check_last_db_memory(os.path.join(shared_dir, "batch_shared"),
                                                      field="last-db-prefix-base"))
    out.extend(preflight.check_uniqueness_index(getattr(ns, "uniqueness_index", None)))
    out.extend(preflight.check_db_dates(nodes, blast, kraken))
    return out


def _outdir_in_launch_state(state: WizardState, outdir: str, folder: str) -> List[Issue]:
    from .emit import safe_name
    bad = os.path.join(folder, "%s.launch_state" % safe_name(state.name))
    try:
        inside = os.path.commonpath([os.path.abspath(outdir), bad]) == bad
    except ValueError:
        inside = False
    if inside:
        return [issue("OUTDIR_IN_LAUNCH_STATE", "the output folder is inside the launch state folder %s" % bad,
                      page="compute", field="outdir", source="catalogue")]
    return []


def _environment_issues(state: WizardState, ns: argparse.Namespace, inv: Invocation, samples_bytes_gb: float,
                        host: Optional[Mapping[str, Any]], extra_dirs: Sequence[str]) -> List[Issue]:
    out: List[Issue] = []
    outdir = getattr(ns, "outdir", None)
    if outdir:
        resume = bool(getattr(ns, "resume", True))
        out.extend(preflight.check_outdir(str(outdir), resume=resume))
        out.extend(_outdir_in_launch_state(state, str(outdir), inv.folder))
        out.extend(preflight.check_disk(str(outdir), max(preflight.MIN_FREE_GB, 3 * samples_bytes_gb)))
    out.extend(preflight.check_host(host))
    required, optional = _required_tools(state, ns)
    out.extend(preflight.check_tools(required, optional, extra_dirs))
    return out


def _input_read_issues(state: WizardState, ns: argparse.Namespace) -> Tuple[List[Issue], float]:
    """Read-file checks for ``metagenome`` (batch rows are handled with the sheet). Returns (issues, size in GB)."""
    out: List[Issue] = []
    paths: List[str] = []
    if state.workflow == "metagenome":
        r1, r2 = getattr(ns, "fastq_r1", None), getattr(ns, "fastq_r2", None)
        if r1:
            out.extend(preflight.check_fastq(str(r1), field="fastq-r1"))
            paths.append(str(r1))
        if r2:
            out.extend(preflight.check_fastq(str(r2), field="fastq-r2"))
            paths.append(str(r2))
        if r1 and r2:
            out.extend(preflight.check_fastq_pair(str(r1), str(r2), field="fastq-r2"))
        for attr in ("bam", "query"):
            if getattr(ns, attr, None):
                paths.append(str(getattr(ns, attr)))
    elif state.workflow == "classify":
        paths.extend(str(p) for p in (getattr(ns, "input", None) or []))
    return out, preflight.total_size_gb(paths)


# --------------------------------------------------------------------------------- prepare branch

def _prepare_issues(state: WizardState, inv: Invocation, tiers: Sequence[str]) -> List[Issue]:
    from .emit import KRAKEN_DISK_GB, PREPARE_DISK_GB
    out: List[Issue] = []
    for step in inv.steps:
        if TIER_MEDIUM not in tiers or not step.target:
            continue
        anchor = preflight.nearest_existing_parent(step.target)
        if not os.access(anchor, os.W_OK | os.X_OK):
            out.append(issue("OUTDIR_PARENT_NOT_WRITABLE", "%s cannot be created because %s is not writable" % (step.target, anchor),
                             page="prepare_dbs", field={"taxonomy": "prepare.taxonomy-outdir", "kraken": "prepare.db-dir"}.get(step.key, "prepare.outdir"),
                             source="preflight"))
            continue
        need = KRAKEN_DISK_GB.get(step.extra.get("tier", "server"), 400) if step.key == "kraken" else PREPARE_DISK_GB.get(step.key, 0)
        if need:
            out.extend(preflight.check_disk(step.target, need, label="the %s folder" % step.key, field=None, page="prepare_dbs"))
    if TIER_MEDIUM in tiers:
        required: Dict[str, Sequence[str]] = {}
        keys = {s.key for s in inv.steps}
        if "nt" in keys:
            required["the NCBI download script (update_blastdb.pl)"] = ["update_blastdb.pl"]
        if keys & {"index", "check", "kraken"}:
            required["blastdbcmd (BLAST+)"] = ["blastdbcmd"]
        if "kraken" in keys:
            required["the KrakenUniq builder"] = ["krakenuniq-build"]
        out.extend(preflight.check_tools(required, None, [os.path.dirname(inv.python)] if inv.python else []))
        out.extend(preflight.check_host())
    return out


# ------------------------------------------------------------------------------------------ site

def _site_issues(state: WizardState, tiers: Sequence[str]) -> List[Issue]:
    """Checks of a site-preparation state: the site description itself, then (medium tier) the files it uses."""
    try:
        spec = site_spec(state)
    except (TypeError, ValueError):
        return []                                 # the command builder reports an unreadable description
    out: List[Issue] = list(sitegeo.validate(spec))
    if TIER_MEDIUM not in tiers:
        return out
    if spec.use_gbif:
        chosen = state.options.get("site.flyguide-dir")
        found = (os.path.isfile(os.path.join(os.path.expanduser(str(chosen)), "gbif_query.py")) if chosen
                 else sitegeo.flyguide_dir() is not None)
        if not found:
            out.append(issue("SITE_GBIF_UNAVAILABLE",
                             "FlyGuide was not found, so modern GBIF records cannot be fetched; the table will use "
                             "fossil records only", page="site", field="site.use_gbif", source="site"))
    for label, path, code in (("nodes.dmp", spec.nodes, "DB_NODES_MISSING"), ("names.dmp", spec.names, "DB_NAMES_MISSING")):
        if path and not os.path.isfile(path):
            out.append(issue(code, "%s does not exist: %s" % (label, path), page="site", field="site.nodes", source="preflight"))
    folder = artifact_folder(state)
    anchor = preflight.nearest_existing_parent(folder)
    if not os.access(anchor, os.W_OK | os.X_OK):
        out.append(issue("OUTDIR_PARENT_NOT_WRITABLE", "%s cannot be created because %s is not writable" % (folder, anchor),
                         page="site", source="preflight"))
    return out


# ------------------------------------------------------------------------------------------ simulation

def _simulation_issues(state: WizardState, sheet: Optional[Sheet], tiers: Sequence[str]) -> List[Issue]:
    """Checks of the simulation truth table of a run whose data are marked as simulated (the table the Simulation page keeps).

    The same row checks the page shows (:func:`fillet.wizard.simtable.validate`, without the taxonomy, which only the page
    loads), so an error in the table blocks Save and launch like any other error. The page itself says when the taxonomy
    could not check the names."""
    from . import simtable as st
    if state.workflow not in ("batch", "metagenome", "classify") or not state.options.get("simulation"):
        return []
    table = dict(getattr(state, "simulation", None) or {})
    grid = st.table_from_state(table)
    libs: List[str] = []
    if sheet is not None:
        col = st.column_of(sheet.columns, "library_id")
        if col is not None:
            libs = [str(r[col]).strip() for r in sheet.rows if col < len(r) and str(r[col]).strip()]
    out: List[Issue] = []
    rows = st.content_rows(grid)
    for p in st.validate(grid, libraries=libs, note_unchecked=False):
        text = ("row %d: %s" % (p.row + 1, p.text)) if p.row is not None else p.text
        out.append(issue("SIM_TABLE_ERROR" if p.severity == "error" else "SIM_TABLE_WARNING", text, page="simulation",
                         field="sheet", row=p.row, source="simulation"))
    manifest = str(state.options.get("simulation-ground-truth-manifest") or "")
    has_acc = any(st.split_accessions(str(v.get("accessions", ""))) for v in (table.get("taxa") or {}).values()
                  if isinstance(v, Mapping))
    from . import simgrade, simmeta
    if simgrade.is_blind(state) and not manifest and not has_acc and not state.options.get("simulation-nt-index"):
        out.append(issue("SIM_BLIND_NO_TRUTH", "this is a blind simulation, but it has no truth manifest and no NT accession index, so "
                         "there is nothing to grade with later; list the taxa with their accessions on the Simulation step, or name "
                         "a manifest or an index", page="simulation", field="grading", source="simulation"))
    form = simmeta.form_from_state(table)
    for p in simmeta.problems(form):
        out.append(issue("SIM_META_WARNING", p.text, page="simulation", field="metadata", source="simulation"))
    if TIER_MEDIUM in tiers and form:
        meta_file = str(table.get(simmeta.METADATA_FILE_KEY) or "")
        if not meta_file or not os.path.isfile(os.path.expanduser(meta_file)):
            out.append(issue("SIM_META_NOT_WRITTEN", "the simulation metadata form is filled in but has not been written to a file, so "
                             "the run would not record it; open the Simulation step and use Write the metadata file, or go Next with a "
                             "folder chosen", page="simulation", field="metadata", source="simulation"))
    if not rows:
        if not manifest:
            out.append(issue("SIM_TABLE_EMPTY", "the data are marked as simulated, but no taxon is listed on the Simulation step "
                             "and no truth manifest is named; list the simulated taxa, or turn the simulation mark off",
                             page="simulation", field="sheet", source="simulation"))
        return out
    if not getattr(state, "sim_taxa_checked", False):
        files = "" if (state.options.get("nodes") and state.options.get("names")) else \
            " (no NCBI taxonomy is set on the Databases step, so they cannot be checked at all)"
        out.append(issue("SIM_TAXA_UNCHECKED", "taxon names not checked yet; open the Simulation step: it loads the taxonomy and checks "
                         "every name and taxid of the table%s" % files, page="simulation", field="sheet", source="simulation"))
    if TIER_MEDIUM in tiers and not st.error_count(st.validate(grid, libraries=libs, note_unchecked=False)):
        written = [str(table.get("manifest") or ""), str(table.get("design_table") or "")]
        needed = [w for i, w in enumerate(written) if i == 1 or has_acc]
        if any(not w or not os.path.isfile(os.path.expanduser(w)) for w in needed):
            out.append(issue("SIM_NOT_WRITTEN", "the truth table has not been written to files (the manifest and the design table), "
                             "so the run would not use it; open the Simulation step and use Write files, or go Next with a folder "
                             "chosen", page="simulation", field="folder", source="simulation"))
    return out


# -------------------------------------------------------------------------------------- heavy tier

def _run_with_timeout(func: Callable[[], Any], seconds: int) -> Any:
    pool = concurrent.futures.ThreadPoolExecutor(max_workers=1)
    future = pool.submit(func)
    try:
        return future.result(timeout=seconds)
    finally:
        pool.shutdown(wait=False)


def _heavy_issues(state: WizardState, ns: Optional[argparse.Namespace], timeout: int) -> List[Issue]:
    out: List[Issue] = []
    blast = getattr(ns, "blast_db_dir", None) if ns is not None else state.options.get("prepare.outdir")
    kraken = getattr(ns, "kraken_db", None) if ns is not None else None
    nodes = getattr(ns, "nodes", None) if ns is not None else None
    if blast and os.path.isdir(str(blast)):
        from fillet import manifest
        try:
            date = _run_with_timeout(lambda: manifest.get_nt_snapshot_date(str(blast)), timeout)
            out.append(issue("NT_SNAPSHOT_DATE", "the NT snapshot date read from the BLAST database is %s" % date,
                             page="databases", field="blast-db-dir", source="heavy"))
            known = preflight.database_dates(None, str(blast), None)["nt"]
            other = known["manifest"] or known["folder"]
            if other and other != date:
                out.append(issue("NT_SNAPSHOT_DISAGREES", "the BLAST database says %s but its %s says %s" % (
                    date, "manifest" if known["manifest"] else "folder name", other), page="databases", field="blast-db-dir",
                    source="heavy"))
        except Exception as exc:
            out.append(issue("NT_SNAPSHOT_UNRESOLVED", "the NT snapshot date could not be read: %s" % (str(exc) or type(exc).__name__),
                             page="databases", field="blast-db-dir", source="heavy"))
    from fillet import versions
    try:
        collected = _run_with_timeout(lambda: versions.collect_versions(nodes_dmp_path=nodes, blast_db_dir=blast, kraken_db=kraken), timeout)
        shown = []
        for key in ("fillet", "lastal", "krakenuniq", "kraken2", "fastp", "blastdbcmd"):
            info = collected.get(key) or {}
            if info.get("version") and info.get("version") != "not installed":
                shown.append("%s %s" % (key, info["version"]))
        out.append(issue("VERSIONS_COLLECTED", "versions that will be recorded: %s" % (", ".join(shown) or "none found"),
                         page="review", source="heavy"))
    except Exception as exc:
        kind = "timed out" if isinstance(exc, concurrent.futures.TimeoutError) else (str(exc) or type(exc).__name__)
        out.append(issue("VERSIONS_FAILED", "tool versions could not be collected (%s)" % kind, page="review", source="heavy"))
    return out


# ------------------------------------------------------------------------------------------ driver

def _fingerprint(state: WizardState, inv: Optional[Invocation], tiers: Sequence[str]) -> List[str]:
    parts = ["tiers=" + ",".join(tiers), "workflow=" + state.workflow]
    if inv is not None:
        parts.append(" ".join(inv.argv))
        parts.append(inv.config_toml or "")
    for key in sorted(state.options):
        parts.append("%s=%r" % (key, state.options[key]))
    return parts


class _Timer:
    def __init__(self, store: Dict[str, float]) -> None:
        self.store = store

    def run(self, name: str, func: Callable[[], List[Issue]]) -> List[Issue]:
        start = time.perf_counter()
        try:
            return func()
        except Exception as exc:
            return [issue("CHECK_INTERNAL_ERROR", "the %s check failed: %s: %s" % (name, type(exc).__name__, exc), source="validate")]
        finally:
            self.store[name] = time.perf_counter() - start


def validate(
    state: WizardState,
    tiers: Sequence[str] = DEFAULT_TIERS,
    *,
    sheet: Optional[Sheet] = None,
    folder: Optional[str] = None,
    cpu_count: Optional[int] = None,
    host: Optional[Mapping[str, Any]] = None,
    heavy_timeout: float = HEAVY_TIMEOUT_S,
) -> Report:
    """Check *state* and return every finding. Never interactive, never writes, never raises for bad input."""
    tiers = tuple(tiers)
    unknown = [t for t in tiers if t not in ALL_TIERS]
    if unknown:
        raise ValueError("unknown validation tier(s): %s" % ", ".join(unknown))
    timings: Dict[str, float] = {}
    timer = _Timer(timings)
    issues: List[Issue] = []
    issues.extend(timer.run("profile", lambda: _profile_issues(state)))
    issues.extend(timer.run("threads", lambda: _threads_issues(state, cpu_count)))

    inv: Optional[Invocation] = None
    ns: Optional[argparse.Namespace] = None
    started = time.perf_counter()
    try:
        inv = build_invocation(state, folder=folder, sheet=sheet)
    except EmitError as exc:
        issues.append(issue("ARGV_BUILD_ERROR", str(exc), page="review", source="emit"))
    except Exception as exc:
        issues.append(issue("CHECK_INTERNAL_ERROR", "the command could not be built: %s: %s" % (type(exc).__name__, exc), source="emit"))
    timings["argv"] = time.perf_counter() - started
    if inv is not None:
        for text in inv.warnings:
            issues.append(issue("ARGV_NOTE", text, page="advanced", source="emit"))
        started = time.perf_counter()
        if state.workflow in PREPARE_WORKFLOWS:
            for step in inv.steps:
                try:
                    parse_cli_args(_resolve_for_parse(step.argv[2:]))
                except _ParseRejected as exc:
                    issues.append(issue("ARGV_PARSE_ERROR", "%s: %s" % (step.subcommand, exc),
                                        page="site" if state.workflow == SITE_WORKFLOW else "prepare_dbs", source="argparse"))
        else:
            try:
                ns = parse_cli_args(_resolve_for_parse(inv.cli_args, inv.threads_intent, cpu_count))
            except _ParseRejected as exc:
                issues.append(issue("ARGV_PARSE_ERROR", str(exc), page="review", source="argparse",
                                    fix="this is the message `fillet %s` itself would print" % state.workflow))
        timings["parse"] = time.perf_counter() - started

    if state.workflow == SITE_WORKFLOW:
        issues.extend(timer.run("site", lambda: _site_issues(state, tiers)))
    if state.workflow not in PREPARE_WORKFLOWS and state.workflow != SITE_WORKFLOW:
        from . import plausmodel
        if plausmodel.regional_table_missing(state):
            issues.append(issue("PLAUSIBILITY_REGIONAL_NO_TABLE", plausmodel.REGIONAL_NO_TABLE_MESSAGE, page="plausibility",
                                field=plausmodel.REGIONAL_ID, fix=plausmodel.REGIONAL_NO_TABLE_FIX, source="plausibility"))
    if state.workflow not in PREPARE_WORKFLOWS and state.workflow != SITE_WORKFLOW:
        issues.extend(timer.run("simulation", lambda: _simulation_issues(state, sheet, tiers)))
    if state.workflow not in PREPARE_WORKFLOWS:
        issues.extend(timer.run("options", lambda: _option_issues(state, ns, tiers)))
        if ns is not None:
            issues.extend(timer.run("guards", lambda: _guard_issues(state.workflow, ns, tiers)))
    stats: Dict[str, float] = {"input_gb": 0.0}
    extra_dirs = [os.path.dirname(inv.python)] if inv is not None and inv.python else []
    if TIER_MEDIUM in tiers:
        if state.workflow in PREPARE_WORKFLOWS:
            if inv is not None and state.workflow == PREPARE_WORKFLOW:
                issues.extend(timer.run("prepare", lambda: _prepare_issues(state, inv, tiers)))
        elif ns is not None and inv is not None:
            if state.workflow == "batch":
                issues.extend(timer.run("sheet", lambda: _sheet_issues(state, ns, sheet, tiers, stats)))
            else:
                def _reads() -> List[Issue]:
                    found, stats["input_gb"] = _input_read_issues(state, ns)
                    return found
                issues.extend(timer.run("reads", _reads))
            issues.extend(timer.run("config", lambda: _config_file_issues(state, ns)))
            issues.extend(timer.run("databases", lambda: _database_issues(state, ns)))
            issues.extend(timer.run("environment", lambda: _environment_issues(state, ns, inv, stats["input_gb"], host, extra_dirs)))
    if TIER_HEAVY in tiers:
        issues.extend(timer.run("heavy", lambda: _heavy_issues(state, ns, heavy_timeout)))
    return make_report(issues, tiers, _fingerprint(state, inv, tiers), timings, inv.argv if inv is not None else [])

