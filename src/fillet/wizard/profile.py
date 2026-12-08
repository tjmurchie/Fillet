"""Run profile (launch file) I/O: the only place the profile shape is decided.

A profile is a versioned TOML file holding the complete wizard state. This module loads it into a
:class:`~fillet.wizard.state.WizardState`, writes it back, keeps everything it does not understand
(three-way merge), migrates older spec versions, and imports plain Fillet ``--config`` TOML files.

Tables written: ``[profile]``, ``[inputs]``, ``[databases]``, ``[plausibility]``, ``[outputs]``,
``[compute]``, ``[options]``, ``[config.<section>]``, ``[launch]``, ``[provenance]``, ``[wizard]``,
for the database-preparation workflow ``[prepare]`` and for the site workflow ``[site]``.
"""
from __future__ import annotations

import copy
import datetime as _dt
import difflib
import hashlib
import os
import tempfile
from typing import Any, Callable, Dict, List, Mapping, Optional, Tuple

from . import _toml, tomlw
from .catalogue import PREPARE_WORKFLOW, Catalogue, Record, load_catalogue
from .defaults import code_read_keys
from .sitegeo import SITE_KEYS
from .state import (
    SPEC_VERSION, WORKFLOWS, ImportMessage, WizardState, parse_threads, values_equal,
)

SUPPORTED_MAJOR = int(SPEC_VERSION.split(".")[0])
FILE_SUFFIX = ".fillet_run.toml"
HEADER = (
    "Fillet run profile. Open it with `fillet wizard <this file>` or run it with "
    "`fillet run --profile <this file>`.\n"
    "Only settings that differ from Fillet's defaults are listed. Comments added by hand are not kept "
    "when the wizard saves; use `description` for notes."
)

TABLE_ORDER = ("inputs", "databases", "plausibility", "outputs", "compute", "options", "prepare", "site")
# Keys of each table that the wizard itself writes but that are not catalogue options.
KNOWN_EXTRAS: Dict[str, Tuple[str, ...]] = {"inputs": ("metadata_sha256",), "site": SITE_KEYS}
# Tables whose keys are catalogue ids without the scope prefix ("prepare.outdir" -> outdir, "site.nodes" -> nodes).
_PREFIXED_SCOPES = ("prepare", "site")
# Mappings written as inline tables (so that re-saving never changes their layout).
INLINE_PATHS = (("launch", "env"), ("provenance", "db_dates"), ("provenance", "db_choice"),
                ("provenance", "imported_config"))
_OUTPUT_IDS = frozenset(("track-dropped-reads", "benchmark"))


class ProfileError(Exception):
    """The file is not a usable profile (unparseable, no workflow, unknown old version)."""


# ------------------------------------------------------------------------------- routing

def table_for(rec: Record) -> str:
    """Profile table that holds the option *rec* (``options`` unless a better home exists)."""
    if rec.scope in _PREFIXED_SCOPES:
        return rec.scope
    if rec.id == "yes":
        return "launch"
    if rec.id.startswith("simulation") and rec.id != "simulation-output":
        return "inputs"
    if rec.id in _OUTPUT_IDS or rec.group in ("outputs", "read-ledger"):
        return "outputs"
    if rec.group == "inputs":
        return "inputs"
    if rec.page == "databases" or rec.group == "databases":
        return "databases"
    if rec.page == "plausibility" or rec.group == "plausibility":
        return "plausibility"
    if rec.group == "compute":
        return "compute"
    return "options"


def _key_for(rec: Record) -> str:
    """Key under which an option appears in its table."""
    return rec.id[len(rec.scope) + 1:] if rec.scope in _PREFIXED_SCOPES else rec.id


def _lookup(cat: Catalogue, table: str, key: str) -> Optional[Record]:
    if table == "prepare":
        return cat.find("prepare." + key) or cat.find(key)
    if table == "site":
        # The structural keys (name, lat, lon, ...) belong to the site model, not to a catalogue option.
        return None if key in SITE_KEYS else cat.find("site." + key)
    rec = cat.find(key)
    return rec if rec is not None and rec.scope == "run" else None


# ------------------------------------------------------------------------------ versions

def _version_tuple(text: Any) -> Tuple[int, int]:
    try:
        major, minor = str(text).split(".")[:2]
        return int(major), int(minor)
    except (ValueError, TypeError):
        raise ProfileError("spec_version %r is not of the form MAJOR.MINOR" % (text,)) from None


# from-version -> (to-version, function); each function returns the upgraded mapping.
MIGRATIONS: Dict[str, Tuple[str, Callable[[Dict[str, Any]], Dict[str, Any]]]] = {}


def migrate(raw: Mapping[str, Any]) -> Dict[str, Any]:
    """Upgrade *raw* to the current spec version through the ordered migration chain.

    Never downgrades: a profile with a newer MAJOR is returned unchanged (the caller opens it
    read-only); a newer MINOR is accepted as is. A missing ``spec_version`` is treated as current.
    """
    out = copy.deepcopy(dict(raw))
    prof = out.setdefault("profile", {})
    version = str(prof.get("spec_version", SPEC_VERSION))
    current = _version_tuple(SPEC_VERSION)
    seen = set()
    while _version_tuple(version) < current:
        if version in seen or version not in MIGRATIONS:
            raise ProfileError("no migration from profile spec_version %s to %s" % (version, SPEC_VERSION))
        seen.add(version)
        target, func = MIGRATIONS[version]
        out = func(out)
        out.setdefault("profile", {})["spec_version"] = target
        version = target
    return out


# --------------------------------------------------------------------------------- load

def _suggest(word: str, candidates: List[str]) -> Optional[str]:
    hits = difflib.get_close_matches(word, candidates, n=1, cutoff=0.75)
    return hits[0] if hits else None


def _config_key_pool(cat: Catalogue, section: str) -> List[str]:
    """Config key names to suggest from: the section's keys first, then every known key."""
    section_keys = [k for _s, k in cat.config_keys(section)]
    return section_keys or sorted({k for _s, k in cat.config_keys()} | set(code_read_keys()))


def _code_only_message(section: str, key: str) -> ImportMessage:
    return ImportMessage(
        "info", "code_only_key",
        "`%s.%s` is read by the classifier but not listed in default_config.toml; it is kept as written" % (section, key),
        "%s.%s" % (section, key))


def _type_problem(rec: Record, value: Any) -> Optional[str]:
    """Why *value* cannot be a value of *rec* (None when acceptable). Deliberately lenient."""
    kind = rec.type
    if kind == "bool":
        return None if isinstance(value, bool) else "expected true or false"
    if kind == "int":
        return None if isinstance(value, int) and not isinstance(value, bool) else "expected a whole number"
    if kind == "float":
        ok = isinstance(value, (int, float)) and not isinstance(value, bool)
        return None if ok else "expected a number"
    if kind == "choice":
        if rec.choices and value not in rec.choices:
            return "expected one of: %s" % ", ".join(str(c) for c in rec.choices)
        return None
    if kind in ("str_list", "path_list"):
        return None if isinstance(value, list) else "expected a list"
    if kind in ("str", "path"):
        return None if isinstance(value, str) else "expected text"
    return None


def _flatten_config(
    cat: Catalogue, tree: Mapping[str, Any], prefix: Tuple[str, ...] = ()
) -> List[Tuple[str, str, Any]]:
    """Flatten a config mapping to (dotted section, key, value) leaves using the catalogue's sections."""
    sections = set(cat.config_sections())
    out: List[Tuple[str, str, Any]] = []
    for key, value in tree.items():
        is_section = isinstance(value, dict) and (not prefix or ".".join(prefix + (key,)) in sections)
        if is_section:
            out.extend(_flatten_config(cat, value, prefix + (key,)))
        else:
            out.append((".".join(prefix), key, value))
    return out


def _apply_known(
    state: WizardState, cat: Catalogue, table: str, key: str, value: Any, path: List[str], tally: Dict[str, int],
) -> bool:
    """Store a recognised key into *state*; return True when the key is owned by the wizard."""
    rec = _lookup(cat, table, key)
    if rec is None:
        return False
    if _key_for(rec) != key:
        state.messages.append(ImportMessage("info", "renamed", "`%s` is now `%s`" % (key, _key_for(rec)), key))
        state.relocated.append(path)
    elif table_for(rec) != table:
        state.messages.append(ImportMessage(
            "warning", "misplaced", "`%s` belongs in [%s], not [%s]; it will be moved on save" % (key, table_for(rec), table), key))
        state.relocated.append(path)
    try:
        if rec.type == "threads":
            value = parse_threads(value)
        else:
            problem = _type_problem(rec, value)
            if problem:
                state.messages.append(ImportMessage("error", "bad_value", "`%s`: %s (got %r)" % (key, problem, value), key))
                return True
    except ValueError as exc:
        state.messages.append(ImportMessage("error", "bad_value", "`%s`: %s" % (key, exc), key))
        return True
    if not state.set_option(rec.id, value):
        tally["dropped"] += 1
    return True


SIMULATION_TABLE = "simulation"
#: sub-table of ``[simulation]`` that holds the grading options of a BLIND run. They are kept out of the normal option tables so
#: that an older Fillet (which does not know about blind runs and emits every option it finds there) cannot grade the run itself.
BLIND_OPTIONS_KEY = "blind_options"


def _grading_ids() -> Tuple[str, ...]:
    from .simgrade import GRADING_OPTIONS            # local: simgrade imports emit, which imports this module
    return GRADING_OPTIONS


def _grading_of(state: WizardState) -> str:
    from .simgrade import grading_of
    return grading_of(state.simulation)


def _check_grading_value(state: WizardState) -> None:
    value = state.simulation.get("grading")
    if value is not None and str(value).strip().lower() not in ("now", "blind"):
        state.messages.append(ImportMessage(
            "warning", "bad_value", "[simulation] grading = %r is not `now` or `blind`; it is treated as `now` (the run grades itself)"
            % (value,), "grading"))


def state_from_raw(raw: Mapping[str, Any], cat: Optional[Catalogue] = None) -> WizardState:
    """Build a WizardState from an already migrated profile mapping."""
    cat = cat or load_catalogue()
    prof = raw.get("profile", {})
    workflow = prof.get("workflow")
    if workflow not in WORKFLOWS:
        raise ProfileError("[profile] workflow must be one of %s (got %r)" % (", ".join(WORKFLOWS), workflow))
    state = WizardState(
        workflow=workflow,
        name=str(prof.get("name", "")),
        description=str(prof.get("description", "")),
        created=prof.get("created"),
        modified=prof.get("modified"),
        spec_version=str(prof.get("spec_version", SPEC_VERSION)),
    )
    state.raw_passthrough = copy.deepcopy(dict(raw))
    if _version_tuple(state.spec_version)[0] > SUPPORTED_MAJOR:
        state.read_only = True
        state.messages.append(ImportMessage(
            "warning", "newer_profile", "This profile was written by a newer Fillet (spec %s); it is shown read-only." % state.spec_version))
    launch = dict(raw.get("launch", {}))
    launch_yes = launch.pop("yes", None)
    state.launch = launch                       # must be set first: pins keep equal-to-default values
    state.provenance = copy.deepcopy(dict(raw.get("provenance", {})))
    state.wizard_ui = copy.deepcopy(dict(raw.get("wizard", {})))
    sim_table = raw.get("simulation")
    blind_values: Dict[str, Any] = {}
    if isinstance(sim_table, dict):
        state.simulation = copy.deepcopy(sim_table)         # the record of a simulated community (see fillet.wizard.simtable)
        held = state.simulation.pop(BLIND_OPTIONS_KEY, None)  # a blind run keeps its grading options only here (see to_profile_dict)
        if isinstance(held, dict):
            blind_values = dict(held)
        _check_grading_value(state)
    tally = {"dropped": 0}
    unknown: List[Tuple[str, str]] = []
    for table in TABLE_ORDER:
        values = raw.get(table)
        if not isinstance(values, dict):
            continue
        extras = getattr(state, table, None) if table not in ("options", "prepare") else None
        for key, value in values.items():
            if _apply_known(state, cat, table, key, value, [table, key], tally):
                continue
            if extras is not None and key in KNOWN_EXTRAS.get(table, ()):
                extras[key] = value
                continue
            unknown.append((table, key))
    if launch_yes is not None:
        _apply_known(state, cat, "launch", "yes", launch_yes, ["launch", "yes"], tally)
    for key, value in blind_values.items():                 # re-hydrate the grading options of a blind run
        if key in _grading_ids():
            _apply_known(state, cat, "inputs", key, value, [SIMULATION_TABLE, BLIND_OPTIONS_KEY, key], tally)
    if _grading_of(state) == "blind":                       # a file from before this rule: drop the plain copies on the next save
        for table in TABLE_ORDER:
            values = raw.get(table)
            if isinstance(values, dict):
                for key in values:
                    if key in _grading_ids():
                        state.relocated.append([table, key])
    _load_config_tables(state, cat, raw.get("config", {}), tally)
    for table, key in unknown:
        pool = [_key_for(r) for r in cat.records if r.scope in ("run", "prepare", "site")]
        hint = _suggest(key, pool)
        text = "unknown key `%s` in [%s]; it is kept as written" % (key, table)
        if hint:
            text += " (did you mean `%s`?)" % hint
        state.messages.append(ImportMessage("warning", "unknown_key", text, key, hint))
    if tally["dropped"]:
        state.messages.append(ImportMessage(
            "info", "dropped_defaults", "%d value(s) equal to the default were dropped" % tally["dropped"]))
    state.loaded_emit = to_profile_dict(state)
    return state


def _load_config_tables(state: WizardState, cat: Catalogue, tree: Any, tally: Dict[str, int]) -> None:
    if not isinstance(tree, dict):
        return
    for section, key, value in _flatten_config(cat, tree):
        path = ["config"] + section.split(".") + [key]
        rec = cat.by_config(section, key)
        if rec is None:
            if section and key in code_read_keys():
                state.set_config(section, key, value)
                state.messages.append(_code_only_message(section, key))
                continue
            hint = _suggest(key, _config_key_pool(cat, section))
            text = "`%s` is not a Fillet setting" % key
            text += "; did you mean `%s`?" % hint if hint else ""
            state.messages.append(ImportMessage("warning", "unknown_key", text + " (kept as written)", key, hint))
            continue
        problem = _type_problem(rec, value)
        if problem:
            state.messages.append(ImportMessage("error", "bad_value", "`%s.%s`: %s (got %r)" % (section, key, problem, value), key))
            continue
        if rec.cli is not None:
            state.messages.append(ImportMessage(
                "warning", "misplaced", "`%s.%s` is a command-line option here (--%s); it will be moved to [options]" % (section, key, rec.id), key))
            state.relocated.append(path)
        if not state.set_config(section, key, value):
            tally["dropped"] += 1


def load_profile(path: str) -> WizardState:
    """Read, migrate and map a profile file. Raises ProfileError when it cannot be used."""
    try:
        with open(path, "rb") as fh:
            raw = _toml.load(fh)
    except _toml.TOMLDecodeError as exc:
        raise ProfileError("%s is not valid TOML: %s" % (path, exc)) from exc
    except OSError as exc:
        raise ProfileError("cannot read %s: %s" % (path, exc)) from exc
    state = state_from_raw(migrate(raw))
    state.profile_path = os.path.abspath(path)
    return state


# --------------------------------------------------------------------------------- emit

def _nest_config(sections: Mapping[str, Mapping[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {}
    for dotted, values in sections.items():
        node = out
        for part in dotted.split("."):
            node = node.setdefault(part, {})
        node.update(copy.deepcopy(dict(values)))
    return out


def to_profile_dict(state: WizardState) -> Dict[str, Any]:
    """The mapping the wizard writes for *state*: non-default values only (pinned ids excepted)."""
    cat = state.catalogue
    defaults = state.defaults() if state.workflow in WORKFLOWS else {}
    prof: Dict[str, Any] = {"spec_version": state.spec_version, "name": state.name, "workflow": state.workflow}
    if state.description:
        prof["description"] = state.description
    if state.created is not None:
        prof["created"] = state.created
    if state.modified is not None:
        prof["modified"] = state.modified
    out: Dict[str, Any] = {"profile": prof}
    values: Dict[str, Any] = dict(state.options)
    for rid in state.pinned():
        rec = cat.find(rid)
        if rec is None or rec.id in values:
            continue
        default = defaults.get(rec.id)
        if default is not None and default.source not in ("auto", "runtime") and default.value is not None:
            values[rec.id] = default.value
    blind_values: Dict[str, Any] = {}
    if values.get("simulation") and _grading_of(state) == "blind":
        for gid in _grading_ids():                       # a blind run: the grading options live ONLY under [simulation]
            if gid in values:
                value = values.pop(gid)
                blind_values[gid] = list(value) if isinstance(value, tuple) else value
    tables: Dict[str, Dict[str, Any]] = {t: {} for t in TABLE_ORDER + ("launch",)}
    order = {r.id: i for i, r in enumerate(cat.records)}
    for rid in sorted(values, key=lambda k: (order.get(k, 10 ** 9), k)):
        rec = cat.find(rid)
        if rec is None:
            continue
        value = values[rid]
        tables[table_for(rec)][_key_for(rec)] = list(value) if isinstance(value, tuple) else value
    for table in ("inputs", "databases", "plausibility", "outputs", "compute", "site"):
        for key, value in getattr(state, table).items():
            tables[table].setdefault(key, value)
    for table in TABLE_ORDER:
        if tables[table]:
            out[table] = tables[table]
    if state.simulation or blind_values:
        out["simulation"] = copy.deepcopy(state.simulation)
        if blind_values:
            out["simulation"][BLIND_OPTIONS_KEY] = blind_values
    cfg = state.changed_config()
    if cfg:
        out["config"] = _nest_config(cfg)
    launch = dict(state.launch)
    launch.update(tables["launch"])
    if launch:
        out["launch"] = launch
    if state.provenance:
        out["provenance"] = copy.deepcopy(state.provenance)
    if state.wizard_ui:
        out["wizard"] = copy.deepcopy(state.wizard_ui)
    return out


# -------------------------------------------------------------------------------- merge

def _remove_emitted(result: Dict[str, Any], loaded: Mapping[str, Any], current: Mapping[str, Any]) -> None:
    for key, old in loaded.items():
        if key in current:
            continue
        if isinstance(old, dict) and isinstance(result.get(key), dict):
            _remove_emitted(result[key], old, {})
            if not result[key]:
                del result[key]
        else:
            result.pop(key, None)


def _merge_into(result: Dict[str, Any], loaded: Mapping[str, Any], current: Mapping[str, Any]) -> None:
    _remove_emitted(result, loaded, current)
    for key, value in current.items():
        if isinstance(value, dict) and isinstance(result.get(key), dict):
            old = loaded.get(key)
            _merge_into(result[key], old if isinstance(old, dict) else {}, value)
        else:
            result[key] = copy.deepcopy(value)


def merge3(raw: Mapping[str, Any], loaded_emit: Mapping[str, Any], current_emit: Mapping[str, Any]) -> Dict[str, Any]:
    """Three-way merge used on save.

    Keys the wizard emitted at load time and no longer emits are removed; everything else in *raw*
    (unknown tables and keys) survives verbatim; the current emission wins elsewhere. Lists are
    replaced as a whole. ``[wizard]`` is always overwritten by the current emission.
    """
    result = copy.deepcopy(dict(raw))
    _merge_into(result, loaded_emit, current_emit)
    if "wizard" in current_emit:
        result["wizard"] = copy.deepcopy(current_emit["wizard"])
    else:
        result.pop("wizard", None)
    return result


def _drop_relocated(raw: Dict[str, Any], paths: List[List[str]]) -> None:
    """Remove keys the wizard moved elsewhere, and any table that this leaves empty."""
    for path in paths:
        chain: List[Dict[str, Any]] = [raw]
        for part in path[:-1]:
            nxt = chain[-1].get(part)
            if not isinstance(nxt, dict):
                break
            chain.append(nxt)
        else:
            chain[-1].pop(path[-1], None)
            for depth in range(len(chain) - 1, 0, -1):
                if not chain[depth]:
                    del chain[depth - 1][path[depth - 1]]


def merged_profile_dict(state: WizardState) -> Dict[str, Any]:
    """What :func:`save_profile` would write for *state* (without touching the disk)."""
    base = copy.deepcopy(state.raw_passthrough)
    _drop_relocated(base, state.relocated)
    return merge3(base, state.loaded_emit, to_profile_dict(state))


def dumps_profile(mapping: Mapping[str, Any]) -> str:
    return tomlw.dumps(mapping, header=HEADER, inline=INLINE_PATHS)


def render_profile(state: WizardState, *, now: Optional[_dt.datetime] = None) -> str:
    """The profile text :func:`save_profile` writes. Sets ``created``/``modified`` on *state* like a save does,
    but touches no file (the previews call this on a copy of the state)."""
    if state.read_only:
        raise ProfileError("this profile was written by a newer Fillet and is read-only")
    stamp = (now or _dt.datetime.now()).replace(microsecond=0)
    if state.created is None:
        state.created = stamp
    state.modified = stamp
    return dumps_profile(merged_profile_dict(state))


def save_profile(state: WizardState, path: str, *, now: Optional[_dt.datetime] = None) -> str:
    """Write *state* to *path* (atomically) and return the text written.

    Sets ``modified`` (and ``created`` on first save) from *now* (default: current local time,
    whole seconds). Afterwards the state's raw/loaded snapshots describe the file just written.
    """
    text = render_profile(state, now=now)
    directory = os.path.dirname(os.path.abspath(path)) or "."
    fd, tmp = tempfile.mkstemp(prefix=".fillet_run_", suffix=".tmp", dir=directory)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise
    state.raw_passthrough = _toml.loads(text)
    state.relocated = []
    state.loaded_emit = to_profile_dict(state)
    state.profile_path = os.path.abspath(path)
    return text


# ----------------------------------------------------------------------- config import

def _sha256_file(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def import_config_toml(state: WizardState, path: str) -> List[ImportMessage]:
    """Merge a plain Fillet ``--config`` TOML into *state*; return what happened.

    Known keys are stored (flag-backed keys become options), values equal to the effective default
    are dropped and counted, unknown keys are reported with a close-match suggestion and not
    imported, and ``min_composite_authenticity`` is handled specially: the command-line default
    (0.20) always overrides a file value, so a different value in the file has no effect today. It is
    not imported; a warning explains how to set the option instead.
    """
    cat = state.catalogue
    try:
        with open(path, "rb") as fh:
            tree = _toml.load(fh)
    except (OSError, _toml.TOMLDecodeError) as exc:
        raise ProfileError("cannot import %s: %s" % (path, exc)) from exc
    messages: List[ImportMessage] = []
    dropped = applied = 0
    for section, key, value in _flatten_config(cat, tree):
        rec = cat.by_config(section, key)
        label = "%s.%s" % (section, key) if section else key
        if rec is None:
            if section and key in code_read_keys():
                state.set_config(section, key, value)
                applied += 1
                messages.append(_code_only_message(section, key))
                continue
            hint = _suggest(key, _config_key_pool(cat, section))
            text = "`%s` is not a Fillet setting" % key
            if hint:
                text += "; did you mean `%s`?" % hint
            messages.append(ImportMessage("error", "unknown_key", text, label, hint))
            continue
        problem = _type_problem(rec, value)
        if problem:
            messages.append(ImportMessage("error", "bad_value", "`%s`: %s (got %r)" % (label, problem, value), label))
            continue
        default = state.defaults().get(rec.id)
        if rec.id == "min-composite-authenticity" and default is not None:
            if not values_equal(value, default.value):
                messages.append(ImportMessage(
                    "warning", "composite_trap",
                    "`min_composite_authenticity = %s` in a config file has no effect: the command-line default %s "
                    "always overrides it. Importing the effective value (%s). To use %s, set the option "
                    "--min-composite-authenticity %s in the wizard." % (value, default.value, default.value, value, value),
                    label))
            else:
                dropped += 1
            continue
        stored = state.set_config(section, key, value)
        if stored:
            applied += 1
            if rec.cli is not None:
                messages.append(ImportMessage(
                    "info", "to_option", "`%s` is set as the option --%s (the flag always wins over a config file)" % (label, rec.id), label))
        else:
            dropped += 1
    if dropped:
        messages.append(ImportMessage("info", "dropped_defaults", "%d value(s) equal to the default were dropped" % dropped))
    messages.append(ImportMessage("info", "imported", "%d setting(s) imported from %s" % (applied, os.path.basename(path))))
    state.provenance["imported_config"] = {"path": os.path.abspath(path), "sha256": _sha256_file(path)}
    state.messages.extend(messages)
    return messages
