"""Wiring audit: every editable catalogue option really reaches the command it is emitted for.

For each option of each workflow a legal, non-default value is set and carried through the whole chain:

* command-line options: ``build_invocation`` -> the real argparse tree -> the parsed namespace holds the
  value (and differs from a run without it); options that also feed the classifier (the quick-LCA flags)
  must show up in ``effective_config``;
* TOML-only keys: the generated config file is read back with ``load_config`` and ``effective_config``
  shows the value.

A static scan then lists, per command, the argparse dests that no code reads. Any such dest must be
marked in the catalogue text (``status = "unwired"``, or ``inert_in`` for one command only). The quick-LCA
dests are read through the ``QUICK_LCA_FLAGS`` table, so they are checked by behaviour instead.
"""
from __future__ import annotations

import ast
import os
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import pytest

from fillet import cli
from fillet.config import load_config
from fillet.wizard import validate as V
from fillet.wizard.catalogue import RUN_WORKFLOWS, Record, load_catalogue
from fillet.wizard.defaults import _section, effective_config, parser_defaults
from fillet.wizard.emit import _PATH_STR_IDS, build_invocation, _bool_flag
from fillet.wizard.state import WizardState

SRC = Path(cli.__file__).resolve().parent
CAT = load_catalogue()

BASE_OPTIONS: Dict[str, Dict[str, Any]] = {
    "batch": {},
    "metagenome": {"sample-id": "wiz1", "outdir": "/wiz/out", "nodes": "/wiz/nodes.dmp"},
    "classify": {"input": ["/wiz/a.tsv"], "outdir": "/wiz/out", "nodes": "/wiz/nodes.dmp"},
}
# Options a value cannot be invented for generically (free text with a required meaning, or options that
# are not part of a run at all).
SPECIAL_VALUES: Dict[str, Any] = {
    "generate-template": None,
    "threads": 7,
    "yes": True,
    "read-ledger": "full",
}
SKIP_IDS = frozenset(("generate-template",))


# Options that cannot be combined with part of the base set of a workflow.
DROP_FROM_BASE = {("classify", "taxonomy-tsv"): ("nodes",)}
# Switches that have only an "on" flag and are on by default: the command line cannot turn them off, so the
# wizard has no way to set a non-default value (recorded here, reported in the build log).
NOT_EDITABLE = {("metagenome", "verbose")}


def _state(workflow: str, drop: Tuple[str, ...] = ()) -> WizardState:
    state = WizardState(workflow=workflow, name="wire")
    state.launch = {"python": "/opt/fillet/bin/python", "method": "foreground"}
    for key, value in BASE_OPTIONS[workflow].items():
        if key not in drop:
            state.set_option(key, value)
    return state


def legal_value(rec: Record, workflow: str, state: WizardState) -> Any:
    """A value of the right kind that differs from the effective default."""
    if rec.id in SPECIAL_VALUES:
        return SPECIAL_VALUES[rec.id]
    default = state.defaults().get(rec.id)
    dv = default.value if default is not None else None
    rng = rec.range or {}
    kind = rec.type
    if kind == "bool":
        return (not dv) if isinstance(dv, bool) else True
    if kind == "int":
        base = dv if isinstance(dv, int) and not isinstance(dv, bool) else 3
        value = base + 1
        if "max" in rng and value > rng["max"]:
            value = base - 1
        return value
    if kind == "float":
        base = float(dv) if isinstance(dv, (int, float)) and not isinstance(dv, bool) else 0.4
        value = base + 0.125
        if "max" in rng and value > rng["max"]:
            value = base - 0.125
        return value
    if kind == "choice":
        for choice in rec.choices or []:
            if choice != dv:
                return choice
        return None
    if kind == "threads":
        return 7
    if kind == "path" or rec.id in _PATH_STR_IDS:
        return "/wiz/test/path.txt"
    if kind == "path_list":
        return ["/wiz/a.txt", "/wiz/b.txt"]
    if kind == "str_list":
        return ["alpha", "beta"]
    return "wizardtest"


def _expected_dest(rec: Record, workflow: str, value: Any) -> Any:
    """What the parsed namespace must hold for *value* (None: only check that it changed)."""
    if rec.is_bool:
        # The flag the emitter chose, looked up in the real parser: it must set this record's dest.
        flag = _bool_flag(rec, workflow, bool(value))
        parser = V._quiet_parser()
        sub = next(a.choices[workflow] for a in parser._actions if a.__class__.__name__ == "_SubParsersAction")
        action = sub._option_string_actions[flag]
        assert action.dest == rec.dest_for(workflow), (rec.id, flag, action.dest)
        if action.__class__.__name__ == "BooleanOptionalAction":      # --X / --no-X owned by one action
            return not flag.startswith("--no-")
        if action.__class__.__name__ == "_EnvFlagAction":             # stores True (and exports an env var)
            return True
        return action.const
    if rec.type == "threads":
        return value
    if rec.type == "path":
        return os.path.normpath(value)
    if rec.type == "path_list":
        return [os.path.normpath(v) for v in value]
    return value


def _same(got: Any, wanted: Any) -> bool:
    if isinstance(wanted, bool) or isinstance(got, bool):
        return got is wanted
    if isinstance(wanted, (int, float)) and isinstance(got, (int, float)):
        return abs(float(got) - float(wanted)) < 1e-9
    if isinstance(wanted, list) and not isinstance(got, list):
        return [got] == wanted
    if isinstance(got, list) and not isinstance(wanted, list):
        return got == [wanted]
    return got == wanted


def _parsed(state: WizardState) -> Any:
    inv = build_invocation(state, folder="/wiz/profiles")
    return inv, V.parse_cli_args(V._resolve_for_parse(inv.cli_args))


def _cli_records(workflow: str) -> List[Record]:
    return [r for r in CAT.records if r.scope == "run" and r.cli and r.applies_to(workflow)
            and r.id not in SKIP_IDS and r.status != "unwired" and workflow not in (r.inert_in or [])]


# ---------------------------------------------------------------------------- behaviour

@pytest.mark.parametrize("workflow", RUN_WORKFLOWS)
def test_every_cli_option_reaches_the_parsed_namespace(workflow):
    base_state = _state(workflow)
    _inv, base_ns = _parsed(base_state)
    failures: List[str] = []
    checked = 0
    not_editable = set()
    for rec in _cli_records(workflow):
        state = _state(workflow, DROP_FROM_BASE.get((workflow, rec.id), ()))
        value = legal_value(rec, workflow, state)
        if value is None:
            failures.append("%s: no legal value could be invented" % rec.id)
            continue
        if rec.is_bool and _bool_flag(rec, workflow, bool(value)) is None:
            not_editable.add((workflow, rec.id))
            continue
        if not state.set_option(rec.id, value):
            failures.append("%s: %r equals the default and was dropped" % (rec.id, value))
            continue
        try:
            inv, ns = _parsed(state)
        except Exception as exc:
            failures.append("%s=%r: %s: %s" % (rec.id, value, type(exc).__name__, exc))
            continue
        checked += 1
        dest = rec.dest_for(workflow)
        got = getattr(ns, dest, "<missing>")
        wanted = _expected_dest(rec, workflow, value)
        if not _same(got, wanted):
            failures.append("%s=%r: --%s parsed as %r, expected %r" % (rec.id, value, dest, got, wanted))
        elif _same(got, getattr(base_ns, dest, "<missing>")) and rec.id not in ("threads", "yes"):
            failures.append("%s: value is the same as without the option" % rec.id)
        if rec.id == "threads" and ns.threads != 7:
            failures.append("threads not applied")
    assert failures == [], "\n".join(failures)
    assert not_editable == {(w, r) for w, r in NOT_EDITABLE if w == workflow}
    assert checked > 100 or workflow == "classify"


@pytest.mark.parametrize("workflow", RUN_WORKFLOWS)
def test_options_that_feed_the_classifier_show_up_in_effective_config(workflow):
    failures: List[str] = []
    seen = 0
    for rec in _cli_records(workflow):
        if not rec.config:
            continue
        state = _state(workflow)
        value = legal_value(rec, workflow, state)
        if value is None or not state.set_option(rec.id, value):
            continue
        cfg = effective_config(state)
        section = _section(cfg, rec.config["section"])
        got = None if section is None else section.get(rec.config["key"], "<missing>")
        seen += 1
        if got == "<missing>" or not _same(got, value):
            failures.append("%s=%r: effective_config has %s.%s = %r" % (rec.id, value, rec.config["section"], rec.config["key"], got))
    assert failures == [], "\n".join(failures)
    assert seen >= 40


def test_toml_only_keys_reach_load_config_and_effective_config():
    failures: List[str] = []
    seen = 0
    for rec in CAT.records:
        if rec.scope != "run" or rec.cli or not rec.config:
            continue
        state = _state("batch")
        value = legal_value(rec, "batch", state)
        if value is None:
            failures.append("%s: no legal value" % rec.id)
            continue
        section, key = rec.config["section"], rec.config["key"]
        try:
            if not state.set_config(section, key, value):
                failures.append("%s: %r equals the default" % (rec.id, value))
                continue
            inv = build_invocation(state, folder="/wiz/profiles")
        except Exception as exc:
            failures.append("%s: %s: %s" % (rec.id, type(exc).__name__, exc))
            continue
        assert inv.config_toml and "--config" in inv.argv
        with tempfile.TemporaryDirectory(prefix="wiring_") as tmp:
            path = os.path.join(tmp, "c.toml")
            Path(path).write_text(inv.config_toml, encoding="utf-8")
            loaded = _section(load_config(path), section)
        got = None if loaded is None else loaded.get(key, "<missing>")
        effective = _section(effective_config(state), section)
        eff = None if effective is None else effective.get(key, "<missing>")
        seen += 1
        if not _same(got, value) or not _same(eff, value):
            failures.append("%s=%r: load_config %r, effective_config %r" % (rec.id, value, got, eff))
    assert failures == [], "\n".join(failures)
    assert seen >= 30


def test_a_plain_switch_takes_its_default_from_each_command():
    """--verbose is on by default for metagenome and off for classify; the wizard must say so."""
    assert _state("metagenome").defaults()["verbose"].value is True
    assert _state("classify").defaults()["verbose"].value is False
    assert parser_defaults("classify").verbose is False and parser_defaults("metagenome").verbose is True
    state = _state("classify")
    assert state.set_option("verbose", True) and "--verbose" in build_invocation(state, folder="/wiz/profiles").argv


def test_quick_lca_keys_are_never_written_to_the_config_file():
    state = _state("batch")
    state.set_option("min-node-posterior", 0.9)
    state.set_config("weights", "habitat_prior", 0.2)
    inv = build_invocation(state, folder="/wiz/profiles")
    assert "min_node_posterior" not in inv.config_toml and "--min-node-posterior" in inv.argv


# -------------------------------------------------------------------------------- static scan

def _functions(path: Path) -> Dict[str, ast.FunctionDef]:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    return {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}


def _reads(fn: ast.FunctionDef, params: set) -> set:
    out = set()
    for node in ast.walk(fn):
        if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name) and node.value.id in params:
            out.add(node.attr)
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("getattr", "hasattr") \
                and len(node.args) >= 2 and isinstance(node.args[0], ast.Name) and node.args[0].id in params \
                and isinstance(node.args[1], ast.Constant):
            out.add(node.args[1].value)
    return out


def dests_read_by(command_function: str) -> set:
    """Namespace attributes read by *command_function* and by the helpers it passes the namespace to."""
    funcs = _functions(SRC / "cli.py")
    funcs.update(_functions(SRC / "preflight_guards.py"))
    seen, todo, reads = {command_function}, [command_function], set()
    while todo:
        fn = funcs[todo.pop()]
        params = {"args"} | ({a.arg for a in fn.args.args} & {"ns", "a"})
        reads |= _reads(fn, params)
        for node in ast.walk(fn):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in funcs \
                    and node.func.id not in seen:
                gives = any(isinstance(x, ast.Name) and x.id in params for x in node.args) \
                    or any(isinstance(k.value, ast.Name) and k.value.id in params for k in node.keywords)
                if gives:
                    seen.add(node.func.id)
                    todo.append(node.func.id)
    return reads


COMMAND_FUNCTIONS = {"batch": "cmd_batch", "metagenome": "cmd_metagenome", "classify": "cmd_classify"}


def unread_dests() -> List[Tuple[str, str, str]]:
    """(workflow, option id, dest) for every option whose dest its command never reads (quick-LCA dests excluded)."""
    quick = {key for _flag, _section_name, key, _c in cli.QUICK_LCA_FLAGS}
    # Switches made with cli._EnvFlagAction export an environment variable that cmd_classify reads (_env_flag), so the
    # orchestrators (batch, metagenome) do not read the dest themselves yet the option works.
    quick |= {"damage_plot_pages", "viewer_json"}
    out = []
    for workflow, func in COMMAND_FUNCTIONS.items():
        read = dests_read_by(func)
        for rec in CAT.records:
            if rec.scope != "run" or not rec.cli or not rec.applies_to(workflow):
                continue
            dest = rec.dest_for(workflow)
            if dest in quick or dest in read:
                continue
            out.append((workflow, rec.id, dest))
    return out


def test_every_unread_dest_is_marked_unwired_in_the_catalogue_text():
    unmarked = []
    for workflow, rid, dest in unread_dests():
        rec = CAT.get(rid)
        if rec.status == "unwired" or workflow in (rec.inert_in or []):
            continue
        unmarked.append("%s --%s (dest %s)" % (workflow, rid, dest))
    assert unmarked == [], "mark these `status = \"unwired\"` (or `inert_in`) in catalogue_text.toml:\n" + "\n".join(unmarked)


def test_the_known_unread_dests():
    """The scan finds exactly these; a change means a new option was added or one became wired."""
    found = unread_dests()
    ids = {(w, rid) for w, rid, _d in found}
    assert ids == {("classify", "curate-refs"), ("classify", "min-ref-length"), ("classify", "max-ref-n-fraction"),
                   ("batch", "benchmark-subfolder"), ("metagenome", "benchmark-subfolder"), ("classify", "benchmark-subfolder")}
    for workflow, rid, _dest in found:
        rec = CAT.get(rid)
        assert rec.status == "unwired" or workflow in rec.inert_in, (workflow, rid)


def test_unwired_and_inert_options_warn_when_set():
    for rid, workflow in (("evalue", "batch"), ("min-ref-length", "classify"), ("curate-refs", "classify")):
        rec = CAT.get(rid)
        state = _state(workflow)
        state.set_option(rid, legal_value(rec, workflow, state))
        report = V.validate(state, ("cheap",))
        assert any(i.code == "OPTION_UNWIRED" and i.field == rid for i in report.issues), (workflow, rid)


def test_unwired_records_carry_a_reason():
    for rec in CAT.records:
        if rec.status in ("unwired", "experimental", "deprecated") or rec.inert_in:
            assert rec.status_note, rec.id

