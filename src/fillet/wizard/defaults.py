"""Effective defaults: what a run does for each option when the user sets nothing.

Fillet's defaults live in four places (argparse, ``default_config.toml``, the CLI-only quick-LCA
defaults, and fallbacks inside ``relic_lca.py``). This module resolves them by calling the real
functions (``build_parser``, ``load_config``, ``apply_mode_profile``, ``apply_config_overrides``),
so layering semantics are inherited rather than re-implemented.

Sources reported per option:
  argparse       value comes from the parser default
  toml           value comes from default_config.toml (or the chosen --mode profile)
  cli_only       parser default that exists only on the command line (no TOML key)
  code_fallback  value the classifier uses when neither the parser nor the TOML supplies one
  auto           no fixed value: the pipeline decides at run time (see ``Default.note``)
  runtime        depends on the computer that runs the job (threads)
"""
from __future__ import annotations

import argparse
import os
import tempfile
from dataclasses import dataclass
from functools import lru_cache
from typing import Any, Dict, List, Mapping, Optional

from . import tomlw
from .catalogue import PREPARE_WORKFLOWS, RUN_WORKFLOWS, Catalogue, Record, load_catalogue

SOURCES = ("argparse", "toml", "cli_only", "code_fallback", "auto", "runtime")


@dataclass(frozen=True)
class Default:
    """Effective default of one option."""

    value: Any
    source: str
    note: Optional[str] = None


def _subparsers() -> Dict[str, argparse.ArgumentParser]:
    from fillet import cli

    parser = cli.build_parser()
    out: Dict[str, argparse.ArgumentParser] = {}
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            out.update(action.choices)
    return out


@lru_cache(maxsize=None)
def _parser_default_values(command: str) -> Dict[str, Any]:
    parser = _subparsers()[command]
    values: Dict[str, Any] = {}
    for action in parser._actions:
        if action.dest in (argparse.SUPPRESS, "help") or isinstance(action, argparse._SubParsersAction):
            continue
        values[action.dest] = parser.get_default(action.dest)
    return values


def parser_defaults(command: str) -> argparse.Namespace:
    """Namespace holding every argparse default of *command* (what ``parse_args`` would start from).

    Built from the parser's own defaults so commands with required arguments need no dummy argv.
    """
    return argparse.Namespace(**_parser_default_values(command))


def threads_default() -> int:
    """Fillet's own thread default on this computer: max(4, 80% of CPUs)."""
    from fillet import cli

    return int(cli._DEFAULT_THREADS)


def threads_display(cpu_count: Optional[int] = None) -> str:
    """Human text for the runtime thread default, e.g. ``max(4, 80% of CPUs) = 102 on this computer``."""
    n = threads_default() if cpu_count is None else max(4, int(cpu_count * 0.8))
    return "max(4, 80%% of CPUs) = %d on this computer" % n


def _section(cfg: Mapping[str, Any], dotted: str) -> Optional[Mapping[str, Any]]:
    node: Any = cfg
    for part in dotted.split("."):
        if not isinstance(node, Mapping) or part not in node:
            return None
        node = node[part]
    return node if isinstance(node, Mapping) else None


def resolved_config(mode: str = "auto") -> Dict[str, Any]:
    """Classifier config of a plain run: default_config.toml, then the --mode profile (real functions)."""
    from fillet import cli
    from fillet.config import load_config

    return cli.apply_mode_profile(load_config(None), mode)


def _resolve_record(
    rec: Record, workflow: str, cfg: Mapping[str, Any], raw_cfg: Mapping[str, Any], mode: str,
) -> Default:
    if rec.id in ("threads", "prepare.threads"):
        return Default("auto", "runtime", threads_display())
    cfg_value: Any = None
    cfg_present = False
    cfg_from_profile = False
    if rec.config:
        section = _section(cfg, rec.config["section"])
        if section is not None and rec.config["key"] in section:
            cfg_present, cfg_value = True, section[rec.config["key"]]
            raw_section = _section(raw_cfg, rec.config["section"])
            cfg_from_profile = raw_section is None or rec.config["key"] not in raw_section
    if rec.cli:
        command = workflow if workflow in RUN_WORKFLOWS else rec.commands[0]
        dest = rec.dest_for(command)
        if rec.is_bool and rec.cli.get("bool_default") is not None:
            value = rec.cli["bool_default"]
            per = rec.cli.get("per_command", {}).get(command)
            # A plain on-switch can have a different default in each command (for example --verbose).
            if per and not rec.cli.get("inverse") and per.get("argparse_default") is not None:
                value = bool(per["argparse_default"])
            return Default(value, "argparse")
        live = _parser_default_values(command).get(dest) if dest else None
        if live is not None:
            return Default(live, "cli_only" if rec.is_quick_lca else "argparse", rec.default_note)
    if cfg_present:
        note = "from the --mode %s profile" % mode if cfg_from_profile else rec.default_note
        return Default(cfg_value, "toml", note)
    if rec.has_code_fallback:
        return Default(rec.code_fallback_default, "code_fallback", rec.default_note)
    if rec.is_bool and rec.cli:
        return Default(False, "argparse", rec.default_note)
    note = rec.default_note or (
        "not set in the shipped configuration; the pipeline chooses automatically" if rec.config
        else "chosen automatically when left empty"
    )
    return Default(None, "auto", note)


@lru_cache(maxsize=32)
def _effective_defaults_cached(workflow: str, mode: str) -> Dict[str, Default]:
    from fillet.config import default_config

    cat: Catalogue = load_catalogue()
    cfg = resolved_config(mode)
    raw_cfg = default_config()
    out: Dict[str, Default] = {}
    for rec in cat.records:
        if rec.scope == "sample" or not rec.applies_to(workflow):
            continue
        out[rec.id] = _resolve_record(rec, workflow, cfg, raw_cfg, mode)
    return out


def effective_defaults(workflow: str, mode: str = "auto") -> Dict[str, Default]:
    """Effective default of every run (or prepare) option for *workflow*, keyed by catalogue id.

    ``threads`` is reported with source ``runtime`` and the host-specific number only in the note,
    so nothing machine-specific is ever stored as a value.
    """
    if workflow not in RUN_WORKFLOWS and workflow not in PREPARE_WORKFLOWS:
        raise ValueError("unknown workflow %r" % (workflow,))
    base = _effective_defaults_cached(workflow, mode or "auto")
    out = dict(base)
    for rid in ("threads", "prepare.threads"):
        if rid in out:
            out[rid] = Default("auto", "runtime", threads_display())
    return out


def default_for(workflow: str, option_id: str, mode: str = "auto") -> Default:
    """Effective default of one option; KeyError when the option does not apply to *workflow*."""
    return effective_defaults(workflow, mode)[option_id]


def counts_by_source(defaults: Mapping[str, Default], ids: Optional[Any] = None) -> Dict[str, int]:
    """How many options resolve from each source (optionally restricted to *ids*)."""
    out = {s: 0 for s in SOURCES}
    for rid, d in defaults.items():
        if ids is None or rid in ids:
            out[d.source] += 1
    return out


@lru_cache(maxsize=1)
def code_read_keys() -> Dict[str, List[Any]]:
    """Config keys the classifier reads with a literal fallback: ``{key: [literal defaults]}``.

    Found by parsing ``relic_lca.py`` for ``<expr>.get("key", <literal>)`` calls (the module is not
    imported). Some real settings exist only here and not in ``default_config.toml`` (for example
    ``entropy_pool_by_species``); the wizard keeps such keys when a config file sets them.
    """
    import ast
    import importlib.util

    spec = importlib.util.find_spec("fillet.relic_lca")
    found: Dict[str, List[Any]] = {}
    if spec is None or not spec.origin:
        return found
    with open(spec.origin, "rb") as fh:
        tree = ast.parse(fh.read())
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr == "get"):
            continue
        if len(node.args) != 2 or not isinstance(node.args[0], ast.Constant) or not isinstance(node.args[0].value, str):
            continue
        try:
            literal = ast.literal_eval(node.args[1])
        except ValueError:
            continue
        found.setdefault(node.args[0].value, []).append(literal)
    return found


def code_only_default(key: str) -> Any:
    """The classifier's literal fallback for a code-only key, or None when it is not unique."""
    literals = code_read_keys().get(key, [])
    return literals[0] if literals and all(lit == literals[0] for lit in literals) else None


def _apply_option(ns: argparse.Namespace, rec: Record, workflow: str, value: Any) -> None:
    """Set the argparse dest that the flag for *rec* would set when the user passes *value*."""
    if not rec.cli or not rec.applies_to(workflow):
        return
    dest = rec.dest_for(workflow)
    if not dest:
        return
    if rec.id == "threads":
        return
    if rec.is_bool:
        cli = rec.cli
        if cli.get("negative_only"):
            setattr(ns, dest, (not value) if cli["action"] == "store_true" else bool(value))
        elif cli["action"] in ("store_true", "boolean_optional"):
            setattr(ns, dest, bool(value))
        return
    setattr(ns, dest, value)


def effective_config(state: Any) -> Dict[str, Any]:
    """Classifier config a run of *state* would use.

    Same layering as ``cmd_batch``/``cmd_metagenome``/``cmd_classify``: the user's TOML overrides
    (written to a temporary file and read by ``load_config``), then the ``--mode`` profile, then
    the command-line options of the state.
    """
    from fillet import cli
    from fillet.config import load_config

    workflow = state.workflow
    if workflow not in RUN_WORKFLOWS:
        raise ValueError("effective_config needs a run workflow, got %r" % (workflow,))
    cat = load_catalogue()
    overrides = {s: dict(v) for s, v in state.config_overrides.items() if v}
    if overrides:
        with tempfile.TemporaryDirectory(prefix="fillet_wizard_cfg_") as tmp:
            path = os.path.join(tmp, "overrides.toml")
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(tomlw.dumps(_nest_sections(overrides)))
            cfg = load_config(path)
    else:
        cfg = load_config(None)
    cfg = cli.apply_mode_profile(cfg, state.options.get("mode", "auto"))
    ns = parser_defaults(workflow)
    for rid, value in state.options.items():
        rec = cat.find(rid)
        if rec is not None:
            _apply_option(ns, rec, workflow, value)
    return cli.apply_config_overrides(cfg, ns)


def _nest_sections(sections: Mapping[str, Mapping[str, Any]]) -> Dict[str, Any]:
    """``{"damage.recovery": {...}}`` -> ``{"damage": {"recovery": {...}}}`` (merging shared prefixes)."""
    out: Dict[str, Any] = {}
    for dotted, values in sections.items():
        node = out
        for part in dotted.split("."):
            node = node.setdefault(part, {})
        node.update(values)
    return out
