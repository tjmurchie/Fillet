"""Dump a machine-independent snapshot of the Fillet argparse tree.

The snapshot records, for every subcommand and every action: option strings,
dest, default (as repr), choices, nargs, required, type name, help text and the
argparse group title. It is used to prove that wizard work does not change the
existing command-line surface.

Machine independence: the `--threads` default is computed from the CPU count at
import time. Wherever an action's default equals that runtime value it is stored
as the string "RUNTIME", and the number is masked in the help text.

Usage:
    PYTHONPATH=<repo>/src python tools/wizard/dump_parser_snapshot.py --out FILE
    PYTHONPATH=<repo>/src python tools/wizard/dump_parser_snapshot.py --check FILE
        (exit 1 if the live parser differs from FILE)
    PYTHONPATH=<repo>/src python tools/wizard/dump_parser_snapshot.py --ignore-commands run,wizard --check FILE
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from typing import Any, Dict, Iterable, List, Optional

RUNTIME = "RUNTIME"
THREADS_MASK = "<DEFAULT_THREADS>"


def _type_name(action: argparse.Action) -> str:
    typ = action.type
    if typ is None:
        return ""
    return getattr(typ, "__name__", None) or str(typ)


def _group_titles(parser: argparse.ArgumentParser) -> Dict[int, str]:
    out: Dict[int, str] = {}
    for grp in parser._action_groups:
        for act in grp._group_actions:
            out[id(act)] = grp.title or ""
    return out


def _subparsers(parser: argparse.ArgumentParser) -> Dict[str, argparse.ArgumentParser]:
    subs: Dict[str, argparse.ArgumentParser] = {}
    for act in parser._actions:
        if isinstance(act, argparse._SubParsersAction):
            for name, sp in act.choices.items():
                subs[name] = sp
    return subs


def _default_repr(action: argparse.Action, runtime_threads: Optional[int]) -> str:
    default = action.default
    if default is argparse.SUPPRESS:
        return "<SUPPRESS>"
    if (
        runtime_threads is not None
        and "--threads" in action.option_strings
        and default == runtime_threads
        and not isinstance(default, bool)
    ):
        return RUNTIME
    return repr(default)


def _help_text(action: argparse.Action, runtime_threads: Optional[int],
               default_is_runtime: bool) -> str:
    text = action.help if isinstance(action.help, str) else (
        "<SUPPRESS>" if action.help is argparse.SUPPRESS else "")
    if default_is_runtime and runtime_threads is not None:
        text = re.sub(r"\b%d\b" % runtime_threads, THREADS_MASK, text)
    return text


def snapshot(ignore_commands: Iterable[str] = ()) -> Dict[str, Any]:
    from fillet import cli

    parser = cli.build_parser()
    runtime_threads = getattr(cli, "_DEFAULT_THREADS", None)
    skip = set(ignore_commands)
    result: Dict[str, Any] = {}
    for name, sp in sorted(_subparsers(parser).items()):
        if name in skip:
            continue
        titles = _group_titles(sp)
        actions: List[Dict[str, Any]] = []
        for act in sp._actions:
            if isinstance(act, (argparse._HelpAction, argparse._SubParsersAction)):
                continue
            default = _default_repr(act, runtime_threads)
            actions.append({
                "option_strings": list(act.option_strings),
                "dest": act.dest,
                "action": type(act).__name__,
                "default": default,
                "choices": [repr(c) for c in act.choices] if act.choices else None,
                "nargs": act.nargs if act.nargs is None or isinstance(act.nargs, (int, str)) else repr(act.nargs),
                "required": bool(getattr(act, "required", False)),
                "type": _type_name(act),
                "help": _help_text(act, runtime_threads, default == RUNTIME),
                "group": titles.get(id(act), ""),
            })
        result[name] = {"actions": actions}
    return result


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", help="write the snapshot JSON to this file")
    ap.add_argument("--check", help="compare the live parser against this snapshot file")
    ap.add_argument("--ignore-commands", default="",
                    help="comma-separated subcommand names to leave out (e.g. newly added ones)")
    ns = ap.parse_args(argv)
    ignore = [c for c in ns.ignore_commands.split(",") if c]
    snap = snapshot(ignore)
    text = json.dumps(snap, indent=1, sort_keys=True, ensure_ascii=False) + "\n"
    if ns.out:
        with open(ns.out, "w", encoding="utf-8") as fh:
            fh.write(text)
        print("wrote %d subcommands, %d actions to %s" % (
            len(snap), sum(len(v["actions"]) for v in snap.values()), ns.out))
    if ns.check:
        with open(ns.check, encoding="utf-8") as fh:
            expected = fh.read()
        if expected != text:
            print("parser snapshot differs from %s" % ns.check, file=sys.stderr)
            return 1
        print("parser snapshot matches %s" % ns.check)
    if not ns.out and not ns.check:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
