"""The command-line surface that existed before the launch wizard is byte-for-byte unchanged.

``tests/fixtures/wizard/parser_baseline_v1_help.json`` was dumped from the parser of the pinned
commit (``parser_baseline_7af0e9e.json``, kept alongside) and then refreshed for help-text-only
changes (missing help strings added, one shared --last-m text) and for the four memory/IO options of
follow-up 1 (``--keep-kraken-cached`` and ``--prewarm-last-db`` on ``batch`` and ``metagenome``: the ONLY
parser changes since, plus ``--tier-filter``, ``--cells`` and ``--include-controls`` on ``plot`` for the evidence heatmap). Every one of its 34 subcommands
(option strings, dests, defaults, choices, nargs, types, help text and group titles) must still
match; the only additions allowed are ``run``, ``wizard`` and ``db`` (the local database registry).
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
BASELINE = ROOT / "tests" / "fixtures" / "wizard" / "parser_baseline_v1_help.json"
TOOL = ROOT / "tools" / "wizard" / "dump_parser_snapshot.py"
NEW_COMMANDS = {"run", "wizard", "db"}


def _load_tool():
    spec = importlib.util.spec_from_file_location("dump_parser_snapshot", TOOL)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


tool = _load_tool()
baseline = json.loads(BASELINE.read_text(encoding="utf-8"))
live = json.loads(json.dumps(tool.snapshot(ignore_commands=NEW_COMMANDS)))


def test_baseline_has_the_38_final_v1_subcommands():
    assert len(baseline) == 38
    assert not NEW_COMMANDS & set(baseline)


def test_only_run_wizard_and_db_are_new():
    full = tool.snapshot()
    assert set(full) - set(baseline) == NEW_COMMANDS
    assert set(baseline) <= set(full)


def test_live_subcommand_set_equals_the_baseline():
    assert sorted(live) == sorted(baseline)


@pytest.mark.parametrize("command", sorted(baseline))
def test_subcommand_is_identical(command):
    expected, actual = baseline[command]["actions"], live[command]["actions"]
    assert len(actual) == len(expected), "%s: option count changed" % command
    for old, new in zip(expected, actual):
        assert new == old, "%s %s changed" % (command, old["option_strings"] or old["dest"])


def test_snapshot_tool_check_mode_agrees(capsys):
    assert tool.main(["--ignore-commands", "run,wizard,db", "--check", str(BASELINE)]) == 0


def test_top_level_parser_is_unchanged_apart_from_the_two_choices():
    from fillet import cli
    parser = cli.build_parser()
    assert parser.prog == "fillet"
    assert parser.description == "Fillet: independent RELIC-LCA classifier + MEGAN-like browser for TackleBox."
    others = [a.option_strings for a in parser._actions if a.__class__.__name__ not in ("_SubParsersAction",)]
    assert others == [["-h", "--help"], ["--version"]]


def test_new_commands_add_no_option_to_existing_ones():
    """`--tiers` and friends belong to `run` only; `batch` keeps its flags."""
    from fillet import cli
    parser = cli.build_parser()
    subs = next(a.choices for a in parser._actions if a.__class__.__name__ == "_SubParsersAction")
    for command in ("batch", "metagenome", "classify"):
        flags = {s for a in subs[command]._actions for s in a.option_strings}
        assert not flags & {"--tiers", "--strict", "--check", "--emit", "--print-command", "--profile"}
