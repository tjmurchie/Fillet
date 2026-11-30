"""Every subcommand's --help renders, documents each option, and names its key flags."""
from __future__ import annotations

import argparse

import pytest

from fillet import cli

PARSER = cli.build_parser()
SUBS = next(a for a in PARSER._actions if isinstance(a, argparse._SubParsersAction)).choices

KEY_FLAGS = {
    "classify": ["--input", "--nodes", "--outdir", "--sample-sheet", "--fossil-table"],
    "metagenome": ["--outdir", "--kraken-db", "--blast-db-dir", "--threads", "--last-m"],
    "batch": ["--metadata", "--outdir", "--threads", "--last-m"],
    "gui": ["db"],
    "plot": ["--input", "--type"],
    "merge": ["--input", "--output"],
    "batch-status": ["--outdir"],
    "update-taxonomy": ["--outdir"],
    "download-nt": ["--outdir"],
    "build-kraken-db": ["--threads"],
    "build-palaeo-db": [],
    "plausibility": ["--verbose"],
    "wizard": ["--text", "--resume", "--monitor", "PROFILE"],
    "run": ["--profile", "--check", "--emit", "--print-command", "--strict", "--tiers"],
    "db": ["list", "register", "forget", "scan"],
    "deconvolve": ["--threads"],
    "bait-eval": ["--threads"],
}


def test_top_level_help_lists_every_subcommand_and_quick_start(capsys):
    with pytest.raises(SystemExit) as exc:
        PARSER.parse_args(["-h"])
    assert exc.value.code == 0
    out = capsys.readouterr().out
    for name in SUBS:
        assert name in out
    assert "fillet wizard" in out and "Quick start" in out


@pytest.mark.parametrize("name", sorted(SUBS))
def test_subcommand_help_renders(name, capsys):
    with pytest.raises(SystemExit) as exc:
        PARSER.parse_args([name, "-h"])
    assert exc.value.code == 0
    out = capsys.readouterr().out
    assert "usage:" in out
    for flag in KEY_FLAGS.get(name, []):
        assert flag in out, "%s --help does not mention %s" % (name, flag)


@pytest.mark.parametrize("name", sorted(SUBS))
def test_every_option_has_help_text(name):
    missing = []
    for act in SUBS[name]._actions:
        if isinstance(act, (argparse._HelpAction, argparse._SubParsersAction)):
            continue
        if act.help is None or not str(act.help).strip():
            missing.append("/".join(act.option_strings) or act.dest)
    assert not missing, "%s: options without help: %s" % (name, missing)


def test_nested_db_subcommands_render(capsys):
    db = SUBS["db"]
    nested = next(a for a in db._actions if isinstance(a, argparse._SubParsersAction)).choices
    for name in nested:
        with pytest.raises(SystemExit) as exc:
            db.parse_args([name, "-h"])
        assert exc.value.code == 0
        assert "usage:" in capsys.readouterr().out
