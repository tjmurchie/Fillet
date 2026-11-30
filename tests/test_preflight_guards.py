"""The argument guards moved into fillet.preflight_guards without any change in behaviour.

``tests/fixtures/wizard/guard_baseline.json`` was recorded by tools/wizard/record_guard_baseline.py
against the command line as it was before the guards were extracted. The matrix is re-run here and
must reproduce every return code, stdout and stderr exactly. The guard functions are also tested
directly (they must not print, and they report every problem rather than only the first).
"""
from __future__ import annotations

import argparse
import importlib.util
import io
import json
import contextlib
from pathlib import Path

import pytest

from fillet import cli, preflight_guards

ROOT = Path(__file__).resolve().parent.parent
BASELINE = ROOT / "tests" / "fixtures" / "wizard" / "guard_baseline.json"
RECORDER = ROOT / "tools" / "wizard" / "record_guard_baseline.py"


def _load_recorder():
    spec = importlib.util.spec_from_file_location("record_guard_baseline", RECORDER)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


recorder = _load_recorder()
BASE = {row["case"]: row for row in json.loads(BASELINE.read_text(encoding="utf-8"))}


def test_baseline_covers_the_whole_matrix():
    assert sorted(BASE) == sorted(name for name, _a, _b in recorder.MATRIX)
    assert len(BASE) >= 40


@pytest.mark.parametrize("name,argv,answer", recorder.MATRIX, ids=[m[0] for m in recorder.MATRIX])
def test_guard_matrix_reproduces_baseline(name, argv, answer):
    fresh = recorder.run_case(argv, answer)
    fresh["case"] = name
    assert fresh == BASE[name]


def test_matrix_exercises_every_guard_outcome():
    codes = {row["rc"] for row in BASE.values()}
    assert {0, 1, 2} <= codes
    assert any(row["pipeline"] for row in BASE.values())
    assert any("Warning: --threads-per-sample" in row["stderr"] for row in BASE.values())


# ------------------------------------------------------------------ direct guard calls

def _batch_ns(**kw):
    parser = cli.build_parser()
    argv = ["batch", "--metadata", "m.tsv", "--outdir", "o", "--nodes", "n.dmp"]
    for key, value in kw.items():
        argv += value
    return parser.parse_args(argv)


def test_batch_guard_clean():
    errors, warnings = preflight_guards.batch_guard_errors(_batch_ns())
    assert errors == [] and warnings == []


def test_batch_guard_reports_every_missing_required_option_in_order():
    ns = cli.build_parser().parse_args(["batch"])
    errors, warnings = preflight_guards.batch_guard_errors(ns)
    assert errors == ["--metadata is required", "--outdir is required", "--nodes (NCBI nodes.dmp) is required"]
    assert warnings == []


def test_batch_guard_shared_db_flags_pluralise():
    one = _batch_ns(a=["--no-shared-db"], b=["--anchor-pull"])
    errors, _ = preflight_guards.batch_guard_errors(one)
    assert len(errors) == 1 and errors[0].startswith("--anchor-pull only works when")
    two = _batch_ns(a=["--no-shared-db"], b=["--anchor-pull"], c=["--organelle-cap", "4"])
    errors, _ = preflight_guards.batch_guard_errors(two)
    assert errors[0].startswith("--anchor-pull, --organelle-cap only work when")
    assert "remove these flags." in errors[0]


def test_batch_guard_threads_warning_is_a_warning_not_an_error():
    ns = _batch_ns(a=["--threads", "32"], b=["--threads-per-sample", "8"])
    errors, warnings = preflight_guards.batch_guard_errors(ns)
    assert errors == []
    assert len(warnings) == 1 and "implies 4 parallel samples" in warnings[0]


def test_batch_guard_plausibility_error_text_matches_the_wrapper():
    ns = _batch_ns(a=["--plausible-taxa", "/nonexistent_guard/x.tsv"])
    errors, _ = preflight_guards.batch_guard_errors(ns)
    assert errors == [cli._validate_plausibility_inputs(ns)]
    assert "not found" in errors[0]


def test_metagenome_guard_lists_all_problems():
    ns = cli.build_parser().parse_args(
        ["metagenome", "--sample-id", "a/b", "--outdir", "o", "--nodes", "n", "--query", "q", "--bam", "b",
         "--anchor-pull", "--organelle-cap", "3"])
    errors, warnings = preflight_guards.metagenome_guard_errors(ns)
    assert len(errors) == 4
    assert errors[0].startswith("--sample-id 'a/b' cannot be used as a folder name")
    assert errors[1] == "--query, --fastq-r1, and --bam are mutually exclusive"
    assert errors[2].startswith("--anchor-pull is not supported")
    assert errors[3].startswith("--organelle-cap is not supported")
    assert warnings == []


def test_metagenome_guard_from_stage_allows_no_input():
    ns = cli.build_parser().parse_args(
        ["metagenome", "--sample-id", "s", "--outdir", "o", "--nodes", "n", "--from-stage", "classify"])
    assert preflight_guards.metagenome_guard_errors(ns) == ([], [])


def test_classify_guard_has_nothing_to_report():
    ns = cli.build_parser().parse_args(["classify", "--input", "a.tsv", "--outdir", "o", "--nodes", "n.dmp"])
    assert preflight_guards.classify_guard_errors(ns) == ([], [])


def test_guards_never_print():
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        preflight_guards.batch_guard_errors(cli.build_parser().parse_args(["batch"]))
        preflight_guards.metagenome_guard_errors(cli.build_parser().parse_args(
            ["metagenome", "--sample-id", "s", "--outdir", "o", "--nodes", "n"]))
    assert out.getvalue() == "" and err.getvalue() == ""


def test_recorder_check_mode_agrees(tmp_path):
    out = tmp_path / "again.json"
    assert recorder.main(["--out", str(out)]) == 0
    assert out.read_text(encoding="utf-8") == BASELINE.read_text(encoding="utf-8")
