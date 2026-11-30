"""Acceptance: the wizard reproduces the nine Final v1 batch commands.

For each row of the real ``batches.tsv`` (read only; the test skips when the file is absent) a wizard
state is built the way the GUI would build it, its command is emitted, and it is compared with the
argument list that ``run_final_v1.sh`` builds (the ``ARGS=( ... )`` block, ported below).

Site wrappers that are not part of the Fillet command are left out on both sides: the pinned
PYTHONPATH snapshot, BenchMark marks, ``env -C <OUT>``, stdout redirection and done markers.
"""
from __future__ import annotations

import csv
import os
import shlex
import subprocess
from pathlib import Path
from typing import Dict, List

import pytest

from fillet.cli import build_parser
from fillet.wizard import launch, profile
from fillet.wizard.emit import build_invocation, shell_command_text
from fillet.wizard.state import WizardState

import wizard_golden_support as gold

ROOT = os.environ.get("FILLET_TEST_FINALV1_ROOT") or os.path.join(os.sep, "nonexistent-fillet-test-data", "FinalV1")
PLAN = ROOT + "/batches.tsv"
KRAKEN_DB = os.environ.get("FILLET_TEST_KRAKEN_DB") or os.path.join(os.sep, "nonexistent-fillet-test-data", "kraken_db")
NTDIR = os.environ.get("FILLET_TEST_NT_DIR") or os.path.join(os.sep, "nonexistent-fillet-test-data", "nt")
TAXDIR = os.environ.get("FILLET_TEST_TAXDB") or os.path.join(os.sep, "nonexistent-fillet-test-data", "taxdb")
NT_INDEX = NTDIR + "/nt_accession_index.tsv.gz"
THREADS = 48
BATCH_ORDER = ["Patagonia", "Ontario", "Yukon", "WEurope", "NZ", "EAfrica", "Marine", "Australia", "SEA390"]


def _read_rows() -> List[Dict[str, str]]:
    if not os.path.exists(PLAN):
        return []
    with open(PLAN, newline="", encoding="utf-8") as fh:
        lines = [ln for ln in fh if ln.strip()]
    header = lines[0].lstrip("#").rstrip("\n").split("\t")
    return [dict(zip(header, ln.rstrip("\n").split("\t"))) for ln in lines[1:] if not ln.startswith("#")]


ROWS = _read_rows()
needs_plan = pytest.mark.skipif(not ROWS, reason="%s is not available" % PLAN)


def expected_argv(row: Dict[str, str]) -> List[str]:
    """The ``ARGS=( ... )`` block of run_final_v1.sh (lines 244-263) for one batch row."""
    out = "%s/runs/%s" % (ROOT, row["batch"])
    args = ["-m", "fillet.cli", "batch",
            "--metadata", row["metadata"], "--outdir", out,
            "--nodes", TAXDIR + "/nodes.dmp", "--names", TAXDIR + "/names.dmp",
            "--blast-db-dir", NTDIR,
            "--threads", str(THREADS),
            "--no-per-sample-plausibility", "--regional-taxa", row["regional_taxa"],
            "--track-dropped-reads",
            "--simulation", "--simulation-nt-index", NT_INDEX,
            "--simulation-ground-truth-manifest", row["ground_truth_manifest"],
            "--benchmark",
            "--stop-on-error", "--yes",
            "--log-file", out + "/fillet_batch.log"]
    if KRAKEN_DB:
        args += ["--kraken-db", KRAKEN_DB]
    if os.path.isfile(row["fossil_table"]):
        args += ["--fossil-table", row["fossil_table"]]
    return args


def gui_state(row: Dict[str, str]) -> WizardState:
    """The state the wizard holds after the user fills in the pages for this batch."""
    state = WizardState(workflow="batch", name=row["batch"])
    state.launch = {"python": gold.PYTHON, "method": "screen"}
    values = {
        "metadata": row["metadata"], "outdir": "%s/runs/%s" % (ROOT, row["batch"]),
        "nodes": TAXDIR + "/nodes.dmp", "names": TAXDIR + "/names.dmp", "blast-db-dir": NTDIR,
        "threads": THREADS, "per-sample-plausibility": False, "regional-taxa": row["regional_taxa"],
        "track-dropped-reads": True, "simulation": True, "simulation-nt-index": NT_INDEX,
        "simulation-ground-truth-manifest": row["ground_truth_manifest"], "benchmark": True,
        "stop-on-error": True, "yes": True, "log-file": "{outdir}/fillet_batch.log", "kraken-db": KRAKEN_DB,
    }
    if os.path.isfile(row["fossil_table"]):
        values["fossil-table"] = row["fossil_table"]
    for key, value in values.items():
        state.set_option(key, value)
    return state


def _flag_set(argv: List[str]) -> set:
    return {tok for tok in argv if tok.startswith("--")}


@needs_plan
def test_the_plan_lists_the_nine_batches():
    assert [r["batch"] for r in ROWS] == BATCH_ORDER


@pytest.mark.parametrize("row", ROWS or [None], ids=lambda r: r["batch"] if r else "no-plan")
@needs_plan
def test_batch_command_matches_run_final_v1(row):
    state = gui_state(row)
    inv = build_invocation(state, folder=ROOT + "/runs")
    wizard_cli = inv.cli_args
    expected_cli = expected_argv(row)[2:]
    parser = build_parser()
    assert parser.parse_args(wizard_cli) == parser.parse_args(expected_cli)          # (1) same parsed arguments
    assert _flag_set(inv.argv) == _flag_set(expected_argv(row))                      # (2) same flags
    assert "--config" not in inv.argv and inv.config_toml is None                    # (3) shipped defaults only
    assert inv.argv[:3] == ["-m", "fillet.cli", "batch"]
    assert ("--fossil-table" in inv.argv) == os.path.isfile(row["fossil_table"])
    print("%s: %s" % (row["batch"], " ".join(shlex.quote(t) for t in [gold.PYTHON] + inv.argv)))


@pytest.mark.parametrize("row", ROWS or [None], ids=lambda r: r["batch"] if r else "no-plan")
@needs_plan
def test_batch_profile_round_trips(row, tmp_path):
    state = gui_state(row)
    original = build_invocation(state, folder=str(tmp_path))
    path = tmp_path / ("%s.fillet_run.toml" % row["batch"])
    profile.save_profile(state, str(path), now=gold.FIXED_NOW)
    loaded = profile.load_profile(str(path))
    assert loaded.options == state.options                                           # (4) identity
    assert build_invocation(loaded, folder=str(tmp_path)).argv == original.argv
    again = tmp_path / "again.fillet_run.toml"
    profile.save_profile(loaded, str(again), now=gold.FIXED_NOW)
    assert again.read_text() == path.read_text()


@pytest.mark.parametrize("row", ROWS or [None], ids=lambda r: r["batch"] if r else "no-plan")
@needs_plan
def test_generated_script_prints_the_same_command(row, tmp_path):
    state = gui_state(row)
    folder = str(tmp_path / "files")
    launch.write_artifacts(state, folder, now=gold.FIXED_NOW)
    script = Path(folder) / ("launch_%s.sh" % row["batch"])
    result = subprocess.run(["bash", str(script), "--print"], capture_output=True, text=True, cwd=str(tmp_path),
                            env={"PATH": os.environ["PATH"]}, timeout=30)
    assert result.returncode == 0
    inv = build_invocation(state, folder=folder)
    assert result.stdout == shell_command_text(inv) + "\n"
    tokens = shlex.split(result.stdout.replace("\\\n", " "))
    assert tokens[0] == gold.PYTHON and tokens[1:4] == ["-m", "fillet.cli", "batch"]
    assert _groups(tokens[4:]) == _groups(expected_argv(row)[3:])                    # same flags, any order


def _groups(argv: List[str]) -> List[List[str]]:
    """Split an argument list into one group per flag (the order of flags is not significant)."""
    groups: List[List[str]] = []
    for tok in argv:
        if tok.startswith("--"):
            groups.append([tok])
        else:
            groups[-1].append(tok)
    return sorted(groups)


@needs_plan
def test_expected_argv_helper_keeps_the_original_block_shape():
    """Guard the port: the helper keeps the flag order of the original ARGS block."""
    argv = expected_argv(ROWS[0])
    assert argv[:3] == ["-m", "fillet.cli", "batch"] and argv.index("--metadata") < argv.index("--outdir")
    assert argv[-2:] == ["--fossil-table", ROWS[0]["fossil_table"]] or argv[-2:] == ["--kraken-db", KRAKEN_DB]
