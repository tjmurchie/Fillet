"""Launch builders: scripts (golden + behaviour with stubs), README, queue, prepare chain, terminal helpers.

No test starts screen, nohup, a terminal or the pipeline. Scripts are syntax-checked with ``bash -n``,
shown with ``--print``, and exercised with stand-in programs (a fake ``screen``/``nohup`` that only
records its arguments, and a stub in place of the Python interpreter).
"""
from __future__ import annotations

import json
import os
import shlex
import shutil
import subprocess
import time
from pathlib import Path

import pytest

from fillet.wizard import emit, launch, profile, provenance
from fillet.wizard.emit import EmitError, build_invocation, shell_command_text
from fillet.wizard.state import WizardState

import wizard_golden_support as gold

BASH = shutil.which("bash") or "/bin/bash"
SCRIPT_NAMES = {"prepare_databases": "prepare_databases_dbs.sh"}


def _script_name(scenario: str, state: WizardState) -> str:
    return "prepare_databases_%s.sh" % state.name if state.workflow == "prepare-databases" else "launch_%s.sh" % state.name


def _run(args, env=None, cwd=None, timeout=30):
    full_env = {"PATH": os.environ["PATH"], "HOME": str(cwd or "/tmp"), "LC_ALL": "C"}
    full_env.update(env or {})
    return subprocess.run(args, capture_output=True, text=True, env=full_env, cwd=cwd, timeout=timeout)


def _read_when_written(path: Path, timeout: float = 5.0) -> str:
    """Text of a file that a background stand-in writes (the script does not wait for nohup)."""
    deadline = time.time() + timeout
    while time.time() < deadline:
        if path.exists() and path.read_text():
            return path.read_text()
        time.sleep(0.05)
    raise AssertionError("%s was never written" % path)


def _stub(path: Path, body: str) -> str:
    path.write_text("#!/bin/sh\n" + body, encoding="utf-8")
    path.chmod(0o755)
    return str(path)


def _run_state(tmp_path: Path, python: str, method: str = "screen", threads=None, name: str = "demo") -> WizardState:
    options = {"metadata": str(tmp_path / "m.tsv"), "outdir": str(tmp_path / "out"), "nodes": "/n/nodes.dmp",
               "names": "/n/names.dmp"}
    if threads is not None:
        options["threads"] = threads
    return gold._state("batch", name, options, {"python": python, "method": method})


# ---------------------------------------------------------------------------------- golden

@pytest.mark.parametrize("scenario", sorted(gold.SCENARIOS))
def test_golden_script_and_readme(scenario, tmp_path):
    state = gold.SCENARIOS[scenario]()
    folder = str(tmp_path / "files")
    written = launch.write_artifacts(state, folder, now=gold.FIXED_NOW)
    script = Path(folder) / _script_name(scenario, state)
    readme = Path(folder) / ("%s.README.md" % state.name)
    assert script in written and readme in written
    gold.check_golden(scenario, "script.sh", gold.normalise(script.read_text(encoding="utf-8"), folder))
    gold.check_golden(scenario, "README.md", gold.normalise(readme.read_text(encoding="utf-8"), folder))


@pytest.mark.parametrize("scenario", sorted(gold.SCENARIOS))
def test_generated_script_passes_bash_syntax_check(scenario, tmp_path):
    state = gold.SCENARIOS[scenario]()
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    script = tmp_path / "files" / _script_name(scenario, state)
    result = _run([BASH, "-n", str(script)])
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize("scenario", sorted(gold.SCENARIOS))
def test_print_mode_equals_shell_command_text(scenario, tmp_path):
    state = gold.SCENARIOS[scenario]()
    folder = str(tmp_path / "files")
    launch.write_artifacts(state, folder, now=gold.FIXED_NOW)
    inv = build_invocation(state, folder=folder)
    script = Path(folder) / _script_name(scenario, state)
    before = sorted(p.name for p in Path(folder).iterdir())
    result = _run([BASH, str(script), "--print"], cwd=str(tmp_path))
    assert result.returncode == 0 and result.stderr == ""
    assert result.stdout == shell_command_text(inv) + "\n"
    assert sorted(p.name for p in Path(folder).iterdir()) == before       # nothing was created


def test_scripts_are_executable_and_profile_round_trips(tmp_path):
    state = gold.batch_v1_patagonia()
    folder = str(tmp_path / "files")
    written = launch.write_artifacts(state, folder, now=gold.FIXED_NOW)
    script = [p for p in written if p.suffix == ".sh"][0]
    assert os.stat(script).st_mode & 0o777 == 0o755
    loaded = profile.load_profile(str(written[0]))
    original = build_invocation(state, folder=folder)
    assert build_invocation(loaded, folder=folder).argv == original.argv
    assert loaded.provenance["fillet_version"] == provenance.static_facts()["fillet_version"]


def test_script_header_carries_provenance(tmp_path):
    state = gold.batch_minimal()
    launch.write_artifacts(state, str(tmp_path), now=gold.FIXED_NOW)
    head = (tmp_path / "launch_minimal.sh").read_text().splitlines()[:9]
    facts = provenance.static_facts()
    text = "\n".join(head)
    assert head[0] == "#!/usr/bin/env bash"
    assert "Fillet version: " + facts["fillet_version"] in text
    assert "Fillet commit: " + facts["fillet_commit"] in text
    assert "default_config.toml sha256: " + facts["defaults_sha256"] in text
    assert "Saved on host: " + facts["saved_by_host"] in text
    assert "minimal.fillet_run.toml" in text


def test_script_text_contract(tmp_path):
    state = gold.metagenome_pe_fastq()
    launch.write_artifacts(state, str(tmp_path), now=gold.FIXED_NOW)
    text = (tmp_path / "launch_sampleA.sh").read_text()
    for needle in ("set -u -o pipefail", 'screen -dmS "${SESSION}" bash "${SCRIPT}" --run', "setsid -f nohup bash",
                   "THREAD_PERCENT=60", "cpus * THREAD_PERCENT / 100", "-lt 4",
                   "${STATE_DIR}/pid", "${STATE_DIR}/starttime", "${STATE_DIR}/started", "${STATE_DIR}/exit_code",
                   ".launch_state", "trap 'on_signal 130' INT", "trap 'on_signal 143' TERM",
                   "fillet_launch_console.log", "tee -i -a", "PIPESTATUS", "session_in_use"):
        assert needle in text, needle
    assert "--config /" in text or "--config" in text


def test_write_artifacts_never_writes_into_outdir(tmp_path):
    state = _run_state(tmp_path, "/usr/bin/python3")
    with pytest.raises(EmitError):
        launch.write_artifacts(state, str(tmp_path / "out"))
    with pytest.raises(EmitError):
        launch.write_artifacts(state, str(tmp_path / "out" / "inner"))
    assert not (tmp_path / "out").exists()


def test_artifact_set_depends_on_state(tmp_path):
    plain = launch.write_artifacts(gold.batch_minimal(), str(tmp_path / "a"), now=gold.FIXED_NOW)
    assert [p.name for p in plain] == ["minimal.fillet_run.toml", "launch_minimal.sh", "minimal.README.md"]
    with_config = launch.write_artifacts(gold.metagenome_pe_fastq(), str(tmp_path / "b"), now=gold.FIXED_NOW)
    assert "sampleA.config.toml" in [p.name for p in with_config]
    prep = launch.write_artifacts(gold.prepare_databases(), str(tmp_path / "c"), now=gold.FIXED_NOW)
    assert [p.name for p in prep] == ["dbs.fillet_run.toml", "prepare_databases_dbs.sh", "dbs.README.md"]


def test_edited_sheet_is_written_beside_the_script(tmp_path):
    sheet = emit.Sheet(columns=["library_id", "extra"], rows=[["A", "x"]], edited=True)
    written = launch.write_artifacts(gold.batch_minimal(), str(tmp_path), sheet=sheet, now=gold.FIXED_NOW)
    assert "minimal.batch_metadata.tsv" in [p.name for p in written]
    assert (tmp_path / "minimal.batch_metadata.tsv").read_text() == "library_id\textra\nA\tx\n"
    assert "minimal.batch_metadata.tsv" in (tmp_path / "launch_minimal.sh").read_text()


def test_regenerating_gives_identical_files(tmp_path):
    state = gold.batch_v1_patagonia()
    launch.write_artifacts(state, str(tmp_path), now=gold.FIXED_NOW)
    first = {p.name: p.read_bytes() for p in tmp_path.iterdir()}
    launch.write_artifacts(state, str(tmp_path), now=gold.FIXED_NOW)
    assert {p.name: p.read_bytes() for p in tmp_path.iterdir()} == first


# ----------------------------------------------------------------- behaviour with stand-ins

def _fake_tools(tmp_path: Path, screen_ls: str = "") -> Path:
    """A PATH folder whose screen/nohup only record how they were called."""
    bindir = tmp_path / "fakebin"
    bindir.mkdir()
    log = tmp_path / "calls.log"
    _stub(bindir / "screen", 'if [ "$1" = "-ls" ]; then printf "%%s\\n" %s; exit 0; fi\n'
          'echo "screen $*" >> %s\nexit 0\n' % (shlex.quote(screen_ls), log))
    _stub(bindir / "nohup", 'echo "nohup $*" >> %s\nexit 0\n' % log)
    return bindir


def _restricted_path(tmp_path: Path, with_fakes: bool) -> str:
    """PATH with the few tools the script needs, and no real screen."""
    bindir = tmp_path / "tools"
    bindir.mkdir(exist_ok=True)
    for tool in ("bash", "dirname", "cat", "mkdir", "date", "tr", "grep", "readlink", "nproc", "df", "awk", "tee",
                 "kill", "sort", "tail", "ls", "sh", "echo", "rm", "touch", "sleep", "setsid"):
        found = shutil.which(tool)
        if found and not (bindir / tool).exists():
            (bindir / tool).symlink_to(found)
    return str(bindir)


def test_default_start_uses_screen_with_the_documented_command(tmp_path):
    python = _stub(tmp_path / "py", "exit 0\n")
    state = _run_state(tmp_path, python)
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    script = tmp_path / "files" / "launch_demo.sh"
    fake = _fake_tools(tmp_path)
    result = _run([BASH, str(script)], env={"PATH": "%s:%s" % (fake, os.environ["PATH"])}, cwd=str(tmp_path))
    assert result.returncode == 0, result.stderr
    calls = (tmp_path / "calls.log").read_text().splitlines()
    assert calls == ["screen -dmS fillet_demo bash %s --run" % script.resolve()]
    assert (tmp_path / "files" / "demo.launch_state").is_dir()
    assert "screen -r fillet_demo" in result.stdout


def test_existing_session_is_never_replaced(tmp_path):
    python = _stub(tmp_path / "py", "exit 0\n")
    state = _run_state(tmp_path, python)
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    fake = _fake_tools(tmp_path, screen_ls="\t4242.fillet_demo\t(Detached)")
    result = _run([BASH, str(tmp_path / "files" / "launch_demo.sh")],
                  env={"PATH": "%s:%s" % (fake, os.environ["PATH"])}, cwd=str(tmp_path))
    assert result.returncode == 3
    assert "already exists" in result.stderr
    assert not (tmp_path / "calls.log").exists()


def test_without_screen_it_falls_back_to_nohup(tmp_path):
    python = _stub(tmp_path / "py", "exit 0\n")
    state = _run_state(tmp_path, python)
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    path = _restricted_path(tmp_path, True)
    log = tmp_path / "calls.log"
    _stub(Path(path) / "nohup", 'echo "nohup $*" >> %s\nexit 0\n' % log)
    result = _run([BASH, str(tmp_path / "files" / "launch_demo.sh")], env={"PATH": path}, cwd=str(tmp_path))
    assert result.returncode == 0, result.stderr
    assert "screen is not installed" in result.stderr
    assert _read_when_written(log).strip() == "nohup bash %s --run" % (tmp_path / "files" / "launch_demo.sh").resolve()


def test_nohup_method_is_the_default_when_chosen(tmp_path):
    python = _stub(tmp_path / "py", "exit 0\n")
    state = _run_state(tmp_path, python, method="nohup")
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    fake = _fake_tools(tmp_path)
    result = _run([BASH, str(tmp_path / "files" / "launch_demo.sh")],
                  env={"PATH": "%s:%s" % (fake, os.environ["PATH"])}, cwd=str(tmp_path))
    assert result.returncode == 0, result.stderr
    assert _read_when_written(tmp_path / "calls.log").startswith("nohup bash ")


def test_missing_python_is_reported_before_anything_starts(tmp_path):
    state = _run_state(tmp_path, str(tmp_path / "no_such_python"))
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    fake = _fake_tools(tmp_path)
    result = _run([BASH, str(tmp_path / "files" / "launch_demo.sh")],
                  env={"PATH": "%s:%s" % (fake, os.environ["PATH"])}, cwd=str(tmp_path))
    assert result.returncode == 2 and "Python was not found" in result.stderr
    assert not (tmp_path / "calls.log").exists()


def test_foreground_run_records_state_files_log_and_exit_code(tmp_path):
    python = _stub(tmp_path / "py", 'echo "stub $@"\nexit 3\n')
    state = _run_state(tmp_path, python, method="foreground")
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    script = tmp_path / "files" / "launch_demo.sh"
    result = _run([BASH, str(script), "--foreground"], cwd=str(tmp_path))
    assert result.returncode == 3
    state_dir = tmp_path / "files" / "demo.launch_state"
    assert (state_dir / "exit_code").read_text().strip() == "3"
    assert (state_dir / "pid").read_text().strip().isdigit()
    assert (state_dir / "started").exists() and (state_dir / "finished").exists()
    console = (tmp_path / "out" / "fillet_launch_console.log").read_text()
    assert "stub -m fillet.cli batch" in console and "--yes" not in console


def test_percent_threads_are_resolved_when_the_script_starts(tmp_path):
    python = _stub(tmp_path / "py", 'echo "stub $@"\n')
    state = _run_state(tmp_path, python, method="foreground", threads="50%")
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    env = {"OMP_NUM_THREADS": "64"}
    cpus = int(_run(["nproc"], env=env).stdout.strip())
    expected = max(4, cpus * 50 // 100)
    result = _run([BASH, str(tmp_path / "files" / "launch_demo.sh"), "--foreground"], env=env, cwd=str(tmp_path))
    assert result.returncode == 0, result.stderr
    assert "--threads %d" % expected in result.stdout


def test_stale_pid_file_does_not_block_a_start(tmp_path):
    python = _stub(tmp_path / "py", "exit 0\n")
    state = _run_state(tmp_path, python, method="foreground")
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    state_dir = tmp_path / "files" / "demo.launch_state"
    state_dir.mkdir()
    (state_dir / "pid").write_text(str(os.getpid()))          # a live process that is not this script
    (state_dir / "exit_code").write_text("running")
    result = _run([BASH, str(tmp_path / "files" / "launch_demo.sh"), "--foreground"], cwd=str(tmp_path))
    assert result.returncode == 0, result.stderr


def test_unknown_option_is_refused(tmp_path):
    launch.write_artifacts(gold.batch_minimal(), str(tmp_path), now=gold.FIXED_NOW)
    result = _run([BASH, str(tmp_path / "launch_minimal.sh"), "--bogus"], cwd=str(tmp_path))
    assert result.returncode == 2 and "Unknown option" in result.stderr


def test_help_lists_the_modes(tmp_path):
    launch.write_artifacts(gold.batch_minimal(), str(tmp_path), now=gold.FIXED_NOW)
    result = _run([BASH, str(tmp_path / "launch_minimal.sh"), "--help"], cwd=str(tmp_path))
    assert result.returncode == 0
    for mode in ("--print", "--foreground", "--screen", "--nohup"):
        assert mode in result.stdout


def test_paths_with_spaces_and_dollars_survive_the_script(tmp_path):
    python = _stub(tmp_path / "py", 'for a in "$@"; do echo "arg:$a"; done\n')
    state = _run_state(tmp_path, python, method="foreground")
    state.set_option("regional-taxa", "/w/a b/$HOME/it's.tsv")
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    result = _run([BASH, str(tmp_path / "files" / "launch_demo.sh"), "--foreground"], cwd=str(tmp_path))
    assert "arg:/w/a b/$HOME/it's.tsv" in result.stdout.splitlines()


def test_environment_is_exported_to_the_command(tmp_path):
    python = _stub(tmp_path / "py", 'echo "pp=$PYTHONPATH"\n')
    state = _run_state(tmp_path, python, method="foreground")
    state.launch["env"] = {"PYTHONPATH": "/pinned/src dir"}
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    result = _run([BASH, str(tmp_path / "files" / "launch_demo.sh"), "--foreground"], cwd=str(tmp_path))
    assert "pp=/pinned/src dir" in result.stdout


# ----------------------------------------------------------------------------- prepare chain

def _fake_df(tmp_path: Path, free_gb: int) -> Path:
    """A PATH folder with a df that reports *free_gb* free, so disk checks do not depend on this host."""
    bindir = tmp_path / "fakedf"
    bindir.mkdir()
    _stub(bindir / "df", "printf 'Filesystem 1G-blocks Used Available Capacity Mounted\\n"
                         "x 9999G 1G %dG 1%% /\\n'\n" % free_gb)
    return bindir


def _prepare_state(tmp_path: Path, python: str, **options) -> WizardState:
    return gold._state("prepare-databases", "dbs", options, {"python": python, "method": "foreground"})


def test_prepare_chain_skips_present_steps_and_prints_next_steps(tmp_path):
    python = _stub(tmp_path / "py", 'echo "called $@" >> %s\nexit 1\n' % (tmp_path / "called"))
    tax = tmp_path / "tax" / "2026-06-11"
    tax.mkdir(parents=True)
    (tax / "nodes.dmp").write_text("1\t|\t1\n")
    (tax / "names.dmp").write_text("1\t|\troot\n")
    state = _prepare_state(tmp_path, python, **{"prepare.taxonomy-outdir": str(tmp_path / "tax")})
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    result = _run([BASH, str(tmp_path / "files" / "prepare_databases_dbs.sh"), "--foreground"], cwd=str(tmp_path))
    assert result.returncode == 0, result.stderr
    assert "[skip]" in result.stdout and "already present" in result.stdout
    assert "Databases are ready" in result.stdout and str(tmp_path / "tax") in result.stdout
    # No step ran; the only calls are the failure-tolerant registry refresh and the completion marker, whose failure
    # does not fail the chain.
    calls = (tmp_path / "called").read_text().splitlines()
    assert len(calls) == 2 and "-m fillet.cli db scan" in calls[0] and calls[0].endswith("--register")
    assert "-m fillet.wizard.completion write" in calls[1] and "--exit-code 0" in calls[1] and "--taxonomy" in calls[1]
    assert "database registry was not updated" in result.stderr + result.stdout


def test_prepare_chain_stops_at_the_first_failure(tmp_path):
    python = _stub(tmp_path / "py", "echo called >> %s\nexit 1\n" % (tmp_path / "called"))
    state = _prepare_state(tmp_path, python, **{"prepare.taxonomy-outdir": str(tmp_path / "tax"),
                                                "prepare.outdir": str(tmp_path / "nt")})
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    path = _fake_df(tmp_path, 5000)
    result = _run([BASH, str(tmp_path / "files" / "prepare_databases_dbs.sh"), "--foreground"],
                  env={"PATH": "%s:%s" % (path, os.environ["PATH"])}, cwd=str(tmp_path))
    assert result.returncode == 1
    calls = (tmp_path / "called").read_text().split()
    assert calls == ["called", "called"]                                    # the first step, then only the completion marker
    state_dir = tmp_path / "files" / "dbs.launch_state"
    assert (state_dir / "exit_code").read_text().strip() == "1"
    assert not (state_dir / "steps" / "taxonomy.done").exists()
    assert "[FAIL]" in result.stdout


def test_prepare_chain_refuses_when_the_disk_is_too_small(tmp_path):
    state = _prepare_state(tmp_path, "/bin/false", **{"prepare.db-dir": str(tmp_path / "k"), "prepare.build-tier": "hpc",
                                                      "prepare.nodes": "/n/nodes.dmp", "prepare.blast-db-dir": "/nt",
                                                      "prepare.accession-index": "/nt/idx.tsv.gz"})
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    path = _fake_df(tmp_path, 10)
    result = _run([BASH, str(tmp_path / "files" / "prepare_databases_dbs.sh"), "--foreground"],
                  env={"PATH": "%s:%s" % (path, os.environ["PATH"])}, cwd=str(tmp_path))
    assert result.returncode == 1 and "Not enough free space" in result.stdout and "10 GB free" in result.stdout


def test_prepare_script_resolves_nodes_from_the_taxonomy_folder():
    text = launch.build_prepare_script(gold.prepare_databases())
    assert "resolve_nodes" in text and '--nodes "${FILLET_NODES}"' in text and "present_kraken" in text
    assert "df -P -BG" in text and "check_disk" in text


# ----------------------------------------------------------------------------------- queue

def test_queue_runs_in_order_stops_on_failure_and_skips_finished(tmp_path):
    ok = tmp_path / "launch_a.sh"
    ok.write_text('#!/bin/bash\necho "ran a" >> %s\nexit 0\n' % (tmp_path / "order"))
    bad = tmp_path / "launch_b.sh"
    bad.write_text('#!/bin/bash\necho "ran b" >> %s\nexit 5\n' % (tmp_path / "order"))
    after = tmp_path / "launch_c.sh"
    after.write_text('#!/bin/bash\necho "ran c" >> %s\nexit 0\n' % (tmp_path / "order"))
    text = launch.build_queue_script([str(ok), str(bad), str(after)])
    queue = tmp_path / "queue.sh"
    queue.write_text(text)
    assert _run([BASH, "-n", str(queue)]).returncode == 0
    result = _run([BASH, str(queue)], cwd=str(tmp_path))
    assert result.returncode == 5
    assert (tmp_path / "order").read_text().splitlines() == ["ran a", "ran b"]
    assert (tmp_path / "queue_state" / "a.done").exists() and not (tmp_path / "queue_state" / "b.done").exists()
    bad.write_text('#!/bin/bash\necho "ran b" >> %s\nexit 0\n' % (tmp_path / "order"))
    result = _run([BASH, str(queue)], cwd=str(tmp_path))
    assert result.returncode == 0 and "Queue finished" in result.stdout
    assert (tmp_path / "order").read_text().splitlines() == ["ran a", "ran b", "ran b", "ran c"]


def test_queue_print_lists_the_plan_and_runs_nothing(tmp_path):
    text = launch.build_queue_script([("one", str(tmp_path / "launch_one.sh")), str(tmp_path / "launch_two.sh")])
    queue = tmp_path / "queue.sh"
    queue.write_text(text)
    result = _run([BASH, str(queue), "--print"], cwd=str(tmp_path))
    assert result.returncode == 0 and result.stdout.splitlines() == [
        "1. one: %s" % (tmp_path / "launch_one.sh"), "2. two: %s" % (tmp_path / "launch_two.sh")]
    assert not (tmp_path / "queue_state").exists()


def test_queue_needs_items():
    with pytest.raises(EmitError):
        launch.build_queue_script([])


# ------------------------------------------------------------------------------------- README

def test_readme_content(tmp_path):
    state = gold.batch_v1_patagonia()
    inv = build_invocation(state, folder=str(tmp_path))
    text = launch.build_readme(state, inv)
    for needle in ("# Fillet run: Patagonia", "Final v1 regional simulation, Patagonia", "## Settings that differ",
                   "Geography and age = off", "Computing resources = 48", "screen -r fillet_Patagonia", "--print",
                   "fillet batch-status --outdir", "kill -INT", "Resume", "Fillet version:"):
        assert needle in text, needle
    assert "Log file = %s/fillet_batch.log" % inv.outdir in text


def test_readme_for_defaults_only_run(tmp_path):
    state = WizardState(workflow="classify", name="d")
    state.launch["method"] = "foreground"
    inv = build_invocation(state, folder=str(tmp_path))
    assert "None. This run uses Fillet's validated default settings." in launch.build_readme(state, inv)


def test_readme_mentions_forced_yes(tmp_path):
    state = _run_state(tmp_path, "/usr/bin/python3")
    inv = build_invocation(state, folder=str(tmp_path))
    assert "added automatically" in launch.build_readme(state, inv)


def test_readme_for_prepare_lists_steps(tmp_path):
    state = gold.prepare_databases()
    text = launch.build_readme(state, build_invocation(state, folder=str(tmp_path)))
    assert "Step 1" in text and "prepare_databases_dbs.sh" in text and "skipped" in text


def test_readme_says_when_resume_is_off(tmp_path):
    state = _run_state(tmp_path, "/usr/bin/python3")
    state.set_option("resume", False)
    assert "resuming is switched off" in launch.build_readme(state, build_invocation(state, folder=str(tmp_path)))


# -------------------------------------------------------------------------------- terminal

def test_terminal_emulator_prefers_the_environment_variable():
    known = {"mine": "/opt/mine", "xterm": "/usr/bin/xterm", "konsole": "/usr/bin/konsole"}
    which = lambda name: known.get(name)
    assert launch.find_terminal_emulator({"TERMINAL": "mine --flag"}, which) == "/opt/mine"
    assert launch.find_terminal_emulator({"TERMINAL": "missing"}, which) == "/usr/bin/konsole"
    assert launch.find_terminal_emulator({}, lambda n: "/usr/bin/xterm" if n == "xterm" else None) == "/usr/bin/xterm"
    assert launch.find_terminal_emulator({}, lambda n: None) is None


def test_terminal_candidate_order():
    order = []
    launch.find_terminal_emulator({}, lambda n: order.append(n))
    assert order == ["x-terminal-emulator", "gnome-terminal", "konsole", "xterm"]


def test_terminal_launch_argv_without_an_emulator_is_an_error(monkeypatch):
    monkeypatch.setattr(launch, "find_terminal_emulator", lambda *a, **k: None)
    with pytest.raises(EmitError):
        launch.terminal_launch_argv("/s/x.sh")


def test_terminal_launch_argv_per_emulator():
    gnome = launch.terminal_launch_argv("/s/launch_x.sh", "/usr/bin/gnome-terminal")
    assert gnome[:2] == ["/usr/bin/gnome-terminal", "--"] and gnome[-1] == "/s/launch_x.sh"
    for name in ("konsole", "xterm", "x-terminal-emulator"):
        argv = launch.terminal_launch_argv("/s/launch_x.sh", "/usr/bin/" + name)
        assert argv[:2] == ["/usr/bin/" + name, "-e"] and argv[2:4] == ["bash", "-c"]
        assert "--foreground" in argv[4] and argv[-1] == "/s/launch_x.sh"


# ------------------------------------------------------------------------------- provenance

def test_static_facts_are_complete_and_cached():
    facts = provenance.static_facts()
    assert set(facts) == {"fillet_version", "fillet_commit", "defaults_sha256", "catalogue_version", "saved_by_host"}
    assert provenance.static_facts() is facts
    assert len(facts["defaults_sha256"]) == 64


def test_commit_is_unknown_outside_a_repository(monkeypatch):
    provenance.fillet_commit.cache_clear()
    monkeypatch.setattr(provenance, "_commit_from_git_files", lambda root: None)
    monkeypatch.setattr(provenance.subprocess, "run",
                        lambda *a, **k: subprocess.CompletedProcess(a, 128, stdout="", stderr="not a git repository"))
    try:
        assert provenance.fillet_commit() == "unknown"
    finally:
        provenance.fillet_commit.cache_clear()


def test_commit_survives_missing_git_and_timeouts(monkeypatch):
    monkeypatch.setattr(provenance, "_commit_from_git_files", lambda root: None)
    for exc in (FileNotFoundError("git"), subprocess.TimeoutExpired("git", 5)):
        provenance.fillet_commit.cache_clear()

        def boom(*a, **k):
            raise exc
        monkeypatch.setattr(provenance.subprocess, "run", boom)
        try:
            assert provenance.fillet_commit() == "unknown"
        finally:
            provenance.fillet_commit.cache_clear()


def test_commit_reads_the_short_hash(monkeypatch):
    provenance.fillet_commit.cache_clear()
    monkeypatch.setattr(provenance, "_commit_from_git_files", lambda root: None)
    seen = {}

    def fake(cmd, **kw):
        seen["cmd"], seen["timeout"] = cmd, kw.get("timeout")
        return subprocess.CompletedProcess(cmd, 0, stdout="abc1234\n", stderr="")
    monkeypatch.setattr(provenance.subprocess, "run", fake)
    try:
        assert provenance.fillet_commit() == "abc1234"
    finally:
        provenance.fillet_commit.cache_clear()
    assert "-C" in seen["cmd"] and "rev-parse" in seen["cmd"] and seen["timeout"]


def test_commit_is_read_from_the_git_files_without_starting_a_process(tmp_path, monkeypatch):
    git = tmp_path / ".git"
    (git / "refs" / "heads").mkdir(parents=True)
    full = "0123456789abcdef0123456789abcdef01234567"
    (git / "HEAD").write_text("ref: refs/heads/main\n")
    (git / "refs" / "heads" / "main").write_text(full + "\n")
    assert provenance._commit_from_git_files(tmp_path) == full[:7]
    (git / "refs" / "heads" / "main").unlink()
    (git / "packed-refs").write_text("# pack-refs\n%s refs/heads/main\n" % full)
    assert provenance._commit_from_git_files(tmp_path) == full[:7]
    (git / "HEAD").write_text(full + "\n")
    assert provenance._commit_from_git_files(tmp_path) == full[:7]
    (git / "HEAD").write_text("garbage")
    assert provenance._commit_from_git_files(tmp_path) is None
    assert provenance._commit_from_git_files(tmp_path / "nowhere") is None
    provenance.fillet_commit.cache_clear()
    monkeypatch.setattr(provenance, "package_root", lambda: tmp_path)
    (git / "HEAD").write_text(full + "\n")

    def no_process(*a, **k):
        raise AssertionError("git must not be started when the .git files can be read")
    monkeypatch.setattr(provenance.subprocess, "run", no_process)
    try:
        assert provenance.fillet_commit() == "unknown"        # no src/fillet below the root: not a source checkout
        provenance.fillet_commit.cache_clear()
        (tmp_path / "src" / "fillet").mkdir(parents=True)
        assert provenance.fillet_commit() == full[:7]
        assert provenance.fillet_commit() == full[:7]         # cached
    finally:
        provenance.fillet_commit.cache_clear()


def test_db_dates_from_manifests_and_folder_names(tmp_path):
    nt = tmp_path / "blastdb" / "2026-07-27"
    nt.mkdir(parents=True)
    (nt / "fillet_manifest.json").write_text(json.dumps({"source": {"nt_snapshot_date": "2026-07-20"}}))
    tax = tmp_path / "taxdb" / "2026-06-11"
    tax.mkdir(parents=True)
    kraken = tmp_path / "kraken"
    kraken.mkdir()
    (kraken / "fillet_manifest.json").write_text(json.dumps({"build_id": "FILLET-KRAKEN-2026-07-20-abcd1234"}))
    dates = provenance.db_dates(str(nt), str(tax / "nodes.dmp"), str(kraken))
    assert dates == {"nt_snapshot": "2026-07-20", "taxonomy": "folder 2026-06-11 (dump date not available)",
                     "kraken_build_id": "FILLET-KRAKEN-2026-07-20-abcd1234"}
    (tax / "nodes.dmp").write_text("1\t|\t1\n")
    os.utime(tax / "nodes.dmp", (1781000000, 1781000000))                      # 2026-06-09 UTC
    provenance._db_dates_cached.cache_clear()
    assert provenance.db_dates(str(nt), str(tax / "nodes.dmp"), str(kraken))["taxonomy"] == "file date 2026-06-09 (folder 2026-06-11)"


def test_db_dates_fall_back_to_folder_name_and_skip_unknown(tmp_path):
    nt = tmp_path / "2026-07-20"
    nt.mkdir()
    assert provenance.db_dates(str(nt)) == {"nt_snapshot": "2026-07-20"}
    assert provenance.db_dates(str(tmp_path / "plain")) == {}
    assert provenance.db_dates() == {}


def test_collect_adds_db_dates_for_a_state(tmp_path):
    nt = tmp_path / "2026-07-20"
    nt.mkdir()
    state = gold._state("batch", "x", {"metadata": "/m", "outdir": "/o", "blast-db-dir": str(nt)})
    assert provenance.collect(state)["db_dates"] == {"nt_snapshot": "2026-07-20"}
    assert "db_dates" not in provenance.collect(WizardState(workflow="batch", name="y"))
