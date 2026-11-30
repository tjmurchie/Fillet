"""Generated launch scripts under real signals (Qt-free).

The scripts are generated for real and run for real, but the command they run is replaced by a stand-in Python child
that only sleeps. Signals go only to processes started by these tests (the script and its stand-in), through
``os.killpg`` or ``runctl.stop_run``. No screen, nohup, terminal or Fillet pipeline is started: the generated script's
own ``| tee`` log pipeline does run, but the command in it is the stand-in; ``nohup`` is a stand-in that only runs its
arguments.
"""
from __future__ import annotations

import os
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest

from fillet.wizard import launch, runctl

import wizard_golden_support as gold
from test_wizard_launch import _fake_df, _prepare_state, _run_state, _stub

BASH = shutil.which("bash") or "/bin/bash"
SETSID = shutil.which("setsid")

_STUB_PY = """\
import os, sys, time
if "fillet.wizard.completion" in sys.argv:      # the completion-marker call at the end of a chain returns at once
    sys.exit(0)
with open(os.environ["STUB_READY"], "w") as fh:
    fh.write(str(os.getpid()))
print("stub running", flush=True)
for _ in range(600):
    time.sleep(0.1)
sys.exit(0)
"""


def _stand_in(tmp_path: Path) -> str:
    """An executable 'python' that runs the sleeping stand-in; its pid goes to tmp_path/stub.ready."""
    body = tmp_path / "stub_body.py"
    body.write_text(_STUB_PY)
    return _stub(tmp_path / "py", 'export STUB_READY=%s\nexec %s %s "$@"\n' % (tmp_path / "stub.ready", sys.executable, body))


def _wait_for(path: Path, timeout: float = 20.0) -> str:
    deadline = time.time() + timeout
    while time.time() < deadline:
        if path.exists() and path.read_text().strip():
            return path.read_text().strip()
        time.sleep(0.05)
    raise AssertionError("%s was never written" % path)


def _kill_leftover(ready: Path) -> None:
    """Safety net for a failed assertion: end only the stand-in this test started."""
    try:
        pid = int(ready.read_text().strip())
        os.kill(pid, signal.SIGKILL)
    except (OSError, ValueError):
        pass


def _env(extra_path: str = "") -> dict:
    return {"PATH": (extra_path + ":" if extra_path else "") + os.environ["PATH"], "HOME": "/tmp", "LC_ALL": "C"}


def _start_foreground(script: Path, cwd: Path, env: dict) -> subprocess.Popen:
    return subprocess.Popen([BASH, str(script), "--foreground"], cwd=str(cwd), env=env, start_new_session=True,
                            stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)


@pytest.mark.parametrize("sig,expected", [(signal.SIGINT, 130), (signal.SIGTERM, 143)])
def test_run_script_writes_exit_code_under_real_group_signal(tmp_path, sig, expected):
    state = _run_state(tmp_path, _stand_in(tmp_path), method="foreground")
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    script = tmp_path / "files" / "launch_demo.sh"
    sdir = tmp_path / "files" / "demo.launch_state"
    proc = _start_foreground(script, tmp_path, _env())
    try:
        _wait_for(tmp_path / "stub.ready")
        assert (sdir / "exit_code").read_text().strip() == "running"
        os.killpg(proc.pid, sig)
        proc.communicate(timeout=30)
    finally:
        _kill_leftover(tmp_path / "stub.ready")
        if proc.poll() is None:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
    assert (sdir / "exit_code").read_text().strip() == str(expected)
    assert (sdir / "finished").exists()
    assert proc.returncode == expected


def test_prepare_script_writes_exit_code_under_real_group_signal(tmp_path):
    state = _prepare_state(tmp_path, _stand_in(tmp_path), **{"prepare.taxonomy-outdir": str(tmp_path / "tax"),
                                                             "prepare.outdir": str(tmp_path / "nt")})
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    script = tmp_path / "files" / "prepare_databases_dbs.sh"
    sdir = tmp_path / "files" / "dbs.launch_state"
    env = _env(str(_fake_df(tmp_path, 5000)))
    proc = _start_foreground(script, tmp_path, env)
    try:
        _wait_for(tmp_path / "stub.ready")
        os.killpg(proc.pid, signal.SIGINT)
        proc.communicate(timeout=30)
    finally:
        _kill_leftover(tmp_path / "stub.ready")
        if proc.poll() is None:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
    assert (sdir / "exit_code").read_text().strip() == "130"
    assert (sdir / "finished").exists()
    assert not (sdir / "steps" / "taxonomy.done").exists()
    assert proc.returncode == 130


def test_start_time_is_recorded_next_to_the_pid(tmp_path):
    state = _run_state(tmp_path, _stand_in(tmp_path), method="foreground")
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    script = tmp_path / "files" / "launch_demo.sh"
    sdir = tmp_path / "files" / "demo.launch_state"
    proc = _start_foreground(script, tmp_path, _env())
    try:
        _wait_for(tmp_path / "stub.ready")
        pid = int((sdir / "pid").read_text().strip())
        stamp = (sdir / "starttime").read_text().strip()
        assert pid == proc.pid and stamp.isdigit()
        assert stamp == runctl.read_starttime(pid)
        expected = runctl.expected_for_script(str(script), "foreground")
        assert runctl.verify_pid(pid, expected, starttime=stamp)[0]
        ok, why = runctl.verify_pid(pid, expected, starttime=str(int(stamp) + 1))
        assert not ok and "start time" in why
        os.killpg(proc.pid, signal.SIGINT)
        proc.communicate(timeout=30)
    finally:
        _kill_leftover(tmp_path / "stub.ready")
        if proc.poll() is None:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()


def test_stop_refuses_a_recorded_pid_whose_start_time_differs(tmp_path):
    sent = []
    result = runctl.stop_run(os.getpid(), [], signal.SIGINT, starttime="1",
                             sender=lambda p, s: sent.append(p), group_sender=lambda p, s: sent.append(p))
    assert not result.ok and "start time" in result.message and sent == []


def test_start_time_parsing_survives_odd_command_names(tmp_path):
    root = tmp_path / "proc" / "42"
    root.mkdir(parents=True)
    (root / "stat").write_text("42 (a) b (c d) S 1 42 42 0 -1 4194560 1 2 3 4 5 6 7 8 20 0 1 0 987654 1 2\n")
    assert runctl.read_starttime(42, str(tmp_path / "proc")) == "987654"


@pytest.mark.skipif(SETSID is None, reason="setsid is not installed")
def test_nohup_start_leads_its_own_group_keeps_sigint_and_stops_as_a_group(tmp_path):
    state = _run_state(tmp_path, _stand_in(tmp_path), method="nohup")
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    script = tmp_path / "files" / "launch_demo.sh"
    sdir = tmp_path / "files" / "demo.launch_state"
    fake = tmp_path / "fakebin"
    fake.mkdir()
    _stub(fake / "nohup", 'exec "$@"\n')            # stands in for nohup: only runs its arguments
    result = subprocess.run([BASH, str(script), "--nohup"], cwd=str(tmp_path), env=_env(str(fake)), capture_output=True,
                            text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    assert "setsid -f nohup" in script.read_text() and "nohup bash" in script.read_text()
    try:
        _wait_for(tmp_path / "stub.ready")
        pid = int((sdir / "pid").read_text().strip())
        stamp = (sdir / "starttime").read_text().strip()
        assert os.getpgid(pid) == pid, "the run must lead its own process group"
        ignored = [int(line.split()[1], 16) for line in Path("/proc/%d/status" % pid).read_text().splitlines()
                   if line.startswith("SigIgn")][0]
        assert not ignored & (1 << (signal.SIGINT - 1)), "SIGINT must not be ignored"
        stop = runctl.stop_run(pid, runctl.expected_for_script(str(script), "nohup"), signal.SIGINT, starttime=stamp)
        assert stop.ok and "process group" in stop.message
        deadline = time.time() + 20
        while time.time() < deadline and (sdir / "exit_code").read_text().strip() == "running":
            time.sleep(0.05)
        assert (sdir / "exit_code").read_text().strip() == "130"
        deadline = time.time() + 20
        while time.time() < deadline and runctl.read_cmdline(pid):
            time.sleep(0.05)
        assert not runctl.read_cmdline(pid)
        try:
            os.kill(int((tmp_path / "stub.ready").read_text()), 0)
            alive = True
        except OSError:
            alive = False
        assert not alive, "the stand-in child must have been stopped with the group"
    finally:
        _kill_leftover(tmp_path / "stub.ready")
