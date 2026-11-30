"""The 'already in progress' guard of the generated launch script (Qt-free, real script, stand-in child).

The run is identified by the pid and start time the script records in its state folder, so a symlinked folder or a
relative path to the script cannot hide a running copy. Only processes started by these tests are signalled.
"""
from __future__ import annotations

import os
import signal
import subprocess

import pytest

from fillet.wizard import launch

import wizard_golden_support as gold
from test_wizard_launch import _run_state
from test_wizard_launch_signals import BASH, _env, _kill_leftover, _stand_in, _start_foreground, _wait_for


def _second(args, cwd):
    return subprocess.run([BASH] + args, cwd=str(cwd), env=_env(), capture_output=True, text=True, timeout=30)


def test_second_start_is_refused_through_a_symlinked_folder_and_a_relative_path(tmp_path):
    state = _run_state(tmp_path, _stand_in(tmp_path), method="foreground")
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    real = tmp_path / "files"
    script = real / "launch_demo.sh"
    sdir = real / "demo.launch_state"
    link = tmp_path / "linked_files"
    os.symlink(str(real), str(link))
    proc = _start_foreground(script, tmp_path, _env())
    try:
        _wait_for(tmp_path / "stub.ready")
        assert (sdir / "exit_code").read_text().strip() == "running"
        assert (sdir / "starttime").read_text().strip()
        for args, cwd in (([str(script), "--foreground"], tmp_path),                      # the same path
                          ([str(link / "launch_demo.sh"), "--foreground"], tmp_path),       # through a symlinked folder
                          (["launch_demo.sh", "--foreground"], real),                       # a relative path
                          (["../linked_files/launch_demo.sh", "--foreground"], real)):      # relative and symlinked
            result = _second(args, cwd)
            assert result.returncode == 3, (args, result.stdout, result.stderr)
            assert "already in progress" in result.stderr
        assert (sdir / "exit_code").read_text().strip() == "running", "the refused start must not touch the state"
    finally:
        _kill_leftover(tmp_path / "stub.ready")
        if proc.poll() is None:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()


def test_a_stale_running_record_with_a_reused_pid_does_not_block_a_start(tmp_path):
    state = _run_state(tmp_path, _stand_in(tmp_path), method="foreground")
    launch.write_artifacts(state, str(tmp_path / "files"), now=gold.FIXED_NOW)
    script = tmp_path / "files" / "launch_demo.sh"
    sdir = tmp_path / "files" / "demo.launch_state"
    sdir.mkdir(parents=True, exist_ok=True)
    # a live process (this test) with a start time that is not the recorded one: the pid was reused
    (sdir / "pid").write_text("%d\n" % os.getpid())
    (sdir / "starttime").write_text("1\n")
    (sdir / "exit_code").write_text("running\n")
    proc = _start_foreground(script, tmp_path, _env())
    try:
        _wait_for(tmp_path / "stub.ready")
        assert (sdir / "pid").read_text().strip() == str(proc.pid)
    finally:
        _kill_leftover(tmp_path / "stub.ready")
        if proc.poll() is None:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
