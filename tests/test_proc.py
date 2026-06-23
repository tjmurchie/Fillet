"""Tests for fillet._proc subprocess helpers."""
from __future__ import annotations

import os
import subprocess
import sys


def test_child_preexec_importable():
    from fillet._proc import child_preexec
    assert callable(child_preexec)


def test_child_preexec_changes_process_group():
    """Child launched with child_preexec must be in a different process group."""
    from fillet._proc import child_preexec

    proc = subprocess.Popen(
        [sys.executable, "-c", "import os; print(os.getpgrp())"],
        stdout=subprocess.PIPE,
        text=True,
        preexec_fn=child_preexec,
    )
    out, _ = proc.communicate()
    child_pgrp = int(out.strip())
    assert child_pgrp != os.getpgrp(), (
        "child_preexec must put child in a new process group"
    )


def test_child_preexec_not_new_session():
    """Child must NOT be in a new session (no setsid); only a new pgroup."""
    from fillet._proc import child_preexec

    parent_sid = os.getsid(0)
    proc = subprocess.Popen(
        [sys.executable, "-c", "import os; print(os.getsid(0))"],
        stdout=subprocess.PIPE,
        text=True,
        preexec_fn=child_preexec,
    )
    out, _ = proc.communicate()
    child_sid = int(out.strip())
    assert child_sid == parent_sid, (
        "child_preexec must NOT create a new session (setsid would break PR_SET_PDEATHSIG)"
    )


def test_child_preexec_runs_without_error():
    """child_preexec must not raise when called directly (prctl may be no-op on non-Linux)."""
    from fillet._proc import child_preexec
    child_preexec()


def test_child_pdeathsig_set_on_linux():
    """On Linux, PR_SET_PDEATHSIG should be set to SIGTERM in the child."""
    import platform
    if platform.system() != "Linux":
        return
    from fillet._proc import child_preexec
    import signal

    proc = subprocess.Popen(
        [sys.executable, "-c",
         "import ctypes, ctypes.util\n"
         "libc = ctypes.CDLL(ctypes.util.find_library('c'))\n"
         "buf = ctypes.c_int(0)\n"
         "libc.prctl(2, ctypes.byref(buf))  # PR_GET_PDEATHSIG=2\n"
         "print(buf.value)"],
        stdout=subprocess.PIPE,
        text=True,
        preexec_fn=child_preexec,
    )
    out, _ = proc.communicate()
    pdeathsig = int(out.strip())
    assert pdeathsig == signal.SIGTERM, (
        f"Expected PR_SET_PDEATHSIG=SIGTERM({signal.SIGTERM}), got {pdeathsig}"
    )
