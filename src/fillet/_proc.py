"""Subprocess helpers shared across fillet modules."""
from __future__ import annotations

import os
import signal as _signal


def child_preexec() -> None:
    """preexec_fn for long-running child processes (lastdb, lastal, krakenuniq).

    Two protections applied in the forked child before exec:

    1. os.setpgrp() — puts the child in its own process group so the parent
       can os.killpg() the whole group on timeout, without creating a new
       session (unlike start_new_session=True, which calls setsid() and
       breaks protection #2).

    2. prctl(PR_SET_PDEATHSIG=SIGTERM) — Linux kernel feature: if the parent
       process dies for ANY reason including SIGKILL, the kernel sends SIGTERM
       to this child automatically. Prevents orphaned lastdb/lastal processes
       consuming 100+ threads and hundreds of GB of RAM indefinitely.
       Falls back silently on non-Linux platforms.
    """
    os.setpgrp()
    try:
        import ctypes
        import ctypes.util
        _libc = ctypes.CDLL(ctypes.util.find_library("c"), use_errno=True)
        _libc.prctl(1, _signal.SIGTERM)  # PR_SET_PDEATHSIG = 1
    except Exception:
        pass
