"""Start, follow and stop a plausibility build as a detached process (Qt-free).

The build runs in its own session with its output going straight to a log file, so it survives the progress screen and
the wizard window. A small wrapper keeps the three files the run monitor reads in ``state_dir``: ``started``, ``pid``
and ``exit_code`` (``running`` while it goes, the exit code when it ends). The screen follows the log with
:class:`LogTail` and the exit-code file, and stops the run with :func:`stop` (SIGTERM to the process group, only after
the process command line has been checked, as for every other wizard run).
"""
from __future__ import annotations

import os
import signal
import time
from typing import Any, Dict, List, Optional, Tuple

from . import monitor, runctl
from .buildprogress import BuildSpec

# $0 is the state folder, the rest is the command. SIGTERM goes to the whole group; the shell survives it (the trap) and
# records the exit code of the stopped command.
_WRAPPER = (
    'd="$0"; trap "true" TERM INT; echo "$$" > "$d/pid"; echo running > "$d/exit_code"; '
    'date +%Y-%m-%dT%H:%M:%S > "$d/started"; "$@"; c=$?; echo "$c" > "$d/exit_code"; '
    'date +%Y-%m-%dT%H:%M:%S > "$d/finished"; exit "$c"'
)


def wrapper_argv(spec: BuildSpec) -> List[str]:
    return ["sh", "-c", _WRAPPER, spec.state_dir] + list(spec.argv)


def build_env(spec: BuildSpec, base: Optional[Dict[str, str]] = None) -> Dict[str, str]:
    env = dict(os.environ if base is None else base)
    env.update({str(k): str(v) for k, v in spec.env.items()})
    env["FILLET_PROGRESS_EVENTS"] = "1"
    return env


def start(spec: BuildSpec) -> int:
    """Start the build detached. Returns its process id; raises OSError when it cannot be started."""
    os.makedirs(spec.state_dir, exist_ok=True)
    state, _code, running_pid = exit_state(spec)
    if state == "running":
        raise OSError("a build for this site is already running (process %s); stop it or wait for it to finish"
                      % (running_pid if running_pid is not None else "unknown"))
    os.makedirs(os.path.dirname(os.path.abspath(spec.log_path)), exist_ok=True)
    for name in ("exit_code", "finished", "pid", "started"):
        try:
            os.unlink(os.path.join(spec.state_dir, name))
        except OSError:
            pass
    with open(spec.log_path, "w", encoding="utf-8") as fh:        # a fresh log for each build
        fh.write("")
    out = open(spec.log_path, "ab")
    try:
        import subprocess
        proc = runctl.popen(wrapper_argv(spec), stdin=subprocess.DEVNULL, stdout=out, stderr=subprocess.STDOUT,
                            cwd=spec.cwd, env=build_env(spec), start_new_session=True, close_fds=True)
    finally:
        out.close()
    return int(getattr(proc, "pid", 0) or 0)


def ref_for(spec: BuildSpec) -> "monitor.RunRef":
    return monitor.RunRef(name=os.path.basename(spec.state_dir), workflow="prepare-site", state_dir=spec.state_dir,
                          script="", log=spec.log_path, outdir=spec.folder, folder=spec.folder, mode="nohup")


def record_for_monitor(spec: BuildSpec) -> bool:
    """Remember the build so ``fillet wizard --monitor`` lists it (never raises)."""
    return monitor.record_launch(name=os.path.basename(spec.state_dir), workflow="prepare-site", mode="nohup", session="",
                                 script="", state_dir=spec.state_dir, log=spec.log_path, outdir=spec.folder,
                                 folder=spec.folder)


def exit_state(spec: BuildSpec) -> Tuple[str, Optional[int], Optional[int]]:
    """('running' | 'finished' | 'stopped' | 'failed' | 'not-started' | 'lost' | 'unknown', exit code, pid)."""
    sdir = spec.state_dir
    status = runctl.read_state_file(sdir, "exit_code")
    pid = runctl.read_pid(sdir)
    if status.lstrip("-").isdigit():
        code = int(status)
        return monitor.classify_exit(code), code, pid
    if status == "running":
        if pid is not None and runctl.read_cmdline(pid) is not None:
            return "running", None, pid
        return "lost", None, pid
    return "not-started", None, pid


def stop(spec: BuildSpec, sig: int = signal.SIGTERM) -> runctl.StopResult:
    """Signal the build's process group after checking the pid file names this build's wrapper."""
    pid = runctl.read_pid(spec.state_dir)
    if pid is None:
        return runctl.StopResult(False, "the build has no process id yet")
    return runctl.stop_run(pid, [spec.state_dir], sig)


class LogTail:
    """Reads the new complete lines of a growing log file (a carriage return counts as a line end)."""

    def __init__(self, path: str) -> None:
        self.path = path
        self._pos = 0
        self._rest = ""

    def reset(self) -> None:
        self._pos, self._rest = 0, ""

    def read_new(self) -> List[str]:
        try:
            size = os.path.getsize(self.path)
        except OSError:
            return []
        if size < self._pos:                               # the file was replaced by a shorter one
            self.reset()
        if size == self._pos:
            return []
        try:
            with open(self.path, "rb") as fh:
                fh.seek(self._pos)
                data = fh.read(size - self._pos)
        except OSError:
            return []
        self._pos += len(data)
        text = self._rest + data.decode("utf-8", "replace")
        pieces = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
        self._rest = pieces.pop()
        return pieces

    def flush(self) -> List[str]:
        """The unterminated last line, if any (called once the build has ended)."""
        rest, self._rest = self._rest, ""
        return [rest] if rest else []


def write_sample_jobs(spec_folder: str, name: str, jobs: List[Any]) -> str:
    """Write the per-sample jobs file next to the build's state and return its path."""
    from . import prebuild
    return prebuild.write_jobs(os.path.join(spec_folder, "%s.jobs.json" % name), jobs)


def now() -> float:
    return time.time()
