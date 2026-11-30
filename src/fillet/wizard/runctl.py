"""Starting, following and stopping a run launched from the wizard (Qt-free, so it can be tested without a display).

What lives here:

* the stage/progress patterns of Fillet's console output (``parse_line``) and ``RunProgress``, which turns the
  parsed lines into a label and a fraction for the console's progress bar;
* the read-only ``screen -ls`` check that refuses a session name that is already in use;
* the pid-file protocol of the generated launch script and ``stop_run``, which signals a process only after its
  command line has been verified against the expected script.

The only functions that start or signal processes are ``popen`` / ``run`` (thin wrappers tests replace) and
``send_signal``; nothing else in this module touches a process.

Stage patterns recognised (collected from ``progress.py``, ``metagenome.py`` and ``batch.py``)::

    STAGE n/m  ──  name                         stage start (PipelineDisplay.stage_start)
    ✓  [hh:mm:ss]  STAGE n/m  ──  name          stage done  (PipelineDisplay.stage_done)
    [sample] Stage k: text ...                  per-sample stage line (screening-only phase of a batch)
    [██░░]  42.5%  ...                          inline progress bar (progress_bar / PipelineDisplay.bar)
    [██░░]  d/N  ETA hh:mm:ss                   overall batch footer (LiveBatchDisplay)
    ┌─ [i/N]  library                           batch library start
    └─ ✓  library  ...  /  └─ ✗  library       batch library done / failed
    ✓  [i/N]  library  — already complete       batch library skipped (finished earlier)
    [i/N]  library  — screening ...             batch screening phase
    Pipeline complete  [hh:mm:ss]               end of one pipeline
"""
from __future__ import annotations

import os
import re
import shlex
import signal
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

STOP_ESCALATE_S = 30

# ------------------------------------------------------------------------------ stage patterns

_RE_STAGE_START = re.compile(r"^\s*STAGE\s+(\d+)\s*/\s*(\d+)\s+[─-]+\s+(.+?)\s*$")
_RE_STAGE_DONE = re.compile(r"^\s*✓\s+\[(\d+:\d\d:\d\d)\]\s+STAGE\s+(\d+)\s*/\s*(\d+)\s+[─-]+\s+(.+?)\s*$")
_RE_SAMPLE_STAGE = re.compile(r"^\s*\[(?P<sample>[^\]]+)\]\s+Stage\s+(?P<n>\d+):\s+(?P<text>.+?)(?:\s*\.\.\.)?\s*$")
_RE_BAR_PERCENT = re.compile(r"\[[█░]+\]\s+(\d+(?:\.\d+)?)%")
_RE_BAR_COUNT = re.compile(r"\[[█░]+\]\s+(?:\d+(?:\.\d+)?%\s+)?(\d+)\s*/\s*(\d+)\b")
_RE_LIB_START = re.compile(r"^\s*┌─\s+\[(\d+)\s*/\s*(\d+)\]\s+(\S+)")
_RE_LIB_DONE = re.compile(r"^\s*└─\s+✓\s+(\S+)")
_RE_LIB_FAILED = re.compile(r"^\s*└─\s+✗\s+(\S+)")
_RE_LIB_SKIP = re.compile(r"^\s*✓\s+\[\s*(\d+)\s*/\s*(\d+)\]\s+(\S+)\s+—\s+already complete")
_RE_LIB_SCREEN = re.compile(r"^\s*\[(\d+)\s*/\s*(\d+)\]\s+(\S+)\s+—\s+screening")
_RE_COMPLETE = re.compile(r"^\s*Pipeline complete\s+\[(\d+:\d\d:\d\d)\]")
_RE_PREPARE_DONE = re.compile(r"^\s*\[fillet plausibility\]\s+(\d+)\s+taxa written\b")
_RE_PREPARE_STEP = re.compile(r"^\[(run |skip|FAIL)\]\s+(.+?)\s*$")
_RE_PREPARE_STEP_TAIL = re.compile(r":\s+(?:already present|finished earlier)$|;\s+the chain stops here.*$|\s+exited with .*$")
_RE_PREPARE_SUBSTEP = re.compile(r"^\s*\[(\d+)/(\d+)\]\s+(.+?)(?:\s*\.\.\..*|\s+--\s.*|\s*)$")
_RE_NT_SNAPSHOT = re.compile(r"^\s*Real NT snapshot date\b.*?:\s*(\d{4}-\d\d-\d\d)\b")
_RE_LOG_ETA = re.compile(r"\bETA:?\s+~?(\d+):(\d\d):(\d\d)\b")
_RE_PREPARE_NEXT = re.compile(r"^\s*Next step: build the KrakenUniq screening database")

STAGE_PATTERN_NAMES = (
    "stage_start", "stage_done", "sample_stage", "bar_percent", "bar_count", "library_start", "library_done",
    "library_failed", "library_skipped", "library_screening", "pipeline_complete", "prepare_done",
    "prepare_step", "prepare_skip", "prepare_fail", "prepare_substep", "nt_snapshot_date", "prepare_next",
)


@dataclass
class Event:
    """One recognised console line."""

    kind: str
    stage: int = 0
    n_stages: int = 0
    name: str = ""
    index: int = 0
    total: int = 0
    percent: Optional[float] = None
    elapsed: str = ""
    date: str = ""


def parse_line(line: str) -> Optional[Event]:
    """The event a console line stands for, or None for any other line (which just streams)."""
    text = line.rstrip("\r\n")
    m = _RE_STAGE_DONE.match(text)
    if m:
        return Event("stage_done", stage=int(m.group(2)), n_stages=int(m.group(3)), name=m.group(4), elapsed=m.group(1))
    m = _RE_STAGE_START.match(text)
    if m:
        return Event("stage_start", stage=int(m.group(1)), n_stages=int(m.group(2)), name=m.group(3))
    m = _RE_LIB_START.match(text)
    if m:
        return Event("library_start", index=int(m.group(1)), total=int(m.group(2)), name=m.group(3))
    m = _RE_LIB_SKIP.match(text)
    if m:
        return Event("library_skipped", index=int(m.group(1)), total=int(m.group(2)), name=m.group(3))
    m = _RE_LIB_SCREEN.match(text)
    if m:
        return Event("library_screening", index=int(m.group(1)), total=int(m.group(2)), name=m.group(3))
    m = _RE_LIB_DONE.match(text)
    if m:
        return Event("library_done", name=m.group(1))
    m = _RE_LIB_FAILED.match(text)
    if m:
        return Event("library_failed", name=m.group(1))
    m = _RE_COMPLETE.match(text)
    if m:
        return Event("pipeline_complete", elapsed=m.group(1))
    m = _RE_PREPARE_DONE.match(text)
    if m:
        return Event("prepare_done", total=int(m.group(1)))
    m = _RE_PREPARE_STEP.match(text)
    if m:
        kind = {"run": "prepare_step", "skip": "prepare_skip", "FAIL": "prepare_fail"}[m.group(1).strip()]
        return Event(kind, name=_RE_PREPARE_STEP_TAIL.sub("", m.group(2)))
    m = _RE_NT_SNAPSHOT.match(text)
    if m:
        return Event("nt_snapshot_date", date=m.group(1))
    if _RE_PREPARE_NEXT.match(text):
        return Event("prepare_next", name="Building the screening database")
    m = _RE_PREPARE_SUBSTEP.match(text)
    if m:
        return Event("prepare_substep", index=int(m.group(1)), total=int(m.group(2)), name=m.group(3))
    m = _RE_SAMPLE_STAGE.match(text)
    if m:
        return Event("sample_stage", stage=int(m.group("n")), name="%s: %s" % (m.group("sample"), m.group("text")))
    m = _RE_BAR_COUNT.search(text)
    if m and int(m.group(2)) > 0:
        return Event("bar_count", index=int(m.group(1)), total=int(m.group(2)))
    m = _RE_BAR_PERCENT.search(text)
    if m:
        return Event("bar_percent", percent=float(m.group(1)))
    return None


@dataclass
class RunProgress:
    """Folds console events into one label and one fraction (0..1, or None while unknown)."""

    label: str = ""
    fraction: Optional[float] = None
    finished: bool = False
    failed_libraries: List[str] = field(default_factory=list)
    _stage: int = 0
    _n_stages: int = 0
    _stage_percent: float = 0.0
    _lib_done: int = 0
    _lib_total: int = 0
    prepare_steps: Optional[int] = None       # steps in the prepare script (None: not told, the bar stays indeterminate)
    nt_snapshot_date: str = ""
    _prep_done: int = 0
    _prep_active: bool = False
    _prep_sub: float = 0.0
    log_eta_s: Optional[float] = None         # the run's own "ETA hh:mm:ss" as last printed (None: it printed none)

    @property
    def units_done(self) -> int:
        """Libraries finished so far in a batch (0 for any other run)."""
        return self._lib_done

    @property
    def units_total(self) -> int:
        """Libraries in the batch (0 when the log has not said, or for any other run)."""
        return self._lib_total

    def count_text(self) -> str:
        """'3 of 12 libraries done' for a batch, '2 of 5 steps done' for a prepare chain, else ''."""
        if self._lib_total:
            return "%d of %d libraries done" % (min(self._lib_done, self._lib_total), self._lib_total)
        if self.prepare_steps:
            return "%d of %d steps done" % (min(self._prep_done, self.prepare_steps), self.prepare_steps)
        return ""

    @property
    def indeterminate(self) -> bool:
        """True while a prepare script runs and its step count is not known (the bar then just shows activity)."""
        return bool(self._prep_active and not self.prepare_steps and self.fraction is None)

    def feed(self, line: str) -> Optional[Event]:
        eta = _RE_LOG_ETA.search(line)
        if eta:
            self.log_eta_s = int(eta.group(1)) * 3600 + int(eta.group(2)) * 60 + int(eta.group(3))
        event = parse_line(line)
        if event is None:
            return None
        kind = event.kind
        if kind == "stage_start":
            self._stage, self._n_stages, self._stage_percent = event.stage, event.n_stages, 0.0
            self.label = "Stage %d/%d %s" % (event.stage, event.n_stages, event.name)
        elif kind == "stage_done":
            self._stage, self._n_stages, self._stage_percent = event.stage, event.n_stages, 1.0
            self.label = "Stage %d/%d done: %s" % (event.stage, event.n_stages, event.name)
        elif kind == "sample_stage":
            self.label = "Stage %d %s" % (event.stage, event.name)
        elif kind == "bar_percent":
            self._stage_percent = max(0.0, min(1.0, (event.percent or 0.0) / 100.0))
            if not self._lib_total and not self._n_stages:
                self.fraction = self._stage_percent
        elif kind == "bar_count":
            self._lib_done, self._lib_total = event.index, event.total
        elif kind in ("library_start", "library_screening", "library_skipped"):
            self._lib_total = event.total
            if kind == "library_skipped":
                self._lib_done = max(self._lib_done, event.index)
            else:
                self.label = "Library %d/%d %s" % (event.index, event.total, event.name)
                self._lib_done = max(self._lib_done, event.index - 1) if kind == "library_start" else self._lib_done
                self._stage = 0
        elif kind == "library_done":
            self._lib_done += 1
        elif kind == "library_failed":
            self._lib_done += 1
            self.failed_libraries.append(event.name)
        elif kind == "pipeline_complete":
            self.label = "Pipeline complete in %s" % event.elapsed
            self._stage_percent = 1.0
        elif kind == "prepare_done":
            self.label = "Site table ready: %d taxa" % event.total
            self.fraction = 1.0
            return event
        elif kind == "prepare_substep" and not self._prep_active:
            return event          # "[i/n] text" outside a prepare step is ordinary output, not a step of one
        elif kind in ("prepare_step", "prepare_skip", "prepare_fail", "prepare_substep", "nt_snapshot_date", "prepare_next"):
            return self._feed_prepare(event)
        self.fraction = self._compute()
        return event

    def _feed_prepare(self, event: Event) -> Event:
        """Fold a prepare-script line in: the bar advances by finished steps out of ``prepare_steps``."""
        kind = event.kind
        if kind in ("prepare_step", "prepare_skip") and self._prep_active:
            self._prep_done += 1                   # the previous step ended before this one started
            self._prep_active, self._prep_sub = False, 0.0
        if kind == "prepare_step":
            self._prep_active, self._prep_sub = True, 0.0
            self.label = "Step: %s" % event.name
        elif kind == "prepare_skip":
            self._prep_done += 1
            self.label = "Step already done: %s" % event.name
        elif kind == "prepare_fail":
            self.label = "Step failed: %s" % event.name
        elif kind == "prepare_substep":
            self._prep_sub = max(0.0, min(0.99, (event.index - 1) / float(max(1, event.total))))
            self.label = ("%s (part %d of %d)" % (event.name, event.index, event.total)) if event.total > 1 else event.name
        elif kind == "nt_snapshot_date":
            self.nt_snapshot_date = event.date
            self.label = "NT snapshot date: %s" % event.date
        elif kind == "prepare_next":
            self.label = event.name
        if self.prepare_steps:
            self.fraction = max(0.0, min(1.0, (self._prep_done + self._prep_sub) / float(self.prepare_steps)))
        return event

    def _compute(self) -> Optional[float]:
        within = None
        if self._n_stages:
            within = ((self._stage - 1) + (self._stage_percent if self._stage_percent < 1.0 else 1.0)) / self._n_stages
            within = max(0.0, min(1.0, within))
        if self._lib_total:
            if self._lib_done >= self._lib_total:
                return 1.0
            return min(1.0, (self._lib_done + (within or 0.0)) / self._lib_total)
        return within if within is not None else self.fraction


# ----------------------------------------------------------------------------- process wrappers

def popen(*args: Any, **kwargs: Any) -> "subprocess.Popen[Any]":
    """``subprocess.Popen`` (the one place a launch starts a process; tests replace this)."""
    return subprocess.Popen(*args, **kwargs)


def run(*args: Any, **kwargs: Any) -> "subprocess.CompletedProcess[Any]":
    """``subprocess.run`` (read-only helper calls such as ``screen -ls``; tests replace this)."""
    return subprocess.run(*args, **kwargs)


def send_signal(pid: int, sig: int) -> None:
    """``os.kill`` (the one place a signal is sent; tests replace this)."""
    os.kill(pid, sig)


def send_group_signal(pgid: int, sig: int) -> None:
    os.killpg(pgid, sig)


# ----------------------------------------------------------------------------------- screen

_SCREEN_LINE = re.compile(r"^\s*(\d+)\.(\S+)\s")


def screen_sessions(timeout: float = 5.0) -> Optional[List[str]]:
    """Names of the screen sessions that exist, read with ``screen -ls`` (never changes anything).

    ``None`` when screen is not installed or cannot be asked.
    """
    try:
        proc = run(["screen", "-ls"], capture_output=True, text=True, timeout=timeout, check=False)
    except (OSError, subprocess.SubprocessError):
        return None
    names = []
    for line in (proc.stdout or "").splitlines():
        m = _SCREEN_LINE.match(line)
        if m:
            names.append(m.group(2))
    return names


def session_in_use(name: str, timeout: float = 5.0) -> Optional[bool]:
    """True when a screen session called *name* exists, False when not, None when screen is unavailable."""
    names = screen_sessions(timeout)
    return None if names is None else name in names


# ----------------------------------------------------------------------------------- pid file

def state_dir(folder: str, name: str) -> str:
    """Folder where the launch script keeps ``started``, ``pid`` and ``exit_code`` for the run called *name*."""
    return os.path.join(os.path.abspath(folder), "%s.launch_state" % name)


def read_state_file(directory: str, name: str) -> str:
    try:
        return Path(directory, name).read_text(encoding="utf-8").strip()
    except OSError:
        return ""


def read_pid(directory: str) -> Optional[int]:
    text = read_state_file(directory, "pid")
    return int(text) if text.isdigit() and int(text) > 1 else None


def read_cmdline(pid: int, proc_root: str = "/proc") -> Optional[List[str]]:
    try:
        raw = Path(proc_root, str(pid), "cmdline").read_bytes()
    except OSError:
        return None
    return [part.decode("utf-8", "replace") for part in raw.split(b"\0") if part]


def read_starttime(pid: int, proc_root: str = "/proc") -> Optional[str]:
    """Start time of process *pid* in clock ticks since boot (field 22 of ``/proc/<pid>/stat``); None when unreadable."""
    try:
        stat = Path(proc_root, str(pid), "stat").read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    # "pid (comm) state ppid ..." ; comm may contain spaces and parentheses, so split after the last ")"
    rest = stat.rsplit(")", 1)[-1].split()
    return rest[19] if len(rest) > 19 and rest[19].isdigit() else None


def verify_pid(pid: int, expected: Sequence[str], proc_root: str = "/proc", starttime: Optional[str] = None) -> Tuple[bool, str]:
    """True when process *pid* is the recorded run.

    Its command line must contain every string of *expected* as one of its arguments; when *starttime* is given it must
    also equal the process's start time (so a pid reused by another process, or by a restart of the same script, is
    refused).
    """
    argv = read_cmdline(pid, proc_root)
    if argv is None:
        return False, "process %d does not exist any more" % pid
    missing = [e for e in expected if e not in argv]
    if missing:
        return False, "process %d is not this run (its command line lacks %s)" % (pid, ", ".join(missing))
    if starttime is not None and read_starttime(pid, proc_root) != str(starttime).strip():
        return False, "process %d is not the run that was recorded (its start time differs)" % pid
    return True, ""


def _children_of(pid: int, proc_root: str = "/proc") -> List[int]:
    kids = []
    try:
        entries = os.listdir(proc_root)
    except OSError:
        return kids
    for entry in entries:
        if not entry.isdigit():
            continue
        try:
            stat = Path(proc_root, entry, "stat").read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        # "pid (comm) state ppid ..." ; comm may contain spaces and parentheses, so split after the last ")"
        rest = stat.rsplit(")", 1)[-1].split()
        if len(rest) > 1 and rest[1].isdigit() and int(rest[1]) == pid:
            kids.append(int(entry))
    return kids


@dataclass
class StopResult:
    ok: bool
    message: str
    signalled: List[int] = field(default_factory=list)


def stop_run(pid: int, expected: Sequence[str], sig: int = signal.SIGINT, *, proc_root: str = "/proc",
             sender: Optional[Callable[[int, int], None]] = None,
             group_sender: Optional[Callable[[int, int], None]] = None, starttime: Optional[str] = None) -> StopResult:
    """Signal the run behind a pid file, but only after its command line has been verified.

    The process must list every string of *expected* (the launch script's path and ``--run`` or ``--foreground``) among
    its arguments. When the process leads its own process group the whole group gets the signal (so Fillet and the
    ``tee`` of the log both stop); otherwise the process and its direct children do. Nothing else is signalled.
    """
    sender = sender or send_signal
    group_sender = group_sender or send_group_signal
    ok, why = verify_pid(pid, expected, proc_root, starttime)
    if not ok:
        return StopResult(False, why)
    try:
        pgid = os.getpgid(pid)
    except OSError as exc:
        return StopResult(False, "process %d cannot be signalled: %s" % (pid, exc))
    try:
        if pgid == pid:
            group_sender(pgid, int(sig))
            return StopResult(True, "signal %d sent to process group %d" % (int(sig), pgid), [pid])
        targets = [pid] + _children_of(pid, proc_root)
        for target in targets:
            sender(target, int(sig))
        return StopResult(True, "signal %d sent to process %d and its %d child process(es)" % (int(sig), pid, len(targets) - 1), targets)
    except OSError as exc:
        return StopResult(False, "the signal could not be sent: %s" % exc)


def expected_for_script(script: str, mode: str) -> List[str]:
    """Arguments the launch script's process must have: its path, and the internal mode it runs in."""
    if mode in ("screen", "nohup"):
        # the script re-starts itself with its fully resolved path (readlink -f)
        return [os.path.realpath(script), "--run"]
    return [os.path.abspath(script), "--foreground"]


def script_path_for(folder: str, name: str, workflow: str) -> str:
    base = {"prepare-databases": "prepare_databases_%s.sh", "prepare-site": "prepare_site_%s.sh"}.get(
        workflow, "launch_%s.sh") % name
    return os.path.join(os.path.abspath(folder), base)


def console_log_path(outdir: str, folder: str, name: str, workflow: str) -> str:
    if workflow == "prepare-databases":
        return os.path.join(os.path.abspath(folder), "prepare_databases_%s.console.log" % name)
    if workflow == "prepare-site":
        return os.path.join(os.path.abspath(folder), "prepare_site_%s.console.log" % name)
    return os.path.join(os.path.abspath(outdir), "fillet_launch_console.log")


# ----------------------------------------------------------------------------------- results

def find_results(outdir: str, limit: int = 3) -> List[str]:
    """Viewer files a finished batch or single-sample run leaves in *outdir* (``.fillet`` and ``.fltcomp`` files)."""
    found: List[str] = []
    root = Path(outdir)
    if not outdir or not root.is_dir():
        return found
    for pattern in ("*.fltcomp", "*/*.fltcomp", "*/*/*.fltcomp", "*.fillet", "*/*.fillet", "*/*/*.fillet"):
        for path in sorted(root.glob(pattern)):
            if path.is_file():
                found.append(str(path))
                if len(found) >= limit:
                    return found
    return found


def tail_text(path: str, max_bytes: int = 4096, lines: int = 12) -> str:
    """The last few lines of a log file (empty when it does not exist yet)."""
    try:
        with open(path, "rb") as fh:
            fh.seek(0, os.SEEK_END)
            size = fh.tell()
            fh.seek(max(0, size - max_bytes))
            data = fh.read()
    except OSError:
        return ""
    return "\n".join(data.decode("utf-8", "replace").splitlines()[-lines:])


def head_text(path: str, max_bytes: int = 4096, lines: int = 12) -> str:
    try:
        with open(path, "rb") as fh:
            data = fh.read(max_bytes)
    except OSError:
        return ""
    return "\n".join(data.decode("utf-8", "replace").splitlines()[:lines])


def monitor_commands(session: str, log: str, outdir: str, workflow: str, *, uses_screen: bool) -> List[str]:
    """The commands that watch a run: attach, follow the log, batch status."""
    out = []
    if uses_screen:
        out.append("screen -r %s" % shlex.quote(session))
    out.append("tail -f %s" % shlex.quote(log))
    if workflow == "batch" and outdir:
        out.append("fillet batch-status --outdir %s" % shlex.quote(outdir))
    return out


def now() -> float:
    return time.time()
