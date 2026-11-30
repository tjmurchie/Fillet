"""Watching a run that was started in the background (Qt-free, so every part can be tested without a display).

What lives here:

* time helpers: ``format_duration``, ``eta_seconds`` and ``eta_text`` (an estimate is only given when the run reports a
  progress fraction; otherwise the text says the estimate is unavailable);
* the per-user record of detached launches (``launched_runs.json`` in the Fillet config folder): ``record_launch``
  writes one entry per launch, ``list_runs`` returns them newest first, so ``fillet wizard --monitor`` can offer them;
* ``resolve_target``: turns a state folder, a launch script, a run output folder or a run name into a ``RunRef``;
* ``snapshot``: one read-only look at a run (state, exit code, elapsed time, percent, stage, last log line) built
  from the files the launch script writes. Nothing here starts or signals a process.
"""
from __future__ import annotations

import json
import os
import shlex
import tempfile
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from . import runctl

RECORDS_ENV = "FILLET_LAUNCHED_RUNS"
RECORDS_NAME = "launched_runs.json"
MAX_RECORDS = 200
SCAN_LIMIT_BYTES = 64 * 1024 * 1024        # a longer log is read from its last 64 MB (a multi-day run can write a lot)
MIN_ETA_FRACTION = 0.02                    # below this the projection is too noisy to show

# ---------------------------------------------------------------------------------------- time helpers


def format_duration(seconds: Optional[float]) -> str:
    """``3:04`` / ``02:03:04`` / ``1d 02:03:04``; a dash for an unknown value."""
    if seconds is None or seconds != seconds:
        return "-"
    total = max(0, int(seconds))
    days, rest = divmod(total, 86400)
    hours, rest = divmod(rest, 3600)
    minutes, secs = divmod(rest, 60)
    if days:
        return "%dd %02d:%02d:%02d" % (days, hours, minutes, secs)
    if hours:
        return "%02d:%02d:%02d" % (hours, minutes, secs)
    return "%d:%02d" % (minutes, secs)


def format_remaining(seconds: float) -> str:
    """A coarse, readable remaining time: 'about 40 min', 'about 3 h 10 min', 'about 2 days 4 h'."""
    total = max(0, int(seconds))
    if total < 90:
        return "under 2 min"
    minutes = total // 60
    if minutes < 90:
        return "about %d min" % minutes
    hours, minutes = divmod(minutes, 60)
    if hours < 48:
        return "about %d h %02d min" % (hours, minutes)
    days, hours = divmod(hours, 24)
    return "about %d days %d h" % (days, hours)


def eta_seconds(elapsed: Optional[float], fraction: Optional[float]) -> Optional[float]:
    """Seconds left if the rest goes at the pace so far; None when it cannot be told."""
    if elapsed is None or fraction is None or elapsed <= 0:
        return None
    if fraction < MIN_ETA_FRACTION or fraction >= 1.0:
        return None
    return elapsed * (1.0 - fraction) / fraction


def eta_text(elapsed: Optional[float], fraction: Optional[float], log_eta: Optional[float] = None) -> str:
    """The ETA as shown to the user ('ETA unavailable' when there is nothing to base it on)."""
    secs = eta_seconds(elapsed, fraction)
    if secs is not None:
        return "ETA %s (estimate from the pace so far)" % format_remaining(secs)
    if log_eta is not None and (fraction is None or fraction < 1.0):
        return "ETA %s (as printed by the run)" % format_remaining(log_eta)
    return "ETA unavailable"


def read_stamp(path: str) -> Optional[float]:
    """Epoch seconds from a state file holding ``YYYY-MM-DDTHH:MM:SS`` (local time, as the launch script writes it)."""
    text = runctl.read_state_file(os.path.dirname(path), os.path.basename(path))
    try:
        return time.mktime(time.strptime(text, "%Y-%m-%dT%H:%M:%S"))
    except (ValueError, OverflowError):
        return None


# ------------------------------------------------------------------------------------------- records


def records_path() -> Path:
    override = os.environ.get(RECORDS_ENV, "").strip()
    if override:
        return Path(override).expanduser()
    base = os.environ.get("XDG_CONFIG_HOME") or ""
    root = Path(base).expanduser() if base else Path.home() / ".config"
    return root / "fillet" / RECORDS_NAME


def _load(path: Path) -> List[Dict[str, Any]]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    runs = data.get("runs") if isinstance(data, dict) else None
    return [r for r in runs if isinstance(r, dict) and r.get("state_dir")] if isinstance(runs, list) else []


def record_launch(*, name: str, workflow: str, mode: str, session: str, script: str, state_dir: str, log: str,
                  outdir: str, folder: str, profile: str = "", steps: Optional[int] = None,
                  path: Optional[os.PathLike] = None, when: Optional[float] = None) -> bool:
    """Remember one detached launch. A later launch of the same state folder replaces the earlier entry. Never raises."""
    target = Path(path) if path else records_path()
    entry = {"name": name, "workflow": workflow, "mode": mode, "session": session, "script": os.path.abspath(script),
             "state_dir": os.path.abspath(state_dir), "log": os.path.abspath(log) if log else "",
             "outdir": os.path.abspath(outdir) if outdir else "", "folder": os.path.abspath(folder) if folder else "",
             "profile": profile, "steps": int(steps) if steps else None, "launched": time.time() if when is None else float(when)}
    try:
        from fillet.dbregistry import _file_lock
        with _file_lock(str(target)):               # two wizards launching together keep both records
            _keep_corrupt_copy(target)
            runs = [r for r in _load(target) if r.get("state_dir") != entry["state_dir"]]
            runs.append(entry)
            runs = runs[-MAX_RECORDS:]
            target.parent.mkdir(parents=True, exist_ok=True)
            fd, tmp = tempfile.mkstemp(prefix=".launched_runs.", dir=str(target.parent))
            try:
                with os.fdopen(fd, "w", encoding="utf-8") as fh:
                    json.dump({"version": 1, "runs": runs}, fh, indent=1)
                os.replace(tmp, str(target))
            except BaseException:
                try:
                    os.unlink(tmp)
                except OSError:
                    pass
                raise
        return True
    except (OSError, ValueError, TypeError):
        return False


def _keep_corrupt_copy(path: Path) -> None:
    """When the record file exists but cannot be read as JSON, copy it to ``<file>.corrupt`` before it is replaced."""
    try:
        text = path.read_text(encoding="utf-8")
    except OSError:
        return
    try:
        json.loads(text)
    except ValueError:
        try:
            import shutil
            shutil.copy2(str(path), str(path) + ".corrupt")
        except OSError:
            pass


def list_runs(limit: int = 30, path: Optional[os.PathLike] = None) -> List[Dict[str, Any]]:
    """Recorded launches, newest first."""
    runs = _load(Path(path) if path else records_path())
    runs.sort(key=lambda r: float(r.get("launched") or 0), reverse=True)
    return runs[:limit]


# --------------------------------------------------------------------------------------- resolution


@dataclass
class RunRef:
    """Everything needed to look at one run."""

    name: str
    workflow: str
    state_dir: str
    script: str = ""
    log: str = ""
    outdir: str = ""
    folder: str = ""
    mode: str = "screen"
    session: str = ""
    steps: Optional[int] = None            # steps of a prepare chain (the progress bar advances by finished steps)

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

    @property
    def uses_screen(self) -> bool:
        return self.mode == "screen"


_SCRIPT_KINDS = (("prepare_databases_", "prepare-databases"), ("prepare_site_", "prepare-site"), ("launch_", "batch"))


def _script_kind(basename: str) -> Optional[Tuple[str, str]]:
    """(run name, workflow) for ``launch_<name>.sh`` style names, else None."""
    if not basename.endswith(".sh"):
        return None
    stem = basename[:-3]
    for prefix, workflow in _SCRIPT_KINDS:
        if stem.startswith(prefix) and len(stem) > len(prefix):
            return stem[len(prefix):], workflow
    return None


def _script_vars(script: str) -> Dict[str, str]:
    """``NAME=``, ``SESSION=``, ``OUTDIR=``, ``DEFAULT_MODE=`` from the top of a launch script (empty when unreadable)."""
    found: Dict[str, str] = {}
    try:
        with open(script, "r", encoding="utf-8", errors="replace") as fh:
            for _ in range(400):
                line = fh.readline()
                if not line:
                    break
                key, sep, rest = line.partition("=")
                if sep and key in ("NAME", "SESSION", "OUTDIR", "DEFAULT_MODE") and key not in found:
                    try:
                        parts = shlex.split(rest.strip())
                    except ValueError:
                        continue
                    if parts:
                        found[key] = parts[0]
    except OSError:
        pass
    return found


def _ref_from_script(script: str, state_dir: str = "") -> Optional[RunRef]:
    script = os.path.abspath(script)
    kind = _script_kind(os.path.basename(script))
    if kind is None:
        return None
    name, workflow = kind
    folder = os.path.dirname(script)
    sv = _script_vars(script)
    name = sv.get("NAME") or name
    outdir = sv.get("OUTDIR", "") if workflow == "batch" else ""
    state = state_dir or runctl.state_dir(folder, name)
    log = runctl.console_log_path(outdir, folder, name, workflow)
    mode = sv.get("DEFAULT_MODE") or "screen"
    return RunRef(name=name, workflow=workflow, state_dir=state, script=script, log=log, outdir=outdir, folder=folder,
                  mode=mode if mode in ("screen", "nohup", "foreground") else "screen", session=sv.get("SESSION", ""))


def _ref_from_record(rec: Dict[str, Any]) -> RunRef:
    return RunRef(name=str(rec.get("name") or ""), workflow=str(rec.get("workflow") or "batch"),
                  state_dir=str(rec.get("state_dir") or ""), script=str(rec.get("script") or ""), log=str(rec.get("log") or ""),
                  outdir=str(rec.get("outdir") or ""), folder=str(rec.get("folder") or ""),
                  mode=str(rec.get("mode") or "screen"), session=str(rec.get("session") or ""),
                  steps=int(rec["steps"]) if str(rec.get("steps") or "").isdigit() else None)


def _is_state_dir(path: str) -> bool:
    return os.path.isdir(path) and (path.rstrip("/").endswith(".launch_state") or any(
        os.path.exists(os.path.join(path, f)) for f in ("pid", "exit_code", "started")))


def resolve_target(path: str, records: Optional[List[Dict[str, Any]]] = None) -> Tuple[Optional[RunRef], str]:
    """The run a user's PATH stands for, or (None, why not).

    PATH may be a state folder (``NAME.launch_state``), a launch script, a run's output folder, or the folder that holds a
    run's saved files. Recorded launches are consulted first, so a run is found even if the folder was moved only in name."""
    if not path:
        return None, "No path given."
    full = os.path.abspath(os.path.expanduser(path))
    real = os.path.realpath(full)
    if not os.path.exists(full):
        return None, "%s does not exist." % full
    recs = list_runs(MAX_RECORDS) if records is None else records
    for rec in recs:
        keys = [rec.get("state_dir"), rec.get("script"), rec.get("outdir")]
        if any(k and os.path.realpath(str(k)) == real for k in keys):
            return _ref_from_record(rec), ""
    if os.path.isfile(full):
        ref = _ref_from_script(full)
        if ref is None:
            return None, "%s is not a launch script (expected launch_<name>.sh, prepare_databases_<name>.sh or prepare_site_<name>.sh)." % full
        return ref, ""
    if _is_state_dir(full):
        base = os.path.basename(full.rstrip("/"))
        name = base[:-len(".launch_state")] if base.endswith(".launch_state") else base
        folder = os.path.dirname(full.rstrip("/"))
        for prefix, _wf in _SCRIPT_KINDS:
            script = os.path.join(folder, "%s%s.sh" % (prefix, name))
            if os.path.isfile(script):
                ref = _ref_from_script(script, state_dir=full)
                if ref is not None:
                    return ref, ""
        return RunRef(name=name, workflow="batch", state_dir=full, folder=folder,
                      log=os.path.join(folder, "fillet_launch_console.log")), ""
    # a folder: the run's saved-files folder (holds one or more NAME.launch_state), or an output folder with a console log
    states = sorted(str(p) for p in Path(full).glob("*.launch_state") if p.is_dir())
    if len(states) == 1:
        return resolve_target(states[0], recs)
    if len(states) > 1:
        return None, "%s holds several runs (%s); give one of the .launch_state folders or launch scripts." % (
            full, ", ".join(os.path.basename(s) for s in states[:6]))
    log = os.path.join(full, "fillet_launch_console.log")
    if os.path.isfile(log):
        return RunRef(name=os.path.basename(full.rstrip("/")), workflow="batch", state_dir="", log=log, outdir=full, folder=full), ""
    return None, "%s is not a run folder: no .launch_state folder or console log was found in it." % full


# ---------------------------------------------------------------------------------------- snapshots

STATES = ("not-started", "running", "finished", "failed", "stopped", "lost", "unknown")


@dataclass
class Snapshot:
    """One read-only look at a run."""

    state: str = "unknown"
    exit_code: Optional[int] = None
    started: Optional[float] = None
    finished: Optional[float] = None
    elapsed: Optional[float] = None
    fraction: Optional[float] = None
    label: str = ""
    count: str = ""
    eta: str = "ETA unavailable"
    last_line: str = ""
    pid: Optional[int] = None
    failed_libraries: List[str] = field(default_factory=list)
    log_size: int = 0

    @property
    def active(self) -> bool:
        return self.state == "running"

    @property
    def percent(self) -> Optional[int]:
        return None if self.fraction is None else int(round(self.fraction * 100))


def classify_exit(code: int) -> str:
    """finished (0), stopped (the stop signals 130 and 143) or failed (anything else)."""
    if code == 0:
        return "finished"
    return "stopped" if code in (130, 143) else "failed"


def read_exit_state(ref: RunRef) -> Tuple[str, Optional[int], Optional[int]]:
    """(state, exit code, pid) from the files the launch script keeps; a run whose process is gone without an exit code is 'lost'."""
    sdir = ref.state_dir
    if not sdir or not os.path.isdir(sdir):
        return "not-started", None, None
    status = runctl.read_state_file(sdir, "exit_code")
    pid = runctl.read_pid(sdir)
    if status.lstrip("-").isdigit():
        code = int(status)
        return classify_exit(code), code, pid
    if status == "running":
        stamp = runctl.read_state_file(sdir, "starttime") or None
        if pid is not None and ref.script:
            alive, _why = runctl.verify_pid(pid, runctl.expected_for_script(ref.script, ref.mode if ref.mode != "none" else "screen"),
                                            starttime=stamp)
            if not alive and ref.mode == "foreground":
                alive, _why = runctl.verify_pid(pid, runctl.expected_for_script(ref.script, "screen"), starttime=stamp)
            return ("running" if alive else "lost"), None, pid
        if pid is not None:
            return ("running" if runctl.read_cmdline(pid) is not None else "lost"), None, pid
        return "unknown", None, pid
    return "not-started", None, pid


def scan_log(path: str, progress: Optional["runctl.RunProgress"] = None, limit: int = SCAN_LIMIT_BYTES) -> Tuple["runctl.RunProgress", str, int]:
    """Fold a log into a ``RunProgress``. Returns (progress, last non-empty line, file size). A log longer than *limit* is read from its end."""
    prog = progress or runctl.RunProgress()
    last = ""
    try:
        with open(path, "rb") as fh:
            fh.seek(0, os.SEEK_END)
            size = fh.tell()
            start = max(0, size - limit)
            fh.seek(start)
            data = fh.read()
    except OSError:
        return prog, "", 0
    text = data.decode("utf-8", "replace")
    if start:
        text = text.split("\n", 1)[-1]            # the first line is cut in the middle
    for piece in text.replace("\r", "\n").split("\n"):
        if not piece.strip():
            continue
        last = piece
        prog.feed(piece)
    return prog, last.strip(), size


def snapshot(ref: RunRef, *, now: Optional[float] = None, prepare_steps: Optional[int] = None) -> Snapshot:
    """The run's present state, time and progress."""
    prepare_steps = prepare_steps or ref.steps
    now = time.time() if now is None else now
    state, code, pid = read_exit_state(ref)
    snap = Snapshot(state=state, exit_code=code, pid=pid)
    if ref.state_dir:
        snap.started = read_stamp(os.path.join(ref.state_dir, "started"))
        snap.finished = read_stamp(os.path.join(ref.state_dir, "finished"))
    prog, last, size = scan_log(ref.log, runctl.RunProgress(prepare_steps=prepare_steps)) if ref.log else (runctl.RunProgress(), "", 0)
    snap.last_line, snap.log_size = last, size
    snap.label = prog.label
    snap.fraction = 1.0 if state == "finished" else prog.fraction
    snap.count = prog.count_text()
    snap.failed_libraries = list(prog.failed_libraries)
    if snap.started is not None:
        end = snap.finished if (snap.finished is not None and state != "running") else now
        snap.elapsed = max(0.0, end - snap.started)
    snap.eta = eta_text(snap.elapsed, snap.fraction, prog.log_eta_s) if state == "running" else ""
    return snap


def describe(ref: RunRef, snap: Snapshot) -> List[str]:
    """The plain-text status block of ``fillet wizard --monitor --text``."""
    words = {"not-started": "not started yet", "running": "running", "finished": "finished", "failed": "failed",
             "stopped": "stopped", "lost": "ended without an exit code (killed, out of memory or the computer restarted)",
             "unknown": "unknown"}
    lines = ["Run:      %s (%s)" % (ref.name or "?", ref.workflow), "State:    %s" % words.get(snap.state, snap.state)]
    if snap.exit_code is not None:
        lines[-1] += " (exit code %d)" % snap.exit_code
    if snap.elapsed is not None:
        lines.append("Elapsed:  %s" % format_duration(snap.elapsed))
    if snap.fraction is not None:
        lines.append("Progress: %d%%%s" % (snap.percent, ("  (%s)" % snap.count) if snap.count else ""))
    elif snap.count:
        lines.append("Progress: %s" % snap.count)
    if snap.state == "running":
        lines.append(snap.eta)
    if snap.label:
        lines.append("Stage:    %s" % snap.label)
    if snap.failed_libraries:
        lines.append("Failed:   %s" % ", ".join(snap.failed_libraries[:8]))
    if snap.last_line:
        lines.append("Last log: %s" % snap.last_line[:300])
    if ref.log:
        lines.append("Log:      %s" % ref.log)
    return lines


def text_main(target: Optional[str], out: Any = None, err: Any = None) -> int:
    """``fillet wizard --monitor --text [PATH]``: one status report on the terminal (no window, no Qt).

    Without PATH the runs launched from the wizard are listed, newest first, with their state. Returns 0, or 2 when
    PATH is not a run."""
    import sys
    out = out or sys.stdout
    err = err or sys.stderr
    if target:
        ref, why = resolve_target(target)
        if ref is None:
            print(why, file=err)
            return 2
        for line in describe(ref, snapshot(ref)):
            print(line, file=out)
        return 0
    runs = list_runs()
    if not runs:
        print("No run started from the launch wizard has been recorded on this computer yet.", file=out)
        print("Give the state folder, launch script or output folder of a run: fillet wizard --monitor --text PATH", file=out)
        return 0
    print("Runs started from the launch wizard (newest first):", file=out)
    for rec in runs:
        ref = _ref_from_record(rec)
        state = read_exit_state(ref)[0]
        stamp = time.strftime("%Y-%m-%d %H:%M", time.localtime(float(rec.get("launched") or 0)))
        print("  %-12s %-9s %s  %s" % (state, stamp[:10], ref.name or "?", ref.state_dir), file=out)
    print("Details of one run: fillet wizard --monitor --text STATE_FOLDER", file=out)
    return 0


def monitor_hints(ref: RunRef) -> List[str]:
    """The lines printed to the terminal when a window closes and leaves the run going."""
    lines = ["Started %s (%s)." % (ref.name or "the run", ref.workflow)]
    lines.append("It keeps running without this window; logging out does not stop it.")
    for cmd in runctl.monitor_commands(ref.session or ("fillet_%s" % ref.name), ref.log, ref.outdir, ref.workflow,
                                       uses_screen=ref.uses_screen):
        lines.append("  %s" % cmd)
    target = ref.state_dir or ref.script or ref.log
    lines.append("  fillet wizard --monitor %s" % shlex.quote(target))
    lines.append("  fillet wizard --monitor --text %s     (one status report in this terminal)" % shlex.quote(target))
    return lines
