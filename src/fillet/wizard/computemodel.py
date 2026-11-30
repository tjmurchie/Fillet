"""Compute page logic of the launch wizard (no Qt): the thread intent editor model, the host summary line, and the
output-folder facts.

A thread setting is an *intent* (see :mod:`fillet.wizard.state`): ``"auto"``, a percentage such as ``"60%"`` or an exact
number. The intent is stored; the number of threads is resolved by the computer that runs the job, so the host line
here describes this computer only as a guide.
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from typing import List, Optional, Tuple

from .state import ThreadIntent, WizardState, parse_threads, thread_warnings

KIND_AUTO = "auto"
KIND_PERCENT = "percent"
KIND_EXACT = "exact"
KINDS: Tuple[str, ...] = (KIND_AUTO, KIND_PERCENT, KIND_EXACT)
DEFAULT_PERCENT = 60
MIN_THREADS = 4
THREADS_ID = "threads"


def kind_of(intent: ThreadIntent) -> str:
    intent = parse_threads(intent)
    if intent == "auto":
        return KIND_AUTO
    return KIND_PERCENT if isinstance(intent, str) else KIND_EXACT


def make_intent(kind: str, percent: int = DEFAULT_PERCENT, exact: int = 1) -> ThreadIntent:
    """Intent for a radio choice and the two number boxes. Raises ValueError for an out-of-range number."""
    if kind == KIND_AUTO:
        return "auto"
    if kind == KIND_PERCENT:
        return parse_threads("%d%%" % int(percent))
    if kind == KIND_EXACT:
        return parse_threads(int(exact))
    raise ValueError("unknown thread choice %r" % (kind,))


def percent_of(intent: ThreadIntent, fallback: int = DEFAULT_PERCENT) -> int:
    intent = parse_threads(intent)
    return int(intent[:-1]) if isinstance(intent, str) and intent.endswith("%") else fallback


def exact_of(intent: ThreadIntent, fallback: int) -> int:
    intent = parse_threads(intent)
    return intent if isinstance(intent, int) else fallback


def auto_threads(cpus: int) -> int:
    """What automatic means on a computer with *cpus* CPUs: 80% of them, never fewer than four."""
    return max(MIN_THREADS, int(cpus * 0.8))


def percent_threads(percent: int, cpus: int) -> int:
    """Threads for a percentage (the launch script's rule: never fewer than four)."""
    return max(MIN_THREADS, (int(cpus) * int(percent)) // 100)


def resolved(intent: ThreadIntent, cpus: int) -> int:
    kind = kind_of(intent)
    if kind == KIND_AUTO:
        return auto_threads(cpus)
    if kind == KIND_PERCENT:
        return percent_threads(percent_of(intent), cpus)
    return int(parse_threads(intent))


# -------------------------------------------------------------------------------------- host facts

@dataclass(frozen=True)
class HostInfo:
    cpus: int
    load: Optional[float]
    free_ram_gb: Optional[float]


def host_info() -> HostInfo:
    """CPUs, 1-minute load average and available RAM of this computer (cheap; the numbers are None when unavailable)."""
    cpus = os.cpu_count() or 1
    try:
        load: Optional[float] = os.getloadavg()[0]
    except (OSError, AttributeError):
        load = None
    free: Optional[float] = None
    try:
        with open("/proc/meminfo", "r", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    free = int(line.split()[1]) / (1024.0 * 1024.0)
                    break
    except (OSError, ValueError, IndexError):
        free = None
    return HostInfo(cpus, load, free)


def host_line(info: HostInfo, intent: ThreadIntent = "auto") -> str:
    """e.g. ``This computer: 128 CPUs, load 37 now, 72 GB RAM free; automatic = 102 threads``."""
    parts = ["%d CPUs" % info.cpus]
    if info.load is not None:
        parts.append("load %.0f now" % info.load)
    if info.free_ram_gb is not None:
        parts.append("%.0f GB RAM free" % info.free_ram_gb)
    kind = kind_of(intent)
    count = resolved(intent, info.cpus)
    if kind == KIND_AUTO:
        what = "automatic = %d threads" % count
    elif kind == KIND_PERCENT:
        what = "%d%% = %d threads" % (percent_of(intent), count)
    else:
        what = "%d threads" % count
    return "This computer: %s; %s" % (", ".join(parts), what)


def advice(intent: ThreadIntent, info: HostInfo) -> List[str]:
    """Warnings for a thread choice (never errors). Automatic never warns."""
    if kind_of(intent) == KIND_AUTO:
        return []
    out = list(thread_warnings(intent, info.cpus))
    count = resolved(intent, info.cpus)
    if info.load is not None:
        idle = info.cpus - info.load
        if idle >= 0 and count > idle:
            out.append("only about %d CPUs are idle on this computer right now, and %d threads would compete with other jobs"
                       % (int(idle), count))
    return out


def threads_summary(state: WizardState) -> str:
    """One line for the Key decisions page: threads, chunks and EM passes as currently set."""
    intent = parse_threads(state.options.get(THREADS_ID, "auto"))
    kind = kind_of(intent)
    if kind == KIND_AUTO:
        threads = "automatic threads (80% of the CPUs of the computer that runs the job)"
    elif kind == KIND_PERCENT:
        threads = "%s of the CPUs" % intent
    else:
        threads = "%d threads" % intent
    chunks = state.get_option("parallel-chunks")
    em = state.get_option("em-iterations")
    return "%s, %s chunk%s at a time, %s EM pass%s" % (
        threads, chunks, "" if chunks == 1 else "s", em, "" if em == 1 else "es")


# ------------------------------------------------------------------------------------- output folder

@dataclass(frozen=True)
class OutdirFacts:
    level: str          # info | warning | error | empty
    text: str


def outdir_facts(path: str, resume: bool = True) -> OutdirFacts:
    """What the Compute page says about the output folder. Touches the disk: run it on a worker."""
    text = (path or "").strip()
    if not text:
        return OutdirFacts("empty", "")
    if "{" in text:
        return OutdirFacts("info", "The folder name is filled in when the command is built.")
    real = os.path.abspath(os.path.expanduser(text))
    try:
        if os.path.isfile(real):
            return OutdirFacts("error", "This is a file, not a folder.")
        if os.path.isdir(real):
            try:
                entries = [e for e in os.listdir(real) if not e.startswith(".")]
            except OSError as exc:
                return OutdirFacts("error", "Cannot read this folder (%s)." % (exc.strerror or exc))
            if not os.access(real, os.W_OK):
                return OutdirFacts("error", "This folder is not writable.")
            if entries:
                if resume:
                    return OutdirFacts("info", "The folder already has %d item%s. Fillet will resume where it stopped "
                                       "(resume is on by default); choose an empty folder for a fresh run."
                                       % (len(entries), "" if len(entries) == 1 else "s"))
                return OutdirFacts("warning", "The folder already has %d item%s and resume is switched off, so earlier "
                                   "results in it may be overwritten." % (len(entries), "" if len(entries) == 1 else "s"))
            return OutdirFacts("info", "The folder is empty.")
        parent = os.path.dirname(real.rstrip(os.sep)) or os.sep
        while parent and not os.path.exists(parent) and parent != os.path.dirname(parent):
            parent = os.path.dirname(parent)
        if os.path.isdir(parent) and os.access(parent, os.W_OK):
            return OutdirFacts("info", "The folder does not exist yet; Fillet will create it.")
        return OutdirFacts("error", "The folder cannot be created here (no write permission on %s)." % parent)
    except OSError as exc:
        return OutdirFacts("error", "Cannot check the folder (%s)." % (exc.strerror or exc))


def suggested_log_path(workflow: str) -> str:
    """A log-file value that the command builder expands against the output folder."""
    return "{outdir}/fillet_%s.log" % workflow
