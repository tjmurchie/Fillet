"""Launch-readiness checks (no Qt): what on this computer would stop or hurt the run the wizard is about to start.

Every check is cheap (a ``PATH`` lookup, a stat, a read of ``/proc/meminfo``, one free-space query) and never opens a database
file. A check has a status:

* ``blocker``  the run or build would fail (a program it needs is missing);
* ``warn``     the run can start but is likely to be slow, partial or to overwrite something;
* ``ok``       nothing to do;
* ``note``     a fact worth knowing (for example that a step needs the network); nothing was found wrong.

:func:`run_checks` takes the probes it uses as arguments, so tests can replace them. Nothing here starts a process or
touches the network.
"""
from __future__ import annotations

import os
import shutil
from dataclasses import dataclass
from typing import Any, Callable, List, Mapping, Optional, Sequence, Tuple

OK, WARN, BLOCKER, NOTE = "ok", "warn", "blocker", "note"
STATUSES = (BLOCKER, WARN, NOTE, OK)
SCREEN_DB_RAM_FRACTION = 0.8            # a screening database above this share of total memory gets a warning
MEMINFO_PATH = "/proc/meminfo"
RUN_WORKFLOWS = ("batch", "metagenome", "classify")
# Rough free space a run needs in its output folder (GB), used only to warn about an almost-full disk.
RUN_MIN_FREE_GB = 50.0


@dataclass(frozen=True)
class Check:
    key: str
    status: str
    title: str
    detail: str = ""
    fix: str = ""

    @property
    def text(self) -> str:
        out = "%s: %s" % (self.title, self.detail) if self.detail else self.title
        return out + ((" Fix: %s" % self.fix) if self.fix else "")


def counts(checks: Sequence[Check]) -> Tuple[int, int]:
    """``(blockers, warnings)``."""
    return (sum(1 for c in checks if c.status == BLOCKER), sum(1 for c in checks if c.status == WARN))


def blockers(checks: Sequence[Check]) -> List[Check]:
    return [c for c in checks if c.status == BLOCKER]


def warnings(checks: Sequence[Check]) -> List[Check]:
    return [c for c in checks if c.status == WARN]


def sort_checks(checks: Sequence[Check]) -> List[Check]:
    rank = {s: i for i, s in enumerate(STATUSES)}
    return sorted(checks, key=lambda c: rank.get(c.status, 9))


def summary_line(checks: Sequence[Check]) -> str:
    b, w = counts(checks)
    if not checks:
        return "No launch checks apply."
    if b:
        return "%d blocker%s and %d warning%s: fix the blockers before starting." % (b, "" if b == 1 else "s", w, "" if w == 1 else "s")
    if w:
        return "%d warning%s; nothing blocks the start." % (w, "" if w == 1 else "s")
    return "Everything checked is ready."


# ------------------------------------------------------------------------------------------------ probes

def read_meminfo(path: str = MEMINFO_PATH) -> Tuple[Optional[int], Optional[int]]:
    """``(MemTotal, MemAvailable)`` in bytes from a ``/proc/meminfo`` style file; None for a missing value."""
    total = avail = None
    try:
        with open(path, encoding="ascii", errors="replace") as fh:
            for line in fh:
                key, _, rest = line.partition(":")
                parts = rest.split()
                if not parts or not parts[0].isdigit():
                    continue
                value = int(parts[0]) * (1024 if len(parts) > 1 and parts[1].lower() == "kb" else 1)
                if key == "MemTotal":
                    total = value
                elif key == "MemAvailable":
                    avail = value
    except OSError:
        return None, None
    return total, avail


def screening_db_bytes(folder: str) -> Optional[int]:
    """Size of a screening database folder from file sizes only: the manifest's ``size_bytes`` when it has one, else the sum of
    the regular files at the top of the folder. Never opens a database file."""
    from . import dbstatus
    folder = os.path.expanduser(folder or "")
    if not folder or not os.path.isdir(folder):
        return None
    try:
        manifest = dbstatus.read_manifest(folder) or {}
    except Exception:                                   # noqa: BLE001 - a manifest problem only loses the shortcut
        manifest = {}
    size = manifest.get("size_bytes")
    if isinstance(size, int) and not isinstance(size, bool) and size > 0:
        return size
    try:
        total = sum(dbstatus._scan_top(folder).values())
    except OSError:
        return None
    return total or None


def human_bytes(n: float) -> str:
    n = float(n)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024 or unit == "TB":
            return ("%d %s" % (n, unit)) if unit == "B" else ("%.1f %s" % (n, unit))
        n /= 1024.0
    return "%.1f TB" % n


def _opt(state: Any, rid: str) -> Any:
    try:
        return state.options.get(rid)
    except Exception:                                   # noqa: BLE001
        return None


def _truthy(value: Any) -> bool:
    return bool(value) and str(value).strip().lower() not in ("0", "false", "no", "off", "none")


# ------------------------------------------------------------------------------------------------ individual checks

def check_flyguide(per_sample: bool, found: Optional[str], *, what: str = "per-sample plausibility") -> Check:
    if found:
        return Check("flyguide", OK, "FlyGuide found", str(found))
    return Check(
        "flyguide", WARN, "FlyGuide not found",
        "FlyGuide fetches the modern GBIF records for %s. Without it the tables are built from fossil and pollen records "
        "only, which is empty for samples younger than about 500 years." % what,
        "set the FLYGUIDE_DIR environment variable to the FlyGuide folder (the one holding gbif_query.py), or choose a "
        "regional table built elsewhere, or switch plausibility off.")


def check_network(what: str) -> Check:
    return Check("network", NOTE, "Network needed", "%s needs a network connection (GBIF is queried over the internet; answers "
                 "already in the local cache are reused). Fossil and pollen records come from the database that ships with "
                 "Fillet and need no network." % what)


def check_tool(key: str, program: str, reason: str, fix: str, which: Callable[[str], Optional[str]]) -> Check:
    path = which(program)
    if path:
        return Check(key, OK, "%s found" % program, str(path))
    return Check(key, BLOCKER, "%s not found on PATH" % program, reason, fix)


def _last_db_prefix_of(state: Any) -> Optional[str]:
    """The prefix of an EXISTING LAST database the run would reuse, else None (a database still to be built has no size)."""
    prefix = _opt(state, "last-db-prefix")
    if prefix:
        return os.path.expanduser(str(prefix))
    shared = _opt(state, "shared-db")
    if getattr(state, "workflow", "") == "batch" and (shared is None or _truthy(shared)):
        base = _opt(state, "last-db-prefix-base")
        if not base and _opt(state, "outdir"):
            base = os.path.join(str(_opt(state, "outdir")), "shared_last_db")
        if base:
            return os.path.join(os.path.expanduser(str(base)), "batch_shared")
    return None


def check_last_db_memory(state: Any, meminfo: Optional[Callable[[], Tuple[Optional[int], Optional[int]]]] = None,
                         *, mounts_text: Optional[str] = None, runner: Optional[Callable[[Sequence[str]], str]] = None) -> List[Check]:
    """Warnings (never blockers) for an existing LAST database: larger than the memory available for caching, or on a
    network file system with a cold cache. Same wording as ``fillet run --check``."""
    from fillet import dbcache
    prefix = _last_db_prefix_of(state)
    if not prefix:
        return []
    available = (meminfo or read_meminfo)()[1]
    titles = {"LAST_DB_MEMORY": ("last_db_memory", "Alignment database larger than free memory"),
              "LAST_DB_NETWORK_COLD": ("last_db_network", "Alignment database on network storage, not in memory")}
    out: List[Check] = []
    for code, text in dbcache.alignment_db_warnings(prefix, available=available, mounts_text=mounts_text, runner=runner):
        key, title = titles[code]
        out.append(Check(key, NOTE, title, text))
    return out


def check_screening_ram(path: str, size: Optional[int], total: Optional[int], available: Optional[int]) -> Check:
    if size is None:
        return Check("screening_ram", NOTE, "Screening database size unknown",
                     "The size of %s could not be read, so it was not compared with this computer's memory." % path)
    if total is None:
        return Check("screening_ram", NOTE, "Screening database is %s" % human_bytes(size),
                     "This computer's memory size could not be read, so it was not compared.")
    load = ("The screening step starts KrakenUniq on this database (Fillet passes only --db, with no preload or memory "
            "limit option), so KrakenUniq loads the database it is given.")
    if size > SCREEN_DB_RAM_FRACTION * total:
        return Check("screening_ram", WARN, "Screening database is large for this computer",
                     "The database is %s and this computer has %s of memory in total (%s available now). %s A database this "
                     "large can make the screening step very slow or fail." % (
                         human_bytes(size), human_bytes(total), human_bytes(available) if available is not None else "unknown", load),
                     "run on a computer with more memory, choose a smaller screening database on the Databases page, or "
                     "leave the screening database out.")
    if available is not None and size > available:
        return Check("screening_ram", WARN, "Less memory is free than the screening database needs",
                     "The database is %s and %s is free right now (of %s in total). %s" % (
                         human_bytes(size), human_bytes(available), human_bytes(total), load),
                     "close other programs or wait until the computer is less busy.")
    return Check("screening_ram", OK, "Memory fits the screening database",
                 "The database is %s; this computer has %s in total." % (human_bytes(size), human_bytes(total)))


def check_disk(folder: str, need_gb: float, free_gb: Optional[float], label: str = "the output folder", key: str = "disk") -> Check:
    if free_gb is None:
        return Check(key, NOTE, "Free disk space unknown", "The free space at %s could not be read." % (folder or label))
    if free_gb < need_gb:
        return Check(key, WARN, "Little free disk space",
                     "%s has about %d GB free; roughly %d GB are needed." % (label, int(free_gb), int(need_gb)),
                     "free some space or choose another folder.")
    return Check(key, OK, "Free disk space","About %d GB free at %s (roughly %d GB needed)." % (int(free_gb), label, int(need_gb)))


def check_previous_run(outdir: str, resume: bool, exists: Callable[[str], bool], listing: Callable[[str], Sequence[str]]) -> Optional[Check]:
    if not outdir or not exists(outdir):
        return None
    try:
        names = list(listing(outdir))
    except OSError:
        return None
    if not names:
        return None
    if resume:
        return Check("previous_run", NOTE, "Output folder already holds results",
                     "%s holds %d item%s from an earlier run. Resume is on, so finished stages are reused." % (
                         outdir, len(names), "" if len(names) == 1 else "s"))
    return Check("previous_run", WARN, "Output folder already holds results",
                 "%s holds %d item%s from an earlier run and resume is off, so they may be overwritten." % (
                     outdir, len(names), "" if len(names) == 1 else "s"),
                 "turn resume on to reuse finished stages, or choose a new output folder.")


def check_method(method: str, which: Callable[[str], Optional[str]], emulator: Optional[str] = None) -> Optional[Check]:
    if method == "screen":
        if which("screen"):
            return Check("method", OK, "screen found", "The run will start in a screen session.")
        if which("setsid"):
            return Check("method", WARN, "screen not installed", "The launch script falls back to nohup, so you cannot "
                         "reattach with screen -r; follow the log with tail -f instead.", "install screen, or choose nohup.")
        return Check("method", BLOCKER, "Neither screen nor setsid found", "The run cannot be started in the background.",
                     "install screen, or choose the foreground or terminal method.")
    if method == "nohup":
        if which("setsid"):
            return Check("method", OK, "nohup start available", "The run will start in the background with setsid and nohup.")
        return Check("method", BLOCKER, "setsid not found", "The nohup method starts the run with setsid.",
                     "install util-linux (setsid), or choose the screen or foreground method.")
    if method == "terminal":
        if emulator:
            return Check("method", OK, "Terminal program found", str(emulator))
        return Check("method", BLOCKER, "No terminal program found", "The terminal method opens a terminal window.",
                     "set the TERMINAL environment variable, or choose the screen or nohup method.")
    return None


# ------------------------------------------------------------------------------------------------ the run of checks

def run_checks(state: Any, *, folder: str = "", method: Optional[str] = None, environ: Optional[Mapping[str, str]] = None,
               which: Optional[Callable[[str], Optional[str]]] = None, meminfo: Optional[Callable[[], Tuple[Optional[int], Optional[int]]]] = None,
               free_gb: Optional[Callable[[str], Optional[float]]] = None, flyguide: Optional[Callable[[], Any]] = None,
               exists: Callable[[str], bool] = os.path.exists, listing: Callable[[str], Sequence[str]] = os.listdir,
               db_size: Optional[Callable[[str], Optional[int]]] = None, terminal: Optional[Callable[[], Optional[str]]] = None,
               network_probe: Optional[Callable[[], Any]] = None) -> List[Check]:
    """Every readiness check that applies to *state*'s workflow, worst first. Never raises.

    *network_probe* (W96) is called once for a per-sample run to test that GBIF answers; without it only a note is made
    (nothing here touches the network by itself). The wizard passes ``plauscheck.default_network_probe``."""
    which = which or shutil.which
    out: List[Check] = []
    workflow = getattr(state, "workflow", "")
    try:
        from . import emit
        method = method or emit.launch_method(state)
    except Exception:                                   # noqa: BLE001
        method = method or "screen"
    if free_gb is None:
        from . import preflight
        free_gb = preflight.free_gb
    guarded: List[Callable[[], Any]] = []

    def add(item: Any) -> None:
        if isinstance(item, Check):
            out.append(item)
        elif item:
            out.extend(item)

    if workflow in RUN_WORKFLOWS:
        guarded.append(lambda: _run_checks(state, folder, which, meminfo, free_gb, flyguide, exists, listing, db_size,
                                           network_probe))
    elif workflow == "prepare-databases":
        guarded.append(lambda: _prepare_checks(state, folder, which, free_gb))
    elif workflow == "prepare-site":
        guarded.append(lambda: _site_checks(state, folder, free_gb, flyguide))
    for fn in guarded:
        try:
            add(fn())
        except Exception as exc:                        # noqa: BLE001 - a probe problem never stops the wizard
            out.append(Check("probe", NOTE, "A readiness probe failed", "%s: %s" % (type(exc).__name__, exc)))
    try:
        emulator = (terminal or _terminal)() if method == "terminal" else None
        item = check_method(method, which, emulator)
        if item is not None:
            out.append(item)
    except Exception:                                   # noqa: BLE001
        pass
    return sort_checks(out)


def _terminal() -> Optional[str]:
    from . import launch
    return launch.find_terminal_emulator()


def _flyguide_found(flyguide: Optional[Callable[[], Any]]) -> Optional[str]:
    try:
        if flyguide is None:
            from . import sitegeo
            flyguide = sitegeo.flyguide_dir
        found = flyguide()
    except Exception:                                   # noqa: BLE001
        return None
    return str(found) if found else None


def _preprocessor_dirs() -> List[str]:
    """The folders (besides PATH) in which the pipeline looks for the preprocessing tools."""
    home = os.path.expanduser("~")
    return [os.path.join(home, "miniforge3", "bin"), os.path.join(home, "miniforge3", "envs", "ngsLCA", "bin"),
            os.path.join(home, "miniconda3", "bin"), "/usr/local/bin"]


def _per_sample(state: Any) -> bool:
    from . import plausmodel
    return plausmodel.mode_of(state) == plausmodel.MODE_PER_SAMPLE


def _run_checks(state, folder, which, meminfo, free_gb, flyguide, exists, listing, db_size, network_probe=None) -> List[Check]:
    out: List[Check] = []
    from . import plausmodel
    if plausmodel.regional_table_missing(state):
        out.append(Check("regional_table", WARN, "No regional table chosen", plausmodel.REGIONAL_NO_TABLE_MESSAGE.capitalize() + ".",
                         plausmodel.REGIONAL_NO_TABLE_FIX + "."))
    if state.workflow in ("batch", "metagenome"):
        # W96: the same plausibility checks the Plausibility page, the terminal wizard and `fillet run --check` show.
        from . import plauscheck
        probe = network_probe if network_probe is not None else None
        out.extend(plauscheck.checks_for(state, probe=probe, flyguide=(lambda: _flyguide_found(flyguide)),
                                         free_gb=free_gb))
    from . import helpcore                              # the same rule the Welcome tool list uses
    needed = {s.name: helpcore.tool_needed(s.name, state.workflow, lambda rid: _opt(state, rid)) for s in helpcore.TOOLS}
    if needed.get("blastdbcmd"):
        out.append(check_tool(
            "blastdbcmd", "blastdbcmd",
            "Building the reference database (RefKing) extracts the reference sequences from the NT BLAST database with "
            "blastdbcmd, which is part of NCBI BLAST+. The run stops at that step without it.",
            "install NCBI BLAST+ or activate the environment that has it, or reuse an existing LAST database on the "
            "Databases page.", which))
    for program in ("lastdb", "lastal"):
        if needed.get(program) and not which(program):
            out.append(Check(program, BLOCKER, "%s not found on PATH" % program, "LAST %s." % needed[program],
                             "install LAST or activate the environment that has it" +
                             (", or reuse an existing LAST database on the Databases page." if program == "lastdb" else ".")))
    def have(program: str) -> bool:
        # The same search the pipeline does (PATH, then the usual conda folders).
        return bool(which(program)) or any(exists(os.path.join(d, program)) for d in _preprocessor_dirs())

    trimmer = str(_opt(state, "preprocess-tool") or "auto")
    if needed.get("fastp") and not have("fastp"):
        if trimmer == "auto" and have("AdapterRemoval"):
            out.append(Check("fastp", NOTE, "fastp not found; AdapterRemoval will be used",
                             "The preprocessing tool is set to auto, so Stage 0 falls back to AdapterRemoval."))
        elif trimmer == "auto":
            out.append(Check("fastp", BLOCKER, "Neither fastp nor AdapterRemoval found",
                             "Stage 0 %s, and the preprocessing tool is set to auto (fastp, then AdapterRemoval)." % needed["fastp"],
                             "install fastp or AdapterRemoval, or activate the environment that has one."))
        else:
            out.append(Check("fastp", BLOCKER, "fastp not found on PATH", "Stage 0 %s." % needed["fastp"],
                             "install fastp or activate the environment that has it, or set the preprocessing tool to auto."))
    if needed.get("AdapterRemoval") and not have("AdapterRemoval"):
        out.append(Check("AdapterRemoval", BLOCKER, "AdapterRemoval not found on PATH", "Stage 0 %s." % needed["AdapterRemoval"],
                         "install AdapterRemoval or activate the environment that has it."))
    kraken = _opt(state, "kraken-db")
    if kraken:
        path = os.path.expanduser(str(kraken))
        total, avail = (meminfo or read_meminfo)()
        size = (db_size or screening_db_bytes)(path)
        out.append(check_screening_ram(path, size, total, avail))
        screener = str(_opt(state, "screener") or "auto")
        names = ["krakenuniq", "kraken2"] if screener == "auto" else [screener]
        if not any(which(n) for n in names):
            out.append(Check("screener", BLOCKER, "%s not found on PATH" % " or ".join(names),
                             "The screening step runs this program on the screening database.",
                             "install KrakenUniq or activate the environment that has it, or leave the screening database out."))
    out.extend(check_last_db_memory(state, meminfo))
    outdir = str(_opt(state, "outdir") or folder or "")
    if outdir:
        out.append(check_disk(outdir, RUN_MIN_FREE_GB, free_gb(os.path.expanduser(outdir))))
        prev = check_previous_run(os.path.expanduser(outdir), _truthy(state.get_option("resume")) if hasattr(state, "get_option") else False,
                                  exists, listing)
        if prev is not None:
            out.append(prev)
    return out


def _prepare_checks(state, folder, which, free_gb) -> List[Check]:
    from . import emit
    out: List[Check] = [check_network("Downloading the databases")]
    try:
        inv = emit.build_invocation(state, folder=folder or None)
    except Exception:                                   # noqa: BLE001 - the Review page reports unbuildable states
        return out
    keys = {s.key for s in inv.steps}
    needed = {"taxonomy": [], "nt": ["update_blastdb.pl"], "index": ["blastdbcmd"], "check": ["blastdbcmd"],
              "kraken": ["krakenuniq-build", "blastdbcmd"]}
    for step in inv.steps:
        for program in needed.get(step.key, []):
            if not any(c.key == "tool_" + program for c in out):
                path = which(program)
                out.append(Check("tool_" + program, OK if path else BLOCKER,
                                 "%s %s" % (program, "found" if path else "not found on PATH"), str(path or "A step of the chain runs it."),
                                 "" if path else "install it or activate the environment that has it."))
    for step in inv.steps:
        need = (emu_kraken_gb(step) if step.key == "kraken" else emit.PREPARE_DISK_GB.get(step.key, 0))
        if step.target and need:
            free = free_gb(os.path.expanduser(str(step.target)))
            out.append(check_disk(str(step.target), need, free, "the %s folder" % step.key, key="disk_" + step.key))
    return out


def emu_kraken_gb(step: Any) -> float:
    from . import emit
    return emit.KRAKEN_DISK_GB.get(step.extra.get("tier", "server"), emit.KRAKEN_DISK_GB["server"])


def _site_checks(state, folder, free_gb, flyguide) -> List[Check]:
    out: List[Check] = []
    try:
        from . import emit
        spec = emit.site_spec(state, folder or "")
        gbif = bool(spec.use_gbif)
    except Exception:                                   # noqa: BLE001
        gbif = True
    if gbif:
        out.append(check_flyguide(False, _flyguide_found(flyguide), what="this site table"))
        out.append(check_network("The site table"))
    if folder:
        out.append(check_disk(folder, 1.0, free_gb(os.path.expanduser(folder))))
    return out
