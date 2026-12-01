"""Page-cache helpers for the big reference databases (Linux; every helper is a safe no-op elsewhere).

The screening database (KrakenUniq or Kraken2) is only needed during the screening phase, while the LAST
alignment database is memory-mapped by ``lastal`` for the whole alignment phase. On a host where several big
databases compete for the page cache, the screening database can be released as soon as screening is over and
the alignment database can be read into the cache ahead of time.

Nothing in this module touches a classification result; every function swallows its own errors (a cache
tweak must never fail a run).

* :func:`release_kraken_db` asks the kernel to drop the cached pages of the Kraken database files
  (``posix_fadvise(..., POSIX_FADV_DONTNEED)``).
* :func:`prewarm_last_db` / :class:`PrewarmThread` read the LAST database files sequentially (large reads) so the
  alignment does not page-fault them in one random access at a time.
* :func:`network_fs_type`, :func:`resident_bytes`, :func:`memory_available_bytes` and the ``alignment_db_*``
  functions support the ``auto`` pre-warm decision and the launch warnings.
"""
from __future__ import annotations

import os
import subprocess
import sys
import threading
import time
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

GIB = 1024 ** 3
PREWARM_CHUNK = 64 * 1024 * 1024
PREWARM_REPORT_SECONDS = 60.0
# `auto` pre-warms only when less than this share of the database is already in memory.
PREWARM_RESIDENT_FRACTION = 0.90
# Free memory kept back when asking whether a database fits in the page cache.
MEMORY_SAFETY_MARGIN_BYTES = 16 * GIB
NETWORK_FS_TYPES = frozenset({"nfs", "nfs4", "cifs", "smb3", "smbfs", "lustre", "gpfs", "beegfs"})
PREWARM_MODES = ("auto", "on", "off")

KRAKENUNIQ_DB_FILES = ("database.kdb", "database.idx", "database.kdb.counts", "taxDB")
KRAKEN2_DB_FILES = ("hash.k2d", "opts.k2d", "taxo.k2d")
LAST_DB_SUFFIXES = (".suf", ".bck", ".tis", ".des", ".sds", ".ssp", ".prj")

LogFn = Callable[[str], None]


def _say(log: Optional[LogFn], text: str) -> None:
    try:
        (log or (lambda t: print(t, flush=True)))(text)
    except Exception:                                   # noqa: BLE001 - logging never fails a run
        pass


def _gb(n: float) -> str:
    return "%.1f" % (n / GIB)


# ------------------------------------------------------------------------------------ measuring

def resident_bytes(paths: Iterable[str], runner: Optional[Callable[[Sequence[str]], str]] = None) -> Optional[int]:
    """Bytes of *paths* currently in the page cache according to ``fincore``; None when fincore is unavailable or fails."""
    paths = [p for p in paths if os.path.isfile(p)]
    if not paths:
        return 0
    total = 0
    for path in paths:
        cmd = ["fincore", "--bytes", "--noheadings", "--output", "RES", path]
        try:
            if runner is not None:
                text = runner(cmd)
            else:
                proc = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
                if proc.returncode != 0:
                    return None
                text = proc.stdout
            total += int(text.split()[0])
        except Exception:                               # noqa: BLE001 - no fincore, odd output, timeout: no numbers
            return None
    return total


def file_bytes(paths: Iterable[str]) -> int:
    total = 0
    for p in paths:
        try:
            total += os.path.getsize(p)
        except OSError:
            continue
    return total


def memory_available_bytes(meminfo_path: str = "/proc/meminfo") -> Optional[int]:
    """``MemAvailable`` in bytes, or None."""
    try:
        with open(meminfo_path, encoding="ascii", errors="replace") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    parts = line.split()
                    return int(parts[1]) * (1024 if len(parts) > 2 and parts[2].lower() == "kb" else 1)
    except (OSError, ValueError, IndexError):
        return None
    return None


def _unescape_mount(text: str) -> str:
    return text.replace("\\040", " ").replace("\\011", "\t").replace("\\012", "\n").replace("\\134", "\\")


def network_fs_type(path: str, mounts_text: Optional[str] = None) -> Optional[str]:
    """The network file-system type (``nfs``, ``nfs4``, ``cifs``, ``lustre``, ``gpfs``, ``beegfs`` ...) that holds *path*,
    or None for a local file system or when it cannot be told. *mounts_text* replaces the content of ``/proc/mounts`` (tests)."""
    try:
        if mounts_text is None:
            with open("/proc/mounts", encoding="utf-8", errors="replace") as fh:
                mounts_text = fh.read()
        real = os.path.realpath(path)
        best_len, best_type = -1, None
        for line in mounts_text.splitlines():
            fields = line.split()
            if len(fields) < 3:
                continue
            mount = _unescape_mount(fields[1]).rstrip("/") or "/"
            if real == mount or real.startswith(mount.rstrip("/") + "/") or mount == "/":
                if len(mount) > best_len:
                    best_len, best_type = len(mount), fields[2].lower()
        if best_type in NETWORK_FS_TYPES:
            return best_type
    except Exception:                                   # noqa: BLE001
        return None
    return None


# ------------------------------------------------------------------------------------ settings

def runtime_settings(keep_kraken_cached: bool = False, prewarm_last_db: Optional[str] = None,
                     config_path: Optional[str] = None, cfg: Optional[dict] = None) -> Tuple[bool, str]:
    """``(release_kraken_cache, prewarm_last_db)`` for a command: the command-line flags win, then the ``[runtime]``
    section of the config (``--config`` file over the shipped default), then the built-in default
    (release on, pre-warm off). Never raises."""
    release, prewarm = True, "off"
    try:
        if cfg is None:
            from .config import load_config
            cfg = load_config(config_path)
        sec = (cfg.get("runtime", {}) if isinstance(cfg, dict) else {}) or {}
        if isinstance(sec, dict):
            if isinstance(sec.get("release_kraken_cache"), bool):
                release = sec["release_kraken_cache"]
            value = sec.get("prewarm_last_db")
            if isinstance(value, bool):
                prewarm = "on" if value else "off"
            elif str(value).strip().lower() in PREWARM_MODES:
                prewarm = str(value).strip().lower()
    except Exception:                                   # noqa: BLE001 - a bad config never breaks the cache tweak
        pass
    if bool(keep_kraken_cached):
        release = False
    if prewarm_last_db in PREWARM_MODES:
        prewarm = prewarm_last_db
    return release, prewarm


# ------------------------------------------------------------------------------------ Kraken release

def kraken_db_files(db_dir: str, screener: str = "auto") -> List[str]:
    """The existing database files of a KrakenUniq / Kraken2 database folder."""
    names: Tuple[str, ...]
    if screener == "kraken2":
        names = KRAKEN2_DB_FILES
    elif screener == "krakenuniq":
        names = KRAKENUNIQ_DB_FILES
    else:
        names = KRAKENUNIQ_DB_FILES + KRAKEN2_DB_FILES
    found = []
    for name in names:
        path = os.path.join(str(db_dir), name)
        if os.path.isfile(path):
            found.append(path)
    return found


def fadvise_dontneed(path: str) -> bool:
    """Ask the kernel to drop the cached pages of *path*. True when the advice was given; never raises."""
    advise = getattr(os, "posix_fadvise", None)
    flag = getattr(os, "POSIX_FADV_DONTNEED", None)
    if advise is None or flag is None:
        return False
    try:
        fd = os.open(path, os.O_RDONLY)
    except OSError:
        return False
    try:
        advise(fd, 0, 0, flag)
        return True
    except (OSError, ValueError):
        return False
    finally:
        try:
            os.close(fd)
        except OSError:
            pass


def release_kraken_db(db_dir: Optional[str], screener: str = "auto", log: Optional[LogFn] = None,
                      runner: Optional[Callable[[Sequence[str]], str]] = None) -> bool:
    """Release the Kraken database pages from the page cache once screening is finished.

    Logs one line. Returns True when advice was given for at least one file. Never raises."""
    try:
        if not db_dir or not sys.platform.startswith("linux"):
            return False
        files = kraken_db_files(str(db_dir), screener)
        if not files:
            return False
        before = resident_bytes(files, runner)
        done = [fadvise_dontneed(p) for p in files]
        if not any(done):
            return False
        after = resident_bytes(files, runner) if before is not None else None
        if before is not None and after is not None:
            _say(log, "Released Kraken database pages from the page cache (%s GB resident before, %s after)"
                 % (_gb(before), _gb(after)))
        else:
            _say(log, "Released Kraken database pages from the page cache")
        return True
    except Exception:                                   # noqa: BLE001 - a cache tweak never fails a run
        return False


# ------------------------------------------------------------------------------------ LAST pre-warm

def last_db_files(prefix: str) -> List[str]:
    """Existing files of the LAST database at *prefix* (single-file layout) or, for a chunked layout, of every
    ``<name>*`` chunk next to it. Duplicates removed, order stable."""
    prefix = str(prefix)
    parent = os.path.dirname(os.path.abspath(prefix))
    name = os.path.basename(prefix)
    out: List[str] = []
    seen = set()

    def add(p: str) -> None:
        if p not in seen and os.path.isfile(p):
            seen.add(p)
            out.append(p)

    for suffix in LAST_DB_SUFFIXES:
        add(os.path.join(parent, name + suffix))
    if not out:
        try:
            entries = sorted(os.listdir(parent))
        except OSError:
            entries = []
        for entry in entries:
            if entry.startswith(name) and entry.endswith(LAST_DB_SUFFIXES):
                add(os.path.join(parent, entry))
    return out


def decide_prewarm(mode: str, files: Sequence[str], mounts_text: Optional[str] = None,
                   runner: Optional[Callable[[Sequence[str]], str]] = None) -> Tuple[bool, str]:
    """``(do_it, reason)`` for ``--prewarm-last-db`` *mode* (auto/on/off)."""
    mode = str(mode or "off").strip().lower()
    if mode in ("off", "false", "no", "0", ""):
        return False, "off"
    if not files:
        return False, "no LAST database files found"
    if mode in ("on", "true", "yes", "1"):
        return True, "on"
    if mode != "auto":
        return False, "unknown mode %r" % mode
    fs = network_fs_type(files[0], mounts_text)
    if not fs:
        return False, "auto: the database is not on a network file system"
    size = file_bytes(files)
    res = resident_bytes(files, runner)
    if res is not None and size > 0 and res >= PREWARM_RESIDENT_FRACTION * size:
        return False, "auto: the database is already %.0f%% resident" % (100.0 * res / size)
    return True, "auto: the database is on a network file system (%s) and not resident" % fs


def prewarm_last_db(files: Sequence[str], log: Optional[LogFn] = None, stop: Optional[threading.Event] = None,
                    chunk: int = PREWARM_CHUNK, report_seconds: float = PREWARM_REPORT_SECONDS,
                    clock: Callable[[], float] = time.monotonic) -> int:
    """Read *files* once, sequentially, in *chunk*-byte reads (the data is discarded: the point is the page cache).

    Logs 'Pre-warming LAST database: N of M GB' at most every *report_seconds*. Stops early when *stop* is set.
    Never raises; returns the number of bytes read."""
    done = 0
    try:
        total = file_bytes(files)
        last = clock()
        for path in files:
            if stop is not None and stop.is_set():
                break
            try:
                fh = open(path, "rb", buffering=0)
            except OSError as exc:
                _say(log, "Warning: pre-warm skipped %s (%s)" % (path, exc))
                continue
            with fh:
                advise = getattr(os, "posix_fadvise", None)
                if advise is not None and hasattr(os, "POSIX_FADV_SEQUENTIAL"):
                    try:
                        advise(fh.fileno(), 0, 0, os.POSIX_FADV_SEQUENTIAL)
                    except (OSError, ValueError):
                        pass
                while True:
                    if stop is not None and stop.is_set():
                        break
                    try:
                        data = fh.read(chunk)
                    except OSError as exc:
                        _say(log, "Warning: pre-warm stopped reading %s (%s)" % (path, exc))
                        break
                    if not data:
                        break
                    done += len(data)
                    now = clock()
                    if now - last >= report_seconds:
                        last = now
                        _say(log, "Pre-warming LAST database: %s of %s GB" % (_gb(done), _gb(total)))
        if stop is None or not stop.is_set():
            _say(log, "Pre-warming LAST database: %s of %s GB (finished)" % (_gb(done), _gb(total)))
    except Exception as exc:                            # noqa: BLE001
        _say(log, "Warning: pre-warming the LAST database stopped (%s: %s)" % (type(exc).__name__, exc))
    return done


class PrewarmThread:
    """Background pre-warm of one LAST database; :meth:`stop` interrupts it cleanly. Never raises."""

    def __init__(self, files: Sequence[str], log: Optional[LogFn] = None, **kwargs) -> None:
        self.files = list(files)
        self.log = log
        self.kwargs = kwargs
        self.stop_event = threading.Event()
        self.bytes_read = 0
        self._thread: Optional[threading.Thread] = None

    def _run(self) -> None:
        self.bytes_read = prewarm_last_db(self.files, self.log, self.stop_event, **self.kwargs)

    def start(self) -> "PrewarmThread":
        try:
            self._thread = threading.Thread(target=self._run, name="fillet-prewarm-last-db", daemon=True)
            self._thread.start()
        except Exception as exc:                        # noqa: BLE001
            _say(self.log, "Warning: could not start the LAST database pre-warm (%s)" % exc)
        return self

    def stop(self, timeout: Optional[float] = 30.0) -> None:
        self.stop_event.set()
        self.join(timeout)

    def join(self, timeout: Optional[float] = None) -> None:
        if self._thread is not None:
            try:
                self._thread.join(timeout)
            except Exception:                           # noqa: BLE001
                pass


def start_prewarm(mode: str, prefix: Optional[str], log: Optional[LogFn] = None, **kwargs) -> Optional[PrewarmThread]:
    """Decide with :func:`decide_prewarm` and, when yes, start a background pre-warm of the LAST database at *prefix*.
    Returns the thread (call ``stop()`` to interrupt) or None. Never raises."""
    try:
        if not prefix or str(mode or "off").strip().lower() in ("off", "false", "no", "0", ""):
            return None
        files = last_db_files(str(prefix))
        go, reason = decide_prewarm(mode, files)
        if not go:
            if str(mode).strip().lower() == "auto":
                _say(log, "LAST database pre-warm skipped (%s)" % reason)
            return None
        _say(log, "Pre-warming LAST database in the background (%s GB, %s)" % (_gb(file_bytes(files)), reason))
        return PrewarmThread(files, log, **kwargs).start()
    except Exception as exc:                            # noqa: BLE001
        _say(log, "Warning: LAST database pre-warm not started (%s)" % exc)
        return None


# ------------------------------------------------------------------------------------ launch warnings

MEMORY_WARNING = ("The alignment database (%s GB) is larger than the memory currently available for caching (%s GB). "
                  "Alignment can be much slower when the database cannot stay in memory; consider --prewarm-last-db, "
                  "freeing memory, or local fast storage.")
NETWORK_COLD_WARNING = ("The alignment database (%s GB) is on a network file system (%s) and only %s GB of it is in memory. "
                        "The first alignment pass will read it over the network; consider --prewarm-last-db.")
NETWORK_WARNING = ("The alignment database (%s GB) is on a network file system (%s); consider --prewarm-last-db so it is "
                   "read into memory in one sequential pass before alignment.")


def alignment_db_warnings(prefix: Optional[str], *, available: Optional[int] = None, mounts_text: Optional[str] = None,
                          runner: Optional[Callable[[Sequence[str]], str]] = None,
                          margin: int = MEMORY_SAFETY_MARGIN_BYTES) -> List[Tuple[str, str]]:
    """``[(code, text), ...]`` for an existing LAST database at *prefix*: ``LAST_DB_MEMORY`` when it is larger than
    ``MemAvailable`` minus *margin*; ``LAST_DB_NETWORK_COLD`` when it is on a network file system and (per fincore,
    or unknown when fincore is missing) not resident. Never raises."""
    out: List[Tuple[str, str]] = []
    try:
        if not prefix or not sys.platform.startswith("linux"):
            return out
        files = last_db_files(str(prefix))
        size = file_bytes(files)
        if not files or size <= 0:
            return out
        avail = available if available is not None else memory_available_bytes()
        if avail is not None and size > max(0, avail - margin):
            out.append(("LAST_DB_MEMORY", MEMORY_WARNING % (_gb(size), _gb(max(0, avail - margin)))))
        fs = network_fs_type(files[0], mounts_text)
        if fs:
            res = resident_bytes(files, runner)
            if res is None:
                out.append(("LAST_DB_NETWORK_COLD", NETWORK_WARNING % (_gb(size), fs)))
            elif res < PREWARM_RESIDENT_FRACTION * size:
                out.append(("LAST_DB_NETWORK_COLD", NETWORK_COLD_WARNING % (_gb(size), fs, _gb(res))))
    except Exception:                                   # noqa: BLE001
        return out
    return out
