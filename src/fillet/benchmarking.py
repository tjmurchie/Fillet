"""Benchmark Mode -- in-process CPU/RAM/I/O/wall-time tracking per pipeline
step, wired into ``fillet batch``/``metagenome``/``bmet``/``batch-metagenome``
via ``--benchmark``.

Unlike the external ``~/software/BenchMark`` tool (which must externally
re-discover a ``screen`` session's process tree via ``psutil`` polling from a
separate process), Fillet's own pipeline IS the parent of every subprocess it
spawns (lastal, blastdbcmd, krakenuniq, fastp) -- so tracking from INSIDE the
same process via ``psutil.Process(os.getpid()).children(recursive=True)``
needs no daemon, no PID re-discovery, no ``screen`` session at all.

CSV output is deliberately schema-compatible with BenchMark's own CSV (see
``CSV_COLUMNS`` -- verbatim column names/order from BenchMark's
``reporter.py``), so a Fillet self-reported benchmark run can drop straight
into ``BenchMark merge``/its R plotting script for cross-tool comparison
(the paper's planned Euka/Soibean/metaJam comparison).

No Qt dependency -- pure python/psutil, fully testable without a display.
"""
from __future__ import annotations

import csv
import os
import platform
import socket
import threading
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

import psutil

# Verbatim column names/order from BenchMark's reporter.py::CSV_COLUMNS --
# do not reorder or rename without re-checking BenchMark's own R plotting
# script (benchmark_plots.R), which reads columns by name, not position.
CSV_COLUMNS = [
    "run_id", "session_name", "tool_name", "dataset", "run_date", "hostname",
    "cpu_model", "cpu_count_logical", "cpu_count_physical", "total_ram_gb",
    "step_num", "step_name", "start_time", "end_time", "wall_time_s",
    "cpu_user_s", "cpu_system_s", "cpu_total_s", "cpu_efficiency",
    "peak_mem_mb", "avg_mem_mb", "max_threads", "peak_processes",
    "disk_read_mb", "disk_write_mb", "is_summary", "notes",
]


@dataclass
class StepRecord:
    step_num: int
    step_name: str
    start_time: str
    end_time: str
    wall_time_s: float
    cpu_user_s: float
    cpu_system_s: float
    cpu_total_s: float
    cpu_efficiency: float
    peak_mem_mb: float
    avg_mem_mb: float
    max_threads: int
    peak_processes: int
    disk_read_mb: float
    disk_write_mb: float
    is_summary: bool = False
    notes: str = ""

    def to_row(self) -> Dict[str, object]:
        return {
            "step_num": self.step_num, "step_name": self.step_name,
            "start_time": self.start_time, "end_time": self.end_time,
            "wall_time_s": round(self.wall_time_s, 3),
            "cpu_user_s": round(self.cpu_user_s, 3),
            "cpu_system_s": round(self.cpu_system_s, 3),
            "cpu_total_s": round(self.cpu_total_s, 3),
            "cpu_efficiency": round(self.cpu_efficiency, 3),
            "peak_mem_mb": round(self.peak_mem_mb, 2),
            "avg_mem_mb": round(self.avg_mem_mb, 2),
            "max_threads": self.max_threads,
            "peak_processes": self.peak_processes,
            "disk_read_mb": round(self.disk_read_mb, 3),
            "disk_write_mb": round(self.disk_write_mb, 3),
            "is_summary": self.is_summary,
            "notes": self.notes,
        }


def _now_iso() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S")


def _cpu_model() -> str:
    """Best-effort CPU model string -- never raises, falls back to
    platform.processor() (often empty on Linux) then a generic label."""
    try:
        cpuinfo = Path("/proc/cpuinfo")
        if cpuinfo.exists():
            for line in cpuinfo.read_text(errors="replace").splitlines():
                if line.lower().startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or "unknown"


class _Sampler:
    """Background 1Hz-default poller of the tracked process tree.

    Maintains a MONOTONIC cumulative CPU-seconds / disk-byte counter across
    the tracker's entire lifetime (never reset) -- a step's own cpu/disk
    deltas are computed as (cumulative-at-end-of-step) minus
    (cumulative-at-start-of-step). This sidesteps the "a subprocess already
    exited before end_step()" problem: once a pid's cpu_times/io_counters are
    folded into the running cumulative total, losing that pid from a later
    children() call can't un-count the work it already did.

    Peak/avg RSS and thread/process counts are genuinely point-in-time
    (not cumulative work), so those reset per step via reset_step_stats().
    """

    def __init__(self, root_pid: int, interval_s: float) -> None:
        self._root_pid = root_pid
        self._interval_s = interval_s
        self._lock = threading.Lock()
        self._stop_evt = threading.Event()
        self._thread: Optional[threading.Thread] = None

        self.cum_cpu_user_s = 0.0
        self.cum_cpu_system_s = 0.0
        self.cum_disk_read_b = 0
        self.cum_disk_write_b = 0
        self._last_cpu: Dict[int, tuple] = {}       # pid -> (user, system) last seen
        self._last_io: Dict[int, tuple] = {}         # pid -> (read_bytes, write_bytes) last seen

        self.step_peak_rss_b = 0
        self.step_rss_sum_b = 0
        self.step_rss_n = 0
        self.step_max_threads = 0
        self.step_peak_processes = 0

        self._poll_once()  # seed baseline immediately, don't wait a full interval

    def reset_step_stats(self) -> None:
        with self._lock:
            self.step_peak_rss_b = 0
            self.step_rss_sum_b = 0
            self.step_rss_n = 0
            self.step_max_threads = 0
            self.step_peak_processes = 0

    def snapshot_cumulative(self) -> tuple:
        with self._lock:
            return (self.cum_cpu_user_s, self.cum_cpu_system_s,
                     self.cum_disk_read_b, self.cum_disk_write_b)

    def snapshot_step_stats(self) -> tuple:
        with self._lock:
            avg_rss_b = (self.step_rss_sum_b / self.step_rss_n) if self.step_rss_n else 0.0
            return (self.step_peak_rss_b, avg_rss_b, self.step_max_threads,
                     self.step_peak_processes)

    def _poll_once(self) -> None:
        try:
            root = psutil.Process(self._root_pid)
        except psutil.NoSuchProcess:
            return
        procs = [root]
        try:
            procs.extend(root.children(recursive=True))
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass

        total_rss = 0
        n_threads = 0
        n_procs = 0
        with self._lock:
            for p in procs:
                try:
                    with p.oneshot():
                        cpu = p.cpu_times()
                        mem = p.memory_info()
                        nth = p.num_threads()
                except (psutil.NoSuchProcess, psutil.AccessDenied, psutil.ZombieProcess):
                    continue
                pid = p.pid
                self._last_cpu[pid] = (cpu.user, cpu.system)
                total_rss += mem.rss
                n_threads += nth
                n_procs += 1
                try:
                    io = p.io_counters()
                    self._last_io[pid] = (io.read_bytes, io.write_bytes)
                except (psutil.NoSuchProcess, psutil.AccessDenied,
                        psutil.ZombieProcess, AttributeError):
                    pass  # io_counters() unavailable on some platforms/permissions

            self.cum_cpu_user_s = sum(u for u, _ in self._last_cpu.values())
            self.cum_cpu_system_s = sum(s for _, s in self._last_cpu.values())
            self.cum_disk_read_b = sum(r for r, _ in self._last_io.values())
            self.cum_disk_write_b = sum(w for _, w in self._last_io.values())

            self.step_peak_rss_b = max(self.step_peak_rss_b, total_rss)
            self.step_rss_sum_b += total_rss
            self.step_rss_n += 1
            self.step_max_threads = max(self.step_max_threads, n_threads)
            self.step_peak_processes = max(self.step_peak_processes, n_procs)

    def start(self) -> None:
        if self._thread is not None:
            return
        self._thread = threading.Thread(target=self._run, daemon=True)
        self._thread.start()

    def _run(self) -> None:
        while not self._stop_evt.wait(self._interval_s):
            self._poll_once()

    def stop(self) -> None:
        self._stop_evt.set()
        if self._thread is not None:
            self._thread.join(timeout=self._interval_s * 2)


class ResourceTracker:
    """Tracks wall time / CPU / RAM / disk I/O per named pipeline step for
    the current process + all its descendants, writing a BenchMark-schema-
    compatible CSV. Opt-in only (``--benchmark``); zero overhead when unused
    since nothing instantiates this class otherwise.
    """

    def __init__(self, session_name: str, tool_name: str = "fillet",
                 dataset: str = "", interval_s: float = 1.0) -> None:
        self.session_name = session_name
        self.tool_name = tool_name
        self.dataset = dataset
        self.interval_s = interval_s
        self.steps: List[StepRecord] = []
        self._sampler: Optional[_Sampler] = None
        self._step_num = 0
        self._step_name: Optional[str] = None
        self._step_start_wall: float = 0.0
        self._step_start_time_str: str = ""
        self._step_start_cum: tuple = (0.0, 0.0, 0, 0)

        self.hostname = socket.gethostname()
        self.cpu_model = _cpu_model()
        self.cpu_count_logical = psutil.cpu_count(logical=True) or 0
        self.cpu_count_physical = psutil.cpu_count(logical=False) or 0
        self.total_ram_gb = psutil.virtual_memory().total / 1e9
        self.run_date = time.strftime("%Y-%m-%d")

    @property
    def run_id(self) -> str:
        return f"{self.session_name}_{self.run_date}"

    def start(self) -> None:
        """Begin background sampling. Call once before the first start_step()."""
        if self._sampler is not None:
            return
        self._sampler = _Sampler(os.getpid(), self.interval_s)
        self._sampler.start()

    def start_step(self, name: str) -> None:
        """Begin a new named step, auto-closing any currently open step first
        (mirrors how Fillet's own phase/stage callbacks are boundary markers,
        not paired begin/end calls -- no separate 'end phase 1' event exists
        in batch.py/metagenome.py today)."""
        if self._sampler is None:
            self.start()
        if self._step_name is not None:
            self.end_step()
        self._step_num += 1
        self._step_name = name
        self._step_start_wall = time.monotonic()
        self._step_start_time_str = _now_iso()
        self._step_start_cum = self._sampler.snapshot_cumulative()
        self._sampler.reset_step_stats()

    def end_step(self) -> Optional[StepRecord]:
        """Close the currently open step (if any) and record it. Returns the
        finished StepRecord, or None if no step was open."""
        if self._step_name is None or self._sampler is None:
            return None
        wall_time_s = time.monotonic() - self._step_start_wall
        end_cum = self._sampler.snapshot_cumulative()
        cpu_user_s = end_cum[0] - self._step_start_cum[0]
        cpu_system_s = end_cum[1] - self._step_start_cum[1]
        disk_read_mb = (end_cum[2] - self._step_start_cum[2]) / 1e6
        disk_write_mb = (end_cum[3] - self._step_start_cum[3]) / 1e6
        cpu_total_s = cpu_user_s + cpu_system_s
        cpu_efficiency = (cpu_total_s / wall_time_s) if wall_time_s > 0 else 0.0
        peak_rss_b, avg_rss_b, max_threads, peak_processes = self._sampler.snapshot_step_stats()

        record = StepRecord(
            step_num=self._step_num, step_name=self._step_name,
            start_time=self._step_start_time_str, end_time=_now_iso(),
            wall_time_s=wall_time_s, cpu_user_s=cpu_user_s, cpu_system_s=cpu_system_s,
            cpu_total_s=cpu_total_s, cpu_efficiency=cpu_efficiency,
            peak_mem_mb=peak_rss_b / 1e6, avg_mem_mb=avg_rss_b / 1e6,
            max_threads=max_threads, peak_processes=peak_processes,
            disk_read_mb=max(0.0, disk_read_mb), disk_write_mb=max(0.0, disk_write_mb),
        )
        self.steps.append(record)
        self._step_name = None
        return record

    def stop(self) -> None:
        """Finalize any open step and stop the background sampler."""
        self.end_step()
        if self._sampler is not None:
            self._sampler.stop()

    def total_row(self) -> Optional[StepRecord]:
        """The BenchMark-convention TOTAL summary row (step_num=0), or None
        if no steps were ever recorded."""
        if not self.steps:
            return None
        total_wall = sum(s.wall_time_s for s in self.steps)
        total_cpu_user = sum(s.cpu_user_s for s in self.steps)
        total_cpu_system = sum(s.cpu_system_s for s in self.steps)
        total_cpu = total_cpu_user + total_cpu_system
        return StepRecord(
            step_num=0, step_name="TOTAL",
            start_time=self.steps[0].start_time, end_time=self.steps[-1].end_time,
            wall_time_s=total_wall, cpu_user_s=total_cpu_user, cpu_system_s=total_cpu_system,
            cpu_total_s=total_cpu,
            cpu_efficiency=(total_cpu / total_wall) if total_wall > 0 else 0.0,
            peak_mem_mb=max(s.peak_mem_mb for s in self.steps),
            avg_mem_mb=(sum(s.avg_mem_mb for s in self.steps) / len(self.steps)),
            max_threads=max(s.max_threads for s in self.steps),
            peak_processes=max(s.peak_processes for s in self.steps),
            disk_read_mb=sum(s.disk_read_mb for s in self.steps),
            disk_write_mb=sum(s.disk_write_mb for s in self.steps),
            is_summary=True,
        )

    def write_csv(self, path: str | Path) -> None:
        """Write the full per-step CSV + TOTAL row, BenchMark-schema-compatible."""
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        run_context = {
            "run_id": self.run_id, "session_name": self.session_name,
            "tool_name": self.tool_name, "dataset": self.dataset,
            "run_date": self.run_date, "hostname": self.hostname,
            "cpu_model": self.cpu_model,
            "cpu_count_logical": self.cpu_count_logical,
            "cpu_count_physical": self.cpu_count_physical,
            "total_ram_gb": round(self.total_ram_gb, 2),
        }
        rows = [s.to_row() for s in self.steps]
        total = self.total_row()
        if total is not None:
            rows.append(total.to_row())
        with open(path, "w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=CSV_COLUMNS)
            writer.writeheader()
            for row in rows:
                writer.writerow({**run_context, **row})
