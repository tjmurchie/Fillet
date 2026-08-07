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
import json
import os
import platform
import socket
import threading
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Set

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
    # Which of the 3 (or 4, single-phase mode) top-level pipeline phases this
    # step belongs to (Phase C's condensed-phase grouping key). NOT one of
    # BenchMark's own CSV_COLUMNS -- encoded into the `notes` column instead
    # (see to_row()) so the full per-step CSV stays byte-for-byte schema-
    # compatible with BenchMark's own reporter.py rather than gaining a new,
    # non-portable column.
    phase_tag: str = ""

    def to_row(self) -> Dict[str, object]:
        notes = self.notes
        if self.phase_tag and not self.is_summary:
            notes = f"phase:{self.phase_tag}" + (f"; {notes}" if notes else "")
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
            "notes": notes,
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

    PID REUSE: `cum_*` is NOT simply "sum of the last-seen value per pid" --
    that formulation is NOT actually monotonic, because the OS can reuse a
    pid for an unrelated new process after the original one exits, and a
    naive per-pid overwrite would silently replace the old (larger)
    cpu_times()/io_counters() value with the new process's much smaller one,
    making the cumulative total visibly DECREASE. Detected here: cpu_times()
    only grows over a single process's own lifetime, so a same-pid value that
    goes DOWN between polls can only mean pid reuse -- the OLD value is
    folded into `_closed_*` (a separate, append-only accumulator) before the
    dict entry is overwritten with the new process's own value. The same
    fold-into-closed step also runs for any pid that simply disappears from
    a later `children()` call (already-exited, not reused yet) -- this both
    preserves its contribution AND bounds `_last_cpu`/`_last_io`'s memory
    growth over a multi-day, many-subprocess run instead of accumulating one
    dict entry per subprocess ever spawned.

    Peak/avg RSS and thread/process counts are genuinely point-in-time
    (not cumulative work), so those reset per step via reset_step_stats().

    KNOWN LIMITATION, not fully solved: a subprocess that spawns AND exits
    entirely between two polls (faster than `interval_s`) is never observed
    by `children(recursive=True)` at all, so its CPU/disk work is invisible
    -- the fold-into-closed mechanism above only protects a process that
    survived to be SEEN at least once, not one whose entire lifetime fits
    inside one polling gap.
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
        self._last_cpu: Dict[int, tuple] = {}       # pid -> (user, system) of the CURRENTLY live process at that pid
        self._last_io: Dict[int, tuple] = {}         # pid -> (read_bytes, write_bytes), same scope
        # Permanently-accumulated contribution of every pid that has exited
        # (or been reused) since tracking started -- never decreases, never pruned.
        self._closed_cpu_user_s = 0.0
        self._closed_cpu_system_s = 0.0
        self._closed_disk_read_b = 0
        self._closed_disk_write_b = 0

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
            seen_pids: Set[int] = set()
            for p in procs:
                try:
                    with p.oneshot():
                        cpu = p.cpu_times()
                        mem = p.memory_info()
                        nth = p.num_threads()
                except (psutil.NoSuchProcess, psutil.AccessDenied, psutil.ZombieProcess):
                    continue
                pid = p.pid
                seen_pids.add(pid)
                new_cpu = (cpu.user, cpu.system)
                prev_cpu = self._last_cpu.get(pid)
                if prev_cpu is not None and (new_cpu[0] < prev_cpu[0] or new_cpu[1] < prev_cpu[1]):
                    # A real process's own cpu_times() only grows over its lifetime --
                    # a same-pid value that went DOWN can only mean the OS reused this
                    # pid for a different process. Fold the old (now-gone) process's
                    # value into the permanent closed-accumulator before overwriting,
                    # so its already-recorded work is never un-counted.
                    self._closed_cpu_user_s += prev_cpu[0]
                    self._closed_cpu_system_s += prev_cpu[1]
                self._last_cpu[pid] = new_cpu
                total_rss += mem.rss
                n_threads += nth
                n_procs += 1
                try:
                    io = p.io_counters()
                    new_io = (io.read_bytes, io.write_bytes)
                    prev_io = self._last_io.get(pid)
                    if prev_io is not None and (new_io[0] < prev_io[0] or new_io[1] < prev_io[1]):
                        self._closed_disk_read_b += prev_io[0]
                        self._closed_disk_write_b += prev_io[1]
                    self._last_io[pid] = new_io
                except (psutil.NoSuchProcess, psutil.AccessDenied,
                        psutil.ZombieProcess, AttributeError):
                    pass  # io_counters() unavailable on some platforms/permissions

            # Any pid tracked last poll but absent this poll has genuinely
            # exited (not just reused-and-still-present) -- fold its final
            # value into closed and drop it, bounding dict growth over a
            # multi-day run with many short-lived subprocesses.
            for dead_pid in [pid for pid in self._last_cpu if pid not in seen_pids]:
                u, s = self._last_cpu.pop(dead_pid)
                self._closed_cpu_user_s += u
                self._closed_cpu_system_s += s
            for dead_pid in [pid for pid in self._last_io if pid not in seen_pids]:
                r, w = self._last_io.pop(dead_pid)
                self._closed_disk_read_b += r
                self._closed_disk_write_b += w

            self.cum_cpu_user_s = self._closed_cpu_user_s + sum(u for u, _ in self._last_cpu.values())
            self.cum_cpu_system_s = self._closed_cpu_system_s + sum(s for _, s in self._last_cpu.values())
            self.cum_disk_read_b = self._closed_disk_read_b + sum(r for r, _ in self._last_io.values())
            self.cum_disk_write_b = self._closed_disk_write_b + sum(w for _, w in self._last_io.values())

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
        self._step_phase_tag: str = ""
        self._step_start_wall: float = 0.0
        self._step_start_time_str: str = ""
        self._step_start_cum: tuple = (0.0, 0.0, 0, 0)

        self.hostname = socket.gethostname()
        self.cpu_model = _cpu_model()
        self.cpu_count_logical = psutil.cpu_count(logical=True) or 0
        self.cpu_count_physical = psutil.cpu_count(logical=False) or 0
        self.total_ram_gb = psutil.virtual_memory().total / 1e9
        self.run_date = time.strftime("%Y-%m-%d")

        # Phase C: run-context metadata (threads, sample count, per-sample
        # input size, ref_mode, DB size, ...) -- caller-supplied via
        # set_run_context(), purely descriptive, never affects tracking.
        self.run_context: Dict[str, object] = {}

    @property
    def run_id(self) -> str:
        return f"{self.session_name}_{self.run_date}"

    def start(self) -> None:
        """Begin background sampling. Call once before the first start_step()."""
        if self._sampler is not None:
            return
        self._sampler = _Sampler(os.getpid(), self.interval_s)
        self._sampler.start()

    def start_step(self, name: str, phase_tag: Optional[str] = None) -> None:
        """Begin a new named step, auto-closing any currently open step first
        (mirrors how Fillet's own phase/stage callbacks are boundary markers,
        not paired begin/end calls -- no separate 'end phase 1' event exists
        in batch.py/metagenome.py today).

        *phase_tag* is Phase C's condensed-phase grouping key (e.g. "Preprocess
        + Screen" for every fine-grained per-sample sub-step that belongs to
        that phase) -- defaults to *name* itself when omitted, so a step with
        no explicit phase is simply its own one-step phase.
        """
        if self._sampler is None:
            self.start()
        if self._step_name is not None:
            self.end_step()
        self._step_num += 1
        self._step_name = name
        self._step_phase_tag = phase_tag if phase_tag is not None else name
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
            phase_tag=self._step_phase_tag,
        )
        self.steps.append(record)
        self._step_name = None
        self._step_phase_tag = ""
        return record

    def stop(self) -> None:
        """Finalize any open step and stop the background sampler."""
        self.end_step()
        if self._sampler is not None:
            self._sampler.stop()

    def set_run_context(self, **kwargs: object) -> None:
        """Record descriptive run-context metadata (Phase C) -- e.g. threads,
        n_samples, ref_mode, per-sample input size, DB size. Purely
        informational, never affects tracking. Merges into any previously
        set context rather than replacing it wholesale."""
        self.run_context.update(kwargs)

    @staticmethod
    def _aggregate(step_num: int, step_name: str, records: List[StepRecord]) -> StepRecord:
        """Shared aggregation logic behind total_row()/condensed_phase_rows() --
        sums additive fields, maxes point-in-time fields, recomputes
        cpu_efficiency from the aggregated totals rather than averaging
        per-record efficiencies.

        avg_mem_mb is likewise recomputed as a WALL-TIME-WEIGHTED average
        (not a naive mean-of-per-step-means): a plain
        `sum(avg_mem_mb) / len(records)` would let a long, low-memory step
        and a short, high-memory step contribute equally, badly overstating
        the combined average whenever step durations vary widely (e.g. a
        30-minute low-memory preprocessing step averaged in with a 5-second
        high-memory sub-step)."""
        total_wall = sum(s.wall_time_s for s in records)
        total_cpu_user = sum(s.cpu_user_s for s in records)
        total_cpu_system = sum(s.cpu_system_s for s in records)
        total_cpu = total_cpu_user + total_cpu_system
        if total_wall > 0:
            avg_mem_mb = sum(s.avg_mem_mb * s.wall_time_s for s in records) / total_wall
        else:
            avg_mem_mb = sum(s.avg_mem_mb for s in records) / len(records)
        return StepRecord(
            step_num=step_num, step_name=step_name,
            start_time=records[0].start_time, end_time=records[-1].end_time,
            wall_time_s=total_wall, cpu_user_s=total_cpu_user, cpu_system_s=total_cpu_system,
            cpu_total_s=total_cpu,
            cpu_efficiency=(total_cpu / total_wall) if total_wall > 0 else 0.0,
            peak_mem_mb=max(s.peak_mem_mb for s in records),
            avg_mem_mb=avg_mem_mb,
            max_threads=max(s.max_threads for s in records),
            peak_processes=max(s.peak_processes for s in records),
            disk_read_mb=sum(s.disk_read_mb for s in records),
            disk_write_mb=sum(s.disk_write_mb for s in records),
        )

    def total_row(self) -> Optional[StepRecord]:
        """The BenchMark-convention TOTAL summary row (step_num=0), or None
        if no steps were ever recorded."""
        if not self.steps:
            return None
        row = self._aggregate(0, "TOTAL", self.steps)
        row.is_summary = True
        return row

    def condensed_phase_rows(self) -> List[StepRecord]:
        """Phase C: merge every fine-grained step back into its top-level
        phase (grouped by phase_tag, in first-seen order) -- recovers a
        meaningful "how long did Preprocess+Screen actually take" number even
        though Phase B's per-sample/per-substage steps individually only cover
        a slice of that phase each. [] if no steps were ever recorded."""
        if not self.steps:
            return []
        order: List[str] = []
        groups: Dict[str, List[StepRecord]] = {}
        for s in self.steps:
            tag = s.phase_tag or s.step_name
            if tag not in groups:
                order.append(tag)
                groups[tag] = []
            groups[tag].append(s)
        return [
            self._aggregate(i, tag, groups[tag])
            for i, tag in enumerate(order, start=1)
        ]

    def _write_rows_csv(self, path: str | Path, rows: List[StepRecord]) -> None:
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
        with open(path, "w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=CSV_COLUMNS)
            writer.writeheader()
            for row in rows:
                writer.writerow({**run_context, **row.to_row()})

    def write_csv(self, path: str | Path) -> None:
        """Write the full per-step CSV + TOTAL row, BenchMark-schema-compatible."""
        rows = list(self.steps)
        total = self.total_row()
        if total is not None:
            rows.append(total)
        self._write_rows_csv(path, rows)

    def write_summary_csv(self, path: str | Path) -> None:
        """Phase C: write the condensed 3(-4)-phase CSV + grand total, same
        BenchMark-compatible schema as write_csv() -- just pre-aggregated."""
        rows = self.condensed_phase_rows()
        total = self.total_row()
        if total is not None:
            rows.append(total)
        self._write_rows_csv(path, rows)

    def write_context_json(self, path: str | Path) -> None:
        """Phase C: write host spec + caller-supplied run-context metadata
        (set_run_context()) as JSON, for run-to-run comparability/ETA
        planning -- separate from the CSVs since this is fixed-per-run
        metadata, not a per-step measurement."""
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "run_id": self.run_id, "session_name": self.session_name,
            "tool_name": self.tool_name, "dataset": self.dataset,
            "run_date": self.run_date, "hostname": self.hostname,
            "cpu_model": self.cpu_model,
            "cpu_count_logical": self.cpu_count_logical,
            "cpu_count_physical": self.cpu_count_physical,
            "total_ram_gb": round(self.total_ram_gb, 2),
            **self.run_context,
        }
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, indent=2, default=str)

    def terminal_summary(self) -> str:
        """Phase C: printed condensed-phase-breakdown + grand-total summary
        block for the pipeline's end-of-run terminal output."""
        phases = self.condensed_phase_rows()
        total = self.total_row()
        if total is None:
            return "  (no --benchmark steps recorded)"
        lines = ["  Benchmark summary:"]
        for p in phases:
            lines.append(
                f"    {p.step_name:<40s} {p.wall_time_s:>8.1f}s wall  "
                f"{p.cpu_total_s:>8.1f}s CPU  peak {p.peak_mem_mb:>8.0f} MB"
            )
        lines.append(
            f"    {'TOTAL':<40s} {total.wall_time_s:>8.1f}s wall  "
            f"{total.cpu_total_s:>8.1f}s CPU  peak {total.peak_mem_mb:>8.0f} MB"
        )
        return "\n".join(lines)


def finalize_benchmark_tracker(tracker: Optional["ResourceTracker"], outdir: Path,
                                benchmark_output: Optional[str | Path],
                                verbose: bool) -> Dict[str, Optional[str]]:
    """Stop *tracker* and write its CSV/summary/context/plot outputs.

    Shared by every --benchmark-enabled command (`fillet batch`, `fillet
    classify`, `fillet metagenome`). Must be called from EVERY exit path of
    the caller -- normal completion and every early-exit/exception escape
    point alike, not just the bottom of the function. A caller with several
    internal raise sites (validation errors, per-item failure re-raises)
    needs a call before each one; a caller with a single call into a deeper
    pipeline function can instead wrap that call in try/finally.

    A no-op (returns all-None) when *tracker* is None (--benchmark wasn't
    requested). Never raises -- a benchmark-writing failure must never mask
    or replace whatever real exception the caller is already propagating.
    """
    if tracker is None:
        return {"benchmark_csv": None, "benchmark_summary_csv": None, "benchmark_context_json": None}
    try:
        tracker.stop()
        # Local import (not top-level): metagenome.py has its own lazy import of
        # this module elsewhere, so keep this one lazy too rather than risk a
        # future circular import if that ever becomes a top-level import.
        from .metagenome import _DIR_BENCHMARKS
        if benchmark_output:
            _bench_base = Path(benchmark_output)
        else:
            _bench_dir = outdir / _DIR_BENCHMARKS
            _bench_dir.mkdir(parents=True, exist_ok=True)
            _bench_base = _bench_dir / "benchmark.csv"
        csv_path = _bench_base
        summary_path = _bench_base.with_name(_bench_base.stem + "_summary.csv")
        context_path = _bench_base.with_name(_bench_base.stem + "_context.json")
        tracker.write_csv(csv_path)
        tracker.write_summary_csv(summary_path)
        tracker.write_context_json(context_path)
        if verbose:
            print(f"  Benchmark CSV: {csv_path}")
            print(f"  Benchmark summary CSV: {summary_path}")
            print(f"  Benchmark context: {context_path}")
            print(tracker.terminal_summary())

        # Phase D: auto-generated "run at a glance" dashboard plot. A plotting
        # failure must never turn an otherwise-successful --benchmark run into
        # a failed one -- same convention as --no-damage-plots' own call site.
        try:
            from .benchmark_plots import generate_benchmark_plots
            _bench_plots = generate_benchmark_plots(tracker, _bench_base.parent, prefix="benchmark")
            if verbose:
                for _fmt, _path in _bench_plots.items():
                    print(f"  Benchmark plot ({_fmt}): {_path}")
        except Exception as _plot_exc:
            if verbose:
                print(f"  Benchmark plot generation failed (non-fatal): {_plot_exc}")

        return {
            "benchmark_csv": str(csv_path),
            "benchmark_summary_csv": str(summary_path),
            "benchmark_context_json": str(context_path),
        }
    except Exception as _bench_exc:
        if verbose:
            print(f"  Benchmark output writing failed (non-fatal): {_bench_exc}")
        return {"benchmark_csv": None, "benchmark_summary_csv": None, "benchmark_context_json": None}
