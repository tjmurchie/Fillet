"""
Live batch TUI — FlyGuide-style sticky footer with scrolling sample output.

Architecture
------------
- A sticky footer (rendered via ANSI cursor-up on TTY) stays at the bottom of
  the terminal showing global/phase progress, RAM, CPU, ETA, active sample, and
  recent completions.
- The footer is drawn ONLY between samples (when no subprocess output is
  streaming).  Before each sample starts, the footer is erased; after each
  sample finishes, it is redrawn.  A background thread keeps it live while
  the pipeline is idle (e.g. during the batch-level lastdb build).
- Non-TTY fallback (piped / tee / nohup): periodic one-line status prints
  instead of cursor-up redraws.  The display degrades gracefully for log files.
- Scales to 200+ samples: the footer is a fixed height regardless of batch
  size — only the most recent 5 completions are shown.

Usage in batch.py
-----------------
    display = LiveBatchDisplay(n_samples, verbose=verbose)
    display.start()
    ...
    display.set_phase(1, 2, "Preprocess + screen",
                      "Removing adapters, deduplicating reads, and running "
                      "KrakenUniq to identify candidate taxa in each sample.")
    for idx, sample in enumerate(samples, 1):
        display.sample_starting(idx, sample["library_id"])
        # ... run pipeline ...
        display.sample_done(lib_id, elapsed, reads=0, taxids=N)
    ...
    display.stop()
"""
from __future__ import annotations

import os
import sys
import threading
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

_RECENT_MAX = 5       # recent completions shown in footer
_BURNIN = 2           # samples required before ETA is shown
_REFRESH_SEC = 2.0    # TTY footer redraw interval (between samples only)
_FALLBACK_SEC = 120.0 # non-TTY status print interval


# ---------------------------------------------------------------------------
# Module-level TUI helpers (also imported by batch.py)
# ---------------------------------------------------------------------------

def _tui_width() -> int:
    try:
        return max(os.get_terminal_size().columns, 72)
    except OSError:
        return 100


def _fmt_elapsed(seconds: float) -> str:
    s = int(seconds)
    h, rem = divmod(s, 3600)
    m, sec = divmod(rem, 60)
    if h > 0:
        return f"{h}h {m:02d}m {sec:02d}s"
    if m > 0:
        return f"{m}m {sec:02d}s"
    return f"{sec}s"


def _mini_bar(done: int, total: int, width: int = 24) -> str:
    if total <= 0:
        return "░" * width + "   ---"
    frac = min(1.0, done / total)
    filled = int(frac * width)
    pct = f"{frac * 100:4.0f}%"
    return "█" * filled + "░" * (width - filled) + "  " + pct


def _ram_str() -> str:
    try:
        import psutil
        vm = psutil.virtual_memory()
        return f"RAM {vm.used / 1e9:.1f}/{vm.total / 1e9:.0f} GB ({vm.percent:.0f}%)"
    except Exception:
        return ""


def _cpu_str() -> str:
    try:
        import psutil
        return f"CPU {psutil.cpu_percent(interval=None):.0f}%"
    except Exception:
        return ""


def _eta_str(elapsed: float, done: int, total: int, times: List[float]) -> str:
    if done <= 0 or total <= done:
        return ""
    if len(times) < _BURNIN:
        return "ETA: warming up..."
    avg = sum(times) / len(times)
    return f"ETA: ~{_fmt_elapsed(avg * (total - done))}"


# ---------------------------------------------------------------------------
# Static display helpers (printed once, not part of the live footer)
# ---------------------------------------------------------------------------

def print_batch_header(
    samples: List[Dict[str, Any]],
    metadata_path: Any,
    outdir: Any,
    nodes_path: Any,
    blast_db_dir: Any,
    kraken_db: Any,
    regional_taxa: Any,
    fossil_table: Any,
    config: Any,
    uniqueness_index: Any,
    no_uniweight: bool,
    threads: int,
    resume: bool,
    use_shared_db: bool,
    n_complete: int,
    n_screened: int,
    last_train_file: Any = None,
) -> None:
    from . import __version__
    w = _tui_width()
    sep_d = "═" * w
    sep_l = "─" * w

    def _kv(k: str, v: Any) -> None:
        v_str = str(v) if v else "—"
        print(f"  {k:<18}  {v_str}")

    print()
    print(sep_d)
    print(f"  Fillet Batch Metagenomics Pipeline  v{__version__}")
    print(sep_d)

    print()
    print("  Inputs & outputs")
    print("  " + sep_l[2:])
    _kv("Metadata", metadata_path)
    _kv("Output dir", outdir)
    _kv("Taxonomy", nodes_path)
    _kv("BLAST DB dir", blast_db_dir)
    _kv("Kraken DB", kraken_db)
    if last_train_file:
        _kv("LAST train file", last_train_file)
    if regional_taxa:
        _kv("Plausibility", regional_taxa)
    if fossil_table:
        _kv("Fossil table", fossil_table)
    if config:
        _kv("Config TOML", config)
    if no_uniweight:
        _kv("UniWeight", "disabled (--no-uniweight)")
    elif uniqueness_index:
        _kv("UniWeight", uniqueness_index)
    else:
        _kv("UniWeight", "auto-discover from BLAST DB dir")

    print()
    print("  Pipeline settings")
    print("  " + sep_l[2:])
    n_samples = len(samples)
    n_pending = n_samples - n_complete - n_screened
    _kv("Libraries", f"{n_samples}  ({n_complete} complete, {n_screened} screened, {n_pending} pending)")
    _kv("DB mode", "shared — one LAST DB for all samples" if use_shared_db else "per-library")
    _kv("Threads", threads)
    _kv("Resume", "yes" if resume else "no — full fresh run")

    try:
        import psutil
        vm = psutil.virtual_memory()
        cpu_count = psutil.cpu_count(logical=True)
        sys_line = (f"{cpu_count} logical CPUs  ·  {vm.total / 1e9:.0f} GB RAM total"
                    f"  ·  {vm.available / 1e9:.1f} GB available")
    except Exception:
        sys_line = ""
    if sys_line:
        print()
        print("  System")
        print("  " + sep_l[2:])
        _kv("Resources", sys_line)

    print()
    print("  Samples")
    print("  " + sep_l[2:])
    id_w = max((len(s["library_id"]) for s in samples), default=10)
    for i, s in enumerate(samples, 1):
        lib_id = s["library_id"]
        meta_parts = []
        if s.get("site_name"):
            meta_parts.append(s["site_name"])
        if s.get("site_country"):
            meta_parts.append(s["site_country"])
        if s.get("age_years_bp"):
            meta_parts.append(f"{s['age_years_bp']:,} BP")
        if s.get("sample_type"):
            meta_parts.append(s["sample_type"])
        meta_str = "  [" + ", ".join(meta_parts) + "]" if meta_parts else ""
        print(f"  {i:>{len(str(n_samples))}}.  {lib_id:<{id_w}}{meta_str}")

    print()
    print(sep_d)
    print(flush=True)


def print_phase_header(n: int, total: int, label: str, n_samples: int,
                       description: str = "") -> None:
    w = _tui_width()
    sep = "─" * w
    phase_str = f"Phase {n} of {total}  ──  {label}  ({n_samples} sample{'s' if n_samples != 1 else ''})"
    print()
    print(sep)
    print(f"  {phase_str}")
    print(sep)
    if description:
        # Word-wrap the description to terminal width
        words = description.split()
        line = "  "
        for word in words:
            if len(line) + len(word) + 1 > w - 2:
                print(line)
                line = "  " + word
            else:
                line += (" " if len(line) > 2 else "") + word
        if line.strip():
            print(line)
    print(flush=True)


def print_lca_settings(config_path: Optional[str],
                       last_train_file: Any,
                       uniqueness_index: Any,
                       no_uniweight: bool,
                       blast_db_dir: Any = None) -> None:
    """Print a summary of key RELIC-LCA settings before Phase 2 classification."""
    from .config import load_config
    cfg = load_config(config_path) if config_path else {}
    summary_cfg = cfg.get("summary", {})

    w = _tui_width()
    sep = "─" * w

    def _setting(label: str, value: Any, default: Any = None,
                 note: str = "") -> None:
        val_str = str(value)
        flag = ""
        if default is not None and value != default:
            flag = "  ◀ non-default"
        note_str = f"  ({note})" if note else ""
        print(f"  {label:<40}  {val_str}{flag}{note_str}")

    print()
    print(sep)
    print("  RELIC-LCA classification settings")
    print(sep)

    # UniWeight
    if no_uniweight:
        _setting("UniWeight", "disabled")
    else:
        uq_path = uniqueness_index
        if not uq_path and blast_db_dir:
            candidate = Path(str(blast_db_dir)) / "nt_accession_index.tsv.gz"
            if candidate.exists():
                uq_path = str(candidate)
        _setting("UniWeight", str(uq_path) if uq_path else "auto-discover from BLAST DB dir")

    # LAST training file
    if last_train_file:
        _setting("LAST train file", last_train_file)

    # Key filter thresholds — show value + flag if non-default
    win_prm = float(summary_cfg.get("windows_rank_promote_threshold", 0.0))
    _setting("windows_rank_promote_threshold", win_prm, default=0.0,
             note="promotes taxa with mean_windows<threshold to ancestor")

    max_stk = float(summary_cfg.get("max_stack_concentration_filter", 1.01))
    if max_stk < 1.0:
        _setting("max_stack_concentration_filter", max_stk, default=1.01)

    max_stk_euk = float(summary_cfg.get("max_stack_concentration_filter_eukaryotes", 0.93))
    _setting("max_stack_concentration_filter_eukaryotes", max_stk_euk, default=0.93)

    min_dr = int(summary_cfg.get("min_direct_reads_for_output", 5))
    _setting("min_direct_reads_for_output", min_dr, default=5)

    min_win = float(summary_cfg.get("min_mean_windows_per_ref", 0.0))
    if min_win > 0:
        _setting("min_mean_windows_per_ref", min_win, default=0.0)

    ses_thresh = float(summary_cfg.get("ses_combined_filter", 0.0))
    ses_win = float(summary_cfg.get("ses_combined_max_windows_per_ref", 5.0))
    if ses_thresh > 0:
        _setting("ses_combined_filter", ses_thresh, default=0.0,
                 note=f"+ ses_combined_max_windows={ses_win}")

    min_comp = float(summary_cfg.get("min_composite_authenticity", 0.0))
    if min_comp > 0:
        _setting("min_composite_authenticity", min_comp, default=0.0)

    suppress_unc = bool(summary_cfg.get("suppress_unclassified_nodes", False))
    _setting("suppress_unclassified_nodes", suppress_unc, default=False)

    print(sep, flush=True)


# ---------------------------------------------------------------------------
# LiveBatchDisplay — sticky footer with background refresh
# ---------------------------------------------------------------------------

class LiveBatchDisplay:
    """
    FlyGuide-style live display for fillet batch runs.

    Call sample_starting() before each sample starts (erases the footer).
    Call sample_done() / sample_failed() after each sample (redraws footer).
    A background thread redraws the footer when no sample is running (idle
    periods: between-sample, during lastdb build, etc.).

    On non-TTY stdout (piped / tee): degrades to periodic one-line status
    prints — no ANSI codes, no cursor movement, clean log files.
    """

    def __init__(self, n_samples: int, verbose: bool = True):
        self._n_samples = n_samples
        self._verbose = verbose
        self._is_tty = verbose and sys.stdout.isatty()

        # Phase state
        self._phase_n = 0
        self._phase_total = 2
        self._phase_label = ""
        self._phase_n_samples = n_samples
        self._phase_done = 0
        self._phase_start = time.time()
        self._phase_times: List[float] = []

        # Global state
        self._global_start = time.time()

        # Active sample
        self._active_lib_id: Optional[str] = None
        self._active_stage: str = ""
        self._active_t0: float = 0.0
        self._sample_running: bool = False

        # Recent completions: (lib_id, right_label)
        self._recent: List[Tuple[str, str]] = []

        # TTY footer tracking
        self._footer_lines: int = 0

        # Threading
        self._lock = threading.Lock()
        self._stop_event = threading.Event()
        self._thread: Optional[threading.Thread] = None
        self._last_fallback: float = 0.0

    # ── Lifecycle ─────────────────────────────────────────────────────────────

    def start(self) -> None:
        if not self._verbose:
            return
        if self._is_tty:
            self._thread = threading.Thread(target=self._bg_thread, daemon=True)
            self._thread.start()

    def stop(self) -> None:
        self._stop_event.set()
        if self._thread:
            self._thread.join(timeout=3)
        if self._verbose:
            with self._lock:
                self._erase_footer()
                self._draw_footer(final=True)

    # ── Phase / sample events ─────────────────────────────────────────────────

    def set_phase(self, n: int, total: int, label: str,
                  n_samples: Optional[int] = None) -> None:
        with self._lock:
            self._phase_n = n
            self._phase_total = total
            self._phase_label = label
            self._phase_n_samples = n_samples if n_samples is not None else self._n_samples
            self._phase_done = 0
            self._phase_start = time.time()
            self._phase_times = []
            self._recent = []
            if self._is_tty:
                self._erase_footer()
                self._draw_footer()

    def sample_starting(self, idx: int, lib_id: str) -> None:
        """Call immediately before starting a sample — erases footer."""
        with self._lock:
            self._active_lib_id = lib_id
            self._active_stage = "starting"
            self._active_t0 = time.time()
            self._sample_running = True
            if self._is_tty:
                self._erase_footer()

    def sample_stage(self, lib_id: str, stage_label: str) -> None:
        with self._lock:
            if lib_id == self._active_lib_id:
                self._active_stage = stage_label

    def sample_done(self, lib_id: str, elapsed: float,
                    reads: int = 0, taxa: int = 0) -> None:
        """Call after a sample completes — redraws footer."""
        with self._lock:
            parts = [_fmt_elapsed(elapsed)]
            if reads:
                parts.append(f"{reads:,} reads")
            if taxa:
                parts.append(f"{taxa:,} taxa")
            right = "  ".join(parts)
            self._recent.append((lib_id, right))
            if len(self._recent) > _RECENT_MAX:
                self._recent.pop(0)
            self._phase_times.append(elapsed)
            self._phase_done += 1
            self._active_lib_id = None
            self._active_stage = ""
            self._sample_running = False
            if self._is_tty:
                self._draw_footer()
            elif self._verbose:
                self._print_fallback()

    def sample_failed(self, lib_id: str) -> None:
        with self._lock:
            self._recent.append((lib_id, "FAILED"))
            if len(self._recent) > _RECENT_MAX:
                self._recent.pop(0)
            self._phase_done += 1
            self._active_lib_id = None
            self._active_stage = ""
            self._sample_running = False
            if self._is_tty:
                self._draw_footer()
            elif self._verbose:
                self._print_fallback()

    # ── Background thread (TTY only) ──────────────────────────────────────────

    def _bg_thread(self) -> None:
        while not self._stop_event.is_set():
            time.sleep(_REFRESH_SEC)
            with self._lock:
                if not self._sample_running:
                    self._erase_footer()
                    self._draw_footer()
            if not self._is_tty and self._verbose:
                now = time.time()
                if now - self._last_fallback > _FALLBACK_SEC:
                    with self._lock:
                        self._print_fallback()
                    self._last_fallback = now

    # ── Footer rendering ──────────────────────────────────────────────────────

    def _erase_footer(self) -> None:
        if self._footer_lines > 0:
            sys.stdout.write(f"\033[{self._footer_lines}A\033[J")
            sys.stdout.flush()
            self._footer_lines = 0

    def _draw_footer(self, final: bool = False) -> None:
        if not self._verbose or not self._is_tty:
            return
        w = _tui_width()
        sep = "─" * w
        lines: List[str] = [sep]

        # Phase header
        if self._phase_n:
            lines.append(f"  ● Phase {self._phase_n}/{self._phase_total}: {self._phase_label}")
        else:
            lines.append("  ● Initializing ...")

        # Global progress row
        elapsed = time.time() - self._global_start
        all_done = self._phase_done if self._phase_n == self._phase_total else 0
        eta = _eta_str(elapsed, all_done, self._n_samples, self._phase_times)
        bar_g = _mini_bar(all_done, self._n_samples, width=24)
        g_line = f"  Global   [{bar_g}]  {all_done}/{self._n_samples}  elapsed: {_fmt_elapsed(elapsed)}"
        if eta:
            g_line += f"  {eta}"
        lines.append(g_line)

        # Phase progress + system row
        elapsed_ph = time.time() - self._phase_start
        eta_ph = _eta_str(elapsed_ph, self._phase_done, self._phase_n_samples, self._phase_times)
        bar_ph = _mini_bar(self._phase_done, self._phase_n_samples, width=20)
        ph_line = f"  Phase {self._phase_n}   [{bar_ph}]  {self._phase_done}/{self._phase_n_samples}"
        if eta_ph:
            ph_line += f"  {eta_ph}"
        ram = _ram_str()
        cpu = _cpu_str()
        sys_parts = [ph_line]
        if ram:
            sys_parts.append(ram)
        if cpu:
            sys_parts.append(cpu)
        lines.append("  ".join(sys_parts))

        # Active sample
        if self._active_lib_id and not final:
            active_elapsed = _fmt_elapsed(time.time() - self._active_t0)
            stage_str = f"  {self._active_stage}" if self._active_stage else ""
            lines.append(f"  Active:  ▶ {self._active_lib_id}{stage_str}  [{active_elapsed}]")
        else:
            lines.append("")

        # Recent completions
        if self._recent:
            recent_strs = [f"✓ {lid}  {right}" for lid, right in self._recent[-5:]]
            recent_line = "  Recent:  " + "   │   ".join(recent_strs)
            if len(recent_line) > w:
                # Truncate to last 3 that fit
                recent_strs = [f"✓ {lid}  {right}" for lid, right in self._recent[-3:]]
                recent_line = "  Recent:  " + "   │   ".join(recent_strs)
            lines.append(recent_line[:w])
        else:
            lines.append("")

        lines.append(sep)

        for line in lines:
            sys.stdout.write(f"\033[2K{line}\n")
        sys.stdout.flush()
        self._footer_lines = len(lines)

    def _print_fallback(self) -> None:
        """Non-TTY: print a one-line status snapshot."""
        elapsed = time.time() - self._global_start
        eta = _eta_str(elapsed, self._phase_done, self._phase_n_samples, self._phase_times)
        bar = _mini_bar(self._phase_done, self._phase_n_samples, width=20)
        ram = _ram_str()
        parts = [
            f"  Phase {self._phase_n}/{self._phase_total}  [{bar}]"
            f"  {self._phase_done}/{self._phase_n_samples}  elapsed: {_fmt_elapsed(elapsed)}"
        ]
        if eta:
            parts.append(eta)
        if ram:
            parts.append(ram)
        print("  ".join(parts), flush=True)
