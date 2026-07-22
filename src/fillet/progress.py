"""Pipeline progress display — stage banners, spinners, and progress bars."""
from __future__ import annotations

import itertools
import json
import sys
import threading
import time
from contextlib import contextmanager, nullcontext
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional

try:
    from .ascii_art import StageAnimator as _StageAnimator
    _ANIMATOR_CLASS = _StageAnimator
except Exception:
    _ANIMATOR_CLASS = None  # type: ignore[assignment]

_SPINNER = "⠋⠙⠹⠸⠼⠴⠦⠧⠇⠏"
WIDTH = 72


def hms(seconds: float) -> str:
    s = max(0, int(seconds))
    h, r = divmod(s, 3600)
    m, sec = divmod(r, 60)
    return f"{h:02d}:{m:02d}:{sec:02d}"


def progress_bar(done: int, total: int, width: int = 36) -> str:
    if total <= 0:
        return "[" + "░" * width + "]   ---"
    frac = min(1.0, done / total)
    filled = int(frac * width)
    pct = f"{frac * 100:5.1f}%"
    return "[" + "█" * filled + "░" * (width - filled) + "]  " + pct


class PipelineDisplay:
    """Multi-stage pipeline display: banners, spinners, per-chunk progress bars."""

    def __init__(self, n_stages: int, title: str = "Fillet Pipeline", subtitle: str = "",
                 runtime_path: Optional[str | Path] = None, animate: bool = True,
                 live_display_active: bool = False):
        self.n_stages = n_stages
        self.title = title
        self.subtitle = subtitle
        # *live_display_active* is the SAME signal cmd_classify/_progress_groups
        # already use (see cli.py's `classify_args.live_display_active` and its
        # docstring) to mean "a LiveBatchDisplay footer (fillet batch's
        # scroll-region TUI) is already showing this library's phase/stage
        # progress" -- when true, this class's own boxed banner + "STAGE N/M"
        # headers/checkmarks are pure duplicated noise (they repeat in full for
        # every library in a batch and flood the scrollback the footer is
        # specifically there to avoid), so they're suppressed entirely rather
        # than reformatted -- batch.py's own per-library "┌─ [idx/n] lib_id"
        # header and its "└─ ✓ ... reads assigned · taxa · ..." completion line
        # already cover the same ground more concisely. Standalone callers
        # (`fillet metagenome`, no batch/no stage_callback) are unaffected --
        # this is False by default and this is the only output they get.
        self._condensed = live_display_active
        self._stage_t: float = 0.0
        self._pipeline_t: float = time.time()
        self._runtime_path: Optional[Path] = Path(runtime_path) if runtime_path else None
        self._runtime: Dict[str, Any] = {}
        # Load prior partial runtime if file exists (for resumed runs)
        if self._runtime_path and self._runtime_path.exists():
            try:
                self._runtime = json.loads(self._runtime_path.read_text(encoding="utf-8"))
                # Accumulate prior total elapsed
                self._prior_elapsed: float = self._runtime.get("total_elapsed_prior", 0.0) + \
                    self._runtime.get("total_elapsed", 0.0)
            except Exception:
                self._prior_elapsed = 0.0
        else:
            self._prior_elapsed = 0.0
        try:
            # live_display_active=True means a LiveBatchDisplay footer is
            # already writing directly to the terminal (its own /dev/tty
            # handle) -- this animator would be a second, independent writer
            # to the same terminal with no ordering guarantee between them,
            # exactly the kind of race this project has repeatedly had to
            # harden batch_display.py against. Enforce the "no animator
            # under a live footer" invariant here, in one place, rather than
            # relying on every future call site remembering to also pass
            # animate=False in lockstep with live_display_active=True.
            self._animator = (
                _ANIMATOR_CLASS()
                if (animate and not live_display_active and _ANIMATOR_CLASS is not None)
                else None
            )
        except Exception:
            self._animator = None

    def banner(self) -> None:
        if self._condensed:
            return
        from . import __version__
        ver = f"v{__version__}"
        inner = WIDTH - 4

        def _pad(s: str) -> str:
            return f"║  {s}{' ' * max(0, inner - len(s))}  ║"

        print("╔" + "═" * (WIDTH - 2) + "╗")
        print(_pad(f"{self.title}  {ver}"))
        if self.subtitle:
            print(_pad(self.subtitle[:inner]))
        print("╚" + "═" * (WIDTH - 2) + "╝")
        print(flush=True)

    def stage_start(self, n: int, name: str) -> None:
        self._stage_t = time.time()
        key = f"stage_{n}"
        self._runtime[key] = {"name": name, "start": self._stage_t, "status": "running"}
        self._write_runtime()
        if not self._condensed:
            print(f"  STAGE {n}/{self.n_stages}  ──  {name}")
            print("  " + "─" * (WIDTH - 4), flush=True)
        try:
            if self._animator is not None:
                self._animator.start(n)
        except Exception:
            pass

    def stage_done(self, n: int, name: str, lines: Optional[List[str]] = None) -> None:
        elapsed = time.time() - self._stage_t
        try:
            if self._animator is not None:
                is_last = n == self.n_stages
                self._animator.stop(completion=is_last)
        except Exception:
            pass
        key = f"stage_{n}"
        if key in self._runtime:
            self._runtime[key]["end"] = time.time()
            self._runtime[key]["elapsed"] = elapsed
            self._runtime[key]["status"] = "complete"
        self._write_runtime()
        if not self._condensed:
            print(f"  ✓  [{hms(elapsed)}]  STAGE {n}/{self.n_stages}  ──  {name}")
            if lines:
                for ln in lines:
                    if ln:
                        print(f"     {ln}")
            print(flush=True)

    def stage_failed(self, n: int, name: str, error: str) -> None:
        """Record stage failure in runtime log. Call before re-raising exceptions."""
        try:
            if self._animator is not None:
                self._animator.stop(completion=False)
        except Exception:
            pass
        elapsed = time.time() - self._stage_t
        key = f"stage_{n}"
        if key not in self._runtime:
            self._runtime[key] = {"name": name}
        self._runtime[key]["end"] = time.time()
        self._runtime[key]["elapsed"] = elapsed
        self._runtime[key]["status"] = "failed"
        self._runtime[key]["error"] = error
        self._runtime["status"] = "failed"
        self._runtime["failed_at"] = time.strftime("%Y-%m-%dT%H:%M:%S")
        self._write_runtime()

    @contextmanager
    def stage(self, n: int, name: str) -> Iterator[None]:
        """Context manager: calls stage_start, then stage_done or stage_failed."""
        self.stage_start(n, name)
        try:
            yield
        except Exception as exc:
            self.stage_failed(n, name, str(exc))
            raise
        else:
            self.stage_done(n, name)

    def info(self, msg: str) -> None:
        if self._condensed:
            return
        print(f"  {msg}", flush=True)

    def bar(self, done: int, total: int, prefix: str = "", suffix: str = "") -> None:
        """Print/update an inline progress bar (call repeatedly; prints newline when done)."""
        elapsed = time.time() - self._stage_t
        bar_str = progress_bar(done, total)
        if done > 0 and total > done:
            eta = elapsed / done * (total - done)
            time_str = f"ETA {hms(eta)}"
        else:
            time_str = hms(elapsed)
        parts = []
        if prefix:
            parts.append(prefix)
        parts.append(bar_str)
        parts.append(time_str)
        if suffix:
            parts.append(suffix)
        line = "  " + "  ".join(parts)
        if sys.stdout.isatty():
            sys.stdout.write(f"\r{line[:WIDTH + 8]}")
            sys.stdout.flush()
            if done >= total:
                sys.stdout.write("\n")
                sys.stdout.flush()
        else:
            # Non-TTY: only print at milestones (every 10%) or completion
            if total > 0 and (done == total or (done * 10 // total) > ((done - 1) * 10 // total)):
                print(line, flush=True)

    @contextmanager
    def spinner(self, msg: str) -> Iterator[None]:
        """Context manager: shows animated spinner + elapsed while block runs.
        In non-TTY mode prints a start line and elapsed on finish instead."""
        is_tty = sys.stdout.isatty()
        stop = threading.Event()
        start = time.time()

        if not is_tty:
            print(f"  ... {msg}", flush=True)

        def _spin() -> None:
            for ch in itertools.cycle(_SPINNER):
                if stop.is_set():
                    break
                t = hms(time.time() - start)
                line = f"  {ch}  {msg}  {t}"
                sys.stdout.write(f"\r{line:<{WIDTH}}")
                sys.stdout.flush()
                time.sleep(0.1)

        if is_tty:
            thr = threading.Thread(target=_spin, daemon=True)
            thr.start()
        else:
            thr = None
        try:
            yield
        finally:
            stop.set()
            if thr is not None:
                thr.join()
                sys.stdout.write(f"\r{' ' * (WIDTH + 2)}\r")
                sys.stdout.flush()
            else:
                elapsed = time.time() - start
                print(f"  done  [{hms(elapsed)}]", flush=True)

    def pipeline_done(self, lines: Optional[List[str]] = None) -> None:
        total = time.time() - self._pipeline_t
        self._runtime["total_elapsed"] = total
        self._runtime["total_elapsed_prior"] = self._prior_elapsed
        self._runtime["cumulative_elapsed"] = total + self._prior_elapsed
        self._runtime["status"] = "complete"
        self._runtime["completed_at"] = time.strftime("%Y-%m-%dT%H:%M:%S")
        self._write_runtime()
        if self._condensed:
            # batch.py's own per-library completion line ("└─ ✓ lib_id [elapsed]
            # N reads assigned · N taxa · ...") already covers this same ground,
            # printed once per library right after this call returns -- see
            # run_batch_pipeline's per-sample loop.
            return
        print()
        print("  " + "━" * (WIDTH - 4))
        print(f"  Pipeline complete  [{hms(total)}]"
              + (f"  (cumulative: {hms(total + self._prior_elapsed)})" if self._prior_elapsed > 0 else ""))
        if lines:
            for ln in lines:
                if ln:
                    print(f"  {ln}")
        print("  " + "━" * (WIDTH - 4))
        print(flush=True)

    def _write_runtime(self) -> None:
        if self._runtime_path is None:
            return
        try:
            self._runtime_path.parent.mkdir(parents=True, exist_ok=True)
            self._runtime_path.write_text(
                json.dumps(self._runtime, indent=2, default=str), encoding="utf-8"
            )
        except Exception:
            pass


class BatchSamplesDisplay:
    """Live progress display for parallel Phase 3 (align + classify multiple samples).

    TTY mode: cursor-up redraws the status grid every second.
    Non-TTY (screen/pipe): prints a fresh summary block every 30 seconds.
    """

    _PHASE = {
        "queued":      "·  idle       ",
        "aligning":    "●  aligning   ",
        "classifying": "◆  classifying",
        "done":        "✓  done       ",
        "failed":      "✗  FAILED     ",
    }
    _W = WIDTH  # 72

    def __init__(
        self,
        total: int,
        n_slots: int,
        threads_per_slot: int,
        verbose: bool = True,
    ) -> None:
        self.total = total
        self.n_slots = n_slots
        self.threads_per_slot = threads_per_slot
        self.verbose = verbose

        self._lock = threading.Lock()
        self._slots: List[Dict[str, Any]] = [
            {"sid": None, "phase": "queued", "start_t": 0.0, "outdir": None}
            for _ in range(n_slots)
        ]
        self._done: List[tuple] = []  # (sid, elapsed_sec, success)
        self._start = time.time()
        self._stop = threading.Event()
        self._tty = sys.stdout.isatty()
        self._drawn_lines = 0  # lines to erase on next TTY redraw
        self._thr = threading.Thread(target=self._loop, daemon=True)

    # ── lifecycle ─────────────────────────────────────────────────────────────

    def start(self) -> None:
        if self.verbose:
            self._print_header()
            self._thr.start()

    def stop(self) -> None:
        self._stop.set()
        if self._thr.is_alive():
            self._thr.join(timeout=2.0)
        if self.verbose:
            self._render(final=True)

    # ── slot control (called from worker threads) ─────────────────────────────

    def slot_start(self, slot: int, sid: str, outdir: Optional[str]) -> None:
        with self._lock:
            self._slots[slot] = {
                "sid": sid,
                "phase": "aligning",
                "start_t": time.time(),
                "outdir": outdir,
            }

    def slot_done(self, slot: int, elapsed: float, success: bool) -> None:
        with self._lock:
            sid = self._slots[slot].get("sid") or "?"
            self._slots[slot] = {
                "sid": None, "phase": "queued", "start_t": 0.0, "outdir": None
            }
            self._done.append((sid, elapsed, success))

    # ── internal ──────────────────────────────────────────────────────────────

    def _loop(self) -> None:
        interval = 1.0 if self._tty else 30.0
        while not self._stop.wait(interval):
            self._render()

    def _phase(self, slot: Dict[str, Any]) -> str:
        """Heuristic: MAF file existing → alignment done, now classifying."""
        if slot["phase"] != "aligning" or not slot["outdir"] or not slot["sid"]:
            return slot["phase"]
        sample_outdir = Path(slot["outdir"])
        sid = slot["sid"]
        # 2026-07 audit finding: this only ever checked the flat legacy path
        # (outdir/{sid}.last.maf), which no v0.9 run has EVER written to --
        # _SampleDirs.maf_path (metagenome.py) nests it under
        # RunData/{sid}/alignment/. Can't import _SampleDirs here (metagenome.py
        # imports FROM this module -- would be circular), so the v0.9 path is
        # reconstructed directly, with the never-actually-matching flat path kept
        # as a fallback in case anything pre-v0.9 is ever resumed. Confirmed real:
        # this made BatchSamplesDisplay's live status grid (bmet's Phase 3 parallel
        # align+classify) perpetually show "aligning" for every active sample,
        # even deep into classification, right up until it finished.
        for maf in (
            sample_outdir / "RunData" / sid / "alignment" / f"{sid}.last.maf",
            sample_outdir / f"{sid}.last.maf",
        ):
            try:
                if maf.exists() and maf.stat().st_size > 0:
                    return "classifying"
            except OSError:
                pass
        return "aligning"

    def _render(self, final: bool = False) -> None:
        with self._lock:
            n_done = len(self._done)
            elapsed = time.time() - self._start
            lines = self._build_lines(n_done, elapsed)

        if self._tty:
            if self._drawn_lines > 0:
                sys.stdout.write(f"\033[{self._drawn_lines}A\033[J")
            sys.stdout.write("\n".join(lines) + "\n")
            sys.stdout.flush()
            self._drawn_lines = len(lines)
        else:
            print(flush=True)
            for ln in lines:
                print(ln, flush=True)

    def _build_lines(self, n_done: int, elapsed: float) -> List[str]:
        W = self._W
        lines: List[str] = []

        # ── overall progress ──────────────────────────────────────────────
        bar = progress_bar(n_done, self.total, width=28)
        if n_done > 0 and n_done < self.total:
            rate = n_done / max(elapsed, 1)
            eta_str = f"ETA {hms((self.total - n_done) / rate)}"
            speed_str = f"  {rate * 3600:.1f} samples/hr"
        elif n_done >= self.total:
            eta_str = f"complete  {hms(elapsed)}"
            speed_str = ""
        else:
            eta_str = f"elapsed {hms(elapsed)}"
            speed_str = ""
        lines.append(
            f"  {bar}  {n_done}/{self.total}  {eta_str}{speed_str}"
        )
        lines.append("")

        # ── slot grid ─────────────────────────────────────────────────────
        inner_w = W - 4
        lines.append("  ┌─ active slots " + "─" * (inner_w - 14) + "┐")
        for i, slot in enumerate(self._slots):
            sid = slot["sid"] or "(idle)"
            if slot["sid"]:
                phase_str = self._PHASE.get(self._phase(slot), "  running     ")
                t_str = hms(time.time() - slot["start_t"])
            else:
                phase_str = self._PHASE["queued"]
                t_str = ""
            row = f"  #{i + 1:<2d}  {sid:<26s}  {phase_str}  {t_str}"
            row = f"{row:<{inner_w}}"
            lines.append(f"  │ {row} │")
        lines.append("  └" + "─" * (inner_w + 2) + "┘")
        lines.append("")

        # ── recent completions ────────────────────────────────────────────
        recent = list(reversed(self._done[-5:]))
        if recent:
            parts = [
                f"{'✓' if ok else '✗'} {sid} [{hms(t)}]"
                for sid, t, ok in recent
            ]
            # wrap to WIDTH
            line_acc = "  recent:  "
            for p in parts:
                if len(line_acc) + len(p) + 3 > W + 4:
                    lines.append(line_acc.rstrip())
                    line_acc = "           "
                line_acc += p + "   "
            if line_acc.strip():
                lines.append(line_acc.rstrip())

        # ── queue depth ───────────────────────────────────────────────────
        n_active = sum(1 for s in self._slots if s["sid"])
        n_queued = max(0, self.total - n_done - n_active)
        if n_queued > 0:
            lines.append(f"  queued:  {n_queued} sample(s) waiting")

        return lines

    def _print_header(self) -> None:
        W = self._W
        total_t = self.n_slots * self.threads_per_slot
        inner = W - 4
        title = "Phase 3  ──  Align & Classify"
        cfg = (
            f"{self.total} sample(s)  ·  {self.n_slots} slot(s) parallel  "
            f"·  {self.threads_per_slot}t/sample  ·  {total_t}t total"
        )
        print()
        print("  ╔" + "═" * inner + "╗")
        print(f"  ║  {title:<{inner - 2}}  ║")
        print(f"  ║  {cfg:<{inner - 2}}  ║")
        print("  ╚" + "═" * inner + "╝")
        print(flush=True)
