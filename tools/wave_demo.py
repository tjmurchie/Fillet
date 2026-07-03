#!/usr/bin/env python3
"""Demo of the Fillet DB-build ocean-wave footer animation.

Default mode renders the REAL footer exactly as the Fillet TUI draws it — same
8-row layout, same width, the wave in its real right-hand slot — driven through a
scripted run (DB build → align+classify) so you see it in context.

Watch for: birds 🐦🦅 and clouds ☁️⛅ drifting the top SKY row (waves never reach
them), fish 🐟🐠 / dolphins 🐬 / sharks 🦈 in the sea, the boat ⛵ on the surface,
and the interactions (a bird snatches surface fish; a breaching shark/dolphin
snatches a low bird).

Shows the real production animation (lively — the default in the TUI): waves + boat
always, fish/clouds regularly, and the occasional bird, all capped so it never swarms.

Examples:
    python tools/wave_demo.py                 # real footer, production (lively) rates
    python tools/wave_demo.py --panel          # zoomed wave-only view (+legend/counts)
    python tools/wave_demo.py --calm           # preview a much sparser variant
    python tools/wave_demo.py --capture 8      # static frames (non-TTY / to paste)
"""
import argparse
import os
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import fillet.batch_display as bd  # noqa: E402

_STRIP = re.compile(r"\033\[[0-9;]*m")
_LEGEND = "  sky: 🐦 bird  ⛅ cloud    sea: 🐟🐠 fish  🐬 dolphin  🦈 shark  ⛵ boat"

_SAMPLES = [f"gargammel_{i + 1}" for i in range(6)]
_DB_SECONDS = 10.0        # scripted DB-build duration before switching to Phase 3
_SAMPLE_EVERY = 3.0       # scripted seconds per sample in Phase 3
_DB_SUBSTAGES = ["Extracting sequences ...", "Building lastdb index ...",
                 "Building barcode index ..."]


def _make_calm() -> None:
    """Restore the sparse 'mostly just waves + boat' rates (for comparison via --calm).

    The production defaults are now lively, so the demo shows the real thing by
    default; --calm previews a much rarer variant.
    """
    bd._SPAWN_INTERVAL = 240.0
    bd._BIRD_SPAWN_INTERVAL = 1500.0
    bd._CLOUD_SPAWN_INTERVAL = 120.0


def _term_width(default: int = 100) -> int:
    try:
        return max(60, os.get_terminal_size().columns)
    except OSError:
        return default


def _status() -> str:
    st = bd._wave_anim
    fish = sum(1 for c in st.creatures if c.char in bd._BIRD_PREY)
    pred = sum(1 for c in st.creatures if c.char in bd._BIRD_PREDATORS)
    return (f"  aloft: {len(st.birds)} bird(s), {len(st.clouds)} cloud(s)   "
            f"sea: {fish} fish, {pred} shark/dolphin")


# ── Footer mode: render the REAL footer via LiveBatchDisplay._build_footer_lines ──

def _footer_scenario(disp, elapsed: float, state: dict) -> None:
    """Apply scripted phase/sample events so the footer looks like a real run."""
    if elapsed < _DB_SECONDS:
        if state.get("phase") != 2:
            disp.set_phase(2, 3, "Build shared LAST DB  (blastdbcmd → lastdb)", n_samples=0)
            state["phase"], state["sub"] = 2, 0
        want = min(3, int(elapsed / (_DB_SECONDS / 3.0)))
        while state["sub"] < want:
            disp.set_db_substage(_DB_SUBSTAGES[state["sub"]])
            state["sub"] += 1
    else:
        if state.get("phase") != 3:
            disp.set_phase(3, 3, "Align + Classify  (lastal → RELIC-LCA)", n_samples=6)
            state["phase"], state["idx"] = 3, 0
            disp.sample_starting(1, _SAMPLES[0])
            state["next"] = elapsed + _SAMPLE_EVERY
        elif state["idx"] < 6 and elapsed >= state.get("next", 1e9):
            disp.sample_done(_SAMPLES[state["idx"]], elapsed=_SAMPLE_EVERY,
                             reads=(state["idx"] + 1) * 48000, taxa=90 + state["idx"] * 25)
            state["idx"] += 1
            if state["idx"] < 6:
                disp.sample_starting(state["idx"] + 1, _SAMPLES[state["idx"]])
            state["next"] = elapsed + _SAMPLE_EVERY


def _new_display(verbose: bool = False):
    bd._wave_anim = bd._WaveAnimState()
    disp = bd.LiveBatchDisplay(6, global_total=12, verbose=verbose)
    disp.set_sample_weights({s: (i + 1) * 1e8 for i, s in enumerate(_SAMPLES)})
    return disp


def run_footer_live(seconds: float) -> None:
    # Drive the REAL LiveBatchDisplay so the demo is pixel-identical to the running
    # Fillet TUI — it owns the terminal width, the 0.5s refresh, and its flicker-free
    # scroll-region + differential redraw (no custom drawing here).
    disp = _new_display(verbose=True)
    disp.start()
    state: dict = {}
    start = time.monotonic()
    try:
        while time.monotonic() - start < seconds:
            _footer_scenario(disp, time.monotonic() - start, state)
            time.sleep(0.15)
    except KeyboardInterrupt:
        pass
    finally:
        disp.stop()


def run_footer_capture(width: int, frames: int, step_real: float) -> None:
    disp = _new_display()
    state: dict = {}
    start = time.monotonic()
    for f in range(frames):
        elapsed = time.monotonic() - start
        _footer_scenario(disp, elapsed, state)
        lines = disp._build_footer_lines(width)
        print(f"\n--- footer frame {f + 1}/{frames}  (t={elapsed:.1f}s, width={width}) ---")
        for ln in lines:
            print(_STRIP.sub("", ln).rstrip())
        time.sleep(step_real)


# ── Panel mode: a zoomed wave-only view with a legend + live ecosystem counts ──

def run_panel_live(width: int, seconds: float, fps: float) -> None:
    bd._wave_anim = bd._WaveAnimState()
    n = bd._WAVE_ROWS
    interval = 1.0 / max(1.0, fps)
    start = time.monotonic()
    sys.stdout.write("\033[?25l" + _LEGEND + "\n" + "\n" * (n + 1))
    sys.stdout.flush()
    try:
        while True:
            elapsed = time.monotonic() - start
            if elapsed >= seconds:
                break
            rows = bd._wave_grid(width, elapsed, n)
            sys.stdout.write(f"\033[{n + 1}F")
            for r in rows:
                sys.stdout.write("\033[2K" + r + "\033[0m\n")
            sys.stdout.write("\033[2K" + _status() + "\n")
            sys.stdout.flush()
            time.sleep(interval)
    except KeyboardInterrupt:
        pass
    finally:
        sys.stdout.write("\033[?25h\033[0m\n")
        sys.stdout.flush()


def run_panel_capture(width: int, frames: int, step: float) -> None:
    bd._wave_anim = bd._WaveAnimState()
    n = bd._WAVE_ROWS
    print(_LEGEND)
    dt, t, printed, next_print = 0.2, 0.0, 0, step
    while printed < frames:
        t += dt
        rows = bd._wave_grid(width, t, n)
        if t + 1e-6 >= next_print:
            printed += 1
            next_print += step
            print(f"\n--- frame {printed}/{frames}  (t={t:.1f}s) --- {_status().strip()}")
            for i, r in enumerate(rows):
                print(("  sky | " if i < bd._SKY_ROWS else "  sea | ") + _STRIP.sub("", r))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seconds", type=float, default=60.0, help="live demo duration (default 60)")
    ap.add_argument("--fps", type=float, default=8.0, help="frames per second (panel/capture only)")
    ap.add_argument("--width", type=int, default=0, help="columns (panel/capture; footer uses your terminal width)")
    ap.add_argument("--panel", action="store_true",
                    help="zoomed wave-only view with a legend + live counts (not the real footer)")
    ap.add_argument("--calm", action="store_true",
                    help="preview a much sparser variant (mostly just waves + boat); "
                         "default is the real production rates, which are lively")
    ap.add_argument("--capture", type=int, metavar="N", default=0,
                    help="print N static frames instead of a live redraw (non-TTY / logs)")
    ap.add_argument("--capture-step", type=float, default=0.0,
                    help="seconds between captured frames (default: 6 panel / 1.8 footer)")
    args = ap.parse_args()

    if args.calm:
        _make_calm()

    if args.panel:
        width = args.width or 90
        if args.capture > 0:
            run_panel_capture(width, args.capture, args.capture_step or 6.0)
        else:
            run_panel_live(width, args.seconds, args.fps)
    else:
        if args.capture > 0:
            run_footer_capture(args.width or _term_width(), args.capture, args.capture_step or 1.8)
        else:
            run_footer_live(args.seconds)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
