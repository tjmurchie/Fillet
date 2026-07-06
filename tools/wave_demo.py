#!/usr/bin/env python3
"""Demo of the Fillet DB-build ocean-wave footer animation.

Default mode renders the REAL footer exactly as the Fillet TUI draws it — same
8-row layout, same width, the wave in its real right-hand slot — driven through a
scripted run (DB build → align+classify) so you see it in context.

Watch for: birds 🐦🦅 and clouds ☁️⛅ drifting the top SKY row (waves never reach
them), fish 🐟🐠 / dolphins 🐬 / sharks 🦈 in the sea, the boat ⛵ on the surface,
and the interactions (a bird snatches surface fish; a breaching shark/dolphin
snatches a low bird).  Very rarely a Lovecraftian lurker 🦑/🐙 rises along the very
bottom row and drifts slowly across the abyss.  The water is TEAL and its shade
shifts per phase (bright in Phase 1 → mid in Phase 2 → deep in Phase 3), and a "fish
caught" tally in the resources row counts the fish the boat lands over the run.

Shows the real production animation (the default in the TUI): waves + boat always,
clouds regularly, and sea creatures / birds only sparingly (calm rates).  Use a longer
--seconds to see the sea-creature cadence, which is deliberately infrequent.

Hidden minigame: in the footer view (the default, not --panel), press ← / → to take the
wheel — steer the boat to catch fish and dodge sharks 🦈 and lurkers 🦑.  Press SPACE to
throw a caught fish as bait to lure a threat away (costs 1 fish, short cooldown).  Get
hit and the boat becomes a 💀 wreck with a countdown, then respawns to normal.  q quits.

Examples:
    python tools/wave_demo.py                 # real footer, production (calm) rates
    python tools/wave_demo.py --panel          # zoomed wave-only view (+legend/counts)
    python tools/wave_demo.py --calm           # preview a much sparser variant
    python tools/wave_demo.py --capture 8      # static frames (non-TTY / to paste)
"""
import argparse
import math
import os
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import fillet.batch_display as bd  # noqa: E402

_STRIP = re.compile(r"\033\[[0-9;]*m")
_LEGEND = ("  sky: 🐦 bird  ⛅ cloud    sea: 🐟🐠 fish  🐬 dolphin  🦈 shark  ⛵ boat"
           "    abyss: 🦑🐙 rare lurker")

_SAMPLES = [f"gargammel_{i + 1}" for i in range(6)]
_SCREEN_SECONDS = 6.0     # scripted Phase-1 screening window (shows the bright teal)
_DB_SECONDS = 10.0        # scripted Phase-2 DB-build duration (mid teal)
_SAMPLE_EVERY = 3.0       # scripted seconds per sample in Phase 3 (deep teal)
_DB_SUBSTAGES = ["Extracting sequences ...", "Building lastdb index ...",
                 "Building barcode index ..."]


def _make_calm() -> None:
    """Preview an even sparser 'mostly just waves + boat' variant (via --calm).

    The demo shows the real production rates by default; --calm previews a rarer variant
    still (almost no sea creatures or birds).
    """
    bd._SPAWN_INTERVAL = 400.0
    bd._BIRD_SPAWN_INTERVAL = 1500.0
    bd._CLOUD_SPAWN_INTERVAL = 120.0


def _showcase_rare_events() -> None:
    """Shorten the deep-lurker interval so the very-rare 🦑/🐙 actually appears in a
    short demo (its real interval is ~15 min).  Demo-only; production is untouched."""
    bd._MONSTER_SPAWN_INTERVAL = 14.0


def _boat_col(width: float, elapsed: float) -> int:
    """Reproduce _wave_grid's boat column so a fish can be dropped onto the boat."""
    base  = max(4, int(width) // 3)
    drift = int(bd._BOAT_DRIFT_AMP * math.sin(bd._BOAT_DRIFT_OMEGA * elapsed))
    return max(2, min(int(width) - 4, base + drift))


def _feed_boat(width: float, elapsed: float) -> None:
    """Drop a fish right where the boat is so the 'fish caught' counter visibly climbs
    (in a real run the boat lands them on its own — this just makes it demo-visible)."""
    bc = _boat_col(width, elapsed)
    bd._wave_anim.creatures.append(
        bd._WaveCreature("🐟", 2, 39, float(bc), 1.2, 1.2, 0.0, 0.0, 0.0, 0.0))


def _term_width(default: int = 100) -> int:
    try:
        return max(60, os.get_terminal_size().columns)
    except OSError:
        return default


_PHASE_NAME = {1: "P1 bright teal", 2: "P2 mid teal", 3: "P3 deep teal"}


def _status(phase: int = 0) -> str:
    st = bd._wave_anim
    fish = sum(1 for c in st.creatures if c.char in bd._BIRD_PREY)
    pred = sum(1 for c in st.creatures if c.char in bd._BIRD_PREDATORS)
    ph = f"   water: {_PHASE_NAME[phase]}" if phase in _PHASE_NAME else ""
    lurk = f"   lurker: {len(st.monsters)}" if st.monsters else ""
    return (f"  aloft: {len(st.birds)} bird(s), {len(st.clouds)} cloud(s)   "
            f"sea: {fish} fish, {pred} shark/dolphin   "
            f"boat caught: {st.boat_catch}{lurk}{ph}")


# ── Footer mode: render the REAL footer via LiveBatchDisplay._build_footer_lines ──

def _footer_scenario(disp, elapsed: float, state: dict) -> None:
    """Apply scripted phase/sample events so the footer looks like a real run.

    Runs Phase 1 (screening) → Phase 2 (DB build) → Phase 3 (classify) so all three
    per-phase teal palettes appear in turn.
    """
    # Feed the boat every few seconds so the "fish caught" tally (resources row)
    # visibly climbs during the demo — but not while you're steering it (minigame).
    if not bd._wave_anim.game_on and elapsed >= state.get("feed_next", 3.0):
        state["feed_next"] = elapsed + 5.0
        _feed_boat(bd._WAVE_W, 0.0)          # drop at the boat's rest column (drift 0)

    if elapsed < _SCREEN_SECONDS:
        if state.get("phase") != 1:
            disp.set_phase(1, 3, "Screen reads  (KrakenUniq → seed taxa)", n_samples=6)
            state["phase"], state["scr"] = 1, 0
            disp.sample_starting(1, _SAMPLES[0])
            state["next"] = elapsed + 1.0
        elif state["scr"] < 6 and elapsed >= state.get("next", 1e9):
            disp.sample_done(_SAMPLES[state["scr"]], elapsed=1.0,
                             reads=(state["scr"] + 1) * 30000, taxa=0)
            state["scr"] += 1
            if state["scr"] < 6:
                disp.sample_starting(state["scr"] + 1, _SAMPLES[state["scr"]])
            state["next"] = elapsed + 1.0
    elif elapsed < _SCREEN_SECONDS + _DB_SECONDS:
        db_elapsed = elapsed - _SCREEN_SECONDS
        if state.get("phase") != 2:
            disp.set_phase(2, 3, "Build shared LAST DB  (blastdbcmd → lastdb)", n_samples=0)
            state["phase"], state["sub"] = 2, 0
        want = min(3, int(db_elapsed / (_DB_SECONDS / 3.0)))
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
    next_feed = 3.0
    try:
        while True:
            elapsed = time.monotonic() - start
            if elapsed >= seconds:
                break
            phase = 1 + int(elapsed / 7.0) % 3       # rotate palettes so all 3 teals show
            if elapsed >= next_feed:                 # make the catch counter climb
                next_feed += 3.0
                _feed_boat(width, elapsed)
            rows = bd._wave_grid(width, elapsed, n, phase=phase)
            sys.stdout.write(f"\033[{n + 1}F")
            for r in rows:
                sys.stdout.write("\033[2K" + r + "\033[0m\n")
            sys.stdout.write("\033[2K" + _status(phase) + "\n")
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
    dt, t, printed, next_print, next_feed = 0.2, 0.0, 0, step, 3.0
    while printed < frames:
        t += dt
        phase = 1 + int(t / 7.0) % 3                 # rotate palettes so all 3 teals show
        if t >= next_feed:                           # make the catch counter climb
            next_feed += 3.0
            _feed_boat(width, t)
        rows = bd._wave_grid(width, t, n, phase=phase)
        if t + 1e-6 >= next_print:
            printed += 1
            next_print += step
            print(f"\n--- frame {printed}/{frames}  (t={t:.1f}s) --- {_status(phase).strip()}")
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
                    help="preview an even sparser variant (mostly just waves + boat); "
                         "default is the real production rates (calm)")
    ap.add_argument("--capture", type=int, metavar="N", default=0,
                    help="print N static frames instead of a live redraw (non-TTY / logs)")
    ap.add_argument("--capture-step", type=float, default=0.0,
                    help="seconds between captured frames (default: 6 panel / 1.8 footer)")
    args = ap.parse_args()

    _showcase_rare_events()     # let the very-rare deep lurker appear within a short demo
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
