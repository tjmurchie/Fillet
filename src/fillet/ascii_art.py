"""ASCII art animations for pipeline stage banners — bear fishing theme."""
from __future__ import annotations

import itertools
import shutil
import sys
import threading
import time
from typing import List, Optional

_MIN_COLS = 60
_FRAME_INTERVAL = 0.35

# ── helpers ──────────────────────────────────────────────────────────────────

def _tty_ok() -> bool:
    try:
        return sys.stdout.isatty() and shutil.get_terminal_size().columns >= _MIN_COLS
    except Exception:
        return False


def _write(s: str) -> None:
    sys.stdout.write(s)
    sys.stdout.flush()


def _move_up(n: int) -> str:
    return f"\x1b[{n}A" if n > 0 else ""


def _clear_line() -> str:
    return "\x1b[2K"


# ── frame generators ─────────────────────────────────────────────────────────

# Stage 1: reads stream through a filter gate
_WAVE_CHARS = ["~", "≋", "~", "≋", "≋", "~"]

def _stage1_frames() -> List[List[str]]:
    frames = []
    block_chars = ["░", "▒", "▓", "█"]
    for i in range(8):
        wave_offset = i % len(_WAVE_CHARS)
        def wave(length: int, offset: int = wave_offset) -> str:
            return "".join(_WAVE_CHARS[(j + offset) % len(_WAVE_CHARS)] for j in range(length))
        blocked = block_chars[i % len(block_chars)] * 4
        frames.append([
            f"  {wave(8)}>  [FILTER]  {wave(4)}  (blocked: {blocked})",
            f"  Screening reads against reference database...",
        ])
    return frames


# Stage 2: bear pulling fish from NT barrel
_FISH = ["  ><>  ", "  >=>  ", "  ><)  "]
_FISH_TRAIL = [
    "",
    "  ><>",
    " ><> ><>",
    "><> ><> ><>",
]

def _stage2_frames() -> List[List[str]]:
    frames = []
    bear_frames = ["(^ᵕ^ʋ)", "(^ᵕ^)ʋ", "(ʋᵕ^)ʋ", "(^ᵕ^ʋ)"]
    for i in range(8):
        fish = _FISH[i % len(_FISH)]
        trail = _FISH_TRAIL[i % len(_FISH_TRAIL)]
        bear = bear_frames[i % len(bear_frames)]
        frames.append([
            f"  ╔══NT══╗  {fish}→  {bear}",
            f"  ║ ><>  ║         pile: {trail}",
            f"  ╚══════╝  Building BLAST index...",
        ])
    return frames


# Stage 3: fish swim rightward toward a reference wall
_SWIMMERS = ["≋≋ ><> ≋≋", "≋ ><>  ≋≋", "≋≋ >=>  ≋", " ≋  ><)  ≋"]
_FILL_LEVELS = [
    "│        │",
    "│░       │",
    "│░░      │",
    "│░░░     │",
    "│░░░░    │",
    "│░░░░░   │",
    "│░░░░░░  │",
    "│░░░░░░░ │",
]

def _stage3_frames() -> List[List[str]]:
    frames = []
    for i in range(8):
        sw1 = _SWIMMERS[i % len(_SWIMMERS)]
        sw2 = _SWIMMERS[(i + 2) % len(_SWIMMERS)]
        fill = _FILL_LEVELS[i % len(_FILL_LEVELS)]
        frames.append([
            f"  {sw1}  →  {fill}",
            f"  {sw2}  →  {fill}",
            f"  Aligning reads to reference sequences...",
        ])
    return frames


# Stage 4: taxonomy tree growing node by node
_TREE_STAGES = [
    ["           [root]          "],
    ["           [root]          ",
     "          /      \\         "],
    ["           [root]          ",
     "          /      \\         ",
     "     [family]  [family]    "],
    ["           [root]          ",
     "          /      \\         ",
     "     [family]  [family]    ",
     "     /    \\                "],
    ["           [root]          ",
     "          /      \\         ",
     "     [family]  [family]    ",
     "     /    \\                ",
     "  [genus][genus]           "],
]

def _stage4_frames() -> List[List[str]]:
    frames = []
    spinchars = ["|", "/", "-", "\\"]
    for i in range(8):
        tree_idx = min(i // 2, len(_TREE_STAGES) - 1)
        tree = list(_TREE_STAGES[tree_idx])
        spin = spinchars[i % len(spinchars)]
        tree.append(f"  {spin} Classifying reads with RELIC-LCA...")
        frames.append([f"  {ln}" for ln in tree])
    return frames


# Completion art
_COMPLETION_FRAMES: List[List[str]] = [
    [
        "  ><> ><> ><>                ",
        "  ><> ><> ><>   (^ᵕ^)/ Done!",
        "  ___________               ",
    ],
    [
        "  ><> ><> ><>               ",
        "  ><> ><> ><>   (^ᵕ^)* Done!",
        "  ___________              ",
    ],
]

_STAGE_FRAMES = {
    1: _stage1_frames(),
    2: _stage2_frames(),
    3: _stage3_frames(),
    4: _stage4_frames(),
}


# ── animator class ────────────────────────────────────────────────────────────

class StageAnimator:
    """Animates ASCII art below a stage banner in a background thread."""

    def __init__(self) -> None:
        self._stop_event: Optional[threading.Event] = None
        self._thread: Optional[threading.Thread] = None
        self._n_lines: int = 0
        self._active: bool = False

    def start(self, stage_num: int) -> None:
        try:
            if not _tty_ok():
                return
            frames = _STAGE_FRAMES.get(stage_num)
            if not frames:
                return
            self._stop_event = threading.Event()
            # Stage 4's tree-growth frames vary in height within the SAME
            # cycling frame list (2 to 5 lines) -- anchoring on frames[0]'s
            # height alone under-reserves the area, so later (taller)
            # frames move the cursor up into whatever real output was
            # printed just before the animation started and start
            # overwriting it, and stop()'s cleanup then only erases the
            # frames[0]-sized area, leaving the rest as terminal litter.
            self._n_lines = max(len(f) for f in frames)
            # Reserve blank lines for the animation area so stage output
            # doesn't scroll away before we start painting
            _write("\n" * self._n_lines)
            self._active = True
            self._thread = threading.Thread(
                target=self._run,
                args=(frames, self._stop_event),
                daemon=True,
            )
            self._thread.start()
        except Exception:
            self._active = False

    def stop(self, completion: bool = False) -> None:
        try:
            if not self._active:
                return
            if self._stop_event:
                self._stop_event.set()
            if self._thread:
                self._thread.join(timeout=1.0)
            if completion:
                self._paint(_COMPLETION_FRAMES[0])
                time.sleep(0.5)
                self._paint(_COMPLETION_FRAMES[1])
                time.sleep(0.4)
            # Erase the animation area so the caller's output starts clean
            _write(_move_up(self._n_lines))
            for _ in range(self._n_lines):
                _write(_clear_line() + "\n")
            _write(_move_up(self._n_lines))
            self._active = False
            self._thread = None
            self._stop_event = None
        except Exception:
            self._active = False

    def _run(self, frames: List[List[str]], stop: threading.Event) -> None:
        try:
            for frame in itertools.cycle(frames):
                if stop.is_set():
                    break
                self._paint(frame)
                time.sleep(_FRAME_INTERVAL)
        except Exception:
            pass

    def _paint(self, lines: List[str]) -> None:
        # Always move up by the reserved area's height (self._n_lines), not
        # this particular frame's own line count -- frames within a stage
        # can vary in height (stage 4's tree grows from 2 to 5 lines), and
        # using a shorter frame's own count would move up less than the
        # reserved area, misaligning the cursor against the terminal rows
        # actually reserved at start(). Pad shorter frames with cleared
        # blank lines so every paint touches exactly the reserved height.
        n = self._n_lines if self._n_lines else len(lines)
        padded = list(lines) + [""] * max(0, n - len(lines))
        buf = _move_up(n)
        for ln in padded:
            buf += _clear_line() + ln + "\n"
        _write(buf)
