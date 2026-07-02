#!/usr/bin/env python3
"""Quick visual demo of the DB-build wave animation.  Ctrl-C to exit."""
import math, os, sys, time
from typing import List

_WAVE_ROWS  = 3
_WAVE_OMEGA_A = 0.30; _WAVE_OMEGA_B = 0.18
_WAVE_SPEED_A = 1.2;  _WAVE_SPEED_B = 0.75
_WATER_DEEP = 18; _WATER_MID = 27; _WATER_SURF = 39
_WATER_FOAM = 87; _WATER_CREST = 123
_BOAT_CHAR  = "⛵"
_WAVE_W     = 32     # panel width (matches batch_display.py)
REFRESH     = 0.05   # 20 fps


def _wave_grid(width: int, elapsed: float, n_rows: int = _WAVE_ROWS) -> List[str]:
    if n_rows < 2:
        n_rows = 2
    boat_col = max(2, width // 3)
    mid_row  = (n_rows - 1) * 0.35
    amp      = (n_rows - 1) * 0.40
    surf: List[float] = []
    for x in range(width):
        v = (math.sin(_WAVE_OMEGA_A * x - _WAVE_SPEED_A * elapsed)
             + 0.45 * math.sin(_WAVE_OMEGA_B * x - _WAVE_SPEED_B * elapsed + 1.2))
        v /= 1.45
        surf.append(max(0.0, min(float(n_rows - 1), mid_row + amp * v)))
    boat_row  = min(int(surf[boat_col]), n_rows - 2)
    crest_chars = "≋~"; fill_chars = "▒▓█"
    lines: List[str] = []
    for row in range(n_rows):
        parts: List[str] = []
        col = 0
        while col < width:
            s = surf[col]; is_boat = (col == boat_col)
            if is_boat:
                if row == boat_row:
                    parts.append(f"\033[38;5;231m{_BOAT_CHAR}\033[0m")
                elif row < boat_row:
                    parts.append("  ")
                else:
                    df = (row - s) / max(0.1, (n_rows - 1) - s)
                    fi = min(len(fill_chars)-1, int(df * len(fill_chars)))
                    color = _WATER_SURF if df < 0.4 else _WATER_MID if df < 0.7 else _WATER_DEEP
                    parts.append(f"\033[38;5;{color}m{fill_chars[fi]}{fill_chars[fi]}\033[0m")
                col += 2
            else:
                s_int = int(s)
                if row < s_int:
                    parts.append(" ")
                elif row == s_int:
                    frac = s - s_int
                    ci = int(frac * len(crest_chars)) % len(crest_chars)
                    hf = 1.0 - s / max(1, n_rows - 1)
                    color = _WATER_CREST if hf > 0.60 else _WATER_FOAM if hf > 0.30 else _WATER_SURF
                    parts.append(f"\033[38;5;{color}m{crest_chars[ci]}\033[0m")
                else:
                    df = (row - s) / max(0.1, (n_rows - 1) - s)
                    fi = min(len(fill_chars)-1, int(df * len(fill_chars)))
                    color = _WATER_SURF if df < 0.4 else _WATER_MID if df < 0.7 else _WATER_DEEP
                    parts.append(f"\033[38;5;{color}m{fill_chars[fi]}\033[0m")
                col += 1
        lines.append("".join(parts))
    return lines


def _term_width() -> int:
    try:
        return os.get_terminal_size().columns
    except OSError:
        return 80


def _with_wave(left: str, wave_panel: List[str], idx: int, w: int) -> str:
    left_w = w - _WAVE_W
    return left[:left_w].ljust(left_w) + wave_panel[idx]


def _fmt(secs: float) -> str:
    h, r = divmod(int(secs), 3600); m, s = divmod(r, 60)
    return f"{h:02d}:{m:02d}:{s:02d}"


def main() -> None:
    sys.stdout.write("\033[?25l")   # hide cursor
    sys.stdout.flush()
    start = time.monotonic()
    first = True
    try:
        while True:
            elapsed = time.monotonic() - start
            w = _term_width()
            sep = "─" * w
            BAR_W = 22
            bar_empty = "░" * BAR_W
            wave = _wave_grid(_WAVE_W, elapsed)

            lines = [
                sep,
                "  Phase 1/3  ──  Building shared LAST database",
                _with_wave(
                    f"  {'Stage':<7}  running  [{_fmt(elapsed)}]  Building lastdb index ...",
                    wave, 0, w,
                ),
                _with_wave(
                    f"  {'Total':<7}[{bar_empty}]  0/6  elapsed: {_fmt(elapsed)}",
                    wave, 1, w,
                ),
                _with_wave(
                    "  RAM: 781 GB  ·  CPU: 1207%",
                    wave, 2, w,
                ),
                sep,
                "  Completed: 0/6",
                "",
            ]

            if not first:
                sys.stdout.write(f"\033[{len(lines)}A")
            first = False
            for line in lines:
                sys.stdout.write(f"\033[2K{line}\033[0m\n")
            sys.stdout.flush()
            time.sleep(REFRESH)
    except KeyboardInterrupt:
        pass
    finally:
        sys.stdout.write("\033[?25h\n")
        sys.stdout.flush()


if __name__ == "__main__":
    main()
