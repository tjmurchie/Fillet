#!/usr/bin/env python3
"""Quick visual demo of the DB-build wave animation.  Ctrl-C to exit."""
import os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from fillet.batch_display import _wave_grid, FOOTER_HEIGHT  # reuse real implementation

_WAVE_W = 32   # must match batch_display.py
REFRESH = 0.05  # 20 fps


def _term_width() -> int:
    try:
        return os.get_terminal_size().columns
    except OSError:
        return 80


def _fmt(secs: float) -> str:
    h, r = divmod(int(secs), 3600); m, s = divmod(r, 60)
    return f"{h:02d}:{m:02d}:{s:02d}"


def _mini_bar(done: int, total: int, width: int = 22) -> str:
    filled = int(done / max(1, total) * width)
    return "█" * filled + "░" * (width - filled)


def _with_wave(left: str, wave: list, idx: int, w: int) -> str:
    if not wave or idx >= len(wave):
        return left
    left_w = w - _WAVE_W
    return left[:left_w].ljust(left_w) + wave[idx]


def main() -> None:
    sys.stdout.write("\033[?25l")
    sys.stdout.flush()
    start = time.monotonic()
    first = True
    substage_times  = [8.0, 12.0, 16.0]
    substage_labels = [
        "Building lastdb index ...",
        "Building barcode index ...",
        "Barcode index ready",
    ]
    try:
        while True:
            elapsed = time.monotonic() - start
            w       = _term_width()
            sep     = "─" * w
            BAR_W   = 22
            db_steps   = sum(1 for t in substage_times if elapsed > t)
            substage   = substage_labels[db_steps - 1] if db_steps > 0 else ""
            wave       = _wave_grid(_WAVE_W, elapsed)

            # 9-row footer matching FOOTER_HEIGHT
            lines = [
                sep,
                "  Phase 1/3  ──  Building shared LAST database",
                _with_wave(
                    f"  {'Stage':<7}  running  [{_fmt(elapsed)}]"
                    + (f"  {substage}" if substage else ""),
                    wave, 0, w,
                ),
                _with_wave(
                    f"  {'DB Build':<7}[{_mini_bar(db_steps, 3, BAR_W)}]"
                    f"  step {db_steps}/3  elapsed: {_fmt(elapsed)}",
                    wave, 1, w,
                ),
                _with_wave("  RAM: 781 GB  ·  CPU: 1207%", wave, 2, w),
                _with_wave("", wave, 3, w),   # row 6: deep-water row
                sep,
                "  Completed: 0/6",
                "",                            # row 9: blank
            ]
            assert len(lines) == FOOTER_HEIGHT, f"Expected {FOOTER_HEIGHT} rows, got {len(lines)}"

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
