"""bp_format -- human-readable base-pair axis ticks, shared by the damage-plot PDF
(damage_plots.py) and the GUI coverage panel (gui/coverage_panel.py) so both draw the same
labels. Qt-free and matplotlib-free.

Rules (one unit per axis, chosen from the axis span):
- span < 1,000 bp        : plain numbers ("0", "250", "500")
- 1,000 <= span < 2 Mb   : K ("0", "5K", "12.5K", "250K", "500K", "750K"); ticks that are whole
                           multiples of 0.5 Mb from 1 Mb up are written in M ("1M", "1.5M"); never "0.25M"
- span >= 2 Mb           : M with the minimal number of decimals ("0", "0.5M", "1M", "3.5M")
Tick positions are round numbers (1, 2, 2.5 or 5 x 10^k bp) chosen so the axis carries at most
``max_ticks`` labels and no label is longer than the axis can hold.
"""
from __future__ import annotations

import math
from typing import List, Tuple

_STEP_MANTISSAS = (1.0, 2.0, 2.5, 5.0)
BP_M_MIN_SPAN = 2_000_000    # axes shorter than this use K ticks (250K, 500K, 750K, 1M, 1.5M)


def bp_unit_for_span(span: float) -> str:
    """'bp', 'K' or 'M' for an axis of ``span`` base pairs."""
    if span >= BP_M_MIN_SPAN:
        return "M"
    if span >= 1_000:
        return "K"
    return "bp"


def _trim(x: float, max_dec: int = 2) -> str:
    s = f"{x:.{max_dec}f}".rstrip("0").rstrip(".")
    return s if s else "0"


def format_bp(value: float, unit: str) -> str:
    """Format a bp position in ``unit`` ('bp', 'K' or 'M'); zero is always "0"."""
    if value == 0:
        return "0"
    if unit == "M":
        return _trim(value / 1_000_000.0) + "M"
    if unit == "K":
        # Reference < 2 Mb axes read 250K, 500K, 750K, 1M, 1.5M (never 0.25M): a tick that is
        # a whole multiple of 0.5 Mb at/above 1 Mb is written in M, anything else stays in K.
        if value >= 1_000_000 and abs(value / 500_000.0 - round(value / 500_000.0)) < 1e-9:
            return _trim(value / 1_000_000.0) + "M"
        return _trim(value / 1_000.0) + "K"
    return f"{value:,.0f}".replace(",", "")


def format_bin_width(bp: float) -> str:
    """Bin width for an axis label: '83 bp' below 1 kb, '1.2 kb' above (never '0.0828 kb')."""
    if bp < 1000:
        return f"{bp:.0f} bp"
    return _trim(bp / 1000.0, 1) + " kb"


def nice_step(span: float, max_ticks: int) -> float:
    """Smallest round step (1/2/2.5/5 x 10^k) giving at most ``max_ticks`` ticks over [0, span]."""
    if span <= 0:
        return 1.0
    max_ticks = max(2, int(max_ticks))
    raw = span / (max_ticks - 1)
    exp = math.floor(math.log10(raw))
    for e in (exp, exp + 1, exp + 2):
        for mant in _STEP_MANTISSAS:
            step = mant * 10 ** e
            if step >= raw - 1e-9:
                return step
    return 10 ** (exp + 3)


def bp_axis_ticks(span: float, max_ticks: int = 8, max_chars: int = 26) -> Tuple[List[float], List[str]]:
    """(tick positions in bp, labels) for an axis [0, span]. Reduces the tick count until the
    total label length fits ``max_chars`` (a proxy for the axis width at 6 pt)."""
    if span <= 0:
        return [0.0], ["0"]
    unit = bp_unit_for_span(span)
    n = max_ticks
    while True:
        step = nice_step(span, n)
        ticks = [k * step for k in range(int(math.floor(span / step + 1e-9)) + 1)]
        if unit == "K":     # no "1250K"/"1750K" ticks beyond 1 Mb: keep only whole 0.5 Mb multiples
            ticks = [t for t in ticks if t < 1_000_000 or abs(t / 500_000.0 - round(t / 500_000.0)) < 1e-9]
        labels = [format_bp(t, unit) for t in ticks]
        if sum(len(x) for x in labels) <= max_chars or n <= 3:
            return ticks, labels
        n -= 1
