"""One posterior colour scheme for the whole GUI (W55).

Before W55 the Authentication tab drew its y-axis zone lines at 0.80 ("Strong") and 0.50 ("Moderate") while its dots,
its legend, the coverage stripes and the tree's Posterior colour mode used 0.90 / 0.70 / 0.50 (the tree even used 0.40
for orange).  Every place that colours or labels a posterior now reads THIS table, so the dot colours, the dashed zone
lines, the legend and the tooltips always agree.

The top band starts at 0.90, the same cut-off the c6 evidence tier uses for its Posterior line
(``authenticity_spokes`` c6 "mean posterior >= 0.90"); the Posterior *spoke* rescales 0.80 -> 0 and 1.00 -> 1 on
purpose (a different, continuous view) and is not a colour band.
"""
from __future__ import annotations

from typing import Tuple

# (lower bound, band word, colour on the dark theme) -- highest band first.  A posterior p is in the first band
# whose lower bound it reaches; the last band (Weak) has no lower bound.
POSTERIOR_BANDS: Tuple[Tuple[float, str, str], ...] = (
    (0.90, "High", "#50b840"),
    (0.70, "Moderate", "#c8a010"),
    (0.50, "Low", "#e08028"),
    (0.00, "Weak", "#e03838"),
)

HIGH_MIN = POSTERIOR_BANDS[0][0]        # 0.90
MODERATE_MIN = POSTERIOR_BANDS[1][0]    # 0.70
LOW_MIN = POSTERIOR_BANDS[2][0]         # 0.50


def posterior_band_index(p: float) -> int:
    """0 = High, 1 = Moderate, 2 = Low, 3 = Weak."""
    for i, (lo, _word, _col) in enumerate(POSTERIOR_BANDS[:-1]):
        if p >= lo:
            return i
    return len(POSTERIOR_BANDS) - 1


def posterior_word(p: float) -> str:
    return POSTERIOR_BANDS[posterior_band_index(p)][1]


def posterior_hex(p: float) -> str:
    return POSTERIOR_BANDS[posterior_band_index(p)][2]


def band_label(i: int) -> str:
    """'High >= 0.90' ... 'Weak < 0.50' (the text used on the zone lines and in the legend)."""
    lo, word, _col = POSTERIOR_BANDS[i]
    if i == len(POSTERIOR_BANDS) - 1:
        return f"{word} < {POSTERIOR_BANDS[i - 1][0]:.2f}"
    return f"{word} ≥ {lo:.2f}"


def zones_text() -> str:
    """One sentence for tooltips and explainers."""
    return ", ".join(band_label(i) for i in range(len(POSTERIOR_BANDS)))
