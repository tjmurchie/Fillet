"""One posterior colour scheme for the whole GUI: the RELIC Posterior spoke's zones.

The spider chart's Posterior wedge rescales the mean posterior (``authenticity_spokes.POST_FLOOR`` 0.80 -> 0 and
1.00 -> 1) and paints it with the five zone colours of ``authenticity_spokes.zone_for``.  Every display that colours or
bands a taxon's MEAN posterior (the Authentication tab's posterior plot, its dashed zone lines and legend, the tree's
Posterior colour mode) reads THIS module, which derives everything from those shared functions, so a taxon has the
same colour on the wedge and on the plots.  The y axis of the plots stays the raw mean posterior; the band edges are
drawn at the raw equivalents of the zone edges (raw = 0.80 + 0.20 x edge: 0.84 / 0.88 / 0.92 / 0.96).
In floating point a posterior of exactly 0.84, 0.88 or 0.96 lands in the zone below, so those edges are written as
exclusive ('Green > 0.96'); 0.92 is inclusive ('Yellow-green ≥ 0.92').

Two things are deliberately NOT on this scale:

* ``TIER_PASS_MARK`` (0.90, ``evidence_tier`` ``c5_min_posterior``) is the pass mark of the evidence tier's Posterior
  line.  It is a rule, not a colour zone, and is drawn as a separate dotted line.
* ``READ_HIGH_MIN`` / ``READ_MODERATE_MIN`` / ``READ_LOW_MIN`` colour individual READ posteriors (coverage stripes,
  alignment viewer).  A single read's posterior is a different quantity from a taxon's mean posterior.
"""
from __future__ import annotations

import math
from typing import Tuple

from . import authenticity_spokes as _S
from .evidence_tier import C5_DEFAULTS as _C5

#: the spider chart's five zone colours (dark-theme palette; identical to damage_plots.COL_ZONE / spider_widget).
ZONE_HEX = {"green": "#2ECC71", "yellow_green": "#8BC34A", "yellow": "#F1C40F",
            "orange": "#E67E22", "red": "#E03838"}
NA_HEX = "#7C8A98"
ZONE_WORD = {"green": "Green", "yellow_green": "Yellow-green", "yellow": "Yellow", "orange": "Orange", "red": "Red"}

# (lower bound on the RAW mean posterior, band word, colour) -- highest band first.  Derived from the spoke scale;
# the last band (red) has no lower bound on the plot.
_bands = [(round(_S.posterior_from_spoke_value(lo), 6), ZONE_WORD[z], ZONE_HEX[z]) for z, lo in _S.ZONE_LOWER_BOUNDS]
_bands[-1] = (0.0, _bands[-1][1], _bands[-1][2])
POSTERIOR_BANDS: Tuple[Tuple[float, str, str], ...] = tuple(_bands)

LEGEND_TITLE = "Posterior (RELIC scale: 0.80 = 0, 1.00 = 1)"

#: the evidence tier's DEFAULT Posterior pass mark (a rule, not a colour zone).  The plots are not given the run's
#: [authenticity] c5_min_posterior, so the line is labelled "default".
TIER_PASS_MARK: float = float(_C5["c5_min_posterior"])
TIER_PASS_MARK_LABEL = f"tier pass mark (default {TIER_PASS_MARK:.2f})"

#: per-READ posterior cut-offs (coverage stripes, alignment viewer); not the taxon spoke scale
READ_HIGH_MIN = 0.90
READ_MODERATE_MIN = 0.70
READ_LOW_MIN = 0.50


def posterior_spoke(p: float) -> float:
    return _S.posterior_spoke_value(p)


def _is_nan(p) -> bool:
    """True for None and any NaN (Python float, numpy float32/float64)."""
    if p is None:
        return True
    try:
        return bool(math.isnan(float(p)))
    except (TypeError, ValueError):
        return True


def posterior_zone(p: float) -> str:
    """Zone name of a raw mean posterior: exactly the zone of the RELIC Posterior wedge.  NaN/None -> 'unknown'."""
    if _is_nan(p):
        return "unknown"
    return _S.zone_for(_S.posterior_spoke_value(p))


def posterior_band_index(p: float) -> int:
    """0 = green ... 4 = red (an unknown/NaN posterior counts as the last band)."""
    names = [z for z, _lo in _S.ZONE_LOWER_BOUNDS]
    z = posterior_zone(p)
    return names.index(z) if z in names else len(names) - 1


def posterior_word(p: float) -> str:
    return ZONE_WORD.get(posterior_zone(p), "Unknown")


def posterior_hex(p: float) -> str:
    return ZONE_HEX.get(posterior_zone(p), NA_HEX)


def _edge_in_band(i: int) -> bool:
    """True when a posterior sitting exactly on band ``i``'s lower edge is coloured as band ``i`` (inclusive edge).

    Measured from the real helpers rather than assumed: the spoke value is (p - 0.80) / 0.20 in floating point, so some
    edges (0.84, 0.88, 0.96) fall one zone lower than the exact arithmetic says."""
    return posterior_zone(POSTERIOR_BANDS[i][0]) == _S.ZONE_LOWER_BOUNDS[i][0]


def band_label(i: int) -> str:
    """'Green > 0.96' ... 'Red ≤ 0.84' (the text on the zone lines and in the legend).  The comparison sign for each
    edge is the one the colouring really uses at exactly that value (see :func:`_edge_in_band`)."""
    lo, word, _col = POSTERIOR_BANDS[i]
    if i == len(POSTERIOR_BANDS) - 1:
        return f"{word} {'<' if _edge_in_band(i - 1) else '≤'} {POSTERIOR_BANDS[i - 1][0]:.2f}"
    return f"{word} {'≥' if _edge_in_band(i) else '>'} {lo:.2f}"


def zones_text() -> str:
    """One sentence for tooltips and explainers."""
    return ", ".join(band_label(i) for i in range(len(POSTERIOR_BANDS)))
