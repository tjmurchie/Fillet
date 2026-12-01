"""Tier-symbol overlay for the Analyze charts: where the symbols go, and how the user's options are stored.

The overlay is OFF by default. When on, a small evidence-tier symbol (``tier_symbols``: hexagon ... X) is drawn next to
every taxon (or taxon x sample cell) of the charts that have such marks:

    Heatmap, Bubble Plot       one symbol per cell with reads, per-sample tier (falls back to the taxon tier)
    Bar Chart                  one symbol right of each bar (taxon tier)
    Damage vs Reads / Breadth  one symbol beside each point (taxon tier)

The geometry here is pure Python (no Qt, no matplotlib import at module level) so it can be unit tested; the drawing
itself calls :func:`fillet.tier_symbols.plot_tier_symbol`, i.e. the same shapes and colours as the tree and the legend.

Settings (QSettings ``TackleBox/Fillet``, every key optional; a missing or garbled value gives the default)::

    analysis/tier_overlay/enabled     bool,  default false
    analysis/tier_overlay/size        int,   default 9 (points, 5-24)
    analysis/tier_overlay/intensity   int,   default 100 (percent opacity, 20-100)
    analysis/tier_overlay/outline     bool,  default true (black outline on the filled symbols)
    analysis/tier_overlay/tiers       comma list of tiers shown, default "1,2,3,4,5,6"

Nothing here changes a tier or any classification output.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from . import tier_symbols

PREFIX = "analysis/tier_overlay/"
KEY_ENABLED = PREFIX + "enabled"
KEY_SIZE = PREFIX + "size"
KEY_INTENSITY = PREFIX + "intensity"
KEY_OUTLINE = PREFIX + "outline"
KEY_TIERS = PREFIX + "tiers"

ALL_TIERS: Tuple[int, ...] = (1, 2, 3, 4, 5, 6)
DEFAULT_ENABLED = False
DEFAULT_SIZE = 9
SIZE_MIN = 5
SIZE_MAX = 24
DEFAULT_INTENSITY = 100
INTENSITY_MIN = 20
INTENSITY_MAX = 100
DEFAULT_OUTLINE = True

#: Charts that carry overlay marks (the Analyze chart names).
OVERLAY_CHARTS: Tuple[str, ...] = ("Heatmap", "Bubble Plot", "Bar Chart", "Damage vs Reads", "Damage vs Breadth")

#: Offset of a cell mark from the cell centre, in cell units (a cell is 1 x 1), towards the top-right corner.
CELL_OFFSET = 0.30
#: Bar Chart marks sit just outside the right edge of the axes (axes-fraction x).
BAR_AX_X = 1.014


# ------------------------------------------------------------------------------------------------ option parsing
def _as_bool(value: Any, default: bool) -> bool:
    if isinstance(value, bool):
        return value
    if value is None:
        return default
    t = str(value).strip().lower()
    if t in ("true", "1", "yes", "on"):
        return True
    if t in ("false", "0", "no", "off"):
        return False
    return default


def _clamp_int(value: Any, lo: int, hi: int, default: int) -> int:
    try:
        v = int(round(float(value)))
    except (TypeError, ValueError):
        return default
    return max(lo, min(hi, v))


def clamp_size(value: Any) -> int:
    return _clamp_int(value, SIZE_MIN, SIZE_MAX, DEFAULT_SIZE)


def clamp_intensity(value: Any) -> int:
    return _clamp_int(value, INTENSITY_MIN, INTENSITY_MAX, DEFAULT_INTENSITY)


def tiers_to_setting(tiers: Iterable[int]) -> str:
    keep = {int(t) for t in tiers}
    return ",".join(str(t) for t in ALL_TIERS if t in keep)


def tiers_from_setting(value: Any) -> frozenset:
    """Parse ``analysis/tier_overlay/tiers``. Missing/garbled -> every tier; an explicitly empty string -> none."""
    if value is None:
        return frozenset(ALL_TIERS)
    if isinstance(value, (list, tuple, set, frozenset)):
        parts = [str(v).strip() for v in value]
    else:
        text = str(value).strip()
        if text == "":
            return frozenset()
        parts = [p.strip() for p in text.split(",")]
    got = set()
    for p in parts:
        try:
            t = int(p)
        except ValueError:
            continue
        got.add(6 if t == 0 else t)          # an old tier 0 is the flagged class (T6)
    got &= set(ALL_TIERS)
    return frozenset(got) if got else frozenset(ALL_TIERS)


@dataclass(frozen=True)
class OverlayOptions:
    enabled: bool = DEFAULT_ENABLED
    size: int = DEFAULT_SIZE
    intensity: int = DEFAULT_INTENSITY
    outline: bool = DEFAULT_OUTLINE
    tiers: frozenset = frozenset(ALL_TIERS)

    @property
    def alpha(self) -> float:
        return self.intensity / 100.0

    def clean(self) -> "OverlayOptions":
        return OverlayOptions(bool(self.enabled), clamp_size(self.size), clamp_intensity(self.intensity),
                              bool(self.outline), frozenset(int(t) for t in self.tiers if int(t) in ALL_TIERS))

    def with_(self, **kw) -> "OverlayOptions":
        return replace(self, **kw).clean()

    @classmethod
    def from_settings(cls, settings: Any) -> "OverlayOptions":
        """Read the five keys from a QSettings-like object (``value(key, default)``); never raises."""
        def get(key, default):
            try:
                return settings.value(key, default)
            except Exception:
                return default
        return cls(_as_bool(get(KEY_ENABLED, DEFAULT_ENABLED), DEFAULT_ENABLED),
                   clamp_size(get(KEY_SIZE, DEFAULT_SIZE)),
                   clamp_intensity(get(KEY_INTENSITY, DEFAULT_INTENSITY)),
                   _as_bool(get(KEY_OUTLINE, DEFAULT_OUTLINE), DEFAULT_OUTLINE),
                   tiers_from_setting(get(KEY_TIERS, None)))

    def to_settings(self, settings: Any) -> None:
        o = self.clean()
        settings.setValue(KEY_ENABLED, bool(o.enabled))
        settings.setValue(KEY_SIZE, int(o.size))
        settings.setValue(KEY_INTENSITY, int(o.intensity))
        settings.setValue(KEY_OUTLINE, bool(o.outline))
        settings.setValue(KEY_TIERS, tiers_to_setting(o.tiers))


# ------------------------------------------------------------------------------------------------ tiers of nodes
def node_tier(node: dict) -> Optional[int]:
    """The taxon's tier as plotted (worst across samples; an old tier 0 is T6)."""
    t = (node.get("metrics") or {}).get("authenticity_tier")
    if t is None:
        return None
    try:
        t = int(t)
    except (TypeError, ValueError):
        return None
    return 6 if t == 0 else t


def cell_tier(node: dict, sample: str) -> Optional[int]:
    """The tier of this taxon in ONE sample; falls back to the taxon tier when the sample entry has none."""
    by_s = (node.get("metrics") or {}).get("by_sample") or {}
    t = (by_s.get(sample) or {}).get("authenticity_tier")
    if t is None:
        return node_tier(node)
    try:
        t = int(t)
    except (TypeError, ValueError):
        return node_tier(node)
    return 6 if t == 0 else t


# ------------------------------------------------------------------------------------------------ geometry
@dataclass(frozen=True)
class Mark:
    """One symbol. ``frame``: 'data' (x, y in data coordinates), 'axes_x' (x in axes fraction, y in data) or
    'data_offset' (data coordinates plus a (dx, dy) offset in points)."""
    x: float
    y: float
    tier: int
    frame: str = "data"
    dx_pt: float = 0.0
    dy_pt: float = 0.0


def _passes(tier: Optional[int], opts: OverlayOptions) -> bool:
    return tier is not None and tier in opts.tiers


def cell_marks(nodes: Sequence[dict], samples: Sequence[str], reads, opts: OverlayOptions, *,
               y_down: bool) -> List[Mark]:
    """Marks for a taxa x samples grid (cell centres at integer coordinates, column j = sample, row i = taxon).

    ``reads[i][j]`` is the cell value; cells with no reads get no symbol. ``y_down`` is True when row 0 is at the top
    (an inverted y axis, as in the heatmap): the mark then sits at ``i - CELL_OFFSET`` so it is in the upper right
    corner on screen either way."""
    out: List[Mark] = []
    dy = -CELL_OFFSET if y_down else CELL_OFFSET
    for i, node in enumerate(nodes):
        for j, sid in enumerate(samples):
            try:
                if not reads[i][j] > 0:
                    continue
            except (IndexError, TypeError):
                continue
            t = cell_tier(node, sid)
            if _passes(t, opts):
                out.append(Mark(j + CELL_OFFSET, i + dy, t))
    return out


def row_marks(nodes: Sequence[dict], opts: OverlayOptions) -> List[Mark]:
    """Bar Chart: one mark per bar, outside the right edge of the axes."""
    out: List[Mark] = []
    off = -(opts.size * 0.6 + 2.0)
    for i, node in enumerate(nodes):
        t = node_tier(node)
        if _passes(t, opts):
            out.append(Mark(1.0, i, t, frame="axes_x", dx_pt=off))
    return out


def widen_for_row_marks(ax, opts: OverlayOptions, axes_width_pt: float) -> None:
    """Make room inside the right edge of a horizontal bar chart so the symbols never sit on a bar or its label."""
    margin = min(0.35, (opts.size * 1.4 + 8.0) / max(axes_width_pt, 50.0))
    lo, hi = ax.get_xlim()
    if ax.get_xscale() == "log" and lo > 0 and hi > lo:
        ax.set_xlim(lo, lo * (hi / lo) ** (1.0 / (1.0 - margin)))
    else:
        ax.set_xlim(lo, lo + (hi - lo) / (1.0 - margin))


def point_marks(nodes: Sequence[dict], xs: Sequence[float], ys: Sequence[float], opts: OverlayOptions) -> List[Mark]:
    """Scatter charts: one mark beside each point (up-left of it, so it never covers the point or its label)."""
    out: List[Mark] = []
    off = opts.size * 0.55 + 2.0
    for node, x, y in zip(nodes, xs, ys):
        t = node_tier(node)
        if _passes(t, opts):
            out.append(Mark(float(x), float(y), t, frame="data_offset", dx_pt=-off, dy_pt=off))
    return out


# ------------------------------------------------------------------------------------------------ drawing
def draw_marks(ax, marks: Sequence[Mark], opts: OverlayOptions, pal: Optional[str] = None) -> int:
    """Draw ``marks`` on ``ax`` with the shared tier symbols; returns how many were drawn."""
    if not marks:
        return 0
    from matplotlib import transforms as mt
    n = 0
    for m in marks:
        kw: Dict[str, Any] = dict(alpha=opts.alpha, clip_on=False, gid="tier_overlay")
        if m.frame == "axes_x":
            kw["transform"] = (mt.blended_transform_factory(ax.transAxes, ax.transData)
                               + mt.ScaledTranslation(m.dx_pt / 72.0, 0.0, ax.figure.dpi_scale_trans))
        elif m.frame == "data_offset":
            kw["transform"] = ax.transData + mt.ScaledTranslation(m.dx_pt / 72.0, m.dy_pt / 72.0,
                                                                  ax.figure.dpi_scale_trans)
        tier_symbols.plot_tier_symbol(ax, m.x, m.y, m.tier, size=float(opts.size), pal=pal,
                                      outline=(tier_symbols.OUTLINE if opts.outline else "none"),
                                      zorder=9, **kw)
        n += 1
    return n


def draw_key(ax, opts: OverlayOptions, fontsize: float = 7.0, pal: Optional[str] = None) -> None:
    """A one-row key of the tiers that can appear, above the right end of the axes (keeps an existing legend)."""
    tiers = [t for t in ALL_TIERS if t in opts.tiers]
    if not tiers:
        return
    existing = ax.get_legend()
    if existing is not None:
        ax.add_artist(existing)
    handles = tier_symbols.legend_handles(tiers, size=min(9.0, max(5.0, float(opts.size))), pal=pal)
    key = ax.legend(handles=handles, loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=len(handles), frameon=False,
                    fontsize=fontsize, handletextpad=0.2, columnspacing=0.9, borderaxespad=0.1)
    key.set_gid("tier_overlay_key")
    ax.add_artist(key)          # a legend the chart creates later must not replace the key
    ax.legend_ = None


def legend_note(opts: OverlayOptions) -> str:
    """One line for the chart footer / tooltip describing what is drawn."""
    names = ", ".join("T%d" % t for t in ALL_TIERS if t in opts.tiers) or "none"
    return "Tier symbols (%s): %s" % (names, ", ".join(OVERLAY_CHARTS))
