"""Evidence-tier symbols: ONE place that defines the shape and colour of every tier marker.

Shape set (identical to the MetaMerge heatmap legend, ``lib_shape_map``):

    T1 Very high confidence  hexagon   (gold fill)
    T2 High confidence       pentagon
    T3 Supported             square
    T4 Tentative             diamond
    T5 Weak support          triangle
    T6 / T0 flagged (Blank-associated)  X  (red strokes, no fill)

Every filled shape has a black outline. The GUI (QPainter), the matplotlib exports/figures and the text
fallbacks all read this module, so a symbol can never differ between the tree, the panels and the figures.

Nothing here changes tier semantics: tier numbers come from ``evidence_tier`` and are untouched. The stored
``authenticity_badge`` column in result tables is a legacy data field and is deliberately not rewritten.
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence, Tuple

Point = Tuple[float, float]

#: Plain-text shape name per tier (used in docs, tooltips, xlsx legends). 0 = flagged under old schemes.
SHAPE_NAMES: Dict[int, str] = {1: "hexagon", 2: "pentagon", 3: "square", 4: "diamond", 5: "triangle",
                               6: "X", 0: "X"}

#: Unicode lookalikes for places that can only show text (DejaVu Sans and most system fonts carry all of them).
TEXT_GLYPHS: Dict[int, str] = {1: "⬢", 2: "⬟", 3: "■", 4: "◆", 5: "▲",
                               6: "✕", 0: "✕"}

OUTLINE = "#000000"
FLAG_RED = "#D62728"

#: Fill colours per tier, two candidate palettes. Index 6/0 (flagged) has no fill; its strokes use FLAG_RED.
PALETTES: Dict[str, Dict[int, str]] = {
    # A: gold / silver / sky blue / reddish purple / mid grey. Okabe-Ito based, shapes carry the tier in greyscale.
    "A": {1: "#F5C400", 2: "#D9DEE4", 3: "#56B4E9", 4: "#CC79A7", 5: "#8C8C8C"},
    # B: gold then a single blue ramp that darkens with weaker support (monotone in greyscale).
    "B": {1: "#F5C400", 2: "#FFFFFF", 3: "#A6CEE3", 4: "#5C8DB8", 5: "#2F4B6E"},
}
DEFAULT_PALETTE = "A"


def palette(name: Optional[str] = None) -> Dict[int, str]:
    return PALETTES[name or DEFAULT_PALETTE]


def _regular(n: int, rot_deg: float) -> List[Point]:
    """n-gon on the unit circle, y pointing UP; rot_deg is the angle of the first vertex."""
    return [(math.cos(math.radians(rot_deg + 360.0 * i / n)), math.sin(math.radians(rot_deg + 360.0 * i / n)))
            for i in range(n)]


_S = 1.0 / math.sqrt(2.0)
#: Unit-size vertices (inside the unit circle, y UP, centre at 0,0). Flat-top hexagon, point-up pentagon,
#: axis-aligned square, point-up diamond, point-up triangle. The square is inscribed at 0.88 so it does not look
#: bigger than the hexagon; the triangle is shifted so its centroid sits on the centre.
_POLYS: Dict[int, List[Point]] = {
    1: _regular(6, 0.0),
    2: _regular(5, 90.0),
    3: [(-0.86, -0.86), (0.86, -0.86), (0.86, 0.86), (-0.86, 0.86)],
    4: [(0.0, 1.0), (0.74, 0.0), (0.0, -1.0), (-0.74, 0.0)],
    5: [(0.0, 1.0), (0.93, -0.62), (-0.93, -0.62)],
}
# X strokes (two segments) at unit size.
_X_SEGS: List[Tuple[Point, Point]] = [((-0.8, -0.8), (0.8, 0.8)), ((-0.8, 0.8), (0.8, -0.8))]


def is_flag(tier: Optional[int]) -> bool:
    return tier in (0, 6)


def polygon(tier: int) -> Optional[List[Point]]:
    """Unit-size polygon vertices (y up) for a tier, or None for the X (flagged) symbol."""
    if is_flag(tier):
        return None
    return list(_POLYS[tier])


#: Neutral colour for "no tier assigned" (never a tier colour).
UNGRADED = "#9aa5b1"


def tier_hex_map(include_zero: bool = False, pal: Optional[str] = None) -> Dict[int, str]:
    """{tier: hex} for T1-T6 (T6 = FLAG_RED; T0 too when ``include_zero``). THE tier colour table for every
    consumer that needs a plain dict (charts, legends, exports, R templates); hex is lower-case."""
    out = {t: palette(pal)[t].lower() for t in (1, 2, 3, 4, 5)}
    out[6] = FLAG_RED.lower()
    if include_zero:
        out[0] = FLAG_RED.lower()
    return out


def x_segments() -> List[Tuple[Point, Point]]:
    return list(_X_SEGS)


def fill_colour(tier: int, pal: Optional[str] = None) -> Optional[str]:
    """Hex fill for a tier (None for the X)."""
    if is_flag(tier):
        return None
    return palette(pal)[tier]


def shape_name(tier: Optional[int]) -> str:
    return SHAPE_NAMES.get(tier, "") if tier is not None else ""


def text_glyph(tier: Optional[int]) -> str:
    return TEXT_GLYPHS.get(tier, "") if tier is not None else ""


def html_glyph(tier: Optional[int], pal: Optional[str] = None) -> str:
    """Rich-text (Qt HTML) glyph coloured with the tier fill (red for X). Plain text glyph + colour only: a font
    glyph cannot carry the black outline, so the painted symbols stay the reference rendering."""
    g = text_glyph(tier)
    if not g:
        return ""
    col = FLAG_RED if is_flag(tier) else palette(pal)[tier]
    return f'<span style="color:{col};">{g}</span>'


def svg_symbol(tier: Optional[int], size: int = 14, pal: Optional[str] = None) -> str:
    """Self-contained inline SVG of the tier symbol (for HTML exports). Empty string for an unknown tier."""
    if tier is None or (tier not in _POLYS and not is_flag(tier)):
        return ""
    c = size / 2.0
    r = size / 2.0 - 1.0
    if is_flag(tier):
        body = "".join(f'<line x1="{c + a * r:.2f}" y1="{c - b * r:.2f}" x2="{c + d * r:.2f}" y2="{c - e * r:.2f}" '
                       f'stroke="{FLAG_RED}" stroke-width="{max(1.6, size / 6.0):.2f}" stroke-linecap="round"/>'
                       for (a, b), (d, e) in _X_SEGS)
    else:
        pts = " ".join(f"{c + x * r:.2f},{c - y * r:.2f}" for x, y in _POLYS[tier])
        body = (f'<polygon points="{pts}" fill="{fill_colour(tier, pal)}" stroke="{OUTLINE}" '
                f'stroke-width="{max(1.0, size / 12.0):.2f}" stroke-linejoin="miter"/>')
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size}" viewBox="0 0 {size} {size}" '
            f'style="vertical-align:middle" role="img" aria-label="tier {tier} {shape_name(tier)}">{body}</svg>')


def legend_rows()-> List[Tuple[int, str, str]]:
    """(tier, shape name, plain description) for legends. Plain names only."""
    return [(1, "hexagon", "gold hexagon, black outline"), (2, "pentagon", "silver pentagon, black outline"),
            (3, "square", "blue square, black outline"), (4, "diamond", "purple diamond, black outline"),
            (5, "triangle", "grey triangle, black outline"), (6, "X", "red X")]


# ---------------------------------------------------------------------------------------------- Qt
def paint_tier_symbol(painter, cx: float, cy: float, size: float, tier: int, pal: Optional[str] = None,
                      outline_width: Optional[float] = None, outline: str = OUTLINE) -> None:
    """Draw the tier symbol with a QPainter, centred at (cx, cy); ``size`` is the full height/width in pixels.

    The painter's pen/brush/antialiasing state is saved and restored."""
    from qtpy.QtCore import QPointF, Qt  # lazy: matplotlib-only users never need Qt
    from qtpy.QtGui import QBrush, QColor, QPainter, QPen, QPolygonF

    r = size / 2.0
    lw = outline_width if outline_width is not None else max(1.0, size / 12.0)
    painter.save()
    painter.setRenderHint(QPainter.Antialiasing, True)
    if is_flag(tier):
        pen = QPen(QColor(FLAG_RED), max(1.6, size / 6.0))
        pen.setCapStyle(Qt.RoundCap)
        painter.setPen(pen)
        painter.setBrush(Qt.NoBrush)
        for (x0, y0), (x1, y1) in _X_SEGS:
            painter.drawLine(QPointF(cx + x0 * r, cy - y0 * r), QPointF(cx + x1 * r, cy - y1 * r))
    else:
        pen = QPen(QColor(outline), lw)
        pen.setJoinStyle(Qt.MiterJoin)
        painter.setPen(pen)
        painter.setBrush(QBrush(QColor(fill_colour(tier, pal))))
        inset = lw / 2.0 / max(r, 1e-6)   # keep the stroke inside the nominal size
        poly = QPolygonF([QPointF(cx + x * r * (1 - inset), cy - y * r * (1 - inset)) for x, y in _POLYS[tier]])
        painter.drawPolygon(poly)
    painter.restore()


def tier_pixmap(tier: int, size: int = 16, pal: Optional[str] = None, dpr: float = 1.0, pad: int = 1):
    """Transparent QPixmap with the tier symbol (device-pixel-ratio aware). Needs a QGuiApplication."""
    from qtpy.QtCore import Qt
    from qtpy.QtGui import QPainter, QPixmap

    side = int(round((size + 2 * pad) * dpr))
    pm = QPixmap(side, side)
    pm.setDevicePixelRatio(dpr)
    pm.fill(Qt.transparent)
    p = QPainter(pm)
    paint_tier_symbol(p, (size + 2 * pad) / 2.0, (size + 2 * pad) / 2.0, size, tier, pal)
    p.end()
    return pm


def tier_icon(tier: int, size: int = 16, pal: Optional[str] = None):
    from qtpy.QtGui import QIcon
    return QIcon(tier_pixmap(tier, size, pal, dpr=2.0))


# ---------------------------------------------------------------------------------------------- matplotlib
def mpl_marker(tier: int):
    """Matplotlib marker spec for scatter/plot: a closed Path for polygons, 'x' for flagged.

    matplotlib rescales a custom marker so its largest |vertex| is 0.5; a stray (1, 1) MOVETO point (never drawn)
    pins that maximum so every tier shares the same scale as the Qt painter."""
    if is_flag(tier):
        return "x"
    from matplotlib.path import Path
    v = list(_POLYS[tier])
    verts = v + [v[0], (1.0, 1.0)]
    codes = [Path.MOVETO] + [Path.LINETO] * (len(v) - 1) + [Path.CLOSEPOLY, Path.MOVETO]
    return Path(verts, codes)


def plot_tier_symbol(ax, x: float, y: float, tier: int, size: float = 10.0, pal: Optional[str] = None,
                     outline: str = OUTLINE, zorder: float = 5, **kw):
    """Draw one tier symbol on a matplotlib axes at data coords (x, y); ``size`` is the symbol width in points."""
    if is_flag(tier):
        return ax.scatter([x], [y], marker="x", s=(size * 0.8) ** 2, c=FLAG_RED, linewidths=max(1.2, size / 5.0),
                          zorder=zorder, **kw)
    # s is the marker area in points^2; the marker spans ``size`` points across.
    return ax.scatter([x], [y], marker=mpl_marker(tier), s=size ** 2, facecolor=fill_colour(tier, pal), edgecolor=outline,
                      linewidths=max(0.6, size / 14.0), zorder=zorder, **kw)


def legend_handles(tiers: Sequence[int] = (1, 2, 3, 4, 5, 6), size: float = 9.0, pal: Optional[str] = None,
                   labels: Optional[Dict[int, str]] = None):
    """Matplotlib legend handles (Line2D with the tier marker) for the given tiers."""
    from matplotlib.lines import Line2D

    out = []
    for t in tiers:
        lab = (labels or {}).get(t, f"T{t}")
        if is_flag(t):
            out.append(Line2D([], [], marker="x", linestyle="", color=FLAG_RED, markersize=size * 0.8,
                              markeredgewidth=max(1.2, size / 5.0), label=lab))
        else:
            out.append(Line2D([], [], marker=mpl_marker(t), linestyle="", markersize=size,
                              markerfacecolor=fill_colour(t, pal), markeredgecolor=OUTLINE,
                              markeredgewidth=max(0.6, size / 14.0), label=lab))
    return out
