"""Start shapes for the plausibility search area (no Qt).

The Map step's search area starts as a rectangle (the generous estimate around the samples). The user can start from another
shape instead, or draw a free polygon by hand; every shape except the rectangle becomes a polygon :class:`~.regionmodel.Region`
(one exterior ring), which is edited with vertex handles and reaches the GBIF query exactly like a hand-drawn polygon (realm
mask, coastal buffer and signature unchanged).

Shapes are created inside the *extent* box ``(west, south, east, north)`` (the estimated default box): their centre is the
box centre and their half sizes are the box's, grown (in steps of 12 percent, at most twenty times; a triangle starts 1.6 times larger) until every sample point lies
inside, so a shape is always generous enough to cover the samples. A box that crosses the 180 degree line is handled
(west > east); the ring's longitudes are wrapped back into [-180, 180].
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence, Tuple

from . import regionmodel as rm

SHAPE_RECTANGLE, SHAPE_ELLIPSE, SHAPE_TRIANGLE, SHAPE_HEXAGON, SHAPE_FREE = "rectangle", "ellipse", "triangle", "hexagon", "free"
SHAPES: Tuple[str, ...] = (SHAPE_RECTANGLE, SHAPE_ELLIPSE, SHAPE_TRIANGLE, SHAPE_HEXAGON, SHAPE_FREE)
SHAPE_LABELS: Dict[str, str] = {
    SHAPE_RECTANGLE: "Rectangle (default)", SHAPE_ELLIPSE: "Ellipse", SHAPE_TRIANGLE: "Triangle", SHAPE_HEXAGON: "Hexagon",
    SHAPE_FREE: "Free polygon (draw)"}
ELLIPSE_POINTS = 36
GROW_STEP = 1.12
GROW_MAX = 20
START_SCALE = {SHAPE_TRIANGLE: 1.6}          # a triangle is narrow near its apex: start larger than the box
FREE_HINT = "Click to add points - double-click to finish"
REGION_LABEL = "Ecological plausibility search area (GBIF query region) - be generous"

Ring = List[Tuple[float, float]]


def _unwrapped(box: Sequence[float]) -> Tuple[float, float, float, float]:
    w, s, e, n = (float(v) for v in box)
    if w > e:
        e += 360.0
    return w, s, e, n


def _wrap(lon: float) -> float:
    return lon if -180.0 <= lon <= 180.0 else (lon + 180.0) % 360.0 - 180.0


def shape_ring(kind: str, cx: float, cy: float, half_w: float, half_h: float) -> Ring:
    """The outline of *kind* centred on (cx, cy) with half width / height in degrees (latitudes clamped to +-90).
    ``rectangle`` and ``free`` give the four corners."""
    if kind == SHAPE_ELLIPSE:
        pts = [(cx + half_w * math.cos(2 * math.pi * i / ELLIPSE_POINTS), cy + half_h * math.sin(2 * math.pi * i / ELLIPSE_POINTS))
               for i in range(ELLIPSE_POINTS)]
    elif kind == SHAPE_TRIANGLE:
        pts = [(cx - half_w, cy - half_h), (cx + half_w, cy - half_h), (cx, cy + half_h)]
    elif kind == SHAPE_HEXAGON:
        k = 1.0 / math.sin(math.radians(60.0))               # so the hexagon's bounding box is exactly the box
        pts = [(cx + half_w * math.cos(math.radians(a)), cy + half_h * k * math.sin(math.radians(a))) for a in range(0, 360, 60)]
    elif kind in (SHAPE_RECTANGLE, SHAPE_FREE):
        pts = [(cx - half_w, cy - half_h), (cx + half_w, cy - half_h), (cx + half_w, cy + half_h), (cx - half_w, cy + half_h)]
    else:
        raise ValueError("unknown shape %r; choose from %s" % (kind, ", ".join(SHAPES)))
    return [(round(_wrap(x), 4), round(max(-90.0, min(90.0, y)), 4)) for x, y in pts]


def _inside(ring: Sequence[Tuple[float, float]], lon: float, lat: float, cx: float) -> bool:
    # compare in the ring's own (unwrapped around cx) longitudes
    def near(x: float) -> float:
        while x - cx > 180.0:
            x -= 360.0
        while x - cx < -180.0:
            x += 360.0
        return x
    pts = [(near(x), y) for x, y in ring]
    return rm._point_in_ring((near(lon), lat), pts)


def make_shape_ring(kind: str, extent: Sequence[float], points: Sequence[Tuple[float, float]] = ()) -> Ring:
    """A shape of *kind* around *extent*, grown until it covers every ``(lon, lat)`` in *points*."""
    w, s, e, n = _unwrapped(extent)
    cx, cy = (w + e) / 2.0, (s + n) / 2.0
    start = START_SCALE.get(kind, 1.0)
    half_w, half_h = max((e - w) / 2.0 * start, rm.MIN_SPAN_DEG), max((n - s) / 2.0 * start, rm.MIN_SPAN_DEG)
    ring = shape_ring(kind, cx, cy, half_w, half_h)
    if kind in (SHAPE_RECTANGLE, SHAPE_FREE):
        return ring
    for _ in range(GROW_MAX):
        if all(_inside(ring, lo, la, _wrap(cx)) for lo, la in points):
            break
        half_w, half_h = half_w * GROW_STEP, half_h * GROW_STEP
        ring = shape_ring(kind, cx, cy, half_w, half_h)
    return ring


def make_region(kind: str, extent: Sequence[float], points: Sequence[Tuple[float, float]] = (), realm: str = "both",
                coastal_buffer_km: float = rm.DEFAULT_COASTAL_BUFFER_KM, name: str = "Plausibility region") -> rm.Region:
    """A manual :class:`~.regionmodel.Region` of the chosen shape. Rectangle -> a box region; the others -> one polygon ring."""
    if kind not in SHAPES:
        raise ValueError("unknown shape %r; choose from %s" % (kind, ", ".join(SHAPES)))
    if kind == SHAPE_RECTANGLE:
        w, s, e, n = (float(v) for v in extent)
        return rm.Region(kind=rm.KIND_BBOX, bbox=(round(w, 4), round(s, 4), round(e, 4), round(n, 4)), realm=realm,
                         coastal_buffer_km=coastal_buffer_km, source=rm.SOURCE_MANUAL, name=name)
    return rm.Region(kind=rm.KIND_POLYGON, rings=[make_shape_ring(kind, extent, points)], bbox=None, realm=realm,
                     coastal_buffer_km=coastal_buffer_km, source=rm.SOURCE_MANUAL, name=name)


def insert_vertex(ring: Sequence[Tuple[float, float]], lon: float, lat: float) -> Optional[int]:
    """Index at which a new vertex at (lon, lat) goes so it lies on the nearest edge of *ring* (``None`` for an empty ring)."""
    pts = list(ring)
    if len(pts) < 2:
        return None
    best, best_d = 0, float("inf")
    for i in range(len(pts)):
        (x1, y1), (x2, y2) = pts[i], pts[(i + 1) % len(pts)]
        dx, dy = x2 - x1, y2 - y1
        t = 0.0 if dx == dy == 0 else max(0.0, min(1.0, ((lon - x1) * dx + (lat - y1) * dy) / (dx * dx + dy * dy)))
        d = (x1 + t * dx - lon) ** 2 + (y1 + t * dy - lat) ** 2
        if d < best_d:
            best, best_d = i, d
    return best + 1
