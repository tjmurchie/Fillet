"""Terrestrial / marine / both realm masks for the plausibility region (offline, Natural Earth land).

The region (:class:`fillet.wizard.regionmodel.Region`) is cut against the bundled land polygons:

* ``terrestrial``: the part of the region on land, grown by the coastal buffer so shore and estuary sites keep their coast
  (fresh water is inland and so is included; Natural Earth land does not cut out lakes);
* ``marine``: the part of the region that is not land (land shrunk by the buffer, so the shoreline stays in);
* ``both``: the region itself.

Land comes from the 1:50m file (``ne_50m_land.geojson``, about 99 % land recall) when it is bundled, else from the 110m
file (coast about 10 km coarse; the preview says so). Geometry work uses Qt's path booleans on only the land rings that
touch the region, so a mask is quick. A mask is a geometry filter, not a taxonomy filter: shore-recorded marine taxa stay
in a terrestrial mask because of the buffer, and a taxon is never added or removed by name.
"""
from __future__ import annotations

import math
from functools import lru_cache
from pathlib import Path
from typing import Any, List, Optional, Sequence, Tuple

from qtpy.QtCore import QPointF, Qt
from qtpy.QtGui import QPainterPath, QPainterPathStroker, QPolygonF

from fillet.wizard import regionmodel as rm
from fillet.wizard import sitemap_data as md

Ring = List[Tuple[float, float]]
LAND50 = Path(md.LAND_GEOJSON).with_name("ne_50m_land.geojson")


@lru_cache(maxsize=1)
def land_rings() -> Tuple[Tuple[Tuple[Tuple[float, float], ...], Tuple[float, float, float, float]], ...]:
    """Land rings with their bounding boxes; the 50m file when present, else the 110m one."""
    rings = md.load_land_rings(LAND50) if LAND50.exists() else md.load_land_rings()
    out = []
    for r in rings:
        if len(r) < 3:
            continue
        xs, ys = [p[0] for p in r], [p[1] for p in r]
        out.append((tuple(r), (min(xs), min(ys), max(xs), max(ys))))
    return tuple(out)


def land_is_fine() -> bool:
    return LAND50.exists()


def _ring_path(ring: Sequence[Tuple[float, float]]) -> QPainterPath:
    path = QPainterPath()
    path.addPolygon(QPolygonF([QPointF(x, y) for x, y in ring]))
    path.closeSubpath()
    return path


def _region_path(region: rm.Region) -> QPainterPath:
    path = QPainterPath()
    path.setFillRule(Qt.FillRule.WindingFill)
    if region.kind == rm.KIND_POLYGON and region.rings:
        for ring in region.rings:
            if len(ring) >= 3:
                path.addPath(_ring_path(ring))
    else:
        box = region.geometry_bbox()
        if box is not None:
            w, s, e, n = box
            if w > e:                                     # crosses the dateline: two parts
                path.addPath(_ring_path(rm.box_ring((w, s, 180.0, n))))
                path.addPath(_ring_path(rm.box_ring((-180.0, s, e, n))))
            else:
                path.addPath(_ring_path(rm.box_ring(box)))
    return path


def _clip_to_box(ring: Sequence[Tuple[float, float]], box: Tuple[float, float, float, float]) -> Ring:
    """Sutherland-Hodgman clip of a ring to a rectangle (keeps the work of the later path booleans small)."""
    w, s, e, n = box
    out: Ring = list(ring)
    for edge in range(4):
        if not out:
            break
        src, out = out, []
        for i, cur in enumerate(src):
            prev = src[i - 1]

            def inside(p: Tuple[float, float]) -> bool:
                return (p[0] >= w, p[0] <= e, p[1] >= s, p[1] <= n)[edge]

            def cut(a: Tuple[float, float], b: Tuple[float, float]) -> Tuple[float, float]:
                if edge < 2:
                    x = w if edge == 0 else e
                    t = (x - a[0]) / ((b[0] - a[0]) or 1e-12)
                    return x, a[1] + t * (b[1] - a[1])
                y = s if edge == 2 else n
                t = (y - a[1]) / ((b[1] - a[1]) or 1e-12)
                return a[0] + t * (b[0] - a[0]), y

            if inside(cur):
                if not inside(prev):
                    out.append(cut(prev, cur))
                out.append(cur)
            elif inside(prev):
                out.append(cut(prev, cur))
    return out


def _local_land(box: Tuple[float, float, float, float], pad: float) -> QPainterPath:
    w, s, e, n = box
    padded = (w - pad, s - pad, e + pad, n + pad)
    path = QPainterPath()
    for ring, (x0, y0, x1, y1) in land_rings():
        if x1 < padded[0] or x0 > padded[2] or y1 < padded[1] or y0 > padded[3]:
            continue
        clipped = ring if (x0 >= padded[0] and x1 <= padded[2] and y0 >= padded[1] and y1 <= padded[3]) else _clip_to_box(ring, padded)
        if len(clipped) >= 3:
            path.addPath(_ring_path(clipped))
    return path


def buffer_degrees(km: float, lat: float) -> float:
    """The coastal buffer in degrees at *lat* (the one formula the mask and the per-site check share)."""
    return max(0.0, km) / 111.0 / max(0.2, math.cos(math.radians(lat)) ** 0.5)


def mask_path(region: rm.Region, realm: Optional[str] = None, buffer_km: Optional[float] = None) -> QPainterPath:
    """The realm-masked region as a path in (lon, lat) units."""
    realm = realm or region.realm
    reg = _region_path(region)
    if realm == "both" or reg.isEmpty():
        return reg
    box = region.geometry_bbox() or (-180.0, -90.0, 180.0, 90.0)
    km = region.coastal_buffer_km if buffer_km is None else buffer_km
    mid_lat = (box[1] + box[3]) / 2.0
    pad = max(0.5, km / 111.0 * 2)
    if box[0] > box[2]:
        box = (-180.0, box[1], 180.0, box[3])
    land = _local_land(box, pad)
    land.setFillRule(Qt.FillRule.WindingFill)
    buf_deg = buffer_degrees(km, mid_lat)
    strip = QPainterPath()
    if buf_deg > 0 and not land.isEmpty():
        stroker = QPainterPathStroker()
        stroker.setWidth(2.0 * buf_deg)                 # half falls on each side of the shoreline
        strip = stroker.createStroke(land)
    if realm == "terrestrial":
        grown = land.united(strip) if not strip.isEmpty() else land
        return reg.intersected(grown)
    shrunk = land.subtracted(strip) if not strip.isEmpty() else land           # marine
    return reg.subtracted(shrunk)


def mask_rings(region: rm.Region, realm: Optional[str] = None, buffer_km: Optional[float] = None) -> List[Ring]:
    """The masked region as polygons (rings of (lon, lat)); empty when nothing is left."""
    path = mask_path(region, realm, buffer_km)
    return [[(p.x(), p.y()) for p in poly] for poly in path.toSubpathPolygons() if len(poly) >= 4]


def realm_contains(lat: float, lon: float, realm: str, buffer_km: float = rm.DEFAULT_COASTAL_BUFFER_KM) -> bool:
    """Is the point in the realm? (land or, with the coastal buffer, the strip along the shore; ``both`` is always true)."""
    if realm == "both":
        return True
    buf_deg = buffer_degrees(buffer_km, lat)
    pad = max(0.5, buffer_km / 111.0 * 2, 2.0 * buf_deg)
    land = _local_land((lon, lat, lon, lat), pad)
    land.setFillRule(Qt.FillRule.WindingFill)
    on_land = land.contains(QPointF(lon, lat))
    near = on_land
    if not on_land and buf_deg > 0 and not land.isEmpty():
        stroker = QPainterPathStroker()
        stroker.setWidth(2.0 * buf_deg)                 # the same width mask_path uses
        near = stroker.createStroke(land).contains(QPointF(lon, lat))
    return (on_land or near) if realm == "terrestrial" else (not on_land or near)


def mask_summary(region: rm.Region) -> str:
    """One line for the page: the realm, and a warning when the land data is coarse."""
    text = rm.REALM_LABELS.get(region.realm, region.realm)
    if region.realm != "both":
        text += "; coastal buffer %g km" % region.coastal_buffer_km
        if not land_is_fine():
            text += "; coast is coarse here (the 1:50m land file is missing)"
    return text
