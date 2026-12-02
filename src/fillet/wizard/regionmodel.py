"""The plausibility region of a run (no Qt): a box or polygon, a realm, and how it reaches the plausibility run.

The wizard's Map step draws and edits one :class:`Region`. The default is the automatic estimate (``source="auto"``: the
generous box :mod:`fillet.wizard.metasites` derives from the sample coordinates). A region the user has set
(``source="manual"``) REPLACES the per-sample "point plus radius" box in per-sample plausibility; with no manual region the
per-sample behaviour is unchanged.

What the plausibility backend does with a region today:

* the **bounding box** of the geometry is the search box (``region.backend_dict()["bbox"]``) and is what the wider GBIF
  tiers use;
* the polygon (cut by the realm mask and coastal buffer when a realm is set) is sent to GBIF as WKT (FlyGuide
  ``gbif_query.py --geometry WKT``) for the native tier. The WKT is simplified to GBIF's length budget; when that
  simplification would lose a sample site, or cannot fit the budget, the native tier uses the bounding box instead and the
  wizard says so (:meth:`Region.wkt_note`). The realm, the buffer and the shape are part of the region signature (and so of
  the plausibility cache key).
* a polygon must lie within 180 degrees of longitude and must not cross the 180 degree line (draw it in pieces); a
  bounding box may cross it.

``regions.json`` (version 1) holds a list of regions; ``fillet batch --plausibility-region FILE`` reads it.
"""
from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

BBox = Tuple[float, float, float, float]
Ring = List[Tuple[float, float]]

REALMS = ("terrestrial", "marine", "both")
REALM_LABELS = {"terrestrial": "Terrestrial (land and fresh water)", "marine": "Marine", "both": "Both"}
KIND_BBOX, KIND_POLYGON = "bbox", "polygon"
SOURCE_AUTO, SOURCE_MANUAL = "auto", "manual"
FILE_VERSION = 1
GBIF_WKT_BUDGET = 3000            # GBIF's URL limit allows about 3 KB of WKT
DEFAULT_COASTAL_BUFFER_KM = 10.0
MIN_SPAN_DEG = 0.02
MAX_POLYGON_LON_SPAN = 180.0       # a polygon is planar: wider ones (or ones over the 180 degree line) are not accepted
WKT_FALLBACK_NOTE = ("The online GBIF query uses the bounding box instead of the shape: the shape cannot be reduced to "
                     "GBIF's length limit without losing a sample site.")
NOTE_PREFIXES = ("The polygon is long", "The online GBIF query")

#: GBIF basisOfRecord values the --gbif-basis option accepts
GBIF_BASES = ("HUMAN_OBSERVATION", "MACHINE_OBSERVATION", "OBSERVATION", "OCCURRENCE", "LIVING_SPECIMEN",
              "PRESERVED_SPECIMEN", "FOSSIL_SPECIMEN", "MATERIAL_SAMPLE", "MATERIAL_CITATION", "LITERATURE")
GBIF_DEFAULT_BASIS = ("HUMAN_OBSERVATION", "MACHINE_OBSERVATION")
GBIF_SPECIMEN_BASES = ("PRESERVED_SPECIMEN", "FOSSIL_SPECIMEN", "LIVING_SPECIMEN", "MATERIAL_SAMPLE", "MATERIAL_CITATION",
                       "LITERATURE", "OCCURRENCE")


def basis_warning(bases: Sequence[str]) -> str:
    """Warning text for a GBIF basis choice that allows specimens or records of unknown provenance ('' when fine)."""
    chosen = {str(b).upper() for b in bases}
    risky = sorted(chosen & set(GBIF_SPECIMEN_BASES))
    if not risky:
        return ""
    return ("%s can include museum, herbarium, zoo and collection records, often with imprecise or wrong places and old "
            "dates. They make a taxon look plausible where it was only ever collected, and they switch off the rule that "
            "lets observation-only GBIF records override a palaeo verdict. The default (human and machine observations) is "
            "recommended; change it only if you know why." % ", ".join(risky))


@dataclass
class Region:
    kind: str = KIND_BBOX
    bbox: Optional[BBox] = None
    rings: List[Ring] = field(default_factory=list)
    realm: str = "both"
    coastal_buffer_km: float = DEFAULT_COASTAL_BUFFER_KM
    source: str = SOURCE_AUTO
    name: str = "Plausibility region"
    scope: str = "all"                       # "all" (every sample) - per-site scopes are a later phase
    #: The region cut by the realm (land / sea plus the coastal buffer) as rings of (lon, lat); None = not computed (or realm
    #: "both"), [] = nothing of the region is left in the realm. Holes are separate rings (see :func:`group_rings`).
    mask: Optional[List[Ring]] = None
    #: Sample sites (lat, lon) the GBIF polygon must keep: a simplification that would lose one falls back to the box.
    check_points: List[Tuple[float, float]] = field(default_factory=list)

    def mask_empty(self) -> bool:
        return self.realm != "both" and self.mask is not None and not self.mask

    def _query(self) -> Tuple[str, str]:
        """(WKT, note): the WKT GBIF is queried with ('' = bounding box only) and why the box is used when a shape was lost."""
        pts = [(float(lon), float(lat)) for lat, lon in self.check_points]
        if self.realm != "both" and self.mask:
            polys = group_rings(self.mask)
            wkt = multipolygon_wkt(polys, points=pts)
            shaped = bool(polys)
        elif self.kind == KIND_POLYGON and self.rings:
            wkt = polygon_wkt(self.rings, points=pts)
            shaped = True
        else:
            return "", ""
        if shaped and not wkt:
            return "", WKT_FALLBACK_NOTE
        return wkt, ""

    def query_wkt(self) -> str:
        """The WKT GBIF is queried with: the realm-masked region, else the drawn polygon, else '' (bounding box only).

        Never longer than GBIF's budget; '' (the bounding box) when the simplified shape would miss a sample site."""
        return self._query()[0]

    def wkt_note(self) -> str:
        """A sentence when the shape could not be sent to GBIF and the bounding box is used instead ('' otherwise)."""
        return self._query()[1]

    # ------------------------------------------------------------------ geometry
    def geometry_bbox(self) -> Optional[BBox]:
        """Bounding box of the geometry (west, south, east, north; west > east crosses the 180 degree line)."""
        if self.kind == KIND_POLYGON and self.rings:
            # planar extent: the shape and the realm mask are planar, so the box always covers the polygon
            lons = [p[0] for ring in self.rings for p in ring]
            lats = [p[1] for ring in self.rings for p in ring]
            if not lons:
                return None
            return (min(lons), min(lats), max(lons), max(lats))
        return None if self.bbox is None else tuple(float(v) for v in self.bbox)     # type: ignore[return-value]

    def is_manual(self) -> bool:
        return self.source == SOURCE_MANUAL

    def problems_blocking(self) -> List[str]:
        """Problems that stop the region being used (the long-polygon and box-fallback notes are only notes)."""
        return [p for p in self.problems() if not p.startswith(NOTE_PREFIXES)]

    def problems(self) -> List[str]:
        out: List[str] = []
        box = self.geometry_bbox()
        if box is None:
            return ["The region has no shape yet."]
        if not (-90 <= box[1] < box[3] <= 90):
            out.append("The region's latitudes must satisfy -90 <= south < north <= 90.")
        if not all(-180 <= v <= 180 for v in (box[0], box[2])):
            out.append("The region's longitudes must lie between -180 and 180.")
        if self.kind == KIND_POLYGON:
            if box[2] - box[0] > MAX_POLYGON_LON_SPAN:
                out.append("The polygon is wider than %d degrees of longitude (or crosses the 180 degree line). Draw it in "
                           "smaller pieces on one side of the line, or use a bounding box." % MAX_POLYGON_LON_SPAN)
            for ring in self.rings:
                if len(ring) < 3:
                    out.append("A polygon needs at least three corners.")
                elif ring_self_intersects(ring):
                    out.append("The polygon crosses itself; move a corner so the outline does not cross.")
            wkt = polygon_wkt(self.rings, max_chars=10 ** 9)
            if len(wkt) > GBIF_WKT_BUDGET:
                out.append("The polygon is long; it is simplified to fit GBIF's limit when it is sent.")
        note = self.wkt_note() if self.check_points else ""      # needs the sites; skipped (it simplifies) without them
        if note:
            out.append(note)
        if self.realm not in REALMS:
            out.append("Unknown realm %r." % self.realm)
        if self.mask_empty():
            out.append("Nothing of this region is %s: move or enlarge it, or choose another realm."
                       % ("land" if self.realm == "terrestrial" else "sea"))
        return out

    # ------------------------------------------------------------------ serialisation
    def to_dict(self) -> Dict[str, Any]:
        d: Dict[str, Any] = {"kind": self.kind, "realm": self.realm, "coastal_buffer_km": float(self.coastal_buffer_km),
                             "source": self.source, "name": self.name, "scope": self.scope}
        if self.bbox is not None:
            d["bbox"] = [round(float(v), 5) for v in self.bbox]
        if self.rings:
            d["rings"] = [[[round(x, 5), round(y, 5)] for x, y in ring] for ring in self.rings]
        if self.mask is not None and self.realm != "both":
            d["mask"] = [[[round(x, 4), round(y, 4)] for x, y in ring] for ring in self.mask]
        if self.check_points:
            d["check_points"] = [[round(float(la), 5), round(float(lo), 5)] for la, lo in self.check_points]
        return d

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "Region":
        kind = d.get("kind", KIND_POLYGON if d.get("rings") else KIND_BBOX)
        box = d.get("bbox")
        rings = [[(float(x), float(y)) for x, y in ring] for ring in (d.get("rings") or [])]
        realm = d.get("realm", "both")
        mask = d.get("mask")
        check = [(float(a), float(b)) for a, b in (d.get("check_points") or [])]
        return cls(check_points=check, mask=None if mask is None else [[(float(x), float(y)) for x, y in ring] for ring in mask],
kind=kind if kind in (KIND_BBOX, KIND_POLYGON) else KIND_BBOX,
                   bbox=tuple(float(v) for v in box) if box else None,           # type: ignore[arg-type]
                   rings=rings, realm=realm if realm in REALMS else "both",
                   coastal_buffer_km=float(d.get("coastal_buffer_km", DEFAULT_COASTAL_BUFFER_KM)),
                   source=d.get("source", SOURCE_MANUAL), name=str(d.get("name", "Plausibility region")),
                   scope=str(d.get("scope", "all")))

    def signature(self) -> str:
        """Short stable hash of everything about the region that changes the plausibility table."""
        d = self.to_dict()
        d.pop("name", None)
        d.pop("source", None)
        d.pop("scope", None)
        d.pop("check_points", None)               # the resulting WKT is hashed by the plausibility fingerprint
        text = json.dumps(d, sort_keys=True)
        return hashlib.sha1(text.encode("utf-8")).hexdigest()[:12]

    def backend_dict(self) -> Dict[str, Any]:
        """What the plausibility run is given: the search box, the signature (cache key) and the saved shape."""
        box = self.geometry_bbox()
        return {"bbox": list(box) if box else None, "signature": self.signature(), "kind": self.kind,
                "realm": self.realm, "coastal_buffer_km": float(self.coastal_buffer_km),
                "wkt": self.query_wkt()}


# ------------------------------------------------------------------------------------------------ geometry

def _orient(a: Tuple[float, float], b: Tuple[float, float], c: Tuple[float, float]) -> float:
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def _segments_cross(p1: Tuple[float, float], p2: Tuple[float, float], p3: Tuple[float, float], p4: Tuple[float, float]) -> bool:
    d1, d2, d3, d4 = _orient(p3, p4, p1), _orient(p3, p4, p2), _orient(p1, p2, p3), _orient(p1, p2, p4)
    return ((d1 > 0) != (d2 > 0)) and ((d3 > 0) != (d4 > 0)) and d1 * d2 != 0 and d3 * d4 != 0


def ring_self_intersects(ring: Sequence[Tuple[float, float]]) -> bool:
    """True when two non-adjacent edges of the closed ring cross."""
    pts = list(ring)
    if len(pts) > 1 and pts[0] == pts[-1]:
        pts = pts[:-1]
    n = len(pts)
    for i in range(n):
        a1, a2 = pts[i], pts[(i + 1) % n]
        for j in range(i + 1, n):
            if j == i or (j + 1) % n == i or (i + 1) % n == j:
                continue
            if _segments_cross(a1, a2, pts[j], pts[(j + 1) % n]):
                return True
    return False


def box_ring(box: BBox) -> Ring:
    w, s, e, n = box
    return [(w, s), (e, s), (e, n), (w, n)]


def _dp(points: List[Tuple[float, float]], tol: float) -> List[Tuple[float, float]]:
    if len(points) < 3:
        return points
    a, b = points[0], points[-1]
    dx, dy = b[0] - a[0], b[1] - a[1]
    norm = math.hypot(dx, dy) or 1e-12
    best_d, best_i = -1.0, 0
    for i in range(1, len(points) - 1):
        d = abs((points[i][0] - a[0]) * dy - (points[i][1] - a[1]) * dx) / norm
        if d > best_d:
            best_d, best_i = d, i
    if best_d <= tol:
        return [a, b]
    return _dp(points[:best_i + 1], tol)[:-1] + _dp(points[best_i:], tol)


def simplify_ring(ring: Sequence[Tuple[float, float]], tol: float) -> Ring:
    """Douglas-Peucker simplification of a closed ring (never below three corners)."""
    pts = list(ring)
    if len(pts) > 1 and pts[0] == pts[-1]:
        pts = pts[:-1]
    if len(pts) <= 3:
        return pts
    # a closed ring has identical end points, so split it at the corner farthest from the first one
    k = max(range(1, len(pts)), key=lambda i: (pts[i][0] - pts[0][0]) ** 2 + (pts[i][1] - pts[0][1]) ** 2)
    first = _dp(pts[:k + 1], tol)
    second = _dp(pts[k:] + [pts[0]], tol)
    out = first[:-1] + second[:-1]
    return out if len(out) >= 3 else pts[:3]


def _is_ccw(ring: Sequence[Tuple[float, float]]) -> bool:
    area = sum(ring[i][0] * ring[(i + 1) % len(ring)][1] - ring[(i + 1) % len(ring)][0] * ring[i][1] for i in range(len(ring)))
    return area > 0


def polygon_wkt(rings: Sequence[Sequence[Tuple[float, float]]], max_chars: int = GBIF_WKT_BUDGET,
                points: Optional[Sequence[Tuple[float, float]]] = None) -> str:
    """WKT ``POLYGON`` (first ring = exterior, counter-clockwise as GBIF wants; later rings are holes) simplified until it
    fits *max_chars*. Empty string for no rings, and also when no simplification fits or the simplified shape would lose
    one of *points* ((lon, lat) sites inside the original shape): the caller then uses the bounding box."""
    if not rings:
        return ""
    tol = 0.0
    work = [list(r) for r in rings]
    required = _required_points([[list(r) for r in rings]], points)
    for _ in range(40):
        text = _wkt(work)
        if len(text) <= max_chars:
            if tol and required and not _covers([work], required):
                return ""
            return text
        tol = 0.005 if tol == 0 else tol * 1.6
        work = [simplify_ring(r, tol) for r in rings]
    return ""


def _wkt(rings: List[Ring]) -> str:
    parts = []
    for i, ring in enumerate(rings):
        pts = list(ring)
        if pts and pts[0] == pts[-1]:
            pts = pts[:-1]
        ccw = _is_ccw(pts)
        if (i == 0) != ccw:                       # exterior counter-clockwise, holes clockwise
            pts = pts[::-1]
        pts = pts + [pts[0]]
        parts.append("(" + ", ".join("%s %s" % (_n(x), _n(y)) for x, y in pts) + ")")
    return "POLYGON(" + ", ".join(parts) + ")"


def _point_in_ring(pt: Tuple[float, float], ring: Sequence[Tuple[float, float]]) -> bool:
    x, y = pt
    inside = False
    n = len(ring)
    for i in range(n):
        x1, y1 = ring[i]
        x2, y2 = ring[(i + 1) % n]
        if (y1 > y) != (y2 > y) and x < (x2 - x1) * (y - y1) / (y2 - y1) + x1:
            inside = not inside
    return inside


def _area(ring: Sequence[Tuple[float, float]]) -> float:
    return abs(sum(ring[i][0] * ring[(i + 1) % len(ring)][1] - ring[(i + 1) % len(ring)][0] * ring[i][1]
                   for i in range(len(ring)))) / 2.0


def group_rings(rings: Sequence[Sequence[Tuple[float, float]]]) -> List[List[Ring]]:
    """Polygons ``[exterior, hole, ...]`` from a flat list of rings: a ring nested inside an odd number of others is a hole
    of the smallest ring around it, otherwise an exterior (the even-odd rule, as Qt path booleans produce them)."""
    rs = [list(r[:-1]) if len(r) > 1 and r[0] == r[-1] else list(r) for r in rings if len(r) >= 3]
    depth = []
    parent = []
    for i, r in enumerate(rs):
        around = [j for j, o in enumerate(rs) if j != i and _area(o) > _area(r) and _point_in_ring(r[0], o)]
        depth.append(len(around))
        parent.append(min(around, key=lambda j: _area(rs[j])) if around else None)
    polys: Dict[int, List[Ring]] = {i: [rs[i]] for i in range(len(rs)) if depth[i] % 2 == 0}
    for i in range(len(rs)):
        if depth[i] % 2 == 1 and parent[i] in polys:
            polys[parent[i]].append(rs[i])
    return [polys[i] for i in sorted(polys)]


def _in_polygon(pt: Tuple[float, float], poly: Sequence[Sequence[Tuple[float, float]]]) -> bool:
    return bool(poly) and _point_in_ring(pt, poly[0]) and not any(_point_in_ring(pt, h) for h in poly[1:])


def _required_points(polygons: Sequence[Sequence[Sequence[Tuple[float, float]]]],
                     points: Optional[Sequence[Tuple[float, float]]]) -> List[Tuple[float, float]]:
    """The (lon, lat) *points* that lie inside the original polygons (those are the ones a simplification must keep)."""
    return [pt for pt in (points or []) if any(_in_polygon(pt, poly) for poly in polygons)]


def _covers(polygons: Sequence[Sequence[Sequence[Tuple[float, float]]]], required: Sequence[Tuple[float, float]]) -> bool:
    return all(any(_in_polygon(pt, poly) for poly in polygons) for pt in required)


def multipolygon_wkt(polygons: Sequence[Sequence[Sequence[Tuple[float, float]]]], max_chars: int = GBIF_WKT_BUDGET,
                     points: Optional[Sequence[Tuple[float, float]]] = None) -> str:
    """WKT ``MULTIPOLYGON`` (one ``POLYGON`` form when there is a single polygon) simplified until it fits *max_chars*.

    Small polygons (islands) are dropped only when none of *points* ((lon, lat) sites inside the original shape) lies in
    them. Returns the empty string for nothing, when the text cannot be brought within *max_chars*, and when the
    simplified shape would lose one of *points*: the caller then uses the bounding box. Never returns over-budget text."""
    if not polygons:
        return ""
    required = _required_points(polygons, points)

    def build(tol: float) -> Tuple[str, List[List[Ring]]]:
        parts = []
        kept: List[List[Ring]] = []
        for poly in polygons:
            rings = [simplify_ring(r, tol) if tol else list(r) for r in poly]
            rings = [r for r in rings if len(r) >= 3]
            if not rings:
                continue
            if tol and _area(rings[0]) < tol * tol and not any(_in_polygon(pt, poly) for pt in required):
                continue
            kept.append(rings)
            parts.append(_wkt(rings)[len("POLYGON"):])
        if not parts:
            return "", []
        return ("POLYGON" + parts[0] if len(parts) == 1 else "MULTIPOLYGON(" + ", ".join(parts) + ")"), kept

    tol = 0.0
    text, kept = build(0.0)
    for _ in range(40):
        if len(text) <= max_chars:
            if tol and required and not _covers(kept, required):
                return ""
            return text
        tol = 0.005 if tol == 0 else tol * 1.6
        text, kept = build(tol)
        if not text:
            break
    return ""


def _n(v: float) -> str:
    return ("%.4f" % v).rstrip("0").rstrip(".") or "0"


# ------------------------------------------------------------------------------------------------ automatic region

def auto_region(points: Sequence[Any], *, margin_deg: Optional[float] = None) -> Optional[Region]:
    """The estimated default: the generous box the Plausibility page derives from the sample points
    (:func:`fillet.wizard.metasites.derive`); None when no sample has coordinates."""
    from . import metasites
    kw = {} if margin_deg is None else {"margin_deg": margin_deg}
    d = metasites.derive(points, **kw)
    if d.bbox is None:
        return None
    return Region(kind=KIND_BBOX, bbox=tuple(d.bbox), realm="both", source=SOURCE_AUTO, name="Estimated default")      # type: ignore[arg-type]


def region_for_run(manual: Optional[Region]) -> Optional[Region]:
    """The region a run uses: only a manual region (an automatic one is a suggestion; per-sample point + radius stays)."""
    return manual if manual is not None and manual.is_manual() and not manual.problems_blocking() else None



# ------------------------------------------------------------------------------------------------ files

def dumps_regions(regions: Sequence[Region]) -> str:
    return json.dumps({"version": FILE_VERSION, "regions": [r.to_dict() for r in regions]}, indent=1, sort_keys=True)


def loads_regions(text: str) -> List[Region]:
    data = json.loads(text)
    if not isinstance(data, dict) or "regions" not in data:
        raise ValueError("not a Fillet regions file (no 'regions' list)")
    return [Region.from_dict(d) for d in data["regions"]]


def load_regions(path: str) -> List[Region]:
    with open(path, "r", encoding="utf-8") as fh:
        return loads_regions(fh.read())


def region_from_file(path: str) -> Region:
    """The region a run uses from a ``regions.json``: the first one without blocking problems.

    Raises ValueError (also for bad JSON) when the file holds no usable region; OSError when it cannot be read."""
    try:
        regions = load_regions(path)
    except json.JSONDecodeError as exc:
        raise ValueError("not valid JSON (%s)" % exc)
    if not regions:
        raise ValueError("the file holds no region")
    for region in regions:
        if not region.problems_blocking():
            return region
    raise ValueError(" ".join(regions[0].problems_blocking()))


# ------------------------------------------------------------------------------------------------ geo snapshot

def site_geo_snapshot(samples: Sequence[Dict[str, Any]], regions: Sequence[Region]) -> Dict[str, Any]:
    """The versioned ``site_geo_json`` snapshot stored in the ``.fillet`` meta table (see the W201 notes)."""
    return {"version": 1, "samples": [dict(s) for s in samples], "regions": [r.to_dict() | {"signature": r.signature()} for r in regions]}
