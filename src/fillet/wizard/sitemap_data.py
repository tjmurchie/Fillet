"""Qt-free basemap geometry for the site map: land outlines, graticule steps and view extents.

Adapted from PalaeoSCOPE's ``scope_figures/basemap_data.py`` (TackleBox, AGPL-3.0-or-later, the same licence as this
project). The land outlines are Natural Earth 1:110m land polygons (public domain, no attribution required), bundled
as ``src/fillet/data/map/ne_110m_land.geojson``; see ``src/fillet/data/map/README.md``.

Everything here is plain tuples and lists, so the map widget and the tests share the same numbers. Conventions:
longitude and latitude in degrees, boxes are ``(min_lon, min_lat, max_lon, max_lat)``, a ring is a list of
``(lon, lat)``. The projection is equirectangular: ``x = lon * PX_PER_DEG`` and ``y = -lat * PX_PER_DEG``.
"""
from __future__ import annotations

import json
import math
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

Ring = List[Tuple[float, float]]
BBox = Tuple[float, float, float, float]

PX_PER_DEG = 10.0
WORLD_EXTENT: BBox = (-180.0, -90.0, 180.0, 90.0)
LAND_GEOJSON = Path(__file__).resolve().parent.parent / "data" / "map" / "ne_110m_land.geojson"
KM_PER_DEGREE_LAT = 111.32          # the figure the table builder uses for its point-to-box conversion

# Candidate graticule steps in degrees, coarse to fine, and the least on-screen distance between two lines.
GRATICULE_STEPS: Tuple[int, ...] = (30, 15, 10, 5, 1)
MIN_GRATICULE_SPACING_PX = 56.0

# Crude continental outlines, used only if the bundled land file is missing or unreadable.
PLACEHOLDER_LAND_RINGS: Dict[str, Ring] = {
    "americas": [(-168.0, 66.0), (-140.0, 70.0), (-95.0, 72.0), (-60.0, 60.0), (-55.0, 47.0), (-80.0, 25.0),
                 (-97.0, 16.0), (-80.0, 8.0), (-60.0, 5.0), (-35.0, -7.0), (-55.0, -35.0), (-70.0, -55.0),
                 (-75.0, -40.0), (-81.0, -5.0), (-105.0, 20.0), (-125.0, 40.0), (-168.0, 66.0)],
    "africa": [(-17.0, 15.0), (-6.0, 35.0), (10.0, 32.0), (32.0, 31.0), (43.0, 12.0), (51.0, 11.0), (40.0, -15.0),
               (33.0, -28.0), (18.0, -35.0), (12.0, -17.0), (9.0, 4.0), (-17.0, 15.0)],
    "eurasia": [(-10.0, 36.0), (0.0, 43.0), (10.0, 55.0), (20.0, 70.0), (60.0, 73.0), (100.0, 75.0), (140.0, 73.0),
                (180.0, 68.0), (170.0, 60.0), (140.0, 45.0), (122.0, 31.0), (110.0, 20.0), (100.0, 10.0),
                (80.0, 8.0), (68.0, 24.0), (50.0, 30.0), (35.0, 32.0), (27.0, 36.0), (-10.0, 36.0)],
    "australia": [(113.0, -22.0), (135.0, -12.0), (142.0, -11.0), (153.0, -29.0), (150.0, -38.0), (131.0, -32.0),
                  (115.0, -34.0), (113.0, -22.0)],
    "antarctica": [(-180.0, -65.0), (-90.0, -70.0), (0.0, -66.0), (90.0, -70.0), (180.0, -65.0), (180.0, -90.0),
                   (-180.0, -90.0), (-180.0, -65.0)],
}


# ------------------------------------------------------------------------------------------- land

def rings_from_geometry(geometry: Dict[str, Any]) -> List[Ring]:
    """Exterior rings of a GeoJSON ``Polygon`` or ``MultiPolygon`` (lake holes are not drawn at this scale)."""
    kind = geometry.get("type")
    if kind == "Polygon":
        polygons = [geometry["coordinates"]]
    elif kind == "MultiPolygon":
        polygons = geometry["coordinates"]
    else:
        return []
    rings: List[Ring] = []
    for polygon in polygons:
        if polygon:
            rings.append([(float(lon), float(lat)) for lon, lat, *_ in polygon[0]])
    return rings


def load_land_rings(path: Optional[Path] = None) -> List[Ring]:
    """Land rings from the bundled Natural Earth file; crude placeholder outlines when it cannot be read."""
    return [list(r) for r in _load_land(str(path or LAND_GEOJSON))]


@lru_cache(maxsize=4)
def _load_land(path: str) -> Tuple[Tuple[Tuple[float, float], ...], ...]:
    try:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        rings: List[Ring] = []
        for feature in data.get("features", []):
            rings.extend(rings_from_geometry(feature.get("geometry") or {}))
        if rings:
            return tuple(tuple(r) for r in rings)
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return tuple(tuple(r) for r in PLACEHOLDER_LAND_RINGS.values())


def is_placeholder(rings: Sequence[Ring]) -> bool:
    """True when *rings* are the crude fallback outlines rather than the bundled land file."""
    return len(rings) == len(PLACEHOLDER_LAND_RINGS) and all(len(r) < 30 for r in rings)


# ------------------------------------------------------------------------------------- projection

def project(lon: float, lat: float, px_per_deg: float = PX_PER_DEG) -> Tuple[float, float]:
    """Scene position of a longitude and latitude."""
    return lon * px_per_deg, -lat * px_per_deg


def unproject(x: float, y: float, px_per_deg: float = PX_PER_DEG) -> Tuple[float, float]:
    """Longitude and latitude of a scene position."""
    return x / px_per_deg, -y / px_per_deg


# -------------------------------------------------------------------------------------- graticule

def graticule_step(px_per_deg: float, min_spacing_px: float = MIN_GRATICULE_SPACING_PX) -> int:
    """Finest step (30, 15, 10, 5 or 1 degrees) whose lines are at least *min_spacing_px* apart; 30 when cramped."""
    for step in reversed(GRATICULE_STEPS):
        if step * px_per_deg >= min_spacing_px:
            return step
    return GRATICULE_STEPS[0]


def graticule_values(step: float, lo: float, hi: float) -> List[int]:
    """Multiples of *step* within ``[lo, hi]``, ascending."""
    if hi < lo:
        lo, hi = hi, lo
    first = int(-(-lo // step))
    last = int(hi // step)
    return [int(k * step) for k in range(first, last + 1)]


def format_lat(deg: float) -> str:
    d = int(round(deg))
    return "0°" if d == 0 else "%d°%s" % (abs(d), "N" if d > 0 else "S")


def format_lon(deg: float) -> str:
    d = int(round(deg))
    return "0°" if d == 0 else "%d°%s" % (abs(d), "E" if d > 0 else "W")


# ------------------------------------------------------------------------------------ boxes, fit

def split_antimeridian(bbox: Sequence[float]) -> List[BBox]:
    """One box for an ordinary box, two for a box that crosses the 180 degree line (``min_lon > max_lon``).

    Latitudes are swapped when inverted and everything is clamped to the world; a non-finite value raises
    ``ValueError``.
    """
    min_lon, min_lat, max_lon, max_lat = (float(v) for v in bbox)
    if not all(math.isfinite(v) for v in (min_lon, min_lat, max_lon, max_lat)):
        raise ValueError("box coordinates must be finite numbers; got %r" % (tuple(bbox),))
    if min_lat > max_lat:
        min_lat, max_lat = max_lat, min_lat
    min_lon, max_lon = (max(-180.0, min(180.0, v)) for v in (min_lon, max_lon))
    min_lat, max_lat = (max(-90.0, min(90.0, v)) for v in (min_lat, max_lat))
    if min_lon > max_lon:
        return [(min_lon, min_lat, 180.0, max_lat), (-180.0, min_lat, max_lon, max_lat)]
    return [(min_lon, min_lat, max_lon, max_lat)]


def fit_extent(boxes: Iterable[Sequence[float]], pad_frac: float = 0.06, min_span_deg: float = 4.0) -> Optional[BBox]:
    """Padded extent that contains every box (both parts of a dateline box), clamped to the world.

    ``None`` when there is no usable box. Each axis spans at least *min_span_deg* so a tiny box never zooms the view
    in absurdly far.
    """
    parts: List[BBox] = []
    for box in boxes:
        try:
            parts.extend(split_antimeridian(box))
        except ValueError:
            continue
    if not parts:
        return None
    lo_lon, lo_lat = min(p[0] for p in parts), min(p[1] for p in parts)
    hi_lon, hi_lat = max(p[2] for p in parts), max(p[3] for p in parts)
    pad_lon, pad_lat = (hi_lon - lo_lon) * pad_frac, (hi_lat - lo_lat) * pad_frac
    lo_lon, hi_lon, lo_lat, hi_lat = lo_lon - pad_lon, hi_lon + pad_lon, lo_lat - pad_lat, hi_lat + pad_lat
    if hi_lon - lo_lon < min_span_deg:
        mid = (hi_lon + lo_lon) / 2
        lo_lon, hi_lon = mid - min_span_deg / 2, mid + min_span_deg / 2
    if hi_lat - lo_lat < min_span_deg:
        mid = (hi_lat + lo_lat) / 2
        lo_lat, hi_lat = mid - min_span_deg / 2, mid + min_span_deg / 2
    return (max(-180.0, lo_lon), max(-90.0, lo_lat), min(180.0, hi_lon), min(90.0, hi_lat))


def fit_scale(extent: BBox, viewport_w: float, viewport_h: float, px_per_deg: float = PX_PER_DEG,
              gutter_px: Tuple[float, float, float, float] = (0.0, 0.0, 0.0, 0.0)) -> float:
    """View scale (a multiplier on *px_per_deg*) at which *extent* just fits the viewport, leaving *gutter_px*
    (left, top, right, bottom) free for labels."""
    span_lon = max(extent[2] - extent[0], 1e-6)
    span_lat = max(extent[3] - extent[1], 1e-6)
    avail_w = max(viewport_w - gutter_px[0] - gutter_px[2], 1.0)
    avail_h = max(viewport_h - gutter_px[1] - gutter_px[3], 1.0)
    return min(avail_w / (span_lon * px_per_deg), avail_h / (span_lat * px_per_deg))


def radius_degrees(lat: float, radius_km: float) -> Tuple[float, float]:
    """Half-width and half-height in degrees of the circle of *radius_km* around latitude *lat*.

    Uses the same approximation as the table builder's point-to-box conversion, so the drawn circle matches the box
    the command searches.
    """
    dlat = radius_km / KM_PER_DEGREE_LAT
    dlon = radius_km / (KM_PER_DEGREE_LAT * max(math.cos(math.radians(lat)), 1e-6))
    return dlon, dlat


# ------------------------------------------------------------------------------------ map layers
# Optional layers drawn over the land: countries, ecoregions, a shaded relief image and places. Each loader returns
# empty data when its bundled file is missing, so a layer can fail without taking the map down.

LAYER_LAND = "land"
LAYER_COUNTRIES = "countries"
LAYER_ECOREGIONS = "ecoregions"
LAYER_ELEVATION = "elevation"
LAYER_PLACES = "places"
LAYER_STATES = "states"
LAYER_ROADS = "roads"

# (key, checkbox label, tooltip, on by default)
LAYER_INFO: Tuple[Tuple[str, str, str, bool], ...] = (
    (LAYER_LAND, "Land", "Land outlines and coastlines; finer outlines load as you zoom in. Source: Natural Earth (public domain).", True),
    (LAYER_COUNTRIES, "Political boundaries",
     "Country borders; hover for the name. Finer borders load as you zoom in. Natural Earth (public domain), "
     "orientation only.", True),
    (LAYER_STATES, "States and provinces",
     "First-level borders (states, provinces). Needs the finer online data (Layers > fetch setting); empty offline "
     "unless the data are cached. Natural Earth (public domain).", False),
    (LAYER_ECOREGIONS, "Ecoregions",
     "Terrestrial ecoregions by biome; hover for the name. Bundled data cover land north of about 30 degrees N plus Antarctic "
     "ice. RESOLVE Ecoregions 2017 (CC BY 4.0), after WWF.", False),
    (LAYER_ELEVATION, "Elevation and bathymetry",
     "Shaded relief: land by height, ocean by depth. Bundled 0.25 degree grid (about 28 km); finer tiles load as you "
     "zoom in when online. ETOPO1 (public domain); tiles: AWS Terrain Tiles.", False),
    (LAYER_ROADS, "Major roads",
     "Major and secondary highways from Natural Earth (public domain). Shown only when zoomed in, and only with the "
     "finer online data (or once cached).", False),
    (LAYER_PLACES, "Capitals and cities",
     "Capitals and major cities; more and more labels appear as you zoom in. Bundled list of about 150 places, more "
     "from Natural Earth when online. Positions approximate.", False),
)
LAYER_KEYS: Tuple[str, ...] = tuple(i[0] for i in LAYER_INFO)


def default_layers() -> Dict[str, bool]:
    return {key: on for key, _label, _tip, on in LAYER_INFO}


DATA_DIR = Path(__file__).resolve().parent.parent / "data" / "map"
COUNTRIES_GEOJSON = DATA_DIR / "ne_110m_countries.geojson"
ECOREGIONS_GEOJSON = DATA_DIR / "wwf_ecoregions_30n.geojson"
ELEVATION_NPZ = DATA_DIR / "etopo1_025deg.npz"
PLACES_CSV = DATA_DIR / "places.csv"

# A polygon is a list of rings (the first is the outline, the rest are holes); a feature is one named region.
Polygon = List[Ring]


class Region:
    """A named area (country or ecoregion): its polygons, bounding box and the properties of the source file."""

    __slots__ = ("name", "props", "polygons", "bbox")

    def __init__(self, name: str, props: Dict[str, Any], polygons: List[Polygon]):
        self.name = name
        self.props = props
        self.polygons = polygons
        lons = [lon for poly in polygons for ring in poly[:1] for lon, _ in ring]
        lats = [lat for poly in polygons for ring in poly[:1] for _, lat in ring]
        self.bbox: BBox = (min(lons), min(lats), max(lons), max(lats)) if lons else (0.0, 0.0, 0.0, 0.0)

    def contains(self, lon: float, lat: float) -> bool:
        if not (self.bbox[0] <= lon <= self.bbox[2] and self.bbox[1] <= lat <= self.bbox[3]):
            return False
        return any(point_in_polygon(lon, lat, poly) for poly in self.polygons)

    def __repr__(self) -> str:                                     # pragma: no cover
        return "Region(%r)" % self.name


def point_in_ring(lon: float, lat: float, ring: Sequence[Tuple[float, float]]) -> bool:
    """Even-odd ray cast: True when the point is inside the closed *ring*."""
    inside = False
    n = len(ring)
    j = n - 1
    for i in range(n):
        xi, yi = ring[i][0], ring[i][1]
        xj, yj = ring[j][0], ring[j][1]
        if (yi > lat) != (yj > lat) and lon < (xj - xi) * (lat - yi) / (yj - yi) + xi:
            inside = not inside
        j = i
    return inside


def point_in_polygon(lon: float, lat: float, polygon: Sequence[Sequence[Tuple[float, float]]]) -> bool:
    """Inside the outline and outside every hole."""
    if not polygon or not point_in_ring(lon, lat, polygon[0]):
        return False
    return not any(point_in_ring(lon, lat, hole) for hole in polygon[1:])


def _polygons_from_geometry(geometry: Dict[str, Any]) -> List[Polygon]:
    kind = geometry.get("type")
    if kind == "Polygon":
        raw = [geometry["coordinates"]]
    elif kind == "MultiPolygon":
        raw = geometry["coordinates"]
    else:
        return []
    return [[[(float(c[0]), float(c[1])) for c in ring] for ring in poly] for poly in raw if poly]


@lru_cache(maxsize=8)
def _load_regions(path: str, name_key: str) -> Tuple[Region, ...]:
    try:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        out: List[Region] = []
        for feature in data.get("features", []):
            props = feature.get("properties") or {}
            polys = _polygons_from_geometry(feature.get("geometry") or {})
            if polys:
                out.append(Region(str(props.get(name_key) or props.get("NAME") or ""), props, polys))
        return tuple(out)
    except (OSError, ValueError, KeyError, TypeError, IndexError):
        return ()


def load_countries(path: Optional[Path] = None) -> List[Region]:
    """Natural Earth countries (empty when the bundled file cannot be read)."""
    return list(_load_regions(str(path or COUNTRIES_GEOJSON), "name"))


def load_ecoregions(path: Optional[Path] = None) -> List[Region]:
    """WWF ecoregions (empty when the bundled file cannot be read). ``props`` has ``realm`` and ``biome``."""
    return list(_load_regions(str(path or ECOREGIONS_GEOJSON), "name"))


def region_at(regions: Sequence[Region], lon: float, lat: float) -> Optional[Region]:
    """First region containing the point, or ``None``."""
    for region in regions:
        if region.contains(lon, lat):
            return region
    return None


def biome_hue(biome: str) -> int:
    """Stable hue (0-359) for a biome name, so the same biome always has the same colour."""
    h = 2166136261
    for ch in biome.encode("utf-8"):
        h = ((h ^ ch) * 16777619) & 0xFFFFFFFF
    return (h * 137) % 360


# ------------------------------------------------------------------------------------------ places
class Place:
    __slots__ = ("name", "country", "lat", "lon", "kind", "tier")

    def __init__(self, name: str, country: str, lat: float, lon: float, kind: str, tier: int):
        self.name, self.country, self.lat, self.lon, self.kind, self.tier = name, country, lat, lon, kind, tier

    def __repr__(self) -> str:                                     # pragma: no cover
        return "Place(%r)" % self.name


# Least view scale (pixels per degree) at which a place of each tier gets a dot and a label.
# Tiers 1-3 are the bundled list; 4-6 are Natural Earth populated places from the optional detail pack (see maplod).
PLACE_DOT_SCALE = {1: 1.0, 2: 3.0, 3: 8.0, 4: 14.0, 5: 26.0, 6: 44.0}
PLACE_LABEL_SCALE = {1: 2.5, 2: 6.0, 3: 14.0, 4: 22.0, 5: 40.0, 6: 70.0}


def load_places(path: Optional[Path] = None) -> List[Place]:
    """Capitals and major cities from the bundled CSV (empty when it cannot be read)."""
    return list(_load_places(str(path or PLACES_CSV)))


@lru_cache(maxsize=4)
def _load_places(path: str) -> Tuple[Place, ...]:
    import csv
    try:
        with open(path, "r", encoding="utf-8", newline="") as fh:
            lines = [ln for ln in fh if ln.strip() and not ln.startswith("#")]
        out: List[Place] = []
        for row in csv.DictReader(lines):
            try:
                out.append(Place(row["name"], row["country"], float(row["lat"]), float(row["lon"]),
                                 row["kind"], int(row["tier"])))
            except (KeyError, ValueError, TypeError):
                continue
        return tuple(out)
    except OSError:
        return ()


def visible_places(places: Sequence[Place], scale: float, labels: bool = False) -> List[Place]:
    """Places to draw at *scale* (pixels per degree), most important first; with *labels* only those that get a name."""
    table = PLACE_LABEL_SCALE if labels else PLACE_DOT_SCALE
    shown = [p for p in places if scale >= table.get(p.tier, 99.0)]
    shown.sort(key=lambda p: (p.tier, 0 if p.kind == "capital" else 1))
    return shown


# ------------------------------------------------------------------------------------- elevation
# Hypsometric tints: (metres above sea level or depth below it, RGB).
LAND_STOPS = [(0, (96, 150, 92)), (200, (150, 190, 105)), (500, (214, 214, 130)), (1000, (205, 170, 105)),
              (2000, (170, 125, 80)), (3500, (135, 100, 75)), (5000, (190, 180, 175)), (7000, (250, 250, 250))]
OCEAN_STOPS = [(0, (170, 215, 240)), (200, (140, 195, 232)), (1000, (100, 160, 215)), (2500, (66, 120, 187)),
               (4000, (40, 85, 155)), (6000, (22, 52, 112)), (11000, (10, 25, 70))]
ELEVATION_CELL_DEG = 0.25


def elevation_available() -> bool:
    """True when numpy is importable and the bundled relief grid exists."""
    try:
        import numpy  # noqa: F401
    except ImportError:
        return False
    return ELEVATION_NPZ.is_file()


@lru_cache(maxsize=1)
def _elevation_grid():
    if not elevation_available():
        return None
    import numpy as np
    try:
        with np.load(ELEVATION_NPZ) as npz:
            return np.asarray(npz["elev"], dtype=np.int16)
    except (OSError, ValueError, KeyError):
        return None


def elevation_at(lon: float, lat: float) -> Optional[int]:
    """Nearest-cell height in metres (negative is depth), or ``None`` without data or outside the world."""
    grid = _elevation_grid()
    if grid is None or not (-180.0 <= lon <= 180.0 and -90.0 <= lat <= 90.0):
        return None
    col = min(int(round((lon + 180.0) / ELEVATION_CELL_DEG)), grid.shape[1] - 1)
    row = min(int(round((lat + 90.0) / ELEVATION_CELL_DEG)), grid.shape[0] - 1)
    return int(grid[row, col])


def _hillshade(elev, azimuth_deg: float = 315.0, altitude_deg: float = 45.0, exaggeration: float = 12.0):
    import numpy as np
    z = elev.astype(np.float32)
    lat = np.linspace(-90.0, 90.0, z.shape[0], dtype=np.float32)
    dy = 111320.0 * ELEVATION_CELL_DEG
    dx = np.maximum(dy * np.cos(np.radians(lat)), dy * 0.02)[:, None]
    de = np.gradient(z, axis=1) / (2.0 * dx) * exaggeration
    dn = np.gradient(z, axis=0) / (2.0 * dy) * exaggeration
    norm = np.sqrt(de * de + dn * dn + 1.0)
    az, alt = np.radians(azimuth_deg), np.radians(altitude_deg)
    shade = (-de * np.cos(alt) * np.sin(az) - dn * np.cos(alt) * np.cos(az) + np.sin(alt)) / norm
    return np.clip(shade, 0.0, 1.0)


def _tint(values, stops):
    import numpy as np
    xs = [s[0] for s in stops]
    out = np.empty(values.shape + (3,), dtype=np.float32)
    for ch in range(3):
        out[..., ch] = np.interp(values, xs, [s[1][ch] for s in stops])
    return out


@lru_cache(maxsize=1)
def render_elevation_rgb():
    """Shaded hypsometric tint as an ``(rows, cols, 3)`` uint8 array in image order (row 0 = north), or ``None``."""
    import numpy as np
    grid = _elevation_grid()
    if grid is None:
        return None
    k = np.clip(_hillshade(grid) / float(np.sin(np.radians(45.0))), 0.45, 1.35)[..., None]
    land = grid > 0
    land_rgb = _tint(np.where(land, grid, 0).astype(np.float32), LAND_STOPS)
    ocean_rgb = _tint(np.where(land, 0, -grid).astype(np.float32), OCEAN_STOPS)
    rgb = np.clip(np.where(land[..., None], land_rgb, ocean_rgb) * k, 0, 255).astype(np.uint8)
    return np.ascontiguousarray(rgb[::-1])


def elevation_extent() -> BBox:
    """Longitude and latitude extent of the relief image: the grid is cell-centred, so it reaches half a cell further."""
    h = ELEVATION_CELL_DEG / 2.0
    return (-180.0 - h, -90.0 - h, 180.0 + h, 90.0 + h)
