"""Level of detail for the Map step (no Qt): which data to draw at which zoom, for every layer.

``scale`` is the map's zoom in screen pixels per degree (about 2.3 for the whole world in a 800 px wide view, 900 at the
maximum zoom). The bundled data always work offline; finer data come from optional packs (Natural Earth GeoJSON, see
:mod:`fillet.wizard.maptiles`) that are used only once they are in the cache or bundled, and from Terrarium elevation
tiles. The choices below are pure functions of the zoom (and of which files exist), so the widget and the tests share them.

======================  ==========================================================================================
layer                   tiers (zoom at which the finer data take over)
======================  ==========================================================================================
land                    110m (bundled) -> 50m (bundled, from 8 px/deg) -> 10m (pack, from 40 px/deg)
political boundaries    110m (bundled) -> 50m (pack, from 8) -> 10m (pack, from 40)
states and provinces    50m (pack, from 6) -> 10m (pack, from 40); nothing bundled
major roads             10m (pack, from 10); nothing bundled
cities                  bundled list (3 importance tiers, label density grows with zoom) -> Natural Earth populated
                        places (pack, from 14 px/deg)
elevation / bathymetry  bundled ETOPO1 0.25 degrees -> Terrarium tiles (online), zoom level from the view scale
======================  ==========================================================================================
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, NamedTuple, Optional, Sequence, Tuple

from . import maptiles
from . import sitemap_data as md

LAYER_STATES = md.LAYER_STATES
LAYER_ROADS = md.LAYER_ROADS

TILE_MIN_ZOOM = 3                 # below this the bundled 0.25 degree grid is as fine as a tile (0.18 degree at zoom 3)
TILE_MAX_ZOOM = 12
MAX_TILES_PER_VIEW = 40
LAND_ROAD_SECONDARY_SCALE = 25.0


class Tier(NamedTuple):
    min_scale: float
    filename: str
    pack: Optional[str]           # None: ships with Fillet; else the maptiles.NE_PACKS key that supplies the file
    label: str


VECTOR_TIERS: Dict[str, Tuple[Tier, ...]] = {
    md.LAYER_LAND: (Tier(0.0, "ne_110m_land.geojson", None, "110m"),
                    Tier(8.0, "ne_50m_land.geojson", None, "50m"),
                    Tier(40.0, "ne_10m_land.geojson", "ne_10m_land", "10m")),
    md.LAYER_COUNTRIES: (Tier(0.0, "ne_110m_countries.geojson", None, "110m"),
                         Tier(8.0, "ne_50m_countries.geojson", "ne_50m_countries", "50m"),
                         Tier(40.0, "ne_10m_countries.geojson", "ne_10m_countries", "10m")),
    LAYER_STATES: (Tier(6.0, "ne_50m_states.geojson", "ne_50m_states", "50m"),
                   Tier(40.0, "ne_10m_states.geojson", "ne_10m_states", "10m")),
    LAYER_ROADS: (Tier(10.0, "ne_10m_roads.geojson", "ne_10m_roads", "10m"),),
    md.LAYER_PLACES: (Tier(14.0, "ne_10m_places.geojson", "ne_10m_places", "10m"),),
}

# ------------------------------------------------------------------------------------------------ vector tiers

def tier_file(tier: Tier, cache: Optional[maptiles.DiskCache] = None) -> Optional[Path]:
    """The file that holds a tier's data, or ``None``: the bundled copy, else the cached pack download."""
    bundled = md.DATA_DIR / tier.filename
    if bundled.is_file():
        return bundled
    if tier.pack and cache is not None:
        key = maptiles.VectorPackProvider().cache_key(tier.pack)
        p = cache.path(key)
        if p.is_file():
            cache.touch(key)                      # a pack in use is "recently used": tile traffic must not evict it first
            return p
    return None


def tiers_for(layer: str) -> Tuple[Tier, ...]:
    return VECTOR_TIERS.get(layer, ())


def resolve_tier(layer: str, scale: float, cache: Optional[maptiles.DiskCache] = None) -> Optional[Tuple[Tier, Path]]:
    """The finest tier available for *layer* at *scale*: ``(tier, file)``, or ``None`` when no data are available."""
    for tier in sorted(tiers_for(layer), key=lambda t: -t.min_scale):
        if tier.min_scale <= scale:
            f = tier_file(tier, cache)
            if f is not None:
                return tier, f
    return None


def wanted_pack(layer: str, scale: float, cache: Optional[maptiles.DiskCache] = None) -> Optional[str]:
    """The pack to download for *layer* at *scale*: the finest tier the zoom calls for whose file is missing, provided no
    finer tier is available already; ``None`` when nothing is missing."""
    for tier in sorted(tiers_for(layer), key=lambda t: -t.min_scale):
        if tier.min_scale <= scale:
            if tier_file(tier, cache) is not None:
                return None
            if tier.pack:
                return tier.pack
    return None


def tier_label(layer: str, scale: float, cache: Optional[maptiles.DiskCache] = None) -> str:
    got = resolve_tier(layer, scale, cache)
    return got[0].label if got else ""


# ------------------------------------------------------------------------------------------------ lines and places

def load_lines(path: Path) -> List[Tuple[str, List[Tuple[float, float]]]]:
    """Polylines ``(type, [(lon, lat), ...])`` of a GeoJSON file (empty when it cannot be read)."""
    return list(_load_lines(str(path)))


_LINE_CACHE: Dict[str, Tuple[Tuple[str, Tuple[Tuple[float, float], ...]], ...]] = {}


def _load_lines(path: str):
    if path in _LINE_CACHE:
        return _LINE_CACHE[path]
    out: List[Tuple[str, Tuple[Tuple[float, float], ...]]] = []
    try:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        for f in data.get("features", []):
            geom = f.get("geometry") or {}
            kind = str((f.get("properties") or {}).get("type", ""))
            if geom.get("type") == "LineString":
                parts = [geom["coordinates"]]
            elif geom.get("type") == "MultiLineString":
                parts = geom["coordinates"]
            else:
                continue
            for part in parts:
                pts = tuple((float(c[0]), float(c[1])) for c in part if len(c) >= 2)
                if len(pts) >= 2:
                    out.append((kind, pts))
    except (OSError, ValueError, KeyError, TypeError):
        out = []
    if len(_LINE_CACHE) > 4:
        _LINE_CACHE.clear()
    _LINE_CACHE[path] = tuple(out)
    return _LINE_CACHE[path]


def road_visible(kind: str, scale: float) -> bool:
    """Major highways always (the layer starts at its first tier); secondary highways only when zoomed in."""
    return kind != "Secondary Highway" or scale >= LAND_ROAD_SECONDARY_SCALE


def _place_tier(pop: float) -> int:
    return 4 if pop >= 1_000_000 else 5 if pop >= 200_000 else 6


def load_pack_places(path: Path, known: Optional[Sequence[md.Place]] = None) -> List[md.Place]:
    """Natural Earth populated places as :class:`~fillet.wizard.sitemap_data.Place` (tiers 4-6), without those already in
    *known* (same name within about 0.3 degree)."""
    seen = {(p.name.lower(), round(p.lat, 0), round(p.lon, 0)) for p in (known or ())}
    names = {p.name.lower(): p for p in (known or ())}
    out: List[md.Place] = []
    try:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
    except (OSError, ValueError):
        return out
    for f in data.get("features", []):
        try:
            props = f.get("properties") or {}
            lon, lat = (float(v) for v in f["geometry"]["coordinates"][:2])
            name = str(props.get("name", ""))
            if not name:
                continue
            old = names.get(name.lower())
            if old is not None and abs(old.lat - lat) < 0.3 and abs(old.lon - lon) < 0.3:
                continue
            if (name.lower(), round(lat, 0), round(lon, 0)) in seen:
                continue
            pop = float(props.get("pop_max") or 0)
            capital = "capital" in str(props.get("featurecla", "")).lower()
            out.append(md.Place(name, str(props.get("adm0name", "")), lat, lon, "capital" if capital else "city",
                                min(_place_tier(pop), 6) if not capital else 4))
        except (KeyError, TypeError, ValueError, IndexError):
            continue
    return out


# ------------------------------------------------------------------------------------------------ elevation tiles

def tile_zoom(scale: float, max_zoom: int = TILE_MAX_ZOOM) -> int:
    """Terrarium zoom level whose tile pixels are about one screen pixel at *scale* (px/deg); below
    :data:`TILE_MIN_ZOOM` the answer is 0 meaning "use the bundled grid"."""
    if scale <= 0:
        return 0
    z = int(round(math.log2(scale * 360.0 / 256.0)))
    if z < TILE_MIN_ZOOM:
        return 0
    return min(z, max_zoom, TILE_MAX_ZOOM)


def view_online_zoom(view_bbox: Sequence[float], limit_km: float = maptiles.ONLINE_LIMIT_DEFAULT_KM,
                     max_zoom: int = TILE_MAX_ZOOM) -> int:
    """The finest zoom at which online tiles may be requested anywhere in *view_bbox* under the privacy limit (the
    poleward-most latitude of the view decides, because tiles are narrowest there)."""
    s, n = float(view_bbox[1]), float(view_bbox[3])
    return maptiles.max_online_zoom(max(abs(s), abs(n)), limit_km, max_zoom)


def choose_tiles(view_bbox: Sequence[float], scale: float, max_tiles: int = MAX_TILES_PER_VIEW,
                 max_zoom: int = TILE_MAX_ZOOM, limit_km: Optional[float] = None) -> List[Tuple[int, int, int]]:
    """The tiles to show for a view: the wanted zoom, lowered until the view needs at most *max_tiles* of them. With
    *limit_km* the zoom is also capped by the online privacy limit (:func:`view_online_zoom`)."""
    if limit_km is not None:
        max_zoom = min(max_zoom, view_online_zoom(view_bbox, limit_km, max_zoom))
    z = tile_zoom(scale, max_zoom)
    while z >= TILE_MIN_ZOOM:
        cover = maptiles.tiles_for_view(view_bbox, z, max_tiles=10 ** 6)
        if 0 < len(cover) <= max_tiles:
            return cover
        z -= 1
    return []


def terrarium_heights(rgb):
    """Heights in metres from a ``(h, w, 3+)`` uint8 terrain-RGB array: ``R * 256 + G + B / 256 - 32768``."""
    import numpy as np
    a = np.asarray(rgb, dtype=np.float32)
    return a[..., 0] * 256.0 + a[..., 1] + a[..., 2] / 256.0 - 32768.0


def tile_to_equirect(heights, z: int, y: int):
    """Resample a web-mercator tile's height array to equal steps of latitude (rows) so it can be stretched over the tile's
    (west, south, east, north) box on an equirectangular map. Columns are unchanged (longitude is linear in both)."""
    import numpy as np
    h = heights.shape[0]
    west, south, east, north = maptiles.tile_bounds(z, 0, y)
    lats = north - (np.arange(h, dtype=np.float64) + 0.5) / h * (north - south)
    n = 2.0 ** z
    merc = (1.0 - np.arcsinh(np.tan(np.radians(lats))) / math.pi) / 2.0 * n * h - y * h
    rows = np.clip(np.floor(merc).astype(int), 0, h - 1)
    return heights[rows, :]


def render_tile_rgb(heights, z: int, y: int):
    """Shaded hypsometric tint for a height array already resampled by :func:`tile_to_equirect`: ``(h, w, 3)`` uint8."""
    import numpy as np
    west, south, east, north = maptiles.tile_bounds(z, 0, y)
    h, w = heights.shape
    z32 = heights.astype(np.float32)
    dlat_m = 111320.0 * (north - south) / h
    lat_mid = np.linspace(north, south, h)
    dlon_m = np.maximum(111320.0 * (360.0 / 2.0 ** z) / w * np.cos(np.radians(lat_mid)), 1.0)[:, None]
    de = np.gradient(z32, axis=1) / (2.0 * dlon_m) * 3.0
    dn = -np.gradient(z32, axis=0) / (2.0 * dlat_m) * 3.0               # rows run north to south
    az, alt = math.radians(315.0), math.radians(45.0)
    norm = np.sqrt(de * de + dn * dn + 1.0)
    shade = np.clip((-de * math.cos(alt) * math.sin(az) - dn * math.cos(alt) * math.cos(az) + math.sin(alt)) / norm, 0, 1)
    k = np.clip(shade / math.sin(alt), 0.45, 1.35)[..., None]
    land = z32 > 0
    land_rgb = md._tint(np.where(land, z32, 0).astype(np.float32), md.LAND_STOPS)
    ocean_rgb = md._tint(np.where(land, 0, -z32).astype(np.float32), md.OCEAN_STOPS)
    return np.ascontiguousarray(np.clip(np.where(land[..., None], land_rgb, ocean_rgb) * k, 0, 255).astype(np.uint8))
