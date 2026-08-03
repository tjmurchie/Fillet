"""Offline lat/lon -> country/continent tagging for the built-in palaeo-database ETL
pipeline (Phase B of ``~/.claude/plans/built-in-palaeo-database.md``).

Used ONLY at ETL/build time (when normalizing a source's raw records into
``palaeo_db.PalaeoRecord``s) -- never bundled into the Fillet package or queried live at
classify-time. This deliberately keeps the ~7 MB simplified country-boundary file and the
``shapely`` dependency out of Fillet's runtime install; only the tools that build the
bundled palaeo database need them.

Data source: geoBoundaries (CC-BY 4.0, https://www.geoboundaries.org/) -- confirmed safe to
use for this purpose, unlike GADM (which carries a non-commercial/redistribution-restricted
license and is NOT safe to bundle into this AGPL tool). geoBoundaries' combined CGAZ
(Comprehensive Global Administrative Zones) ADM0 file provides one polygon per country;
simplified locally (shapely ``simplify(tolerance=0.02, preserve_topology=True)``, ~2 km at the
equator) to shrink a 401 MB full-detail download to ~7 MB -- consistent with this project's
existing coarse-approximation philosophy for geographic plausibility scoring (see
``plausibility.py``'s own documented bbox-tiering limitation).

Continent labels come from geoBoundaries' own per-country metadata (the ``Continent`` field
in its ``/api/current/gbOpen/ALL/ADM0/`` endpoint), not re-derived -- this uses UN
geoscheme-style regions ("Northern America", "Latin America and the Caribbean", "Africa",
"Europe", "Asia", "Oceania"), which callers should treat as the canonical continent
vocabulary for this module rather than inventing another one.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, Optional, Tuple

try:
    from shapely.geometry import Point, shape
    from shapely.strtree import STRtree
except ImportError:  # pragma: no cover - only exercised when shapely isn't installed
    Point = None  # type: ignore
    shape = None  # type: ignore
    STRtree = None  # type: ignore


class CountryGeocoder:
    """Offline point -> (country_iso3, country_name, continent) lookup.

    Raises ImportError at construction time (not at import time) if ``shapely`` isn't
    installed -- this module is only ever imported by ETL tooling, so a clear error at the
    point of actual use is more helpful than a silent no-op.
    """

    def __init__(self, boundaries_geojson_path: str | Path, metadata_json_path: str | Path):
        if shape is None:
            raise ImportError(
                "CountryGeocoder requires the 'shapely' package (ETL-tooling-only "
                "dependency, not part of Fillet's runtime install) -- pip install shapely"
            )
        boundaries_geojson_path = Path(boundaries_geojson_path)
        metadata_json_path = Path(metadata_json_path)

        with open(metadata_json_path, encoding="utf-8") as fh:
            meta = json.load(fh)
        self._continent_by_iso3: Dict[str, str] = {
            m["boundaryISO"]: m.get("Continent") or "" for m in meta if m.get("boundaryISO")
        }

        with open(boundaries_geojson_path, encoding="utf-8") as fh:
            fc = json.load(fh)
        self._geoms = []
        self._iso3_by_geom_id: Dict[int, str] = {}
        self._name_by_iso3: Dict[str, str] = {}
        for feat in fc["features"]:
            iso3 = feat["properties"].get("iso3") or feat["properties"].get("shapeGroup")
            name = feat["properties"].get("name") or feat["properties"].get("shapeName")
            geom = shape(feat["geometry"])
            self._geoms.append(geom)
            self._iso3_by_geom_id[id(geom)] = iso3
            self._name_by_iso3[iso3] = name
        self._tree = STRtree(self._geoms)

    def lookup(self, lat: float, lon: float) -> Tuple[Optional[str], Optional[str], Optional[str]]:
        """Returns (country_iso3, country_name, continent), each None if *lat*/*lon*
        doesn't fall within any known country polygon (e.g. open ocean, or a coordinate
        error) -- callers must treat this as "couldn't determine," not as evidence the
        record is implausible."""
        pt = Point(lon, lat)
        candidate_idxs = self._tree.query(pt)
        for idx in candidate_idxs:
            geom = self._geoms[idx]
            if geom.contains(pt) or geom.intersects(pt):
                iso3 = self._iso3_by_geom_id[id(geom)]
                name = self._name_by_iso3.get(iso3)
                continent = self._continent_by_iso3.get(iso3) or None
                return iso3, name, continent
        return None, None, None
