"""Reader for the map data the wizard's Map step saves (no Qt): the hook for the browser map window and the ``.fillet`` file.

What the Map step stores, and where
-----------------------------------
* **Sample points** are the ``latitude`` / ``longitude`` columns of the sample sheet (decimal degrees, WGS84), with the sample id
  and the optional ``age_years`` column.
* **The plausibility search area** is a *region*: ``<run name>.plausibility_region.json`` next to the launch script, also what
  *Save region...* writes (``regions.json``, ``{"version": 1, "regions": [...]}``; see :mod:`fillet.wizard.regionmodel`). A region
  holds its ``kind`` (``bbox`` or ``polygon``), ``bbox`` or ``rings`` as ``[lon, lat]`` pairs, ``realm`` (``terrestrial``,
  ``marine`` or ``both``), ``coastal_buffer_km``, the realm-cut ``mask`` rings (when the realm is not ``both``), ``source``
  (``auto`` or ``manual``), ``name``, ``scope``.
* **The site snapshot** (``site_geo_json``) is the single versioned JSON document the browser window will read and a later phase
  will store in the ``meta`` table of the ``.fillet`` file::

      {"version": 1,
       "samples": [{"name": "A51", "lat": 64.06, "lon": -139.43, "age_years": 12000.0}, ...],
       "regions": [<region dict as above> + {"signature": "<12 hex>"}]}

  ``signature`` is the hash that is part of the plausibility cache key, so the browser can tell which cached table belongs to
  which region. Unknown keys are ignored, so the format can grow (readers must accept ``version`` 1 documents with extra keys).

:func:`load_site_geo` reads any of: a snapshot (text, dict or ``.json`` file), a plain ``regions.json``, or a ``.fillet`` file
(the ``site_geo_json`` row of its ``meta`` table; ``None`` when the file has no such row yet). Writing the snapshot into the
``.fillet`` file and showing it in the browser are later phases; nothing here changes how a run is classified.
"""
from __future__ import annotations

import csv
import json
import os
import sqlite3
from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple, Union

from . import regionmodel as rm

SNAPSHOT_VERSION = 1
META_KEY = "site_geo_json"
SNAPSHOT_FILE_SUFFIX = ".site_geo.json"

_NAME_COLUMNS = ("sample", "sample_id", "sample id", "sampleid", "library", "library_id", "name")
_LAT_COLUMNS = ("latitude", "lat")
_LON_COLUMNS = ("longitude", "lon", "long", "lng")
_AGE_COLUMNS = ("age_years", "age", "age_yr", "age_bp")


@dataclass
class GeoSample:
    name: str
    lat: float
    lon: float
    age_years: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        d: Dict[str, Any] = {"name": self.name, "lat": round(self.lat, 5), "lon": round(self.lon, 5)}
        if self.age_years is not None:
            d["age_years"] = self.age_years
        return d


@dataclass
class SiteGeo:
    """Sample points and search-area regions of a run, as the browser map window will draw them."""

    samples: List[GeoSample] = field(default_factory=list)
    regions: List[rm.Region] = field(default_factory=list)
    version: int = SNAPSHOT_VERSION

    def region(self) -> Optional[rm.Region]:
        """The region a run uses: the first manual one without blocking problems, else the first usable one."""
        usable = [r for r in self.regions if not r.problems_blocking()]
        for r in usable:
            if r.is_manual():
                return r
        return usable[0] if usable else None

    def extent(self, pad_deg: float = 0.0) -> Optional[Tuple[float, float, float, float]]:
        """Box ``(west, south, east, north)`` around every sample and region (dateline crossings are not merged)."""
        lons = [s.lon for s in self.samples]
        lats = [s.lat for s in self.samples]
        for r in self.regions:
            box = r.geometry_bbox()
            if box is not None and box[0] <= box[2]:
                lons += [box[0], box[2]]
                lats += [box[1], box[3]]
        if not lons:
            return None
        return (max(-180.0, min(lons) - pad_deg), max(-90.0, min(lats) - pad_deg),
                min(180.0, max(lons) + pad_deg), min(90.0, max(lats) + pad_deg))

    def to_dict(self) -> Dict[str, Any]:
        return rm.site_geo_snapshot([s.to_dict() for s in self.samples], self.regions)

    def dumps(self) -> str:
        return json.dumps(self.to_dict(), indent=1, sort_keys=True)


def _num(value: Any) -> Optional[float]:
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    return v if v == v and abs(v) != float("inf") else None


def sample_from_dict(d: Dict[str, Any]) -> Optional[GeoSample]:
    lat, lon = _num(d.get("lat", d.get("latitude"))), _num(d.get("lon", d.get("longitude")))
    if lat is None or lon is None or not (-90.0 <= lat <= 90.0 and -180.0 <= lon <= 180.0):
        return None
    return GeoSample(str(d.get("name", d.get("sample", ""))), lat, lon, _num(d.get("age_years")))


def from_dict(data: Dict[str, Any]) -> SiteGeo:
    """A :class:`SiteGeo` from a snapshot dict, or from a plain regions file (no samples). Raises ``ValueError`` for anything
    else, and for a snapshot from a newer format version."""
    if not isinstance(data, dict):
        raise ValueError("not a Fillet site-geo document")
    version = data.get("version", SNAPSHOT_VERSION)
    if not isinstance(version, int) or version > SNAPSHOT_VERSION:
        raise ValueError("site-geo version %r is newer than this Fillet understands (%d)" % (version, SNAPSHOT_VERSION))
    if "regions" not in data and "samples" not in data:
        raise ValueError("not a Fillet site-geo or regions file (no 'regions' or 'samples')")
    samples = [s for s in (sample_from_dict(x) for x in (data.get("samples") or []) if isinstance(x, dict)) if s is not None]
    regions = [rm.Region.from_dict(x) for x in (data.get("regions") or []) if isinstance(x, dict)]
    return SiteGeo(samples=samples, regions=regions, version=version)


def loads(text: str) -> SiteGeo:
    try:
        return from_dict(json.loads(text))
    except json.JSONDecodeError as exc:
        raise ValueError("not valid JSON (%s)" % exc)


def _is_sqlite(path: str) -> bool:
    try:
        with open(path, "rb") as fh:
            return fh.read(16).startswith(b"SQLite format 3")
    except OSError:
        return False


def read_fillet_meta(path: Union[str, "os.PathLike[str]"]) -> Optional[SiteGeo]:
    """The site snapshot stored in a ``.fillet`` file's ``meta`` table, or ``None`` when it has none (older files)."""
    con = sqlite3.connect("file:%s?mode=ro" % os.fspath(path), uri=True)
    try:
        row = con.execute("SELECT value FROM meta WHERE key=?", (META_KEY,)).fetchone()
    except sqlite3.Error:
        return None
    finally:
        con.close()
    return loads(row[0]) if row else None


def load_site_geo(source: Union[str, "os.PathLike[str]", Dict[str, Any]]) -> Optional[SiteGeo]:
    """Load the map data from a snapshot / regions dict, a JSON file or a ``.fillet`` file (see the module docstring).

    Returns ``None`` only for a ``.fillet`` file without a snapshot; raises ``OSError`` for an unreadable path and ``ValueError``
    for a document that is not map data."""
    if isinstance(source, dict):
        return from_dict(source)
    path = os.fspath(source)
    if _is_sqlite(path) or path.endswith(".fillet"):
        return read_fillet_meta(path)
    with open(path, "r", encoding="utf-8") as fh:
        return loads(fh.read())


def _pick(header: Sequence[str], names: Iterable[str]) -> Optional[int]:
    low = [h.strip().lower() for h in header]
    for n in names:
        if n in low:
            return low.index(n)
    return None


def samples_from_sheet(path: str) -> List[GeoSample]:
    """The sample points of a tab- or comma-separated sample sheet: rows with a valid latitude and longitude."""
    with open(path, "r", encoding="utf-8-sig", newline="") as fh:
        text = fh.read()
    dialect = csv.excel_tab if text.split("\n", 1)[0].count("\t") >= text.split("\n", 1)[0].count(",") else csv.excel
    rows = list(csv.reader(text.splitlines(), dialect))
    if not rows:
        return []
    header = rows[0]
    i_lat, i_lon = _pick(header, _LAT_COLUMNS), _pick(header, _LON_COLUMNS)
    if i_lat is None or i_lon is None:
        return []
    i_name, i_age = _pick(header, _NAME_COLUMNS), _pick(header, _AGE_COLUMNS)
    out: List[GeoSample] = []
    for n, row in enumerate(rows[1:], start=1):
        if len(row) <= max(i_lat, i_lon):
            continue
        s = sample_from_dict({"name": row[i_name] if i_name is not None and i_name < len(row) else "row %d" % n,
                              "lat": row[i_lat], "lon": row[i_lon],
                              "age_years": row[i_age] if i_age is not None and i_age < len(row) else None})
        if s is not None:
            out.append(s)
    return out


def combine(sheet_path: Optional[str], regions_path: Optional[str]) -> SiteGeo:
    """Samples from a sample sheet plus regions from a ``regions.json`` / ``.plausibility_region.json`` (either may be omitted)."""
    samples = samples_from_sheet(sheet_path) if sheet_path else []
    regions = rm.load_regions(regions_path) if regions_path else []
    return SiteGeo(samples=samples, regions=regions)
