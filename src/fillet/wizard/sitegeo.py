"""Qt-free model of a research site for the "Set up a site" flow.

A :class:`SiteSpec` says where a sample comes from (one point with a precision or radius, or a bounding box),
how old it is and which organism groups matter. This module turns that into

* the geometry the map shows (native box, the three search tiers, the age period),
* the exact ``fillet plausibility`` command that builds the site's regional table,
* the files that command writes,
* validation messages, and
* the unique sites of a batch sheet (rounded the way ``fillet.plausibility.build_sample_plausibility`` rounds them,
  so a pre-build fills the same cache entries a later run reads).

Geometry and age rules come from :mod:`fillet.plausibility`, which is imported lazily so that importing this
module stays cheap.
"""
from __future__ import annotations

import math
import os
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

from .issues import Issue, issue

BBox = Tuple[float, float, float, float]            # min_lon, min_lat, max_lon, max_lat
MODES = ("point", "bbox")
PRECISIONS = ("precise", "site", "local", "region")
DEFAULT_TAXA = ("animals", "plants")
# Keys of the profile's [site] table that the wizard writes itself (the rest are catalogue options).
SITE_KEYS = (
    "name", "mode", "lat", "lon", "precision", "radius_km", "bbox", "age_years", "taxa", "use_gbif", "use_palaeo",
)
PALAEO_MIN_AGE_YEARS = 500          # the fossil layer is skipped for samples this young or younger
TABLE_SUFFIX = ".regional_taxa.tsv"
REGISTRY_KIND = "regional_table"
DONE_PREFIX = "[fillet plausibility]"


@dataclass(frozen=True)
class SiteSpec:
    """One site: where, how old, which organisms, which evidence layers."""

    name: str
    mode: str = "point"                              # "point" | "bbox"
    lat: Optional[float] = None
    lon: Optional[float] = None
    precision: str = "site"                          # precise | site | local | region
    radius_km: Optional[float] = None                # overrides precision
    bbox: Optional[BBox] = None                      # min_lon, min_lat, max_lon, max_lat
    age_years: float = 0.0
    taxa_groups: Tuple[str, ...] = DEFAULT_TAXA
    use_gbif: bool = True
    use_palaeo: bool = True
    nodes: Optional[str] = None
    names: Optional[str] = None
    # Extra `fillet plausibility` settings by flag name without dashes prefix, e.g. {"pollen-max-tier": "native"}.
    evidence: Mapping[str, Any] = field(default_factory=dict)

    def replace(self, **changes: Any) -> "SiteSpec":
        from dataclasses import replace
        return replace(self, **changes)


# ------------------------------------------------------------------------------------------ plausibility

def _plaus():
    from fillet import plausibility
    return plausibility


def group_names() -> List[str]:
    """Organism group names the table builder understands, in its own order."""
    return list(_plaus()._GBIF_GROUP_ALIASES)


def age_bands() -> List[Dict[str, Any]]:
    """The age periods the table builder distinguishes: ``max_years``, ``scale``, ``period`` and ``label``."""
    return [{"max_years": m, "scale": s, "period": p, "label": l} for m, s, p, l in _plaus()._AGE_TABLE]


def age_label(age_years: float) -> str:
    """Period name for an age ("Holocene", "late Pleistocene", ...)."""
    return _plaus()._age_params(max(0.0, float(age_years)))[2]


def age_scale(age_years: float) -> float:
    """Factor by which the search area grows for an age of *age_years*."""
    return _plaus()._age_params(max(0.0, float(age_years)))[0]


def radius_km(spec: SiteSpec) -> float:
    """Native search radius in kilometres: the explicit radius, else the precision preset."""
    if spec.radius_km is not None:
        return float(spec.radius_km)
    presets = _plaus().POINT_PRECISION_RADIUS_KM
    return float(presets.get(spec.precision, presets["site"]))


def native_bbox(spec: SiteSpec) -> BBox:
    """The closest search box before any age scaling (the bounding box itself, or the box around the point)."""
    if spec.mode == "bbox":
        if spec.bbox is None:
            raise ValueError("a bounding-box site needs its four edges")
        return tuple(float(v) for v in spec.bbox)               # type: ignore[return-value]
    if spec.lat is None or spec.lon is None:
        raise ValueError("a point site needs a latitude and a longitude")
    return _plaus().point_to_bbox(float(spec.lat), float(spec.lon), radius_km(spec))


def tier_bboxes(spec: SiteSpec) -> List[BBox]:
    """The three search boxes (closest, nearby, broad) the modern-record queries use, for the map preview."""
    p = _plaus()
    kwargs: Dict[str, Any] = {}
    for key, attr in (("tier2-scale", "tier2_scale_multiplier"), ("tier3-scale", "tier3_scale_multiplier")):
        if spec.evidence.get(key) is not None:
            kwargs[attr] = float(spec.evidence[key])
    cfg = p.PlausibilityConfig(bbox=native_bbox(spec), age_years=float(spec.age_years), **kwargs)
    return list(p.gbif_tier_bboxes(cfg)[1])


def flyguide_dir() -> Optional[Path]:
    """Folder of the FlyGuide tool (needed for modern GBIF records), or None when it cannot be found."""
    p = _plaus()
    return p._find_flyguide_dir(p.PlausibilityConfig(bbox=(0.0, 0.0, 1.0, 1.0)))


def crosses_antimeridian(bbox: BBox) -> bool:
    return float(bbox[0]) > float(bbox[2])


# ------------------------------------------------------------------------------------------------- paths

def slug(text: str) -> str:
    """File-name and registry-id safe form of a site name."""
    keep = "".join(c if (c.isalnum() or c in "._-") else "_" for c in (text or "").strip())
    return keep.strip("._") or "site"


def output_paths(folder: str, name: str) -> Dict[str, str]:
    """Files the table build writes into *folder* for site *name*: table, provenance, unresolved names, log."""
    base = slug(name)
    table = os.path.join(os.path.abspath(folder), base + TABLE_SUFFIX)
    stem = table[:-len(".tsv")]
    return {
        "table": table,
        "provenance": stem + ".provenance.json",
        "unresolved": stem + ".unresolved_names.tsv",
        "log": os.path.join(os.path.abspath(folder), "prepare_site_%s.console.log" % base),
    }


def registry_id(name: str) -> str:
    return "site_%s" % slug(name)


def registry_note(spec: SiteSpec) -> str:
    """Text stored with the registry entry: where the table is for and how old it is."""
    if spec.mode == "bbox" and spec.bbox is not None:
        where = "bbox=%s" % ",".join(_num(v) for v in spec.bbox)
    else:
        where = "%s,%s r=%skm" % (_num(spec.lat), _num(spec.lon), _num(radius_km(spec)))
    return "%s age=%s" % (where, _num(spec.age_years))


def _num(value: Any) -> str:
    """Compact decimal text: 64.06 stays 64.06, 60.0 becomes 60."""
    if value is None:
        return ""
    number = float(value)
    return str(int(number)) if number.is_integer() else repr(number)


# ------------------------------------------------------------------------------------------------ command

def plausibility_groups(spec: SiteSpec, out_path: str, extra: Sequence[Sequence[str]] = ()) -> List[List[str]]:
    """Flag groups (one list per flag, value tokens attached) of the ``fillet plausibility`` command.

    *extra* holds already formed groups for further settings (the wizard passes the options of the profile).
    """
    groups: List[List[str]] = []
    if spec.mode == "bbox":
        if spec.bbox is None:
            raise ValueError("a bounding-box site needs its four edges")
        # One token with "=": a value that starts with "-" (a western edge) must not be read as a new option.
        groups.append(["--bbox=" + ",".join(_num(v) for v in spec.bbox)])
    else:
        if spec.lat is None or spec.lon is None:
            raise ValueError("a point site needs a latitude and a longitude")
        groups.append(["--point=%s,%s" % (_num(spec.lat), _num(spec.lon))])
        if spec.radius_km is not None:
            groups.append(["--radius-km", _num(spec.radius_km)])
        else:
            groups.append(["--precision", spec.precision])
    groups.append(["--age-years", _num(spec.age_years)])
    groups.append(["--taxa"] + list(spec.taxa_groups or DEFAULT_TAXA))
    groups.append(["--out", str(out_path)])
    if not spec.use_gbif:
        groups.append(["--no-gbif"])
    if not spec.use_palaeo:
        groups.append(["--no-palaeo"])
    if spec.nodes:
        groups.append(["--nodes", str(spec.nodes)])
    if spec.names:
        groups.append(["--names", str(spec.names)])
    for key in sorted(spec.evidence):
        value = spec.evidence[key]
        if value is None or value is False:
            continue
        flag = "--" + key.lstrip("-")
        if value is True:
            groups.append([flag])
        elif isinstance(value, (list, tuple)):
            groups.extend([flag, str(v)] for v in value)
        else:
            groups.append([flag, _num(value) if isinstance(value, (int, float)) else str(value)])
    groups.extend(list(g) for g in extra)
    return groups


def plausibility_argv(spec: SiteSpec, out_path: str, python: Optional[str] = None,
                      extra: Sequence[Sequence[str]] = ()) -> List[str]:
    """The exact command that builds the site's table: interpreter, ``-m fillet.cli plausibility`` and the flags."""
    argv = [python or sys.executable, "-m", "fillet.cli", "plausibility"]
    for group in plausibility_groups(spec, out_path, extra):
        argv.extend(group)
    return argv


# ----------------------------------------------------------------------------------------------- validate

def _finite(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(float(value))


def validate(spec: SiteSpec) -> List[Issue]:
    """Findings for *spec* (errors block building the table; warnings and notes explain what will happen)."""
    out: List[Issue] = []

    def add(code: str, text: str, field_name: Optional[str] = None, fix: Optional[str] = None,
            severity: Optional[str] = None) -> None:
        out.append(issue(code, text, page="site", field=field_name, fix=fix, source="site", severity=severity))

    if not (spec.name or "").strip():
        add("SITE_NAME_EMPTY", "give the site a name; it is used for the file names", "site.name")
    if spec.mode not in MODES:
        add("SITE_MODE", "the site must be a point or a bounding box (got %r)" % (spec.mode,), "site.mode")
    elif spec.mode == "point":
        if not (_finite(spec.lat) and -90.0 <= float(spec.lat) <= 90.0):
            add("SITE_LAT_RANGE", "the latitude must be a number from -90 to 90", "site.lat")
        if not (_finite(spec.lon) and -180.0 <= float(spec.lon) <= 180.0):
            add("SITE_LON_RANGE", "the longitude must be a number from -180 to 180", "site.lon")
        if spec.radius_km is not None and not (_finite(spec.radius_km) and float(spec.radius_km) > 0):
            add("SITE_RADIUS", "the search radius must be a number above 0 km", "site.radius_km")
        if spec.radius_km is None and spec.precision not in PRECISIONS:
            add("SITE_PRECISION", "the precision must be one of %s" % ", ".join(PRECISIONS), "site.precision")
    else:
        box = spec.bbox
        if box is None or len(box) != 4 or not all(_finite(v) for v in box):
            add("SITE_BBOX_ORDER", "the bounding box needs four numbers: west, south, east, north", "site.bbox")
        else:
            west, south, east, north = (float(v) for v in box)
            if not (-180.0 <= west <= 180.0 and -180.0 <= east <= 180.0):
                add("SITE_LON_RANGE", "the longitudes must be from -180 to 180", "site.bbox")
            if not (-90.0 <= south <= 90.0 and -90.0 <= north <= 90.0):
                add("SITE_LAT_RANGE", "the latitudes must be from -90 to 90", "site.bbox")
            if west > east:
                add("SITE_BBOX_ANTIMERIDIAN",
                    "the box crosses the 180 degree line: the western edge is east of the eastern edge, "
                    "and the search covers the box across that line", "site.bbox")
            elif west == east:
                add("SITE_BBOX_ORDER", "the west and east edges are the same", "site.bbox")
            if south >= north:
                add("SITE_BBOX_ORDER", "the south edge must be below the north edge", "site.bbox")
    if not _finite(spec.age_years) or float(spec.age_years) < 0:
        add("SITE_AGE_RANGE", "the age must be a number of years, 0 or more", "site.age_years")
    if not spec.taxa_groups:
        add("SITE_TAXA_EMPTY", "choose at least one organism group", "site.taxa")
    else:
        try:
            known = set(group_names())
        except Exception:                                        # noqa: BLE001  the list is advisory
            known = set()
        unknown = [g for g in spec.taxa_groups if known and str(g).lower() not in known]
        if unknown:
            add("SITE_TAXA_UNKNOWN", "unknown organism group(s): %s" % ", ".join(map(str, unknown)), "site.taxa",
                severity="warning")
    if bool(spec.nodes) != bool(spec.names):
        add("SITE_TAXONOMY_PAIR", "the taxonomy nodes and names files must be given together", "site.nodes")
    elif not spec.nodes:
        add("SITE_NO_TAXONOMY", "without the taxonomy files the table cannot mark taxa as out of range; "
            "it will only add support", "site.nodes")
    if not spec.use_gbif and not spec.use_palaeo:
        add("SITE_NO_SOURCES", "both the modern and the fossil records are switched off, so the table would be empty",
            "site.use_gbif")
    if spec.use_palaeo and _finite(spec.age_years) and float(spec.age_years) <= PALAEO_MIN_AGE_YEARS:
        add("SITE_PALAEO_YOUNG", "the fossil layer is skipped for samples of %d years or younger" % PALAEO_MIN_AGE_YEARS,
            "site.age_years")
    return out


# ---------------------------------------------------------------------------------------------- sheet sites

_COLUMN_ALIASES = {
    "latitude": ("latitude",), "longitude": ("longitude",),
    "age": ("age_bp", "age_years_bp"), "precision": ("eco_precision",),
    "radius": ("eco_radius_km",), "taxa": ("eco_taxa",),
}


def _column_index(columns: Sequence[str]) -> Dict[str, int]:
    lowered = {str(c).strip().lower(): i for i, c in enumerate(columns)}
    found: Dict[str, int] = {}
    for key, names in _COLUMN_ALIASES.items():
        for name in names:
            if name in lowered:
                found[key] = lowered[name]
                break
    # The batch reads age_bp and falls back to age_years_bp when that cell is blank.
    alt = lowered.get("age_years_bp", -1)
    found["age_alt"] = -1 if alt == found.get("age") else alt
    return found


def _cell(row: Sequence[Any], index: Optional[int]) -> str:
    if index is None or index >= len(row):
        return ""
    return str(row[index]).strip()


def site_key(spec: SiteSpec) -> Tuple[Any, ...]:
    """What makes two sites the same table for a batch run: rounded latitude, longitude, age (one decimal),
    radius (one decimal) and the sorted organism groups, exactly as ``build_sample_plausibility`` keys its cache."""
    return (round(float(spec.lat), 3), round(float(spec.lon), 3), round(float(spec.age_years), 1),
            round(radius_km(spec), 1), tuple(sorted(t.lower() for t in (spec.taxa_groups or DEFAULT_TAXA))))


def sheet_sites(columns: Sequence[str], rows: Iterable[Sequence[Any]]) -> List[SiteSpec]:
    """Unique sites of a batch sheet, in first-seen order.

    Rows without both coordinates are skipped (the batch does not build a table for them); a missing or unreadable
    age counts as 0, an unknown precision as ``site``, a blank radius as the precision preset, blank organism groups
    as the default groups, as the batch itself reads them.
    """
    index = _column_index(columns)
    if "latitude" not in index or "longitude" not in index:
        return []
    seen: Dict[Tuple[Any, ...], SiteSpec] = {}
    for row in rows:
        lat_s, lon_s = _cell(row, index["latitude"]), _cell(row, index["longitude"])
        if not lat_s or not lon_s:
            continue
        try:
            lat, lon = float(lat_s), float(lon_s)
        except ValueError:
            continue
        try:
            age_text = _cell(row, index.get("age")) or (_cell(row, index["age_alt"]) if index["age_alt"] >= 0 else "")
            age = float(age_text or 0.0)
        except ValueError:
            age = 0.0
        precision = _cell(row, index.get("precision")).lower() or "site"
        if precision not in PRECISIONS:
            precision = "site"
        try:
            radius = float(_cell(row, index.get("radius"))) if _cell(row, index.get("radius")) else None
        except ValueError:
            radius = None
        taxa_text = _cell(row, index.get("taxa"))
        taxa = tuple(t.strip() for t in taxa_text.split(",") if t.strip()) if taxa_text else DEFAULT_TAXA
        spec = SiteSpec(name="site_%s_%s" % (_num(round(lat, 3)), _num(round(lon, 3))), mode="point", lat=lat, lon=lon,
                        precision=precision, radius_km=radius, age_years=age, taxa_groups=taxa)
        seen.setdefault(site_key(spec), spec)
    return list(seen.values())


# --------------------------------------------------------------------------------------- profile mapping

def spec_from_table(table: Mapping[str, Any], *, nodes: Optional[str] = None, names: Optional[str] = None,
                    evidence: Optional[Mapping[str, Any]] = None) -> SiteSpec:
    """Build a spec from a profile's ``[site]`` table (missing keys take the defaults)."""
    bbox = table.get("bbox")
    taxa = table.get("taxa")
    return SiteSpec(
        name=str(table.get("name", "")),
        mode=str(table.get("mode", "point")),
        lat=None if table.get("lat") is None else float(table["lat"]),
        lon=None if table.get("lon") is None else float(table["lon"]),
        precision=str(table.get("precision", "site")),
        radius_km=None if table.get("radius_km") is None else float(table["radius_km"]),
        bbox=tuple(float(v) for v in bbox) if bbox else None,       # type: ignore[arg-type]
        age_years=float(table.get("age_years", 0.0) or 0.0),
        taxa_groups=tuple(str(t) for t in taxa) if taxa else DEFAULT_TAXA,
        use_gbif=bool(table.get("use_gbif", True)),
        use_palaeo=bool(table.get("use_palaeo", True)),
        nodes=nodes or None, names=names or None, evidence=dict(evidence or {}),
    )


def table_from_spec(spec: SiteSpec) -> Dict[str, Any]:
    """The ``[site]`` table for *spec*: only the keys that matter for its mode, in a fixed order."""
    out: Dict[str, Any] = {"name": spec.name, "mode": spec.mode}
    if spec.mode == "bbox":
        if spec.bbox is not None:
            out["bbox"] = [float(v) for v in spec.bbox]
    else:
        if spec.lat is not None:
            out["lat"] = float(spec.lat)
        if spec.lon is not None:
            out["lon"] = float(spec.lon)
        if spec.radius_km is not None:
            out["radius_km"] = float(spec.radius_km)
        else:
            out["precision"] = spec.precision
    out["age_years"] = float(spec.age_years)
    out["taxa"] = list(spec.taxa_groups)
    out["use_gbif"] = bool(spec.use_gbif)
    out["use_palaeo"] = bool(spec.use_palaeo)
    return out
