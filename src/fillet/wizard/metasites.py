"""Sites derived from the sample metadata (no Qt): markers, one bounding box and an age window.

The Plausibility page and the Set up a site flow turn the latitude, longitude and age columns of the sample sheet into

* one named marker per usable location,
* one bounding box around all of them (with a margin, a point-sized box for a single site, longitudes that may cross the
  180 degree line: ``west > east`` as everywhere else in the wizard),
* an age window (youngest and oldest age in years before present, with a margin), and
* a statement of whether the fossil layer (online Neotoma and PBDB plus the database that ships with Fillet) applies: it
  is only used for samples older than 500 years.

Rows with unusable coordinates are left out and listed in ``problems``. The input is the list of
:class:`fillet.wizard.sheetedit.SitePoint` (``sheetedit.site_points``) or any objects with the same fields.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

BBox = Tuple[float, float, float, float]             # west, south, east, north (west > east: crosses the 180 degree line)

DEFAULT_MARGIN_DEG = 5.0
SINGLE_SITE_RADIUS_KM = 100.0                        # box half-width for one site (the margin does not apply)
DEFAULT_AGE_MARGIN_FRACTION = 0.1
PALAEO_MIN_AGE_YEARS = 500                           # same threshold the plausibility code uses
AGE_UNITS: Tuple[Tuple[str, float], ...] = (("yr", 1.0), ("ka", 1_000.0), ("Ma", 1_000_000.0))


def age_to_years(value: float, unit: str = "yr") -> float:
    """Years before present for *value* given in ``yr``, ``ka`` (thousand years) or ``Ma`` (million years)."""
    for name, factor in AGE_UNITS:
        if name.lower() == str(unit).strip().lower():
            return float(value) * factor
    raise ValueError("unknown age unit %r (use yr, ka or Ma)" % (unit,))


def years_to_unit(years: float, unit: str = "yr") -> float:
    for name, factor in AGE_UNITS:
        if name.lower() == str(unit).strip().lower():
            return float(years) / factor
    raise ValueError("unknown age unit %r (use yr, ka or Ma)" % (unit,))


def format_age(years: float) -> str:
    """Short age text: ``300 yr``, ``15 ka``, ``2.5 Ma``."""
    years = float(years)
    if years >= 1_000_000:
        return ("%.2f" % (years / 1e6)).rstrip("0").rstrip(".") + " Ma"
    if years >= 1_000:
        return ("%.2f" % (years / 1e3)).rstrip("0").rstrip(".") + " ka"
    return "%d yr" % round(years)


@dataclass(frozen=True)
class Marker:
    name: str
    lat: float
    lon: float
    age_years: Optional[float] = None


@dataclass
class Derived:
    markers: List[Marker] = field(default_factory=list)
    problems: List[str] = field(default_factory=list)          # "<sample>: <what is wrong>"
    n_rows: int = 0                                            # libraries that have a coordinate cell
    bbox: Optional[BBox] = None                                # around the markers, with the margin
    core_bbox: Optional[BBox] = None                           # tightest box around the markers (a point: lon, lat repeated)
    crosses_dateline: bool = False
    age_min: Optional[float] = None                            # youngest and oldest age in the sheet
    age_max: Optional[float] = None
    window_min: Optional[int] = None                           # the same with the margin
    window_max: Optional[int] = None
    n_with_age: int = 0
    n_palaeo: int = 0                                          # located samples older than the palaeo threshold
    n_modern: int = 0                                          # located samples at or below it, or without an age
    margin_deg: float = DEFAULT_MARGIN_DEG

    @property
    def n_sites(self) -> int:
        return len({(round(m.lat, 4), round(m.lon, 4)) for m in self.markers})

    @property
    def has_sites(self) -> bool:
        return bool(self.markers)

    @property
    def palaeo_applies(self) -> bool:
        return self.n_palaeo > 0

    @property
    def representative_age(self) -> Optional[int]:
        """Age for a single site table: the oldest sample age (older ages search a wider area, the safer choice).

        None when no sample in the sheet has an age (the site table then leaves the age unset)."""
        return None if self.age_max is None else int(round(self.age_max))


# ---------------------------------------------------------------------------------------------- geometry

def _wrap(lon: float) -> float:
    return lon if -180.0 <= lon <= 180.0 else (lon + 180.0) % 360.0 - 180.0


def lon_extent(lons: Sequence[float]) -> Tuple[float, float]:
    """Smallest longitude interval covering *lons* as ``(west, east)``; ``west > east`` when it crosses the 180 degree line."""
    values = sorted({_wrap(float(v)) for v in lons})
    if not values:
        raise ValueError("no longitudes")
    if len(values) == 1:
        return values[0], values[0]
    best_gap, best_i = values[0] + 360.0 - values[-1], -1          # the gap over the dateline: a normal box
    for i in range(len(values) - 1):
        gap = values[i + 1] - values[i]
        if gap > best_gap + 1e-9:
            best_gap, best_i = gap, i
    if best_i == -1:
        return values[0], values[-1]
    return values[best_i + 1], values[best_i]


def pad_bbox(box: BBox, margin_deg: float) -> BBox:
    """Grow a box by *margin_deg* on every side (latitudes clamp at the poles; a box that grows to the whole globe becomes
    -180..180; a box crossing the 180 degree line stays that way)."""
    west, south, east, north = (float(v) for v in box)
    span = (east - west) if west <= east else (east - west + 360.0)
    south, north = max(-90.0, south - margin_deg), min(90.0, north + margin_deg)
    if span + 2 * margin_deg >= 360.0:
        return -180.0, south, 180.0, north
    return _wrap(west - margin_deg), south, _wrap(east + margin_deg), north


def point_box(lat: float, lon: float, radius_km: float = SINGLE_SITE_RADIUS_KM) -> BBox:
    """Box of *radius_km* around one point, with the same dateline convention as the plausibility code."""
    from fillet import plausibility
    return tuple(float(v) for v in plausibility.point_to_bbox(float(lat), float(lon), float(radius_km)))   # type: ignore[return-value]


def box_crosses_dateline(box: Optional[BBox]) -> bool:
    return box is not None and float(box[0]) > float(box[2])


# ----------------------------------------------------------------------------------------------- derive

def derive(points: Iterable[Any], *, margin_deg: float = DEFAULT_MARGIN_DEG,
           age_margin_fraction: float = DEFAULT_AGE_MARGIN_FRACTION,
           single_site_radius_km: float = SINGLE_SITE_RADIUS_KM) -> Derived:
    """Markers, bounding box and age window from site points (see the module text for the rules).

    The age margin is ``age_margin_fraction`` of the larger of the age spread and half the oldest age; the window never
    drops below 0. Ages come from located samples only (a sample without a usable position cannot be on the map).
    """
    out = Derived(margin_deg=float(margin_deg))
    for pt in points:
        out.n_rows += 1
        name = str(getattr(pt, "sample", "") or "(unnamed)")
        lat, lon = getattr(pt, "lat", None), getattr(pt, "lon", None)
        age = getattr(pt, "age_years", None)
        usable = lat is not None and lon is not None and math.isfinite(lat) and math.isfinite(lon)
        if not usable:
            reasons = list(getattr(pt, "problems", ()) or ()) or ["no usable latitude and longitude"]
            out.problems.append("%s: %s" % (name, "; ".join(reasons)))
            continue
        for note in getattr(pt, "problems", ()) or ():
            out.problems.append("%s: %s" % (name, note))
        age_ok = age is not None and math.isfinite(age) and age >= 0
        out.markers.append(Marker(name, float(lat), float(lon), float(age) if age_ok else None))
        if age_ok:
            out.n_with_age += 1
        if age_ok and float(age) > PALAEO_MIN_AGE_YEARS:
            out.n_palaeo += 1
        else:
            out.n_modern += 1
    if not out.markers:
        return out

    lats = [m.lat for m in out.markers]
    west, east = lon_extent([m.lon for m in out.markers])
    out.core_bbox = (west, min(lats), east, max(lats))
    if out.n_sites == 1:
        out.bbox = point_box(out.markers[0].lat, out.markers[0].lon, single_site_radius_km)
    else:
        out.bbox = pad_bbox(out.core_bbox, float(margin_deg))
    out.crosses_dateline = box_crosses_dateline(out.bbox)

    ages = [m.age_years for m in out.markers if m.age_years is not None]
    if ages:
        out.age_min, out.age_max = min(ages), max(ages)
        spread = out.age_max - out.age_min
        margin = float(age_margin_fraction) * max(spread, out.age_max / 2.0)
        out.window_min = int(max(0, round(out.age_min - margin)))
        out.window_max = int(round(out.age_max + margin))
    return out


def derive_from_sheet(sheet: Any, **kwargs: Any) -> Derived:
    """:func:`derive` for a ``Sheet`` (columns and rows); an empty or missing sheet gives an empty result."""
    if sheet is None or not getattr(sheet, "columns", None):
        return Derived(margin_deg=float(kwargs.get("margin_deg", DEFAULT_MARGIN_DEG)))
    from . import sheetedit
    return derive(sheetedit.site_points(sheet), **kwargs)


def sheet_from_table(columns: Sequence[str], rows: Sequence[Sequence[str]]) -> Any:
    """A ``Sheet`` for a (columns, rows) table such as ``sheetfacts.table_for`` returns."""
    from .emit import Sheet
    return Sheet(list(columns), [list(r) for r in rows])


# ------------------------------------------------------------------------------------------------- text

def _fmt(v: float) -> str:
    return ("%.2f" % v).rstrip("0").rstrip(".") or "0"


def bbox_text(box: Optional[BBox]) -> str:
    if box is None:
        return "none"
    text = "west %s, south %s, east %s, north %s" % tuple(_fmt(v) for v in box)
    return text + (" (crosses the 180 degree line)" if box_crosses_dateline(box) else "")


def age_window_text(lo: Optional[float], hi: Optional[float]) -> str:
    if lo is None or hi is None:
        return "no ages in the sheet"
    if round(lo) == round(hi):
        return format_age(lo)
    return "%s to %s" % (format_age(lo), format_age(hi))


def palaeo_text(n_palaeo: int, n_modern: int) -> str:
    if n_palaeo and not n_modern:
        return ("The fossil layer applies: the online Neotoma and PBDB databases and the offline palaeo database that ships "
                "with Fillet are used for these samples (older than %d years)." % PALAEO_MIN_AGE_YEARS)
    if n_palaeo:
        return ("The fossil layer applies to the %d sample%s older than %d years (online Neotoma and PBDB plus the offline "
                "palaeo database); %s use%s modern records only." % (
                    n_palaeo, "" if n_palaeo == 1 else "s", PALAEO_MIN_AGE_YEARS,
                    "the other sample" if n_modern == 1 else "the other %d samples" % n_modern, "s" if n_modern == 1 else ""))
    return ("The fossil layer is not used: it only applies to samples older than %d years, and these samples are younger or "
            "have no age." % PALAEO_MIN_AGE_YEARS)


DEFAULT_SITE_NAME = "metadata_sites"


def site_table(d: Derived, *, bbox: Optional[BBox] = None, age_years: Optional[float] = None,
               name: str = DEFAULT_SITE_NAME) -> Dict[str, Any]:
    """The ``[site]`` table (see :func:`fillet.wizard.sitegeo.table_from_spec`) that describes these sites for one regional
    table: a point for a single location (unless *bbox* is given), otherwise the box; the age is *age_years* or the oldest
    sample age. Empty when there are no sites."""
    if not d.has_sites:
        return {}
    from . import sitegeo
    chosen = age_years if age_years is not None else d.representative_age
    age = float(chosen) if chosen is not None else 0.0
    if bbox is None and d.n_sites == 1:
        m = d.markers[0]
        spec = sitegeo.SiteSpec(name=name, mode="point", lat=m.lat, lon=m.lon, age_years=age)
    else:
        spec = sitegeo.SiteSpec(name=name, mode="bbox", bbox=tuple(bbox if bbox is not None else d.bbox), age_years=age)
    table = sitegeo.table_from_spec(spec)
    if chosen is None:                  # no age known: leave it unset instead of passing 0
        table.pop("age_years", None)
    return table


def window_palaeo_text(hi_years: Optional[float]) -> str:
    """Fossil-layer sentence for a manually chosen age window (only its oldest age matters)."""
    if hi_years is not None and float(hi_years) > PALAEO_MIN_AGE_YEARS:
        return palaeo_text(1, 0).replace("for these samples", "for samples in this age window")
    return palaeo_text(0, 1)


def summary(d: Derived, *, window: Optional[Tuple[Optional[float], Optional[float]]] = None,
            bbox: Optional[BBox] = None) -> str:
    """One plain text: how many sites, the box, the age window and whether the fossil layer applies.

    *window* and *bbox* replace the derived values when the user has changed them; the fossil-layer statement then follows
    the oldest age of the chosen window.
    """
    if not d.has_sites:
        return ""
    box = bbox if bbox is not None else d.bbox
    n = d.n_sites
    count = "%d site%s" % (n, "" if n == 1 else "s")
    if window is None:
        text = palaeo_text(d.n_palaeo, d.n_modern)
        span = age_window_text(d.window_min, d.window_max)
    else:
        text = window_palaeo_text(window[1])
        span = age_window_text(*window)
    return "%s. Box: %s. Ages: %s. %s" % (count, bbox_text(box), span, text)
