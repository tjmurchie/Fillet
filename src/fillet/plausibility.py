"""Ecological plausibility integration for Fillet.

Queries FlyGuide (GBIF live + palaeo sources) to build a taxon plausibility TSV
compatible with Fillet's ``--regional-taxa`` / ``read_regional_taxa()`` system.

The generated TSV assigns plausibility weights per taxon via THREE concentric
geographic tiers, not one — a taxon found just outside the site's native region
reads as "found nearby, mildly discounted" rather than being indistinguishable
from "found on the other side of the world" (previously both cases simply fell
out of the table and read as fully neutral):

  - Tier 1 (native, today's age-scaled bbox):                weight 1.25
  - Tier 2 (regional buffer, native × tier2_scale_multiplier): weight 0.875
  - Tier 3 (continental, native × tier3_scale_multiplier):     weight 0.55
  - Not found in any tier: omitted → relic_lca returns 1.0 (neutral) by default

A taxon found in more than one tier keeps its BEST (smallest/native) tier's
weight, never the weaker one.

LIMITATION (real, not glossed over): this is a coarse, bbox-based
approximation, not true point-distance decay — a taxon found 5 km outside
Tier 1's box gets the same Tier 2 weight as one found at Tier 2's own far
edge, hundreds of km away. True point-distance scoring would need
FlyGuide's ``gbif_query.py`` to expose individual occurrence coordinates,
which it currently doesn't (only aggregated species-level presence/count
per query) — a possible future cross-repo project, not attempted here. Nor
does this distinguish "confirmed absent" from "never sampled here" — a
real, undersampled species in a poorly-GBIF-covered region reads the same
as a genuinely implausible one at every tier.

``eco_support`` in TaxonSummary is True when the taxon (or an ancestor) appears in
the regional_taxa dict at ANY tier, so GUI/CLI can flag unconfirmed taxa with a
``?`` badge; the graduated weight itself only affects the separate continuous
per-hit ``_regional_prior()`` multiplier in relic_lca.py.

Geographic scope is automatically expanded based on sample age:
  Holocene  (<12 ka)   → 1× bbox
  Pleistocene (12–2600 ka) → 2× bbox
  Pliocene  (2.6–5.3 Ma)  → 3× bbox
  Cenozoic  (>5.3 Ma)     → 5× bbox
(Tiers 2/3 multiply further on top of this age-based scale.)

Usage:
  from fillet.plausibility import generate_plausibility, PlausibilityConfig

  cfg = PlausibilityConfig(
      bbox=(-130.0, 48.0, -120.0, 55.0),
      age_years=12_000,
      taxa_groups=["animals", "plants"],
      flyguide_dir="/path/to/FlyGuide",
  )
  generate_plausibility(cfg, output_path="/out/plausibility.tsv")
"""
from __future__ import annotations

import csv
import hashlib
import logging
import math
import os
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Age → scale factor and period name
# ---------------------------------------------------------------------------

# (max_age_years, scale_factor, palaeo_period, label)
_AGE_TABLE: List[Tuple[float, float, str, str]] = [
    (12_000,         1.0, "holocene",      "Holocene"),
    (126_000,        1.5, "pleistocene",   "late Pleistocene"),
    (2_600_000,      2.0, "pleistocene",   "Pleistocene"),
    (5_300_000,      3.0, "pliocene",      "Pliocene"),
    (23_000_000,     4.0, "neogene",       "Neogene"),
    (66_000_000,     5.0, "cenozoic",      "Cenozoic"),
    (float("inf"),   7.0, "mesozoic",      "Mesozoic"),
]


def _age_params(age_years: float) -> Tuple[float, str, str]:
    """Return (scale_factor, palaeo_period, label) for *age_years*."""
    for max_age, scale, period, label in _AGE_TABLE:
        if age_years <= max_age:
            return scale, period, label
    return 7.0, "mesozoic", "Mesozoic"


# ---------------------------------------------------------------------------
# BBox helpers
# ---------------------------------------------------------------------------

def expand_bbox(
    bbox: Tuple[float, float, float, float],
    scale: float,
) -> Tuple[float, float, float, float]:
    """Expand *bbox* by *scale* around its centre.

    ``bbox`` is (min_lon, min_lat, max_lon, max_lat). Latitude is clamped to ±90°.

    Longitude correctly handles the antimeridian-wraparound convention used elsewhere in
    this module (``min_lon > max_lon`` signals a box that crosses ±180°, e.g. a real
    Beringia/western-Alaska-to-eastern-Siberia site -- see ``_lon_center()``'s docstring;
    also produced by ``point_to_bbox()`` for a --point site close enough to the dateline).
    A naive ``(min_lon + max_lon) / 2`` center and a plain ``max(-180, ...)``/
    ``min(180, ...)`` clamp both silently corrupt a wraparound box -- this uses
    ``_lon_center()`` for the true midpoint and re-derives the wraparound convention on
    the OUTPUT box too, since expanding a box that already straddles the dateline (or
    expanding one far enough that it newly does) both need the same handling.
    """
    min_lon, min_lat, max_lon, max_lat = bbox
    cx = _lon_center(min_lon, max_lon)
    cy = (min_lat + max_lat) / 2.0
    lon_width = (180.0 - min_lon) + (max_lon + 180.0) if min_lon > max_lon else (max_lon - min_lon)
    half_lon = lon_width / 2.0 * scale
    half_lat = (max_lat - min_lat) / 2.0 * scale
    new_min_lat = max(-90.0, cy - half_lat)
    new_max_lat = min(90.0, cy + half_lat)
    if half_lon >= 180.0:
        return (-180.0, new_min_lat, 180.0, new_max_lat)
    raw_min_lon = cx - half_lon
    raw_max_lon = cx + half_lon
    if raw_min_lon < -180.0 or raw_max_lon > 180.0:
        new_min_lon = raw_min_lon + 360.0 if raw_min_lon < -180.0 else raw_min_lon
        new_max_lon = raw_max_lon - 360.0 if raw_max_lon > 180.0 else raw_max_lon
    else:
        new_min_lon = raw_min_lon
        new_max_lon = raw_max_lon
    return (new_min_lon, new_min_lat, new_max_lon, new_max_lat)


# Named precision presets for --point's search radius (km) -- how well is the sample
# origin actually known, from an exact GPS-logged point to only a general area. See
# FILLET_MANUAL.md's "Ecological plausibility" section for the full explanation of when
# to use which.
#
# Deliberately generous: palaeo/occurrence databases have a real, well-documented
# sampling-density bias of their own (an underrepresented region isn't the same as a
# genuinely absent species -- the exact concern the coverage-density safeguard exists to
# catch at the OTHER end of this system) -- an overly tight radius risks reading "we
# don't have GBIF/palaeo records
# from the next valley over" as "this species wasn't there," when it may simply reflect
# where past fieldwork/sequencing effort happened to concentrate. Even an exact
# GPS-logged excavation point still only pins down where the SAMPLE was found, not the
# true extent of the species' actual range at the time -- some real buffer is always
# appropriate, not just for the coarser presets. Raised from an earlier, tighter
# 5/25/100/300 km scheme; still graduated (each tier meaningfully wider than the last)
# so the 3-tier system (native/nearby/broad, module docstring above) keeps
# discriminating "found right around here" from "found continents away," not a
# blanket everything-is-plausible net.
POINT_PRECISION_RADIUS_KM: Dict[str, float] = {
    "precise": 15.0,
    "site": 60.0,
    "local": 200.0,
    "region": 600.0,
}

_KM_PER_DEGREE_LAT = 111.32  # WGS84 mean; good enough at this bbox-approximation precision


def point_to_bbox(
    lat: float, lon: float, radius_km: float,
) -> Tuple[float, float, float, float]:
    """Convert a single WGS84 point + a radius (km) into a (min_lon, min_lat, max_lon,
    max_lat) bbox centred on that point -- the native-tier search box for --point/
    --precision input, before any of generate_plausibility()'s own age-based/3-tier
    scaling is applied on top (this function only handles the "convenience" step of
    turning one coordinate into a box; every downstream scaling behaves identically to a
    hand-specified --bbox).

    Longitude degrees shrink toward the poles (a degree of longitude at 60°N covers half
    the ground distance it does at the equator) -- accounted for via cos(lat), so the
    resulting box is a real *radius_km* in both directions, not a plain degree-offset
    square that would be needlessly wide at high latitude or too narrow near the equator.

    Antimeridian handling (real, not a corner case for this project -- Beringia/Yukon
    sites can sit close enough to the dateline for a "region"-precision 300km radius to
    cross it): a naive ``max(-180, ...)``/``min(180, ...)`` clamp would silently drop the
    wrapped-around half of the box (confirmed directly: a lon=179.5 point with a 300km
    radius clamped to a box that does NOT cover lon=-179.7, only ~30km away in real
    distance). Instead, when the box would cross +-180 deg, this returns it in the SAME
    ``min_lon > max_lon`` wraparound convention already established elsewhere in this
    module (see ``_lon_center()``'s "beringia": (150, 55, -140, 75) example) -- callers
    that don't already handle that convention (a plain ``min_lon <= lon <= max_lon``
    check) will need updating; ``_query_builtin_db()``'s tier-matching handles it.
    """
    if not (-90.0 <= lat <= 90.0):
        raise ValueError(f"lat must be in [-90, 90], got {lat}")
    if not (-180.0 <= lon <= 180.0):
        raise ValueError(f"lon must be in [-180, 180], got {lon}")
    if radius_km <= 0:
        raise ValueError(f"radius_km must be positive, got {radius_km}")
    lat_delta = radius_km / _KM_PER_DEGREE_LAT
    cos_lat = max(math.cos(math.radians(lat)), 1e-6)  # avoid a divide-by-zero at the poles
    lon_delta = radius_km / (_KM_PER_DEGREE_LAT * cos_lat)
    min_lat = max(-90.0, lat - lat_delta)
    max_lat = min(90.0, lat + lat_delta)
    if lon_delta >= 180.0:
        # Near a pole, cos(lat) shrinks toward 0 and lon_delta can balloon past a full
        # circle of longitude -- the box genuinely covers every longitude, not just a
        # wrapped-around pair of ranges.
        return (-180.0, min_lat, 180.0, max_lat)
    raw_min_lon = lon - lon_delta
    raw_max_lon = lon + lon_delta
    if raw_min_lon < -180.0 or raw_max_lon > 180.0:
        # Crosses the antimeridian -- wrap into the min_lon > max_lon convention instead
        # of clamping (which would silently discard the wrapped-around half of the box).
        min_lon = raw_min_lon + 360.0 if raw_min_lon < -180.0 else raw_min_lon
        max_lon = raw_max_lon - 360.0 if raw_max_lon > 180.0 else raw_max_lon
        return (min_lon, min_lat, max_lon, max_lat)
    return (raw_min_lon, min_lat, raw_max_lon, max_lat)


def _bbox_to_region_name(bbox: Tuple[float, float, float, float]) -> str:
    """Return the closest named FlyGuide region for a bbox.

    Approximate: finds the named region whose centre is closest to the bbox centre.
    Used for palaeo queries that require a named region rather than a raw bbox.
    """
    _NAMED_REGIONS: Dict[str, Tuple[float, float, float, float]] = {
        "north_america":    (-170, 14, -50, 84),
        "south_america":    (-82, -56, -34, 13),
        "europe":           (-30, 34, 45, 72),
        "eurasia":          (-30, 10, 180, 80),
        "africa":           (-20, -35, 55, 38),
        "east_africa":      (25, -15, 51, 18),
        "asia":             (25, -10, 180, 80),
        "east_asia":        (95, 20, 145, 55),
        "south_asia":       (60, 5, 100, 40),
        "southeast_asia":   (92, -10, 140, 28),
        "central_asia":     (50, 35, 100, 55),
        "middle_east":      (25, 12, 65, 43),
        "australia":        (113, -44, 154, -10),
        "new_zealand":      (165, -47, 179, -34),
        "greenland":        (-73, 60, -12, 84),
        "beringia":         (150, 55, -140, 75),
        "holarctic":        (-180, 23.5, 180, 90),
        "global":           (-180, -90, 180, 90),
    }
    cx = _lon_center(bbox[0], bbox[2])
    cy = (bbox[1] + bbox[3]) / 2.0
    best_name = "global"
    best_dist = float("inf")
    for name, (mn_lon, mn_lat, mx_lon, mx_lat) in _NAMED_REGIONS.items():
        rcx = _lon_center(mn_lon, mx_lon)
        rcy = (mn_lat + mx_lat) / 2.0
        dist = math.hypot(cx - rcx, cy - rcy)
        if dist < best_dist:
            best_dist = dist
            best_name = name
    return best_name


_REGION_PARENT: Dict[str, str] = {
    "beringia": "holarctic",
    "greenland": "north_america",
    "north_america": "holarctic",
    "south_america": "global",
    "europe": "eurasia",
    "middle_east": "eurasia",
    "eurasia": "holarctic",
    "east_africa": "africa",
    "africa": "global",
    "east_asia": "asia",
    "south_asia": "asia",
    "southeast_asia": "asia",
    "central_asia": "asia",
    "asia": "eurasia",
    "australia": "global",
    "new_zealand": "global",
    "holarctic": "global",
    "global": "global",
}


def _broaden_region(name: str) -> str:
    """One step up ``_REGION_PARENT``'s hierarchy ("global" broadens to itself).

    Used for Tier 2/3 palaeo queries: ``_bbox_to_region_name`` picks the
    closest named region by its CENTER, which growing a bbox symmetrically
    around that same center never moves — re-running it against a wider
    tier's bbox would otherwise always resolve to the identical region and
    give zero gradation for the palaeo side (unlike GBIF's bbox-based query,
    where a wider bbox genuinely returns more occurrences on its own). This
    explicitly broadens to a bigger named container region instead, one
    level per tier, using the same named-region vocabulary already defined
    above.
    """
    return _REGION_PARENT.get(name, "global")


def _lon_center(min_lon: float, max_lon: float) -> float:
    """Midpoint longitude, correctly handling antimeridian-crossing spans.

    A plain (min_lon + max_lon) / 2 is wrong whenever min_lon > max_lon --
    e.g. "beringia": (150, 55, -140, 75) naively averages to +5 degrees
    (near Nigeria) instead of the real center near +-175 (the dateline,
    where Beringia actually sits) -- making that entry unreachable for any
    real query, including the project's own flagship Yukon/Beringian
    palaeo-fauna dataset.
    """
    if min_lon > max_lon:
        center = (min_lon + max_lon + 360.0) / 2.0
        if center > 180.0:
            center -= 360.0
        return center
    return (min_lon + max_lon) / 2.0


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

@dataclass
class PlausibilityConfig:
    """Configuration for a plausibility query.

    Parameters
    ----------
    bbox:
        (min_lon, min_lat, max_lon, max_lat) WGS84 for the site.
    age_years:
        Estimated age in years BP.  Used to scale the geographic query region
        and select a palaeo time period.  0 = modern.
    taxa_groups:
        List of FlyGuide organism group keywords (e.g. ``["animals", "plants"]``).
        Defaults to ``["animals", "plants"]`` when empty.
    flyguide_dir:
        Path to the FlyGuide directory containing ``gbif_query.py`` and
        ``flyguide_palaeo_sources.py``.  Defaults to looking up ``FLYGUIDE_DIR``
        environment variable, then ``~/software/TackleBox/FlyGuide``.
    include_palaeo:
        Query Neotoma/PBDB fossil databases (requires internet).  True by default.
    include_gbif:
        Query GBIF occurrence database (requires internet).  True by default.
    cache_dir:
        Directory for GBIF/palaeo caching.  Defaults to ``~/.cache/fillet/plausibility``.
    plausible_weight:
        Weight assigned to taxa confirmed at Tier 1 (native, age-scaled bbox).
        Default 1.25 (modest positive prior).  Applies via
        ``--regional-prior-weight``.
    tier2_scale_multiplier:
        Additional multiplier (on top of the age-based scale) for Tier 2's
        "regional buffer" bbox.  Default 2.5.
    tier3_scale_multiplier:
        Additional multiplier (on top of the age-based scale) for Tier 3's
        "continental" bbox.  Default 7.0.
    tier2_weight:
        Weight for taxa found in Tier 2 but not Tier 1 — plausible, found
        nearby but outside the tight native window.  Default 0.875.
    tier3_weight:
        Weight for taxa found in Tier 3 but not Tiers 1/2 — plausible at a
        broad geographic scale, real caution warranted.  Default 0.55.
    default_weight:
        Weight for taxa NOT found in GBIF or palaeo data but explicitly listed
        in an implausible category.  Not currently used (unlisted taxa return 1.0
        from relic_lca), but reserved for future implausible-list support.
    include_builtin_db:
        Query Fillet's bundled offline Quaternary palaeo database as an
        additional source. Used as (1) an automatic fallback whenever
        FlyGuide/live network queries fail or ``flyguide_dir`` can't be
        found, and (2) an always-on supplement merged with live results at
        the same geographic tier (``setdefault`` -- live-query results
        always win when both a live and a built-in record exist for the same
        taxon, since the built-in DB is the fallback, not the primary
        source). True by default, so a fallback source is always available.
    builtin_db_path:
        Path to the bundled palaeo database SQLite file. Defaults to looking up
        ``FILLET_PALAEO_DB`` environment variable, then a packaged
        ``src/fillet/data/palaeo_db/builtin_palaeo.sqlite`` location. Missing
        file is a silent no-op (``read_builtin_palaeo_db`` returns ``[]``) --
        see that function's docstring.
    """
    bbox: Tuple[float, float, float, float] = (-180.0, -90.0, 180.0, 90.0)
    age_years: float = 0.0
    taxa_groups: List[str] = field(default_factory=lambda: ["animals", "plants"])
    flyguide_dir: Optional[str] = None
    include_palaeo: bool = True
    include_gbif: bool = True
    cache_dir: Optional[str] = None
    plausible_weight: float = 1.25
    tier2_scale_multiplier: float = 2.5
    tier3_scale_multiplier: float = 7.0
    tier2_weight: float = 0.875
    tier3_weight: float = 0.55
    default_weight: float = 1.0
    include_builtin_db: bool = True
    builtin_db_path: Optional[str] = None


# ---------------------------------------------------------------------------
# FlyGuide subprocess calls
# ---------------------------------------------------------------------------

_MAX_EXTENT_LON_SPAN_DEG = 90.0
_MAX_EXTENT_LAT_SPAN_DEG = 60.0


def _neutralise_genus_only(row: Dict[str, str]) -> None:
    """Genus keys synthesised from a species row must not confirm or boost
    congeners (a gaur record is no evidence for Bos taurus): weight 1.0 and a
    category the eco-support check ignores."""
    if row.get("_genus_only"):
        row["weight"] = "1.0"
        row["plausibility_category"] = "genus_only_neutral"


def _select_palaeo_merged_csv(prefix: Path) -> Path:
    """Deterministically pick the merged output of flyguide_palaeo_sources for
    *prefix*: the file it actually writes (``_merged_gbif.csv``), then the
    legacy ``_merged.csv`` name, then any other file with "merged" in its name
    (sorted). Never falls back to a single-source file (e.g. PBDB-only), which
    would silently drop the other sources. Returns a non-existent path when
    nothing qualifies."""
    for suffix in ("_merged_gbif.csv", "_merged.csv"):
        cand = Path(f"{prefix}{suffix}")
        if cand.exists():
            return cand
    others = sorted(prefix.parent.glob(f"{prefix.name}*merged*.csv"))
    if others:
        return others[0]
    return Path(f"{prefix}_merged_gbif.csv")


def _default_builtin_db_path() -> Path:
    """Packaged location for the bundled palaeo database -- same pattern as
    ``default_config.toml``'s packaged location in ``config.py``. A missing file
    here is expected and normal until a packaged build actually ships one."""
    return Path(__file__).resolve().parent / "data" / "palaeo_db" / "builtin_palaeo.sqlite"


def _find_builtin_db_path(cfg: PlausibilityConfig) -> Path:
    if cfg.builtin_db_path:
        return Path(cfg.builtin_db_path)
    env_path = os.environ.get("FILLET_PALAEO_DB")
    if env_path:
        return Path(env_path)
    return _default_builtin_db_path()


def _query_builtin_db(
    cfg: "PlausibilityConfig",
    tier_bboxes: List[Tuple[float, float, float, float]],
    tier_weights: Tuple[float, float, float],
    tier_gbif_categories: Tuple[str, str, str],
    tier_region_names: List[str],
    period_label: str,
    all_taxa: Dict[str, Dict[str, str]],
) -> None:
    """Query the bundled offline palaeo database and merge results into *all_taxa*,
    IN PLACE, using the same best-tier-wins pattern the live GBIF/palaeo loops above use
    -- a taxon already confirmed by a live query keeps that result; the built-in DB only
    fills gaps live queries didn't cover (or couldn't run at all, e.g. no network/
    FlyGuide access).

    IMPORTANT: this function's own records can independently confirm the SAME taxon at
    DIFFERENT tiers (e.g. the same species present in both PHYLACINE and PBDB, one
    matching only the broad tier and the other matching native) -- a real, common case
    given the built-in DB merges 6 independent sources. A naive per-record
    ``all_taxa.setdefault()`` would be order-dependent: whichever record happens to come
    first in ``read_builtin_palaeo_db()``'s result order wins, regardless of which is
    actually the best tier -- silently flipping a real taxon's weight (0.55 vs 1.25)
    purely based on SQLite row order, with no protection for the
    multiple-records-same-taxon case. Instead, this first finds each taxon's own BEST
    tier across ALL of its built-in-DB records, then merges exactly once per taxon --
    order-independent by construction, and still never overriding a live-query result
    (the final merge still uses ``setdefault`` against the ``all_taxa`` dict the live
    queries already populated).

    Matches a record's presence-extent bbox (``lat_min``/``lat_max``/``lon_min``/
    ``lon_max``, when the source provides it) against each tier's bbox via OVERLAP, not
    point-containment -- a single representative centroid (e.g. one point for all of
    Canada) can fall well outside a small query bbox even though the species' real range
    clearly overlaps it (confirmed in practice against PHYLACINE's extraction). Falls
    back to point-containment against ``lat``/``lon`` alone when no extent is given (a
    future literature-table source, e.g. Sandom et al. 2014, may only ever have one
    representative point per country). A record with neither extent nor point (a pure
    ``species_region_list`` entry with only a country/continent name) isn't
    geographically matchable here at all yet -- name-based region matching is a known,
    documented gap, not silently mishandled.
    """
    from .palaeo_db import read_builtin_palaeo_db

    db_path = _find_builtin_db_path(cfg)
    records = read_builtin_palaeo_db(db_path)
    if not records:
        return

    def _tier_for_bbox(
        r_lat_min: float, r_lat_max: float, r_lon_min: float, r_lon_max: float,
    ) -> Optional[int]:
        for tier_i, (min_lon, min_lat, max_lon, max_lat) in enumerate(tier_bboxes):
            if not (r_lat_min <= max_lat and r_lat_max >= min_lat):
                continue
            if min_lon > max_lon:
                # Antimeridian-wrapping tier bbox (see _lon_center()'s docstring) --
                # a real record's lon range (always normally-ordered) overlaps it if it
                # overlaps either of the two real segments the wraparound represents.
                lon_overlap = r_lon_min <= 180.0 and r_lon_max >= min_lon or r_lon_min <= max_lon and r_lon_max >= -180.0
            else:
                lon_overlap = r_lon_min <= max_lon and r_lon_max >= min_lon
            if lon_overlap:
                return tier_i
        return None

    best_by_taxon: Dict[str, Tuple[int, Dict[str, str]]] = {}
    for rec in records:
        if rec.lat_min is not None and rec.lat_max is not None and rec.lon_min is not None and rec.lon_max is not None:
            # A presence-extent rectangle is only a bounding box of the real range;
            # a wide one matches any site in its latitude band (and a lon span near
            # 360 is an antimeridian-wrapped range). Such a record cannot confirm a
            # location, so it is left out (neutral weight) rather than boosted.
            if (rec.lon_max - rec.lon_min) >= _MAX_EXTENT_LON_SPAN_DEG or (
                rec.lat_max - rec.lat_min
            ) >= _MAX_EXTENT_LAT_SPAN_DEG:
                continue
            tier_i = _tier_for_bbox(rec.lat_min, rec.lat_max, rec.lon_min, rec.lon_max)
        elif rec.lat is not None and rec.lon is not None:
            tier_i = _tier_for_bbox(rec.lat, rec.lat, rec.lon, rec.lon)
        else:
            continue
        if tier_i is None:
            continue
        prev = best_by_taxon.get(rec.taxon_name)
        if prev is not None and prev[0] <= tier_i:
            continue  # already have an equal-or-better tier for this taxon from another record
        row = {
            "species": rec.taxon_name,
            "plausibility_source": f"builtin_db:{rec.source}",
            "plausibility_category": tier_gbif_categories[tier_i],
            "weight": str(tier_weights[tier_i]),
            "region": tier_region_names[tier_i],
            "period": period_label,
        }
        best_by_taxon[rec.taxon_name] = (tier_i, row)

    for name, (_tier_i, row) in best_by_taxon.items():
        all_taxa.setdefault(name, row)


def _find_flyguide_dir(cfg: PlausibilityConfig) -> Optional[Path]:
    if cfg.flyguide_dir:
        p = Path(cfg.flyguide_dir)
        if (p / "gbif_query.py").exists():
            return p
        log.warning("flyguide_dir %s does not contain gbif_query.py", p)
        return None
    env_dir = os.environ.get("FLYGUIDE_DIR")
    if env_dir:
        p = Path(env_dir)
        if (p / "gbif_query.py").exists():
            return p
    default = Path.home() / "software" / "TackleBox" / "FlyGuide"
    if (default / "gbif_query.py").exists():
        return default
    return None


_GBIF_GROUP_ALIASES: Dict[str, str] = {
    "animals": "animalia",
    "plants": "plantae",
    "fungi": "fungi",
    "birds": "aves",
    "mammals": "mammalia",
    "reptiles": "reptiles",
    "fish": "actinopterygii",
    "amphibians": "amphibia",
    "insects": "insecta",
    "vertebrates": "vertebrata",
}

# Finer-than-kingdom groups relic_lca.py's _eco_coverage_sufficient() actually
# discriminates on (mirrors _ECO_GROUP_DETECT_ORDER there exactly). Under the
# CLI's own default (--taxa animals plants, also FILLET_MANUAL.md's own
# recommended example), group_density only ever gets an "animals" entry --
# every finer group's lookup falls back to that single kingdom-wide bucket via
# _ECO_GROUP_FALLBACK_CHAIN, which (being a whole-kingdom query) clears the
# calibrated species/occurrence bar in virtually any region with terrestrial
# life at all. That would silently defeat the coverage-density safeguard's
# entire purpose for exactly the case it exists to catch (a genuinely thin
# group, e.g. fish/reptiles/amphibians in a Yukon-like region, wrongly reading
# as "well covered" because mammals+birds+everything-else in Animalia together
# clear the bar). Below, whenever "animals" is queried, also issue density-ONLY
# queries (not added to all_taxa/the output TSV -- animals already covers all
# of them, re-adding would just be redundant) for each of these finer groups
# not already explicitly requested, at tier 1 only.
_ECO_DENSITY_BREAKDOWN_GROUPS: Tuple[str, ...] = (
    "mammals", "birds", "fish", "amphibians", "insects", "reptiles",
)


_GBIF_OUTPUT_FIELDS = [
    "species", "genus", "kingdom", "phylum", "scientificName", "taxonRank",
    "source", "source_database", "ncbi_search_name", "canonical_binomial",
    "gbif_occurrence_count", "gbif_taxon_name", "region", "country",
    "continent", "basis_of_record", "name_cleaning_status",
]


def _merge_gbif_csvs(paths: List[Path], out_csv: Path) -> None:
    """Merge 2+ gbif_query.py output CSVs into one, keyed by species name.

    Used only for antimeridian-wraparound bboxes (see _run_gbif_query), where the
    single query is split into two disjoint-longitude halves -- a species present
    in both halves has genuinely distinct occurrence sets, so occurrence counts
    are summed rather than one half's row simply overwriting the other's."""
    merged: Dict[str, Dict[str, str]] = {}
    for path in paths:
        if not path.exists():
            continue
        with open(path, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                species = row.get("species", "")
                if not species:
                    continue
                existing = merged.get(species)
                if existing is None:
                    merged[species] = dict(row)
                else:
                    try:
                        existing["gbif_occurrence_count"] = str(
                            int(existing.get("gbif_occurrence_count", 0) or 0)
                            + int(row.get("gbif_occurrence_count", 0) or 0)
                        )
                    except ValueError:
                        pass
    with open(out_csv, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=_GBIF_OUTPUT_FIELDS, extrasaction="ignore")
        writer.writeheader()
        for species in sorted(merged):
            writer.writerow(merged[species])


def _run_gbif_query(
    fg_dir: Path,
    taxon: str,
    bbox: Tuple[float, float, float, float],
    out_csv: Path,
    cache_dir: Optional[str],
) -> bool:
    """Call gbif_query.py; return True on success.

    *bbox* may use the antimeridian-wraparound convention (min_lon > max_lon,
    see point_to_bbox/expand_bbox) for a site near the dateline (e.g. Beringia).
    gbif_query.py itself has no wraparound awareness -- it passes bbox straight
    through to GBIF's decimalLongitude API parameter as a plain "min,max" range,
    which silently matches ZERO records when min > max (not an error, just an
    empty result). This splits a wraparound bbox into two ordinary
    (non-wrapping) queries -- [min_lon, 180] and [-180, max_lon] -- and merges
    their results, rather than teaching gbif_query.py (a separate
    TackleBox/FlyGuide script) about this convention."""
    gbif_taxon = _GBIF_GROUP_ALIASES.get(taxon.lower(), taxon)

    if bbox[0] > bbox[2]:
        # Wraparound: query both halves separately, merge results.
        min_lon, min_lat, max_lon, max_lat = bbox
        half_a = (min_lon, min_lat, 180.0, max_lat)
        half_b = (-180.0, min_lat, max_lon, max_lat)
        with tempfile.TemporaryDirectory() as tmpdir:
            path_a = Path(tmpdir) / "half_a.csv"
            path_b = Path(tmpdir) / "half_b.csv"
            ok_a = _run_gbif_query(fg_dir, taxon, half_a, path_a, cache_dir)
            ok_b = _run_gbif_query(fg_dir, taxon, half_b, path_b, cache_dir)
            if not ok_a and not ok_b:
                return False
            _merge_gbif_csvs([path_a, path_b], out_csv)
            return out_csv.exists()

    bbox_str = f"{bbox[0]},{bbox[1]},{bbox[2]},{bbox[3]}"
    cmd = [
        sys.executable,
        str(fg_dir / "gbif_query.py"),
        "--taxon", gbif_taxon,
        f"--bbox={bbox_str}",  # = form avoids argparse confusion with leading minus
        "--out", str(out_csv),
    ]
    if cache_dir:
        cmd += ["--cache-dir", str(cache_dir)]
    log.info("GBIF query: taxon=%s bbox=%s", gbif_taxon, bbox_str)
    try:
        result = subprocess.run(
            cmd, capture_output=True, text=True, timeout=300
        )
        if result.returncode != 0:
            log.warning("gbif_query.py exited %d: %s", result.returncode, result.stderr[:500])
            return False
        return out_csv.exists()
    except subprocess.TimeoutExpired:
        log.warning("gbif_query.py timed out for taxon=%s", taxon)
        return False
    except Exception as exc:
        log.warning("gbif_query.py failed: %s", exc)
        return False


def _run_palaeo_query(
    fg_dir: Path,
    region: str,
    period: str,
    organisms: str,
    out_prefix: Path,
    cache_dir: Optional[str],
) -> bool:
    """Call flyguide_palaeo_sources.py; return True if it produced a usable
    merged output, even when its own exit code is non-zero.

    flyguide_palaeo_sources.py queries MULTIPLE independent palaeo sources
    (Neotoma, PBDB) and merges whichever succeed -- one source failing is
    handled internally as a WARNING, not fatal. A Tier 3 ("broad",
    continental-scale) query against the "global" region can hit Neotoma's
    own API returning HTTP 500 for the resulting huge bbox polygon (a genuine
    Neotoma-side scale limitation, not a FlyGuide or Fillet bug), while PBDB
    alone can still return a large, usable set of real taxa in the merged
    CSV. flyguide_palaeo_sources.py's own exit code of 1 only signals "not
    every source succeeded" -- treating any non-zero exit as total failure
    would silently discard a perfectly good partial result, at exactly the
    tier (broad/continental) most likely to hit this kind of backend scale
    limit in the first place. This checks for a real, non-empty merged
    output file before giving up.
    """
    cmd = [
        sys.executable,
        str(fg_dir / "flyguide_palaeo_sources.py"),
        "--region", region,
        "--period", period,
        "--organisms", organisms,
        "--out-prefix", str(out_prefix),
    ]
    log.info("Palaeo query: region=%s period=%s organisms=%s", region, period, organisms)
    try:
        result = subprocess.run(
            cmd, capture_output=True, text=True, timeout=600
        )
        if result.returncode == 0:
            return True
        candidates = sorted(out_prefix.parent.glob(f"{out_prefix.name}*merged*.csv"))
        if candidates and candidates[0].stat().st_size > 0:
            log.info(
                "flyguide_palaeo_sources.py exited %d but produced a real merged "
                "output (%s) -- at least one palaeo source succeeded; using the "
                "partial result instead of discarding it.",
                result.returncode, candidates[0],
            )
            return True
        log.warning("flyguide_palaeo_sources.py exited %d: %s",
                    result.returncode, result.stderr[:500])
        return False
    except subprocess.TimeoutExpired:
        log.warning("flyguide_palaeo_sources.py timed out")
        return False
    except Exception as exc:
        log.warning("flyguide_palaeo_sources.py failed: %s", exc)
        return False


# ---------------------------------------------------------------------------
# CSV parsing
# ---------------------------------------------------------------------------

def _count_gbif_species_and_occurrences(path: Path) -> Dict[str, float]:
    """Real distinct-species count + summed gbif_occurrence_count straight from
    a gbif_query.py output CSV -- deliberately NOT via _load_gbif_csv(), whose
    returned dict also adds a genus-keyed duplicate entry for any genus not
    already claimed by another species in the same file (so the matching
    logic below can also confirm a bare genus-rank plausibility entry). That
    duplication is desirable for name-matching but would silently double-
    count both n_species and total_occurrence_count here for any file where
    most genera have exactly one species -- confirmed by a real test case
    (2 species, 2 distinct genera -> _load_gbif_csv() dict has 4 entries).
    """
    n_species = 0.0
    total_occ = 0.0
    if not path.exists():
        return {"n_species": 0.0, "total_occurrence_count": 0.0}
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            name = (row.get("species") or row.get("scientific_name") or "").strip()
            if not name:
                continue
            n_species += 1.0
            try:
                total_occ += float(row.get("gbif_occurrence_count") or 0)
            except (TypeError, ValueError):
                pass
    return {"n_species": n_species, "total_occurrence_count": total_occ}


def _load_gbif_csv(path: Path) -> Dict[str, Dict[str, str]]:
    """Load a gbif_query.py output CSV → {scientific_name: row_dict}."""
    taxa: Dict[str, Dict[str, str]] = {}
    if not path.exists():
        return taxa
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            name = (row.get("species") or row.get("scientific_name") or "").strip()
            if name:
                taxa[name] = dict(row)
            genus = (row.get("genus") or "").strip()
            if genus and genus not in taxa:
                # A genus key derived from one species' record says nothing about
                # its congeners: mark it so callers keep it neutral (never a boost).
                grow = dict(row)
                grow["_genus_only"] = "1"
                taxa[genus] = grow
    return taxa


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------

def generate_plausibility(
    cfg: PlausibilityConfig,
    output_path: str | Path,
    verbose: bool = False,
) -> Dict[str, float]:
    """Generate a plausibility TSV from FlyGuide data.

    Queries three concentric geographic tiers (native / regional buffer /
    continental — see module docstring) rather than one. A taxon found in
    more than one tier keeps its best (smallest/native) tier's weight, via
    ``setdefault`` and tier-ascending query order below.

    Returns a ``{scientific_name: weight}`` dict (also written to *output_path*
    as a TSV compatible with ``read_regional_taxa()``).

    If FlyGuide is not available or network queries fail, writes an empty TSV
    and returns an empty dict (non-fatal; warning is logged).
    """
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    scale, period, period_label = _age_params(cfg.age_years)

    # Tier 1 (native) is exactly the original single-bbox/scale behavior --
    # a taxon confirmed here sees no change in weight at all.
    tier_scales = (scale, scale * cfg.tier2_scale_multiplier, scale * cfg.tier3_scale_multiplier)
    tier_weights = (cfg.plausible_weight, cfg.tier2_weight, cfg.tier3_weight)
    tier_bboxes = [expand_bbox(cfg.bbox, s) for s in tier_scales]
    tier_gbif_categories = ("extant_in_region", "extant_nearby_region", "extant_broad_region")
    tier_palaeo_suffixes = ("", "_nearby", "_broad")

    # Palaeo tiers broaden the NAMED region instead of the bbox -- see
    # _broaden_region()'s docstring for why bbox-widening alone doesn't work
    # for the center-based _bbox_to_region_name() lookup.
    tier_region_names = [_bbox_to_region_name(tier_bboxes[0])]
    tier_region_names.append(_broaden_region(tier_region_names[0]))
    tier_region_names.append(_broaden_region(tier_region_names[1]))
    region_name = tier_region_names[0]

    if verbose:
        log.info(
            "Plausibility: age=%.0f yr, period=%s, tiers: native=%.1f× (%s), "
            "nearby=%.1f× (%s), broad=%.1f× (%s)",
            cfg.age_years, period,
            tier_scales[0], tier_region_names[0],
            tier_scales[1], tier_region_names[1],
            tier_scales[2], tier_region_names[2],
        )

    fg_dir = _find_flyguide_dir(cfg)
    if fg_dir is None:
        # Falls through to the include_builtin_db query below instead of
        # returning early with an empty TSV, so a missing FlyGuide install or
        # network outage doesn't silently disable ecological plausibility
        # entirely -- only actually writes an empty TSV if the built-in DB
        # also finds nothing (or is disabled).
        if cfg.include_builtin_db and cfg.include_palaeo and cfg.age_years > 500:
            log.warning(
                "FlyGuide not found — set FLYGUIDE_DIR or pass flyguide_dir=. "
                "No live GBIF/palaeo queries will run; falling back to the bundled offline "
                "palaeo database only (pass include_builtin_db=False for an empty table)."
            )
        else:
            log.warning(
                "FlyGuide not found — set FLYGUIDE_DIR or pass flyguide_dir=. "
                "No live GBIF/palaeo queries will run, and the bundled offline database is "
                "not used either (it requires include_palaeo=True, include_builtin_db=True "
                "and a sample age above 500 years), so the plausibility table will be empty."
            )

    cache_dir = cfg.cache_dir or str(Path.home() / ".cache" / "fillet" / "plausibility")
    Path(cache_dir).mkdir(parents=True, exist_ok=True)

    taxa_groups = cfg.taxa_groups or ["animals", "plants"]
    all_taxa: Dict[str, Dict[str, str]] = {}
    # Taxonomic-group sampling-density safeguard: per-group coverage density
    # at the NATIVE (tier 1) scale -- "how much does GBIF actually know about
    # this kind of organism in this specific site's region," reusing the
    # gbif_occurrence_count field gbif_query.py already returns per species.
    # Computed at tier 1 only (not the broader tiers) since that's the
    # geographic scope the density question is actually about -- a thin
    # native-tier query is the real "this group is undersampled HERE" signal;
    # a thin broad-tier query is just expected (broad tiers exist to catch
    # rare matches, not to be dense). See relic_lca.py's
    # _eco_coverage_sufficient() for how this feeds into eco_checked.
    group_density: Dict[str, Dict[str, float]] = {}

    if fg_dir is not None:
        with tempfile.TemporaryDirectory(prefix="fillet_plaus_") as tmpdir:
            tmp = Path(tmpdir)

            # GBIF queries -- one per tier per group, native tier first so
            # setdefault() below always lets the BEST (smallest) tier a taxon
            # appears in win over a later, weaker tier.
            if cfg.include_gbif:
                seen_bboxes: List[Tuple[float, float, float, float]] = []
                for tier_i, bbox_t in enumerate(tier_bboxes):
                    if bbox_t in seen_bboxes:
                        # Clamping at ±180/±90 can make a wider tier's bbox
                        # identical to a narrower one (e.g. a near-global site);
                        # skip the redundant query -- setdefault means it could
                        # never win over the already-recorded narrower tier anyway.
                        continue
                    seen_bboxes.append(bbox_t)
                    weight_t = tier_weights[tier_i]
                    cat_t = tier_gbif_categories[tier_i]
                    for group in taxa_groups:
                        out_csv = tmp / f"gbif_{group}_t{tier_i}.csv"
                        ok = _run_gbif_query(fg_dir, group, bbox_t, out_csv, cache_dir)
                        if ok:
                            rows = _load_gbif_csv(out_csv)
                            if tier_i == 0:
                                group_density[group] = _count_gbif_species_and_occurrences(out_csv)
                            for name, row in rows.items():
                                row["plausibility_source"] = "gbif"
                                row["plausibility_category"] = cat_t
                                row["weight"] = str(weight_t)
                                row["region"] = tier_region_names[tier_i]
                                row["period"] = period_label
                                _neutralise_genus_only(row)
                                all_taxa.setdefault(name, row)

                # See _ECO_DENSITY_BREAKDOWN_GROUPS's comment: "animals" alone
                # can't populate the finer per-group density entries
                # _eco_coverage_sufficient() actually looks up. Density-only
                # (never added to all_taxa/the output TSV) and tier-1 only, to
                # match the existing native-tier-only density computation above.
                taxa_groups_lower = {g.lower() for g in taxa_groups}
                if "animals" in taxa_groups_lower:
                    for fine_group in _ECO_DENSITY_BREAKDOWN_GROUPS:
                        if fine_group in taxa_groups_lower or fine_group in group_density:
                            continue
                        out_csv = tmp / f"gbif_density_{fine_group}_t0.csv"
                        ok = _run_gbif_query(fg_dir, fine_group, tier_bboxes[0], out_csv, cache_dir)
                        if ok:
                            group_density[fine_group] = _count_gbif_species_and_occurrences(out_csv)

            # Palaeo queries (if sample has meaningful age) -- same tier/setdefault
            # pattern, broadening the named region per tier instead of the bbox.
            if cfg.include_palaeo and cfg.age_years > 500:
                seen_regions: List[str] = []
                for tier_i, region_t in enumerate(tier_region_names):
                    if region_t in seen_regions:
                        continue
                    seen_regions.append(region_t)
                    weight_t = tier_weights[tier_i]
                    cat_suffix = tier_palaeo_suffixes[tier_i]
                    for group in taxa_groups:
                        palaeo_group = _to_palaeo_group(group)
                        if palaeo_group is None:
                            continue
                        prefix = tmp / f"palaeo_{group}_{period}_t{tier_i}"
                        ok = _run_palaeo_query(fg_dir, region_t, period, palaeo_group, prefix, cache_dir)
                        if ok:
                            merged = _select_palaeo_merged_csv(prefix)
                            rows = _load_gbif_csv(merged)
                            for name, row in rows.items():
                                row["plausibility_source"] = "palaeo"
                                row["plausibility_category"] = f"fossil_{period}{cat_suffix}"
                                row["weight"] = str(weight_t)
                                row["region"] = region_t
                                row["period"] = period_label
                                _neutralise_genus_only(row)
                                all_taxa.setdefault(name, row)

    # The bundled DB is a palaeo (fossil/extinct-range) source: it is gated exactly
    # like the live palaeo queries, so --no-palaeo and modern samples never get it.
    if cfg.include_builtin_db and cfg.include_palaeo and cfg.age_years > 500:
        _query_builtin_db(
            cfg, tier_bboxes, tier_weights, tier_gbif_categories, tier_region_names,
            period_label, all_taxa,
        )

    weights = {
        name: float(row.get("weight", cfg.plausible_weight)) for name, row in all_taxa.items()
        if row.get("plausibility_category") != "genus_only_neutral"
    }
    _write_tsv(output_path, all_taxa, cfg.plausible_weight, period_label, region_name)
    _write_coverage_density(_coverage_density_path(output_path), group_density)

    n_native = sum(1 for w in weights.values() if w == cfg.plausible_weight)
    n_nearby = sum(1 for w in weights.values() if w == cfg.tier2_weight)
    n_broad = sum(1 for w in weights.values() if w == cfg.tier3_weight)
    log.info(
        "Plausibility: %d taxa confirmed from GBIF/palaeo (native=%d, nearby=%d, broad=%d) → %s",
        len(weights), n_native, n_nearby, n_broad, output_path,
    )
    return weights


def _per_sample_cache_root(cache_dir: Optional[str | Path]) -> Path:
    """Default location for per-sample-generated plausibility tables -- a
    subdirectory of the standard plausibility cache root, kept visually
    distinct from generate_plausibility()'s own GBIF/palaeo query-response
    cache (a sibling directory, populated by cfg.cache_dir separately)."""
    if cache_dir:
        return Path(cache_dir)
    return Path.home() / ".cache" / "fillet" / "plausibility" / "per_sample"


def build_sample_plausibility(
    lat: float,
    lon: float,
    age_years: float = 0.0,
    precision: str = "site",
    radius_km: Optional[float] = None,
    taxa_groups: Optional[List[str]] = None,
    cache_dir: Optional[str | Path] = None,
    flyguide_dir: Optional[str] = None,
    include_builtin_db: bool = True,
    builtin_db_path: Optional[str] = None,
    verbose: bool = False,
    include_palaeo: bool = True,
) -> Path:
    """Build (or reuse a cached copy of) a plausibility table for one sample's
    origin -- the per-sample entry point behind `fillet batch`'s automatic
    per-sample ecological plausibility (see FILLET_MANUAL.md Section 13.2.8).

    Unlike `generate_plausibility()`, which always writes to a caller-given
    `output_path`, this function OWNS its output location: it computes a
    deterministic cache path from the rounded (lat, lon, age_years,
    radius_km, taxa_groups) tuple and returns the existing file unchanged if
    one is already there -- so multiple samples sharing a site/age (a common
    real case: a batch with several libraries from the same excavation)
    only pay the GBIF/palaeo query cost once, both within one batch run and
    across separate runs. Rounding (3 decimal places on lat/lon, ~110m at the
    equator; 1 decimal place on age_years/radius_km) is deliberately coarser
    than floating-point equality -- two samples logged as "64.06001" and
    "64.06003" are the same site for this purpose, not a cache miss.

    *precision*/*radius_km* follow `--precision`/`--radius-km`'s exact
    semantics (radius_km overrides precision when both are given); a missing/
    unrecognised precision string falls back to "site" rather than raising,
    since a batch metadata sheet's `eco_precision` column is optional and a
    typo here shouldn't abort an otherwise-valid batch row.
    """
    resolved_taxa = list(taxa_groups) if taxa_groups else ["animals", "plants"]
    resolved_radius = (
        float(radius_km) if radius_km is not None
        else POINT_PRECISION_RADIUS_KM.get(precision, POINT_PRECISION_RADIUS_KM["site"])
    )

    cache_root = _per_sample_cache_root(cache_dir)
    cache_root.mkdir(parents=True, exist_ok=True)
    key = "|".join([
        f"{round(float(lat), 3)}", f"{round(float(lon), 3)}",
        f"{round(float(age_years), 1)}", f"{round(resolved_radius, 1)}",
        ",".join(sorted(t.lower() for t in resolved_taxa)),
    # "v2" retires cached tables built before the geometry/genus/palaeo-gating fixes.
    ] + (["v2"] if include_palaeo else ["v2", "nopalaeo"]))
    key_hash = hashlib.sha1(key.encode("utf-8")).hexdigest()[:16]
    out_path = cache_root / f"plaus_{key_hash}.tsv"

    if out_path.exists():
        log.info("Per-sample plausibility: reusing cached table for (%.3f, %.3f) → %s",
                  lat, lon, out_path)
        return out_path

    bbox = point_to_bbox(float(lat), float(lon), resolved_radius)
    cfg = PlausibilityConfig(
        bbox=bbox,
        age_years=float(age_years),
        taxa_groups=resolved_taxa,
        flyguide_dir=flyguide_dir,
        include_builtin_db=include_builtin_db,
        builtin_db_path=builtin_db_path,
        include_palaeo=include_palaeo,
    )
    generate_plausibility(cfg, output_path=out_path, verbose=verbose)
    return out_path


def _to_palaeo_group(gbif_group: str) -> Optional[str]:
    """Map a GBIF taxon group to the palaeo sources vocabulary."""
    _MAP = {
        "animals": "animals",
        "animalia": "animals",
        "mammals": "mammals",
        "mammalia": "mammals",
        "plants": "plants",
        "plantae": "plants",
        "fungi": "fungi",
        "birds": "birds",
        "aves": "birds",
        "fish": "fish",
        "reptiles": "reptiles",
        "reptilia": "reptiles",
        "amphibians": "amphibians",
        "amphibia": "amphibians",
        "insects": "invertebrates",
        "insecta": "invertebrates",
        "vertebrates": "vertebrates",
        "vertebrata": "vertebrates",
    }
    # Bacteria/Archaea have no meaningful palaeo record in Neotoma/PBDB
    _SKIP = {"bacteria", "archaea", "viruses", "algae", "chromista"}
    key = gbif_group.lower()
    if key in _SKIP:
        return None
    return _MAP.get(key, "animals")


def _write_tsv(
    path: Path,
    taxa: Dict[str, Dict[str, str]],
    weight: float = 1.25,
    period_label: str = "",
    region_name: str = "",
) -> None:
    """Write regional_taxa-compatible TSV."""
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow([
            "name", "weight", "plausibility_source", "plausibility_category",
            "kingdom", "phylum", "region", "period",
        ])
        for name, row in sorted(taxa.items()):
            writer.writerow([
                name,
                row.get("weight", str(weight)),
                row.get("plausibility_source", ""),
                row.get("plausibility_category", ""),
                row.get("kingdom", ""),
                row.get("phylum", ""),
                row.get("region", region_name),
                row.get("period", period_label),
            ])


def _coverage_density_path(plausibility_tsv_path: str | Path) -> Path:
    """Companion file path for a given plausibility.tsv output path -- holds the
    per-taxonomic-group coverage-density scores. A small companion file (not a
    header block in the main TSV) so read_regional_taxa()/the main TSV format
    stay completely unchanged for callers that don't use coverage-density data."""
    p = Path(plausibility_tsv_path)
    return p.with_name(p.stem + ".coverage_density.tsv")


def _write_coverage_density(path: Path, group_density: Dict[str, Dict[str, float]]) -> None:
    if not group_density:
        return
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["taxa_group", "n_species", "total_occurrence_count"])
        for group, d in sorted(group_density.items()):
            writer.writerow([group, d["n_species"], d["total_occurrence_count"]])


def read_coverage_density(path: str | Path) -> Dict[str, Dict[str, float]]:
    """Read a coverage-density companion file written by generate_plausibility().

    Returns {} if the file doesn't exist (an older plausibility.tsv without a
    companion file, or a run with no --regional-taxa at all) -- callers must
    treat an empty/missing result as "no density data available", NOT as
    "every group is insufficiently covered". See
    relic_lca._eco_coverage_sufficient()'s docstring for why the absence of
    density data must default to permissive, not restrictive.
    """
    path = Path(path)
    if not path.exists():
        return {}
    out: Dict[str, Dict[str, float]] = {}
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            group = row.get("taxa_group")
            if not group:
                continue
            try:
                out[group] = {
                    "n_species": float(row.get("n_species") or 0),
                    "total_occurrence_count": float(row.get("total_occurrence_count") or 0),
                }
            except (TypeError, ValueError):
                continue
    return out
