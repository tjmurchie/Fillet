"""Ecological plausibility integration for Fillet.

Builds a taxon plausibility TSV compatible with Fillet's ``--regional-taxa`` /
``read_regional_taxa()`` system from two layers:

GBIF (live, via FlyGuide's ``gbif_query.py``) -- THREE concentric geographic bbox
tiers, so a taxon found just outside the site's native region reads as "found
nearby, mildly discounted" rather than "found on the other side of the world":

  - Tier 1 (native, today's age-scaled bbox):                weight 1.25
  - Tier 2 (regional buffer, native × tier2_scale_multiplier): weight 0.875
  - Tier 3 (continental, native × tier3_scale_multiplier):     weight 0.55
  - Not found in any tier: omitted → relic_lca returns 1.0 (neutral) by default

Only observation records are requested by default (basisOfRecord HUMAN_OBSERVATION
and MACHINE_OBSERVATION): museum specimens include fossils and captive animals, which
would otherwise "confirm" long-extinct or far-away taxa as present today.

Palaeo (offline, :mod:`fillet.palaeo_geo`) -- every dated, geolocated record of the
bundled palaeo database (plus any supplied raw records) judged by great-circle
distance from the site, landmass and age window: native / nearby / broad support
with the same weights, or an active ``implausible_fossil_range`` verdict (weight
``implausible_fossil_weight``) for taxa with many independent far records, no near
evidence, adequate fossil coverage around the site and no exemption. The palaeo layer
no longer depends on named regions, so every site is handled the same way.

The two layers are merged per taxon: the best supportive tier wins across sources,
and enough observation-basis GBIF occurrences override or soften a palaeo verdict
(see :func:`fillet.palaeo_geo.merge_tables`). Rows above genus rank are never written.

``eco_support`` in TaxonSummary is decided by relic_lca.py from each matched row's
category; the graduated weight itself only affects the separate continuous per-hit
``_regional_prior()`` multiplier in relic_lca.py.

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
import json
import logging
import math
import os
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

from . import palaeo_geo
from .palaeo_geo import GBIF_OBSERVATION_BASIS

log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Optional structured progress (off by default)
# ---------------------------------------------------------------------------

#: Set to a non-empty value other than "0" to print one ``@@fillet-progress {json}`` line per build event to
#: stderr. Nothing is printed otherwise.
PROGRESS_ENV = "FILLET_PROGRESS_EVENTS"
PROGRESS_PREFIX = "@@fillet-progress "
_progress_sink: Optional[Any] = None


def set_progress_sink(sink: Optional[Any]) -> None:
    """Install (or, with None, remove) an in-process callback ``sink(event: dict)`` that receives every build event.

    An exception raised by the sink propagates out of the build (a caller can use that to cancel between queries)."""
    global _progress_sink
    _progress_sink = sink


def progress_enabled() -> bool:
    return _progress_sink is not None or os.environ.get(PROGRESS_ENV, "").strip() not in ("", "0")


def emit_progress(event: str, **fields: Any) -> None:
    """Report one build event to the installed sink and, when :data:`PROGRESS_ENV` is set, to stderr as a JSON line."""
    if not progress_enabled():
        return
    payload: Dict[str, Any] = {"event": event, **fields}
    if _progress_sink is not None:
        _progress_sink(payload)
    if os.environ.get(PROGRESS_ENV, "").strip() not in ("", "0"):
        try:
            sys.stderr.write(PROGRESS_PREFIX + json.dumps(payload, default=str, sort_keys=True) + "\n")
            sys.stderr.flush()
        except (OSError, ValueError):
            pass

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
    check) will need updating; ``fillet.palaeo_geo``'s great-circle distances and
    ``site_from_bbox()`` handle it.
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
    Only a display label for the GBIF tier rows' ``region`` column (and for the live
    named-region palaeo helper ``_run_palaeo_query``); the palaeo layer itself is
    distance-based and never uses these names.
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

    Used for the Tier 2/3 region labels: ``_bbox_to_region_name`` picks the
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

# PlausibilityConfig fields that the per-sample builder accepts through ``evidence_settings``.
EVIDENCE_SETTING_KEYS = ("gbif_palaeo_conflict", "gbif_support_min_occurrences",
                         "gbif_support_min_occurrences_groups", "pollen_distance_factor",
                         "pollen_max_tier", "plausible_taxa_path", "plausible_taxa_extra",
                         "captive_prone", "captive_prone_path", "gbif_basis_of_record")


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
        Use Fillet's bundled offline Quaternary palaeo database as the palaeo
        layer's evidence pool (gated like every palaeo source: needs
        ``include_palaeo`` and a sample older than 500 years). Its records are
        judged point by point (:mod:`fillet.palaeo_geo`) and merged with the GBIF
        rows by best supportive tier across sources -- neither source shadows the
        other. True by default.
    builtin_db_path:
        Path to the bundled palaeo database SQLite file. Defaults to looking up
        ``FILLET_PALAEO_DB`` environment variable, then a packaged
        ``src/fillet/data/palaeo_db/builtin_palaeo.sqlite`` location. Missing
        file is a silent no-op (``read_builtin_palaeo_db`` returns ``[]``) --
        see that function's docstring.
    palaeo_r1_floor_km / palaeo_r2_floor_km / palaeo_r3_floor_km / palaeo_r3_cap_km:
        Palaeo distance tiers around the site, from the age-scaled native radius
        r (half the native bbox height): native R1 = max(r, 300 km); nearby
        R2 = max(tier2_scale_multiplier × r, 750 km); broad / exclusion
        R3 = clamp(tier3_scale_multiplier × r, 1,500, 2,500 km).
    palaeo_window_min_ka:
        Support window: records no older than age + max(age, this) count as
        in-window (older near records give at most broad support).
    palaeo_far_envelope_min_ka:
        Far records count toward a verdict only if no older than
        max(3 × age, age + this).
    palaeo_cell_deg:
        Independence unit for far records (distinct cells of this size).
    palaeo_min_far_cells / palaeo_min_far_cells_plants / palaeo_min_far_cells_birds:
        Independent far cells needed for an implausible verdict (an uncertain-only
        cell counts 0.5). Defaults 8 / 15 / 15: plant names are often coarse pollen
        types, plant genera commonly span continents, and pollen travels far, so
        plants need the same stronger far evidence as birds.
    palaeo_bird_distance_factor:
        Birds: the distances within which any record blocks a verdict are
        multiplied by this (default 2.0).
    palaeo_coverage_min_cells / palaeo_coverage_retry_factor:
        Per-eco-group coverage gate: at least this many distinct certain cells of
        that group within R3 on the site's landmass, spread around the site like
        the whole evidence pool (see :func:`fillet.palaeo_geo.coverage_balance`);
        a balanced group (not plants) with at least half that many cells within R3
        is retried once at retry_factor × R3 (verdicts then use the larger radius); ectotherm
        groups with thin local coverage only get same-landmass range-edge verdicts;
        otherwise that group gets no verdicts (see
        :func:`fillet.palaeo_geo.classify_pool`). No implausible verdict is issued
        at all when the GBIF layer could not be loaded.
    gbif_override_min_occurrences:
        Observation occurrences a broad-tier GBIF row needs to soften a palaeo verdict to
        broad (0.55); with ``gbif_palaeo_conflict="support"`` also what a native / nearby
        row needs to replace the verdict.
    gbif_palaeo_conflict:
        What a palaeo verdict (far fossil records, none near the site) meets when GBIF has
        observations in the native / nearby windows: ``"neutral"`` (default; a
        ``neutral_gbif_palaeo_conflict`` row, weight 1.0 -- modern records at such a site
        are mostly introductions, escapes or captives) or ``"support"`` (the GBIF tier
        replaces the verdict). Also applied to non-flying no-verdict-clade taxa meeting
        every verdict criterion (e.g. zoo penguins).
    gbif_support_min_occurrences:
        Observations a GBIF species row needs within the native / nearby window to give
        support there (default 3; fewer -> the next qualifying wider tier, or a
        ``neutral_gbif_few_observations`` row).
    gbif_support_min_occurrences_groups:
        Per-group overrides of that minimum as ((group, N), ...), groups fungi, algae,
        protists, microbes (from the GBIF kingdom / phylum). Default 1 for all four: in the
        nine v1 GBIF caches 33% of fungal and 35% of chromist species seen near a site have
        a single observation (animals 23%, plants 17%), reflecting few specialist recorders
        rather than strays, escapes or zoo animals.
    pollen_distance_factor / pollen_max_tier:
        Pollen / spore records (wind-dispersed regional evidence) count at their distance
        times this factor when fossil support tiers are assigned (default 2.5: most pollen
        source areas are tens to a few hundred km, larger for wind-pollinated trees), and
        pollen alone gives at most ``pollen_max_tier`` (default ``"nearby"``). Blocking and
        far-cell evidence use the true distance. 1.0 / ``"native"`` switch this off.
    implausible_fossil_weight:
        Weight of ``implausible_fossil_range`` / ``implausible_fossil_range_genus``
        rows (default 0.50).
    gbif_basis_of_record:
        GBIF basisOfRecord values requested (default HUMAN_OBSERVATION and
        MACHINE_OBSERVATION). A basis that can include specimens disables the GBIF
        override of palaeo verdicts (a conflict then yields no row).
    never_implausible / never_implausible_path / never_implausible_extra:
        Exemption list switch (on by default), its file (default: the bundled
        ``data/plausibility/never_implausible.tsv`` -- Homo sapiens, domesticates
        and human commensals) and extra names (e.g. a run's contaminant taxa).
        Listed taxa, their descendants, and ancestors whose verdict would reach
        them through the regional prior never get an implausible verdict.
    plausible_taxa_path / plausible_taxa_extra:
        Researcher a-priori knowledge (default: the bundled, empty
        ``data/plausibility/plausible_taxa.tsv``). Named taxa (and descendants) are
        declared plausible at this site: no palaeo verdict and full GBIF support. Each
        may carry ``plausible_from_ka_BP`` (``plausible_taxa_extra`` entries are
        ``"Name"`` or ``"Name:ka"``): plausible only when the sample age is no older
        than that. Without such a declaration, taxa on the never-implausible list get
        no support from modern GBIF records (``neutral_never_implausible``, weight 1.0);
        fossil support of domesticate / crop / introduced entries is capped neutral too
        (``class`` column of the list) and pollen-only support of any listed taxon gives none.
    captive_prone / captive_prone_path:
        Captive / cultivated-prone list switch (on by default) and its file (default: the
        bundled ``data/plausibility/captive_prone.tsv``). Support of a listed taxon (or
        descendant) from modern GBIF observations or pollen alone is capped neutral
        (``neutral_captive_prone``, weight 1.0, no eco_support); real fossil support and
        verdicts are unchanged and ``plausible_taxa`` declarations bypass the cap.
    palaeo_alias_path / palaeo_no_verdict_clades_path:
        Curated name aliases and the marine / migratory / pelagic clade list
        (defaults: the bundled data files).
    taxonomy_nodes / taxonomy_names / name_index:
        NCBI taxonomy for name resolution, rank filtering and eco-groups. Without
        one, palaeo names stay cleaned strings and no implausible verdicts are
        issued at all.
    palaeo_extra_records / palaeo_gated_sources:
        Additional :class:`fillet.palaeo_geo.RawRecord` evidence (e.g. raw PBDB /
        Neotoma query caches read by ``tools/build_frozen_plausibility.py``) and
        source prefixes whose far records only count where that source passes the
        coverage gate itself.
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
    palaeo_r1_floor_km: float = 300.0
    palaeo_r2_floor_km: float = 750.0
    palaeo_r3_floor_km: float = 1500.0
    palaeo_r3_cap_km: float = 2500.0
    palaeo_window_min_ka: float = 15.0
    palaeo_far_envelope_min_ka: float = 100.0
    palaeo_cell_deg: float = 0.5
    palaeo_min_far_cells: float = 8.0
    palaeo_min_far_cells_plants: float = 15.0
    palaeo_min_far_cells_birds: float = 15.0
    palaeo_bird_distance_factor: float = 2.0
    palaeo_coverage_min_cells: int = 25
    palaeo_coverage_retry_factor: float = 2.0
    gbif_override_min_occurrences: int = 3
    gbif_palaeo_conflict: str = "neutral"
    gbif_support_min_occurrences: int = 3
    gbif_support_min_occurrences_groups: Tuple[Tuple[str, int], ...] = palaeo_geo.DEFAULT_GBIF_MIN_OBS_GROUPS
    pollen_distance_factor: float = 2.5
    pollen_max_tier: str = "nearby"
    implausible_fossil_weight: float = 0.50
    gbif_basis_of_record: Tuple[str, ...] = GBIF_OBSERVATION_BASIS
    #: WKT POLYGON/MULTIPOLYGON (a drawn polygon and/or the realm-masked region). When set, the NATIVE tier is queried with
    #: GBIF's ``geometry`` filter instead of the bounding box; the wider tiers stay bounding boxes.
    geometry_wkt: Optional[str] = None
    never_implausible: bool = True
    never_implausible_path: Optional[str] = None
    never_implausible_extra: List[str] = field(default_factory=list)
    plausible_taxa_path: Optional[str] = None
    plausible_taxa_extra: List[str] = field(default_factory=list)
    captive_prone: bool = True
    captive_prone_path: Optional[str] = None
    palaeo_alias_path: Optional[str] = None
    palaeo_no_verdict_clades_path: Optional[str] = None
    taxonomy_nodes: Optional[str] = None
    taxonomy_names: Optional[str] = None
    name_index: Optional[Any] = field(default=None, repr=False, compare=False)
    palaeo_extra_records: List[Any] = field(default_factory=list, repr=False, compare=False)
    palaeo_gated_sources: Tuple[str, ...] = ()

    def geo_params(self) -> "palaeo_geo.GeoParams":
        return palaeo_geo.GeoParams(
            r1_floor_km=self.palaeo_r1_floor_km,
            r2_floor_km=self.palaeo_r2_floor_km,
            r2_factor=self.tier2_scale_multiplier,
            r3_factor=self.tier3_scale_multiplier,
            r3_floor_km=self.palaeo_r3_floor_km,
            r3_cap_km=self.palaeo_r3_cap_km,
            window_min_ka=self.palaeo_window_min_ka,
            far_envelope_min_ka=self.palaeo_far_envelope_min_ka,
            cell_deg=self.palaeo_cell_deg,
            min_far_cells=self.palaeo_min_far_cells,
            min_far_cells_plants=self.palaeo_min_far_cells_plants,
            min_far_cells_birds=self.palaeo_min_far_cells_birds,
            bird_distance_factor=self.palaeo_bird_distance_factor,
            coverage_min_cells=self.palaeo_coverage_min_cells,
            coverage_retry_factor=self.palaeo_coverage_retry_factor,
            gbif_override_min_occurrences=self.gbif_override_min_occurrences,
            gbif_conflict_policy=self.gbif_palaeo_conflict,
            gbif_support_min_occurrences=self.gbif_support_min_occurrences,
            gbif_support_min_occurrences_groups=tuple(self.gbif_support_min_occurrences_groups),
            pollen_distance_factor=self.pollen_distance_factor,
            pollen_max_tier=self.pollen_max_tier,
            implausible_weight=self.implausible_fossil_weight,
            native_weight=self.plausible_weight,
            nearby_weight=self.tier2_weight,
            broad_weight=self.tier3_weight,
        )

    def never_implausible_names(self) -> List[str]:
        """The exemption names in effect (empty when switched off)."""
        if not self.never_implausible:
            return []
        path = self.never_implausible_path or palaeo_geo.default_never_implausible_path()
        return palaeo_geo.load_name_list(path) + [n for n in self.never_implausible_extra if n]


    def never_implausible_classes(self) -> Dict[str, str]:
        """{name: class} for the exemption list in effect (extras carry no class)."""
        if not self.never_implausible:
            return {}
        path = self.never_implausible_path or palaeo_geo.default_never_implausible_path()
        return palaeo_geo.load_never_classes(path)

    def captive_prone_names(self) -> List[str]:
        """The captive / cultivated-prone taxon names in effect (empty when switched off)."""
        if not self.captive_prone:
            return []
        path = self.captive_prone_path or palaeo_geo.default_captive_prone_path()
        return sorted(palaeo_geo.load_captive_prone(path))

    def plausible_taxa(self) -> Dict[str, Optional[float]]:
        """The researcher-declared plausible taxa in effect: {name: from_ka or None}."""
        path = self.plausible_taxa_path or palaeo_geo.default_plausible_taxa_path()
        out = palaeo_geo.load_plausible_taxa(path)
        for spec in self.plausible_taxa_extra:
            name, from_ka = palaeo_geo.parse_plausible_spec(spec)
            if name:
                out[name] = from_ka
        return out


def _taxonomy_identity(nodes: Optional[str], names: Optional[str]) -> str:
    parts = []
    for p in (nodes, names):
        if not p:
            parts.append("none")
            continue
        try:
            st = Path(p).stat()
            parts.append(f"{st.st_size}:{int(st.st_mtime)}")
        except OSError:
            parts.append("missing")
    return "|".join(parts)


def plausibility_fingerprint(cfg: PlausibilityConfig) -> Dict[str, Any]:
    """Every setting besides site/age/radius/groups that changes the table: palaeo
    parameters and weights, GBIF basis, exemption switch + list content, data-file
    hashes, bundled DB build, and the taxonomy used for name resolution."""
    never_path = cfg.never_implausible_path or palaeo_geo.default_never_implausible_path()
    geometry = {"geometry": hashlib.sha1(cfg.geometry_wkt.encode("utf-8")).hexdigest()} if cfg.geometry_wkt else {}
    return {
        **geometry,
        "algorithm": "palaeo_geo/v3",
        "params": json.loads(cfg.geo_params().fingerprint()),
        "gbif_basis": sorted(b.upper() for b in cfg.gbif_basis_of_record),
        "include_gbif": cfg.include_gbif,
        "include_palaeo": cfg.include_palaeo,
        "include_builtin_db": cfg.include_builtin_db,
        "builtin_db": palaeo_geo.builtin_db_identity(_find_builtin_db_path(cfg)) if cfg.include_builtin_db else "",
        "never_implausible": cfg.never_implausible,
        "never_implausible_file": palaeo_geo.file_sha256(never_path) if cfg.never_implausible else "",
        "never_implausible_extra": sorted(cfg.never_implausible_extra) if cfg.never_implausible else [],
        "plausible_taxa": sorted((n, v) for n, v in cfg.plausible_taxa().items()),
        "never_listed_fossil_cap": sorted(cfg.never_implausible_classes().items()),
        "captive_prone": cfg.captive_prone,
        "captive_prone_file": palaeo_geo.file_sha256(
            cfg.captive_prone_path or palaeo_geo.default_captive_prone_path()
        ) if cfg.captive_prone else "",
        "aliases": palaeo_geo.file_sha256(cfg.palaeo_alias_path or palaeo_geo.default_alias_path()),
        "no_verdict_clades": palaeo_geo.file_sha256(
            cfg.palaeo_no_verdict_clades_path or palaeo_geo.default_no_verdict_clades_path()),
        "taxonomy": "object" if cfg.name_index is not None else _taxonomy_identity(
            cfg.taxonomy_nodes, cfg.taxonomy_names),
        "gated_sources": sorted(cfg.palaeo_gated_sources),
    }


_NAME_INDEX_CACHE: Dict[Tuple[str, str], "palaeo_geo.NameIndex"] = {}


def load_name_index(nodes: str, names: str) -> "palaeo_geo.NameIndex":
    """NCBI taxonomy + names.dmp synonym index, loaded once per process per path pair."""
    key = (str(nodes), str(names))
    hit = _NAME_INDEX_CACHE.get(key)
    if hit is None:
        from .taxonomy import Taxonomy

        log.info("Plausibility: loading NCBI taxonomy for palaeo name resolution (%s)", nodes)
        tax = Taxonomy.from_ncbi(nodes, names)
        hit = palaeo_geo.NameIndex.from_names_dmp(tax, names)
        _NAME_INDEX_CACHE[key] = hit
    return hit


# ---------------------------------------------------------------------------
# FlyGuide subprocess calls
# ---------------------------------------------------------------------------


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


# gbif_query.py --basis takes one preset name. The exact observation-only set has its
# own preset; older FlyGuide versions lack it and are queried once per narrowest preset
# covering each requested value instead (presets with disjoint basis sets, so summing
# their occurrence counts is exact).
_GBIF_BASIS_EXACT_PRESETS: Dict[frozenset, str] = {
    frozenset(GBIF_OBSERVATION_BASIS): "human_machine",
    frozenset(): "any",
}
_GBIF_BASIS_NARROW_PRESET: Dict[str, str] = {
    "HUMAN_OBSERVATION": "observed",
    "OBSERVATION": "observed",
    "MACHINE_OBSERVATION": "machine",
    "PRESERVED_SPECIMEN": "specimen",
    "FOSSIL_SPECIMEN": "fossil",
    "LIVING_SPECIMEN": "living",
    "LITERATURE": "human",
    "MATERIAL_CITATION": "human",
}
_UNSUPPORTED_BASIS_PRESETS: set = set()


def _gbif_basis_presets(basis: Sequence[str], fg_dir: Path) -> List[str]:
    """Preset name(s) to request *basis* from gbif_query.py at *fg_dir*."""
    values = frozenset(str(b).strip().upper() for b in basis if str(b).strip())
    exact = _GBIF_BASIS_EXACT_PRESETS.get(values)
    if exact and (str(fg_dir), exact) not in _UNSUPPORTED_BASIS_PRESETS:
        return [exact]
    presets = sorted({_GBIF_BASIS_NARROW_PRESET.get(v, "any") for v in values}) or ["any"]
    if "any" in presets:
        return ["any"]
    if "human" in presets:
        presets = [p for p in presets if p not in ("observed", "specimen")]
    return presets


class GbifCacheMiss(RuntimeError):
    """An offline GBIF replay needed a response that is not in the query cache."""


# Exit status of a gbif_query.py child that tried to reach the network while the
# offline guard was active.
_OFFLINE_GUARD_EXIT = 97
_OFFLINE_ENV_FLAG = "FILLET_GBIF_OFFLINE"
_OFFLINE_GUARD_SOURCE = '''"""Network guard for offline GBIF cache replays (written by fillet.plausibility).
Any socket connection or DNS lookup ends the process with exit status 97."""
import os
import socket


def _deny(*_a, **_k):
    os._exit(97)


socket.socket.connect = lambda self, *a, **k: _deny()
socket.socket.connect_ex = lambda self, *a, **k: _deny()
socket.create_connection = _deny
socket.getaddrinfo = _deny
'''


class _OfflineGuard:
    """Context manager giving a subprocess environment whose Python children cannot
    reach the network (a ``sitecustomize`` guard placed first on PYTHONPATH)."""

    def __enter__(self) -> Dict[str, str]:
        self._tmp = tempfile.TemporaryDirectory(prefix="fillet_gbif_offline_")
        Path(self._tmp.name, "sitecustomize.py").write_text(_OFFLINE_GUARD_SOURCE, encoding="utf-8")
        env = dict(os.environ)
        env["PYTHONPATH"] = self._tmp.name + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
        env[_OFFLINE_ENV_FLAG] = "1"
        return env

    def __exit__(self, *exc: Any) -> None:
        self._tmp.cleanup()


def _run_gbif_query(
    fg_dir: Path,
    taxon: str,
    bbox: Tuple[float, float, float, float],
    out_csv: Path,
    cache_dir: Optional[str],
    basis: Sequence[str] = GBIF_OBSERVATION_BASIS,
    env: Optional[Dict[str, str]] = None,
    geometry: Optional[str] = None,
) -> bool:
    """Call gbif_query.py; return True on success.

    *geometry*: a WKT POLYGON/MULTIPOLYGON passed as ``--geometry`` INSTEAD of the bbox (the bbox is then only used for
    labels). GBIF does the polygon test, so no bbox split at the antimeridian is needed.

    *basis* is the list of GBIF basisOfRecord values to request (default: human and
    machine observations only). It is passed as ``--basis human_machine`` when that
    is the requested set; if this gbif_query.py does not know that preset (argparse
    error before any network call), the query is repeated once per narrowest preset
    (``observed`` + ``machine``; ``observed`` also includes untyped OBSERVATION
    records) and the results are merged with summed counts.

    *bbox* may use the antimeridian-wraparound convention (min_lon > max_lon,
    see point_to_bbox/expand_bbox) for a site near the dateline (e.g. Beringia).
    gbif_query.py itself has no wraparound awareness -- it passes bbox straight
    through to GBIF's decimalLongitude API parameter as a plain "min,max" range,
    which silently matches ZERO records when min > max (not an error, just an
    empty result). This splits a wraparound bbox into two ordinary
    (non-wrapping) queries -- [min_lon, 180] and [-180, max_lon] -- and merges
    their results, rather than teaching gbif_query.py (a separate
    TackleBox/FlyGuide script) about this convention.

    *env*: subprocess environment (e.g. the offline guard's); a child that the guard
    stopped from reaching the network raises :class:`GbifCacheMiss`."""
    gbif_taxon = _GBIF_GROUP_ALIASES.get(taxon.lower(), taxon)
    if geometry and str(fg_dir) in _NO_GEOMETRY_DIRS:
        geometry = None

    if bbox[0] > bbox[2] and not geometry:
        # Wraparound: query both halves separately, merge results.
        min_lon, min_lat, max_lon, max_lat = bbox
        half_a = (min_lon, min_lat, 180.0, max_lat)
        half_b = (-180.0, min_lat, max_lon, max_lat)
        with tempfile.TemporaryDirectory() as tmpdir:
            path_a = Path(tmpdir) / "half_a.csv"
            path_b = Path(tmpdir) / "half_b.csv"
            ok_a = _run_gbif_query(fg_dir, taxon, half_a, path_a, cache_dir, basis, env)
            ok_b = _run_gbif_query(fg_dir, taxon, half_b, path_b, cache_dir, basis, env)
            if not ok_a and not ok_b:
                return False
            _merge_gbif_csvs([path_a, path_b], out_csv)
            return out_csv.exists()

    presets = _gbif_basis_presets(basis, fg_dir)
    if len(presets) == 1:
        status = _run_gbif_query_once(fg_dir, gbif_taxon, bbox, out_csv, cache_dir, presets[0], env, geometry)
        if status == "no_geometry":
            _note_no_geometry(fg_dir)
            return _run_gbif_query(fg_dir, taxon, bbox, out_csv, cache_dir, basis, env, None)
        if status != "unknown_basis":
            return status == "ok"
        _UNSUPPORTED_BASIS_PRESETS.add((str(fg_dir), presets[0]))
        log.warning(
            "gbif_query.py at %s does not know --basis %s; querying the narrower presets "
            "separately instead (the 'observed' preset also includes untyped OBSERVATION "
            "records).", fg_dir, presets[0],
        )
        presets = _gbif_basis_presets(basis, fg_dir)
    with tempfile.TemporaryDirectory() as tmpdir:
        parts = []
        any_ok = False
        for preset in presets:
            part = Path(tmpdir) / f"basis_{preset}.csv"
            status = _run_gbif_query_once(fg_dir, gbif_taxon, bbox, part, cache_dir, preset, env, geometry)
            if status == "no_geometry":
                _note_no_geometry(fg_dir)
                return _run_gbif_query(fg_dir, taxon, bbox, out_csv, cache_dir, basis, env, None)
            if status == "ok":
                any_ok = True
                parts.append(part)
        if not any_ok:
            return False
        _merge_gbif_csvs(parts, out_csv)
        return out_csv.exists()


#: FlyGuide folders whose gbif_query.py has no ``--geometry`` (an older version): the bounding box is used for them.
_NO_GEOMETRY_DIRS: set = set()


def _note_no_geometry(fg_dir: Path) -> None:
    _NO_GEOMETRY_DIRS.add(str(fg_dir))
    log.warning("gbif_query.py at %s does not accept --geometry (an older FlyGuide): the region's polygon was NOT applied "
                "to the GBIF query; the bounding box is used instead. Update FlyGuide to apply the shape.", fg_dir)


def _run_gbif_query_once(
    fg_dir: Path,
    gbif_taxon: str,
    bbox: Tuple[float, float, float, float],
    out_csv: Path,
    cache_dir: Optional[str],
    basis_preset: str,
    env: Optional[Dict[str, str]] = None,
    geometry: Optional[str] = None,
) -> str:
    """One gbif_query.py call: 'ok', 'failed' or 'unknown_basis'; raises
    :class:`GbifCacheMiss` when the offline guard in *env* stopped a network request.
    A fourth outcome, 'no_geometry', means this gbif_query.py rejected ``--geometry`` (the caller retries with the box)."""
    bbox_str = f"{bbox[0]},{bbox[1]},{bbox[2]},{bbox[3]}"
    cmd = [
        sys.executable,
        str(fg_dir / "gbif_query.py"),
        "--taxon", gbif_taxon,
        (f"--geometry={geometry}" if geometry else f"--bbox={bbox_str}"),  # = form avoids argparse confusion with leading minus
        "--basis", basis_preset,
        "--out", str(out_csv),
    ]
    if cache_dir:
        cmd += ["--cache-dir", str(cache_dir)]
    log.info("GBIF query: taxon=%s bbox=%s basis=%s", gbif_taxon, bbox_str, basis_preset)
    run_kw: Dict[str, Any] = {"env": env} if env is not None else {}
    offline = env is not None and env.get(_OFFLINE_ENV_FLAG) == "1"
    what = f"taxon={gbif_taxon} bbox={bbox_str} basis={basis_preset} cache_dir={cache_dir}"
    try:
        result = subprocess.run(
            cmd, capture_output=True, text=True, timeout=300, **run_kw
        )
    except subprocess.TimeoutExpired:
        if offline:
            raise GbifCacheMiss(f"gbif_query.py timed out during an offline replay: {what}")
        log.warning("gbif_query.py timed out for taxon=%s", gbif_taxon)
        return "failed"
    except Exception as exc:
        if offline:
            raise GbifCacheMiss(f"gbif_query.py could not run during an offline replay ({exc}): {what}")
        log.warning("gbif_query.py failed: %s", exc)
        return "failed"
    if result.returncode != 0:
        if offline and result.returncode == _OFFLINE_GUARD_EXIT:
            raise GbifCacheMiss(f"GBIF response not cached (offline replay): {what}")
        if result.returncode == 2 and "Unknown --basis" in (result.stderr or ""):
            return "unknown_basis"
        if (geometry and result.returncode == 2 and "unrecognized arguments" in (result.stderr or "")
                and "--geometry" in (result.stderr or "")):
            return "no_geometry"
        if offline:
            raise GbifCacheMiss(f"gbif_query.py exited {result.returncode} during an offline replay: "
                                f"{what}: {(result.stderr or '')[:300]}")
        log.warning("gbif_query.py exited %d: %s", result.returncode, (result.stderr or "")[:500])
        return "failed"
    if not out_csv.exists():
        if offline:
            raise GbifCacheMiss(f"gbif_query.py wrote no output during an offline replay: {what}")
        return "failed"
    return "ok"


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

    *cache_dir*: forwarded as ``--cache-dir`` (FlyGuide 1.4.0+ keeps its PBDB / Neotoma
    response caches in ``<cache_dir>/.pbdb_cache`` and ``.neotoma_cache`` instead of
    the working directory). ``None`` adds nothing, so the call is unchanged. A
    flyguide_palaeo_sources.py that does not know the option (argparse exit 2 before
    any query) is called again without it.

    The palaeo layer of :func:`generate_plausibility` no longer calls this helper (it is
    computed offline by :mod:`fillet.palaeo_geo`); it is kept for callers that still
    want a named-region FlyGuide palaeo export.
    """
    base = [
        sys.executable,
        str(fg_dir / "flyguide_palaeo_sources.py"),
        "--region", region,
        "--period", period,
        "--organisms", organisms,
        "--out-prefix", str(out_prefix),
    ]
    cmd = base + (["--cache-dir", str(cache_dir)] if cache_dir else [])
    log.info("Palaeo query: region=%s period=%s organisms=%s", region, period, organisms)
    try:
        result = subprocess.run(
            cmd, capture_output=True, text=True, timeout=600
        )
        if cache_dir and result.returncode == 2 and "--cache-dir" in (result.stderr or ""):
            log.warning("flyguide_palaeo_sources.py at %s does not accept --cache-dir; its "
                        "PBDB/Neotoma caches go to the working directory.", fg_dir)
            result = subprocess.run(base, capture_output=True, text=True, timeout=600)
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
    """Load a gbif_query.py output CSV → {scientific_name: row_dict}.

    gbif_query.py can list one name several times (several GBIF taxon keys -- e.g. an
    accepted name and a synonym key -- with the same species name) and its row order is
    not stable between runs. Rows sharing a name are therefore merged: their
    ``gbif_occurrence_count`` values (disjoint occurrence sets) are summed and the other
    fields come from the row with the largest count (ties broken by the row's sorted
    content), so the result does not depend on row order. A genus key is added for any
    genus not already present as a name, built from that genus's highest-count row."""
    taxa: Dict[str, Dict[str, str]] = {}
    if not path.exists():
        return taxa

    def _count(r: Mapping[str, str]) -> float:
        try:
            return float(r.get("gbif_occurrence_count") or 0)
        except (TypeError, ValueError):
            return 0.0

    def _rank(r: Mapping[str, str]) -> Tuple[float, Tuple[Tuple[str, str], ...]]:
        return (_count(r), tuple(sorted((str(k), str(v)) for k, v in r.items())))

    by_name: Dict[str, List[Dict[str, str]]] = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            name = (row.get("species") or row.get("scientific_name") or "").strip()
            if name:
                by_name.setdefault(name, []).append(dict(row))
    best_by_genus: Dict[str, Dict[str, str]] = {}
    for name in sorted(by_name):
        group = by_name[name]
        best = dict(max(group, key=_rank))
        if len(group) > 1 and any((r.get("gbif_occurrence_count") or "").strip() for r in group):
            total = sum(_count(r) for r in group)
            best["gbif_occurrence_count"] = str(int(total)) if total == int(total) else str(total)
        taxa[name] = best
        genus = (best.get("genus") or "").strip()
        if genus and (genus not in best_by_genus or _rank(best) > _rank(best_by_genus[genus])):
            best_by_genus[genus] = best
    for genus in sorted(best_by_genus):
        if genus not in taxa:
            # A genus key derived from one species' record says nothing about
            # its congeners: mark it so callers keep it neutral (never a boost).
            grow = dict(best_by_genus[genus])
            grow["_genus_only"] = "1"
            taxa[genus] = grow
    return taxa


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------

def gbif_tier_bboxes(
    cfg: PlausibilityConfig,
) -> Tuple[Tuple[float, float, float], List[Tuple[float, float, float, float]]]:
    """(tier scales, tier bboxes) of the three GBIF tiers. Tier 1 (native) is the
    age-scaled site bbox; tiers 2/3 widen it by the tier multipliers."""
    scale, _period, _label = _age_params(cfg.age_years)
    tier_scales = (scale, scale * cfg.tier2_scale_multiplier, scale * cfg.tier3_scale_multiplier)
    return tier_scales, [expand_bbox(cfg.bbox, s) for s in tier_scales]


def collect_gbif_layer(
    cfg: PlausibilityConfig,
    fg_dir: Path,
    tier_bboxes: Sequence[Tuple[float, float, float, float]],
    cache_dir: Optional[str],
    *,
    offline: bool = False,
) -> Tuple[List[Tuple[int, str, Dict[str, str]]], Dict[str, Dict[str, float]]]:
    """GBIF rows ``(tier, name, row)`` for every requested group and tier, plus the
    per-group coverage density at the native tier.

    One gbif_query.py call per tier per group; the best (smallest) tier a taxon
    appears in is kept when the rows are collapsed later. The density is the
    taxonomic-group sampling safeguard ("how much does GBIF know about this kind of
    organism HERE"), computed at the native tier only -- a thin broad-tier query is
    expected. See relic_lca._eco_coverage_sufficient() for how it feeds eco_checked.

    *offline*: replay *cache_dir* only. Every gbif_query.py child runs with networking
    disabled, and any request missing from the cache (or any failed query) raises
    :class:`GbifCacheMiss` instead of silently leaving that group/tier empty.
    """
    taxa_groups = cfg.taxa_groups or ["animals", "plants"]
    gbif_rows: List[Tuple[int, str, Dict[str, str]]] = []
    group_density: Dict[str, Dict[str, float]] = {}
    guard = _OfflineGuard() if offline else None
    env = guard.__enter__() if guard is not None else None

    tracking = progress_enabled()
    counter = {"n": 0}
    total_queries = 0
    if tracking:
        distinct = len(dict.fromkeys(tier_bboxes))
        fine = ([g for g in _ECO_DENSITY_BREAKDOWN_GROUPS
                 if g not in {x.lower() for x in taxa_groups}] if "animals" in {x.lower() for x in taxa_groups} else [])
        total_queries = distinct * len(taxa_groups) + len(fine)
        emit_progress("stage", stage="gbif", state="start", total=total_queries)

    def _query(taxon: str, bbox_t: Tuple[float, float, float, float], out_csv: Path, tier: int = 0) -> bool:
        if tracking:
            counter["n"] += 1
            emit_progress("query", state="start", source="GBIF", group=taxon, tier=tier, n=counter["n"],
                          total=total_queries)
            started = time.monotonic()
        try:
            geom = {"geometry": cfg.geometry_wkt} if (cfg.geometry_wkt and tier == 0) else {}
            if env is None:  # the online call keeps its historical signature
                ok = _run_gbif_query(fg_dir, taxon, bbox_t, out_csv, cache_dir, cfg.gbif_basis_of_record, **geom)
            else:
                ok = _run_gbif_query(fg_dir, taxon, bbox_t, out_csv, cache_dir, cfg.gbif_basis_of_record, env=env, **geom)
        except Exception:
            if tracking:
                emit_progress("query", state="done", source="GBIF", group=taxon, tier=tier, n=counter["n"],
                              total=total_queries, ok=False, seconds=round(time.monotonic() - started, 2))
            raise
        if tracking:
            info = _count_gbif_species_and_occurrences(out_csv) if ok and out_csv.exists() else {}
            emit_progress("query", state="done", source="GBIF", group=taxon, tier=tier, n=counter["n"],
                          total=total_queries, ok=bool(ok), seconds=round(time.monotonic() - started, 2),
                          species=int(info.get("n_species", 0)), records=int(info.get("total_occurrence_count", 0)))
        return ok

    try:
        with tempfile.TemporaryDirectory(prefix="fillet_plaus_") as tmpdir:
            tmp = Path(tmpdir)
            seen_bboxes: List[Tuple[float, float, float, float]] = []
            for tier_i, bbox_t in enumerate(tier_bboxes):
                if bbox_t in seen_bboxes:
                    # Clamping at ±180/±90 can make a wider tier's bbox identical to a
                    # narrower one (e.g. a near-global site); the redundant query could
                    # never beat the already-recorded narrower tier.
                    continue
                seen_bboxes.append(bbox_t)
                for group in taxa_groups:
                    out_csv = tmp / f"gbif_{group}_t{tier_i}.csv"
                    ok = _query(group, bbox_t, out_csv, tier_i)
                    if ok:
                        rows = _load_gbif_csv(out_csv)
                        if tier_i == 0:
                            group_density[group] = _count_gbif_species_and_occurrences(out_csv)
                        gbif_rows.extend((tier_i, name, row) for name, row in rows.items())
                    elif offline:
                        raise GbifCacheMiss(f"GBIF query failed during an offline replay: {group} tier {tier_i}")

            # "animals" alone cannot populate the finer per-group density entries
            # _eco_coverage_sufficient() looks up (see _ECO_DENSITY_BREAKDOWN_GROUPS).
            # Density only (never added to the table) and native tier only.
            taxa_groups_lower = {g.lower() for g in taxa_groups}
            if "animals" in taxa_groups_lower:
                for fine_group in _ECO_DENSITY_BREAKDOWN_GROUPS:
                    if fine_group in taxa_groups_lower or fine_group in group_density:
                        continue
                    out_csv = tmp / f"gbif_density_{fine_group}_t0.csv"
                    ok = _query(fine_group, tier_bboxes[0], out_csv, 0)
                    if ok:
                        group_density[fine_group] = _count_gbif_species_and_occurrences(out_csv)
                    elif offline:
                        raise GbifCacheMiss(f"GBIF density query failed during an offline replay: {fine_group}")
    finally:
        if guard is not None:
            guard.__exit__(None, None, None)
    if tracking:
        emit_progress("stage", stage="gbif", state="done", total=total_queries)
    return gbif_rows, group_density


def generate_plausibility(
    cfg: PlausibilityConfig,
    output_path: str | Path,
    verbose: bool = False,
) -> Dict[str, float]:
    """Generate a plausibility TSV from live GBIF tiers and the offline palaeo layer.

    GBIF is queried at three concentric geographic tiers (native / regional
    buffer / continental — see module docstring); the palaeo layer judges every
    bundled (plus ``cfg.palaeo_extra_records``) fossil record by distance from the
    site (:mod:`fillet.palaeo_geo`). Per taxon the best supportive tier across all
    sources wins; palaeo implausible verdicts are kept unless enough
    observation-basis GBIF occurrences contradict them.

    Returns a ``{scientific_name: weight}`` dict of every non-neutral row (also
    written to *output_path* as a TSV compatible with ``read_regional_taxa()``,
    with a ``.provenance.json`` and, when the palaeo layer ran, an
    ``.unresolved_names.tsv`` companion).

    If FlyGuide is not available or network queries fail, the GBIF layer is
    empty (non-fatal; warning is logged); the palaeo layer is offline.
    """
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    scale, period, period_label = _age_params(cfg.age_years)

    tier_scales, tier_bboxes = gbif_tier_bboxes(cfg)

    # Region names only label the GBIF tier rows (see _broaden_region()).
    tier_region_names = [_bbox_to_region_name(tier_bboxes[0])]
    tier_region_names.append(_broaden_region(tier_region_names[0]))
    tier_region_names.append(_broaden_region(tier_region_names[1]))

    params = cfg.geo_params()
    site = palaeo_geo.site_from_bbox(tier_bboxes[0], cfg.age_years)
    palaeo_on = cfg.include_palaeo and cfg.age_years > 500 and (
        cfg.include_builtin_db or bool(cfg.palaeo_extra_records))

    if verbose:
        r1, r2, r3 = site.radii(params)
        log.info(
            "Plausibility: age=%.0f yr, period=%s, GBIF tiers: native=%.1f× (%s), "
            "nearby=%.1f× (%s), broad=%.1f× (%s); palaeo radii %.0f/%.0f/%.0f km, landmass %s",
            cfg.age_years, period,
            tier_scales[0], tier_region_names[0],
            tier_scales[1], tier_region_names[1],
            tier_scales[2], tier_region_names[2],
            r1, r2, r3, site.landmass,
        )

    fg_dir = _find_flyguide_dir(cfg)
    if progress_enabled():
        emit_progress("plan", age_years=cfg.age_years, period=period_label, bbox=list(tier_bboxes[0]),
                      groups=list(cfg.taxa_groups or ["animals", "plants"]), gbif=bool(fg_dir is not None and cfg.include_gbif),
                      palaeo=bool(palaeo_on), flyguide=fg_dir is not None, output=str(output_path))
        if fg_dir is None and cfg.include_gbif:
            emit_progress("warning", message="FlyGuide was not found, so no modern GBIF records are queried.")
    if fg_dir is None:
        if palaeo_on:
            log.warning(
                "FlyGuide not found — set FLYGUIDE_DIR or pass flyguide_dir=. "
                "No live GBIF queries will run; using the offline palaeo layer only "
                "(pass include_builtin_db=False for an empty table)."
            )
        else:
            log.warning(
                "FlyGuide not found — set FLYGUIDE_DIR or pass flyguide_dir=. "
                "No live GBIF queries will run, and the bundled offline database is "
                "not used either (it requires include_palaeo=True, include_builtin_db=True "
                "and a sample age above 500 years), so the plausibility table will be empty."
            )

    cache_dir = cfg.cache_dir or str(Path.home() / ".cache" / "fillet" / "plausibility")
    Path(cache_dir).mkdir(parents=True, exist_ok=True)

    taxa_groups = cfg.taxa_groups or ["animals", "plants"]
    gbif_rows: List[Tuple[int, str, Dict[str, str]]] = []
    group_density: Dict[str, Dict[str, float]] = {}
    if fg_dir is not None and cfg.include_gbif:
        gbif_rows, group_density = collect_gbif_layer(cfg, fg_dir, tier_bboxes, cache_dir)
    # The GBIF layer counts as loaded only when every requested group's native-tier
    # query succeeded; without it the palaeo layer issues no implausible verdicts.
    gbif_layer_loaded = fg_dir is not None and cfg.include_gbif and all(
        g in group_density for g in taxa_groups)

    index = cfg.name_index
    if index is None and cfg.taxonomy_nodes and cfg.taxonomy_names:
        index = load_name_index(cfg.taxonomy_nodes, cfg.taxonomy_names)
    aliases = palaeo_geo.load_aliases(cfg.palaeo_alias_path or palaeo_geo.default_alias_path())
    resolver = palaeo_geo.NameResolver(index, aliases)
    ctx = palaeo_geo.TaxonContext(
        index=index,
        never_implausible=cfg.never_implausible_names(),
        clade_reasons=palaeo_geo.load_clade_reasons(
            cfg.palaeo_no_verdict_clades_path or palaeo_geo.default_no_verdict_clades_path()),
        groups_filter=taxa_groups,
        plausible_taxa=cfg.plausible_taxa(),
        never_classes=cfg.never_implausible_classes(),
        captive_prone=cfg.captive_prone_names(),
    )

    # The palaeo layer (bundled DB + supplied records) is gated on a palaeo-aged
    # sample, so --no-palaeo and modern samples never get it.
    palaeo_result = None
    pool = None
    if palaeo_on:
        emit_progress("stage", stage="palaeo", state="start")
        pool = palaeo_geo.EvidencePool(resolver)
        if cfg.include_builtin_db:
            for rec in palaeo_geo.builtin_raw_records(_find_builtin_db_path(cfg)):
                pool.add(rec)
        for rec in cfg.palaeo_extra_records:
            pool.add(rec)
        palaeo_result = palaeo_geo.classify_pool(
            pool.points_by_key(), pool.taxa, site, params, ctx,
            gated_source_prefixes=cfg.palaeo_gated_sources,
            gbif_layer_loaded=gbif_layer_loaded,
        )
        emit_progress("stage", stage="palaeo", state="done", records=int(pool.n_input), points=len(pool),
                      sources=dict(sorted(pool.source_counts.items())))
        if index is None:
            log.warning(
                "Plausibility: no NCBI taxonomy given (taxonomy_nodes/taxonomy_names) -- "
                "palaeo names are matched as plain strings and no implausible verdicts "
                "are issued."
            )

    emit_progress("stage", stage="merge", state="start")
    gbif = palaeo_geo.gbif_entries_from_rows(gbif_rows, resolver if index is not None else None,
                                             tier_region_names)
    merge_diag: Dict[str, Any] = {}
    rows = palaeo_geo.merge_tables(
        palaeo_result, gbif, params,
        gbif_basis_observation_only=palaeo_geo.gbif_basis_is_observation_only(cfg.gbif_basis_of_record),
        period_label=period_label, diagnostics=merge_diag,
        taxon_class=ctx.merge_classifier(cfg.age_years),
    )
    emit_progress("stage", stage="merge", state="done", rows=len(rows))
    emit_progress("stage", stage="write", state="start")
    palaeo_geo.write_table(output_path, rows)
    if palaeo_result is not None and group_density:
        # Informational only: relic_lca looks coverage up by GBIF group names, so these
        # rows are never matched (and are only added next to real GBIF density rows,
        # never as the sole content of the file).
        for g, info in palaeo_result.coverage.items():
            group_density[f"palaeo_{g}"] = {"n_species": float(info.get("n_taxa", 0)),
                                            "total_occurrence_count": float(info.get("cells", 0))}
    _write_coverage_density(_coverage_density_path(output_path), group_density)
    extra: Dict[str, Any] = {
        "fingerprint": plausibility_fingerprint(cfg),
        "taxa_groups": list(taxa_groups),
        "gbif_queried": fg_dir is not None and cfg.include_gbif,
        "gbif_layer_loaded": gbif_layer_loaded,
        "gbif_merge": merge_diag,
        "never_implausible_unmatched": list(ctx.unmatched_exemptions),
        "plausible_taxa": {n: v for n, v in sorted(cfg.plausible_taxa().items())},
        "plausible_taxa_unmatched": list(ctx.unmatched_plausible),
        "never_implausible_classes": dict(sorted(cfg.never_implausible_classes().items())),
        "captive_prone": cfg.captive_prone_names(),
        "captive_prone_unmatched": list(ctx.unmatched_captive),
    }
    if pool is not None:
        extra["pool"] = {"records_in": pool.n_input, "records_dropped": pool.n_dropped,
                         "points": len(pool),
                         "records_by_source": dict(sorted(pool.source_counts.items()))}
        palaeo_geo.write_unresolved(_companion_path(output_path, ".unresolved_names.tsv"), resolver)
    palaeo_geo.write_provenance(
        _companion_path(output_path, ".provenance.json"),
        palaeo_geo.provenance_dict(site=site, params=params, palaeo=palaeo_result, rows=rows, extra=extra),
    )

    weights = {
        name: float(row["weight"]) for name, row in rows.items()
        if row.get("plausibility_category") != palaeo_geo.CAT_GENUS_NEUTRAL
    }
    census: Dict[str, int] = {}
    for row in rows.values():
        census[row["plausibility_category"]] = census.get(row["plausibility_category"], 0) + 1
    log.info(
        "Plausibility: %d rows (%s) → %s", len(rows),
        ", ".join(f"{k}={v}" for k, v in sorted(census.items())), output_path,
    )
    emit_progress("stage", stage="write", state="done")
    emit_progress("result", rows=len(rows), taxa=len(weights), census=dict(sorted(census.items())),
                  output=str(output_path))
    return weights


def _companion_path(plausibility_tsv_path: str | Path, suffix: str) -> Path:
    p = Path(plausibility_tsv_path)
    return p.with_name(p.stem + suffix)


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
    *,
    never_implausible: bool = True,
    never_implausible_path: Optional[str] = None,
    never_implausible_extra: Optional[List[str]] = None,
    nodes_path: Optional[str] = None,
    names_path: Optional[str] = None,
    gbif_basis_of_record: Optional[Sequence[str]] = None,
    evidence_settings: Optional[Dict[str, Any]] = None,
) -> Path:
    """Build (or reuse a cached copy of) a plausibility table for one sample's
    origin -- the per-sample entry point behind `fillet batch`'s automatic
    per-sample ecological plausibility (see FILLET_MANUAL.md Section 13.2.8).

    Unlike `generate_plausibility()`, which always writes to a caller-given
    `output_path`, this function OWNS its output location: it computes a
    deterministic cache path from the rounded (lat, lon, age_years,
    radius_km, taxa_groups) tuple plus every other setting that changes the
    table (:func:`plausibility_fingerprint`: palaeo parameters and weights, GBIF
    basis, exemption list, data files, bundled DB build, taxonomy) and returns
    the existing file unchanged if one is already there -- so multiple samples
    sharing a site/age (a common real case: a batch with several libraries from
    the same excavation) only pay the GBIF query cost once, both within one
    batch run and across separate runs. Rounding (3 decimal places on lat/lon,
    ~110m at the equator; 1 decimal place on age_years/radius_km) is
    deliberately coarser than floating-point equality -- two samples logged as
    "64.06001" and "64.06003" are the same site for this purpose, not a cache
    miss.

    *precision*/*radius_km* follow `--precision`/`--radius-km`'s exact
    semantics (radius_km overrides precision when both are given); a missing/
    unrecognised precision string falls back to "site" rather than raising,
    since a batch metadata sheet's `eco_precision` column is optional and a
    typo here shouldn't abort an otherwise-valid batch row.

    *nodes_path*/*names_path* (NCBI nodes.dmp/names.dmp) enable palaeo name
    resolution and implausible verdicts; the taxonomy is only loaded on a cache
    miss. *never_implausible* / *never_implausible_path* / *never_implausible_extra*
    control the exemption list (see :class:`PlausibilityConfig`). *evidence_settings*
    may set any of :data:`EVIDENCE_SETTING_KEYS` (GBIF conflict policy and minimum
    observations, pollen distance factor and ceiling; all part of the cache key).
    """
    resolved_taxa = list(taxa_groups) if taxa_groups else ["animals", "plants"]
    resolved_radius = (
        float(radius_km) if radius_km is not None
        else POINT_PRECISION_RADIUS_KM.get(precision, POINT_PRECISION_RADIUS_KM["site"])
    )

    bbox = point_to_bbox(float(lat), float(lon), resolved_radius)
    cfg = PlausibilityConfig(
        bbox=bbox,
        age_years=float(age_years),
        taxa_groups=resolved_taxa,
        flyguide_dir=flyguide_dir,
        include_builtin_db=include_builtin_db,
        builtin_db_path=builtin_db_path,
        include_palaeo=include_palaeo,
        never_implausible=never_implausible,
        never_implausible_path=never_implausible_path,
        never_implausible_extra=list(never_implausible_extra or []),
        taxonomy_nodes=nodes_path,
        taxonomy_names=names_path,
    )
    if gbif_basis_of_record is not None:
        cfg.gbif_basis_of_record = tuple(gbif_basis_of_record)
    evidence_settings = dict(evidence_settings or {})
    # A user-drawn region (the wizard's Map step; ``regionmodel.Region.backend_dict()``) REPLACES the point + radius box.
    region = evidence_settings.pop("region", None)
    if region:
        region_box = region.get("bbox")
        if not region_box or len(region_box) != 4:
            raise ValueError("the plausibility region has no bounding box")
        cfg.bbox = tuple(float(v) for v in region_box)
        cfg.geometry_wkt = region.get("wkt") or None
    for key, value in evidence_settings.items():
        if key not in EVIDENCE_SETTING_KEYS:
            raise ValueError(f"unknown evidence setting {key!r}; expected one of {EVIDENCE_SETTING_KEYS}")
        if value is not None:
            setattr(cfg, key, tuple(value) if key in ("gbif_support_min_occurrences_groups", "gbif_basis_of_record") else value)
    if evidence_settings:
        cfg.geo_params()  # validate the settings before any query

    cache_root = _per_sample_cache_root(cache_dir)
    cache_root.mkdir(parents=True, exist_ok=True)
    # "v3" retires every table built by the named-region palaeo path (v2 and older),
    # whose GBIF rows also included museum specimens.
    fingerprint = hashlib.sha1(
        json.dumps(plausibility_fingerprint(cfg), sort_keys=True).encode("utf-8")
    ).hexdigest()
    place = ([f"{round(float(lat), 3)}", f"{round(float(lon), 3)}", f"{round(resolved_radius, 1)}"] if not region
             else ["region", str(region.get("signature") or region.get("bbox"))])
    key = "|".join([
        place[0], place[1], f"{round(float(age_years), 1)}", *(place[2:] or [""]),
        ",".join(sorted(t.lower() for t in resolved_taxa)),
        "v3", fingerprint,
    ])
    key_hash = hashlib.sha1(key.encode("utf-8")).hexdigest()[:16]
    out_path = cache_root / f"plaus_{key_hash}.tsv"

    if out_path.exists():
        log.info("Per-sample plausibility: reusing cached table for (%.3f, %.3f) → %s",
                  lat, lon, out_path)
        emit_progress("cached", output=str(out_path))
        return out_path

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
