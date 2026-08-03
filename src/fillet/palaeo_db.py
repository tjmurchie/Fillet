"""Built-in, offline Quaternary palaeo-organism database for Fillet.

Part 1 of the built-in-palaeo-database plan (``~/.claude/plans/built-in-palaeo-database.md``):
a permanent, bundled fallback data source for ``plausibility.py``'s ``generate_plausibility()``
pipeline, so ecological-plausibility scoring works even with no network access to
FlyGuide/GBIF/Neotoma/PBDB, and is never solely dependent on those being reachable.

This module intentionally does NOT duplicate ``plausibility.py``'s live-query/tiering logic --
it only defines the common on-disk schema (``PalaeoRecord``), the ICS chronostratigraphy
epoch-bucket classifier, and the SQLite reader/writer for the bundled database file. Wiring
this into ``generate_plausibility()`` as a new backend is a separate, later step (Phase C of
the plan) once real source extracts exist.

Two record types are stored, reflecting a real distinction found across the source landscape:

- ``"occurrence_point"``: a real lat/lon + often a real date (PBDB, Neotoma, GBIF, FosSahul,
  ALA, MEGA14C, Prates & Perez Data 3-4, USGS Packrat Midden DB).
- ``"species_region_list"``: coarser species x country/region presence-or-extinction status
  with a broad date range, not a point (PHYLACINE range polygons, AVOTREX, Sandom et al. 2014's
  Table S1) -- still real, citable evidence, valuable especially where no occurrence-point
  source exists at all (e.g. most of Africa and South America, per the 2026-07-31 literature
  survey).

Age bracketing (ICS-ratified chronostratigraphy, ``epoch_bucket()`` below) is always computed
as a FALLBACK alongside any finer ``age_min``/``age_max`` a source provides -- never a
replacement for it. Age is deliberately never used as a hard cutoff anywhere in this module or
its downstream consumers: detecting genuine temporal range extensions (a species persisting
later than its previously known range) is a real project goal, not noise to filter out.
"""
from __future__ import annotations

import sqlite3
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, List, Optional, Tuple

# ICS-ratified Quaternary chronostratigraphic boundaries, in years before present (yr BP).
# Pleistocene: Gelasian+Calabrian = Early (2,580,000-774,000), Chibanian = Middle
# (774,000-129,000, ratified 2020), unnamed/informal "Tarantian" = Late (129,000-11,700).
# Holocene: Greenlandian = Early (11,700-8,200), Northgrippian = Middle (8,200-4,200),
# Meghalayan = Late (4,200-present, ratified 2018).
EARLY_PLEISTOCENE_START_YBP = 2_580_000.0
MIDDLE_PLEISTOCENE_START_YBP = 774_000.0
LATE_PLEISTOCENE_START_YBP = 129_000.0
HOLOCENE_START_YBP = 11_700.0
MIDDLE_HOLOCENE_START_YBP = 8_200.0
LATE_HOLOCENE_START_YBP = 4_200.0

# Ordered oldest-to-youngest, each entry's start is that bucket's OLDER boundary --
# a record belongs to a bucket when its age is <= that bucket's start and > the next
# (younger) bucket's start. Reference list for tests; epoch_bucket() itself uses plain
# boundary comparisons below to keep the boundary logic easy to verify by inspection.
_EPOCH_BUCKETS: List[Tuple[str, float]] = [
    ("early_pleistocene", EARLY_PLEISTOCENE_START_YBP),
    ("middle_pleistocene", MIDDLE_PLEISTOCENE_START_YBP),
    ("late_pleistocene", LATE_PLEISTOCENE_START_YBP),
    ("early_holocene", HOLOCENE_START_YBP),
    ("middle_holocene", MIDDLE_HOLOCENE_START_YBP),
    ("late_holocene", LATE_HOLOCENE_START_YBP),
]


def epoch_bucket(age_ybp: Optional[float]) -> Optional[str]:
    """Classify a single age (years before present) into an ICS-ratified Quaternary
    epoch bucket: ``"early_pleistocene"``, ``"middle_pleistocene"``, ``"late_pleistocene"``,
    ``"early_holocene"``, ``"middle_holocene"``, or ``"late_holocene"``.

    Returns ``None`` for an age outside the Quaternary (>2.58 Ma or negative/future), or when
    *age_ybp* itself is ``None`` -- callers should treat a ``None`` bucket as "unknown period",
    never as evidence of implausibility (the same permissive-on-missing-data principle used
    throughout this project, e.g. Phase 5's coverage-density safeguard).
    """
    if age_ybp is None or age_ybp < 0 or age_ybp > EARLY_PLEISTOCENE_START_YBP:
        return None
    if age_ybp > MIDDLE_PLEISTOCENE_START_YBP:
        return "early_pleistocene"
    if age_ybp > LATE_PLEISTOCENE_START_YBP:
        return "middle_pleistocene"
    if age_ybp > HOLOCENE_START_YBP:
        return "late_pleistocene"
    if age_ybp > MIDDLE_HOLOCENE_START_YBP:
        return "early_holocene"
    if age_ybp > LATE_HOLOCENE_START_YBP:
        return "middle_holocene"
    return "late_holocene"


def epoch_bucket_range(age_min_ybp: Optional[float], age_max_ybp: Optional[float]) -> Optional[str]:
    """Like epoch_bucket(), but for a (min, max) age range -- returns the bucket
    containing the range's midpoint. Ranges that straddle a boundary still get a single
    representative bucket (this is a coarse fallback label, not a replacement for keeping
    the real age_min/age_max around for finer scoring)."""
    if age_min_ybp is None and age_max_ybp is None:
        return None
    if age_min_ybp is None:
        return epoch_bucket(age_max_ybp)
    if age_max_ybp is None:
        return epoch_bucket(age_min_ybp)
    return epoch_bucket((age_min_ybp + age_max_ybp) / 2.0)


@dataclass
class PalaeoRecord:
    """One normalized record in the built-in palaeo database -- the common schema every
    source's ETL script must produce, regardless of the source's own native format.

    record_type: ``"occurrence_point"`` or ``"species_region_list"`` (see module docstring).
    lat/lon: real coordinates, when the source has them (occurrence_point records only).
    region/subnational_region/country/continent: named geography, always populated when
        determinable -- lat/lon-derived via geoBoundaries at BUILD time for occurrence_point
        records (see plan Phase B), or taken directly from the source for species_region_list
        records (e.g. Sandom et al. 2014's TDWG-country column).
    age_min_ybp/age_max_ybp: calibrated years before present, when the source provides a real
        date or date range. Deliberately kept alongside epoch_bucket, never replaced by it.
    epoch_bucket: computed via epoch_bucket_range() as a fallback label, always populated
        whenever age_min_ybp/age_max_ybp allow it, regardless of whether a finer age exists.
    age_resolution: one of "point_dated" (real calibrated date), "bucket_only" (only a broad
        epoch/period label from the source, no numeric date), or "extinction_status_only" (a
        species_region_list record with no date info at all, e.g. AVOTREX's presence/extinct
        flag) -- callers must not treat these as equally precise.
    source/source_license/source_citation: attribution metadata, required for compliance with
        every Tier-1 source's license terms (all require citing the original source, not just
        Fillet) -- see the plan file's source table for the exact citation text per source.
    lat_min/lat_max/lon_min/lon_max: optional presence-extent bounding box (e.g. a species'
        actual range footprint within one country, not just its centroid) -- when present,
        consumers should test TIER-OVERLAP against this box rather than point-containment
        against lat/lon alone. Confirmed necessary in practice (2026-08-01): a single
        centroid-per-country point for a large country (e.g. Canada) can fall well outside a
        small query bbox (e.g. a tight Yukon site box) even though the species' real range
        clearly overlaps it -- lat/lon alone is kept as a fallback representative point for
        sources that only ever provide one (e.g. a literature table with no fine extent).
    """

    taxon_name: str
    record_type: str
    source: str
    source_license: str
    source_citation: str
    taxid: Optional[str] = None
    lat: Optional[float] = None
    lon: Optional[float] = None
    lat_min: Optional[float] = None
    lat_max: Optional[float] = None
    lon_min: Optional[float] = None
    lon_max: Optional[float] = None
    region: Optional[str] = None
    subnational_region: Optional[str] = None
    country: Optional[str] = None
    continent: Optional[str] = None
    age_min_ybp: Optional[float] = None
    age_max_ybp: Optional[float] = None
    age_resolution: str = "bucket_only"

    @property
    def epoch(self) -> Optional[str]:
        return epoch_bucket_range(self.age_min_ybp, self.age_max_ybp)


_SCHEMA = """
CREATE TABLE IF NOT EXISTS palaeo_records (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    taxon_name TEXT NOT NULL,
    taxid TEXT,
    record_type TEXT NOT NULL,
    lat REAL,
    lon REAL,
    lat_min REAL,
    lat_max REAL,
    lon_min REAL,
    lon_max REAL,
    region TEXT,
    subnational_region TEXT,
    country TEXT,
    continent TEXT,
    age_min_ybp REAL,
    age_max_ybp REAL,
    epoch_bucket TEXT,
    age_resolution TEXT NOT NULL,
    source TEXT NOT NULL,
    source_license TEXT NOT NULL,
    source_citation TEXT NOT NULL
);
CREATE INDEX IF NOT EXISTS idx_palaeo_records_taxon ON palaeo_records(taxon_name);
CREATE INDEX IF NOT EXISTS idx_palaeo_records_country ON palaeo_records(country);
CREATE INDEX IF NOT EXISTS idx_palaeo_records_continent ON palaeo_records(continent);
"""


def write_builtin_palaeo_db(records: Iterable[PalaeoRecord], db_path: str | Path) -> int:
    """Write *records* to a fresh SQLite database at *db_path* (overwrites any existing
    file -- this always builds a complete new snapshot, never an incremental update, matching
    the plan's "periodically re-run, not live-query" ETL design). Returns the number of rows
    written."""
    db_path = Path(db_path)
    if db_path.exists():
        db_path.unlink()
    con = sqlite3.connect(str(db_path))
    try:
        con.executescript(_SCHEMA)
        n = 0
        for r in records:
            con.execute(
                """INSERT INTO palaeo_records
                   (taxon_name, taxid, record_type, lat, lon, lat_min, lat_max, lon_min,
                    lon_max, region, subnational_region, country, continent, age_min_ybp,
                    age_max_ybp, epoch_bucket, age_resolution, source, source_license,
                    source_citation)
                   VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                (
                    r.taxon_name, r.taxid, r.record_type, r.lat, r.lon, r.lat_min, r.lat_max,
                    r.lon_min, r.lon_max, r.region, r.subnational_region, r.country,
                    r.continent, r.age_min_ybp, r.age_max_ybp, r.epoch, r.age_resolution,
                    r.source, r.source_license, r.source_citation,
                ),
            )
            n += 1
        con.commit()
    finally:
        con.close()
    return n


def read_builtin_palaeo_db(
    db_path: str | Path,
    taxon_names: Optional[Iterable[str]] = None,
) -> List[PalaeoRecord]:
    """Read records from a built-in palaeo database. Returns ``[]`` gracefully if *db_path*
    doesn't exist (no bundled DB shipped, or a stripped-down install) -- callers must treat a
    missing built-in DB as "no fallback data available", not an error, matching this project's
    established graceful-degradation convention for optional companion data."""
    db_path = Path(db_path)
    if not db_path.exists():
        return []
    con = sqlite3.connect(str(db_path))
    try:
        con.row_factory = sqlite3.Row
        if taxon_names is not None:
            names = list(taxon_names)
            if not names:
                return []
            placeholders = ",".join("?" for _ in names)
            rows = con.execute(
                f"SELECT * FROM palaeo_records WHERE taxon_name IN ({placeholders})", names
            ).fetchall()
        else:
            rows = con.execute("SELECT * FROM palaeo_records").fetchall()
    finally:
        con.close()
    out = []
    for row in rows:
        out.append(
            PalaeoRecord(
                taxon_name=row["taxon_name"],
                taxid=row["taxid"],
                record_type=row["record_type"],
                lat=row["lat"],
                lon=row["lon"],
                lat_min=row["lat_min"],
                lat_max=row["lat_max"],
                lon_min=row["lon_min"],
                lon_max=row["lon_max"],
                region=row["region"],
                subnational_region=row["subnational_region"],
                country=row["country"],
                continent=row["continent"],
                age_min_ybp=row["age_min_ybp"],
                age_max_ybp=row["age_max_ybp"],
                age_resolution=row["age_resolution"],
                source=row["source"],
                source_license=row["source_license"],
                source_citation=row["source_citation"],
            )
        )
    return out
