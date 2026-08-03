#!/usr/bin/env python3
"""Build the bundled offline Quaternary palaeo-database (Phase B of
~/.claude/plans/built-in-palaeo-database.md) from confirmed Tier-1 sources.

Requires the ``palaeo-build`` extra (``pip install -e .[palaeo-build]``): shapely for
country-polygon geocoding, tifffile+imagecodecs for reading PHYLACINE's LZW-compressed
GeoTIFF range rasters. None of these are needed at Fillet runtime -- only to (re)build the
bundled SQLite file this script produces.

Currently implemented sources:
  --source phylacine   PHYLACINE 1.2 (Faurby et al. 2018) global late-Quaternary mammal
                        range rasters, CC0. Extracts each species' Present_natural
                        (pre-anthropogenic baseline, preferred over Current for palaeo
                        plausibility purposes) range as one occurrence_point-style record
                        per country the range overlaps, with a representative centroid
                        AND presence-extent bbox for that country's portion of the range.
  --source pbdb        Paleobiology Database (paleobiodb.org) REST API, CC BY 4.0. Real
                        occurrence points (lat/lon + chronostratigraphic age bounds) for
                        Quaternary vertebrates, queried live via occs/list.json with
                        limit=all (a genuine bulk mechanism, confirmed 2026-07-31 research
                        -- no separate bulk-dump file needed for this scope).
  --source fossahul    FosSahul 2.0 (Peters et al. 2019, Scientific Data), CC0 (confirmed
                        directly via the figshare API record, more permissive than the
                        article's own CC BY 4.0). 11,871 dated Late Quaternary vertebrate
                        records for Australia/New Guinea (Sahul), with real lat/lon and a
                        calibrated age (in ka) per record -- downloaded from its figshare
                        deposit (DOI 10.6084/m9.figshare.8796944).
  --source neotoma     Neotoma Paleoecology Database (api.neotomadb.org), CC BY 4.0. Real
                        public REST API, no auth needed -- lists datasets by type (e.g.
                        "vertebrate fauna", which reaches Neotoma's FAUNMAP constituent
                        database) then fetches each dataset's full per-sample taxon data.
                        Uses Neotoma's own site.geopolitical metadata for country/region
                        directly (no geocoder needed for this source, unlike the others).
                        Slow (~0.4-0.5 req/s, one API call per dataset) and Neotoma's API
                        has real intermittent 502 outages -- both the per-dataset downloads
                        AND the dataset listing itself are disk-cached so a killed/restarted
                        run never repeats already-completed network work.
  --source packrat     USGS North American Packrat Midden Database v5.0 (ScienceBase item
                        5f723cbb82cef8d183971808), public domain (US government work).
                        Joins 3 of its normalized CSV export tables (site location incl.
                        country/state, calibrated radiocarbon ages, per-sample taxon
                        presence) -- Windows-1252 encoded, not UTF-8. No geocoder needed
                        (site table already has country/state).
  --source mega14c     MEGA14C (Herrando-Perez et al. 2026, Scientific Data), CC BY 4.0
                        (confirmed directly via the figshare API record). 11,715 AMS
                        radiocarbon dates for Holarctic mammal collagen (133 species/18
                        subspecies), real lat/lon + country/region already in the source
                        (no geocoder needed) -- downloaded from its figshare deposit (DOI
                        10.6084/m9.figshare.27826200).

Not yet implemented (see the plan file's Phase B status): ALA (Atlas of Living Australia --
confirmed reachable, real API, hit an HTTP 503 during page-size testing; deferred pending
careful rate-limit handling, lower priority since FosSahul already covers this project's core
Australian use case), Prates & Perez 2021. Confirmed genuinely blocked, not just unattempted:
GBIF fossil records (GBIF's basisOfRecord=FOSSIL_SPECIMEN filter has no built-in geological-age
scoping and returns 10M+ records across all of geological time, not just Quaternary), NOW
database (its web app returns a Django "DisallowedHost" error for non-browser requests --
the Zenodo record cited in earlier research turned out to be a documentation PDF only),
AVOTREX (Dryad's file-download API requires an OAuth bearer token even for this CC0-licensed
dataset -- the dataset listing/metadata endpoint works without auth, just not the actual file
download), Sandom et al. 2014 (both PMC and the Royal Society's own site return a Cloudflare
bot-challenge to non-browser requests) -- each of these 4 needs either credentials, direct
maintainer contact, or a real browser session, not further automated-fetch attempts. This
script grows one source at a time.

Example:
    python tools/build_palaeo_db.py --source phylacine \\
        --phylacine-dir /path/to/PHYLACINE_1.2 \\
        --geoboundaries-geojson /path/to/geoBoundariesCGAZ_ADM0_simplified.geojson \\
        --geoboundaries-metadata /path/to/gb_metadata_all.json \\
        --output builtin_palaeo.sqlite

    python tools/build_palaeo_db.py --source pbdb \\
        --pbdb-base-names Mammalia,Aves,Reptilia,Amphibia,Actinopterygii,Viridiplantae \\
        --geoboundaries-geojson /path/to/geoBoundariesCGAZ_ADM0_simplified.geojson \\
        --geoboundaries-metadata /path/to/gb_metadata_all.json \\
        --output builtin_palaeo.sqlite
"""
import argparse
import csv
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

# Allow running from a source checkout without an editable install.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from fillet.palaeo_db import PalaeoRecord, write_builtin_palaeo_db  # noqa: E402

PHYLACINE_CITATION = (
    "Faurby, S. et al. (2018). PHYLACINE 1.2: The Phylogenetic Atlas of Mammal "
    "Macroecology. Ecology 99(11):2626. DOI: 10.1002/ecy.2443. "
    "https://github.com/MegaPast2Future/PHYLACINE_1.2"
)
PHYLACINE_LICENSE = "CC0"


def _load_phylacine_taxonomy(phylacine_dir: Path) -> Dict[str, str]:
    """Binomial.1.2 -> a human-readable species name with a space (PHYLACINE's own
    filenames/binomials use underscores, e.g. 'Abditomys_latidens')."""
    taxonomy_csv = phylacine_dir / "Data" / "Traits" / "Trait_data.csv"
    names: Dict[str, str] = {}
    with open(taxonomy_csv, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            binomial = row.get("Binomial.1.2", "")
            if binomial:
                names[binomial] = binomial.replace("_", " ")
    return names


def extract_phylacine(
    phylacine_dir: Path,
    geocoder,
    range_variant: str = "Present_natural",
    limit: int = 0,
    progress_every: int = 500,
) -> List[PalaeoRecord]:
    """Extract one PalaeoRecord per (species, country) pair from PHYLACINE's range
    rasters. *range_variant* is "Present_natural" (default -- pre-anthropogenic baseline
    range, the more relevant one for palaeo plausibility) or "Current" (present-day,
    human-impacted range). *limit* caps the number of species processed (0 = all 5,831 --
    useful for a quick smoke test with e.g. limit=50).
    """
    import math

    import numpy as np
    import tifffile

    # Confirmed via direct GeoTIFF tag inspection (2026-08-01): every PHYLACINE range
    # raster's GeoKeyDirectoryTag/GeoDoubleParamsTag encode a spherical Cylindrical Equal
    # Area (Behrmann) projection: +proj=cea +lat_ts=30 +lon_0=0 +x_0=0 +y_0=0 +ellps=WGS84.
    # Implemented directly (no pyproj/GDAL dependency needed) since CEA has simple
    # closed-form forward/inverse equations -- verified against a real species
    # (Dicrostonyx richardsoni resolves to 56.6-64.2N / -111.7--91.7W, its real known
    # central-Canadian range) before trusting this for the full extraction.
    R = 6371007.1809  # WGS84 authalic sphere radius (m)
    LAT_TS = math.radians(30.0)
    COS_LAT_TS = math.cos(LAT_TS)

    def cea_inverse(x: float, y: float) -> Tuple[float, float]:
        lon = math.degrees(x / (R * COS_LAT_TS))
        lat = math.degrees(math.asin(min(1.0, max(-1.0, y * COS_LAT_TS / R))))
        return lat, lon

    names = _load_phylacine_taxonomy(phylacine_dir)
    range_dir = phylacine_dir / "Data" / "Ranges" / range_variant
    tif_paths = sorted(range_dir.glob("*.tif"))
    if limit > 0:
        tif_paths = tif_paths[:limit]

    records: List[PalaeoRecord] = []
    n_processed = 0
    n_no_range = 0
    for tif_path in tif_paths:
        binomial = tif_path.stem
        species_name = names.get(binomial, binomial.replace("_", " "))
        with tifffile.TiffFile(tif_path) as tf:
            page = tf.pages[0]
            tiepoint = page.tags["ModelTiepointTag"].value
            scale = page.tags["ModelPixelScaleTag"].value
        arr = tifffile.imread(tif_path)
        rows, cols = np.where(arr == 1)
        if len(rows) == 0:
            n_no_range += 1
            n_processed += 1
            continue
        tie_x, tie_y = tiepoint[3], tiepoint[4]
        px, py = scale[0], scale[1]

        # Per-country accumulation: sum lat/lon (for a centroid) + presence-cell bbox
        # extent + count, keyed by iso3. The bbox extent matters in practice (confirmed
        # 2026-08-01): a single centroid for a large country (e.g. Canada) can fall well
        # outside a small query bbox (e.g. a tight Yukon site box) even though the
        # species' real range clearly overlaps it -- storing the actual presence-cell
        # extent lets downstream tier-matching test bbox OVERLAP, not just whether one
        # point lands inside.
        country_lat_sum: Dict[str, float] = {}
        country_lon_sum: Dict[str, float] = {}
        country_lat_min: Dict[str, float] = {}
        country_lat_max: Dict[str, float] = {}
        country_lon_min: Dict[str, float] = {}
        country_lon_max: Dict[str, float] = {}
        country_count: Dict[str, int] = {}
        country_name_by_iso3: Dict[str, str] = {}
        country_continent_by_iso3: Dict[str, str] = {}
        for r, c in zip(rows, cols):
            x = tie_x + (float(c) + 0.5) * px
            y = tie_y - (float(r) + 0.5) * py
            lat, lon = cea_inverse(x, y)
            iso3, cname, continent = geocoder.lookup(lat, lon)
            if iso3 is None:
                continue
            country_lat_sum[iso3] = country_lat_sum.get(iso3, 0.0) + lat
            country_lon_sum[iso3] = country_lon_sum.get(iso3, 0.0) + lon
            country_lat_min[iso3] = min(country_lat_min.get(iso3, lat), lat)
            country_lat_max[iso3] = max(country_lat_max.get(iso3, lat), lat)
            country_lon_min[iso3] = min(country_lon_min.get(iso3, lon), lon)
            country_lon_max[iso3] = max(country_lon_max.get(iso3, lon), lon)
            country_count[iso3] = country_count.get(iso3, 0) + 1
            country_name_by_iso3[iso3] = cname
            country_continent_by_iso3[iso3] = continent

        for iso3, n in country_count.items():
            records.append(
                PalaeoRecord(
                    taxon_name=species_name,
                    record_type="occurrence_point",
                    source="PHYLACINE 1.2",
                    source_license=PHYLACINE_LICENSE,
                    source_citation=PHYLACINE_CITATION,
                    lat=country_lat_sum[iso3] / n,
                    lon=country_lon_sum[iso3] / n,
                    lat_min=country_lat_min[iso3],
                    lat_max=country_lat_max[iso3],
                    lon_min=country_lon_min[iso3],
                    lon_max=country_lon_max[iso3],
                    country=country_name_by_iso3[iso3],
                    continent=country_continent_by_iso3[iso3],
                    age_resolution="extinction_status_only",
                )
            )
        n_processed += 1
        if progress_every and n_processed % progress_every == 0:
            print(f"  ...{n_processed}/{len(tif_paths)} species processed", file=sys.stderr)

    print(
        f"PHYLACINE extraction: {n_processed} species processed "
        f"({n_no_range} with an empty {range_variant} raster), "
        f"{len(records)} species-country records produced",
        file=sys.stderr,
    )
    return records


PBDB_LICENSE = "CC BY 4.0"
PBDB_CITATION = (
    "Data from the Paleobiology Database (paleobiodb.org), CC BY 4.0. "
    "See individual records' 'rid' field for the original reference -- required attribution "
    "per PBDB's 2013 licensing policy."
)
_PBDB_API_URL = "https://paleobiodb.org/data1.2/occs/list.json"


def _fetch_pbdb_json(base_name: str, max_ma: float = 2.588, timeout: float = 120.0) -> dict:
    """One base_name (taxonomic group) per call -- PBDB's own docs recommend this over a
    single giant comma-joined query for reliability at this record scale."""
    url = (
        f"{_PBDB_API_URL}?base_name={base_name}&max_ma={max_ma}&min_ma=0"
        f"&show=coords,class&limit=all"
    )
    with urllib.request.urlopen(url, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def extract_pbdb(
    geocoder,
    base_names: List[str],
    cache_dir: Optional[Path] = None,
    max_ma: float = 2.588,
) -> List[PalaeoRecord]:
    """Extract PalaeoRecords from PBDB's real bulk REST API (occs/list.json,
    limit=all -- confirmed a genuine bulk mechanism, not per-page scraping, per the
    2026-07-31 licensing/access research). One query per taxonomic group in *base_names*
    (PBDB's own docs recommend this over one giant comma-joined query at this record
    scale). *cache_dir*, if given, caches each group's raw JSON response to avoid
    re-querying on a re-run (PBDB has no rate-limit documented for this endpoint, but
    re-fetching ~40k-record responses repeatedly during iteration is wasteful).
    """
    records: List[PalaeoRecord] = []
    for base_name in base_names:
        cache_path = Path(cache_dir) / f"pbdb_{base_name}.json" if cache_dir else None
        if cache_path and cache_path.exists():
            with open(cache_path, encoding="utf-8") as fh:
                data = json.load(fh)
        else:
            t0 = time.time()
            data = _fetch_pbdb_json(base_name, max_ma=max_ma)
            print(f"  PBDB {base_name}: fetched in {time.time()-t0:.1f}s", file=sys.stderr)
            if cache_path:
                cache_path.parent.mkdir(parents=True, exist_ok=True)
                with open(cache_path, "w", encoding="utf-8") as fh:
                    json.dump(data, fh)
        rows = data.get("records", [])
        n_no_coords = 0
        n_no_geocode = 0
        for row in rows:
            name = row.get("tna")
            lat_s, lon_s = row.get("lat"), row.get("lng")
            if not name or lat_s is None or lon_s is None:
                n_no_coords += 1
                continue
            try:
                lat, lon = float(lat_s), float(lon_s)
            except (TypeError, ValueError):
                n_no_coords += 1
                continue
            iso3, cname, continent = geocoder.lookup(lat, lon)
            if iso3 is None:
                n_no_geocode += 1
            # eag/lag are the occurrence's chronostratigraphic interval bounds in Ma
            # (early/late age) -- a real bound from the source, but at STAGE/interval
            # resolution (e.g. "Late Pleistocene" = 0.129-0.0117 Ma), not an individual
            # calibrated date -- age_resolution="bucket_only" reflects that honestly.
            eag, lag = row.get("eag"), row.get("lag")
            age_max_ybp = float(eag) * 1_000_000 if eag is not None else None
            age_min_ybp = float(lag) * 1_000_000 if lag is not None else None
            records.append(
                PalaeoRecord(
                    taxon_name=name,
                    record_type="occurrence_point",
                    source="PBDB",
                    source_license=PBDB_LICENSE,
                    source_citation=PBDB_CITATION,
                    lat=lat, lon=lon,
                    country=cname, continent=continent,
                    age_min_ybp=age_min_ybp, age_max_ybp=age_max_ybp,
                    age_resolution="bucket_only",
                )
            )
        print(
            f"  PBDB {base_name}: {len(rows)} occurrences -> {len(rows) - n_no_coords} with "
            f"usable coordinates ({n_no_geocode} outside any known country polygon)",
            file=sys.stderr,
        )
    return records


FOSSAHUL_LICENSE = "CC0"
FOSSAHUL_CITATION = (
    "Peters, K.J. et al. (2019). FosSahul 2.0, a database of chronologically ordered "
    "dated fossil records for Sahul (Australia, New Guinea, and continental shelf "
    "islands). Scientific Data 6:272. DOI: 10.1038/s41597-019-0267-3. "
    "Dataset: DOI 10.6084/m9.figshare.8796944 (CC0)."
)


def extract_fossahul(geocoder, csv_path: Path) -> List[PalaeoRecord]:
    """Extract PalaeoRecords from a downloaded FosSahul2.0.csv (figshare DOI
    10.6084/m9.figshare.8796944, file ID 17990654). Ages are in ka (thousands of years
    BP) in the source file; ``Precision`` (also ka) becomes a +/- range around ``Age``
    when the row's ``AgeType`` is "=" (a real calibrated estimate with an uncertainty
    range); other AgeType values ("<"/">" -- a bound only, not a full estimate) are kept
    as a single-sided age with ``age_resolution="bucket_only"`` rather than invented into
    a symmetric range that isn't actually supported by the source data.
    """
    records: List[PalaeoRecord] = []
    n_no_coords = 0
    n_no_geocode = 0
    with open(csv_path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        rows = list(reader)
    for row in rows:
        genus = (row.get("Genus") or "").strip()
        species = (row.get("Species") or "").strip()
        if not genus:
            n_no_coords += 1
            continue
        name = f"{genus} {species}".strip() if species else genus
        lat_s, lon_s = row.get("Latitude"), row.get("Longitude")
        try:
            lat, lon = float(lat_s), float(lon_s)
        except (TypeError, ValueError):
            n_no_coords += 1
            continue
        iso3, cname, continent = geocoder.lookup(lat, lon)
        if iso3 is None:
            n_no_geocode += 1

        age_min_ybp = age_max_ybp = None
        age_resolution = "bucket_only"
        age_s = row.get("Age")
        age_type = (row.get("AgeType") or "").strip()
        try:
            age_ka = float(age_s) if age_s not in (None, "", "na") else None
        except ValueError:
            age_ka = None
        if age_ka is not None:
            precision_s = row.get("Precision")
            try:
                precision_ka = float(precision_s) if precision_s not in (None, "", "na") else None
            except ValueError:
                precision_ka = None
            if age_type == "=" and precision_ka is not None:
                age_min_ybp = max(0.0, (age_ka - precision_ka)) * 1000.0
                age_max_ybp = (age_ka + precision_ka) * 1000.0
                age_resolution = "point_dated"
            elif age_type == "<":
                age_max_ybp = age_ka * 1000.0  # younger than this bound
            elif age_type == ">":
                age_min_ybp = age_ka * 1000.0  # older than this bound
            else:
                age_min_ybp = age_max_ybp = age_ka * 1000.0

        records.append(
            PalaeoRecord(
                taxon_name=name,
                record_type="occurrence_point",
                source="FosSahul 2.0",
                source_license=FOSSAHUL_LICENSE,
                source_citation=FOSSAHUL_CITATION,
                lat=lat, lon=lon,
                country=cname, continent=continent,
                age_min_ybp=age_min_ybp, age_max_ybp=age_max_ybp,
                age_resolution=age_resolution,
            )
        )
    print(
        f"  FosSahul 2.0: {len(rows)} rows -> {len(records)} records "
        f"({n_no_coords} skipped for missing name/coords, {n_no_geocode} outside any known "
        f"country polygon)",
        file=sys.stderr,
    )
    return records


NEOTOMA_LICENSE = "CC BY 4.0"
_NEOTOMA_API = "https://api.neotomadb.org/v2.0/data"


def _neotoma_citation(database: Optional[str]) -> str:
    # 3-tier attribution Neotoma's own Data Use and Embargo Policy requires: the core
    # Neotoma DB, the specific constituent database, and (ideally) original investigators
    # -- the last of these isn't reliably present in every API response, so this captures
    # the first two tiers, which are.
    base = (
        "Williams, J.W. et al. (2018). The Neotoma Paleoecology Database, a multiproxy, "
        "international community-curated data resource. Quaternary Research 89(1):156-177. "
        "DOI: 10.17616/R3PD38."
    )
    if database:
        return f"{base} Constituent database: {database}."
    return base


def _neotoma_fetch_json(url: str, timeout: float = 60.0, max_retries: int = 4) -> dict:
    """Fetch one Neotoma API URL, retrying on transient server-side errors (502/503/504
    -- confirmed real and not rare during a long extraction run: a genuine Bad Gateway
    crashed an earlier attempt at this same call site with no retry at all). Client
    errors (4xx other than a timeout) are NOT retried -- those are real problems worth
    surfacing immediately, not masking behind a retry loop.
    """
    last_exc: Optional[Exception] = None
    for attempt in range(max_retries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code not in (502, 503, 504) or attempt == max_retries - 1:
                raise
            last_exc = e
        except (urllib.error.URLError, TimeoutError) as e:
            if attempt == max_retries - 1:
                raise
            last_exc = e
        time.sleep(2 ** attempt)
    raise last_exc  # pragma: no cover - unreachable, loop always returns or raises above


def extract_neotoma(
    dataset_types: List[str],
    cache_dir: Optional[Path] = None,
    page_limit: int = 100,
    max_datasets: int = 0,
) -> List[PalaeoRecord]:
    """Extract PalaeoRecords from Neotoma's public REST API (api.neotomadb.org), CC BY
    4.0. For each *dataset_types* entry (e.g. "vertebrate fauna" -- Neotoma's FAUNMAP
    constituent database is reached this way, "plant macrofossils" for its North
    American Plant Macrofossil DB constituent), lists all datasets of that type
    (paginated), then fetches each dataset's full sample data (``data/downloads/
    <datasetid>``) for its per-sample taxon presence records.

    Unlike PBDB/PHYLACINE/FosSahul, Neotoma's own site metadata already carries a
    geopolitical hierarchy (``site.geopolitical``, e.g. ["United States", "Utah", "Kane"])
    -- used directly as country/subnational_region here, no geocoder needed for this
    source. Age fields (``dataset.agerange``) come in several units ("Radiocarbon years
    BP", "Calendar years BP", "Calibrated radiocarbon years BP", etc.) -- all treated as
    approximately years BP without a calibration-curve correction, consistent with this
    project's documented coarse-approximation philosophy for ecological-plausibility
    scoring (see plausibility.py's own module docstring).

    *max_datasets*, if set, caps the TOTAL datasets fetched across all dataset_types
    combined (0 = no cap) -- useful for a bounded smoke test given each dataset needs its
    own API call.
    """
    all_datasets: List[dict] = []
    for dtype in dataset_types:
        # Cache the LISTING phase too, not just per-dataset downloads -- confirmed a real
        # gap in practice (2026-08-01): a killed/restarted run re-paginated the entire
        # dataset listing from scratch every time even though the actual per-dataset
        # downloads were already cached, wasting real time on a long extraction that's
        # already been interrupted once by a genuine Neotoma-side outage.
        list_cache_path = (
            Path(cache_dir) / f"neotoma_listing_{dtype.replace(' ', '_')}.json" if cache_dir else None
        )
        if list_cache_path and list_cache_path.exists():
            with open(list_cache_path, encoding="utf-8") as fh:
                dtype_datasets = json.load(fh)
            print(f"  Neotoma {dtype}: {len(dtype_datasets)} datasets loaded from listing cache", file=sys.stderr)
        else:
            dtype_datasets = []
            offset = 0
            while True:
                list_url = f"{_NEOTOMA_API}/datasets?datasettype={dtype.replace(' ', '%20')}&limit={page_limit}&offset={offset}"
                page = _neotoma_fetch_json(list_url)
                rows = page.get("data", [])
                dtype_datasets.extend(rows)
                if len(rows) < page_limit:
                    break
                offset += page_limit
                if offset % 1000 == 0:
                    print(f"  Neotoma {dtype}: {len(dtype_datasets)} datasets listed so far (offset={offset})", file=sys.stderr)
                if max_datasets and len(dtype_datasets) >= max_datasets:
                    break
            print(f"  Neotoma {dtype}: {len(dtype_datasets)} datasets listed (final)", file=sys.stderr)
            if list_cache_path:
                list_cache_path.parent.mkdir(parents=True, exist_ok=True)
                with open(list_cache_path, "w", encoding="utf-8") as fh:
                    json.dump(dtype_datasets, fh)
        all_datasets.extend(dtype_datasets)
        if max_datasets and len(all_datasets) >= max_datasets:
            break
    if max_datasets:
        all_datasets = all_datasets[:max_datasets]

    records: List[PalaeoRecord] = []
    n_no_geom = 0
    n_fetch_errors = 0
    for i, entry in enumerate(all_datasets):
        site = entry.get("site", {})
        dataset = site.get("datasets", [{}])[0] if site.get("datasets") else {}
        datasetid = dataset.get("datasetid")
        if datasetid is None:
            continue

        cache_path = Path(cache_dir) / f"neotoma_dl_{datasetid}.json" if cache_dir else None
        if cache_path and cache_path.exists():
            with open(cache_path, encoding="utf-8") as fh:
                dl = json.load(fh)
        else:
            try:
                dl = _neotoma_fetch_json(f"{_NEOTOMA_API}/downloads/{datasetid}")
            except Exception as e:  # noqa: BLE001 - real network/API errors, keep going
                n_fetch_errors += 1
                continue
            if cache_path:
                cache_path.parent.mkdir(parents=True, exist_ok=True)
                with open(cache_path, "w", encoding="utf-8") as fh:
                    json.dump(dl, fh)

        for dl_entry in dl.get("data", []):
            dl_site = dl_entry.get("site", {})
            geopolitical = dl_site.get("geopolitical") or []
            country = geopolitical[0] if len(geopolitical) > 0 else None
            subnational = geopolitical[1] if len(geopolitical) > 1 else None
            geog_raw = dl_site.get("geography")
            lat = lon = None
            if geog_raw:
                try:
                    geom = json.loads(geog_raw)
                    if geom.get("type") == "Point":
                        lon, lat = geom["coordinates"][0], geom["coordinates"][1]
                except (ValueError, KeyError, IndexError, TypeError):
                    pass
            if lat is None or lon is None:
                n_no_geom += 1
                continue

            dl_dataset = dl_site.get("collectionunit", {}).get("dataset", {})
            database_name = dl_dataset.get("database")
            agerange = dl_dataset.get("agerange") or []
            age_min_ybp = age_max_ybp = None
            if agerange:
                ages_old = [a["ageold"] for a in agerange if a.get("ageold") is not None]
                ages_young = [a["ageyoung"] for a in agerange if a.get("ageyoung") is not None]
                if ages_old:
                    age_max_ybp = max(ages_old)
                if ages_young:
                    age_min_ybp = min(ages_young)

            citation = _neotoma_citation(database_name)
            for sample in dl_dataset.get("samples", []) or []:
                for datum in sample.get("datum", []) or []:
                    name = (datum.get("variablename") or "").strip()
                    if not name or datum.get("units") not in ("NISP", "present/absent", "MNI"):
                        continue
                    records.append(
                        PalaeoRecord(
                            taxon_name=name,
                            record_type="occurrence_point",
                            source=f"Neotoma:{database_name or 'unknown'}",
                            source_license=NEOTOMA_LICENSE,
                            source_citation=citation,
                            lat=lat, lon=lon,
                            country=country, subnational_region=subnational,
                            age_min_ybp=age_min_ybp, age_max_ybp=age_max_ybp,
                            age_resolution="bucket_only",
                        )
                    )
        if (i + 1) % 200 == 0:
            print(f"  Neotoma: {i + 1}/{len(all_datasets)} datasets fetched, {len(records)} records so far", file=sys.stderr)

    print(
        f"  Neotoma: {len(all_datasets)} datasets -> {len(records)} records "
        f"({n_no_geom} datasets with no usable Point geometry, {n_fetch_errors} fetch errors)",
        file=sys.stderr,
    )
    return records


PACKRAT_LICENSE = "Public domain (US government work)"
PACKRAT_CITATION = (
    "Strickland, L.E. et al. (2022). USGS North American Packrat Midden Database "
    "(ver. 5.0). U.S. Geological Survey data release. "
    "DOI: 10.5066/P9WPGYIP (ScienceBase item 5f723cbb82cef8d183971808)."
)


def extract_packrat_midden(data_dir: Path) -> List[PalaeoRecord]:
    """Extract PalaeoRecords from the USGS North American Packrat Midden Database v5.0
    (ScienceBase item 5f723cbb82cef8d183971808, public domain as a US government work).
    *data_dir* is the extracted CSV-tables directory (the
    "..._csv_data_tables" folder from the downloaded zip). Joins 3 of its normalized
    tables: MIDDEN_SAMPLE (site location + geopolitical fields -- no geocoder needed,
    like Neotoma), AGEC14 (calibrated radiocarbon age ranges), and MIDDEN_TAXA_PER_SAMPLE
    (which taxa were found in which midden sample), resolving taxon names via MIDDEN_TAXA.
    All CSVs are Windows-1252 encoded (an Access-database export), not UTF-8 -- decoding
    as UTF-8 raises UnicodeDecodeError partway through, confirmed directly.
    """
    def _read_csv(name: str) -> List[dict]:
        with open(data_dir / name, encoding="cp1252", newline="") as fh:
            return list(csv.DictReader(fh))

    def _clean_name(v: Optional[str]) -> str:
        v = (v or "").strip()
        return "" if v.lower() in ("n/a", "na", "same", "") else v

    taxa = _read_csv("Linked_Table_4_MIDDEN_TAXA.csv")
    name_by_varnum = {}
    for row in taxa:
        # ATLAS_TAXON_NAME/CURRENTLY_ACCEPTED_ATLAS_TAXON_NAME are only populated when a
        # species has a distribution map available (MAP_AVAILABILITY=1) -- "n/a" for
        # ~87% of taxa in this dataset (confirmed directly: 1,571 of 1,815 rows).
        # VARNAME is the actual recorded identification for every row and is the right
        # primary source; CURRENTLY_ACCEPTED_VARNAME is often just the literal string
        # "same" (a boolean-like flag meaning "unchanged"), not a usable name on its own.
        name = _clean_name(row.get("ATLAS_TAXON_NAME")) or _clean_name(row.get("VARNAME"))
        if name:
            name_by_varnum[row["VARNUM"]] = name

    samples = _read_csv("Linked_Table_2_MIDDEN_SAMPLE.csv")
    site_by_samcode = {}
    for row in samples:
        lat_s, lon_s = row.get("BEST_OR_PUB_LATDECDEGCON"), row.get("BEST_OR_PUB_LONGDECDEGCON")
        try:
            lat, lon = float(lat_s), float(lon_s)
        except (TypeError, ValueError):
            continue
        site_by_samcode[row["SAMCODE"]] = {
            "lat": lat, "lon": lon,
            "country": (row.get("COUNTRY") or "").strip() or None,
            "subnational": (row.get("STATE_OR_PROVINCE") or "").strip() or None,
        }

    ages = _read_csv("Linked_Table_3_AGEC14.csv")
    age_bounds_by_samcode: Dict[str, List[float]] = {}
    for row in ages:
        samcode = row.get("SAMCODE")
        if not samcode:
            continue
        candidates = []
        for key in ("ABSOLUTE_LOWER_CALENDAR_AGE", "ABSOLUTE_UPPER_CALENDAR_AGE",
                    "CALIB704_CALENDAR_YR_BP_MEDIAN_PROBABILITY"):
            v = row.get(key)
            try:
                if v not in (None, "", "n/a"):
                    candidates.append(float(v))
            except ValueError:
                pass
        if candidates:
            age_bounds_by_samcode.setdefault(samcode, []).extend(candidates)

    taxa_per_sample = _read_csv("Linked_Table_5_MIDDEN_TAXA_PER_SAMPLE.csv")
    records: List[PalaeoRecord] = []
    n_no_site = n_no_name = 0
    for row in taxa_per_sample:
        samcode = row.get("SAMCODE")
        site = site_by_samcode.get(samcode)
        if site is None:
            n_no_site += 1
            continue
        name = name_by_varnum.get(row.get("VARNUM"), "")
        if not name:
            n_no_name += 1
            continue
        bounds = age_bounds_by_samcode.get(samcode)
        age_min_ybp = min(bounds) if bounds else None
        age_max_ybp = max(bounds) if bounds else None
        records.append(
            PalaeoRecord(
                taxon_name=name,
                record_type="occurrence_point",
                source="USGS Packrat Midden DB v5.0",
                source_license=PACKRAT_LICENSE,
                source_citation=PACKRAT_CITATION,
                lat=site["lat"], lon=site["lon"],
                country=site["country"], subnational_region=site["subnational"],
                age_min_ybp=age_min_ybp, age_max_ybp=age_max_ybp,
                age_resolution="point_dated" if bounds else "bucket_only",
            )
        )
    print(
        f"  USGS Packrat Midden DB: {len(taxa_per_sample)} taxon-sample rows -> "
        f"{len(records)} records ({n_no_site} skipped for unmatched sample, "
        f"{n_no_name} for unresolved taxon name)",
        file=sys.stderr,
    )
    return records


MEGA14C_LICENSE = "CC BY 4.0"
MEGA14C_CITATION = (
    "Herrando-Perez, S. et al. (2026). A database of radiocarbon dates from Holarctic "
    "mammal collagen purified with high-quality chemistry. Scientific Data 13:556. "
    "DOI: 10.1038/s41597-026-06562-3. Dataset: figshare DOI 10.6084/m9.figshare.27826200 "
    "(CC BY 4.0, confirmed directly via the figshare API record)."
)


def extract_mega14c(xlsx_path: Path) -> List[PalaeoRecord]:
    """Extract PalaeoRecords from the MEGA14C dataset (Herrando-Perez et al. 2026,
    figshare DOI 10.6084/m9.figshare.27826200, file id 60368048) -- 11,715 AMS
    radiocarbon dates for Holarctic mammal collagen, 133 species/18 subspecies, real
    lat/lon per record. Uses the ``MEGA14C_formatted`` sheet's already-cleaned
    ``Latitude``/``Longitude`` columns (real decimals, correct sign already applied from
    the source's own North/South-East/West columns) and ``Country``/``Region`` fields
    directly -- no geocoder needed, like Neotoma/Packrat Midden.

    ``Date``/``Error`` are the paper's own reported radiocarbon age and its uncertainty
    (years BP) -- kept as a real +/- range, without any calibration-curve correction
    (raw 14C years, not calendar years) -- an honest, coarse approximation consistent
    with every other source's age handling in this module, not claimed to be more
    precise than it is.
    """
    import openpyxl

    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    ws = wb["MEGA14C_formatted"]
    rows_iter = ws.iter_rows(values_only=True)
    header = next(rows_iter)
    idx = {name: i for i, name in enumerate(header) if name}

    records: List[PalaeoRecord] = []
    n_no_coords = n_no_name = 0
    n_total = 0
    for row in rows_iter:
        n_total += 1
        name = (row[idx["Genus_Species"]] or "").strip() if row[idx["Genus_Species"]] else ""
        if not name:
            n_no_name += 1
            continue
        try:
            lat = float(row[idx["Latitude"]])
            lon = float(row[idx["Longitude"]])
        except (TypeError, ValueError):
            n_no_coords += 1
            continue
        age_min_ybp = age_max_ybp = None
        date_val = row[idx["Date"]]
        try:
            date_ybp = float(date_val) if date_val not in (None, "", "NA") else None
        except (TypeError, ValueError):
            date_ybp = None
        if date_ybp is not None:
            err_val = row[idx["Error"]]
            try:
                err_ybp = float(err_val) if err_val not in (None, "", "NA") else 0.0
            except (TypeError, ValueError):
                err_ybp = 0.0
            age_min_ybp = max(0.0, date_ybp - err_ybp)
            age_max_ybp = date_ybp + err_ybp
        records.append(
            PalaeoRecord(
                taxon_name=name,
                record_type="occurrence_point",
                source="MEGA14C",
                source_license=MEGA14C_LICENSE,
                source_citation=MEGA14C_CITATION,
                lat=lat, lon=lon,
                country=(row[idx["Country"]] or "").strip() or None,
                subnational_region=(row[idx["Region"]] or "").strip() or None,
                age_min_ybp=age_min_ybp, age_max_ybp=age_max_ybp,
                age_resolution="point_dated" if date_ybp is not None else "bucket_only",
            )
        )
    print(
        f"  MEGA14C: {n_total} rows -> {len(records)} records ({n_no_name} skipped for "
        f"missing name, {n_no_coords} for missing/invalid coordinates)",
        file=sys.stderr,
    )
    return records


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", required=True, choices=["phylacine", "pbdb", "fossahul", "neotoma", "packrat", "mega14c"])
    ap.add_argument("--phylacine-dir", type=Path, help="Path to a PHYLACINE_1.2 git checkout")
    ap.add_argument("--phylacine-range-variant", default="Present_natural",
                    choices=["Present_natural", "Current"])
    ap.add_argument("--pbdb-base-names", default="Mammalia,Aves,Reptilia,Amphibia,Actinopterygii,Viridiplantae",
                    help="Comma-separated PBDB base_name taxonomic groups to query")
    ap.add_argument("--pbdb-cache-dir", type=Path, default=None,
                    help="Cache each group's raw PBDB JSON response here (avoids re-querying on re-run)")
    ap.add_argument("--fossahul-csv", type=Path, help="Path to a downloaded FosSahul2.0.csv")
    ap.add_argument("--neotoma-dataset-types", default="vertebrate fauna",
                    help="Comma-separated Neotoma datasettype values to query, e.g. "
                         "'vertebrate fauna,plant macrofossils'")
    ap.add_argument("--neotoma-cache-dir", type=Path, default=None,
                    help="Cache each dataset's raw Neotoma downloads/<id> JSON here")
    ap.add_argument("--neotoma-max-datasets", type=int, default=0,
                    help="Cap total Neotoma datasets fetched (0 = no cap); for smoke-testing")
    ap.add_argument("--packrat-data-dir", type=Path,
                    help="Path to the extracted USGS Packrat Midden DB CSV-tables directory")
    ap.add_argument("--mega14c-xlsx", type=Path, help="Path to a downloaded MEGA14C_Dataset_figshare.xlsx")
    ap.add_argument("--geoboundaries-geojson", type=Path, default=None,
                    help="Simplified geoBoundaries CGAZ ADM0 GeoJSON (see palaeo_geocode.py "
                         "docstring) -- required for phylacine/pbdb/fossahul, NOT needed for "
                         "neotoma/packrat (both already have their own country/region metadata).")
    ap.add_argument("--geoboundaries-metadata", type=Path, default=None,
                    help="geoBoundaries ALL/ADM0 metadata JSON (for continent labels) -- same "
                         "requirement as --geoboundaries-geojson.")
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--limit", type=int, default=0, help="Cap species processed (0 = all); for smoke-testing")
    args = ap.parse_args()

    if args.source == "neotoma":
        dataset_types = [t.strip() for t in args.neotoma_dataset_types.split(",") if t.strip()]
        records = extract_neotoma(
            dataset_types, cache_dir=args.neotoma_cache_dir, max_datasets=args.neotoma_max_datasets,
        )
        n = write_builtin_palaeo_db(records, args.output)
        print(f"Wrote {n} records -> {args.output}")
        return 0

    if args.source == "packrat":
        if not args.packrat_data_dir:
            ap.error("--packrat-data-dir is required for --source packrat")
        records = extract_packrat_midden(args.packrat_data_dir)
        n = write_builtin_palaeo_db(records, args.output)
        print(f"Wrote {n} records -> {args.output}")
        return 0

    if args.source == "mega14c":
        if not args.mega14c_xlsx:
            ap.error("--mega14c-xlsx is required for --source mega14c")
        records = extract_mega14c(args.mega14c_xlsx)
        n = write_builtin_palaeo_db(records, args.output)
        print(f"Wrote {n} records -> {args.output}")
        return 0

    if not args.geoboundaries_geojson or not args.geoboundaries_metadata:
        ap.error("--geoboundaries-geojson/--geoboundaries-metadata are required for this --source")

    from fillet.palaeo_geocode import CountryGeocoder

    geocoder = CountryGeocoder(args.geoboundaries_geojson, args.geoboundaries_metadata)

    if args.source == "phylacine":
        if not args.phylacine_dir:
            ap.error("--phylacine-dir is required for --source phylacine")
        records = extract_phylacine(
            args.phylacine_dir, geocoder, range_variant=args.phylacine_range_variant, limit=args.limit,
        )
    elif args.source == "pbdb":
        base_names = [b.strip() for b in args.pbdb_base_names.split(",") if b.strip()]
        records = extract_pbdb(geocoder, base_names, cache_dir=args.pbdb_cache_dir)
    elif args.source == "fossahul":
        if not args.fossahul_csv:
            ap.error("--fossahul-csv is required for --source fossahul")
        records = extract_fossahul(geocoder, args.fossahul_csv)
    else:  # pragma: no cover - argparse choices already restrict this
        ap.error(f"Unknown source: {args.source}")
        return 2

    n = write_builtin_palaeo_db(records, args.output)
    print(f"Wrote {n} records -> {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
