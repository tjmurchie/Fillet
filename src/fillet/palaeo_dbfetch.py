"""Orchestration for (re)building Fillet's bundled offline Quaternary
palaeo-database -- the ecological-plausibility fallback used by
``plausibility.py`` when live FlyGuide/GBIF/Neotoma/PBDB queries aren't
available (see that module's ``PlausibilityConfig.include_builtin_db``).

Mirrors :mod:`fillet.dbfetch`'s ``fillet download-nt``/``fillet
build-kraken-db`` convention: wrap existing, working per-source logic
(:mod:`fillet.palaeo_sources`'s ``extract_<source>()`` functions, relocated
here 2026-09-21 from ``tools/build_palaeo_db.py`` so they're importable from
a plain pip install, not just a source checkout) rather than reimplementing
it, add auto-download for the sources that need a local file, and always
write a ``fillet_manifest.json`` build manifest.

One command: ``fillet build-palaeo-db`` (:func:`build_palaeo_db`).

Two real gaps this module closes (see the task this was built against):

1. 4 of the 6 sources (PHYLACINE, FosSahul, USGS Packrat Midden DB, MEGA14C)
   previously required a pre-downloaded local file path -- :func:`download_phylacine`/
   :func:`download_fossahul`/:func:`download_packrat_midden`/:func:`download_mega14c`
   add simple, unauthenticated auto-download for each (git clone, figshare's public
   API, ScienceBase's public API respectively) while keeping the existing local-path
   override available for anyone who already has a copy cached.
2. No script previously combined the 6 sources' per-source SQLite outputs into one
   final database -- :func:`combine_palaeo_sources` is that missing UNION step (see
   its own docstring for the plain-UNION-not-fuzzy-dedup design decision).

A 5th, not-originally-listed but genuinely required prerequisite is also handled here:
PHYLACINE/PBDB/FosSahul extraction all need a :class:`fillet.palaeo_geocode.CountryGeocoder`,
which itself needs a geoBoundaries CGAZ ADM0 country-polygon file + metadata JSON that
was, until now, never auto-downloaded either -- :func:`ensure_geoboundaries` closes that
gap too, since without it a genuine end-to-end ``fillet build-palaeo-db`` run with no
manual pre-download step at all (this command's whole point) isn't actually possible.
"""
from __future__ import annotations

import json
import logging
import shutil
import sqlite3
import subprocess
import sys
import urllib.error
import urllib.request
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional

from .batch_display import LiveBatchDisplay
from .dbfetch import _print_db_tool_header, _system_resources_line
from .manifest import build_palaeo_manifest
from .palaeo_db import PalaeoRecord, read_builtin_palaeo_db, write_builtin_palaeo_db
from .palaeo_sources import (
    extract_fossahul,
    extract_mega14c,
    extract_neotoma,
    extract_packrat_midden,
    extract_pbdb,
    extract_phylacine,
)

log = logging.getLogger("fillet.palaeo_dbfetch")

ALL_PALAEO_SOURCES = ("phylacine", "pbdb", "fossahul", "neotoma", "packrat", "mega14c")

# Sources that need a CountryGeocoder (built once, lazily, and shared across all
# three -- see build_palaeo_db()) because they don't already carry their own
# country/region metadata, unlike neotoma/packrat/mega14c.
_SOURCES_NEEDING_GEOCODER = frozenset({"phylacine", "pbdb", "fossahul"})

_DEFAULT_PBDB_BASE_NAMES = [
    "Mammalia", "Aves", "Reptilia", "Amphibia", "Actinopterygii", "Viridiplantae",
]
_DEFAULT_NEOTOMA_DATASET_TYPES = ["vertebrate fauna"]


class PalaeoSourceDownloadError(RuntimeError):
    """Raised by one of this module's auto-download helpers when a source's
    real, confirmed-working (as of 2026-09-21) download mechanism fails in a
    way that isn't the specific, externally-confirmed ScienceBase block (see
    :class:`PackratAutoDownloadBlockedError`) -- e.g. a network error, or the
    source's own file layout having changed since this was last verified."""


class PackratAutoDownloadBlockedError(PalaeoSourceDownloadError):
    """Raised by :func:`download_packrat_midden` when ScienceBase's public
    item API doesn't return usable JSON -- confirmed directly 2026-09-21 that
    ``www.sciencebase.gov`` returns an HTTP 403 Cloudflare bot-challenge page
    (not real data) to a plain automated request against both
    ``/catalog/item/<id>?format=json`` and ``/catalog/items?parentId=<id>...``.
    This is a real, external block (Cloudflare, not ScienceBase's own auth),
    not something a header tweak or retry loop fixes -- the same failure
    class as the already-documented AVOTREX/Sandom et al. 2014/NOW-database
    blocks in :mod:`fillet.palaeo_sources`'s own module docstring. Callers
    should fall back to a manually-downloaded ``--packrat-data-dir``, exactly
    like those other sources have no automated path at all."""


class ExistingPalaeoDbError(RuntimeError):
    """Raised by :func:`build_palaeo_db` when *output* already exists and
    ``force=True`` was not passed -- same "refuse to silently overwrite a
    real build product" convention as
    :class:`fillet.dbfetch.ExistingBuildDirectoryError`."""


def default_builtin_db_path() -> Path:
    """The packaged default location a fresh build lands at, matching
    ``plausibility.py``'s own ``_default_builtin_db_path()`` exactly (not
    imported from there directly, to avoid pulling in that module's much
    larger import chain just for one path constant)."""
    return Path(__file__).resolve().parent / "data" / "palaeo_db" / "builtin_palaeo.sqlite"


# ---------------------------------------------------------------------------
# Auto-download helpers (the 4 originally-manual sources)
# ---------------------------------------------------------------------------

_PHYLACINE_REPO_URL = "https://github.com/MegaPast2Future/PHYLACINE_1.2.git"


def download_phylacine(dest_dir: str | Path, *, verbose: bool = True) -> Path:
    """Shallow ``git clone`` of the public PHYLACINE 1.2 GitHub repo (CC0) --
    no auth needed. Resumable: if *dest_dir* already looks like a valid
    checkout (has ``Data/Traits/Trait_data.csv``), the clone is skipped
    entirely rather than re-cloning (git has no clean "resume into an
    existing non-empty directory" mode, unlike ``update_blastdb.pl`` --
    so this is a directory-existence check, not a git-level resume).
    """
    dest_dir = Path(dest_dir)
    marker = dest_dir / "Data" / "Traits" / "Trait_data.csv"
    if marker.exists():
        if verbose:
            print(f"  PHYLACINE checkout already present at {dest_dir} -- skipping clone.")
        return dest_dir

    git = shutil.which("git")
    if git is None:
        raise PalaeoSourceDownloadError(
            "git not found in PATH -- required to clone PHYLACINE_1.2 "
            f"({_PHYLACINE_REPO_URL}). Install git, or pass --phylacine-dir "
            "pointing at an already-downloaded checkout."
        )
    if dest_dir.exists() and any(dest_dir.iterdir()):
        raise PalaeoSourceDownloadError(
            f"{dest_dir} already exists and is non-empty, but doesn't look like a "
            f"valid PHYLACINE_1.2 checkout ({marker} not found) -- refusing to clone "
            f"into it (never auto-deleting an existing directory). Remove/rename it "
            f"yourself first, or pass --phylacine-dir pointing at a different location."
        )
    dest_dir.parent.mkdir(parents=True, exist_ok=True)
    if verbose:
        print(f"  Cloning {_PHYLACINE_REPO_URL} -> {dest_dir} (shallow, --depth 1) ...")
    proc = subprocess.run(
        [git, "clone", "--depth", "1", _PHYLACINE_REPO_URL, str(dest_dir)],
        capture_output=not verbose,
    )
    if proc.returncode != 0:
        stderr = proc.stderr.decode("utf-8", errors="replace") if proc.stderr else ""
        raise PalaeoSourceDownloadError(
            f"git clone of {_PHYLACINE_REPO_URL} failed (exit {proc.returncode}): {stderr}"
        )
    if not marker.exists():
        raise PalaeoSourceDownloadError(
            f"Cloned {_PHYLACINE_REPO_URL} to {dest_dir} but {marker} is still "
            f"missing -- PHYLACINE's own repo layout may have changed since this "
            f"was last verified (2026-09-21)."
        )
    return dest_dir


def _figshare_download_file(article_id: str, filename: str, dest_path: Path, *, verbose: bool = True) -> Path:
    """Download one named file from a public figshare article via figshare's
    own REST API (``api.figshare.com/v2/articles/<id>``, no auth needed for a
    public dataset) -- confirmed directly 2026-09-21 against the real FosSahul
    (article 8796944) and MEGA14C (article 27826200) records: the API returns
    a ``files`` list, each entry with a real, directly-downloadable
    ``download_url`` (``ndownloader.figshare.com/files/<file_id>``).
    Resumable: skipped entirely if *dest_path* already exists.
    """
    dest_path = Path(dest_path)
    if dest_path.exists():
        if verbose:
            print(f"  {dest_path.name} already present at {dest_path} -- skipping download.")
        return dest_path

    url = f"https://api.figshare.com/v2/articles/{article_id}"
    with urllib.request.urlopen(url, timeout=60) as resp:
        meta = json.loads(resp.read().decode("utf-8"))
    files = meta.get("files", [])
    match = next((f for f in files if f.get("name") == filename), None)
    if match is None:
        available = ", ".join(str(f.get("name", "?")) for f in files)
        raise PalaeoSourceDownloadError(
            f"figshare article {article_id} has no file named {filename!r} "
            f"(available: {available}) -- figshare's own file listing may have "
            f"changed since this was last verified (2026-09-21)."
        )
    download_url = match["download_url"]
    if verbose:
        print(f"  Downloading {filename} ({match.get('size', 0) / 1e6:.1f} MB) "
              f"from figshare article {article_id} ...")
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dest_path.with_name(dest_path.name + ".part")
    urllib.request.urlretrieve(download_url, tmp_path)
    tmp_path.rename(dest_path)
    return dest_path


# Confirmed directly against the live figshare API 2026-09-21.
_FOSSAHUL_FIGSHARE_ARTICLE_ID = "8796944"
_FOSSAHUL_FIGSHARE_FILENAME = "FosSahul2.0.csv"
_MEGA14C_FIGSHARE_ARTICLE_ID = "27826200"
_MEGA14C_FIGSHARE_FILENAME = "MEGA14C_Dataset_figshare.xlsx"


def download_fossahul(dest_path: str | Path, *, verbose: bool = True) -> Path:
    """Auto-download ``FosSahul2.0.csv`` from its public figshare deposit
    (DOI 10.6084/m9.figshare.8796944) -- see :func:`_figshare_download_file`."""
    return _figshare_download_file(
        _FOSSAHUL_FIGSHARE_ARTICLE_ID, _FOSSAHUL_FIGSHARE_FILENAME, Path(dest_path), verbose=verbose,
    )


def download_mega14c(dest_path: str | Path, *, verbose: bool = True) -> Path:
    """Auto-download ``MEGA14C_Dataset_figshare.xlsx`` from its public figshare
    deposit (DOI 10.6084/m9.figshare.27826200) -- see :func:`_figshare_download_file`."""
    return _figshare_download_file(
        _MEGA14C_FIGSHARE_ARTICLE_ID, _MEGA14C_FIGSHARE_FILENAME, Path(dest_path), verbose=verbose,
    )


_PACKRAT_SCIENCEBASE_ITEM_ID = "5f723cbb82cef8d183971808"
_PACKRAT_EXPECTED_FILES = (
    "Linked_Table_2_MIDDEN_SAMPLE.csv",
    "Linked_Table_3_AGEC14.csv",
    "Linked_Table_4_MIDDEN_TAXA.csv",
    "Linked_Table_5_MIDDEN_TAXA_PER_SAMPLE.csv",
)


def download_packrat_midden(dest_dir: str | Path, *, verbose: bool = True) -> Path:
    """Best-effort auto-download of the USGS North American Packrat Midden
    Database v5.0 CSV data tables from its ScienceBase item, via ScienceBase's
    own documented public catalog item API (no auth needed for a public item)
    -- a real, working pattern in principle, but CONFIRMED BLOCKED in
    practice (2026-09-21, see :class:`PackratAutoDownloadBlockedError`).
    Still attempts the real API call (it may succeed from a different
    network/without triggering Cloudflare's bot-detection there) rather than
    skipping straight to a hardcoded failure. Resumable: skipped entirely if
    *dest_dir* already has all 4 needed CSV tables.
    """
    dest_dir = Path(dest_dir)
    if all((dest_dir / name).exists() for name in _PACKRAT_EXPECTED_FILES):
        if verbose:
            print(f"  Packrat Midden DB CSV tables already present at {dest_dir} -- skipping download.")
        return dest_dir

    url = (
        f"https://www.sciencebase.gov/catalog/item/{_PACKRAT_SCIENCEBASE_ITEM_ID}"
        "?format=json&fields=files,title"
    )
    try:
        req = urllib.request.Request(
            url, headers={"Accept": "application/json", "User-Agent": "fillet-build-palaeo-db/1.0"},
        )
        with urllib.request.urlopen(req, timeout=60) as resp:
            raw = resp.read().decode("utf-8")
        meta = json.loads(raw)
    except (urllib.error.URLError, urllib.error.HTTPError, ValueError) as exc:
        raise PackratAutoDownloadBlockedError(
            "ScienceBase's public item API did not return usable JSON for item "
            f"{_PACKRAT_SCIENCEBASE_ITEM_ID} ({exc}) -- confirmed 2026-09-21 that "
            "www.sciencebase.gov returns an HTTP 403 Cloudflare bot-challenge page "
            "to automated requests here, not real data (same failure class as the "
            "already-documented AVOTREX/Sandom et al. 2014/NOW-database blocks in "
            "fillet.palaeo_sources). Download the '..._csv_data_tables' folder "
            f"manually from https://www.sciencebase.gov/catalog/item/"
            f"{_PACKRAT_SCIENCEBASE_ITEM_ID} in a real browser and pass "
            "--packrat-data-dir pointing at it instead."
        ) from exc

    files = meta.get("files", [])
    zip_entry = next((f for f in files if str(f.get("name", "")).lower().endswith(".zip")), None)
    if zip_entry is None:
        raise PalaeoSourceDownloadError(
            f"ScienceBase item {_PACKRAT_SCIENCEBASE_ITEM_ID}'s file list has no "
            f".zip entry (got: {[f.get('name') for f in files]}) -- its layout may "
            f"have changed since this was last verified."
        )
    dest_dir.mkdir(parents=True, exist_ok=True)
    zip_path = dest_dir / zip_entry["name"]
    if verbose:
        print(f"  Downloading {zip_entry['name']} from ScienceBase item "
              f"{_PACKRAT_SCIENCEBASE_ITEM_ID} ...")
    urllib.request.urlretrieve(zip_entry["url"], zip_path)
    with zipfile.ZipFile(zip_path) as zf:
        zf.extractall(dest_dir)

    missing = [name for name in _PACKRAT_EXPECTED_FILES if not (dest_dir / name).exists()]
    for name in list(missing):
        found = next(dest_dir.rglob(name), None)
        if found is not None:
            shutil.copy(found, dest_dir / name)
            missing.remove(name)
    if missing:
        raise PalaeoSourceDownloadError(
            f"Extracted {zip_path} but expected file(s) still missing: {missing} "
            f"-- the ScienceBase package layout may have changed."
        )
    return dest_dir


# ---------------------------------------------------------------------------
# geoBoundaries auto-download (real prerequisite for phylacine/pbdb/fossahul,
# not one of the task's originally-named 4 sources -- see module docstring)
# ---------------------------------------------------------------------------

_GEOBOUNDARIES_METADATA_URL = "https://www.geoboundaries.org/api/current/gbOpen/ALL/ADM0/"
_GEOBOUNDARIES_CGAZ_ADM0_URL = (
    "https://github.com/wmgeolab/geoBoundaries/raw/main/releaseData/CGAZ/geoBoundariesCGAZ_ADM0.geojson"
)
# ~2km at the equator -- matches palaeo_geocode.py's own documented choice.
_GEOBOUNDARIES_SIMPLIFY_TOLERANCE = 0.02


def ensure_geoboundaries(cache_dir: str | Path, *, verbose: bool = True) -> Dict[str, Path]:
    """Auto-download+simplify the geoBoundaries CGAZ ADM0 country-polygon file
    and per-country metadata that :class:`fillet.palaeo_geocode.CountryGeocoder`
    needs. Both URLs confirmed directly reachable 2026-09-21 (geoboundaries.org's
    own ADM0 metadata API, and geoBoundaries' public GitHub raw CGAZ file).

    Resumable: skipped entirely if both the simplified GeoJSON and the
    metadata JSON already exist in *cache_dir*. The intermediate ~400MB
    unsimplified download is deliberately kept on disk (not auto-deleted
    after simplifying) -- this project's own convention is to never delete
    anything, even a tool's own downloaded scratch file, without explicit
    per-instance permission.

    Requires the ``palaeo-build`` extra's ``shapely`` (lazy-imported here,
    only actually needed for the simplify step).
    """
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = cache_dir / "gb_metadata_all.json"
    raw_geojson_path = cache_dir / "geoBoundariesCGAZ_ADM0.geojson"
    simplified_geojson_path = cache_dir / "geoBoundariesCGAZ_ADM0_simplified.geojson"

    if metadata_path.exists() and simplified_geojson_path.exists():
        if verbose:
            print(f"  geoBoundaries data already present at {cache_dir} -- skipping download.")
        return {"geojson_path": simplified_geojson_path, "metadata_path": metadata_path}

    if not metadata_path.exists():
        if verbose:
            print(f"  Downloading geoBoundaries ADM0 metadata from {_GEOBOUNDARIES_METADATA_URL} ...")
        with urllib.request.urlopen(_GEOBOUNDARIES_METADATA_URL, timeout=60) as resp:
            metadata_path.write_bytes(resp.read())

    if not raw_geojson_path.exists():
        if verbose:
            print(f"  Downloading geoBoundaries CGAZ ADM0 GeoJSON (~400MB) from "
                  f"{_GEOBOUNDARIES_CGAZ_ADM0_URL} ...")
        urllib.request.urlretrieve(_GEOBOUNDARIES_CGAZ_ADM0_URL, raw_geojson_path)

    if not simplified_geojson_path.exists():
        if verbose:
            print(f"  Simplifying country polygons (tolerance={_GEOBOUNDARIES_SIMPLIFY_TOLERANCE}) ...")
        from shapely.geometry import mapping, shape

        with open(raw_geojson_path, encoding="utf-8") as fh:
            fc = json.load(fh)
        for feat in fc["features"]:
            geom = shape(feat["geometry"])
            simplified = geom.simplify(_GEOBOUNDARIES_SIMPLIFY_TOLERANCE, preserve_topology=True)
            feat["geometry"] = mapping(simplified)
        with open(simplified_geojson_path, "w", encoding="utf-8") as fh:
            json.dump(fc, fh)
        if verbose:
            raw_mb = raw_geojson_path.stat().st_size / 1e6
            simplified_mb = simplified_geojson_path.stat().st_size / 1e6
            print(f"  Simplified {raw_mb:.0f}MB -> {simplified_mb:.0f}MB.")

    return {"geojson_path": simplified_geojson_path, "metadata_path": metadata_path}


# ---------------------------------------------------------------------------
# Combine step -- the one genuinely missing piece
# ---------------------------------------------------------------------------

def combine_palaeo_sources(
    per_source_paths: Dict[str, str | Path],
    output_path: str | Path,
    *,
    dedup: bool = True,
) -> Dict[str, Any]:
    """Combine each source's per-source SQLite output (written by
    :func:`fillet.palaeo_db.write_builtin_palaeo_db`, same ``palaeo_records``
    schema) into ONE final combined SQLite via a plain UNION of all rows.

    **Dedup decision**: ``palaeo_records`` has no accession-like unique key --
    confirmed directly against its schema (``taxon_name``, lat/lon, ages,
    ``source``/``source_license``/``source_citation``, no original record
    ID). The 6 sources are independent research-community databases with
    disjoint underlying primary data (PHYLACINE's own range rasters, PBDB's
    own occurrence submissions, FosSahul's own Sahul-specific curated dated
    fossils, Neotoma's FAUNMAP-constituent samples, USGS's own midden
    samples, MEGA14C's own new AMS dates) -- ``plausibility.py``'s
    ``_query_builtin_db()`` already documents the SAME real species being
    independently confirmed by multiple sources at different geographic
    tiers as an expected, common, DESIRABLE case (each independent
    confirmation is real corroborating evidence), not something to collapse
    away. So this is a plain UNION across sources, with NO cross-source
    fuzzy/semantic dedup. It DOES remove EXACT-duplicate rows (every field
    identical, including ``source``) within the combined set -- this only
    guards against literally re-combining the same per-source file's rows
    twice (e.g. re-running the combine step over a stale + fresh copy of the
    same source by operator error), at zero risk of ever discarding a
    genuinely distinct record, so it's kept on by default (``dedup=True``).

    Returns ``{"n_total": int, "n_duplicates_removed": int,
    "per_source_counts": {name: n}}``.
    """
    per_source_counts: Dict[str, int] = {}
    combined: List[PalaeoRecord] = []
    seen: set = set()
    n_duplicates_removed = 0

    for name, path in per_source_paths.items():
        records = read_builtin_palaeo_db(path)
        per_source_counts[name] = len(records)
        for r in records:
            if dedup:
                key = (
                    r.taxon_name, r.taxid, r.record_type, r.source, r.lat, r.lon,
                    r.lat_min, r.lat_max, r.lon_min, r.lon_max, r.region,
                    r.subnational_region, r.country, r.continent,
                    r.age_min_ybp, r.age_max_ybp, r.age_resolution,
                    r.source_license, r.source_citation,
                )
                if key in seen:
                    n_duplicates_removed += 1
                    continue
                seen.add(key)
            combined.append(r)

    n_total = write_builtin_palaeo_db(combined, output_path)
    return {
        "n_total": n_total,
        "n_duplicates_removed": n_duplicates_removed,
        "per_source_counts": per_source_counts,
    }


def _count_rows(db_path: str | Path) -> int:
    con = sqlite3.connect(str(db_path))
    try:
        return con.execute("SELECT COUNT(*) FROM palaeo_records").fetchone()[0]
    finally:
        con.close()


# ---------------------------------------------------------------------------
# fillet build-palaeo-db: orchestration
# ---------------------------------------------------------------------------

def _extract_one_source(
    source: str,
    *,
    work_dir: Path,
    geocoder,
    phylacine_dir: Optional[Path],
    phylacine_range_variant: str,
    fossahul_csv: Optional[Path],
    packrat_data_dir: Optional[Path],
    mega14c_xlsx: Optional[Path],
    pbdb_base_names: List[str],
    pbdb_cache_dir: Path,
    neotoma_dataset_types: List[str],
    neotoma_cache_dir: Path,
    neotoma_max_datasets: int,
    verbose: bool,
) -> List[PalaeoRecord]:
    """Dispatch one source's download-if-needed + extract() call. Raises on
    failure -- callers (:func:`build_palaeo_db`) decide whether that aborts
    the whole run or just that one source."""
    if source == "phylacine":
        src_dir = phylacine_dir or download_phylacine(work_dir / "phylacine_src", verbose=verbose)
        return extract_phylacine(Path(src_dir), geocoder, range_variant=phylacine_range_variant)
    if source == "pbdb":
        return extract_pbdb(geocoder, pbdb_base_names, cache_dir=pbdb_cache_dir)
    if source == "fossahul":
        csv_path = fossahul_csv or download_fossahul(work_dir / "FosSahul2.0.csv", verbose=verbose)
        return extract_fossahul(geocoder, Path(csv_path))
    if source == "neotoma":
        return extract_neotoma(
            neotoma_dataset_types, cache_dir=neotoma_cache_dir, max_datasets=neotoma_max_datasets,
        )
    if source == "packrat":
        data_dir = packrat_data_dir or download_packrat_midden(work_dir / "packrat_src", verbose=verbose)
        return extract_packrat_midden(Path(data_dir))
    if source == "mega14c":
        xlsx_path = mega14c_xlsx or download_mega14c(work_dir / "MEGA14C_Dataset_figshare.xlsx", verbose=verbose)
        return extract_mega14c(Path(xlsx_path))
    raise ValueError(f"Unknown palaeo source: {source!r}")  # pragma: no cover - callers validate first


def build_palaeo_db(
    output: Optional[str | Path] = None,
    *,
    work_dir: Optional[str | Path] = None,
    sources: Optional[List[str]] = None,
    phylacine_dir: Optional[str | Path] = None,
    phylacine_range_variant: str = "Present_natural",
    fossahul_csv: Optional[str | Path] = None,
    packrat_data_dir: Optional[str | Path] = None,
    mega14c_xlsx: Optional[str | Path] = None,
    pbdb_base_names: Optional[List[str]] = None,
    neotoma_dataset_types: Optional[List[str]] = None,
    neotoma_max_datasets: int = 0,
    geoboundaries_geojson: Optional[str | Path] = None,
    geoboundaries_metadata: Optional[str | Path] = None,
    force: bool = False,
    verbose: bool = True,
) -> Dict[str, Any]:
    """(Re)build Fillet's bundled offline Quaternary palaeo-database from all
    6 confirmed sources -- ``fillet build-palaeo-db``'s implementation.

    *output* (default: the packaged location Fillet already looks for at
    runtime, :func:`default_builtin_db_path` -- ``src/fillet/data/palaeo_db/
    builtin_palaeo.sqlite``, matching ``plausibility.py``'s own
    ``_default_builtin_db_path()``): a fresh run with no arguments at all
    produces a working, ready-to-use bundled database, matching this
    command's whole point.

    *work_dir* (default: ``{output.parent}/{output.stem}_build``): holds
    per-source intermediate downloads/caches and each source's own
    per-source SQLite output (``{source}.sqlite``). This is what makes the
    run resumable: before (re-)running a source's download+extract, this
    checks whether ``{work_dir}/{source}.sqlite`` already exists (from a
    prior run) and, if so and ``force`` is not set, skips straight to
    reading its row count and reusing it in the combine step -- so a
    partial-failure re-run does NOT force a full 6-source re-fetch, only
    (re)does whichever sources didn't complete last time. Mirrors
    :func:`fillet.dbfetch.build_kraken_db`'s own ``force`` semantics: a
    single flag that means "redo everything, including overwriting a
    prior complete run", not a per-source toggle.

    *sources* (default: all 6, :data:`ALL_PALAEO_SOURCES`): which sources to
    run this time -- e.g. to rebuild only one source after fixing a local
    override for it.

    ``phylacine_dir``/``fossahul_csv``/``packrat_data_dir``/``mega14c_xlsx``:
    optional pre-downloaded local paths for the 4 sources that otherwise
    auto-download (see :func:`download_phylacine`/:func:`download_fossahul`/
    :func:`download_packrat_midden`/:func:`download_mega14c`) -- passing one
    of these skips that source's own auto-download entirely, for anyone who
    already has a cached copy. ``packrat_data_dir`` in particular is
    currently the ONLY reliable way to include that source at all --
    :func:`download_packrat_midden`'s own auto-download is confirmed blocked
    by ScienceBase's Cloudflare bot-challenge as of 2026-09-21 (see
    :class:`PackratAutoDownloadBlockedError`).

    A source failing (download or extraction) does NOT abort the whole
    build -- it's recorded in the returned ``source_results``/the written
    manifest with a real error message, and the combine step still runs over
    whatever sources DID succeed, matching this project's established
    graceful-degradation philosophy (e.g. a missing built-in DB overall is
    already a documented silent-no-op fallback case in ``palaeo_db.py``; a
    genuinely EMPTY combined result across ALL requested sources, however,
    is NOT tolerated -- that raises, since a silently-empty "successful"
    build would be a worse outcome than a loud failure).

    Returns ``{"output": Path, "work_dir": Path, "source_results": {...},
    "combine_result": {...}, "manifest": BuildManifest, "manifest_path": Path}``.
    """
    output = Path(output) if output is not None else default_builtin_db_path()
    if output.exists() and not force:
        raise ExistingPalaeoDbError(
            f"{output} already exists -- refusing to silently overwrite it. Pass "
            f"force=True (--force on the CLI) to rebuild in place, or choose a "
            f"different --output path."
        )

    resolved_sources = list(sources) if sources else list(ALL_PALAEO_SOURCES)
    unknown = [s for s in resolved_sources if s not in ALL_PALAEO_SOURCES]
    if unknown:
        raise ValueError(f"Unknown palaeo source(s): {unknown} -- choose from {ALL_PALAEO_SOURCES}")

    resolved_work_dir = Path(work_dir) if work_dir else output.parent / f"{output.stem}_build"
    resolved_work_dir.mkdir(parents=True, exist_ok=True)
    output.parent.mkdir(parents=True, exist_ok=True)

    resolved_pbdb_base_names = list(pbdb_base_names) if pbdb_base_names else list(_DEFAULT_PBDB_BASE_NAMES)
    resolved_neotoma_types = list(neotoma_dataset_types) if neotoma_dataset_types else list(_DEFAULT_NEOTOMA_DATASET_TYPES)

    if verbose:
        _print_db_tool_header("fillet build-palaeo-db", [
            ("Target", [
                ("Output database", str(output)),
                ("Work/cache directory", str(resolved_work_dir)),
            ]),
            ("Sources", [(s, "requested") for s in resolved_sources]),
            ("System", [("Resources", _system_resources_line())]),
        ])

    n_top_steps = len(resolved_sources) + 2  # + combine + manifest
    display = LiveBatchDisplay(n_samples=1, verbose=verbose)
    display.start()
    display.set_phase(1, 1, "fillet build-palaeo-db", n_samples=0)

    source_results: Dict[str, Dict[str, Any]] = {}
    per_source_paths: Dict[str, Path] = {}

    try:
        geocoder = None
        if _SOURCES_NEEDING_GEOCODER & set(resolved_sources):
            if geoboundaries_geojson and geoboundaries_metadata:
                gb_paths = {"geojson_path": Path(geoboundaries_geojson), "metadata_path": Path(geoboundaries_metadata)}
            else:
                if verbose:
                    print("Preparing geoBoundaries country-polygon data (needed by "
                          "phylacine/pbdb/fossahul) ...")
                gb_paths = ensure_geoboundaries(resolved_work_dir / "geoboundaries", verbose=verbose)
            from .palaeo_geocode import CountryGeocoder

            geocoder = CountryGeocoder(gb_paths["geojson_path"], gb_paths["metadata_path"])

        step_n = 0
        for source in resolved_sources:
            step_n += 1
            per_source_path = resolved_work_dir / f"{source}.sqlite"
            per_source_paths[source] = per_source_path
            label = f"[{step_n}/{n_top_steps}] Extracting {source}"
            display.set_db_substage(label, watch=[str(per_source_path)], total=n_top_steps)

            if per_source_path.exists() and not force:
                n = _count_rows(per_source_path)
                source_results[source] = {"status": "skipped_cached", "n_records": n, "error": None}
                if verbose:
                    print(f"{label}: using cached {per_source_path} ({n:,} records) -- "
                          f"pass force=True to redo this source.")
                continue

            if verbose:
                print(f"{label} ...")
            try:
                records = _extract_one_source(
                    source,
                    work_dir=resolved_work_dir,
                    geocoder=geocoder,
                    phylacine_dir=Path(phylacine_dir) if phylacine_dir else None,
                    phylacine_range_variant=phylacine_range_variant,
                    fossahul_csv=Path(fossahul_csv) if fossahul_csv else None,
                    packrat_data_dir=Path(packrat_data_dir) if packrat_data_dir else None,
                    mega14c_xlsx=Path(mega14c_xlsx) if mega14c_xlsx else None,
                    pbdb_base_names=resolved_pbdb_base_names,
                    pbdb_cache_dir=resolved_work_dir / "pbdb_cache",
                    neotoma_dataset_types=resolved_neotoma_types,
                    neotoma_cache_dir=resolved_work_dir / "neotoma_cache",
                    neotoma_max_datasets=neotoma_max_datasets,
                    verbose=verbose,
                )
                n = write_builtin_palaeo_db(records, per_source_path)
                source_results[source] = {"status": "ok", "n_records": n, "error": None}
                if verbose:
                    print(f"  {source}: wrote {n:,} records -> {per_source_path}")
            except Exception as exc:  # noqa: BLE001 - a source-level failure must not abort the whole build
                source_results[source] = {"status": "failed", "n_records": None, "error": str(exc)}
                log.warning("build_palaeo_db: source %r failed: %s", source, exc)
                if verbose:
                    print(f"WARNING: source {source!r} failed: {exc}", file=sys.stderr)
                continue

        successful_paths = {
            name: p for name, p in per_source_paths.items()
            if source_results.get(name, {}).get("status") in ("ok", "skipped_cached") and p.exists()
        }
        if not successful_paths:
            raise RuntimeError(
                "All requested palaeo sources failed or produced no output -- "
                "refusing to write an empty combined database. See "
                f"source_results for per-source errors: {source_results}"
            )

        step_n += 1
        label = f"[{step_n}/{n_top_steps}] Combining {len(successful_paths)} source(s) into {output.name}"
        display.set_db_substage(label, watch=[str(output)], total=n_top_steps)
        if verbose:
            print(label + " ...")
        combine_result = combine_palaeo_sources(successful_paths, output)
        if verbose:
            print(f"  Combined {combine_result['n_total']:,} records "
                  f"({combine_result['n_duplicates_removed']:,} exact-duplicate rows removed) "
                  f"-> {output}")

        step_n += 1
        label = f"[{step_n}/{n_top_steps}] Writing build manifest"
        display.set_db_substage(label, total=n_top_steps)
        if verbose:
            print(label + " ...")
        manifest = build_palaeo_manifest(
            output,
            source_results=source_results,
            n_records_total=combine_result["n_total"],
            n_duplicates_removed=combine_result["n_duplicates_removed"],
            work_dir=resolved_work_dir,
        )
        manifest_path = manifest.write(output.parent)
        if verbose:
            print(f"Build manifest: {manifest.build_id} -> {manifest_path}")
    finally:
        display.stop()

    return {
        "output": output,
        "work_dir": resolved_work_dir,
        "source_results": source_results,
        "combine_result": combine_result,
        "manifest": manifest,
        "manifest_path": manifest_path,
    }
