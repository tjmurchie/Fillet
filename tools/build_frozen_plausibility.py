#!/usr/bin/env python3
"""Build frozen regional-taxa (plausibility) tables for a set of sites, fully offline.

Evidence pool (built once, shared by every site):
  * Fillet's bundled palaeo database (``src/fillet/data/palaeo_db/builtin_palaeo.sqlite``);
  * raw PBDB ``occs/list`` responses already cached on disk by FlyGuide (``--pbdb-cache``,
    every ``*.json`` in the directory): accepted name, identified name (qualifiers),
    coordinates (``latlng_basis`` political-unit coordinates get a coordinate
    uncertainty), min/max age, class/phylum as a homonym hint;
  * raw Neotoma ``data/occurrences`` pages cached on disk (``--neotoma-cache``): taxon
    name, site location (GeoJSON point, or polygon centroid with its half-span as
    uncertainty), age range, dataset type as a homonym hint. Records are de-duplicated by
    PBDB ``occurrence_no`` / Neotoma ``occid``.

Raw Neotoma records are tagged ``Neotoma-raw:<database>`` and treated as a gated source:
region-polygon queries can silently return partial data (great-circle polygon edges on
very wide boxes, HTTP 500 on ``global``, duplicated/skipped pages), so their far records
only count toward an implausible verdict where raw Neotoma itself passes the eco-group
coverage gate around the site. They always count for support and blocking.

GBIF layer, one of:
  * ``--gbif-cache-dir DIR`` (preferred): an observation-only (``--basis human_machine``)
    FlyGuide ``gbif_query.py`` response cache. Each site's GBIF tiers are re-run through
    Fillet's own per-sample code path (the same bboxes, taxon groups and basis as
    ``fillet batch`` per-sample plausibility) with networking disabled in every
    gbif_query.py child; any request missing from the cache is an error (exit 2). These
    rows carry occurrence counts and may override or soften a palaeo verdict. The
    ``gbif_legacy_table`` column is ignored (never mixed in).
  * otherwise the optional existing table per site (``gbif_legacy_table`` column) whose
    ``gbif`` rows are reused as-is. Those rows were queried with a basis that includes
    museum specimens and carry no occurrence counts, so they keep their own support rows
    but never override a palaeo verdict: a conflict yields no row (neutral).
A site without any GBIF layer gets no implausible verdicts at all (see
fillet.palaeo_geo.classify_pool, ``gbif_layer_loaded``).

``--palaeo-offline`` makes every missing or unreadable input an error (exit code 2):
bundled DB, cache directories, any cache file that fails to parse, files listed in
``--raw-manifest`` (missing, or changed size / sha256), legacy tables. Without it,
unreadable cache files are skipped with a warning.

Outputs (never overwrites an existing file; exit code 3 if any target exists):
  <out-dir>/<batch>/regional_taxa.tsv (+ .provenance.json, + .coverage_density.tsv when
  the legacy table has one), <out-dir>/raw_inputs_manifest.tsv (path, size, sha256 of
  every raw cache file read), <out-dir>/unresolved_names.tsv, <out-dir>/build_provenance.json.

Sites TSV columns: batch, latitude, longitude, age_years, precision (precise/site/local/
region) and/or radius_km, taxa (comma-separated groups), gbif_legacy_table (optional).

Example:
  python tools/build_frozen_plausibility.py --sites sites.tsv --out-dir v3_tables \\
      --nodes taxdb/nodes.dmp --names taxdb/names.dmp \\
      --pbdb-cache cache/.pbdb_cache --neotoma-cache cache/.neotoma_cache --palaeo-offline
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import logging
import sys
import time
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Sequence, Tuple

from fillet import palaeo_geo as pg
from fillet import plausibility as plaus
from fillet.plausibility import POINT_PRECISION_RADIUS_KM, _age_params, expand_bbox, point_to_bbox
from fillet.taxonomy import Taxonomy

log = logging.getLogger("build_frozen_plausibility")

NEOTOMA_RAW_PREFIX = "Neotoma-raw"
PBDB_RAW_SOURCE = "PBDB-raw"
_NEOTOMA_TYPE_HINTS = {
    "pollen": "Viridiplantae", "pollen surface sample": "Viridiplantae",
    "plant macrofossil": "Viridiplantae", "phytolith": "Viridiplantae",
    "vertebrate fauna": "Chordata", "insect": "Insecta",
}
_LEGACY_TIER = {"extant_in_region": 0, "extant_nearby_region": 1, "extant_broad_region": 2}


class OfflineInputError(RuntimeError):
    """A required offline input is missing, changed or unreadable."""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def list_raw_files(
    cache_dirs: Sequence[Path], manifest: Optional[Path], strict: bool,
) -> List[Path]:
    """Every *.json in the cache dirs (sorted), or exactly the files of *manifest*
    (checked against their recorded size and sha256)."""
    if manifest is not None:
        if not manifest.is_file():
            raise OfflineInputError(f"raw manifest not found: {manifest}")
        files = []
        with open(manifest, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                p = Path(row["path"])
                if not p.is_file():
                    raise OfflineInputError(f"raw cache file listed in manifest is missing: {p}")
                if p.stat().st_size != int(row["size"]) or sha256_file(p) != row["sha256"]:
                    raise OfflineInputError(f"raw cache file changed since the manifest was written: {p}")
                files.append(p)
        return files
    files = []
    for d in cache_dirs:
        if not d.is_dir():
            if strict:
                raise OfflineInputError(f"cache directory not found: {d}")
            log.warning("cache directory not found, skipped: %s", d)
            continue
        found = sorted(d.glob("*.json"))
        if not found and strict:
            raise OfflineInputError(f"cache directory has no *.json files: {d}")
        files.extend(found)
    return files


def _load_json(path: Path, strict: bool) -> Optional[Any]:
    try:
        with open(path, encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, ValueError) as exc:
        if strict:
            raise OfflineInputError(f"unreadable cache file {path}: {exc}") from exc
        log.warning("unreadable cache file skipped: %s (%s)", path, exc)
        return None


def _float(x: Any) -> Optional[float]:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v


def read_pbdb_files(
    files: Sequence[Path], strict: bool, coarse_unc_km: float, stats: Dict[str, int],
) -> Iterator[pg.RawRecord]:
    seen = set()
    for path in files:
        data = _load_json(path, strict)
        if data is None:
            continue
        records = data.get("records") if isinstance(data, dict) else None
        if not isinstance(records, list):
            continue  # not an occs/list response
        stats["pbdb_files"] += 1
        for r in records:
            occ = r.get("occurrence_no")
            if occ in seen:
                stats["pbdb_duplicates"] += 1
                continue
            seen.add(occ)
            name = (r.get("accepted_name") or r.get("identified_name") or "").strip()
            lat, lon = _float(r.get("lat")), _float(r.get("lng"))
            if not name or lat is None or lon is None:
                continue
            identified = (r.get("identified_name") or "").strip()
            parsed = pg.parse_name(identified) if identified else None
            if parsed is not None and not parsed.certain:
                name = f"cf. {name}"
            basis = (r.get("latlng_basis") or "").lower()
            unc = coarse_unc_km if (not basis or "political unit" in basis) else 0.0
            min_ma, max_ma = _float(r.get("min_ma")), _float(r.get("max_ma"))
            hint = ""
            for field in ("class", "phylum"):
                v = (r.get(field) or "").strip()
                if v and not v.startswith("NO_"):
                    hint = v
                    break
            stats["pbdb_records"] += 1
            yield pg.RawRecord(
                name=name, source=PBDB_RAW_SOURCE, lat=lat, lon=lon, unc_km=unc,
                age_min=None if min_ma is None else min_ma * 1e6,
                age_max=None if max_ma is None else max_ma * 1e6, hint=hint,
            )


def geojson_centroid(location: str, cache: Dict[str, Optional[Tuple[float, float, float]]]
                     ) -> Optional[Tuple[float, float, float]]:
    """(lat, lon, half-span km) of a Neotoma site location (GeoJSON Point or Polygon)."""
    if location in cache:
        return cache[location]
    out: Optional[Tuple[float, float, float]] = None
    try:
        geo = json.loads(location) if isinstance(location, str) else location
        coords = geo.get("coordinates")
        if geo.get("type") == "Point":
            out = (float(coords[1]), float(coords[0]), 0.0)
        elif geo.get("type") in ("Polygon", "MultiPolygon"):
            flat: List[Tuple[float, float]] = []

            def _walk(c: Any) -> None:
                if isinstance(c, (list, tuple)) and len(c) == 2 and all(isinstance(v, (int, float)) for v in c):
                    flat.append((float(c[1]), float(c[0])))
                elif isinstance(c, (list, tuple)):
                    for x in c:
                        _walk(x)

            _walk(coords)
            if flat:
                lats = [p[0] for p in flat]
                lons = [p[1] for p in flat]
                clat = (min(lats) + max(lats)) / 2.0
                clon = (min(lons) + max(lons)) / 2.0
                unc = max(pg.great_circle_km(clat, clon, la, lo) for la, lo in flat)
                out = (clat, clon, unc)
    except (TypeError, ValueError, AttributeError, IndexError, KeyError):
        out = None
    cache[location] = out
    return out


def read_neotoma_files(files: Sequence[Path], strict: bool, stats: Dict[str, int]) -> Iterator[pg.RawRecord]:
    seen = set()
    loc_cache: Dict[str, Optional[Tuple[float, float, float]]] = {}
    for path in files:
        data = _load_json(path, strict)
        if data is None:
            continue
        records = data.get("data") if isinstance(data, dict) else None
        if not isinstance(records, list) or (records and not isinstance(records[0], dict)) \
                or (records and "occid" not in records[0]):
            continue  # not a data/occurrences page
        stats["neotoma_files"] += 1
        for r in records:
            occ = r.get("occid")
            if occ in seen:
                stats["neotoma_duplicates"] += 1
                continue
            seen.add(occ)
            sample = r.get("sample") or {}
            site = r.get("site") or {}
            name = (sample.get("taxonname") or "").strip()
            loc = site.get("location")
            if not name or not loc:
                continue
            geo = geojson_centroid(loc, loc_cache)
            if geo is None:
                continue
            age = r.get("age") or {}
            young = _float(age.get("ageyounger"))
            old = _float(age.get("ageolder"))
            mid = _float(age.get("age"))
            age_min = young if young is not None else mid
            age_max = old if old is not None else mid
            database = (site.get("database") or "unknown").strip()
            dtype = (site.get("datasettype") or "").strip().lower()
            hint = _NEOTOMA_TYPE_HINTS.get(dtype, "")
            basis = pg.neotoma_evidence_basis(dtype)
            stats["neotoma_records"] += 1
            stats[f"neotoma_{basis}_records"] = stats.get(f"neotoma_{basis}_records", 0) + 1
            yield pg.RawRecord(
                name=name, source=f"{NEOTOMA_RAW_PREFIX}:{database}", lat=geo[0], lon=geo[1],
                unc_km=geo[2], age_min=age_min, age_max=age_max, hint=hint, evidence_basis=basis,
            )


def legacy_gbif_rows(table: Path) -> List[Tuple[int, str, Dict[str, str]]]:
    """GBIF rows of an existing regional-taxa table as (tier, name, row)."""
    out = []
    with open(table, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if not (row.get("plausibility_source") or "").startswith("gbif"):
                continue
            name = (row.get("name") or "").strip()
            cat = (row.get("plausibility_category") or "").strip()
            r = {"kingdom": row.get("kingdom", ""), "phylum": row.get("phylum", ""),
                 "genus": name.split(" ")[0] if name else ""}
            if cat == pg.CAT_GENUS_NEUTRAL:
                r["_genus_only"] = "1"
                out.append((0, name, r))
            elif cat in _LEGACY_TIER:
                out.append((_LEGACY_TIER[cat], name, r))
    return out


def load_sites(path: Path) -> List[Dict[str, str]]:
    with open(path, newline="", encoding="utf-8") as fh:
        rows = [{k: (v or "").strip() for k, v in r.items()} for r in csv.DictReader(fh, delimiter="\t")]
    if not rows:
        raise OfflineInputError(f"no sites in {path}")
    return rows


def site_geometry(row: Dict[str, str]) -> Tuple[pg.Site, Tuple[float, float, float, float], str, float]:
    lat, lon = float(row["latitude"]), float(row["longitude"])
    age = float(row.get("age_years") or 0.0)
    radius = float(row["radius_km"]) if row.get("radius_km") else \
        POINT_PRECISION_RADIUS_KM.get(row.get("precision") or "site", POINT_PRECISION_RADIUS_KM["site"])
    scale, _period, label = _age_params(age)
    native = expand_bbox(point_to_bbox(lat, lon, radius), scale)
    return pg.site_from_bbox(native, age), native, label, radius


def site_gbif_config(row: Dict[str, str], cache_dir: Path, flyguide_dir: Optional[Path]
                     ) -> "plaus.PlausibilityConfig":
    """The PlausibilityConfig ``build_sample_plausibility`` would build for this site (same
    bbox, age, groups, observation-only basis), pointing at *cache_dir*."""
    lat, lon = float(row["latitude"]), float(row["longitude"])
    radius = float(row["radius_km"]) if row.get("radius_km") else \
        POINT_PRECISION_RADIUS_KM.get(row.get("precision") or "site", POINT_PRECISION_RADIUS_KM["site"])
    groups = [g.strip() for g in (row.get("taxa") or "animals,plants").split(",") if g.strip()]
    return plaus.PlausibilityConfig(
        bbox=point_to_bbox(lat, lon, radius), age_years=float(row.get("age_years") or 0.0),
        taxa_groups=groups, flyguide_dir=str(flyguide_dir) if flyguide_dir else None,
        cache_dir=str(cache_dir), gbif_basis_of_record=pg.GBIF_OBSERVATION_BASIS,
    )


def cached_gbif_layer(row: Dict[str, str], cache_dir: Path, flyguide_dir: Optional[Path]
                      ) -> Tuple[List[Tuple[int, str, Dict[str, str]]], Dict[str, Dict[str, float]],
                                 List[str], "plaus.PlausibilityConfig"]:
    """(GBIF rows, native-tier group density, tier region labels, config) replayed from
    the observation-only response cache with networking disabled. Raises
    OfflineInputError on any cache miss or failed query."""
    if not cache_dir.is_dir():
        raise OfflineInputError(f"GBIF cache directory not found: {cache_dir}")
    cfg = site_gbif_config(row, cache_dir, flyguide_dir)
    fg_dir = plaus._find_flyguide_dir(cfg)
    if fg_dir is None:
        raise OfflineInputError("FlyGuide gbif_query.py not found (use --flyguide-dir or FLYGUIDE_DIR)")
    _scales, tier_bboxes = plaus.gbif_tier_bboxes(cfg)
    labels = [plaus._bbox_to_region_name(tier_bboxes[0])]
    labels.append(plaus._broaden_region(labels[0]))
    labels.append(plaus._broaden_region(labels[1]))
    try:
        rows, density = plaus.collect_gbif_layer(cfg, fg_dir, tier_bboxes, str(cache_dir), offline=True)
    except plaus.GbifCacheMiss as exc:
        raise OfflineInputError(f"{row['batch']}: {exc}") from exc
    missing = [g for g in cfg.taxa_groups if g not in density]
    if missing:
        raise OfflineInputError(f"{row['batch']}: no native-tier GBIF result for {missing}")
    return rows, density, labels, cfg


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sites", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--run-dir", type=Path, default=None,
                    help="Directory for the run-level files (raw_inputs_manifest.tsv, "
                         "unresolved_names.tsv, build_provenance.json); default: --out-dir.")
    ap.add_argument("--nodes", required=True, type=Path)
    ap.add_argument("--names", required=True, type=Path)
    ap.add_argument("--builtin-db", type=Path, default=None,
                    help="Bundled palaeo DB (default: the packaged copy).")
    ap.add_argument("--no-builtin-db", action="store_true")
    ap.add_argument("--pbdb-cache", type=Path, action="append", default=[])
    ap.add_argument("--neotoma-cache", type=Path, action="append", default=[])
    ap.add_argument("--raw-manifest", type=Path, default=None,
                    help="Read exactly the raw cache files of this manifest (path/size/sha256).")
    ap.add_argument("--palaeo-offline", action="store_true",
                    help="Fail (exit 2) on any missing, changed or unreadable input.")
    ap.add_argument("--gbif-cache-dir", type=Path, default=None,
                    help="Observation-only (--basis human_machine) gbif_query.py response cache. "
                         "When given, every site's GBIF layer is replayed from it with networking "
                         "disabled (a cache miss is an error, exit 2) and the sites' "
                         "gbif_legacy_table column is ignored.")
    ap.add_argument("--flyguide-dir", type=Path, default=None,
                    help="FlyGuide directory holding gbif_query.py (default: FLYGUIDE_DIR or "
                         "~/software/TackleBox/FlyGuide). Only used with --gbif-cache-dir.")
    ap.add_argument("--coarse-coord-uncertainty-km", type=float, default=100.0,
                    help="Coordinate uncertainty given to PBDB records located by political unit.")
    ap.add_argument("--implausible-weight", type=float, default=0.50,
                    help="Weight of implausible_fossil_range(_genus) rows (default 0.50).")
    ap.add_argument("--gbif-palaeo-conflict", choices=("neutral", "support"), default="neutral",
                    help="Far-fossil verdict vs GBIF observations in the native/nearby windows: "
                         "'neutral' (default; neutral_gbif_palaeo_conflict row, weight 1.0) or "
                         "'support' (>= 3 observations replace the verdict, earlier behaviour).")
    ap.add_argument("--gbif-min-observations", type=int, default=3, dest="gbif_support_min_occurrences",
                    help="Observations a GBIF species needs inside the native/nearby window to be "
                         "supported there (default 3; fewer -> next qualifying tier or a neutral row).")
    ap.add_argument("--gbif-min-observations-groups", dest="gbif_support_min_occurrences_groups",
                    default=",".join(f"{g}={n}" for g, n in pg.DEFAULT_GBIF_MIN_OBS_GROUPS),
                    help="Per-group overrides of --gbif-min-observations (fungi, algae, protists, "
                         "microbes; default %(default)s; 'none' = global minimum for all).")
    ap.add_argument("--pollen-distance-factor", type=float, default=2.5,
                    help="Distance multiplier for pollen/spore records when assigning fossil "
                         "support tiers (default 2.5; 1 = off). Blocking and far evidence use "
                         "the true distance.")
    ap.add_argument("--pollen-max-tier", choices=tuple(pg.POLLEN_MAX_TIERS), default="nearby",
                    help="Best fossil support tier pollen/spore evidence alone can give "
                         "(default nearby; 'native' = no ceiling).")
    ap.add_argument("--never-implausible", type=Path, default=None,
                    help="Exemption list replacing the bundled never_implausible.tsv.")
    ap.add_argument("--no-never-implausible", action="store_true",
                    help="Switch the never-implausible exemptions off.")
    ap.add_argument("--captive-prone", type=Path, default=None,
                    help="Captive/cultivated-prone list replacing the bundled captive_prone.tsv.")
    ap.add_argument("--no-captive-prone", action="store_true",
                    help="Switch the captive/cultivated-prone cap off.")
    ap.add_argument("--plausible-taxa", type=Path, default=None,
                    help="Researcher a-priori knowledge TSV (name, plausible_from_ka_BP) replacing "
                         "the bundled, empty plausible_taxa.tsv: listed taxa (and descendants) get "
                         "full GBIF support and no verdict, optionally only in samples no older "
                         "than plausible_from_ka_BP. Default: domesticates/crops/humans get no "
                         "support from modern GBIF records (neutral_never_implausible).")
    ap.add_argument("--plausible-taxon", action="append", default=[], metavar="NAME[:KA]",
                    help="One taxon to declare plausible (repeatable), e.g. 'Zea mays:0.5'.")
    ap.add_argument("--nearby-weight", type=float, default=0.875,
                    help="Weight of nearby-tier support rows (default 0.875; the v1 final run "
                         "uses 1.0).")
    ap.add_argument("--broad-weight", type=float, default=0.55,
                    help="Weight of broad-tier rows (default 0.55; the v1 final run uses 1.0).")
    ap.add_argument("--verbose", "-v", action="store_true")
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO if args.verbose else logging.WARNING,
                        format="%(asctime)s %(levelname)s %(message)s")
    try:
        return _run(args)
    except OfflineInputError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


def _targets(args: argparse.Namespace, sites: List[Dict[str, str]]) -> List[Path]:
    run_dir = args.run_dir or args.out_dir
    out = [run_dir / "raw_inputs_manifest.tsv", run_dir / "unresolved_names.tsv",
           run_dir / "build_provenance.json"]
    for s in sites:
        d = args.out_dir / s["batch"]
        out += [d / "regional_taxa.tsv", d / "regional_taxa.provenance.json",
                d / "regional_taxa.coverage_density.tsv"]
    return out


def _run(args: argparse.Namespace) -> int:
    strict = args.palaeo_offline
    sites = load_sites(args.sites)
    existing = [p for p in _targets(args, sites) if p.exists()]
    if existing:
        print("ERROR: refusing to overwrite existing outputs:\n  " + "\n  ".join(map(str, existing)),
              file=sys.stderr)
        return 3
    for p in (args.nodes, args.names):
        if not p.is_file():
            raise OfflineInputError(f"taxonomy file not found: {p}")
    db_path = None
    if not args.no_builtin_db:
        db_path = args.builtin_db or (Path(pg.__file__).resolve().parent / "data" / "palaeo_db"
                                      / "builtin_palaeo.sqlite")
        if not db_path.is_file():
            raise OfflineInputError(f"bundled palaeo DB not found: {db_path}")
    if args.gbif_cache_dir is not None and not args.gbif_cache_dir.is_dir():
        raise OfflineInputError(f"GBIF cache directory not found: {args.gbif_cache_dir}")
    for s in sites:
        lt = s.get("gbif_legacy_table")
        if args.gbif_cache_dir is not None:
            continue  # legacy tables are never read when the GBIF cache is given
        if lt and not Path(lt).is_file():
            if strict:
                raise OfflineInputError(f"legacy GBIF table not found for {s['batch']}: {lt}")
            log.warning("legacy GBIF table not found for %s: %s", s["batch"], lt)

    t0 = time.time()
    tax = Taxonomy.from_ncbi(args.nodes, args.names)
    index = pg.NameIndex.from_names_dmp(tax, args.names)
    log.info("taxonomy loaded (%d taxa) in %.0f s", len(tax.taxa), time.time() - t0)

    aliases = pg.load_aliases(pg.default_alias_path())
    resolver = pg.NameResolver(index, aliases)
    pool = pg.EvidencePool(resolver)
    if db_path is not None:
        for rec in pg.builtin_raw_records(db_path):
            pool.add(rec)

    pbdb_files = list_raw_files(args.pbdb_cache, None, strict) if args.pbdb_cache and not args.raw_manifest else []
    neo_files = list_raw_files(args.neotoma_cache, None, strict) if args.neotoma_cache and not args.raw_manifest else []
    if args.raw_manifest:
        listed = list_raw_files([], args.raw_manifest, strict)
        pbdb_files = [p for p in listed if p.name.startswith("occs_")]
        neo_files = [p for p in listed if not p.name.startswith("occs_")]
    stats: Dict[str, int] = {k: 0 for k in ("pbdb_files", "pbdb_records", "pbdb_duplicates",
                                             "neotoma_files", "neotoma_records", "neotoma_duplicates",
                                             "neotoma_local_records", "neotoma_pollen_records")}
    for rec in read_pbdb_files(pbdb_files, strict, args.coarse_coord_uncertainty_km, stats):
        pool.add(rec)
    for rec in read_neotoma_files(neo_files, strict, stats):
        pool.add(rec)
    points = pool.points_by_key()
    log.info("evidence pool: %d records in, %d points, %d taxa (%.0f s)",
             pool.n_input, len(pool), len(points), time.time() - t0)

    run_dir = args.run_dir or args.out_dir
    run_dir.mkdir(parents=True, exist_ok=True)
    with open(run_dir / "raw_inputs_manifest.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["path", "size", "sha256"])
        for p in list(pbdb_files) + list(neo_files):
            w.writerow([str(p), p.stat().st_size, sha256_file(p)])

    never_path = args.never_implausible or pg.default_never_implausible_path()
    never = [] if args.no_never_implausible else pg.load_name_list(never_path)
    never_classes = {} if args.no_never_implausible else pg.load_never_classes(never_path)
    captive_path = args.captive_prone or pg.default_captive_prone_path()
    captive = [] if args.no_captive_prone else sorted(pg.load_captive_prone(captive_path))
    clades = pg.load_clade_reasons(pg.default_no_verdict_clades_path())
    params = pg.GeoParams(implausible_weight=args.implausible_weight,
                          gbif_conflict_policy=args.gbif_palaeo_conflict,
                          gbif_support_min_occurrences=args.gbif_support_min_occurrences,
                          gbif_support_min_occurrences_groups=pg.parse_group_minimums(
                              args.gbif_support_min_occurrences_groups),
                          pollen_distance_factor=args.pollen_distance_factor,
                          pollen_max_tier=args.pollen_max_tier,
                          nearby_weight=args.nearby_weight, broad_weight=args.broad_weight)
    plausible_path = args.plausible_taxa or pg.default_plausible_taxa_path()
    plausible = pg.load_plausible_taxa(plausible_path)
    for spec in args.plausible_taxon:
        pname, pfrom = pg.parse_plausible_spec(spec)
        if pname:
            plausible[pname] = pfrom
    common = {
        "plausible_taxa": {n: v for n, v in sorted(plausible.items())},
        "plausible_taxa_sha256": pg.file_sha256(plausible_path),
        "never_implausible_classes": dict(sorted(never_classes.items())),
        "tool": "tools/build_frozen_plausibility.py",
        "builtin_db": pg.builtin_db_identity(db_path) if db_path else "",
        "aliases_sha256": pg.file_sha256(pg.default_alias_path()),
        "never_implausible": not args.no_never_implausible,
        "never_implausible_sha256": "" if args.no_never_implausible else pg.file_sha256(never_path),
        "captive_prone": captive,
        "captive_prone_sha256": "" if args.no_captive_prone else pg.file_sha256(captive_path),
        "no_verdict_clades_sha256": pg.file_sha256(pg.default_no_verdict_clades_path()),
        "taxonomy": {"nodes": str(args.nodes), "names": str(args.names),
                     "names_sha256": pg.file_sha256(args.names)},
        "raw_manifest_sha256": pg.file_sha256(run_dir / "raw_inputs_manifest.tsv"),
        "gated_sources": [NEOTOMA_RAW_PREFIX],
        "gbif_cache_dir": str(args.gbif_cache_dir) if args.gbif_cache_dir else "",
        "gbif_basis": "human_machine" if args.gbif_cache_dir else "legacy_table",
        "coarse_coord_uncertainty_km": args.coarse_coord_uncertainty_km,
        "pool": {"records_in": pool.n_input, "records_dropped": pool.n_dropped, "points": len(pool),
                 "taxa": len(points), "records_by_source": dict(sorted(pool.source_counts.items())),
                 **stats},
    }

    for s in sites:
        batch = s["batch"]
        site, native_bbox, period_label, radius = site_geometry(s)
        groups = [g.strip() for g in (s.get("taxa") or "animals,plants").split(",") if g.strip()]
        ctx = pg.TaxonContext(index=index, never_implausible=never, clade_reasons=clades,
                              groups_filter=groups, plausible_taxa=plausible,
                              never_classes=never_classes, captive_prone=captive)
        density: Dict[str, Dict[str, float]] = {}
        if args.gbif_cache_dir is not None:
            legacy = None
            gbif_rows, density, labels, gcfg = cached_gbif_layer(s, args.gbif_cache_dir, args.flyguide_dir)
            gbif_info = {"source": "gbif_query.py response cache (offline replay)",
                         "cache_dir": str(args.gbif_cache_dir), "basis": "human_machine",
                         "basis_of_record": list(pg.GBIF_OBSERVATION_BASIS),
                         "query_bbox": list(gcfg.bbox), "taxa_groups": list(gcfg.taxa_groups),
                         # Cache keys depend on the taxon keys gbif_query.py sends, so the
                         # script version is part of what makes a replay reproducible.
                         "gbif_query_sha256": pg.file_sha256(
                             Path(plaus._find_flyguide_dir(gcfg) or ".") / "gbif_query.py"),
                         "rows": len(gbif_rows), "override_allowed": True}
            observation_only = True
        else:
            legacy = Path(s["gbif_legacy_table"]) if s.get("gbif_legacy_table") else None
            gbif_rows = legacy_gbif_rows(legacy) if legacy and legacy.is_file() else []
            labels = ["legacy_gbif_native", "legacy_gbif_nearby", "legacy_gbif_broad"]
            gbif_info = {"source": str(legacy) if legacy else "", "basis": "legacy (may include specimens)",
                         "rows": len(gbif_rows), "override_allowed": False}
            observation_only = False
        gbif_loaded = bool(gbif_rows)
        gbif_info["layer_loaded"] = gbif_loaded
        palaeo = pg.classify_pool(points, pool.taxa, site, params, ctx,
                                  gated_source_prefixes=(NEOTOMA_RAW_PREFIX,),
                                  gbif_layer_loaded=gbif_loaded)
        gbif = pg.gbif_entries_from_rows(gbif_rows, resolver, tuple(labels))
        merge_diag: Dict[str, Any] = {}
        rows = pg.merge_tables(palaeo, gbif, params, gbif_basis_observation_only=observation_only,
                               period_label=period_label, diagnostics=merge_diag,
                               taxon_class=ctx.merge_classifier(site.age_years))
        out = args.out_dir / batch
        out.mkdir(parents=True, exist_ok=True)
        pg.write_table(out / "regional_taxa.tsv", rows)
        if density:
            for g, info in sorted(palaeo.coverage.items()):
                density[f"palaeo_{g}"] = {"n_species": float(info.get("n_taxa", 0)),
                                          "total_occurrence_count": float(info.get("cells", 0))}
            with open(out / "regional_taxa.coverage_density.tsv", "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh, delimiter="\t", lineterminator="\n")
                w.writerow(["taxa_group", "n_species", "total_occurrence_count"])
                for g in sorted(density):
                    w.writerow([g, density[g]["n_species"], density[g]["total_occurrence_count"]])
        elif legacy is not None:
            legacy_density = legacy.with_name(legacy.stem + ".coverage_density.tsv")
            if legacy_density.is_file():
                with open(legacy_density, newline="", encoding="utf-8") as fh:
                    dens_rows = [r for r in csv.DictReader(fh, delimiter="\t")
                                 if not (r.get("taxa_group") or "").startswith("palaeo_")]
                for g, info in sorted(palaeo.coverage.items()):
                    dens_rows.append({"taxa_group": f"palaeo_{g}", "n_species": float(info.get("n_taxa", 0)),
                                      "total_occurrence_count": float(info.get("cells", 0))})
                with open(out / "regional_taxa.coverage_density.tsv", "w", newline="", encoding="utf-8") as fh:
                    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
                    w.writerow(["taxa_group", "n_species", "total_occurrence_count"])
                    for r in dens_rows:
                        w.writerow([r["taxa_group"], r["n_species"], r["total_occurrence_count"]])
        extra = dict(common)
        extra.update({
            "batch": batch, "taxa_groups": groups, "native_bbox": list(native_bbox),
            "radius_km_input": radius, "unknown_taxa_groups": ctx.unknown_groups,
            "gbif_layer": gbif_info,
            "gbif_merge": merge_diag,
            "never_implausible_unmatched": ctx.unmatched_exemptions,
            "plausible_taxa_unmatched": ctx.unmatched_plausible,
            "captive_prone_unmatched": ctx.unmatched_captive,
        })
        pg.write_provenance(out / "regional_taxa.provenance.json",
                            pg.provenance_dict(site=site, params=params, palaeo=palaeo, rows=rows, extra=extra))
        log.info("%s: %d rows written", batch, len(rows))

    pg.write_unresolved(run_dir / "unresolved_names.tsv", resolver)
    with open(run_dir / "build_provenance.json", "w", encoding="utf-8") as fh:
        json.dump({**common, "sites": sites, "params": json.loads(params.fingerprint())}, fh,
                  indent=2, sort_keys=True)
        fh.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
