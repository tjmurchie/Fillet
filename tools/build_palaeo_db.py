#!/usr/bin/env python3
"""Build the bundled offline Quaternary palaeo-database (Phase B of
~/.claude/plans/built-in-palaeo-database.md) from confirmed Tier-1 sources.

Requires the ``palaeo-build`` extra (``pip install -e .[palaeo-build]``): shapely for
country-polygon geocoding, tifffile+imagecodecs for reading PHYLACINE's LZW-compressed
GeoTIFF range rasters. None of these are needed at Fillet runtime -- only to (re)build the
bundled SQLite file this script produces.

Thin CLI wrapper (2026-09-21): the actual per-source extraction logic
(``extract_<source>()``) now lives in :mod:`fillet.palaeo_sources`, so it's importable
from the packaged ``fillet build-palaeo-db`` CLI command
(:func:`fillet.palaeo_dbfetch.build_palaeo_db`) as well as from here -- ``tools/`` is a
dev-only directory (not part of pyproject.toml's package/package-data lists), so code
that needs to work for a plain pip install can't live here. This script's own per-source,
one-shot CLI usage below is otherwise unchanged; see ``fillet build-palaeo-db --help`` for
the packaged, all-6-sources-at-once, auto-downloading equivalent.

Currently implemented sources -- see :mod:`fillet.palaeo_sources`'s own module docstring
for the full per-source detail (auth requirements, licenses, what's NOT yet implemented
and why): phylacine, pbdb, fossahul, neotoma, packrat, mega14c.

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
import sys
from pathlib import Path

# Allow running from a source checkout without an editable install.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from fillet.palaeo_db import write_builtin_palaeo_db  # noqa: E402
from fillet.palaeo_sources import (  # noqa: E402
    extract_fossahul,
    extract_mega14c,
    extract_neotoma,
    extract_packrat_midden,
    extract_pbdb,
    extract_phylacine,
)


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
