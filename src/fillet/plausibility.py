"""Ecological plausibility integration for Fillet.

Queries FlyGuide (GBIF live + palaeo sources) to build a taxon plausibility TSV
compatible with Fillet's ``--regional-taxa`` / ``read_regional_taxa()`` system.

The generated TSV assigns plausibility weights per taxon:
  - Known present (GBIF extant observation or fossil record in region+period): 1.25
  - Not in the GBIF/palaeo lists: omitted → relic_lca returns 1.0 (neutral) by default

``eco_support`` in TaxonSummary is True when the taxon (or an ancestor) appears in
the regional_taxa dict, so GUI/CLI can flag unconfirmed taxa with a ``?`` badge.

Geographic scope is automatically expanded based on sample age:
  Holocene  (<12 ka)   → 1× bbox
  Pleistocene (12–2600 ka) → 2× bbox
  Pliocene  (2.6–5.3 Ma)  → 3× bbox
  Cenozoic  (>5.3 Ma)     → 5× bbox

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

    ``bbox`` is (min_lon, min_lat, max_lon, max_lat).  The result is clamped to
    ±180° longitude and ±90° latitude.
    """
    min_lon, min_lat, max_lon, max_lat = bbox
    cx = (min_lon + max_lon) / 2.0
    cy = (min_lat + max_lat) / 2.0
    half_lon = (max_lon - min_lon) / 2.0 * scale
    half_lat = (max_lat - min_lat) / 2.0 * scale
    new_min_lon = max(-180.0, cx - half_lon)
    new_max_lon = min(180.0, cx + half_lon)
    new_min_lat = max(-90.0, cy - half_lat)
    new_max_lat = min(90.0, cy + half_lat)
    return (new_min_lon, new_min_lat, new_max_lon, new_max_lat)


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
        Weight assigned to taxa confirmed in GBIF or palaeo data.  Default 1.25
        (modest positive prior).  Applies via ``--regional-prior-weight``.
    default_weight:
        Weight for taxa NOT found in GBIF or palaeo data but explicitly listed
        in an implausible category.  Not currently used (unlisted taxa return 1.0
        from relic_lca), but reserved for future implausible-list support.
    """
    bbox: Tuple[float, float, float, float] = (-180.0, -90.0, 180.0, 90.0)
    age_years: float = 0.0
    taxa_groups: List[str] = field(default_factory=lambda: ["animals", "plants"])
    flyguide_dir: Optional[str] = None
    include_palaeo: bool = True
    include_gbif: bool = True
    cache_dir: Optional[str] = None
    plausible_weight: float = 1.25
    default_weight: float = 1.0


# ---------------------------------------------------------------------------
# FlyGuide subprocess calls
# ---------------------------------------------------------------------------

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


def _run_gbif_query(
    fg_dir: Path,
    taxon: str,
    bbox: Tuple[float, float, float, float],
    out_csv: Path,
    cache_dir: Optional[str],
) -> bool:
    """Call gbif_query.py; return True on success."""
    gbif_taxon = _GBIF_GROUP_ALIASES.get(taxon.lower(), taxon)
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
    """Call flyguide_palaeo_sources.py; return True on success."""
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
        if result.returncode != 0:
            log.warning("flyguide_palaeo_sources.py exited %d: %s",
                        result.returncode, result.stderr[:500])
            return False
        return True
    except subprocess.TimeoutExpired:
        log.warning("flyguide_palaeo_sources.py timed out")
        return False
    except Exception as exc:
        log.warning("flyguide_palaeo_sources.py failed: %s", exc)
        return False


# ---------------------------------------------------------------------------
# CSV parsing
# ---------------------------------------------------------------------------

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
                taxa[genus] = dict(row)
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

    Returns a ``{scientific_name: weight}`` dict (also written to *output_path*
    as a TSV compatible with ``read_regional_taxa()``).

    If FlyGuide is not available or network queries fail, writes an empty TSV
    and returns an empty dict (non-fatal; warning is logged).
    """
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    scale, period, period_label = _age_params(cfg.age_years)
    expanded_bbox = expand_bbox(cfg.bbox, scale)
    region_name = _bbox_to_region_name(expanded_bbox)

    if verbose:
        log.info(
            "Plausibility: age=%.0f yr, scale=%.1f×, period=%s, region=%s, "
            "bbox=(%.1f,%.1f)→(%.1f,%.1f)",
            cfg.age_years, scale, period, region_name,
            expanded_bbox[0], expanded_bbox[1], expanded_bbox[2], expanded_bbox[3],
        )

    fg_dir = _find_flyguide_dir(cfg)
    if fg_dir is None:
        log.warning(
            "FlyGuide not found — set FLYGUIDE_DIR or pass flyguide_dir=. "
            "Writing empty plausibility TSV."
        )
        _write_tsv(output_path, {})
        return {}

    cache_dir = cfg.cache_dir or str(Path.home() / ".cache" / "fillet" / "plausibility")
    Path(cache_dir).mkdir(parents=True, exist_ok=True)

    taxa_groups = cfg.taxa_groups or ["animals", "plants"]
    all_taxa: Dict[str, Dict[str, str]] = {}

    with tempfile.TemporaryDirectory(prefix="fillet_plaus_") as tmpdir:
        tmp = Path(tmpdir)

        # GBIF queries
        if cfg.include_gbif:
            for group in taxa_groups:
                out_csv = tmp / f"gbif_{group}.csv"
                ok = _run_gbif_query(fg_dir, group, expanded_bbox, out_csv, cache_dir)
                if ok:
                    rows = _load_gbif_csv(out_csv)
                    for name, row in rows.items():
                        row["plausibility_source"] = "gbif"
                        row["plausibility_category"] = "extant_in_region"
                        all_taxa.setdefault(name, row)

        # Palaeo queries (if sample has meaningful age)
        if cfg.include_palaeo and cfg.age_years > 500:
            for group in taxa_groups:
                palaeo_group = _to_palaeo_group(group)
                if palaeo_group is None:
                    continue
                prefix = tmp / f"palaeo_{group}_{period}"
                ok = _run_palaeo_query(fg_dir, region_name, period, palaeo_group, prefix, cache_dir)
                if ok:
                    # flyguide_palaeo_sources writes <prefix>_merged.csv
                    merged = Path(f"{prefix}_merged.csv")
                    if not merged.exists():
                        # Try alternative naming
                        candidates = list(tmp.glob(f"palaeo_{group}_{period}*.csv"))
                        merged = candidates[0] if candidates else merged
                    rows = _load_gbif_csv(merged)
                    for name, row in rows.items():
                        row["plausibility_source"] = "palaeo"
                        row["plausibility_category"] = f"fossil_{period}"
                        all_taxa.setdefault(name, row)

    weights = {name: cfg.plausible_weight for name in all_taxa}
    _write_tsv(output_path, all_taxa, cfg.plausible_weight, period_label, region_name)

    log.info(
        "Plausibility: %d taxa confirmed from GBIF/palaeo → %s",
        len(weights), output_path,
    )
    return weights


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
                region_name,
                period_label,
            ])
