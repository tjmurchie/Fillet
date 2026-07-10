"""Bundled paleoclimate reference records for Fillet stratigraphic plots.

Provides loaders for four bundled records:
  - LR04 benthic δ¹⁸O stack (Lisiecki & Raymo 2005)
  - MIS stage boundaries (based on LR04 ages)
  - GISP2 B-core annual accumulation / layer thickness (Meese et al. 1997)
  - GISP2 D-core depth–age model (Meese et al. 1997)

Also provides support for pre-calibrated radiocarbon date overlays.

All age values are returned as cal BP (years before present, 1950 = 0).
LR04 source ages are in ka and are multiplied by 1000 on load.
MIS boundary ages are in ka and are multiplied by 1000 on load.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional

import numpy as np

_DATA_DIR = Path(__file__).parent / "data" / "reference"


# ── Data containers ───────────────────────────────────────────────────────────

@dataclass
class ClimateSeries:
    """A single climate proxy time series."""
    key: str                    # e.g. "lr04", "gisp2_b"
    label: str                  # display name
    ages_BP: "np.ndarray"       # cal BP (ascending or descending — callers should sort)
    values: "np.ndarray"        # proxy values
    units: str                  # y-axis label
    color: str = "#1565C0"
    linestyle: str = "-"

    def subset(self, min_age: float, max_age: float, pad: float = 0.1) -> "ClimateSeries":
        """Return a copy filtered to [min_age - pad*(range), max_age + pad*(range)]."""
        rng = max(max_age - min_age, 1.0)
        lo = min_age - pad * rng
        hi = max_age + pad * rng
        mask = (self.ages_BP >= lo) & (self.ages_BP <= hi)
        return ClimateSeries(
            key=self.key,
            label=self.label,
            ages_BP=self.ages_BP[mask],
            values=self.values[mask],
            units=self.units,
            color=self.color,
            linestyle=self.linestyle,
        )


@dataclass
class MISBoundary:
    """A single MIS stage boundary."""
    label: str       # e.g. "1/2", "2/3", "5.5(peak)"
    age_BP: float    # cal BP


@dataclass
class RadiocarbonDate:
    """A single pre-calibrated radiocarbon date with depth anchor.

    All ages are cal BP. lo/hi values are the lower and upper bounds of the
    68% and 95% highest posterior density (HPD) intervals respectively.
    """
    name: str
    depth_cm: Optional[float]   # sample depth (used to position on y-axis)
    median_BP: float            # median of the calibrated distribution
    lo68: float                 # 68% HPD lower bound (cal BP)
    hi68: float                 # 68% HPD upper bound (cal BP)
    lo95: float                 # 95% HPD lower bound (cal BP)
    hi95: float                 # 95% HPD upper bound (cal BP)


# ── Loaders ───────────────────────────────────────────────────────────────────

def load_lr04() -> ClimateSeries:
    """LR04 benthic δ¹⁸O stack, Lisiecki & Raymo (2005).

    Source columns: Time(ka), Benthic d18O (per mil), Standard error.
    Ages converted from ka to cal BP (×1000).
    """
    path = _DATA_DIR / "lr04_benthic_d18O.txt"
    ages: list[float] = []
    vals: list[float] = []
    with path.open(encoding="utf-8") as fh:
        past_header = False
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            # First non-comment, non-empty line is the citation paragraph or header
            if not past_header:
                # Skip until we see a numeric first column
                parts = line.split("\t")
                try:
                    float(parts[0])
                    past_header = True
                except (ValueError, IndexError):
                    continue
            else:
                parts = line.split("\t")

            if not past_header:
                continue
            if len(parts) < 2:
                continue
            try:
                age_ka = float(parts[0])
                d18o = float(parts[1])
                ages.append(age_ka * 1000.0)    # ka → cal BP
                vals.append(d18o)
            except (ValueError, IndexError):
                continue

    return ClimateSeries(
        key="lr04",
        label="LR04 benthic δ¹⁸O",
        ages_BP=np.array(ages),
        values=np.array(vals),
        units="δ¹⁸O (‰)",
        color="#1565C0",
    )


def load_mis_boundaries() -> List[MISBoundary]:
    """MIS stage boundaries from the LR04 stack (Lisiecki & Raymo 2005).

    Source has a two-line header then tab-separated MIS-label and Age(ka).
    Ages converted from ka to cal BP (×1000).
    """
    path = _DATA_DIR / "mis_boundaries.txt"
    boundaries: list[MISBoundary] = []
    header_lines_skipped = 0
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            # Skip the two-line header ("MIS\t\tLR04" and "Boundary\tAge(ka)")
            if header_lines_skipped < 2:
                # If either field is not numeric, it's a header line
                parts = [p.strip() for p in line.split("\t") if p.strip()]
                try:
                    float(parts[-1])   # age field should be numeric
                except (ValueError, IndexError):
                    header_lines_skipped += 1
                    continue
            parts = [p.strip() for p in line.split("\t") if p.strip()]
            if len(parts) < 2:
                continue
            try:
                label = parts[0]
                age_ka = float(parts[-1])
                boundaries.append(MISBoundary(label=label, age_BP=age_ka * 1000.0))
            except (ValueError, IndexError):
                continue
    return boundaries


def load_gisp2_b() -> ClimateSeries:
    """GISP2 B-core annual layer thickness (accumulation proxy), Meese et al. (1997).

    Source columns: age_CE, age_calBP, depth_m, thick_m, comments.
    Covers ~700 cal BP (recent Holocene). Units: m/yr annual layer thickness.
    """
    path = _DATA_DIR / "gisp2_b_accumulation.txt"
    ages: list[float] = []
    vals: list[float] = []
    with path.open(encoding="utf-8") as fh:
        header_seen = False
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if not header_seen:
                # First non-comment line is the header
                header_seen = True
                continue
            parts = line.split("\t")
            if len(parts) < 4:
                continue
            try:
                age_bp = float(parts[1])   # age_calBP
                thick = float(parts[3])    # thick_m
                ages.append(age_bp)
                vals.append(thick)
            except (ValueError, IndexError):
                continue

    ages_arr = np.array(ages)
    vals_arr = np.array(vals)
    # Sort by ascending age
    order = np.argsort(ages_arr)
    return ClimateSeries(
        key="gisp2_b",
        label="GISP2 B-core accumulation",
        ages_BP=ages_arr[order],
        values=vals_arr[order],
        units="Layer thickness (m/yr)",
        color="#2E7D32",
    )


def load_gisp2_d() -> ClimateSeries:
    """GISP2 D-core depth–age model, Meese et al. (1997).

    Source columns: depth_m, age_calBP.
    Covers 0–163 ka. The plotted value is ice depth (m) — useful as a reference
    axis for researchers aligning sediment ages with GISP2 stratigraphy.
    """
    path = _DATA_DIR / "gisp2_d_age_model.txt"
    ages: list[float] = []
    depths: list[float] = []
    with path.open(encoding="utf-8") as fh:
        header_seen = False
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if not header_seen:
                header_seen = True
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            try:
                depth = float(parts[0])
                age_bp = float(parts[1])
                depths.append(depth)
                ages.append(age_bp)
            except (ValueError, IndexError):
                continue

    ages_arr = np.array(ages)
    depths_arr = np.array(depths)
    order = np.argsort(ages_arr)
    return ClimateSeries(
        key="gisp2_d",
        label="GISP2 D-core depth",
        ages_BP=ages_arr[order],
        values=depths_arr[order],
        units="Ice core depth (m)",
        color="#6A1B9A",
    )


def load_gisp2_d18o() -> ClimateSeries:
    """GISP2 δ¹⁸O oxygen isotope record, Grootes & Stuiver (1997).

    Source columns: depth_top_m, d18O_smow, age_top_calBP.
    Annual-resolution data covering -37 to 1132 cal yr BP.
    Units: per mil SMOW. Covers Medieval Warm Period through Little Ice Age.
    Reference: Grootes & Stuiver (1997) J. Geophys. Res. 102, 26455–26470.
    """
    path = _DATA_DIR / "gisp2_d18o.txt"
    ages: list[float] = []
    vals: list[float] = []
    with path.open(encoding="utf-8") as fh:
        header_seen = False
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if not header_seen:
                header_seen = True
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            try:
                age_bp = float(parts[2])   # age_top_calBP
                d18o = float(parts[1])     # d18O_smow
                ages.append(age_bp)
                vals.append(d18o)
            except (ValueError, IndexError):
                continue

    ages_arr = np.array(ages)
    vals_arr = np.array(vals)
    order = np.argsort(ages_arr)
    return ClimateSeries(
        key="gisp2_d18o",
        label="GISP2 δ¹⁸O (Grootes & Stuiver 1997)",
        ages_BP=ages_arr[order],
        values=vals_arr[order],
        units="δ¹⁸O (‰ SMOW)",
        color="#1565C0",
    )


# ── Convenience bundler ───────────────────────────────────────────────────────

#: All bundled series, keyed by their short identifier.
BUNDLED_SERIES = {
    "lr04": load_lr04,
    "gisp2_b": load_gisp2_b,
    "gisp2_d": load_gisp2_d,
    "gisp2_d18o": load_gisp2_d18o,
}

#: Human-readable descriptions for CLI help / GUI checkboxes.
SERIES_DESCRIPTIONS = {
    "lr04": "LR04 benthic δ¹⁸O stack (Lisiecki & Raymo 2005) — global ice volume proxy, 0–5.3 Ma",
    "gisp2_b": "GISP2 B-core annual accumulation (Meese et al. 1997) — precipitation proxy, ~700 cal BP",
    "gisp2_d": "GISP2 D-core depth–age model (Meese et al. 1997) — ice stratigraphy reference, 0–163 ka",
    "gisp2_d18o": "GISP2 δ¹⁸O (Grootes & Stuiver 1997) — Greenland temperature proxy, -37 to 1132 cal yr BP",
    "mis": "MIS stage boundaries (LR04 ages) — shaded bands on all panels",
}


# ── Radiocarbon date loader ────────────────────────────────────────────────────

def load_14c_dates(path: str | Path) -> List[RadiocarbonDate]:
    """Load pre-calibrated radiocarbon dates from a TSV or CSV file.

    Expected columns (tab- or comma-separated, case-insensitive):
      name, depth_cm, median_BP, lo68, hi68, lo95, hi95

    The ``depth_cm`` column is optional; rows without it will have
    ``depth_cm = None``.  Lines starting with ``#`` are treated as comments.

    Parameters
    ----------
    path : path to the date file.

    Returns
    -------
    List of :class:`RadiocarbonDate` objects, sorted by ascending depth_cm
    (rows without depth are appended at the end).

    Example file::

        # OxCal output — NHB-7 core
        name    depth_cm    median_BP    lo68    hi68    lo95    hi95
        GX-12345    15    1250    1180    1310    1140    1370
        GX-12346    45    3800    3720    3890    3680    3940
    """
    path = Path(path)
    dates: list[RadiocarbonDate] = []

    with path.open(encoding="utf-8", newline="") as fh:
        # Detect delimiter from first non-comment, non-empty line
        delimiter = "\t"
        for ln in fh:
            ln = ln.rstrip("\r\n")
            if ln.startswith("#") or not ln.strip():
                continue
            if "," in ln and "\t" not in ln:
                delimiter = ","
            break
        fh.seek(0)
        reader = csv.DictReader(
            (ln for ln in fh if not ln.startswith("#")),
            delimiter=delimiter,
        )
        # Normalise column names to lowercase with underscores
        if reader.fieldnames is None:
            return []
        reader.fieldnames = [f.strip().lower().replace(" ", "_") for f in reader.fieldnames]

        for row in reader:
            try:
                name = (row.get("name") or "").strip()
                depth_raw = (row.get("depth_cm") or "").strip()
                depth_cm = float(depth_raw) if depth_raw else None
                median_BP = float(row["median_bp"])
                lo68 = float(row["lo68"])
                hi68 = float(row["hi68"])
                lo95 = float(row["lo95"])
                hi95 = float(row["hi95"])
            except (KeyError, ValueError, TypeError):
                # A short/ragged row (e.g. missing a trailing value) makes
                # csv.DictReader fill missing trailing fields with None
                # instead of "" -- float(None) raises TypeError, not
                # ValueError, so it must be caught too or a single malformed
                # row crashes the entire file load instead of just being
                # skipped (confirmed via a direct repro: a row missing only
                # its depth_cm value shifts every later column left by one,
                # leaving the header's last column, hi95, as None).
                continue
            dates.append(RadiocarbonDate(
                name=name, depth_cm=depth_cm,
                median_BP=median_BP,
                lo68=lo68, hi68=hi68,
                lo95=lo95, hi95=hi95,
            ))

    # Sort by ascending depth_cm; rows without depth go last
    dates.sort(key=lambda d: (d.depth_cm is None, d.depth_cm or 0.0))
    return dates
