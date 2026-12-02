"""The Map step's view of the sample sheet and of the saved plausibility region (no Qt).

* :func:`samples` lists the libraries the run would load with their coordinates (the map's dots); the key of a dot is the
  sheet row number as text, so two libraries that share a sample id still get separate dots.
* :func:`set_coordinates` writes latitude/longitude cells (adding the columns when the sheet has none).
* The region lives in the wizard's own memory table (``state.wizard_ui``; ``fillet run`` ignores it) and, when it is used,
  is written next to the launch script as ``<name>.plausibility_region.json`` and handed to ``fillet batch
  --plausibility-region``. :func:`prestep_jobs` lists the plausibility tables the optional launch pre-step builds first.
"""
from __future__ import annotations

import os
from typing import Any, Dict, List, NamedTuple, Optional, Sequence, Tuple

from . import regionmodel as rm
from . import sheetedit, sheetops

UI_REGION = "map_region"            # the saved Region as a dict
UI_USE_REGION = "map_region_use"    # False: keep the region saved but do not use it (default True)
UI_PRESTEP = "map_prestep"          # False: no automatic plausibility pre-step in the launch script (default True)
REGION_OPTION = "plausibility-region"
COORD_DIGITS = 5


class MapSample(NamedTuple):
    row: int                        # sheet row index
    label: str                      # sample id, else library id
    lat: Optional[float]
    lon: Optional[float]
    age_years: Optional[float]
    problems: Tuple[str, ...]

    @property
    def key(self) -> str:
        return str(self.row)

    @property
    def located(self) -> bool:
        return self.lat is not None and self.lon is not None


def samples(sheet: Any) -> List[MapSample]:
    """Every library of *sheet* that the run would load (with or without coordinates), in sheet order."""
    if sheet is None or not getattr(sheet, "columns", None):
        return []
    rows = sheetops.loaded_row_map(sheet)
    points = sheetedit.site_points(sheet, include_without_coordinates=True)
    return [MapSample(r, p.sample or "row %d" % (r + 1), p.lat, p.lon, p.age_years, p.problems) for r, p in zip(rows, points)]


def coord_text(value: float) -> str:
    return ("%.*f" % (COORD_DIGITS, float(value))).rstrip("0").rstrip(".") or "0"


def set_coordinates(sheet: Any, assignments: Dict[int, Optional[Tuple[float, float]]]) -> int:
    """Write ``{row: (lat, lon)}`` into the latitude/longitude cells (``None`` empties both). Returns the cells changed.

    Raises ValueError for a coordinate outside -90..90 / -180..180."""
    changed = 0
    for row, pair in assignments.items():
        if pair is not None:
            lat, lon = float(pair[0]), float(pair[1])
            if not (-90.0 <= lat <= 90.0 and -180.0 <= lon <= 180.0):
                raise ValueError("coordinates %g, %g are outside -90..90 and -180..180" % (lat, lon))
    lat_col = sheetops.ensure_column(sheet, "latitude")
    lon_col = sheetops.ensure_column(sheet, "longitude")
    for row, pair in assignments.items():
        if not 0 <= row < len(sheet.rows):
            continue
        lat_t, lon_t = ("", "") if pair is None else (coord_text(pair[0]), coord_text(pair[1]))
        changed += int(sheetops.set_cell(sheet, row, lat_col, lat_t))
        changed += int(sheetops.set_cell(sheet, row, lon_col, lon_t))
    return changed


def sheet_has_coordinate_columns(sheet: Any) -> bool:
    return (sheet is not None and sheetops.column_index(sheet, "latitude") is not None
            and sheetops.column_index(sheet, "longitude") is not None)


# --------------------------------------------------------------------------------------------- state

def saved_region(state: Any) -> Optional[rm.Region]:
    raw = state.wizard_ui.get(UI_REGION) if state is not None else None
    if not isinstance(raw, dict):
        return None
    try:
        region = rm.Region.from_dict(raw)
    except (TypeError, ValueError, KeyError):
        return None
    region.source = rm.SOURCE_MANUAL
    return region


def save_region(state: Any, region: Optional[rm.Region]) -> None:
    if region is None:
        state.wizard_ui.pop(UI_REGION, None)
    else:
        region.source = rm.SOURCE_MANUAL
        state.wizard_ui[UI_REGION] = region.to_dict()


def region_in_use(state: Any) -> Optional[rm.Region]:
    """The region the run uses: saved, usable and not switched off (None otherwise)."""
    if state is None or getattr(state, "workflow", "batch") != "batch":
        return None
    if not state.wizard_ui.get(UI_USE_REGION, True):
        return None
    return rm.region_for_run(saved_region(state))


def attach_check_points(state: Any, region: rm.Region, columns: Sequence[str], rows: Sequence[Sequence[str]]) -> int:
    """Give *region* (and the saved copy in *state*, so the pre-step and the run see the same shape) the sample sites the
    GBIF polygon must keep. Returns the number of sites."""
    from .emit import Sheet
    sheet = Sheet(columns=list(columns), rows=[list(r) for r in rows])
    points = [(float(s.lat), float(s.lon)) for s in samples(sheet) if s.located]
    region.check_points = points
    if isinstance(state.wizard_ui.get(UI_REGION), dict):
        state.wizard_ui[UI_REGION] = region.to_dict()
    return len(points)


def prestep_wanted(state: Any) -> bool:
    return region_in_use(state) is not None and bool(state.wizard_ui.get(UI_PRESTEP, True))


def region_file_name(run_name: str) -> str:
    return "%s.plausibility_region.json" % run_name


def region_file_text(region: rm.Region) -> str:
    return rm.dumps_regions([region]) + "\n"


def prestep_jobs(state: Any, columns: Sequence[str], rows: Sequence[Sequence[str]]) -> List[Any]:
    """Plausibility tables to build before the run: one per distinct sample age (the region is shared by every sample).

    Each job is a ``plausmodel.PrefetchJob`` whose settings carry the region and the GBIF basis."""
    from . import plausmodel
    jobs = plausmodel.prefetch_jobs(columns, rows, state)
    seen: set = set()
    out: List[Any] = []
    for job in jobs:
        key = (job.kwargs.get("age_years"), tuple(job.kwargs.get("taxa_groups") or ()))
        if key in seen:
            continue
        seen.add(key)
        out.append(job)
    return out


def default_jobs_name(run_name: str) -> str:
    return "%s.plausibility_prestep.json" % run_name


def join_folder(folder: str, name: str) -> str:
    return os.path.join(folder, name)
