"""Plausibility page logic of the launch wizard (no Qt): the three modes, coverage of the sheet, and input checks.

Mode is not stored as its own value. It is read from the options: per-sample plausibility on is the per-sample mode;
off with a regional table set is the regional mode; off without a table is "none". A regional mode chosen before a
table is picked is remembered in the wizard's own memory table (``wizard_ui``), which `fillet run` ignores.
"""
from __future__ import annotations

import math
import os
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .state import WizardState

MODE_PER_SAMPLE = "per-sample"
MODE_REGIONAL = "regional"
MODE_NONE = "none"
MODES: Tuple[str, ...] = (MODE_PER_SAMPLE, MODE_REGIONAL, MODE_NONE)
MODE_TITLES: Dict[str, str] = {
    MODE_PER_SAMPLE: "per-sample, from the coordinates and ages in the sheet",
    MODE_REGIONAL: "one regional taxa table for the whole batch",
    MODE_NONE: "none (classification is blind to geography)",
}
PER_SAMPLE_ID = "per-sample-plausibility"
REGIONAL_ID = "regional-taxa"
UI_KEY = "plausibility_mode"

# (option id, label) of the researcher-supplied inputs that are checked when set.
INPUT_FILES: Tuple[Tuple[str, str], ...] = (
    ("plausible-taxa", "Taxa you know are plausible"),
    ("captive-prone", "Captive and cultivated taxa list"),
    ("never-implausible", "Never-implausible taxa list"),
    ("regional-taxa", "Batch-wide regional table"),
    ("fossil-table", "Fossil occurrence table"),
)
INPUT_FILE_IDS: Tuple[str, ...] = tuple(rid for rid, _label in INPUT_FILES)


SITE_UI_KEY = "plausibility_site"
SITE_SETTINGS_VERSION = 1
DEFAULT_MARGIN_DEG = 5.0


def _is_number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def site_settings_of(state: WizardState) -> Dict[str, Any]:
    """The remembered box, margin and age window of the Plausibility page, validated.

    Returns only the keys that are present and valid (``box`` as four numbers, ``margin_deg``, ``use_ages``,
    ``window`` as [youngest, oldest] years); a missing or damaged entry gives ``{}``, so older profiles load unchanged.
    """
    raw = state.wizard_ui.get(SITE_UI_KEY)
    if not isinstance(raw, dict):
        return {}
    out: Dict[str, Any] = {}
    box = raw.get("box")
    if isinstance(box, (list, tuple)) and len(box) == 4 and all(_is_number(v) for v in box):
        west, south, east, north = (float(v) for v in box)
        if -180 <= west <= 180 and -180 <= east <= 180 and -90 <= south < north <= 90 and west != east:
            out["box"] = [west, south, east, north]
    margin = raw.get("margin_deg")
    if _is_number(margin) and 0 <= float(margin) <= 90:
        out["margin_deg"] = float(margin)
    if isinstance(raw.get("use_ages"), bool):
        out["use_ages"] = raw["use_ages"]
    window = raw.get("window")
    if isinstance(window, (list, tuple)) and len(window) == 2 and all(_is_number(v) and math.isfinite(v) for v in window):
        young, old = int(window[0]), int(window[1])
        if 0 <= young <= old:
            out["window"] = [young, old]
    return out


def set_site_settings(state: WizardState, *, box: Optional[Sequence[float]], margin_deg: float, use_ages: bool,
                      window: Optional[Sequence[int]]) -> None:
    """Remember the page's box (only a hand-made one), margin and age window; defaults leave no entry at all."""
    entry: Dict[str, Any] = {}
    if box is not None:
        entry["box"] = [float(v) for v in box]
    if abs(float(margin_deg) - DEFAULT_MARGIN_DEG) > 1e-9:
        entry["margin_deg"] = float(margin_deg)
    if not use_ages:
        entry["use_ages"] = False
        if window is not None:
            entry["window"] = [int(window[0]), int(window[1])]
    if entry:
        entry["version"] = SITE_SETTINGS_VERSION
        state.wizard_ui[SITE_UI_KEY] = entry
    else:
        state.wizard_ui.pop(SITE_UI_KEY, None)


def mode_of(state: WizardState) -> str:
    """Mode shown for *state* (see the module docstring)."""
    if state.get_option(PER_SAMPLE_ID):
        return MODE_PER_SAMPLE
    if state.options.get(REGIONAL_ID):
        return MODE_REGIONAL
    if state.wizard_ui.get(UI_KEY) == MODE_REGIONAL:
        return MODE_REGIONAL
    return MODE_NONE


# TYLER DECISION (W92): the plausibility mode a NEW run opens with. MODE_PER_SAMPLE keeps the command-line default (needs
# FlyGuide + network at run start). Set this one line to MODE_REGIONAL to open new runs on the curated regional table, the
# route the validated runs used (the page then warns until a table is chosen). Profiles that are opened or already saved are
# never touched, and the choice is applied only once per run.
NEW_RUN_DEFAULT_MODE = MODE_PER_SAMPLE
NEW_RUN_DEFAULT_KEY = "plausibility_default_applied"


def apply_new_run_default(state: WizardState) -> bool:
    """Apply NEW_RUN_DEFAULT_MODE to a fresh run once. True when the mode was changed (never with the per-sample default)."""
    if NEW_RUN_DEFAULT_MODE == MODE_PER_SAMPLE or getattr(state, "profile_path", None):
        return False
    if state.wizard_ui.get(NEW_RUN_DEFAULT_KEY) or not state.get_option(PER_SAMPLE_ID):
        return False
    state.wizard_ui[NEW_RUN_DEFAULT_KEY] = True
    apply_mode(state, NEW_RUN_DEFAULT_MODE)
    return True


def regional_table_missing(state: WizardState) -> bool:
    """True when the regional mode is chosen but no table is set: such a run has no plausibility check at all."""
    return mode_of(state) == MODE_REGIONAL and not state.options.get(REGIONAL_ID)


REGIONAL_NO_TABLE_MESSAGE = ("the regional mode is selected but no regional table is chosen, so this run uses no plausibility "
                             "check (the per-sample check is off too)")
REGIONAL_NO_TABLE_FIX = ("choose or build a regional table on the Plausibility page, or switch back to the per-sample mode")


def apply_mode(state: WizardState, mode: str) -> List[str]:
    """Set *mode*. Returns the option ids whose values were removed (only the regional table, when going to "none")."""
    if mode not in MODES:
        raise ValueError("unknown plausibility mode %r" % (mode,))
    removed: List[str] = []
    if mode == MODE_PER_SAMPLE:
        state.set_option(PER_SAMPLE_ID, True)
        state.wizard_ui.pop(UI_KEY, None)
    elif mode == MODE_REGIONAL:
        state.set_option(PER_SAMPLE_ID, False)
        state.wizard_ui[UI_KEY] = MODE_REGIONAL
    else:
        state.set_option(PER_SAMPLE_ID, False)
        if state.options.pop(REGIONAL_ID, None) is not None:
            removed.append(REGIONAL_ID)
        state.wizard_ui.pop(UI_KEY, None)
    return removed


def mode_flags(state: WizardState) -> List[str]:
    """The plausibility flags the mode will put on the command (for tests and the page's preview line)."""
    from .emit import build_invocation
    inv = build_invocation(state)
    argv = [t for group in inv.all_groups() for t in group]
    out = []
    for flag in ("--no-per-sample-plausibility", "--regional-taxa"):
        if flag in argv:
            out.append(flag)
    return out


# ----------------------------------------------------------------------------------------- coverage

@dataclass(frozen=True)
class Coverage:
    libraries: int
    with_coordinates: int
    with_age: int

    @property
    def known(self) -> bool:
        return self.libraries > 0


def _number(text: str) -> Optional[float]:
    try:
        return float(str(text).strip())
    except (TypeError, ValueError):
        return None


def coverage(columns: Sequence[str], sheet_rows: Sequence[Sequence[str]]) -> Coverage:
    """Libraries with coordinates and with an age in a sheet (rows that the run would not load are not counted)."""
    from . import sheetops
    from .emit import Sheet

    sheet = Sheet(columns=list(columns), rows=[list(r) for r in sheet_rows])
    loaded = sheetops.loaded_row_map(sheet)
    coords = ages = 0
    for r in loaded:
        if _number(sheetops.cell(sheet, r, "latitude")) is not None and _number(sheetops.cell(sheet, r, "longitude")) is not None:
            coords += 1
        if _number(sheetops.cell(sheet, r, "age_BP")) is not None:
            ages += 1
    return Coverage(len(loaded), coords, ages)


def coverage_line(cov: Optional[Coverage]) -> str:
    """Plain sentence about the sheet, e.g. "3 of 4 libraries have coordinates; 2 have ages"."""
    if cov is None or not cov.known:
        return "No sheet is loaded yet, so coverage cannot be shown. Fill in the Samples page first."
    return "%d of %d %s %s coordinates; %d %s %s." % (
        cov.with_coordinates, cov.libraries, "library" if cov.libraries == 1 else "libraries",
        "has" if cov.libraries == 1 else "have", cov.with_age, "has" if cov.with_age == 1 else "have",
        "an age" if cov.with_age == 1 else "ages")


def coverage_advice(cov: Optional[Coverage], mode: str) -> str:
    """One sentence of advice about the chosen mode and the sheet ('' when there is nothing to add)."""
    if cov is None or not cov.known:
        return ""
    if mode == MODE_PER_SAMPLE and cov.with_coordinates == 0:
        return "No library has coordinates, so per-sample plausibility has nothing to do. Add coordinates or choose a regional table."
    if mode == MODE_PER_SAMPLE and cov.with_coordinates < cov.libraries:
        return "Libraries without coordinates are classified without the plausibility check."
    if mode == MODE_PER_SAMPLE and cov.with_age < cov.libraries:
        return "Libraries without an age skip the fossil-range layer."
    return ""


# ------------------------------------------------------------------------------------- input checks

@dataclass(frozen=True)
class InputProblem:
    option_id: str
    message: str


def _file_problem(path: str) -> Optional[str]:
    real = os.path.expanduser(path)
    if not os.path.exists(real):
        return "the file does not exist"
    if not os.path.isfile(real):
        return "this is a folder, not a file"
    try:
        with open(real, "rb") as fh:
            head = fh.read(1)
    except OSError as exc:
        return "cannot read the file (%s)" % (exc.strerror or exc)
    if not head:
        return "the file is empty"
    return None


def check_inputs(values: Dict[str, Any]) -> List[InputProblem]:
    """Check every plausibility input that is set in *values* (option id -> path or list). Touches the disk: run it on a worker.

    Each file is checked for existence and readability; the three researcher lists are then parsed with
    ``palaeo_geo.validate_researcher_inputs`` (one call per input so the message is tied to the right row), which
    reports unreadable text and bad entries with line numbers.
    """
    problems: List[InputProblem] = []
    clean: Dict[str, str] = {}
    for rid, _label in INPUT_FILES:
        value = values.get(rid)
        if not value or not isinstance(value, str):
            continue
        err = _file_problem(value)
        if err:
            problems.append(InputProblem(rid, err))
        else:
            clean[rid] = value
    extra = [str(v) for v in (values.get("plausible-taxon") or [])]
    try:
        from fillet import palaeo_geo
    except Exception as exc:                       # noqa: BLE001 - the page must not break on an import problem
        return problems + [InputProblem("", "the plausibility checker could not be loaded: %s" % exc)]
    calls: List[Tuple[str, Dict[str, Any]]] = []
    if "plausible-taxa" in clean:
        calls.append(("plausible-taxa", {"plausible_taxa_path": clean["plausible-taxa"]}))
    if extra:
        calls.append(("plausible-taxon", {"plausible_taxa_extra": extra}))
    if "captive-prone" in clean:
        calls.append(("captive-prone", {"captive_prone_path": clean["captive-prone"]}))
    if "never-implausible" in clean:
        calls.append(("never-implausible", {"never_implausible_path": clean["never-implausible"]}))
    for rid, kwargs in calls:
        try:
            palaeo_geo.validate_researcher_inputs(**kwargs)
        except ValueError as exc:
            problems.append(InputProblem(rid, str(exc)))
        except Exception as exc:                   # noqa: BLE001
            problems.append(InputProblem(rid, "could not be checked: %s: %s" % (type(exc).__name__, exc)))
    return problems


def input_values(state: WizardState) -> Dict[str, Any]:
    """The plausibility inputs currently set in *state* (for :func:`check_inputs`)."""
    out: Dict[str, Any] = {}
    for rid, _label in INPUT_FILES:
        value = state.options.get(rid)
        if value:
            out[rid] = value
    extra = state.options.get("plausible-taxon")
    if extra:
        out["plausible-taxon"] = list(extra)
    return out


# ------------------------------------------------------------------------------- per-sample pre-build

# Keyword arguments of the per-sample table builder (``fillet.plausibility.build_sample_plausibility``), exactly as the
# batch run passes them for one sheet row (``fillet.batch.sample_regional_taxa_override``).
PREFETCH_KWARGS = ("age_years", "precision", "radius_km", "taxa_groups", "cache_dir", "verbose", "never_implausible",
                   "never_implausible_path", "nodes_path", "names_path", "evidence_settings")


@dataclass(frozen=True)
class PrefetchJob:
    """One site of the sheet to pre-build: a label for the progress line and the call's arguments."""

    label: str
    lat: float
    lon: float
    kwargs: Dict[str, Any]


def _path_or_none(value: Any) -> Optional[str]:
    return os.path.expanduser(str(value)) if value not in (None, "", False) else None


def evidence_settings(state: WizardState) -> Dict[str, Any]:
    """The evidence settings a batch run built from *state* hands to the table builder (the command line's own mapping)."""
    import argparse

    from fillet import cli

    def opt(rid: str, fallback: Any = None) -> Any:
        try:
            value = state.get_option(rid)
        except KeyError:
            return fallback
        return fallback if value is None else value

    args = argparse.Namespace(
        gbif_palaeo_conflict=opt("gbif-palaeo-conflict", "neutral"),
        gbif_support_min_occurrences=opt("gbif-min-observations", 3),
        gbif_support_min_occurrences_groups=opt("gbif-min-observations-groups", cli._DEFAULT_MIN_OBS_GROUPS_TEXT),
        pollen_distance_factor=opt("pollen-distance-factor", 2.5),
        pollen_max_tier=opt("pollen-max-tier", "nearby"),
        plausible_taxa_path=_path_or_none(opt("plausible-taxa")),
        plausible_taxon=list(opt("plausible-taxon", []) or []),
        captive_prone=not bool(opt("no-captive-prone", False)),
        captive_prone_path=_path_or_none(opt("captive-prone")),
        gbif_basis=opt("gbif-basis", "HUMAN_OBSERVATION,MACHINE_OBSERVATION"),
    )
    settings = cli._evidence_settings_from_args(args)
    from . import mapmodel
    region = mapmodel.region_in_use(state)                 # a region drawn on the Map step replaces point + radius
    if region is not None:
        settings["region"] = region.backend_dict()
    return settings


def prefetch_kwargs(site: Any, state: WizardState, *, cache_dir: Optional[str] = None) -> Dict[str, Any]:
    """Keyword arguments for ``build_sample_plausibility(lat, lon, **kwargs)`` for *site* (a ``sitegeo.SiteSpec``)."""
    return {
        "age_years": float(site.age_years),
        "precision": site.precision or "site",
        "radius_km": site.radius_km,
        "taxa_groups": list(site.taxa_groups) if site.taxa_groups else None,
        "cache_dir": cache_dir if cache_dir is not None else _path_or_none(state.options.get("eco-cache-dir")),
        "verbose": False,
        "never_implausible": not bool(state.options.get("no-never-implausible", False)),
        "never_implausible_path": _path_or_none(state.options.get("never-implausible")),
        "nodes_path": _path_or_none(state.options.get("nodes")),
        "names_path": _path_or_none(state.options.get("names")),
        "evidence_settings": evidence_settings(state),
    }


def _age_text(age: float) -> str:
    return "%s yr" % format(int(round(age)), ",") if age else "present day"


def prefetch_jobs(columns: Sequence[str], rows: Sequence[Sequence[str]], state: WizardState) -> List[PrefetchJob]:
    """One job per unique site of the sheet (the rows the run would load, with coordinates), in first-seen order."""
    from . import sheetops, sitegeo
    from .emit import Sheet

    sheet = Sheet(columns=list(columns), rows=[list(r) for r in rows])
    loaded = [sheet.rows[r] for r in sheetops.loaded_row_map(sheet)]
    jobs: List[PrefetchJob] = []
    for site in sitegeo.sheet_sites(columns, loaded):
        jobs.append(PrefetchJob("%s, %s (%s)" % (_coord(site.lat), _coord(site.lon), _age_text(site.age_years)),
                                float(site.lat), float(site.lon), prefetch_kwargs(site, state)))
    return jobs


def _coord(value: Any) -> str:
    return ("%.3f" % float(value)).rstrip("0").rstrip(".")


def run_prefetch(jobs: Sequence[PrefetchJob], builder: Any, progress: Any = None) -> Tuple[List[str], List[Tuple[str, str]]]:
    """Call *builder* (``build_sample_plausibility``) for each job. Returns ``(built labels, [(label, error)])``.

    A failing site is listed, never raised, so the other sites still get their tables. *progress(index, total, label)*
    is called before each site (it may be called from a worker thread)."""
    built: List[str] = []
    failed: List[Tuple[str, str]] = []
    for index, job in enumerate(jobs, start=1):
        if progress is not None:
            progress(index, len(jobs), job.label)
        try:
            builder(job.lat, job.lon, **job.kwargs)
        except Exception as exc:                       # noqa: BLE001 - one bad site must not stop the rest
            failed.append((job.label, str(exc) or type(exc).__name__))
        else:
            built.append(job.label)
    return built, failed


# --------------------------------------------------------------------------------------- site tables

def registered_site_tables() -> List[Any]:
    """Registry entries of kind ``regional_table`` (reads the registry file: call from a worker when it matters)."""
    from fillet import dbregistry
    from .sitegeo import REGISTRY_KIND
    return [e for e in dbregistry.load().entries if e.kind == REGISTRY_KIND]


def registered_taxonomy() -> Optional[Tuple[str, str, str]]:
    """``(nodes.dmp path, names.dmp path, registry id)`` of the newest registered taxonomy, or None (reads the registry)."""
    from fillet import dbregistry
    entries = [e for e in dbregistry.load().entries if e.kind == "taxonomy"]
    if not entries:
        return None
    for best in sorted(entries, key=lambda e: (e.tax_date or "", e.registered_at or ""), reverse=True):
        base = os.path.expanduser(best.path)
        # The registered folder holds the files itself, or its newest dated sub-folder does.
        for folder in [base] + sorted(
                (os.path.join(base, d) for d in (os.listdir(base) if os.path.isdir(base) else [])), reverse=True):
            nodes, names = os.path.join(folder, "nodes.dmp"), os.path.join(folder, "names.dmp")
            if os.path.isfile(nodes) and os.path.isfile(names):
                return nodes, names, best.id
    return None


SITE_FOLDER = "~/fillet_sites"


def suggest_site_folder() -> str:
    """Where site tables go when the user has not chosen a folder."""
    return os.path.expanduser(SITE_FOLDER)


def use_site_table(state: WizardState, path: str) -> None:
    """Make *path* the one regional table of the batch (per-sample plausibility off, regional mode)."""
    apply_mode(state, MODE_REGIONAL)
    state.set_option(REGIONAL_ID, path)
