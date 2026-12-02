"""Per-sample metadata for the viewer's Metadata tab: what the launch wizard's sample sheet said about each library.

Qt-free.  Where the data comes from (first match wins):

1. The run's own copy of the sheet.  ``fillet batch`` / the launch wizard copy the metadata file they ran with to
   ``<run>/Metadata/batch_metadata_copy.<tsv|csv|xlsx>`` (``batch.py``).  A ``.fillet`` lives in ``<run>/Libraries/`` (or in
   a merged-replicates folder next to it), so the sheet is found by walking up from the ``.fillet``.  Nothing is written
   into the ``.fillet`` for this; older files and files moved away from their run folder simply have no sheet.
2. The ``sample_meta`` table inside the ``.fillet`` (``viewer_sqlite``: age_BP, depth_cm, site_name, latitude, longitude,
   extra_json), when a producer filled it.  No current producer does, so it is normally empty.
3. Nothing: the tab then shows only the user's own notes.

The sheet is read RAW (the cells as the user entered them, no defaults filled in).  Column names follow the wizard sheet
(``batchmeta._TEMPLATE_HEADERS``); the two accepted alternate spellings (``age_years_bp``, ``site_country``) are folded
onto ``age_BP`` and ``country`` exactly as ``batchmeta.load_batch_metadata`` does.  Columns this module does not know are
shown too (after the known ones) unless they are file paths or pipeline switches, so a column added to the wizard later
appears without a code change.

Keep in sync with the wizard: ``library_id`` (joins to the sample name in the ``.fillet``), ``sample_id``,
``merged_sample`` (merged files use this name) and the column names in ``KNOWN_COLUMNS``.
"""
from __future__ import annotations

import sqlite3
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

#: (sheet column, heading, tooltip) in display order.
KNOWN_COLUMNS: List[Tuple[str, str, str]] = [
    ("library_id", "Library", "Library ID from the sample sheet (the name of the sample in this file)"),
    ("sample_id", "Sample ID", "Biological sample or individual (may be shared by several libraries)"),
    ("merged_sample", "Merged group", "Merged-replicates group this library belongs to"),
    ("sample_type", "Sample type", "sample, coprolite, sediment, extraction_blank ... (as entered)"),
    ("material_type", "Material", "bone, tooth, sediment, water, ice ..."),
    ("is_control", "Control", "TRUE when the library is a control"),
    ("control_type", "Control type", "field_negative, lab_negative_extraction, lab_positive ..."),
    ("age_BP", "Age (BP)", "Estimated age in years before present"),
    ("age_uncertainty", "Age +/-", "Uncertainty on the age, in years"),
    ("depth_cm", "Depth (cm)", "Depth in centimetres"),
    ("site_name", "Site", "Site or locality name"),
    ("country", "Country", "Country"),
    ("region", "Region", "Region, province or state"),
    ("latitude", "Latitude", "Decimal degrees (WGS84)"),
    ("longitude", "Longitude", "Decimal degrees (WGS84)"),
    ("context", "Context", "Stratigraphic or sampling context"),
    ("platform", "Platform", "Sequencer model"),
    ("library_type", "Library type", "shotgun, enriched or amplicon"),
    ("udg_treatment", "UDG", "UDG library-prep treatment"),
    ("batch_id", "Batch", "Sequencing batch"),
    ("group", "Group", "Analysis group label"),
    ("notes", "Notes", "Free-text notes from the sheet"),
]

#: sheet column  <- accepted alternate spellings (same folding as batchmeta.load_batch_metadata)
ALIASES: Dict[str, Tuple[str, ...]] = {
    "age_BP": ("age_bp", "age_years_bp"),
    "country": ("country", "site_country"),
}

#: columns never shown: file paths, pipeline switches and the per-sample plausibility knobs (they are settings, not metadata)
HIDDEN_COLUMNS = frozenset({
    "r1_path", "r2_path", "bam_path", "maf_path", "taxid_file", "last_db_prefix", "from_stage", "include",
    "skip_adapter_trim", "skip_merge", "skip_dedup", "skip_build_db", "sequencing_type", "sample_age_type",
    "material_category", "damage_mode", "eco_precision", "eco_radius_km", "eco_taxa",
})

SHEET_NAMES = ("batch_metadata_copy.tsv", "batch_metadata_copy.csv", "batch_metadata_copy.xlsx",
               "batch_metadata_copy.xlsm", "batch_metadata_copy.xls")


@dataclass
class SheetInfo:
    kind: str = "none"                     # "sheet" | "table" | "none"
    source: str = ""                       # path of the sheet, or "sample_meta table", or a reason for "none"
    columns: List[Tuple[str, str, str]] = field(default_factory=list)       # (key, heading, tooltip) of shown columns
    rows: Dict[str, Dict[str, str]] = field(default_factory=dict)           # sample name -> {column key: text}
    problem: str = ""                      # why nothing is shown (empty when something is)

    def has_data(self) -> bool:
        return bool(self.rows)


def find_sheet(db_path: str | Path, samples: Optional[Sequence[str]] = None) -> Optional[Path]:
    """The run's copy of the wizard sheet for a ``.fillet`` (walks up at most three folders), or None.

    With ``samples`` (the sample names of the open file) a sheet is accepted only when at least one of its library / sample /
    merged ids matches one of them, so a ``.fillet`` copied into a shared folder never picks up another batch's sheet; a
    sheet that does not match is skipped and the walk continues."""
    try:
        p = Path(db_path).resolve()
    except OSError:
        return None
    wanted = [str(s) for s in samples] if samples is not None else None
    for base in [p.parent] + list(p.parents)[1:4]:
        for folder in (base / "Metadata", base):
            for name in SHEET_NAMES:
                cand = folder / name
                if cand.is_file() and (wanted is None or from_sheet(cand, wanted).has_data()):
                    return cand
    return None


def _read_rows(path: Path) -> List[Dict[str, str]]:
    from .batchmeta import _read_csv_rows, _read_excel_rows
    suf = path.suffix.lower()
    if suf in (".xlsx", ".xlsm", ".xls"):
        return _read_excel_rows(path)
    return _read_csv_rows(path, delimiter="," if suf == ".csv" else "\t")


def _cell(row: Dict[str, str], key: str) -> str:
    names = ALIASES.get(key, (key.lower(),))
    for n in names:
        v = row.get(n)
        if v not in (None, ""):
            return _fmt(str(v))
    return ""


def _fmt(v: str) -> str:
    """Trim '600.0' to '600' (Excel hands numbers back as floats)."""
    v = v.strip()
    if v.endswith(".0") and v[:-2].lstrip("-").isdigit():
        return v[:-2]
    return v


def _keys_for(row: Dict[str, str]) -> List[str]:
    out = []
    for k in ("library_id", "sample_id", "merged_sample"):
        v = (row.get(k) or "").strip()
        if v and v not in out:
            out.append(v)
    return out


def from_sheet(path: str | Path, samples: Sequence[str]) -> SheetInfo:
    """Match the sheet's rows to ``samples`` (by library_id, then sample_id, then merged_sample)."""
    path = Path(path)
    try:
        raw = _read_rows(path)
    except Exception as exc:                      # unreadable / openpyxl missing: report, never raise into the GUI
        return SheetInfo("none", str(path), problem=f"The sample sheet could not be read ({exc}).")
    if not raw:
        return SheetInfo("none", str(path), problem="The sample sheet has no rows.")
    by_key: Dict[str, List[Dict[str, str]]] = {}
    for tier in ("library_id", "sample_id", "merged_sample"):
        for r in raw:
            v = (r.get(tier) or "").strip()
            if v:
                by_key.setdefault(f"{tier}\0{v}", []).append(r)
    matched: Dict[str, List[Dict[str, str]]] = {}
    for sid in samples:
        for tier in ("library_id", "sample_id", "merged_sample"):
            rows = by_key.get(f"{tier}\0{sid}")
            if rows:
                matched[sid] = rows
                break
    if not matched:
        return SheetInfo("none", str(path), problem="The sample sheet is there but none of its library IDs match the samples in this file.")
    known = [c for c in KNOWN_COLUMNS]
    known_names = {c[0].lower() for c in known} | {a for al in ALIASES.values() for a in al}
    extra_cols: List[str] = []
    for r in raw:
        for k in r:
            if k and k not in known_names and k not in HIDDEN_COLUMNS and k not in extra_cols:
                extra_cols.append(k)
    cols = list(known) + [(k, k.replace("_", " ").capitalize(), "Column from the sample sheet") for k in extra_cols]
    table: Dict[str, Dict[str, str]] = {}
    for sid, rows in matched.items():
        d: Dict[str, str] = {}
        for key, _h, _t in cols:
            vals: List[str] = []
            for r in rows:
                v = _cell(r, key) if key in {c[0] for c in known} else _fmt(str(r.get(key) or ""))
                if v and v not in vals:
                    vals.append(v)
            if vals:
                d[key] = " | ".join(vals)
        table[sid] = d
    shown = [c for c in cols if any(c[0] in d for d in table.values())]
    return SheetInfo("sheet", str(path), shown, table)


def from_table(db_path: str | Path, samples: Sequence[str]) -> SheetInfo:
    """Rows of the ``sample_meta`` table inside the ``.fillet`` (empty on older files or when nothing filled it)."""
    import json
    try:
        con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    except sqlite3.Error:
        return SheetInfo()
    try:
        cur = con.execute("SELECT sample_id, age_BP, depth_cm, site_name, latitude, longitude, extra_json FROM sample_meta")
        rows = cur.fetchall()
    except sqlite3.Error:
        return SheetInfo()
    finally:
        con.close()
    table: Dict[str, Dict[str, str]] = {}
    wanted = set(samples)
    for sid, age, depth, site, lat, lon, extra in rows:
        if sid not in wanted:
            continue
        d: Dict[str, str] = {}
        for key, val in (("age_BP", age), ("depth_cm", depth), ("site_name", site), ("latitude", lat), ("longitude", lon)):
            if val not in (None, ""):
                d[key] = _fmt(str(val))
        if extra:
            try:
                for k, v in json.loads(extra).items():
                    if v not in (None, ""):
                        d[str(k)] = _fmt(str(v))
            except Exception:
                pass
        if d:
            table[sid] = d
    if not table:
        return SheetInfo()
    known = {c[0] for c in KNOWN_COLUMNS}
    cols = [c for c in KNOWN_COLUMNS if any(c[0] in d for d in table.values())]
    for d in table.values():
        for k in d:
            if k not in known and k not in [c[0] for c in cols]:
                cols.append((k, k.replace("_", " ").capitalize(), "Stored in the .fillet sample_meta table"))
    return SheetInfo("table", "sample_meta table in this file", cols, table)


def load_for_samples(db_path: Optional[str | Path], samples: Iterable[str]) -> SheetInfo:
    """The metadata to show for ``samples`` of the open ``.fillet`` (see the module docstring for the order)."""
    samples = [str(s) for s in samples]
    if not db_path:
        return SheetInfo(problem="No file is open.")
    sheet = find_sheet(db_path, samples)
    problem = ""
    if sheet is not None:
        info = from_sheet(sheet, samples)
        if info.has_data():
            return info
        problem = info.problem
    else:
        near = find_sheet(db_path)                  # a sheet exists but belongs to other libraries: say so
        if near is not None:
            problem = from_sheet(near, samples).problem
    tbl = from_table(db_path, samples)
    if tbl.has_data():
        return tbl
    return SheetInfo("none", "", problem=problem or "No sample sheet was found for this file (older file, or moved away from its run folder).")
