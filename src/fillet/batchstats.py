"""Per-stage statistics tracker for the Fillet batch pipeline.

Tracks read counts and quality metrics through every pipeline stage for every
library in a batch. Writes publication-ready TSV and (optionally) Excel tables.

Column layout mirrors nf-core/eager_read_summary.py to make multi-tool comparisons
easy. All count columns use integer formatting with comma separators in display;
all percentage columns use 2 decimal places.
"""
from __future__ import annotations

import csv
import json
import time
from collections import OrderedDict
from pathlib import Path
from typing import Any, Dict, List, Optional

# ---------------------------------------------------------------------------
# Column definitions — (key, display_name, format_type)
# format_type: 'int' | 'pct' | 'float' | 'str'
# ---------------------------------------------------------------------------

_COLUMNS = [
    # Identity
    ("library_id",            "Library_ID",              "str"),
    ("sample_id",             "Sample_ID",               "str"),
    ("batch_id",              "Batch_ID",                "str"),
    ("platform",              "Platform",                "str"),
    ("library_type",          "Library_Type",            "str"),
    ("material_type",         "Material_Type",           "str"),
    ("sample_age_type",       "Age_Type",                "str"),
    ("is_control",            "Is_Control",              "str"),
    ("control_type",          "Control_Type",            "str"),
    ("group",                 "Group",                   "str"),
    ("site_name",             "Site",                    "str"),
    ("age_BP",                "Age_BP",                  "str"),

    # Stage 0: Preprocessing
    ("raw_reads",             "Raw_Reads",               "int"),
    ("after_polyg_trim",      "After_PolyG_Trim",        "int"),
    ("after_adapter_trim",    "After_Adapter_Trim",      "int"),
    ("pct_merged",            "Pct_PE_Merged",           "pct"),
    ("after_length_filter",   "After_Length_Filter",     "int"),
    ("after_adapter_check",   "After_Adapter_Check",     "int"),
    ("after_dedup",           "After_Dedup",             "int"),
    ("pct_dedup",             "Pct_Dedup",               "pct"),
    ("mean_read_length",      "Mean_ReadLen",            "float"),

    # Stage 1: Screening
    ("reads_into_screening",  "Into_Screening",          "int"),
    ("reads_classified",      "Classified_Reads",        "int"),
    ("pct_classified",        "Pct_Classified",          "pct"),
    ("taxids_raw",            "Screener_Taxa",           "int"),
    ("taxids_expanded",       "Expanded_Taxids",         "int"),

    # Stage 2: DB build
    ("nt_sequences",          "NT_Sequences",            "int"),
    ("custom_sequences",      "Custom_Ref_Seqs",         "int"),
    ("total_db_sequences",    "Total_DB_Seqs",           "int"),

    # Stage 3: Alignment
    ("reads_with_hits",       "Reads_With_Hits",         "int"),
    ("reads_no_hits",         "Reads_No_Hits",           "int"),
    ("pct_aligned",           "Pct_Aligned",             "pct"),
    ("align_chunks",          "Align_Chunks",            "int"),
    ("align_resumed",         "Chunks_Resumed",          "int"),

    # Stage 4: Classification
    ("reads_assigned",        "Reads_Assigned",          "int"),
    ("reads_unassigned",      "Reads_Unassigned",        "int"),
    ("pct_assigned",          "Pct_Assigned",            "pct"),
    ("taxa_with_reads",       "Taxa_With_Reads",         "int"),
    ("reads_with_damage",     "Reads_With_Damage",       "int"),
    ("mean_damage_score",     "Mean_Damage_Score",       "float"),

    # Timing
    ("wall_seconds",          "Wall_Time_s",             "float"),
    ("pipeline_status",       "Status",                  "str"),
]

_KEY_TO_COL = {k: (display, fmt) for k, display, fmt in _COLUMNS}
_ALL_KEYS = [k for k, _, _ in _COLUMNS]


def _fmt(val: Any, fmt: str) -> str:
    if val is None or val == "":
        return "NA"
    if fmt == "int":
        try:
            return f"{int(float(val)):,}"
        except (ValueError, TypeError):
            return str(val)
    if fmt == "pct":
        try:
            return f"{float(val):.2f}"
        except (ValueError, TypeError):
            return str(val)
    if fmt == "float":
        try:
            return f"{float(val):.3f}"
        except (ValueError, TypeError):
            return str(val)
    return str(val)


class BatchStats:
    """Accumulates per-library stats across pipeline stages.

    Usage::

        stats = BatchStats()
        # After Stage 0:
        stats.update(lib_id, {"raw_reads": 500000, "after_dedup": 320000, ...})
        # After Stage 1:
        stats.update(lib_id, {"reads_classified": 150000, "taxids_raw": 847, ...})
        # Write live:
        stats.write_tsv(outdir / "batch_stats.tsv")
    """

    def __init__(self, metadata_rows: Optional[List[Dict[str, Any]]] = None):
        self._rows: Dict[str, Dict[str, Any]] = OrderedDict()
        if metadata_rows:
            for meta in metadata_rows:
                lid = meta["library_id"]
                self._rows[lid] = {k: None for k in _ALL_KEYS}
                # Pre-populate from metadata
                for field in (
                    "library_id", "sample_id", "batch_id", "platform",
                    "library_type", "material_type", "sample_age_type",
                    "is_control", "control_type", "group", "site_name", "age_BP",
                ):
                    if field in meta:
                        self._rows[lid][field] = meta.get(field)
                self._rows[lid]["pipeline_status"] = "pending"
                self._rows[lid]["_start_time"] = None

    def start(self, library_id: str) -> None:
        if library_id not in self._rows:
            self._rows[library_id] = {k: None for k in _ALL_KEYS}
        self._rows[library_id]["library_id"] = library_id
        self._rows[library_id]["pipeline_status"] = "running"
        self._rows[library_id]["_start_time"] = time.time()

    def update(self, library_id: str, stats: Dict[str, Any]) -> None:
        if library_id not in self._rows:
            self._rows[library_id] = {k: None for k in _ALL_KEYS}
            self._rows[library_id]["library_id"] = library_id
        for k, v in stats.items():
            if k in _ALL_KEYS:
                self._rows[library_id][k] = v

    def complete(self, library_id: str, failed: bool = False) -> None:
        if library_id not in self._rows:
            return
        row = self._rows[library_id]
        t0 = row.pop("_start_time", None)
        if t0 is not None:
            row["wall_seconds"] = round(time.time() - t0, 1)
        row["pipeline_status"] = "failed" if failed else "complete"

    def get(self, library_id: str) -> Dict[str, Any]:
        return self._rows.get(library_id, {})

    def _display_rows(self) -> List[OrderedDict]:
        out = []
        for lib_id, row in self._rows.items():
            dr = OrderedDict()
            for key, (display, fmt) in _KEY_TO_COL.items():
                dr[display] = row.get(key)
            out.append(dr)
        return out

    def write_tsv(self, path: str | Path) -> None:
        """Write stats to a TSV file (raw values, NA for missing)."""
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        display_cols = [display for _, display, _ in _COLUMNS]
        with path.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh, delimiter="\t")
            writer.writerow(display_cols)
            for row in self._rows.values():
                out = []
                for key, _display, _fmt in _COLUMNS:
                    v = row.get(key)
                    out.append("" if v is None else str(v))
                writer.writerow(out)

    def write_excel(self, path: str | Path) -> bool:
        """Write stats to an Excel file. Returns False if openpyxl not installed."""
        try:
            import openpyxl
            from openpyxl.styles import Font, PatternFill, Alignment
            from openpyxl.utils import get_column_letter
        except ImportError:
            return False

        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.title = "Batch Stats"

        display_cols = [display for _, display, _ in _COLUMNS]
        header_fill = PatternFill("solid", fgColor="2B5797")
        header_font = Font(bold=True, color="FFFFFF", size=10)
        data_font = Font(size=10)

        # Header row
        ws.append(display_cols)
        for cell in ws[1]:
            cell.fill = header_fill
            cell.font = header_font
            cell.alignment = Alignment(horizontal="center")

        # Data rows with alternating shading
        alt_fill = PatternFill("solid", fgColor="EEF2FF")
        for row_i, row in enumerate(self._rows.values(), start=2):
            out = []
            for key, _display, fmt in _COLUMNS:
                v = row.get(key)
                if v is None:
                    out.append(None)
                elif fmt == "int":
                    try:
                        out.append(int(float(v)))
                    except (ValueError, TypeError):
                        out.append(v)
                elif fmt in ("pct", "float"):
                    try:
                        out.append(float(v))
                    except (ValueError, TypeError):
                        out.append(v)
                else:
                    out.append(str(v) if v is not None else None)
            ws.append(out)
            if row_i % 2 == 0:
                for cell in ws[row_i]:
                    cell.fill = alt_fill
            for cell in ws[row_i]:
                cell.font = data_font

        # Auto-size columns (cap at 40)
        for col_i, col_name in enumerate(display_cols, start=1):
            col_letter = get_column_letter(col_i)
            ws.column_dimensions[col_letter].width = min(40, max(10, len(col_name) + 2))

        ws.freeze_panes = "B2"
        wb.save(str(path))
        return True

    def write_json(self, path: str | Path) -> None:
        """Write a JSON snapshot for resumability."""
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        data = {}
        for lib_id, row in self._rows.items():
            clean = {k: v for k, v in row.items() if not k.startswith("_")}
            data[lib_id] = clean
        path.write_text(json.dumps(data, indent=2, default=str), encoding="utf-8")

    @classmethod
    def load_from_json(cls, path: str | Path) -> "BatchStats":
        obj = cls()
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        for lib_id, row in data.items():
            obj._rows[lib_id] = {k: None for k in _ALL_KEYS}
            obj._rows[lib_id].update(row)
        return obj

    def print_summary(self) -> None:
        """Print a compact per-sample summary table to stdout."""
        self._print_run_table(file=None)

    def write_run_log(self, path: "str | Path") -> None:
        """Write a human-readable run log to *path* (also creates parent dirs)."""
        import datetime
        from pathlib import Path as _Path

        path = _Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)

        lines: list[str] = []
        lines.append(f"Fillet Batch — Run Log")
        lines.append(f"Generated: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
        lines.append("")

        import io
        buf = io.StringIO()
        self._print_run_table(file=buf)
        lines.append(buf.getvalue())

        path.write_text("\n".join(lines), encoding="utf-8")

    def _fmt_wall(self, seconds: "Any") -> str:
        """Format wall_seconds to h m s string."""
        try:
            s = int(float(seconds))
        except (TypeError, ValueError):
            return "—"
        h, rem = divmod(s, 3600)
        m, sec = divmod(rem, 60)
        if h > 0:
            return f"{h}h {m:02d}m {sec:02d}s"
        if m > 0:
            return f"{m}m {sec:02d}s"
        return f"{sec}s"

    def _print_run_table(self, file: "Any" = None) -> None:
        """Print the per-sample run table to *file* (None → stdout)."""
        import sys

        # Column spec: (key, header, right-align)
        key_cols = [
            ("library_id",       "Library",   False),
            ("pipeline_status",  "Status",    False),
            ("wall_seconds",     "Elapsed",   True),
            ("raw_reads",        "Raw",       True),
            ("after_dedup",      "Dedup",     True),
            ("reads_assigned",   "Assigned",  True),
            ("taxa_with_reads",  "Taxa",      True),
            ("dmg_pct",          "Dmg%",      True),
        ]

        # Build display rows (add computed dmg_pct)
        display_rows = []
        for row in self._rows.values():
            dr = dict(row)
            try:
                dr["dmg_pct"] = (
                    f"{100 * int(row['reads_with_damage']) / int(row['reads_assigned']):.1f}"
                    if row.get("reads_with_damage") and row.get("reads_assigned")
                    else "—"
                )
            except (TypeError, ValueError, ZeroDivisionError):
                dr["dmg_pct"] = "—"
            dr["wall_seconds"] = self._fmt_wall(row.get("wall_seconds"))
            for num_key in ("raw_reads", "after_dedup", "reads_assigned", "taxa_with_reads"):
                v = row.get(num_key)
                try:
                    dr[num_key] = f"{int(v):,}" if v is not None else "—"
                except (TypeError, ValueError):
                    dr[num_key] = "—"
            display_rows.append(dr)

        col_keys  = [k for k, _, _ in key_cols]
        col_heads = [h for _, h, _ in key_cols]
        col_right = [r for _, _, r in key_cols]
        widths    = [max(len(h), 4) for h in col_heads]
        for dr in display_rows:
            for i, k in enumerate(col_keys):
                widths[i] = max(widths[i], len(str(dr.get(k) or "—")))

        out = file if file is not None else sys.stdout
        header = "  " + "  ".join(
            h.rjust(w) if r else h.ljust(w)
            for h, w, r in zip(col_heads, widths, col_right)
        )
        sep = "  " + "  ".join("─" * w for w in widths)
        print(header, file=out)
        print(sep, file=out)
        for dr in display_rows:
            cells = []
            for k, w, r in zip(col_keys, widths, col_right):
                s = str(dr.get(k) or "—")
                cells.append(s.rjust(w) if r else s.ljust(w))
            print("  " + "  ".join(cells), file=out)
