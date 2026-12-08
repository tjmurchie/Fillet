"""Facts the Review and Save-and-launch pages show (Qt-free): the summary, the settings that differ from the
defaults with their reasons, the database lines (registry choice and dates) and the input/disk facts.

Nothing here writes anything. ``disk_and_input_facts`` touches the file system (sizes, free space) and is meant to run on
a worker thread.
"""
from __future__ import annotations

import os
import shutil
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple

from . import emit, optionrows as rows, provenance
from .state import WizardState

READ_COLUMNS = ("r1_path", "r2_path", "bam_path")
READ_OPTIONS = ("fastq-r1", "fastq-r2", "bam", "query", "query-fasta")
WORKFLOW_TITLE = {
    "batch": "fillet batch", "metagenome": "fillet metagenome", "classify": "fillet classify",
    "prepare-databases": "database preparation", "prepare-site": "site plausibility table",
}
RUNTIME_TEXT = "Runtime estimate: not available yet."


def human_bytes(n: float) -> str:
    n = float(n)
    for unit in ("B", "KB", "MB", "GB", "TB", "PB"):
        if n < 1000.0 or unit == "PB":
            return ("%d %s" % (n, unit)) if unit == "B" else ("%.1f %s" % (n, unit))
        n /= 1000.0
    return "%.1f PB" % n


def _clean(column: str) -> str:
    return column.strip().lower().replace(" ", "_").replace("-", "_")


def sheet_library_count(state: WizardState, sheet: Any = None) -> Optional[int]:
    """Number of libraries a batch sheet lists (the edited sheet when given, else the file); None when unreadable."""
    try:
        if sheet is None:
            path = state.options.get("metadata")
            if not path:
                return None
            sheet = emit.read_sheet(os.path.expanduser(str(path)))
        return len(sheet.rows)
    except Exception:       # noqa: BLE001 - a bad sheet is reported by validation, not here
        return None


def database_lines(state: WizardState) -> List[str]:
    """What the run will use, plain text: the registry choice (ids and snapshot dates) first, then dates read from the
    folders and manifests, then the paths."""
    lines: List[str] = list(provenance.db_choice_lines(state.provenance.get(provenance.DB_CHOICE_KEY)))
    opts = state.options
    dates = provenance.db_dates(opts.get("blast-db-dir"), opts.get("nodes"), opts.get("kraken-db"))
    if state.workflow == "prepare-databases":
        dates = provenance.db_dates(opts.get("prepare.outdir"), None, opts.get("prepare.db-dir"))
    chosen = " ".join(lines)
    for key, label in (("nt_snapshot", "NT snapshot date"), ("taxonomy", "Taxonomy date"), ("kraken_build_id", "Kraken build")):
        if key in dates and str(dates[key]) not in chosen:          # a date the registry lines already show is not repeated
            lines.append("%s: %s" % (label, dates[key]))
    return lines


def database_paths(state: WizardState) -> List[Tuple[str, str]]:
    out = []
    for rid, label in (("blast-db-dir", "NT BLAST database"), ("nodes", "Taxonomy (nodes.dmp)"), ("names", "Taxonomy (names.dmp)"),
                       ("kraken-db", "Screening database")):
        value = state.options.get(rid)
        if value:
            out.append((label, str(value)))
    return out


def plausibility_lines(state: WizardState) -> str:
    """One Summary line for a batch run: the Map step's region (shape, realm, pre-step) and the GBIF record types when they
    are not the default. Empty when neither applies."""
    if state.workflow != "batch":
        return ""
    from . import mapmodel, regionmodel
    bits = []
    region = mapmodel.region_in_use(state)
    if region is not None:
        box = region.geometry_bbox()
        shape = "polygon" if region.kind == regionmodel.KIND_POLYGON else "box"
        text = "your region (%s%s, realm %s" % (shape, ", %s" % metasites_box(box) if box else "", region.realm)
        if region.realm != "both":
            text += ", %g km coastal buffer" % region.coastal_buffer_km
        text += ")"
        bits.append("area: " + text + (", tables built before the run" if mapmodel.prestep_wanted(state) else ""))
    basis = _get(state, "gbif-basis")
    if basis and tuple(regionmodel.GBIF_DEFAULT_BASIS) != tuple(b for b in str(basis).split(",") if b):
        warn = " (includes specimen records)" if regionmodel.basis_warning(str(basis).split(",")) else ""
        bits.append("GBIF records: %s%s" % (str(basis).replace(",", ", "), warn))
    return "Plausibility: " + " · ".join(bits) if bits else ""


def metasites_box(box: Any) -> str:
    return "%g, %g to %g, %g" % (box[0], box[1], box[2], box[3])


def summary_lines(state: WizardState, sheet: Any = None) -> List[str]:
    """The Summary card: what will run, on what, with which databases, threads and output folder."""
    parts = [WORKFLOW_TITLE.get(state.workflow, state.workflow)]
    if state.workflow == "batch":
        n = sheet_library_count(state, sheet)
        if n is not None:
            parts.append("%d librar%s" % (n, "y" if n == 1 else "ies"))
        if _truthy(_get(state, "shared-db")):
            parts.append("shared reference database")
    elif state.workflow == "metagenome":
        parts.append("one sample")
    screener = _get(state, "screener")
    if state.workflow not in ("prepare-databases", "prepare-site") and state.options.get("kraken-db"):
        parts.append("screening: %s" % (screener if screener not in (None, "") else "on"))
    lines = [" · ".join(parts)]
    if state.workflow in ("prepare-databases", "prepare-site"):
        steps = []
        try:
            steps = emit.build_invocation(state).steps
        except Exception:       # noqa: BLE001
            steps = []
        if steps:
            lines.append("Steps: " + " → ".join(s.title for s in steps))
    db = database_lines(state)
    if db:
        lines.append("Databases: " + " · ".join(db))
    else:
        paths = database_paths(state)
        if paths:
            lines.append("Databases: " + " · ".join("%s %s" % p for p in paths))
    plaus = plausibility_lines(state)
    if plaus:
        lines.append(plaus)
    lines.extend(simulation_lines(state))
    threads = state.options.get("threads", "auto")
    lines.append("Threads: %s   Output: %s" % (_threads_text(threads), state.options.get("outdir") or "(not set)"))
    return lines


def simulation_lines(state: WizardState) -> List[str]:
    """The Summary lines of a simulated dataset: how it is graded and, for a blind run, the command that grades it later."""
    from . import simgrade, simtable
    if state.workflow not in ("batch", "metagenome", "classify") or not state.options.get("simulation"):
        return []
    table = dict(getattr(state, "simulation", None) or {})
    n = len(simtable.content_rows(simtable.table_from_state(table)))
    taxa = "%d simulated taxa recorded" % n if n else "no simulated taxa recorded"
    if simgrade.is_blind(state):
        return ["Simulation: %s; BLIND, the run is made without the truth and graded later." % taxa,
                "Grade it afterwards with: %s" % simgrade.score_command(state),
                simgrade.EXPLORER_NOTE]
    return ["Simulation: %s; graded at the end of the run." % taxa]


def _get(state: WizardState, option_id: str) -> Any:
    try:
        return state.get_option(option_id)
    except KeyError:
        return None


def _truthy(value: Any) -> bool:
    return bool(value) and str(value).lower() not in ("false", "0", "off", "none")


def _threads_text(value: Any) -> str:
    if value in (None, "auto"):
        return "automatic (about 80% of this computer)"
    if isinstance(value, str) and value.endswith("%"):
        return "%s of this computer's CPUs" % value
    return "%s (explicit)" % value


@dataclass
class ChangedRow:
    option_id: str
    label: str
    value: str
    default: str
    reason: str
    page: str


def changed_rows(state: WizardState) -> List[ChangedRow]:
    """Every setting that differs from its default, with the catalogue's reason, in catalogue order; TOML-only keys last."""
    cat = state.catalogue
    out: List[ChangedRow] = []
    defaults = state.defaults()
    order = {r.id: i for i, r in enumerate(cat.records)}
    for rid in sorted(state.changed_options(), key=lambda k: (order.get(k, 10 ** 9), k)):
        rec = cat.find(rid)
        if rec is None or rec.scope == "sample":
            continue
        value = state.options[rid]
        default = defaults.get(rid)
        reason = rows.changed_reason(rec)
        out.append(ChangedRow(rid, rec.label or rid, rows.format_value(rec, value),
                              rows.format_value(rec, default.value) if default is not None else "",
                              (reason or "").strip(), rec.page or "advanced"))
    for section, values in state.changed_config().items():
        for key, value in values.items():
            out.append(ChangedRow("config.%s.%s" % (section, key), "%s.%s" % (section, key), str(value), "", "scoring setting (settings file)", "advanced"))
    return out


def input_paths(state: WizardState, sheet: Any = None) -> List[str]:
    """Read and alignment files the run reads (from the sheet for a batch, from the options otherwise)."""
    paths: List[str] = []
    if state.workflow == "batch":
        try:
            if sheet is None and state.options.get("metadata"):
                sheet = emit.read_sheet(os.path.expanduser(str(state.options["metadata"])))
        except Exception:       # noqa: BLE001
            sheet = None
        if sheet is not None:
            idx = [i for i, c in enumerate(sheet.columns) if _clean(c) in READ_COLUMNS]
            for row in sheet.rows:
                for i in idx:
                    if i < len(row) and row[i].strip():
                        paths.append(row[i].strip())
    else:
        for rid in READ_OPTIONS + ("input",):
            value = state.options.get(rid)
            items = value if isinstance(value, (list, tuple)) else [value]
            paths.extend(str(v) for v in items if v)
    return [os.path.expanduser(p) for p in paths]


def nearest_existing(path: str) -> str:
    path = os.path.abspath(os.path.expanduser(path))
    while path and not os.path.exists(path) and os.path.dirname(path) != path:
        path = os.path.dirname(path)
    return path


def disk_and_input_facts(state: WizardState, folder: Optional[str] = None, sheet: Any = None) -> Dict[str, Any]:
    """``{"input_bytes", "input_files", "missing", "free_bytes", "out_at", "text"}`` for the Review page's facts line."""
    total, count, missing = 0, 0, 0
    seen = set()
    for path in input_paths(state, sheet):
        if path in seen:
            continue
        seen.add(path)
        try:
            total += os.stat(path).st_size
            count += 1
        except OSError:
            missing += 1
    outdir = str(state.options.get("outdir") or folder or "")
    free: Optional[int] = None
    at = ""
    if outdir:
        at = nearest_existing(outdir)
        try:
            free = shutil.disk_usage(at).free
        except OSError:
            free = None
    bits = []
    if state.workflow not in ("prepare-databases", "prepare-site"):
        text = "inputs %s in %d file%s" % (human_bytes(total), count, "" if count == 1 else "s")
        if missing:
            text += " (%d not found)" % missing
        bits.append(text)
    bits.append("output folder free %s" % (human_bytes(free) if free is not None else "unknown"))
    if state.workflow not in ("prepare-databases", "prepare-site"):
        bits.append("the RefKing database is typically 5 to 50 GB; this is a rough figure")
    return {"input_bytes": total, "input_files": count, "missing": missing, "free_bytes": free, "out_at": at,
            "text": "; ".join(bits) + ". " + RUNTIME_TEXT}


def changed_text(row: ChangedRow) -> str:
    base = "%s = %s" % (row.label, row.value)
    if row.default:
        base += "  (default %s)" % row.default
    if row.reason:
        base += "  reason: %s" % row.reason
    return base


def go_to_target(issue: Any) -> Tuple[str, str, Optional[int]]:
    """``(page key, field id, row)`` an issue's Go to button jumps to."""
    return (getattr(issue, "page", "") or "review", getattr(issue, "field", "") or "", getattr(issue, "row", None))


def severity_counts(report: Any) -> Tuple[int, int, int]:
    if report is None:
        return (0, 0, 0)
    return (len(report.errors), len(report.warnings), len(report.infos))
