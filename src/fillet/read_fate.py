"""Read fate tracking — per-stage accounting of what happened to every read.

Sources (in priority order):
  1. pipeline_summary.json  — written at end of run_metagenome_pipeline().
     Provides pre-classification stage counts (preprocessing, screening).
  2. read_fate_summary table in .fillet SQLite  — populated at write_viewer_sqlite()
     time from the assignments. Provides classification-stage counts.
  3. read_assignment table  — per-read detail for every read that reached RELIC-LCA.

Pipeline stages
---------------
  Raw input
  ↓ Preprocessing (fastp/AdapterRemoval + custom dedup + adapter remnant check)
    Dropped: duplicates, adapter contamination, too short, low quality
  ↓ Screening (KrakenUniq/Kraken2) — determines DB content, does NOT filter reads
    Reports: % reads with no screen hit (informational; all reads still go to LAST)
  ↓ LAST alignment
    Dropped: no alignments above threshold  (→ status: unclassified:no_candidate_hits)
  ↓ RELIC-LCA classification
    Assigned: read has a taxon
    EM demoted: low posterior from EM refinement
    LCA too broad: LCA resolves above rank cap
    Rank capped: assignment above minimum taxonomic rank
    Other unclassified: chimera / high-entropy / other

Public API
----------
  read_pipeline_summary(outdir)         → dict | None
  read_fate_from_sqlite(db_path, ...)   → ReadFateReport
  read_fate_from_outdir(outdir, ...)    → ReadFateReport
  format_fate_table(report, fmt)        → str
"""
from __future__ import annotations

import json
import sqlite3
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

__all__ = [
    "ReadFateLine",
    "ReadFateReport",
    "read_pipeline_summary",
    "read_fate_from_sqlite",
    "read_fate_from_outdir",
    "format_fate_table",
    "FATE_LABELS",
    "STATUS_TO_FATE",
    "lookup_read_fate",
    "export_all_read_fates",
]

# ── Fate constants ─────────────────────────────────────────────────────────────

FATE_LABELS: Dict[str, str] = {
    # Preprocessing
    "input":                    "Input reads",
    "dropped_dedup":            "Dropped: PCR duplicates",
    "dropped_adapter":          "Dropped: adapter contamination",
    "dropped_short":            "Dropped: too short",
    "dropped_quality":          "Dropped: low quality / merge fail",
    "passed_preprocessing":     "Passed preprocessing",
    # Screening (informational only — reads are NOT filtered)
    "screen_taxa_found":        "Screen: taxids found",
    "screen_no_hit_pct":        "Screen: % reads no hit (informational)",
    # LAST alignment (inferred)
    "with_alignments":          "Has LAST alignments",
    "no_alignments":            "No LAST alignments (no candidate hits)",
    # RELIC-LCA classification
    "assigned":                 "Classified (assigned taxon)",
    "unclassified_no_hits":     "Unclassified: no candidate hits",
    "unclassified_em_demoted":  "Unclassified: EM demoted (low posterior)",
    "unclassified_lca_broad":   "Unclassified: LCA too broad",
    "unclassified_rank_capped": "Unclassified: above rank cap",
    "unclassified_other":       "Unclassified: other / chimera",
    "contamination_flagged":    "Marked as contaminant",
    # Post-classification: read was assigned, but its taxon was later removed by
    # a hard taxon-level filter in summarize_assignments() (see filter_removals
    # table / relic_lca.summarize_assignments(filter_removal_log=...)).
    "excluded_by_filter":       "Assigned, but taxon later excluded by a filter",
    # Totals
    "novel_reads":              "Novel / unknown sequences (aligned but unclassified)",
}

# Map from read_assignment.status → fate key
STATUS_TO_FATE: Dict[str, str] = {
    "assigned": "assigned",
}

def _status_to_fate(status: str) -> str:
    """Normalise a raw status string from read_assignment to a fate key."""
    if not status:
        return "unclassified_other"
    s = status.lower()
    if s.startswith("assigned"):
        return "assigned"
    if "no_candidate" in s or "no_hit" in s:
        return "unclassified_no_hits"
    if "em_coherence" in s and "unclassified" in s:
        return "unclassified_em_demoted"
    if "lca_too_broad" in s or "lca_broad" in s:
        return "unclassified_lca_broad"
    if "rank_cap" in s:
        return "unclassified_rank_capped"
    if "contaminant" in s:
        return "contamination_flagged"
    return "unclassified_other"


# ── Data classes ───────────────────────────────────────────────────────────────

@dataclass
class ReadFateLine:
    stage: str
    fate: str
    label: str
    count: int                  # -1 means "not a count" (e.g. pct info lines)
    pct_of_input: float         # fraction of raw input reads (0-1)
    pct_of_stage: float         # fraction of stage's own input reads (0-1)
    note: str = ""              # caveats / data-quality notes


@dataclass
class ReadFateReport:
    sample_id: str
    source: str                 # "full" | "classify_only" | "preprocess_only"
    lines: List[ReadFateLine] = field(default_factory=list)
    totals: Dict[str, int] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)

    # ── convenience accessors ──────────────────────────────────────────────────

    def count(self, fate: str) -> Optional[int]:
        for ln in self.lines:
            if ln.fate == fate and ln.count >= 0:
                return ln.count
        return None

    def as_dict_rows(self) -> List[Dict]:
        return [
            {"stage": ln.stage, "fate": ln.fate, "label": ln.label,
             "count": ln.count, "pct_of_input": round(ln.pct_of_input * 100, 2),
             "pct_of_stage": round(ln.pct_of_stage * 100, 2), "note": ln.note}
            for ln in self.lines
        ]


# ── Public helpers ─────────────────────────────────────────────────────────────

def read_pipeline_summary(outdir: str | Path) -> Optional[Dict]:
    """Read pipeline_summary.json from an output directory. Returns None if absent."""
    path = Path(outdir) / "pipeline_summary.json"
    if not path.exists():
        # Try RunData/<sample>/ subdirs
        for sub in Path(outdir).glob("RunData/**/pipeline_summary.json"):
            try:
                return json.loads(sub.read_text(encoding="utf-8"))
            except Exception:
                pass
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def read_fate_from_sqlite(
    db_path: str | Path,
    sample_id: Optional[str] = None,
) -> List["ReadFateReport"]:
    """Load read fate reports from a .fillet SQLite database.

    Returns one ReadFateReport per sample_id. If sample_id is given, returns
    only that sample. Falls back to read_assignment table if read_fate_summary
    is absent (older schema).
    """
    db_path = Path(db_path)
    if not db_path.exists():
        raise FileNotFoundError(f"Database not found: {db_path}")

    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row

    try:
        # Determine available samples
        samples_in_db = [
            r[0] for r in
            con.execute("SELECT DISTINCT sample_id FROM read_assignment ORDER BY sample_id").fetchall()
        ]
        if not samples_in_db:
            return []
        if sample_id:
            samples_in_db = [s for s in samples_in_db if s == sample_id]

        # Try read_fate_summary table first
        has_fate_table = _has_table(con, "read_fate_summary")

        reports = []
        for sid in samples_in_db:
            if has_fate_table:
                report = _load_fate_from_table(con, sid)
            else:
                report = _load_fate_from_assignments(con, sid)
            reports.append(report)
        return reports
    finally:
        con.close()


def read_fate_from_outdir(
    outdir: str | Path,
    sample_id: Optional[str] = None,
) -> List["ReadFateReport"]:
    """Build read fate reports from an output directory.

    Combines pipeline_summary.json (pre-classification counts) with SQLite
    (classification counts) for the fullest possible funnel.
    """
    outdir = Path(outdir)
    reports: List[ReadFateReport] = []

    # Find .fillet files
    fillet_files = (
        list((outdir / "Libraries").glob("*.fillet")) +
        list(outdir.glob("*.fillet")) +
        list(outdir.glob("**/*.fillet"))
    )
    fillet_files = list({f.resolve(): f for f in fillet_files}.values())  # dedup

    if not fillet_files:
        # No .fillet file — try to build from pipeline_summary.json alone
        ps = read_pipeline_summary(outdir)
        if ps:
            r = _fate_from_pipeline_summary_only(ps, sample_id or ps.get("sample_id", "unknown"))
            reports.append(r)
        return reports

    for fillet_path in fillet_files:
        try:
            sqlite_reports = read_fate_from_sqlite(fillet_path, sample_id=sample_id)
        except Exception:
            continue

        for report in sqlite_reports:
            # Try to augment with pipeline_summary.json from RunData/<sample_id>/
            sid = report.sample_id
            ps_path = outdir / "RunData" / sid / "pipeline_summary.json"
            if not ps_path.exists():
                ps_path = fillet_path.parent.parent / "RunData" / sid / "pipeline_summary.json"
            if not ps_path.exists():
                ps_path = outdir / "pipeline_summary.json"

            if ps_path.exists():
                try:
                    ps = json.loads(ps_path.read_text(encoding="utf-8"))
                    _augment_with_pipeline_summary(report, ps)
                except Exception:
                    pass

            reports.append(report)

    return reports


def format_fate_table(
    report: ReadFateReport,
    fmt: str = "table",
) -> str:
    """Format a ReadFateReport as a human-readable table, TSV, or JSON."""
    if fmt == "json":
        import json as _json
        return _json.dumps({
            "sample_id": report.sample_id,
            "source": report.source,
            "stages": report.as_dict_rows(),
            "totals": report.totals,
            "warnings": report.warnings,
        }, indent=2)

    if fmt == "tsv":
        rows = ["stage\tfate\tlabel\tcount\tpct_of_input\tpct_of_stage\tnote"]
        for ln in report.lines:
            rows.append(
                f"{ln.stage}\t{ln.fate}\t{ln.label}\t"
                f"{ln.count if ln.count >= 0 else 'n/a'}\t"
                f"{ln.pct_of_input*100:.2f}\t{ln.pct_of_stage*100:.2f}\t{ln.note}"
            )
        return "\n".join(rows)

    # Human-readable table
    lines = []
    W = 70
    lines.append("╔" + "═" * W + "╗")
    title = f"  Read Fate Report — {report.sample_id}"
    lines.append("║" + title.ljust(W) + "║")
    lines.append("╠" + "═" * W + "╣")

    current_stage = None
    for ln in report.lines:
        if ln.stage != current_stage:
            current_stage = ln.stage
            hdr = f"  ── {ln.stage.replace('_', ' ').title()} " + "─" * max(2, W - len(ln.stage) - 7)
            lines.append("║" + hdr[:W].ljust(W) + "║")

        if ln.count < 0:
            # Info line (e.g. pct or taxid count)
            body = f"    {ln.label:<38}  {ln.note}"
        else:
            pct_inp = f"{ln.pct_of_input*100:5.1f}% of input"
            pct_stg = f"{ln.pct_of_stage*100:5.1f}% of stage" if ln.pct_of_stage != ln.pct_of_input else ""
            body = f"    {ln.label:<38}  {ln.count:>12,}  ({pct_inp}"
            if pct_stg:
                body += f" / {pct_stg}"
            body += ")"
            if ln.note:
                body += f"  ⚠ {ln.note}"

        lines.append("║" + body[:W].ljust(W) + "║")

    lines.append("╠" + "═" * W + "╣")
    # Totals
    inp = report.totals.get("input", 0)
    assigned = report.totals.get("assigned", 0)
    novel = report.totals.get("novel", 0)
    pct_a = 100 * assigned / max(1, inp)
    pct_n = 100 * novel / max(1, inp)
    for txt in [
        f"  FINAL ASSIGNED:  {assigned:>12,}  ({pct_a:.1f}% of input)",
        f"  NOVEL / UNKNOWN: {novel:>12,}  ({pct_n:.1f}% of input)  [aligned but unclassified]",
    ]:
        lines.append("║" + txt[:W].ljust(W) + "║")

    if report.warnings:
        lines.append("╠" + "─" * W + "╣")
        for w in report.warnings:
            lines.append("║" + f"  ⚠ {w}"[:W].ljust(W) + "║")

    lines.append("╚" + "═" * W + "╝")
    return "\n".join(lines)


# ── Per-read lookup / bulk export ───────────────────────────────────────────────
#
# The stage-level counts above answer "how many reads had fate X"; these answer
# "what happened to THIS specific read" (or "what happened to every read"),
# closing the gap where a read's fate could only be reconstructed by manually
# diffing taxon_summary.tsv states (see feature_read_fate memory).

def lookup_read_fate(db_path: str | Path, read_id: str) -> List[Dict]:
    """Return the full fate record(s) for a specific read_id.

    Looks up `read_id` in the read_assignment table and, if its assigned taxon
    was later removed by a hard taxon-level filter (relic_lca.summarize_assignments's
    filter_removal_log, persisted in the filter_removals table), reports which
    filter did it -- instead of the read just silently pointing at a taxid that
    no longer appears anywhere in the final output.

    Returns a list (usually 0 or 1 entries; >1 only if the same read_id string
    appears in more than one sample within a merged database) of dicts with
    keys: read_id, sample_id, status, assigned_taxid, assigned_name,
    assigned_rank, posterior, entropy, reason, fate, excluded_by_filter
    (None if not filtered out).

    A read dropped during PREPROCESSING (before ever reaching classification)
    will not be found here -- those reads are never given individual
    identities (see COUNTS_NOTE in this module); only aggregate counts exist
    for that stage. An empty list distinguishes "not found" from "found but
    unclassified" so callers can report that limitation accurately.
    """
    db_path = Path(db_path)
    if not db_path.exists():
        raise FileNotFoundError(f"Database not found: {db_path}")

    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    try:
        rows = con.execute(
            "SELECT read_id, sample_id, assigned_taxid, assigned_name, assigned_rank, "
            "posterior, entropy, status, reason FROM read_assignment WHERE read_id=?",
            (read_id,),
        ).fetchall()
        if not rows:
            return []

        has_removals = _has_table(con, "filter_removals")
        results = []
        for r in rows:
            fate = _status_to_fate(r["status"] or "")
            excluded_by = None
            if has_removals and r["assigned_taxid"]:
                hit = con.execute(
                    "SELECT filter_name FROM filter_removals WHERE sample_id=? AND taxid=?",
                    (r["sample_id"], r["assigned_taxid"]),
                ).fetchone()
                if hit:
                    excluded_by = hit["filter_name"]
                    fate = "excluded_by_filter"
            results.append({
                "read_id": r["read_id"],
                "sample_id": r["sample_id"],
                "status": r["status"],
                "assigned_taxid": r["assigned_taxid"],
                "assigned_name": r["assigned_name"],
                "assigned_rank": r["assigned_rank"],
                "posterior": r["posterior"],
                "entropy": r["entropy"],
                "reason": r["reason"],
                "fate": fate,
                "fate_label": FATE_LABELS.get(fate, fate),
                "excluded_by_filter": excluded_by,
            })
        return results
    finally:
        con.close()


def export_all_read_fates(
    db_path: str | Path,
    output_path: str | Path,
    sample_id: Optional[str] = None,
) -> int:
    """Export the final fate of every read in a database to a TSV file.

    Same per-read fate resolution as lookup_read_fate() (including
    excluded_by_filter attribution), applied to the whole read_assignment
    table (optionally restricted to one sample). Returns the row count written.
    """
    db_path = Path(db_path)
    output_path = Path(output_path)
    if not db_path.exists():
        raise FileNotFoundError(f"Database not found: {db_path}")

    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    try:
        query = (
            "SELECT read_id, sample_id, assigned_taxid, assigned_name, assigned_rank, "
            "posterior, entropy, status FROM read_assignment"
        )
        params: tuple = ()
        if sample_id:
            query += " WHERE sample_id=?"
            params = (sample_id,)

        removed: Dict[tuple, str] = {}
        if _has_table(con, "filter_removals"):
            rquery = "SELECT sample_id, taxid, filter_name FROM filter_removals"
            rparams: tuple = ()
            if sample_id:
                rquery += " WHERE sample_id=?"
                rparams = (sample_id,)
            for r in con.execute(rquery, rparams):
                removed[(r["sample_id"], r["taxid"])] = r["filter_name"]

        import csv as _csv

        n = 0
        with output_path.open("w", newline="", encoding="utf-8") as fh:
            writer = _csv.writer(fh, delimiter="\t")
            writer.writerow([
                "read_id", "sample_id", "assigned_taxid", "assigned_name",
                "assigned_rank", "posterior", "entropy", "status", "fate", "excluded_by_filter",
            ])
            for r in con.execute(query, params):
                fate = _status_to_fate(r["status"] or "")
                excluded_by = removed.get((r["sample_id"], r["assigned_taxid"]), "")
                if excluded_by:
                    fate = "excluded_by_filter"
                writer.writerow([
                    r["read_id"], r["sample_id"], r["assigned_taxid"], r["assigned_name"],
                    r["assigned_rank"], r["posterior"], r["entropy"], r["status"], fate, excluded_by,
                ])
                n += 1
        return n
    finally:
        con.close()


# ── Internal helpers ───────────────────────────────────────────────────────────

def _has_table(con: sqlite3.Connection, name: str) -> bool:
    return con.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (name,)
    ).fetchone() is not None


def _load_fate_from_table(con: sqlite3.Connection, sample_id: str) -> ReadFateReport:
    rows = con.execute(
        "SELECT stage, fate, count FROM read_fate_summary WHERE sample_id=? ORDER BY rowid",
        (sample_id,),
    ).fetchall()
    counts: Dict[str, int] = {r["fate"]: r["count"] for r in rows}
    return _build_report(sample_id, counts, source="full")


def _load_fate_from_assignments(con: sqlite3.Connection, sample_id: str) -> ReadFateReport:
    rows = con.execute(
        "SELECT status, COUNT(*) AS n FROM read_assignment WHERE sample_id=? GROUP BY status",
        (sample_id,),
    ).fetchall()
    counts: Dict[str, int] = {}
    for r in rows:
        fate = _status_to_fate(r["status"] or "")
        counts[fate] = counts.get(fate, 0) + r["n"]
    report = _build_report(sample_id, counts, source="classify_only")
    report.warnings.append(
        "Pre-classification counts not available (no pipeline_summary.json found). "
        "Only classification-stage fates shown."
    )
    return report


def _build_report(sample_id: str, counts: Dict[str, int], source: str) -> ReadFateReport:
    """Build a ReadFateReport from a flat counts dict."""
    report = ReadFateReport(sample_id=sample_id, source=source)

    inp = counts.get("input", 0)
    passed_prep = counts.get("passed_preprocessing", inp)  # fallback to input if no preprocessing data

    def _line(stage, fate, count, stage_input=None, note=""):
        pct_inp = count / max(1, inp) if inp else 0.0
        pct_stg = count / max(1, stage_input) if stage_input else pct_inp
        report.lines.append(ReadFateLine(
            stage=stage, fate=fate,
            label=FATE_LABELS.get(fate, fate),
            count=count,
            pct_of_input=pct_inp,
            pct_of_stage=pct_stg,
            note=note,
        ))

    def _info(stage, fate, label, note=""):
        report.lines.append(ReadFateLine(
            stage=stage, fate=fate, label=label,
            count=-1, pct_of_input=0.0, pct_of_stage=0.0, note=note,
        ))

    COUNTS_NOTE = "read names not tracked; counts only"

    # ── Preprocessing ──────────────────────────────────────────────────────────
    if inp > 0:
        _line("preprocessing", "input", inp, inp)
        for fate in ("dropped_dedup", "dropped_adapter", "dropped_short", "dropped_quality"):
            n = counts.get(fate, 0)
            if n > 0:
                _line("preprocessing", fate, n, inp, note=COUNTS_NOTE)
        _line("preprocessing", "passed_preprocessing", passed_prep, inp)

    # ── Screening (informational) ───────────────────────────────────────────────
    screen_taxa = counts.get("screen_taxa_found", -1)
    if screen_taxa >= 0:
        _info("screening", "screen_taxa_found",
              f"Taxids found by screener: {screen_taxa:,}")
        no_hit_pct = counts.get("screen_no_hit_pct", -1)
        if no_hit_pct >= 0:
            _info("screening", "screen_no_hit_pct",
                  f"Reads with no screener hit: {no_hit_pct:.1f}%",
                  note="informational only; all reads still aligned against LAST DB")

    # ── Classification ─────────────────────────────────────────────────────────
    classify_fates = [
        "assigned", "unclassified_no_hits", "unclassified_em_demoted",
        "unclassified_lca_broad", "unclassified_rank_capped",
        "unclassified_other", "contamination_flagged",
    ]
    classify_total = sum(counts.get(f, 0) for f in classify_fates)
    if classify_total > 0:
        for fate in classify_fates:
            n = counts.get(fate, 0)
            if n > 0:
                _line("classification", fate, n, classify_total)

    # ── Totals ─────────────────────────────────────────────────────────────────
    assigned = counts.get("assigned", 0)
    no_hits = counts.get("unclassified_no_hits", 0)
    novel = classify_total - assigned - no_hits  # aligned but couldn't classify
    report.totals = {
        "input": inp,
        "passed_preprocessing": passed_prep,
        "assigned": assigned,
        "unclassified_total": classify_total - assigned,
        "novel": max(0, novel),
    }
    return report


def _fate_from_pipeline_summary_only(ps: Dict, sample_id: str) -> ReadFateReport:
    """Build a ReadFateReport from pipeline_summary.json alone."""
    stages = ps.get("stages", {})
    prep = stages.get("preprocessing", {})
    screen = stages.get("screening", {})
    classify = stages.get("classification", {})

    counts: Dict[str, int] = {}
    inp = ps.get("totals", {}).get("input_reads", 0) or prep.get("raw_reads", 0)
    if inp:
        counts["input"] = inp
    for key in ("dropped_dedup", "dropped_adapter", "dropped_short", "dropped_quality"):
        v = prep.get(key, 0) or 0
        if v:
            counts[key] = v
    pp = prep.get("passed_preprocessing") or inp
    if pp:
        counts["passed_preprocessing"] = pp
    if screen.get("taxa_found") is not None:
        counts["screen_taxa_found"] = int(screen["taxa_found"])
    if screen.get("unclassified_fraction") is not None:
        counts["screen_no_hit_pct"] = float(screen["unclassified_fraction"]) * 100
    for fate in ("assigned", "unclassified_no_hits", "unclassified_em_demoted",
                 "unclassified_lca_broad", "unclassified_rank_capped", "unclassified_other"):
        v = classify.get(fate, 0) or 0
        if v:
            counts[fate] = v

    report = _build_report(sample_id, counts, source="preprocess_only")
    report.warnings.append(
        "SQLite database not found — classification-stage detail unavailable. "
        "Using pipeline_summary.json counts only."
    )
    return report


def _augment_with_pipeline_summary(report: ReadFateReport, ps: Dict) -> None:
    """Add pre-classification counts from pipeline_summary.json to an existing report."""
    stages = ps.get("stages", {})
    prep = stages.get("preprocessing", {})
    screen = stages.get("screening", {})

    inp = ps.get("totals", {}).get("input_reads", 0) or prep.get("raw_reads", 0)
    if not inp:
        return

    # Rebuild the counts dict from existing lines + new preprocessing data
    counts: Dict[str, int] = {ln.fate: ln.count for ln in report.lines if ln.count >= 0}

    counts["input"] = inp
    for key in ("dropped_dedup", "dropped_adapter", "dropped_short", "dropped_quality"):
        v = prep.get(key, 0) or 0
        if v:
            counts[key] = v
    pp = prep.get("passed_preprocessing") or 0
    if pp:
        counts["passed_preprocessing"] = pp
    if screen.get("taxa_found") is not None:
        counts["screen_taxa_found"] = int(screen["taxa_found"])
    if screen.get("unclassified_fraction") is not None:
        counts["screen_no_hit_pct"] = float(screen["unclassified_fraction"]) * 100

    # Rebuild the report in place with the combined data
    new = _build_report(report.sample_id, counts, source="full")
    report.lines = new.lines
    report.totals = new.totals
    report.source = "full"
    # Remove the "no pipeline_summary" warning if present
    report.warnings = [w for w in report.warnings if "pipeline_summary" not in w]


# ── Functions used by viewer_sqlite.py to populate the table ──────────────────

def fate_counts_from_assignments(
    assignments: list,
    preprocess_stats: Optional[Dict] = None,
    screen_stats: Optional[Dict] = None,
) -> Dict[str, Dict[str, int]]:
    """Compute per-sample fate counts from assignment objects.

    assignments: list of ReadAssignment objects (or dicts with 'sample_id'+'status').
    preprocess_stats: dict from run_metagenome_pipeline result['preprocess_stats'].
    screen_stats: dict with 'taxids_from_screener' and 'screener_unclassified_fraction'.

    Returns: {sample_id: {fate: count}}
    """
    per_sample: Dict[str, Dict[str, int]] = {}
    for a in assignments:
        sid = a.sample_id if hasattr(a, "sample_id") else a["sample_id"]
        status = a.status if hasattr(a, "status") else a.get("status", "")
        fate = _status_to_fate(status or "")
        if sid not in per_sample:
            per_sample[sid] = {}
        per_sample[sid][fate] = per_sample[sid].get(fate, 0) + 1

    # Inject preprocessing and screening stats (apply to all samples in this run)
    if preprocess_stats:
        for sid in per_sample:
            ps = preprocess_stats
            raw = ps.get("raw_reads") or 0
            if raw:
                per_sample[sid]["input"] = raw
            for src_key, fate_key in (
                ("after_dedup", None),
                ("after_adapter_check", None),
            ):
                pass  # counts computed as differences below
            after_trim = ps.get("after_trim") or 0
            after_adapter = ps.get("after_adapter_check") or after_trim
            after_dedup = ps.get("after_dedup") or after_adapter
            if raw and after_trim:
                per_sample[sid]["dropped_quality"] = raw - after_trim
            if after_trim and after_adapter:
                per_sample[sid]["dropped_adapter"] = after_trim - after_adapter
            if after_adapter and after_dedup:
                per_sample[sid]["dropped_dedup"] = after_adapter - after_dedup
            if after_dedup:
                per_sample[sid]["passed_preprocessing"] = after_dedup

    if screen_stats:
        for sid in per_sample:
            taxa_n = screen_stats.get("taxids_from_screener")
            if taxa_n is not None:
                per_sample[sid]["screen_taxa_found"] = int(taxa_n)
            frac = screen_stats.get("screener_unclassified_fraction")
            if frac is not None:
                per_sample[sid]["screen_no_hit_pct"] = int(frac * 100)

    return per_sample


def build_pipeline_summary(
    sample_id: str,
    preprocess_stats: Optional[Dict],
    screen_stats: Optional[Dict],
    classify_counts: Optional[Dict[str, int]],
) -> Dict:
    """Build the pipeline_summary.json structure from pipeline result data."""
    prep = preprocess_stats or {}
    raw = prep.get("raw_reads") or 0
    after_trim = prep.get("after_trim") or raw
    after_adapter = prep.get("after_adapter_check") or after_trim
    after_dedup = prep.get("after_dedup") or after_adapter

    summary = {
        "sample_id": sample_id,
        "stages": {
            "preprocessing": {
                "raw_reads": raw,
                "after_trim": after_trim,
                "dropped_quality": (raw - after_trim) if raw else 0,
                "after_adapter_check": after_adapter,
                "dropped_adapter": (after_trim - after_adapter) if after_trim else 0,
                "after_dedup": after_dedup,
                "dropped_dedup": (after_adapter - after_dedup) if after_adapter else 0,
                "passed_preprocessing": after_dedup,
                "note": "Read names not tracked for dropped reads (counts only)",
            },
            "screening": {
                "taxa_found": (screen_stats or {}).get("taxids_from_screener"),
                "unclassified_fraction": (screen_stats or {}).get("screener_unclassified_fraction"),
                "note": "Screening determines DB content only; all preprocessed reads go to alignment",
            },
            "classification": classify_counts or {},
        },
        "totals": {
            "input_reads": raw,
            "passed_preprocessing": after_dedup,
            "assigned": (classify_counts or {}).get("assigned", 0),
        },
    }
    return summary
