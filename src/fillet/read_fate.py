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
  rank_distribution_from_tsv(tsv_path)              → Dict[str, int]   (per sample)
  hit_filter_reason_breakdown_from_tsv(tsv_path, ...) → Dict[str, int]   (per sample)

The last two read read_assignments.tsv rather than the .fillet SQLite: the
SQLite read_assignment table's payload_json is a curated field subset that
excludes n_hits_raw and best_aln_len entirely (see write_viewer_sqlite() in
viewer_sqlite.py), which both functions need.
"""
from __future__ import annotations

import csv
import json
import sqlite3
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Set, Tuple

from .taxonomy import Taxonomy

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
    "RANK_BUCKETS",
    "rank_distribution_from_tsv",
    "DEFAULT_HIT_FILTER_THRESHOLDS",
    "hit_filter_reason_breakdown_from_tsv",
    "hit_filter_reason_breakdown_from_ledger",
    "hit_filter_reason_column_present",
    "reconcile_counts",
    "build_pipeline_summary",
    "resolve_final_taxid",
    "resolve_final_read_taxa",
    "final_classification_rows",
    "export_final_classifications",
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
    """Normalise a raw status string from read_assignment to a fate key.

    Demotion suffixes (em_coherence_lift/rank_cap/etc.) are APPENDED onto the
    read's pre-existing status in relic_lca.py, which for a read that was
    previously classified always already starts with "assigned" -- so the
    "assigned" check must come LAST, after every more-specific unclassified
    marker, or every EM-demoted/rank-capped read is silently miscounted as
    still assigned.
    """
    if not status:
        return "unclassified_other"
    s = status.lower()
    # "no_alignment" (zero raw LAST alignment blocks at all) is distinct from
    # "no_candidate"/"no_hit" (aligned, but nothing survived candidate
    # filtering) -- see relic_lca.classify_read()'s n_raw==0 branch. Must be
    # checked before the no_candidate/no_hit check below since it is a
    # different, more specific population (emit_unaligned reads).
    if "no_alignment" in s:
        return "no_alignments"
    if "no_candidate" in s or "no_hit" in s:
        return "unclassified_no_hits"
    # em_coherence_lift's own "LCA resolved too broad" sub-case embeds BOTH
    # "em_coherence_lift:unclassified" and "lca_too_broad" in the same status
    # string (relic_lca.py: status=a.status + f";em_coherence_lift:unclassified
    # (lca_too_broad:{name})"). lca_too_broad must be checked first so this
    # sub-case buckets as unclassified_lca_broad, matching the equivalent
    # (and mutually-consistent) categorization in viewer.py's
    # _build_virtual_branch_from_assignments (elif order) and
    # viewer_sqlite.py's _build_virtual_branch (explicit "NOT LIKE" exclusion).
    if "lca_too_broad" in s or "lca_broad" in s:
        return "unclassified_lca_broad"
    if "em_coherence" in s and "unclassified" in s:
        return "unclassified_em_demoted"
    if "rank_cap" in s:
        return "unclassified_rank_capped"
    if "contaminant" in s:
        return "contamination_flagged"
    if s.startswith("assigned"):
        return "assigned"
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
    # inp is legitimately 0 when no raw input-read count is available (e.g.
    # source="classify_only", no pipeline_summary.json found) -- computing a
    # percentage against a max(1, inp) floor in that case produces a
    # nonsensical inflated figure (e.g. "50000.0% of input") rather than a
    # meaningful ratio, since the floor of 1 is not a real denominator.
    if inp > 0:
        pct_a_str = f"{100 * assigned / inp:.1f}% of input"
        pct_n_str = f"{100 * novel / inp:.1f}% of input"
    else:
        pct_a_str = "N/A -- no input-read count available"
        pct_n_str = "N/A -- no input-read count available"
    for txt in [
        f"  FINAL ASSIGNED:  {assigned:>12,}  ({pct_a_str})",
        f"  NOVEL / UNKNOWN: {novel:>12,}  ({pct_n_str})  [aligned but unclassified]",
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


# ── Final gated classification (post taxon-level filter resolution) ────────────
#
# lookup_read_fate()/export_all_read_fates() above FLAG a read whose assigned
# taxon was later removed by a hard filter (excluded_by_filter), but they don't
# resolve WHAT the read's assignment collapses to after that removal -- i.e.
# what a real user actually sees for that read once the GUI/taxon_summary
# gating has run. summarize_assignments() (relic_lca.py) already implements
# this resolution for AGGREGATE per-taxon read counts (a filtered taxon's
# cumulative counts are still attributed to its surviving ancestors, since the
# cumulative-propagation pass runs once, before any hard filter deletes a row --
# see that function's own comments around its `del rows[k]` calls). This
# section reimplements the equivalent per-READ resolution, using exactly the
# same "nearest surviving ancestor" rule, driven by the filter_removals table/
# dict that summarize_assignments() already populates -- so per-read final
# counts, aggregated by ancestor-inclusion, reconstruct taxon_summary.tsv's
# cumulative_hard_reads exactly (see resolve_final_read_taxa()'s own tests for
# the concrete invariant).

def resolve_final_taxid(
    raw_taxid: str,
    sample_id: str,
    filtered_keys: Set[Tuple[str, str]],
    taxonomy: Taxonomy,
) -> Tuple[Optional[str], bool]:
    """Resolve one read's raw ``assigned_taxid`` to its FINAL taxid.

    *filtered_keys* is the set of ``(sample_id, taxid)`` pairs that
    summarize_assignments() removed from its output (its own
    ``filter_removal_log``/the persisted ``filter_removals`` table --
    covers every hard-filter removal AND the orphaned-ancestor cascade
    cleanup, so "not in this set" is exactly equivalent to "has a row in
    the final taxon_summary").

    Returns ``(final_taxid, was_filtered)``:
      - Never classified (``raw_taxid`` is ``""``/``"0"``): ``(None, False)``.
      - ``raw_taxid`` survives filtering: ``(raw_taxid, False)`` -- no change.
      - ``raw_taxid`` was filtered: walks ``taxonomy.ancestors(raw_taxid,
        include_self=False)`` nearest-first and returns the first ancestor
        NOT in *filtered_keys*, with ``was_filtered=True``.
      - The vanishingly rare case where EVERY ancestor (root included) was
        also filtered: ``(None, True)`` -- deliberately distinct from the
        "never classified" case above (same ``final_taxid=None``, but
        ``was_filtered=True`` distinguishes "reached a real answer that got
        entirely filtered out" from "never resolved to anything"). Callers
        that care about filter calibration (are the filters too strict?)
        should count this combination separately rather than lumping it in
        with truly-unclassified reads.
    """
    if not raw_taxid or raw_taxid == "0":
        return None, False
    was_filtered = (sample_id, raw_taxid) in filtered_keys
    if not was_filtered:
        return raw_taxid, False
    # Taxonomy.ancestors() returns ROOT-FIRST (immediate parent last) -- must
    # walk in REVERSE to find the NEAREST surviving ancestor first, not the
    # most distant one. (This exact direction mistake is a documented, real
    # bug class in this codebase's history -- see the taxon-damage-likelihood
    # plan's "lineage-walk direction error" finding when porting similar logic.)
    for anc in reversed(taxonomy.ancestors(raw_taxid, include_self=False)):
        if (sample_id, anc) not in filtered_keys:
            return anc, True
    return None, True


def resolve_final_read_taxa(
    assignments: Iterable[Any],
    filter_removal_log: Dict[Tuple[str, str], str],
    taxonomy: Taxonomy,
) -> Dict[Tuple[str, str], Tuple[Optional[str], bool]]:
    """Resolve every DISTINCT ``(sample_id, raw_assigned_taxid)`` pair
    appearing in *assignments* ONCE, returning a cache keyed by that pair.

    Cheap regardless of read count: bounded by the number of distinct
    (sample, taxon) pairs in a run, never by the number of reads (a taxon
    with a million reads costs exactly one ancestor walk, same as a taxon
    with one). *assignments* may be `ReadAssignment` objects (attribute
    access) or plain dicts (e.g. rows read back from `read_assignments.tsv`)
    -- both expose `sample_id`/`assigned_taxid`.
    """
    filtered_keys = set(filter_removal_log.keys())
    cache: Dict[Tuple[str, str], Tuple[Optional[str], bool]] = {}
    for a in assignments:
        sid = a.sample_id if hasattr(a, "sample_id") else a["sample_id"]
        raw = a.assigned_taxid if hasattr(a, "assigned_taxid") else a["assigned_taxid"]
        key = (sid, raw)
        if key not in cache:
            cache[key] = resolve_final_taxid(raw, sid, filtered_keys, taxonomy)
    return cache


def final_classification_rows(
    assignments: Iterable[Any],
    filter_removal_log: Dict[Tuple[str, str], str],
    taxonomy: Taxonomy,
) -> List[Dict[str, Any]]:
    """Build one final-classification row per read in *assignments*.

    Columns: read_id, sample_id, raw_assigned_taxid, raw_assigned_name,
    raw_assigned_rank, final_taxid, final_name, final_rank, was_filtered,
    filter_reason, posterior, entropy, damage_score. `raw_assigned_taxid`/
    `read_assignments.tsv`'s existing `assigned_taxid` column is left
    completely untouched elsewhere -- this is a purely additive view, not a
    replacement (see the final-gated-classification plan's explicit
    "don't silently change read_assignments.tsv's existing semantics").
    """
    cache = resolve_final_read_taxa(assignments, filter_removal_log, taxonomy)
    rows: List[Dict[str, Any]] = []
    for a in assignments:
        sid = a.sample_id if hasattr(a, "sample_id") else a["sample_id"]
        raw = a.assigned_taxid if hasattr(a, "assigned_taxid") else a["assigned_taxid"]
        final_taxid, was_filtered = cache[(sid, raw)]
        rows.append({
            "read_id": a.read_id if hasattr(a, "read_id") else a["read_id"],
            "sample_id": sid,
            "raw_assigned_taxid": raw,
            "raw_assigned_name": a.assigned_name if hasattr(a, "assigned_name") else a.get("assigned_name", ""),
            "raw_assigned_rank": a.assigned_rank if hasattr(a, "assigned_rank") else a.get("assigned_rank", ""),
            "final_taxid": final_taxid or "",
            "final_name": taxonomy.name(final_taxid) if final_taxid else "",
            "final_rank": taxonomy.rank(final_taxid) if final_taxid else "",
            "was_filtered": was_filtered,
            "filter_reason": filter_removal_log.get((sid, raw), ""),
            "posterior": a.posterior if hasattr(a, "posterior") else a.get("posterior", ""),
            "entropy": a.entropy if hasattr(a, "entropy") else a.get("entropy", ""),
            "damage_score": a.damage_score if hasattr(a, "damage_score") else a.get("damage_score", ""),
        })
    return rows


def export_final_classifications(
    db_path: str | Path,
    output_path: str | Path,
    taxonomy: Taxonomy,
    sample_id: Optional[str] = None,
) -> int:
    """Build the final-classification TSV directly from an existing ``.fillet``
    SQLite database + its persisted ``filter_removals`` table -- the
    retroactive path for re-scoring already-completed runs (no reclassification
    needed). Returns the row count written.
    """
    db_path = Path(db_path)
    output_path = Path(output_path)
    if not db_path.exists():
        raise FileNotFoundError(f"Database not found: {db_path}")

    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    try:
        # NOTE: damage_score is NOT a read_assignment column in the .fillet
        # SQLite schema (only a curated subset is persisted there -- see this
        # module's own docstring) -- final_classification_rows() below still
        # emits a damage_score field for API consistency with the TSV-sourced
        # path, it just comes back empty here, same limitation
        # export_all_read_fates() already has for n_hits_raw/best_aln_len.
        query = (
            "SELECT read_id, sample_id, assigned_taxid, assigned_name, assigned_rank, "
            "posterior, entropy FROM read_assignment"
        )
        params: tuple = ()
        if sample_id:
            query += " WHERE sample_id=?"
            params = (sample_id,)

        filter_removal_log: Dict[Tuple[str, str], str] = {}
        if _has_table(con, "filter_removals"):
            rquery = "SELECT sample_id, taxid, filter_name FROM filter_removals"
            rparams: tuple = ()
            if sample_id:
                rquery += " WHERE sample_id=?"
                rparams = (sample_id,)
            for r in con.execute(rquery, rparams):
                filter_removal_log[(r["sample_id"], r["taxid"])] = r["filter_name"]

        rows = [dict(r) for r in con.execute(query, params)]
        final_rows = final_classification_rows(rows, filter_removal_log, taxonomy)

        n = 0
        with output_path.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh, delimiter="\t")
            fieldnames = list(final_rows[0].keys()) if final_rows else [
                "read_id", "sample_id", "raw_assigned_taxid", "raw_assigned_name",
                "raw_assigned_rank", "final_taxid", "final_name", "final_rank",
                "was_filtered", "filter_reason", "posterior", "entropy", "damage_score",
            ]
            writer.writerow(fieldnames)
            for row in final_rows:
                writer.writerow([row[f] for f in fieldnames])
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


def reconcile_counts(
    preprocess_stats: Optional[Dict],
    n_assignment_rows: int,
    n_maf_reads: Optional[int] = None,
) -> Dict:
    """Audit whether every preprocessed read is accounted for by exactly one
    read_assignments.tsv row.

    This is the structural guarantee that a bug class like the zero-LAST-hit
    population (a read that never gets a row in read_assignments.tsv because
    group_hits_by_read() only ever sees read_ids present in the hit stream)
    cannot silently recur without a loud signal. ``n_in_maf``/``n_unaligned``
    are diagnostic detail about WHERE an imbalance comes from; ``balances``
    is the top-level invariant and does not itself depend on n_maf_reads
    being available (it may be expensive to compute on a multi-GB MAF, so
    callers may omit it).
    """
    prep = preprocess_stats or {}
    n_raw = prep.get("raw_reads") or 0
    n_after_trim = prep.get("after_trim") or n_raw
    n_after_adapter = prep.get("after_adapter_check") or n_after_trim
    n_after_dedup = prep.get("after_dedup") or n_after_adapter

    n_unaligned = (
        (n_after_dedup - n_maf_reads)
        if (n_after_dedup and n_maf_reads is not None)
        else None
    )
    balances = (n_assignment_rows == n_after_dedup) if n_after_dedup else None

    return {
        "n_raw": n_raw,
        "n_after_trim": n_after_trim,
        "n_after_adapter": n_after_adapter,
        "n_after_dedup": n_after_dedup,
        "n_in_maf": n_maf_reads,
        "n_assignment_rows": n_assignment_rows,
        "n_unaligned": n_unaligned,
        "balances": balances,
    }


def build_pipeline_summary(
    sample_id: str,
    preprocess_stats: Optional[Dict],
    screen_stats: Optional[Dict],
    classify_counts: Optional[Dict[str, int]],
    n_assignment_rows: Optional[int] = None,
    n_maf_reads: Optional[int] = None,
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
    if n_assignment_rows is not None:
        summary["reconciliation"] = reconcile_counts(
            preprocess_stats, n_assignment_rows, n_maf_reads
        )
    return summary


# ── Rank distribution ───────────────────────────────────────────────────────────
# "How many reads resolved at each taxonomic depth" -- distinct from the
# per-TAXON rank grouping in batch_display._query_fillet() (species/genus/family
# only, for the "top taxa" printout), this counts every READ, across the full
# rank vocabulary, including reads that never got a valid rank at all.

RANK_BUCKETS = (
    "subspecies_or_below",  # forma/varietas/subspecies/strain/biotype/... (level 0-2)
    "species",               # species (level 3) -- includes species subgroup/group (4-5)
    "genus",                 # subgenus/section/genus (level 6-7)
    "family",                # subtribe/tribe/subfamily/family (level 8-11)
    "order_or_above",        # superfamily .. cellular root (level 12+)
    "not_assigned",          # aligned (n_hits_raw > 0) but no valid taxon resolved
    "not_aligned",           # zero raw hits -- never even had a candidate
)


def _rank_bucket(assigned_rank: Optional[str]) -> str:
    """Map an assigned_rank string to one of RANK_BUCKETS[:5] (taxonomic buckets
    only -- callers handle not_assigned/not_aligned separately since those
    aren't derived from assigned_rank at all, e.g. "no rank" reads are unresolved,
    not a rank called "no rank")."""
    from .builddb import _RANK_LEVEL
    level = _RANK_LEVEL.get((assigned_rank or "").strip().lower())
    if level is None:
        return "order_or_above"   # unrecognised/"no rank"-but-resolved -- treat as coarse
    if level <= 2:
        return "subspecies_or_below"
    if level <= 5:
        return "species"
    if level <= 7:
        return "genus"
    if level <= 11:
        return "family"
    return "order_or_above"


def _read_int(row: Dict[str, str], key: str) -> Optional[int]:
    v = row.get(key)
    if v is None or v == "":
        return None
    try:
        return int(float(v))
    except (ValueError, TypeError):
        return None


def _read_float(row: Dict[str, str], key: str) -> Optional[float]:
    v = row.get(key)
    if v is None or v == "":
        return None
    try:
        return float(v)
    except (ValueError, TypeError):
        return None


def rank_distribution_from_tsv(tsv_path: str | Path) -> Dict[str, int]:
    """Count reads per RANK_BUCKETS bucket for one sample's read_assignments.tsv.

    Unlike the taxon-level rank grouping used for "top taxa" printouts, this
    tallies every READ (not every taxon) across the full rank vocabulary,
    including reads that never resolved to any taxon at all -- split into
    "not_assigned" (aligned, had candidate hits, but RELIC-LCA couldn't call a
    taxon) vs "not_aligned" (zero raw hits, never had a candidate in the first
    place).

    Reads read_assignments.tsv rather than the .fillet SQLite: the SQLite
    read_assignment table only carries a curated field subset in its
    payload_json (see write_viewer_sqlite() in viewer_sqlite.py) that excludes
    n_hits_raw and best_aln_len entirely -- the TSV has every ReadAssignment
    dataclass field as its own column (assignments_to_rows() uses asdict()).
    """
    tsv_path = Path(tsv_path)
    if not tsv_path.exists():
        raise FileNotFoundError(f"read_assignments.tsv not found: {tsv_path}")

    bucket_counts = {b: 0 for b in RANK_BUCKETS}
    with open(tsv_path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            status = (row.get("status") or "").lower()
            if status.startswith("assigned"):
                bucket = _rank_bucket(row.get("assigned_rank"))
            elif (_read_int(row, "n_hits_raw") or 0) <= 0:
                bucket = "not_aligned"
            else:
                bucket = "not_assigned"
            bucket_counts[bucket] += 1
    return bucket_counts


# ── Hit-filter reason breakdown (approximate) ───────────────────────────────────
# For reads that never got a valid candidate hit (n_hits_raw > 0 but every hit
# failed _hit_passes() in relic_lca.py), approximate WHY using the single best
# raw hit's fields that DO survive onto the ReadAssignment row (best_bitscore,
# best_pident, best_qcov, best_aln_len, read_len) -- the full raw per-hit table
# isn't persisted, so this checks only the best hit, in the same order
# _hit_passes() checks them, and reports the FIRST threshold it would have
# failed. It cannot see evalue (never stored per read) or the taxonomy-exists
# check, so those fall into "other" -- this is a diagnostic approximation, not
# an exact replay of the filter.

DEFAULT_HIT_FILTER_THRESHOLDS: Dict[str, float] = {
    # Matches src/fillet/data/default_config.toml [hit_filters] -- the values
    # actually in effect for any run that didn't override them via --config.
    "min_bitscore": 40.0,
    "min_aln_len": 24,
    "min_pident": 80.0,
    "min_qcov": 0.0,
    "min_read_len": 24,
    "max_read_len": 0,
}

HIT_FILTER_REASON_BUCKETS = (
    "not_aligned",       # zero raw hits at all
    "low_bitscore",
    "short_alignment",
    "low_identity",
    "low_query_coverage",
    "read_length",       # too short (or too long, if max_read_len is set)
    "other",             # evalue / unknown taxid / no distinguishing threshold found
)


def _hit_filter_reason(row: Dict[str, str], thresholds: Dict[str, float]) -> str:
    if (_read_int(row, "n_hits_raw") or 0) <= 0:
        return "not_aligned"
    bitscore = _read_float(row, "best_bitscore")
    aln_len = _read_int(row, "best_aln_len")
    pident = _read_float(row, "best_pident")
    qcov = _read_float(row, "best_qcov")
    read_len = _read_int(row, "read_len")
    if bitscore is not None and bitscore < thresholds["min_bitscore"]:
        return "low_bitscore"
    if aln_len is not None and aln_len < thresholds["min_aln_len"]:
        return "short_alignment"
    if pident is not None and pident < thresholds["min_pident"]:
        return "low_identity"
    if thresholds["min_qcov"] > 0 and qcov is not None and qcov < thresholds["min_qcov"]:
        return "low_query_coverage"
    if read_len is not None:
        if thresholds["min_read_len"] and read_len < thresholds["min_read_len"]:
            return "read_length"
        if thresholds["max_read_len"] and read_len > thresholds["max_read_len"]:
            return "read_length"
    return "other"


def hit_filter_reason_breakdown_from_tsv(
    tsv_path: str | Path,
    thresholds: Optional[Dict[str, float]] = None,
) -> Dict[str, int]:
    """Approximate WHY reads with no valid candidate hit failed, for one
    sample's read_assignments.tsv.

    LEGACY / approximate: this is now the fallback for read_assignments.tsv
    files written before the read-fate ledger plan's Phase 2 (relic_lca's
    ReadAssignment.hit_filter_reason column, set by the exact same
    _hit_reject_reason() predicate _hit_passes() itself uses). This function
    can only infer from the best hit's bitscore/aln_len/pident/qcov/read_len
    -- it cannot see evalue or the taxonomy.exists() check at all, and only
    ever looks at the single best-bitscore hit rather than the full
    distribution of raw hits. Prefer hit_filter_reason_breakdown_from_ledger()
    (check hit_filter_reason_column_present() first) whenever the column is
    available.

    Only covers reads whose status indicates no candidate hits survived hit
    filtering (see read_fate._status_to_fate's "no_candidate"/"no_hit" match) --
    assigned reads and reads unclassified for other reasons (EM-demoted,
    rank-capped, LCA-too-broad) are not included, since they DID have a valid
    candidate hit. Pass the run's actual [hit_filters] config values as
    `thresholds` for an accurate breakdown; defaults to the bundled
    default_config.toml values otherwise (see DEFAULT_HIT_FILTER_THRESHOLDS).
    """
    thresholds = {**DEFAULT_HIT_FILTER_THRESHOLDS, **(thresholds or {})}
    tsv_path = Path(tsv_path)
    if not tsv_path.exists():
        raise FileNotFoundError(f"read_assignments.tsv not found: {tsv_path}")

    bucket_counts = {b: 0 for b in HIT_FILTER_REASON_BUCKETS}
    with open(tsv_path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            fate = _status_to_fate(row.get("status") or "")
            if fate != "unclassified_no_hits":
                continue
            bucket_counts[_hit_filter_reason(row, thresholds)] += 1
    return bucket_counts


# Maps relic_lca._hit_reject_reason()'s exact 8-value vocabulary onto
# HIT_FILTER_REASON_BUCKETS' legacy names, so callers (e.g. batch_display.py's
# table) can render either source through the same bucket keys. "not_aligned"
# is deliberately absent here -- a row reaches this mapping only when its
# status maps to the "unclassified_no_hits" fate, which by construction always
# has n_raw > 0 (n_raw == 0 is the separate "no_alignments" fate/emit_unaligned
# path) -- so hit_filter_reason is always populated for these rows.
_EXACT_REASON_TO_BUCKET: Dict[str, str] = {
    "min_bitscore": "low_bitscore",
    "max_evalue": "other",
    "min_aln_len": "short_alignment",
    "min_pident": "low_identity",
    "min_qcov": "low_query_coverage",
    "min_read_len": "read_length",
    "max_read_len": "read_length",
    "unknown_taxid": "other",
}


def hit_filter_reason_column_present(tsv_path: str | Path) -> bool:
    """True if *tsv_path* has the exact hit_filter_reason column (read-fate
    ledger plan Phase 2+), so a caller can prefer
    hit_filter_reason_breakdown_from_ledger() over the legacy
    hit_filter_reason_breakdown_from_tsv() approximation."""
    tsv_path = Path(tsv_path)
    if not tsv_path.exists():
        return False
    with open(tsv_path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return bool(reader.fieldnames) and "hit_filter_reason" in reader.fieldnames


def hit_filter_reason_breakdown_from_ledger(tsv_path: str | Path) -> Dict[str, int]:
    """Exact WHY breakdown for reads with no valid candidate hit, reading the
    real relic_lca.ReadAssignment.hit_filter_reason column directly instead of
    hit_filter_reason_breakdown_from_tsv()'s post-hoc approximation. Returns
    the same HIT_FILTER_REASON_BUCKETS keys as the legacy function (see
    _EXACT_REASON_TO_BUCKET) so callers don't need separate rendering logic.
    """
    tsv_path = Path(tsv_path)
    if not tsv_path.exists():
        raise FileNotFoundError(f"read_assignments.tsv not found: {tsv_path}")

    bucket_counts = {b: 0 for b in HIT_FILTER_REASON_BUCKETS}
    with open(tsv_path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            fate = _status_to_fate(row.get("status") or "")
            if fate != "unclassified_no_hits":
                continue
            exact = row.get("hit_filter_reason") or ""
            bucket_counts[_EXACT_REASON_TO_BUCKET.get(exact, "other")] += 1
    return bucket_counts
