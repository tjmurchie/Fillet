"""supplementary_report — a single, publication-ready per-taxon evidence table.

Combines every authenticity-relevant metric Fillet computes (already present on
``TaxonSummary``) with a small set of additional per-read aggregates that are
NOT currently summarized anywhere else (mean/min/max percent identity, mean
bitscore, mean e-value) into one flat table suitable for direct use as a
manuscript supplementary data file. This is intentionally broader in scope
than ``report.write_metamerge_tables()``/``write_megan_wide()`` (report.py),
which produce narrow, MetaMerge-import-shaped tables for merging with
Holi/metaDMG output -- this module instead produces a standalone, complete
table that needs no external tool to interpret.

Key functions:
  aggregate_read_stats_by_taxon()   -- per-(sample_id, taxid) pident/bitscore/
                                        evalue aggregates from ReadAssignment rows
  build_supplementary_rows()        -- merges TaxonSummary fields + the above
                                        into flat output rows
  write_supplementary_report()      -- writes the rows to TSV (always) and XLSX
                                        (if openpyxl is installed)
  load_summaries_from_fillet_db()   -- reconstruct TaxonSummary objects from an
                                        existing .fillet file's `summary` table
  load_read_stats_from_fillet_db()  -- same, for the pident/bitscore/evalue
                                        aggregates, reading read_assignment directly

Called by: cli.py (cmd_supplementary_report, and automatically at the end of
           cmd_metagenome's classification stage)
Calls:     relic_lca.py (ReadAssignment, TaxonSummary types)
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple
import csv

from .relic_lca import ReadAssignment, TaxonSummary


# Per-read aggregates that do NOT already exist on TaxonSummary. Fragment-length
# statistics (median_frag_len, min_frag_len, max_frag_len, frac_reads_24_30bp)
# are deliberately NOT recomputed here -- they already exist on TaxonSummary
# (see relic_lca.py's _fragment_length_stats()) and are pulled from there instead.
_READ_STAT_FIELDS = (
    "mean_pident", "min_pident", "max_pident",
    "mean_bitscore", "mean_evalue", "n_reads_with_hit_stats",
)

# TaxonSummary fields carried through verbatim into the supplementary report,
# in display order. Grouped to match the metric categories a reviewer would
# expect: identity, read counts, fragment length, damage, breadth/stacking,
# authenticity, contamination/ecology.
_SUMMARY_FIELDS = (
    "sample_id", "taxid", "name", "rank",
    # Read counts
    "direct_hard_reads", "cumulative_hard_reads",
    "direct_weighted_reads", "cumulative_weighted_reads",
    # Fragment length (already computed on TaxonSummary; see length_incorporation work)
    "median_frag_len", "min_frag_len", "max_frag_len", "frac_reads_24_30bp",
    "short_fragment_only",
    # Damage / authentication
    "mean_damage_score", "max_damage_score", "estimated_damage_rate",
    "terminus_ct_5p", "terminus_ga_3p",
    "damage_breadth_d2", "damage_peak_source_taxid", "damage_peak_source_name",
    # Breadth / stacking / windows
    "unique_references", "best_reference_breadth", "mean_reference_breadth",
    "n_covered_windows", "mean_windows_per_ref",
    "stack_concentration", "coverage_gini", "stack_excess_score", "max_per_ref_ses",
    # Composite scoring / tiering
    "composite_authenticity", "authenticity_tier", "authenticity_badge",
    "confidence_tier", "n_support_lines",
    # Contamination / ecology / uniqueness
    "blank_fraction", "eco_support", "pal_support", "fos_support", "fos_evidence_text",
    "mean_hit_uniqueness", "barcode_fraction", "direct_conflicted_fraction",
    "locus_breakdown_json",
    "flags",
)

SUPPLEMENTARY_REPORT_FIELDS: Tuple[str, ...] = _SUMMARY_FIELDS[:8] + _READ_STAT_FIELDS + _SUMMARY_FIELDS[8:]

# Column-header notes for fields whose meaning is easy to misread; written as a
# leading comment block by write_supplementary_report() and available here for
# any caller (e.g. a manuscript-methods paragraph) that wants the exact wording.
FIELD_NOTES: Dict[str, str] = {
    "mean_pident": (
        "Mean percent identity of directly-assigned reads to their aligned reference "
        "window (read-vs-reference). This is NOT a genome-wide Average Nucleotide "
        "Identity (ANI) comparison between two assemblies -- Fillet does not compute "
        "formal ANI, which requires whole-genome alignment between two complete "
        "sequences, not read-vs-reference identity from short-read alignments."
    ),
    "min_pident": "Minimum percent identity among directly-assigned reads (the 'range of identities' floor).",
    "max_pident": "Maximum percent identity among directly-assigned reads (the 'range of identities' ceiling).",
    "mean_bitscore": "Mean LAST/BLAST bitscore of directly-assigned reads' best alignment.",
    "mean_evalue": "Mean e-value of directly-assigned reads' best alignment (arithmetic mean, not -log10; e-values span many orders of magnitude and skew heavily -- consider reporting the geometric mean or median separately if summarizing for a table caption).",
    "n_reads_with_hit_stats": "Number of directly-assigned reads that contributed to the pident/bitscore/evalue aggregates above (may be less than direct_hard_reads if any reads lack retained alignment detail).",
    "damage_breadth_d2": (
        "Effective-breadth dampener for this taxon's attributed damage peak (see the "
        "damage-spoke 'beacon' fix): the effective number of distinct child lineages "
        "contributing evidence at the node the peak was attributed to. d2=1.0 means a "
        "single narrow, coherent source (full confidence in the reported peak); "
        "d2>>1.0 means the peak was pooled across many heterogeneous descendants and "
        "should be trusted less. Defaults to 1.0 (no dampening) when unmeasured."
    ),
    "damage_peak_source_taxid": (
        "Taxid of the node (this taxon or one of its descendants) that the "
        "max_terminus_ct_5p/max_terminus_ga_3p peak values (not the terminus_ct_5p/"
        "terminus_ga_3p pooled-mean fields above, which are a different pair of columns) "
        "were actually attributed to, after the exact-binomial significance gate. Empty "
        "if no node in this taxon's subtree cleared the significance gate."
    ),
    "damage_peak_source_name": "Display name matching damage_peak_source_taxid, for convenience.",
    "locus_breakdown_json": (
        "Per-taxon supporting-loci breakdown (JSON): {locus_label: {reads, mean_weight}} for "
        "directly-assigned reads. locus_label is a real gene name (e.g. 'cytb', '16S_rRNA', "
        "'rbcL') when known, 'unnamed conserved region' for an anonymous UniqWeight conserved "
        "run with no gene-name match yet, or 'genomic' for hits with no locus classification. "
        "mean_weight is the mean post-relaxation barcode/locus downweight factor (1.0 = full "
        "weight, e.g. 0.05-0.5 = single-locus-stacking downweight) applied to reads in that bucket."
    ),
}

# Column-header notes specific to the optional Simulation Summary sheet/file
# (SIMULATION_SUMMARY_FIELDS), kept separate from FIELD_NOTES above since these
# fields never appear in the main per-read supplementary table.
SIMULATION_FIELD_NOTES: Dict[str, str] = {
    "recall": (
        "Fraction of this taxon's ELIGIBLE simulated reads that received ANY "
        "classification call at all, rather than going unclassified -- does NOT "
        "mean those calls were correct. A taxon can show recall = 1.0 while every "
        "call is FP severe. See divergence/mean_tas for whether the calls were "
        "actually right."
    ),
}

# Per-true-taxon Simulation Mode rollup (see simulation.py's TaxonSimSummary) --
# folded into the supplementary report as an optional second section/sheet when
# --simulation ground truth is available, rather than a fully separate report,
# so a single publication-ready output carries both the real classification
# evidence AND (for simulated benchmark runs) the ground-truth grading in one
# place. Field order matches taxon_summaries_to_rows()'s existing TSV output
# (cli.py's _run_inline_simulation_scoring / `fillet score-simulation`) exactly,
# so rows built from either source are interchangeable.
SIMULATION_SUMMARY_FIELDS: Tuple[str, ...] = (
    "taxid", "name", "n_simulated", "n_TP_exact", "n_TP_conservative", "n_near_TP", "n_pTP",
    "n_FP_moderate", "n_FP_severe", "n_FP_moderate_species", "n_FP_moderate_ancestral",
    "n_FP_severe_species", "n_FP_severe_ancestral", "n_unclassified", "n_TN",
    "recall", "divergence", "mean_tas",
    "n_input_reads", "n_never_aligned", "recall_of_input", "mean_tas_of_input",
)


def simulation_summary_dict_to_rows(
    sim_summary: Dict[str, Dict[str, object]],
) -> List[Dict[str, object]]:
    """Flatten ViewerDB.simulation_summary()'s {taxid: {...}} shape into row
    dicts matching SIMULATION_SUMMARY_FIELDS (taxid promoted to a real column).
    Use this when regenerating a report from an existing .fillet file; a fresh
    --simulation run already has row-shaped data from taxon_summaries_to_rows()
    and doesn't need this conversion.

    recall/divergence/mean_tas are formatted with the same ``f"{x:.6g}"`` this
    module's own SIMULATION_SUMMARY_FIELDS docstring promises for
    taxon_summaries_to_rows() -- ViewerDB.simulation_summary() returns raw
    SQLite floats, which would otherwise render at full double precision
    instead of matching a fresh run's formatting.
    """
    rows: List[Dict[str, object]] = []
    for taxid, fields in sim_summary.items():
        row = {"taxid": taxid}
        row.update(fields)
        for f in ("recall", "divergence", "mean_tas"):
            if f in row and isinstance(row[f], (int, float)):
                row[f] = f"{row[f]:.6g}"
        rows.append(row)
    return rows


def aggregate_read_stats_by_taxon(
    assignments: Iterable[ReadAssignment],
) -> Dict[Tuple[str, str], Dict[str, float]]:
    """Aggregate per-read pident/bitscore/evalue stats by (sample_id, assigned_taxid).

    Only reads with a real classification (assigned_taxid != "0") contribute.
    Aggregates are computed over reads DIRECTLY assigned to each exact taxon
    node (matching the "direct_*" convention used elsewhere on TaxonSummary),
    not rolled up through descendant nodes.
    """
    sums: Dict[Tuple[str, str], Dict[str, float]] = {}
    for a in assignments:
        if not a.assigned_taxid or a.assigned_taxid == "0":
            continue
        key = (a.sample_id, a.assigned_taxid)
        bucket = sums.setdefault(key, {
            "pident_sum": 0.0, "pident_min": None, "pident_max": None,
            "bitscore_sum": 0.0, "evalue_sum": 0.0, "n": 0,
        })
        bucket["pident_sum"] += a.best_pident
        bucket["pident_min"] = a.best_pident if bucket["pident_min"] is None else min(bucket["pident_min"], a.best_pident)
        bucket["pident_max"] = a.best_pident if bucket["pident_max"] is None else max(bucket["pident_max"], a.best_pident)
        bucket["bitscore_sum"] += a.best_bitscore
        bucket["evalue_sum"] += a.best_evalue
        bucket["n"] += 1

    out: Dict[Tuple[str, str], Dict[str, float]] = {}
    for key, bucket in sums.items():
        n = bucket["n"]
        out[key] = {
            "mean_pident": bucket["pident_sum"] / n if n else 0.0,
            "min_pident": bucket["pident_min"] if bucket["pident_min"] is not None else 0.0,
            "max_pident": bucket["pident_max"] if bucket["pident_max"] is not None else 0.0,
            "mean_bitscore": bucket["bitscore_sum"] / n if n else 0.0,
            "mean_evalue": bucket["evalue_sum"] / n if n else 0.0,
            "n_reads_with_hit_stats": n,
        }
    return out


def build_supplementary_rows(
    summaries: List[TaxonSummary],
    read_stats: Optional[Dict[Tuple[str, str], Dict[str, float]]] = None,
) -> List[Dict[str, object]]:
    """Merge TaxonSummary fields with per-read aggregates into flat output rows.

    ``read_stats`` should be the output of aggregate_read_stats_by_taxon() keyed
    by (sample_id, taxid); taxa with no matching entry (e.g. ancestor-only nodes
    with no directly-assigned reads) get zero-filled read-stat columns.
    """
    read_stats = read_stats or {}
    rows: List[Dict[str, object]] = []
    for s in summaries:
        if s.taxid == "0":
            continue
        row: Dict[str, object] = {f: getattr(s, f, "") for f in _SUMMARY_FIELDS}
        stats = read_stats.get((s.sample_id, s.taxid))
        if stats:
            row.update(stats)
        else:
            row.update({f: 0.0 if f != "n_reads_with_hit_stats" else 0 for f in _READ_STAT_FIELDS})
        rows.append(row)
    return rows


def write_supplementary_report(
    rows: List[Dict[str, object]],
    out_prefix: str | Path,
    write_xlsx: bool = True,
    simulation_rows: Optional[List[Dict[str, object]]] = None,
) -> Dict[str, str]:
    """Write the supplementary report to TSV (always) and XLSX (if requested and
    openpyxl is installed). Returns a dict of format -> path actually written.

    ``simulation_rows`` (Phase B follow-up: folding a Simulation Mode summary
    into this report, deferred at the time -- see SIMULATION_SUMMARY_FIELDS)
    is optional; when given and non-empty, a companion
    ``*.supplementary_report_simulation.tsv`` is written, and (if an XLSX is
    also written) a second "Simulation Summary" sheet is added to the same
    workbook. Omitted entirely for a non-simulation run -- no empty file/sheet
    is written, matching this project's "absence means not run, not run-with-
    nothing-found" convention for optional Simulation Mode outputs.
    """
    out_prefix = Path(out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    written: Dict[str, str] = {}

    tsv_path = out_prefix.with_suffix(".supplementary_report.tsv") if out_prefix.suffix else Path(str(out_prefix) + ".supplementary_report.tsv")
    with tsv_path.open("w", encoding="utf-8", newline="") as fh:
        for field, note in FIELD_NOTES.items():
            fh.write(f"# {field}: {note}\n")
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=list(SUPPLEMENTARY_REPORT_FIELDS), extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    written["tsv"] = str(tsv_path)

    if simulation_rows:
        sim_tsv_path = out_prefix.with_suffix(".supplementary_report_simulation.tsv") if out_prefix.suffix else Path(str(out_prefix) + ".supplementary_report_simulation.tsv")
        with sim_tsv_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, delimiter="\t", fieldnames=list(SIMULATION_SUMMARY_FIELDS), extrasaction="ignore")
            writer.writeheader()
            for row in simulation_rows:
                writer.writerow(row)
        written["simulation_tsv"] = str(sim_tsv_path)

    if write_xlsx:
        xlsx_path = _write_xlsx(rows, tsv_path.with_suffix(".xlsx"), simulation_rows=simulation_rows)
        if xlsx_path:
            written["xlsx"] = str(xlsx_path)

    return written


# metrics_json (the `summary` table's per-taxon blob written by viewer_sqlite.py's
# write_viewer_sqlite()) renames exactly these two TaxonSummary fields for
# historical/display reasons; every other key matches the dataclass field name
# directly. mean_hit_uniqueness is not persisted into metrics_json at all
# (a separate, pre-existing gap noted here rather than silently worked around)
# and defaults to 0.0 when reconstructed from an existing .fillet file.
_METRICS_JSON_RENAMES: Dict[str, str] = {
    "hard_reads": "cumulative_hard_reads",
    "weighted_reads": "cumulative_weighted_reads",
}


def load_read_stats_from_fillet_db(db_path: str | Path) -> Dict[Tuple[str, str], Dict[str, float]]:
    """Aggregate mean/min/max pident, mean bitscore, mean evalue directly from an
    existing .fillet SQLite file's read_assignment.payload_json, without needing
    to reconstruct full ReadAssignment objects."""
    import json
    import sqlite3
    from types import SimpleNamespace

    con = sqlite3.connect(str(db_path))
    con.row_factory = sqlite3.Row
    try:
        def _rows():
            for r in con.execute(
                "SELECT sample_id, assigned_taxid, payload_json FROM read_assignment "
                "WHERE assigned_taxid != '0'"
            ):
                try:
                    payload = json.loads(r["payload_json"] or "{}")
                except (json.JSONDecodeError, TypeError):
                    payload = {}
                yield SimpleNamespace(
                    sample_id=r["sample_id"],
                    assigned_taxid=r["assigned_taxid"],
                    best_pident=float(payload.get("best_pident") or 0.0),
                    best_bitscore=float(payload.get("best_bitscore") or 0.0),
                    best_evalue=float(payload.get("best_evalue") or 0.0),
                )
        return aggregate_read_stats_by_taxon(_rows())
    finally:
        con.close()


def load_summaries_from_fillet_db(db_path: str | Path) -> List[TaxonSummary]:
    """Reconstruct TaxonSummary objects from an existing .fillet file's `summary`
    table for taxa/samples where no in-memory summaries are available (e.g.
    regenerating the supplementary report from a previously-classified run)."""
    import json
    import sqlite3
    from dataclasses import fields as _dc_fields

    known_fields = {f.name for f in _dc_fields(TaxonSummary)}
    con = sqlite3.connect(str(db_path))
    con.row_factory = sqlite3.Row
    try:
        names = {str(r["taxid"]): (r["name"], r["rank"]) for r in con.execute("SELECT taxid, name, rank FROM taxon")}
        out: List[TaxonSummary] = []
        for r in con.execute("SELECT taxid, sample_id, metrics_json, flags FROM summary"):
            taxid = str(r["taxid"])
            try:
                metrics = json.loads(r["metrics_json"] or "{}")
            except (json.JSONDecodeError, TypeError):
                metrics = {}
            kwargs: Dict[str, object] = {}
            for key, value in metrics.items():
                if value is None:
                    continue  # let the dataclass's own default stand rather than pass None
                field_name = _METRICS_JSON_RENAMES.get(key, key)
                if field_name in known_fields:
                    kwargs[field_name] = value
            name, rank = names.get(taxid, ("", ""))
            out.append(TaxonSummary(
                taxid=taxid, sample_id=str(r["sample_id"]), name=name, rank=rank,
                flags=r["flags"] or "",
                **kwargs,
            ))
        return out
    finally:
        con.close()


def _write_xlsx(
    rows: List[Dict[str, object]],
    path: Path,
    simulation_rows: Optional[List[Dict[str, object]]] = None,
) -> Optional[Path]:
    """Best-effort XLSX writer. Returns None (does not raise) if openpyxl is
    not installed, so callers can treat XLSX as a nice-to-have."""
    try:
        import openpyxl
        from openpyxl.styles import Font, PatternFill, Alignment
    except ImportError:
        return None

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Supplementary Report"

    header_fill = PatternFill("solid", fgColor="2B5797")
    header_font = Font(bold=True, color="FFFFFF", size=10)
    ws.append(list(SUPPLEMENTARY_REPORT_FIELDS))
    for cell in ws[1]:
        cell.fill = header_fill
        cell.font = header_font
        cell.alignment = Alignment(horizontal="center")

    for row in rows:
        ws.append([row.get(f, "") for f in SUPPLEMENTARY_REPORT_FIELDS])

    if simulation_rows:
        sim_ws = wb.create_sheet("Simulation Summary")
        sim_ws.append(list(SIMULATION_SUMMARY_FIELDS))
        for cell in sim_ws[1]:
            cell.fill = header_fill
            cell.font = header_font
            cell.alignment = Alignment(horizontal="center")
        for row in simulation_rows:
            sim_ws.append([row.get(f, "") for f in SIMULATION_SUMMARY_FIELDS])

    # A second sheet documenting the field notes, so the workbook is
    # self-explanatory without needing this module's docstring.
    notes_ws = wb.create_sheet("Field Notes")
    notes_ws.append(["Field", "Note"])
    for cell in notes_ws[1]:
        cell.font = Font(bold=True)
    for field, note in FIELD_NOTES.items():
        notes_ws.append([field, note])
    if simulation_rows:
        for field, note in SIMULATION_FIELD_NOTES.items():
            notes_ws.append([field, note])
    notes_ws.column_dimensions["A"].width = 24
    notes_ws.column_dimensions["B"].width = 100

    path.parent.mkdir(parents=True, exist_ok=True)
    wb.save(str(path))
    return path
