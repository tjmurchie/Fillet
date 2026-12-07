"""Tests for fillet.read_fate and fillet.assembly_readiness."""
from __future__ import annotations

import json
import sqlite3
import tempfile
from pathlib import Path

import pytest

from fillet.read_fate import (
    ReadFateReport,
    ReadFateLine,
    _status_to_fate,
    _build_report,
    _augment_with_pipeline_summary,
    _load_fate_from_assignments,
    build_pipeline_summary,
    fate_counts_from_assignments,
    reconcile_and_persist_classification_fates,
    format_fate_table,
    read_fate_from_sqlite,
    lookup_read_fate,
    export_all_read_fates,
    reconcile_counts,
    FATE_LABELS,
    STATUS_TO_FATE,
    resolve_final_taxid,
    resolve_final_read_taxa,
    final_classification_rows,
    export_final_classifications,
)
from fillet.assembly_readiness import (
    AssemblyCandidate,
    DEFAULT_THRESHOLDS,
    CORRECTION_FACTORS,
    GENOME_TYPE_SIZES,
    _assess_taxon,
    _assign_tier,
    _genome_type_from_context,
    _kingdom_from_taxon_map,
    _passes_min_tier,
    _merge_thresholds,
    format_candidates_table,
    get_assembly_candidates,
)


# ──────────────────────────────────────────────────────────────
# Fixtures
# ──────────────────────────────────────────────────────────────

def _make_fillet_db(path: str, assignments=None, fate_counts=None) -> None:
    """Create a minimal .fillet SQLite with read_assignment + read_fate_summary."""
    con = sqlite3.connect(path)
    con.executescript("""
        CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);
        CREATE TABLE taxon(taxid TEXT PRIMARY KEY, parent_taxid TEXT, name TEXT, rank TEXT);
        CREATE TABLE summary(taxid TEXT, sample_id TEXT, metrics_json TEXT NOT NULL,
                             flags TEXT DEFAULT '', PRIMARY KEY(taxid, sample_id));
        CREATE TABLE read_assignment(
            read_key TEXT PRIMARY KEY, read_id TEXT, sample_id TEXT,
            assigned_taxid TEXT, assigned_name TEXT, assigned_rank TEXT,
            posterior REAL, entropy REAL, status TEXT, reason TEXT,
            read_len INTEGER, read_sequence TEXT, payload_json TEXT NOT NULL
        );
        CREATE TABLE IF NOT EXISTS read_fate_summary(
            sample_id TEXT NOT NULL, stage TEXT NOT NULL, fate TEXT NOT NULL,
            count INTEGER NOT NULL DEFAULT 0, PRIMARY KEY(sample_id, stage, fate)
        );
        CREATE TABLE IF NOT EXISTS pipeline_params(
            stage TEXT NOT NULL, param_key TEXT NOT NULL, param_value TEXT,
            PRIMARY KEY(stage, param_key)
        );
    """)
    con.execute("INSERT INTO meta VALUES ('schema_version', '5')")
    con.execute("INSERT INTO meta VALUES ('samples', '[\"S1\"]')")

    # Taxonomy: root > bacteria > E.coli species; root > animals > Bison genus > B.bison
    for row in [
        ("1",    None,  "root",               "no rank"),
        ("2",    "1",   "Bacteria",           "superkingdom"),
        ("1224", "2",   "Proteobacteria",     "phylum"),
        ("1236", "1224","Gammaproteobacteria","class"),
        ("91347","1236","Enterobacterales",   "order"),
        ("543",  "91347","Enterobacteriaceae","family"),
        ("561",  "543", "Escherichia",        "genus"),
        ("562",  "561", "Escherichia coli",   "species"),
        ("33208","1",   "Metazoa",            "kingdom"),
        ("9895", "33208","Artiodactyla",      "order"),
        ("9900", "9895","Bovidae",            "family"),
        ("9904", "9900","Bison",              "genus"),
        ("9901", "9904","Bison bison",        "species"),
    ]:
        con.execute("INSERT INTO taxon VALUES (?,?,?,?)", row)

    # Summaries
    ecoli_metrics = json.dumps({
        "direct_weighted_reads": 250, "n_covered_windows": 35,
        "mean_windows_per_ref": 28.0, "stack_concentration": 0.15,
        "composite_authenticity": 0.72, "direct_conflicted_fraction": 0.05,
    })
    bison_metrics = json.dumps({
        "direct_weighted_reads": 80, "n_covered_windows": 10,
        "mean_windows_per_ref": 9.0, "stack_concentration": 0.22,
        "composite_authenticity": 0.81, "direct_conflicted_fraction": 0.10,
    })
    con.execute("INSERT INTO summary VALUES ('562', 'S1', ?, '')", (ecoli_metrics,))
    con.execute("INSERT INTO summary VALUES ('9901', 'S1', ?, '')", (bison_metrics,))

    # Read assignments
    if assignments is None:
        assignments = [
            ("k1", "r001", "S1", "562", "Escherichia coli", "species", 0.95, 0.1, "assigned", "ok", 65, None, "{}"),
            ("k2", "r002", "S1", "562", "Escherichia coli", "species", 0.92, 0.2, "assigned", "ok", 60, None, "{}"),
            ("k3", "r003", "S1", "0",   "",                 "",        0.0,  1.5, "unclassified:no_candidate_hits", "no hits", 45, None, "{}"),
            ("k4", "r004", "S1", "0",   "",                 "",        0.0,  2.0, "unclassified:em_coherence_lift:unclassified", "em", 55, None, "{}"),
            ("k5", "r005", "S1", "9901","Bison bison",      "species", 0.88, 0.3, "assigned", "ok", 70, None, "{}"),
        ]
    for row in assignments:
        con.execute("INSERT INTO read_assignment VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)", row)

    # Fate summary
    if fate_counts is None:
        fate_counts = [
            ("S1", "preprocessing", "input",              1000),
            ("S1", "preprocessing", "dropped_dedup",       120),
            ("S1", "preprocessing", "dropped_adapter",      30),
            ("S1", "preprocessing", "passed_preprocessing", 850),
            ("S1", "screening",     "screen_taxa_found",     15),
            ("S1", "classification","assigned",             600),
            ("S1", "classification","unclassified_no_hits", 150),
            ("S1", "classification","unclassified_em_demoted", 100),
        ]
    for row in fate_counts:
        con.execute("INSERT INTO read_fate_summary VALUES (?,?,?,?)", row)

    con.execute("INSERT INTO pipeline_params VALUES ('classify','ref_mode','organelles')")

    con.commit()
    con.close()


@pytest.fixture
def db_path(tmp_path):
    p = tmp_path / "test.fillet"
    _make_fillet_db(str(p))
    return str(p)


# ──────────────────────────────────────────────────────────────
# read_fate: _status_to_fate
# ──────────────────────────────────────────────────────────────

def test_status_to_fate_assigned():
    assert _status_to_fate("assigned") == "assigned"

def test_status_to_fate_assigned_with_suffix():
    assert _status_to_fate("assigned;high_entropy_species") == "assigned"

def test_status_to_fate_no_hits():
    assert _status_to_fate("unclassified:no_candidate_hits") == "unclassified_no_hits"

def test_status_to_fate_no_alignment():
    # Distinct from no_candidate_hits: zero raw LAST alignment blocks at all
    # (emit_unaligned reads, read-fate ledger plan Phase 1), not "aligned but
    # nothing passed filters".
    assert _status_to_fate("unclassified:no_alignment") == "no_alignments"

def test_status_to_fate_em_demoted():
    assert _status_to_fate("unclassified:em_coherence_lift:unclassified") == "unclassified_em_demoted"

def test_status_to_fate_lca_broad():
    assert _status_to_fate("unclassified:lca_too_broad:family") == "unclassified_lca_broad"

def test_status_to_fate_rank_capped():
    assert _status_to_fate("rank_cap:unclassified(phylum)") == "unclassified_rank_capped"

def test_status_to_fate_empty():
    assert _status_to_fate("") == "unclassified_other"

# 2026-07 audit finding: relic_lca.py APPENDS demotion suffixes onto a read's
# pre-existing status (e.g. dc_replace(a, status=a.status + ";rank_cap:...")),
# which for a previously-classified read always already starts with
# "assigned". The above tests used synthetic status strings that never had
# that real "assigned" prefix, masking a check-order bug where the blanket
# startswith("assigned") check fired before the more-specific demotion
# checks. These use the REAL shape relic_lca.py actually produces.

def test_status_to_fate_em_demoted_with_real_assigned_prefix():
    assert _status_to_fate("assigned;em_coherence_lift:unclassified") == "unclassified_em_demoted"

def test_status_to_fate_em_demoted_lca_too_broad_with_real_assigned_prefix():
    """em_coherence_lift's own "LCA resolved too broad" sub-case must bucket as
    unclassified_lca_broad, not unclassified_em_demoted -- matching viewer.py's
    _build_virtual_branch_from_assignments and viewer_sqlite.py's
    _build_virtual_branch, which both correctly special-case this exact status
    shape. An earlier version of this test wrongly asserted
    unclassified_em_demoted here without cross-checking those two files."""
    assert _status_to_fate(
        "assigned;em_coherence_lift:unclassified(lca_too_broad:Mammalia)"
    ) == "unclassified_lca_broad"

def test_status_to_fate_rank_capped_with_real_assigned_prefix():
    assert _status_to_fate("assigned;rank_cap:unclassified(Bison bison@species)") == "unclassified_rank_capped"

def test_status_to_fate_em_lift_to_real_taxon_still_counts_as_assigned():
    """em_coherence_lift that re-assigns to a broader but still-real taxon
    (not a demotion to unclassified) must still count as assigned."""
    assert _status_to_fate("assigned;em_coherence_lift:Bison bison->Bovidae") == "assigned"


# ──────────────────────────────────────────────────────────────
# read_fate: FATE_LABELS vocabulary (L6 audit finding)
# ──────────────────────────────────────────────────────────────

def test_fate_labels_has_no_dead_with_alignments_or_novel_reads_entries():
    """with_alignments and novel_reads were declared in FATE_LABELS but no
    code path ever produced or read either key: _status_to_fate() only ever
    emits "no_alignments" for the LAST-alignment stage (never
    "with_alignments"), and the real "novel" concept lives under the
    differently-named report.totals["novel"] key computed in _build_report()
    (both real display sites -- format_fate_table()'s "NOVEL / UNKNOWN" line
    and read_fate_panel.py -- read totals["novel"] directly and hardcode
    their own literal label instead of looking anything up in FATE_LABELS).
    The vocabulary should only contain the 18 fate keys some code path
    actually produces or consumes."""
    assert "with_alignments" not in FATE_LABELS
    assert "novel_reads" not in FATE_LABELS
    assert len(FATE_LABELS) == 18  # +assigned_rolled_up (ledger final_fate alias of excluded_by_filter)


def test_fate_labels_covers_every_status_to_fate_output():
    """Every fate key _status_to_fate() can actually return must have a
    label registered in FATE_LABELS -- guards against the vocabulary and the
    real producer (_status_to_fate) drifting apart in either direction."""
    sample_statuses = [
        "assigned",
        "assigned;em_coherence_lift:unclassified",
        "assigned;em_coherence_lift:unclassified(lca_too_broad:Mammalia)",
        "assigned;rank_cap:unclassified(Bison bison@species)",
        "unclassified:no_candidate_hits",
        "unclassified:no_alignment",
        "unclassified:contaminant",
        "",
        "garbage_status",
    ]
    produced = {_status_to_fate(s) for s in sample_statuses}
    assert produced <= set(FATE_LABELS)


# ──────────────────────────────────────────────────────────────
# read_fate: _build_report
# ──────────────────────────────────────────────────────────────

def test_build_report_basic():
    counts = {"input": 1000, "dropped_dedup": 100, "passed_preprocessing": 900,
              "assigned": 600, "unclassified_no_hits": 200}
    report = _build_report("S1", counts, "test")
    assert report.sample_id == "S1"
    assert report.count("assigned") == 600
    assert report.count("input") == 1000

def test_build_report_totals():
    counts = {"input": 1000, "assigned": 600, "unclassified_no_hits": 100,
              "unclassified_em_demoted": 50}
    report = _build_report("S1", counts, "test")
    assert report.totals["assigned"] == 600
    assert report.totals["input"] == 1000

def test_build_report_pct_of_input():
    counts = {"input": 1000, "assigned": 500}
    report = _build_report("S1", counts, "test")
    assigned_line = next(l for l in report.lines if l.fate == "assigned")
    assert abs(assigned_line.pct_of_input - 0.5) < 0.01

def test_build_report_empty_counts():
    report = _build_report("S1", {}, "test")
    assert report.totals["input"] == 0
    assert report.totals["assigned"] == 0


# ──────────────────────────────────────────────────────────────
# read_fate: build_pipeline_summary
# ──────────────────────────────────────────────────────────────

def test_build_pipeline_summary_structure():
    ps = build_pipeline_summary(
        sample_id="S1",
        preprocess_stats={"raw_reads": 1000, "after_trim": 950, "after_adapter_check": 920,
                          "after_dedup": 800},
        screen_stats={"taxids_from_screener": 50, "screener_unclassified_fraction": 0.25},
        classify_counts={"assigned": 500, "unclassified_no_hits": 100},
    )
    assert ps["sample_id"] == "S1"
    assert ps["stages"]["preprocessing"]["raw_reads"] == 1000
    assert ps["stages"]["preprocessing"]["dropped_dedup"] == 120
    assert ps["stages"]["screening"]["taxa_found"] == 50
    assert ps["stages"]["classification"]["assigned"] == 500

def test_build_pipeline_summary_dropped_calcs():
    ps = build_pipeline_summary(
        sample_id="S1",
        preprocess_stats={"raw_reads": 1000, "after_trim": 900,
                          "after_adapter_check": 880, "after_dedup": 800},
        screen_stats=None, classify_counts=None,
    )
    assert ps["stages"]["preprocessing"]["dropped_quality"] == 100
    assert ps["stages"]["preprocessing"]["dropped_adapter"] == 20
    assert ps["stages"]["preprocessing"]["dropped_dedup"] == 80


def test_build_pipeline_summary_omits_reconciliation_by_default():
    # Non-regression: callers that don't pass n_assignment_rows (every call
    # site before Phase 0) must get exactly the same dict shape as before.
    ps = build_pipeline_summary(
        sample_id="S1",
        preprocess_stats={"raw_reads": 1000, "after_dedup": 800},
        screen_stats=None, classify_counts=None,
    )
    assert "reconciliation" not in ps


def test_build_pipeline_summary_includes_reconciliation_when_requested():
    ps = build_pipeline_summary(
        sample_id="S1",
        preprocess_stats={"raw_reads": 1000, "after_dedup": 800},
        screen_stats=None, classify_counts=None,
        n_assignment_rows=800, n_maf_reads=750,
    )
    assert ps["reconciliation"]["balances"] is True
    assert ps["reconciliation"]["n_unaligned"] == 50


# ──────────────────────────────────────────────────────────────
# read_fate: reconcile_counts
# ──────────────────────────────────────────────────────────────

def test_reconcile_counts_balances_when_every_read_has_a_row():
    rec = reconcile_counts(
        {"raw_reads": 1000, "after_trim": 950, "after_adapter_check": 920, "after_dedup": 800},
        n_assignment_rows=800,
        n_maf_reads=780,
    )
    assert rec["balances"] is True
    assert rec["n_raw"] == 1000
    assert rec["n_after_dedup"] == 800
    assert rec["n_in_maf"] == 780
    assert rec["n_unaligned"] == 20


def test_reconcile_counts_flags_the_invisible_zero_alignment_population():
    # This is the exact bug class Phase 0 exists to make measurable: reads
    # that passed preprocessing but never got a row in read_assignments.tsv
    # because group_hits_by_read() only sees read_ids present in the hit
    # stream (plan Part 3, Gap A).
    rec = reconcile_counts(
        {"raw_reads": 86016, "after_dedup": 86016},
        n_assignment_rows=67097,
        n_maf_reads=67097,
    )
    assert rec["balances"] is False
    assert rec["n_unaligned"] == 86016 - 67097


def test_reconcile_counts_tolerates_missing_maf_read_count():
    # n_maf_reads may be omitted (e.g. caller skips scanning a huge MAF) --
    # "balances" must still be computable since it does not depend on it.
    rec = reconcile_counts(
        {"raw_reads": 1000, "after_dedup": 800},
        n_assignment_rows=800,
        n_maf_reads=None,
    )
    assert rec["balances"] is True
    assert rec["n_in_maf"] is None
    assert rec["n_unaligned"] is None


def test_reconcile_counts_handles_no_preprocess_stats():
    rec = reconcile_counts(None, n_assignment_rows=0, n_maf_reads=None)
    assert rec["n_raw"] == 0
    assert rec["balances"] is None  # n_after_dedup is 0/falsy -- nothing to compare


# ──────────────────────────────────────────────────────────────
# read_fate: format_fate_table
# ──────────────────────────────────────────────────────────────

def test_format_table_output():
    counts = {"input": 1000, "dropped_dedup": 100, "passed_preprocessing": 900,
              "assigned": 600, "unclassified_no_hits": 100}
    report = _build_report("S1", counts, "full")
    out = format_fate_table(report, fmt="table")
    assert "S1" in out
    assert "600" in out
    assert "Input reads" in out

def test_format_tsv_output():
    counts = {"input": 1000, "assigned": 600}
    report = _build_report("S1", counts, "full")
    out = format_fate_table(report, fmt="tsv")
    assert "stage\tfate\t" in out
    lines = out.strip().split("\n")
    assert len(lines) >= 2

def test_format_json_output():
    counts = {"input": 1000, "assigned": 600}
    report = _build_report("S1", counts, "full")
    out = format_fate_table(report, fmt="json")
    parsed = json.loads(out)
    assert parsed["sample_id"] == "S1"
    assert "stages" in parsed


def test_format_table_totals_show_na_when_input_count_unavailable():
    """source="classify_only" (read_fate_from_sqlite() with no
    pipeline_summary.json) never populates an "input" count, so
    totals["input"] is legitimately 0 -- the FINAL ASSIGNED/NOVEL totals
    must not compute a percentage against that as if it were a real
    denominator (previously produced a nonsensical "50000.0% of input")."""
    counts = {"assigned": 500, "unclassified_no_hits": 100}
    report = _build_report("S1", counts, "classify_only")
    assert report.totals["input"] == 0
    out = format_fate_table(report, fmt="table")
    assert "% of input" not in out.split("FINAL ASSIGNED")[1].split("\n")[0]
    assert "N/A" in out


def test_format_table_totals_show_real_percentage_when_input_known():
    counts = {"input": 1000, "assigned": 600}
    report = _build_report("S1", counts, "full")
    out = format_fate_table(report, fmt="table")
    assert "60.0% of input" in out


# ──────────────────────────────────────────────────────────────
# read_fate: read_fate_from_sqlite
# ──────────────────────────────────────────────────────────────

def test_read_fate_from_sqlite_basic(db_path):
    reports = read_fate_from_sqlite(db_path)
    assert len(reports) == 1
    r = reports[0]
    assert r.sample_id == "S1"
    assert r.count("assigned") == 600
    assert r.count("input") == 1000

def test_read_fate_from_sqlite_sample_filter(db_path):
    reports = read_fate_from_sqlite(db_path, sample_id="S1")
    assert len(reports) == 1

def test_read_fate_from_sqlite_nonexistent_sample(db_path):
    reports = read_fate_from_sqlite(db_path, sample_id="NOPE")
    assert reports == []

def test_read_fate_from_sqlite_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        read_fate_from_sqlite(str(tmp_path / "ghost.fillet"))

def test_read_fate_from_sqlite_fallback_to_assignments(tmp_path):
    """When read_fate_summary table is absent, falls back to read_assignment."""
    p = tmp_path / "old.fillet"
    _make_fillet_db(str(p), fate_counts=[])  # empty fate_counts → table exists but empty
    # Remove the fate table to simulate old schema
    con = sqlite3.connect(str(p))
    con.execute("DROP TABLE IF EXISTS read_fate_summary")
    con.commit()
    con.close()
    reports = read_fate_from_sqlite(str(p))
    assert len(reports) == 1
    r = reports[0]
    assert r.count("assigned") == 3  # from assignments fixture (3 assigned rows)


def test_read_fate_from_sqlite_primary_path_reconciles_excluded_by_filter(tmp_path):
    """Round-3 fix: the PRIMARY read_fate_summary-backed path (present on
    EVERY pipeline-produced .fillet file -- write_read_fate_summary() in
    viewer_sqlite.py always writes it) must agree with lookup_read_fate()/
    export_all_read_fates() on filtered-taxon reads too, not just the
    read_fate_summary-absent fallback (_load_fate_from_assignments, fixed in
    round 2). read_fate_summary's own pre-aggregated 'assigned' count was
    computed at write time, before filter_removals existed, so without this
    fix it silently still counts both filtered reads as 'assigned'."""
    p = tmp_path / "primary_path.fillet"
    con = sqlite3.connect(str(p))
    con.executescript("""
        CREATE TABLE summary(taxid TEXT, sample_id TEXT, metrics_json TEXT NOT NULL,
                             flags TEXT DEFAULT '', PRIMARY KEY(taxid, sample_id));
        CREATE TABLE filter_removals(sample_id TEXT, taxid TEXT, filter_name TEXT);
        CREATE TABLE read_assignment(
            read_key TEXT PRIMARY KEY, read_id TEXT, sample_id TEXT,
            assigned_taxid TEXT, assigned_name TEXT, assigned_rank TEXT,
            posterior REAL, entropy REAL, status TEXT, reason TEXT,
            read_len INTEGER, read_sequence TEXT, payload_json TEXT NOT NULL
        );
        CREATE TABLE read_fate_summary(
            sample_id TEXT NOT NULL, stage TEXT NOT NULL, fate TEXT NOT NULL,
            count INTEGER NOT NULL DEFAULT 0, PRIMARY KEY(sample_id, stage, fate)
        );
    """)
    con.execute(
        "INSERT INTO filter_removals VALUES ('S1', '337726', 'max_stack_concentration_filter')"
    )
    for row in [
        ("k1", "r001", "S1", "337726", "Xerinae", "subfamily", 0.60, 0.5, "assigned", "ok", 65, None, "{}"),
        ("k2", "r002", "S1", "337726", "Xerinae", "subfamily", 0.55, 0.6, "assigned", "ok", 60, None, "{}"),
        ("k5", "r005", "S1", "9901", "Bison bison", "species", 0.88, 0.3, "assigned", "ok", 70, None, "{}"),
    ]:
        con.execute("INSERT INTO read_assignment VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)", row)
    # read_fate_summary as written at pipeline-run time, BEFORE filter_removals
    # existed -- it (wrongly, at write time) counted all 3 reads as "assigned".
    con.execute("INSERT INTO read_fate_summary VALUES ('S1','preprocessing','input',3)")
    con.execute("INSERT INTO read_fate_summary VALUES ('S1','classification','assigned',3)")
    con.commit()
    con.close()

    reports = read_fate_from_sqlite(str(p))
    assert len(reports) == 1
    r = reports[0]
    assert r.source == "full"  # confirms the read_fate_summary path ran, not the fallback
    assert r.count("excluded_by_filter") == 2, (
        "the primary read_fate_summary-backed path must also reclassify "
        "filtered-taxon reads as excluded_by_filter, matching lookup_read_fate"
    )
    assert r.count("assigned") == 1, (
        "sum-preserving reclassification: the 2 filtered reads must move OUT "
        "of the pre-aggregated 'assigned' count, not be double-counted"
    )
    assert r.count("input") == 3, "untouched preprocessing-stage count"


def test_read_fate_from_sqlite_primary_path_unchanged_when_nothing_to_reconcile(db_path):
    """When no filter_removals/contaminant flags exist (the common case,
    e.g. the default db_path fixture), the primary path's read_fate_summary
    counts must pass through completely untouched -- no spurious full
    read_assignment rescan/rewrite when there's nothing to reconcile."""
    reports = read_fate_from_sqlite(db_path)
    r = reports[0]
    assert r.count("assigned") == 600
    assert r.count("unclassified_no_hits") == 150
    assert r.count("unclassified_em_demoted") == 100


def test_reconcile_and_persist_classification_fates_write_time_then_fast_read(tmp_path):
    """Round-4 perf fix: reconcile_and_persist_classification_fates() (called
    once at write time from metagenome.py, right after write_read_fate_summary()
    and write_filter_removals() have both run) must persist the SAME
    reconciled classification-stage counts _reconcile_table_classification_
    fates() used to recompute on every single read (round 3) -- plus a
    marker row -- so a freshly-written file's read_fate_from_sqlite() primary
    path never has to touch read_assignment/filter_removals again. Proven
    here the hard way: drop both tables after reconciling and confirm the
    read path still works from the persisted counts alone."""
    p = tmp_path / "write_time.fillet"
    con = sqlite3.connect(str(p))
    con.executescript("""
        CREATE TABLE summary(taxid TEXT, sample_id TEXT, metrics_json TEXT NOT NULL,
                             flags TEXT DEFAULT '', PRIMARY KEY(taxid, sample_id));
        CREATE TABLE filter_removals(sample_id TEXT, taxid TEXT, filter_name TEXT);
        CREATE TABLE read_assignment(
            read_key TEXT PRIMARY KEY, read_id TEXT, sample_id TEXT,
            assigned_taxid TEXT, assigned_name TEXT, assigned_rank TEXT,
            posterior REAL, entropy REAL, status TEXT, reason TEXT,
            read_len INTEGER, read_sequence TEXT, payload_json TEXT NOT NULL
        );
        CREATE TABLE read_fate_summary(
            sample_id TEXT NOT NULL, stage TEXT NOT NULL, fate TEXT NOT NULL,
            count INTEGER NOT NULL DEFAULT 0, PRIMARY KEY(sample_id, stage, fate)
        );
    """)
    con.execute(
        "INSERT INTO filter_removals VALUES ('S1', '337726', 'max_stack_concentration_filter')"
    )
    for row in [
        ("k1", "r001", "S1", "337726", "Xerinae", "subfamily", 0.60, 0.5, "assigned", "ok", 65, None, "{}"),
        ("k2", "r002", "S1", "337726", "Xerinae", "subfamily", 0.55, 0.6, "assigned", "ok", 60, None, "{}"),
        ("k5", "r005", "S1", "9901", "Bison bison", "species", 0.88, 0.3, "assigned", "ok", 70, None, "{}"),
    ]:
        con.execute("INSERT INTO read_assignment VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)", row)
    # read_fate_summary as write_read_fate_summary() leaves it: raw, written
    # BEFORE filter_removals existed -- (wrongly, at this point) 3 "assigned".
    con.execute("INSERT INTO read_fate_summary VALUES ('S1','preprocessing','input',3)")
    con.execute("INSERT INTO read_fate_summary VALUES ('S1','classification','assigned',3)")
    con.commit()
    con.close()

    reconcile_and_persist_classification_fates(str(p), "S1")

    # The persisted counts themselves must already be correct...
    con = sqlite3.connect(str(p))
    con.row_factory = sqlite3.Row
    rows = {r["fate"]: r["count"] for r in con.execute(
        "SELECT fate, count FROM read_fate_summary WHERE sample_id='S1'"
    )}
    con.close()
    assert rows.get("excluded_by_filter") == 2
    assert rows.get("assigned") == 1
    assert rows.get("input") == 3, "untouched preprocessing-stage row"
    assert rows.get("_write_time_reconciled") == 1, "marker row must be written"

    # ...and read_fate_from_sqlite() must not re-derive them from
    # read_assignment/filter_removals at all once the marker is present --
    # patch the (expensive) reconciliation helper to blow up if it's ever
    # called, and confirm the read path still succeeds (reading the
    # already-correct persisted counts straight through).
    import fillet.read_fate as _rf_mod

    def _must_not_be_called(*a, **kw):
        raise AssertionError(
            "_reconcile_table_classification_fates must NOT run at read time "
            "for a file carrying _WRITE_TIME_RECONCILED_MARKER"
        )

    orig = _rf_mod._reconcile_table_classification_fates
    _rf_mod._reconcile_table_classification_fates = _must_not_be_called
    try:
        reports = read_fate_from_sqlite(str(p))
    finally:
        _rf_mod._reconcile_table_classification_fates = orig
    assert len(reports) == 1
    r = reports[0]
    assert r.source == "full"
    assert r.count("excluded_by_filter") == 2
    assert r.count("assigned") == 1
    assert r.count("input") == 3


def test_reconcile_and_persist_classification_fates_noop_when_no_fate_table(tmp_path):
    """Defensive no-op: a sample with no read_fate_summary rows at all (e.g.
    write_read_fate_summary() itself was skipped) must not raise."""
    p = tmp_path / "empty.fillet"
    con = sqlite3.connect(str(p))
    con.execute(
        "CREATE TABLE read_fate_summary(sample_id TEXT, stage TEXT, fate TEXT, count INTEGER)"
    )
    con.commit()
    con.close()
    reconcile_and_persist_classification_fates(str(p), "S1")  # must not raise


def test_load_fate_from_assignments_contamination_flagged_from_real_taxon_flag():
    """The read_fate_summary-absent fallback builder must agree with
    lookup_read_fate/export_all_read_fates -- reads assigned to a
    user_contaminant-flagged taxon (562: r001, r002) count as
    contamination_flagged, not assigned, and the total "assigned" count drops
    by exactly that many (sum-preserving reclassification, not double-counting)."""
    con = sqlite3.connect(":memory:")
    con.row_factory = sqlite3.Row
    con.executescript("""
        CREATE TABLE summary(taxid TEXT, sample_id TEXT, metrics_json TEXT NOT NULL,
                             flags TEXT DEFAULT '', PRIMARY KEY(taxid, sample_id));
        CREATE TABLE read_assignment(
            read_key TEXT PRIMARY KEY, read_id TEXT, sample_id TEXT,
            assigned_taxid TEXT, assigned_name TEXT, assigned_rank TEXT,
            posterior REAL, entropy REAL, status TEXT, reason TEXT,
            read_len INTEGER, read_sequence TEXT, payload_json TEXT NOT NULL
        );
    """)
    con.execute("INSERT INTO summary VALUES ('562', 'S1', '{}', 'user_contaminant')")
    for row in [
        ("k1", "r001", "S1", "562", "Escherichia coli", "species", 0.95, 0.1, "assigned", "ok", 65, None, "{}"),
        ("k2", "r002", "S1", "562", "Escherichia coli", "species", 0.92, 0.2, "assigned", "ok", 60, None, "{}"),
        ("k5", "r005", "S1", "9901", "Bison bison", "species", 0.88, 0.3, "assigned", "ok", 70, None, "{}"),
    ]:
        con.execute("INSERT INTO read_assignment VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)", row)
    con.commit()

    report = _load_fate_from_assignments(con, "S1")
    assert report.count("contamination_flagged") == 2
    assert report.count("assigned") == 1


def test_load_fate_from_assignments_reconciles_excluded_by_filter():
    """Round-2 fix: this builder must agree with lookup_read_fate/
    export_all_read_fates on FILTERED-TAXON reads too -- a read assigned to
    a taxon that filter_removals later removed must count as
    excluded_by_filter, not silently fall through to _status_to_fate's plain
    "assigned" (status alone has no way to know about a POST-classification
    hard-filter removal). This is the actually-specified audit-item (d)
    disagreement (filtered-taxon reads), distinct from the contamination
    reconciliation already fixed above."""
    con = sqlite3.connect(":memory:")
    con.row_factory = sqlite3.Row
    con.executescript("""
        CREATE TABLE summary(taxid TEXT, sample_id TEXT, metrics_json TEXT NOT NULL,
                             flags TEXT DEFAULT '', PRIMARY KEY(taxid, sample_id));
        CREATE TABLE filter_removals(sample_id TEXT, taxid TEXT, filter_name TEXT);
        CREATE TABLE read_assignment(
            read_key TEXT PRIMARY KEY, read_id TEXT, sample_id TEXT,
            assigned_taxid TEXT, assigned_name TEXT, assigned_rank TEXT,
            posterior REAL, entropy REAL, status TEXT, reason TEXT,
            read_len INTEGER, read_sequence TEXT, payload_json TEXT NOT NULL
        );
    """)
    con.execute(
        "INSERT INTO filter_removals VALUES ('S1', '337726', 'max_stack_concentration_filter')"
    )
    for row in [
        ("k1", "r001", "S1", "337726", "Xerinae", "subfamily", 0.60, 0.5, "assigned", "ok", 65, None, "{}"),
        ("k2", "r002", "S1", "337726", "Xerinae", "subfamily", 0.55, 0.6, "assigned", "ok", 60, None, "{}"),
        ("k5", "r005", "S1", "9901", "Bison bison", "species", 0.88, 0.3, "assigned", "ok", 70, None, "{}"),
    ]:
        con.execute("INSERT INTO read_assignment VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)", row)
    con.commit()

    report = _load_fate_from_assignments(con, "S1")
    assert report.count("excluded_by_filter") == 2, (
        "the 2 reads assigned to a filter_removals-removed taxon must count "
        "as excluded_by_filter, matching lookup_read_fate/export_all_read_fates"
    )
    assert report.count("assigned") == 1, (
        "sum-preserving reclassification: the 2 filtered reads must move OUT "
        "of assigned, not be double-counted"
    )


def test_load_fate_from_assignments_contamination_takes_priority_over_filter():
    """When a read's taxon is BOTH filter_removals-removed AND
    user_contaminant-flagged, contamination wins -- matching the SAME
    priority order lookup_read_fate/export_all_read_fates already use (a
    contaminant flag is a more specific, deliberate user signal than an
    incidental later hard-filter removal)."""
    con = sqlite3.connect(":memory:")
    con.row_factory = sqlite3.Row
    con.executescript("""
        CREATE TABLE summary(taxid TEXT, sample_id TEXT, metrics_json TEXT NOT NULL,
                             flags TEXT DEFAULT '', PRIMARY KEY(taxid, sample_id));
        CREATE TABLE filter_removals(sample_id TEXT, taxid TEXT, filter_name TEXT);
        CREATE TABLE read_assignment(
            read_key TEXT PRIMARY KEY, read_id TEXT, sample_id TEXT,
            assigned_taxid TEXT, assigned_name TEXT, assigned_rank TEXT,
            posterior REAL, entropy REAL, status TEXT, reason TEXT,
            read_len INTEGER, read_sequence TEXT, payload_json TEXT NOT NULL
        );
    """)
    con.execute("INSERT INTO summary VALUES ('562', 'S1', '{}', 'user_contaminant')")
    con.execute(
        "INSERT INTO filter_removals VALUES ('S1', '562', 'min_composite_authenticity')"
    )
    con.execute(
        "INSERT INTO read_assignment VALUES "
        "('k1','r001','S1','562','Escherichia coli','species',0.95,0.1,'assigned','ok',65,NULL,'{}')"
    )
    con.commit()

    report = _load_fate_from_assignments(con, "S1")
    assert report.count("contamination_flagged") == 1
    assert not report.count("excluded_by_filter"), (
        "count() returns None (not 0) for a fate never seen -- confirms the "
        "read was NOT also double-bucketed under excluded_by_filter"
    )


# ──────────────────────────────────────────────────────────────
# read_fate: lookup_read_fate (per-read search)
# ──────────────────────────────────────────────────────────────

def test_lookup_read_fate_found_assigned(db_path):
    results = lookup_read_fate(db_path, "r001")
    assert len(results) == 1
    r = results[0]
    assert r["read_id"] == "r001"
    assert r["sample_id"] == "S1"
    assert r["assigned_taxid"] == "562"
    assert r["assigned_name"] == "Escherichia coli"
    assert r["fate"] == "assigned"
    assert r["excluded_by_filter"] is None

def test_lookup_read_fate_found_unclassified(db_path):
    results = lookup_read_fate(db_path, "r003")
    assert len(results) == 1
    assert results[0]["fate"] == "unclassified_no_hits"
    assert results[0]["excluded_by_filter"] is None

def test_lookup_read_fate_not_found(db_path):
    """A read_id absent from read_assignment (e.g. dropped in preprocessing,
    or simply nonexistent) returns an empty list, not an error."""
    assert lookup_read_fate(db_path, "no_such_read") == []

def test_lookup_read_fate_missing_db(tmp_path):
    with pytest.raises(FileNotFoundError):
        lookup_read_fate(str(tmp_path / "ghost.fillet"), "r001")

def test_lookup_read_fate_excluded_by_filter(db_path):
    """When the read's assigned taxon appears in filter_removals, fate flips
    to excluded_by_filter and the filter name is surfaced."""
    from fillet.viewer_sqlite import write_filter_removals
    write_filter_removals(db_path, [
        {"sample_id": "S1", "taxid": "562", "filter_name": "min_composite_authenticity"},
    ])
    results = lookup_read_fate(db_path, "r001")
    assert len(results) == 1
    assert results[0]["fate"] == "excluded_by_filter"
    assert results[0]["excluded_by_filter"] == "min_composite_authenticity"

def test_lookup_read_fate_unaffected_taxon_not_flagged(db_path):
    """Only reads whose OWN assigned taxon was removed are reclassified --
    reads assigned to a different (surviving) taxon are untouched."""
    from fillet.viewer_sqlite import write_filter_removals
    write_filter_removals(db_path, [
        {"sample_id": "S1", "taxid": "562", "filter_name": "min_composite_authenticity"},
    ])
    results = lookup_read_fate(db_path, "r005")  # assigned to 9901, not 562
    assert results[0]["fate"] == "assigned"
    assert results[0]["excluded_by_filter"] is None


def _flag_user_contaminant(db_path, taxid, sample_id="S1"):
    con = sqlite3.connect(db_path)
    con.execute("UPDATE summary SET flags='user_contaminant' WHERE taxid=? AND sample_id=?",
                (taxid, sample_id))
    con.commit()
    con.close()


def test_lookup_read_fate_contamination_flagged_from_real_taxon_flag(db_path):
    """A read whose assigned taxon carries the user_contaminant flag (summary.flags,
    same source viewer_sqlite.py's _build_virtual_branch GUI tree already uses) must
    resolve to contamination_flagged -- NOT the old dead read_assignment.status text
    check (status never actually contains "contaminant")."""
    _flag_user_contaminant(db_path, "562")
    results = lookup_read_fate(db_path, "r001")
    assert len(results) == 1
    assert results[0]["fate"] == "contamination_flagged"


def test_lookup_read_fate_contamination_takes_priority_over_excluded_by_filter(db_path):
    """A taxon that is BOTH user_contaminant-flagged AND separately hard-removed by a
    filter reports the more specific contamination_flagged fate, not excluded_by_filter."""
    from fillet.viewer_sqlite import write_filter_removals
    _flag_user_contaminant(db_path, "562")
    write_filter_removals(db_path, [
        {"sample_id": "S1", "taxid": "562", "filter_name": "min_composite_authenticity"},
    ])
    results = lookup_read_fate(db_path, "r001")
    assert results[0]["fate"] == "contamination_flagged"
    assert results[0]["excluded_by_filter"] is None


# ──────────────────────────────────────────────────────────────
# read_fate: export_all_read_fates (bulk per-read export)
# ──────────────────────────────────────────────────────────────

def test_export_all_read_fates_row_count(db_path, tmp_path):
    out = tmp_path / "fates.tsv"
    n = export_all_read_fates(db_path, out)
    assert n == 5  # r001..r005 in the fixture
    assert out.exists()

def test_export_all_read_fates_content(db_path, tmp_path):
    out = tmp_path / "fates.tsv"
    export_all_read_fates(db_path, out)
    text = out.read_text()
    header = text.splitlines()[0].split("\t")
    assert header == [
        "read_id", "sample_id", "assigned_taxid", "assigned_name",
        "assigned_rank", "posterior", "entropy", "status", "fate", "excluded_by_filter",
    ]
    assert "r001" in text
    assert "r003" in text

def test_export_all_read_fates_filter_attribution(db_path, tmp_path):
    from fillet.viewer_sqlite import write_filter_removals
    write_filter_removals(db_path, [
        {"sample_id": "S1", "taxid": "562", "filter_name": "min_composite_authenticity"},
    ])
    out = tmp_path / "fates.tsv"
    export_all_read_fates(db_path, out)
    rows = {line.split("\t")[0]: line.split("\t") for line in out.read_text().splitlines()[1:]}
    # r001, r002 -> taxid 562, excluded
    assert rows["r001"][8] == "excluded_by_filter"
    assert rows["r001"][9] == "min_composite_authenticity"
    assert rows["r002"][8] == "excluded_by_filter"
    # r005 -> taxid 9901, untouched
    assert rows["r005"][8] == "assigned"
    assert rows["r005"][9] == ""

def test_export_all_read_fates_contamination_flagged(db_path, tmp_path):
    """Same real-flag source as lookup_read_fate -- reads assigned to a
    user_contaminant-flagged taxon export with fate=contamination_flagged."""
    _flag_user_contaminant(db_path, "562")
    out = tmp_path / "fates.tsv"
    export_all_read_fates(db_path, out)
    rows = {line.split("\t")[0]: line.split("\t") for line in out.read_text().splitlines()[1:]}
    assert rows["r001"][8] == "contamination_flagged"
    assert rows["r002"][8] == "contamination_flagged"
    # r005 -> taxid 9901, unflagged, untouched
    assert rows["r005"][8] == "assigned"

def test_export_all_read_fates_sample_filter(db_path, tmp_path):
    out = tmp_path / "fates.tsv"
    n = export_all_read_fates(db_path, out, sample_id="S1")
    assert n == 5
    n2 = export_all_read_fates(db_path, out, sample_id="NOPE")
    assert n2 == 0

def test_export_all_read_fates_missing_db(tmp_path):
    with pytest.raises(FileNotFoundError):
        export_all_read_fates(str(tmp_path / "ghost.fillet"), tmp_path / "out.tsv")


# ──────────────────────────────────────────────────────────────
# read_fate: resolve_final_taxid / resolve_final_read_taxa /
# final_classification_rows -- the final-gated-classification plan's per-read
# resolver (walks a filtered read's raw assigned_taxid up to the nearest
# taxon-level-filter-surviving ancestor, matching summarize_assignments()'s
# own aggregate cumulative-count semantics exactly).
# ──────────────────────────────────────────────────────────────

def _linear_taxonomy():
    """species(9) -> genus(8) -> family(7) -> order(6) -> root(1), a simple
    single-branch lineage for testing the ancestor walk in isolation."""
    from fillet.taxonomy import Taxonomy, Taxon
    taxa = {
        "1": Taxon("1", "1", "root",   "Life"),
        "6": Taxon("6", "1", "order",  "Artiodactyla"),
        "7": Taxon("7", "6", "family", "Bovidae"),
        "8": Taxon("8", "7", "genus",  "Bison"),
        "9": Taxon("9", "8", "species", "Bison bison"),
    }
    return Taxonomy(taxa, root_taxid="1")


def test_resolve_final_taxid_survives_unchanged():
    tax = _linear_taxonomy()
    final, was_filtered = resolve_final_taxid("9", "s1", set(), tax)
    assert final == "9"
    assert was_filtered is False


def test_resolve_final_taxid_promoted_one_level():
    tax = _linear_taxonomy()
    filtered = {("s1", "9")}
    final, was_filtered = resolve_final_taxid("9", "s1", filtered, tax)
    assert final == "8"
    assert was_filtered is True


def test_resolve_final_taxid_promoted_two_levels():
    """Walk must not stop at the first ancestor -- species AND genus both
    filtered, family survives."""
    tax = _linear_taxonomy()
    filtered = {("s1", "9"), ("s1", "8")}
    final, was_filtered = resolve_final_taxid("9", "s1", filtered, tax)
    assert final == "7"
    assert was_filtered is True


def test_resolve_final_taxid_never_classified_stays_none():
    tax = _linear_taxonomy()
    final, was_filtered = resolve_final_taxid("0", "s1", set(), tax)
    assert final is None
    assert was_filtered is False
    final2, was_filtered2 = resolve_final_taxid("", "s1", set(), tax)
    assert final2 is None
    assert was_filtered2 is False


def test_resolve_final_taxid_all_ancestors_filtered_distinct_from_unclassified():
    """When every ancestor including root is filtered, final_taxid is None
    like the never-classified case, but was_filtered=True distinguishes it --
    a real answer that got entirely filtered out, not a read that never
    resolved to anything."""
    tax = _linear_taxonomy()
    filtered = {("s1", "9"), ("s1", "8"), ("s1", "7"), ("s1", "6"), ("s1", "1")}
    final, was_filtered = resolve_final_taxid("9", "s1", filtered, tax)
    assert final is None
    assert was_filtered is True


def test_resolve_final_taxid_different_sample_not_affected():
    """filtered_keys is per-sample -- another sample's filter removal must
    not affect this sample's resolution."""
    tax = _linear_taxonomy()
    filtered = {("OTHER_SAMPLE", "9")}
    final, was_filtered = resolve_final_taxid("9", "s1", filtered, tax)
    assert final == "9"
    assert was_filtered is False


def test_resolve_final_read_taxa_resolves_each_distinct_pair_once():
    tax = _linear_taxonomy()
    filter_removal_log = {("s1", "9"): "min_direct_reads_for_output"}
    assignments = [
        {"sample_id": "s1", "assigned_taxid": "9"},
        {"sample_id": "s1", "assigned_taxid": "9"},
        {"sample_id": "s1", "assigned_taxid": "8"},
    ]
    cache = resolve_final_read_taxa(assignments, filter_removal_log, tax)
    assert cache[("s1", "9")] == ("8", True)
    assert cache[("s1", "8")] == ("8", False)
    assert len(cache) == 2  # exactly one entry per DISTINCT (sample, taxid) pair


def test_final_classification_rows_shape_and_values():
    tax = _linear_taxonomy()
    filter_removal_log = {("s1", "9"): "min_direct_reads_for_output"}
    assignments = [
        {"read_id": "r1", "sample_id": "s1", "assigned_taxid": "9",
         "assigned_name": "Bison bison", "assigned_rank": "species",
         "posterior": 0.9, "entropy": 0.1, "damage_score": 0.02},
        {"read_id": "r2", "sample_id": "s1", "assigned_taxid": "8",
         "assigned_name": "Bison", "assigned_rank": "genus",
         "posterior": 0.8, "entropy": 0.2, "damage_score": 0.0},
    ]
    rows = final_classification_rows(assignments, filter_removal_log, tax)
    r1 = next(r for r in rows if r["read_id"] == "r1")
    assert r1["raw_assigned_taxid"] == "9"
    assert r1["final_taxid"] == "8"
    assert r1["final_name"] == "Bison"
    assert r1["final_rank"] == "genus"
    assert r1["was_filtered"] is True
    assert r1["filter_reason"] == "min_direct_reads_for_output"

    r2 = next(r for r in rows if r["read_id"] == "r2")
    assert r2["raw_assigned_taxid"] == "8"
    assert r2["final_taxid"] == "8"
    assert r2["was_filtered"] is False
    assert r2["filter_reason"] == ""


def test_final_classification_rows_unclassified_read_stays_empty():
    tax = _linear_taxonomy()
    assignments = [
        {"read_id": "r1", "sample_id": "s1", "assigned_taxid": "0",
         "assigned_name": "unclassified", "assigned_rank": "no rank",
         "posterior": 0.0, "entropy": 0.0, "damage_score": 0.0},
    ]
    rows = final_classification_rows(assignments, {}, tax)
    assert rows[0]["final_taxid"] == ""
    assert rows[0]["was_filtered"] is False


def _bacteria_bison_taxonomy():
    """Real lineage from _make_fillet_db's fixture: 562(species)->561(genus)
    ... and 9901(species)->9904(genus)..., as a hand-built Taxonomy."""
    from fillet.taxonomy import Taxonomy, Taxon
    taxa = {t[0]: Taxon(t[0], t[1], t[2], t[3]) for t in [
        ("1", "1", "root", "Life"),
        ("2", "1", "superkingdom", "Bacteria"),
        ("1224", "2", "phylum", "Proteobacteria"),
        ("1236", "1224", "class", "Gammaproteobacteria"),
        ("91347", "1236", "order", "Enterobacterales"),
        ("543", "91347", "family", "Enterobacteriaceae"),
        ("561", "543", "genus", "Escherichia"),
        ("562", "561", "species", "Escherichia coli"),
        ("33208", "1", "kingdom", "Metazoa"),
        ("9895", "33208", "order", "Artiodactyla"),
        ("9900", "9895", "family", "Bovidae"),
        ("9904", "9900", "genus", "Bison"),
        ("9901", "9904", "species", "Bison bison"),
    ]}
    return Taxonomy(taxa, root_taxid="1")


def test_export_final_classifications_from_sqlite(db_path, tmp_path):
    """Retroactive path: build the final-classification TSV directly from an
    existing .fillet DB's read_assignment + filter_removals tables, no
    reclassification needed."""
    from fillet.viewer_sqlite import write_filter_removals
    write_filter_removals(db_path, [
        {"sample_id": "S1", "taxid": "562", "filter_name": "min_composite_authenticity"},
    ])
    tax = _bacteria_bison_taxonomy()

    out = tmp_path / "final.tsv"
    n = export_final_classifications(db_path, out, tax)
    assert n == 5  # r001..r005 in the fixture
    rows = {line.split("\t")[0]: line.split("\t") for line in out.read_text().splitlines()[1:]}
    header = out.read_text().splitlines()[0].split("\t")

    def get(rid, col):
        return rows[rid][header.index(col)]

    # r001, r002 -> raw taxid 562 (E. coli species), filtered -> promoted to genus 561
    assert get("r001", "raw_assigned_taxid") == "562"
    assert get("r001", "final_taxid") == "561"
    assert get("r001", "was_filtered") == "True"
    assert get("r001", "filter_reason") == "min_composite_authenticity"
    # r005 -> taxid 9901 (Bison bison), untouched
    assert get("r005", "raw_assigned_taxid") == "9901"
    assert get("r005", "final_taxid") == "9901"
    assert get("r005", "was_filtered") == "False"


def test_export_final_classifications_missing_db(tmp_path):
    from fillet.taxonomy import Taxonomy
    with pytest.raises(FileNotFoundError):
        export_final_classifications(
            str(tmp_path / "ghost.fillet"), tmp_path / "out.tsv", Taxonomy({}, root_taxid="1"),
        )


def test_final_classification_reconstructs_cumulative_hard_reads_via_ancestor_inclusion():
    """THE real correctness bar (per the final-gated-classification plan): summing
    resolved reads by ANCESTOR-INCLUSION (a read counts toward node X if X is an
    ancestor-or-self of that read's final_taxid) must exactly reconstruct
    summarize_assignments()'s own cumulative_hard_reads at every surviving node --
    proving the resolver reimplements the SAME "nearest surviving ancestor" rule
    the aggregate cascade-cleanup already relies on, not a reinvented one.

    Uses the real default min_direct_reads_for_output=5 filter (no config
    override needed) to deterministically remove one low-count species while
    its genus survives on its own separate reads, and a taxonomically distant
    third branch survives independently -- set up so that at a shared ancestor
    (class Mammalia, taxid 5) NOTHING's final_taxid is exactly 5 itself (an
    exact-match count there would wrongly read 0), while ancestor-inclusion
    correctly reconstructs the full cumulative total.
    """
    from fillet.relic_lca import ReadAssignment, summarize_assignments
    from fillet.config import load_config
    from fillet.taxonomy import Taxonomy

    BASE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"
    tax = Taxonomy.from_tsv(BASE / "taxonomy.tsv")
    cfg = load_config(None)

    def _mk(rid, taxid, name, rank, sstart=1):
        return ReadAssignment(rid, "s1", taxid, name, rank, 1.0, 0.0, "assigned", "",
                               1, 1, taxid, name, 100, 99, 1.0,
                               best_subject_id=f"ACC_{taxid}", best_sstart=sstart, best_send=sstart + 49,
                               best_slen=5000)

    assignments = []
    # species "9" (Bison bison): only 3 direct reads -- below default threshold (5), gets filtered
    # by min_direct_reads_for_output regardless of window spread, so these stay stacked (sstart=1).
    assignments += [_mk(f"sp{i}", "9", "Bison bison", "species") for i in range(3)]
    # genus "8" (Bison): 6 direct reads of its own, spread across distinct windows (mean_windows_per_ref
    # > windows_rank_promote_threshold's default 1.2) -- survives independently on real evidence, not
    # accidentally soft-promoted/cascade-removed as an artifact of every read landing in one window.
    assignments += [_mk(f"ge{i}", "8", "Bison", "genus", sstart=i * 200) for i in range(6)]
    # taxonomically distant species "13" (Tursiops truncatus, under a different
    # order/family entirely) sharing class Mammalia ("5") as a common ancestor
    # with Bison's lineage -- 6 direct reads spread across distinct windows for the same
    # reason as genus "8" above -- survives independently.
    assignments += [_mk(f"do{i}", "13", "Tursiops truncatus", "species", sstart=i * 200) for i in range(6)]

    filter_removal_log: dict = {}
    rows = summarize_assignments(tax, assignments, config=cfg, filter_removal_log=filter_removal_log)
    by_taxid = {r.taxid: r for r in rows if r.sample_id == "s1"}

    # Species "9" must be gone (filtered), genus "8" and "13" must survive.
    assert "9" not in by_taxid
    assert "8" in by_taxid
    assert "13" in by_taxid
    assert by_taxid["5"].cumulative_hard_reads == 15   # 3 + 6 + 6, all descend from Mammalia
    assert by_taxid["8"].cumulative_hard_reads == 9    # 3 (promoted from 9) + 6 (direct)
    assert ("s1", "9") in filter_removal_log

    final_rows = final_classification_rows(assignments, filter_removal_log, tax)
    # Sanity: species 9's reads were genuinely promoted, not left dangling
    for r in final_rows:
        if r["raw_assigned_taxid"] == "9":
            assert r["final_taxid"] == "8"
            assert r["was_filtered"] is True

    # THE invariant: ancestor-inclusion sum at every surviving node == cumulative_hard_reads
    for taxid, row in by_taxid.items():
        ancestor_incl_count = sum(
            1 for r in final_rows
            if r["final_taxid"] and taxid in tax.ancestors(r["final_taxid"], include_self=True)
        )
        assert ancestor_incl_count == row.cumulative_hard_reads, (
            f"taxid={taxid} ({row.name}): ancestor-inclusion count "
            f"{ancestor_incl_count} != cumulative_hard_reads {row.cumulative_hard_reads}"
        )

    # And explicitly confirm the exact-match-would-be-wrong case: nothing's
    # final_taxid is exactly "5" (Mammalia) itself, even though its cumulative
    # total is 15 -- proving ancestor-inclusion is the ONLY correct comparison.
    exact_match_at_mammalia = sum(1 for r in final_rows if r["final_taxid"] == "5")
    assert exact_match_at_mammalia == 0
    assert by_taxid["5"].cumulative_hard_reads == 15


# ──────────────────────────────────────────────────────────────
# viewer_sqlite: write_filter_removals
# ──────────────────────────────────────────────────────────────

def test_write_filter_removals_creates_table_and_rows(db_path):
    from fillet.viewer_sqlite import write_filter_removals
    write_filter_removals(db_path, [
        {"sample_id": "S1", "taxid": "562", "filter_name": "min_composite_authenticity"},
        {"sample_id": "S1", "taxid": "9901", "filter_name": "max_stack_concentration_filter"},
    ])
    con = sqlite3.connect(db_path)
    rows = con.execute("SELECT sample_id, taxid, filter_name FROM filter_removals ORDER BY taxid").fetchall()
    con.close()
    assert rows == [("S1", "562", "min_composite_authenticity"),
                     ("S1", "9901", "max_stack_concentration_filter")]

def test_write_filter_removals_empty_list_is_noop(db_path):
    from fillet.viewer_sqlite import write_filter_removals
    write_filter_removals(db_path, [])  # must not raise or create the table
    con = sqlite3.connect(db_path)
    exists = con.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name='filter_removals'"
    ).fetchone()
    con.close()
    assert exists is None

def test_write_filter_removals_upsert_replaces(db_path):
    from fillet.viewer_sqlite import write_filter_removals
    write_filter_removals(db_path, [{"sample_id": "S1", "taxid": "562", "filter_name": "filter_a"}])
    write_filter_removals(db_path, [{"sample_id": "S1", "taxid": "562", "filter_name": "filter_b"}])
    con = sqlite3.connect(db_path)
    rows = con.execute("SELECT filter_name FROM filter_removals WHERE taxid='562'").fetchall()
    con.close()
    assert rows == [("filter_b",)]


# ──────────────────────────────────────────────────────────────
# viewer_sqlite: write_read_stage_reconciliation
# ──────────────────────────────────────────────────────────────

def test_write_read_stage_reconciliation_creates_table_and_rows(db_path):
    from fillet.viewer_sqlite import write_read_stage_reconciliation
    write_read_stage_reconciliation(db_path, {
        "S1": reconcile_counts(
            {"raw_reads": 1000, "after_dedup": 800}, n_assignment_rows=800, n_maf_reads=780,
        ),
    })
    con = sqlite3.connect(db_path)
    row = con.execute(
        "SELECT sample_id, n_raw, n_after_dedup, n_in_maf, n_assignment_rows, "
        "n_unaligned, balances FROM read_stage_reconciliation WHERE sample_id='S1'"
    ).fetchone()
    con.close()
    assert row == ("S1", 1000, 800, 780, 800, 20, 1)

def test_write_read_stage_reconciliation_stores_null_for_missing_maf_count(db_path):
    from fillet.viewer_sqlite import write_read_stage_reconciliation
    write_read_stage_reconciliation(db_path, {
        "S1": reconcile_counts(
            {"raw_reads": 1000, "after_dedup": 800}, n_assignment_rows=800, n_maf_reads=None,
        ),
    })
    con = sqlite3.connect(db_path)
    row = con.execute(
        "SELECT n_in_maf, n_unaligned FROM read_stage_reconciliation WHERE sample_id='S1'"
    ).fetchone()
    con.close()
    assert row == (None, None)

def test_write_read_stage_reconciliation_empty_dict_is_noop(db_path):
    from fillet.viewer_sqlite import write_read_stage_reconciliation
    write_read_stage_reconciliation(db_path, {})
    con = sqlite3.connect(db_path)
    exists = con.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name='read_stage_reconciliation'"
    ).fetchone()
    con.close()
    assert exists is None

def test_write_read_stage_reconciliation_upsert_replaces(db_path):
    from fillet.viewer_sqlite import write_read_stage_reconciliation
    write_read_stage_reconciliation(db_path, {
        "S1": reconcile_counts({"raw_reads": 1000, "after_dedup": 800}, n_assignment_rows=700, n_maf_reads=700),
    })
    write_read_stage_reconciliation(db_path, {
        "S1": reconcile_counts({"raw_reads": 1000, "after_dedup": 800}, n_assignment_rows=800, n_maf_reads=800),
    })
    con = sqlite3.connect(db_path)
    rows = con.execute("SELECT n_assignment_rows, balances FROM read_stage_reconciliation").fetchall()
    con.close()
    assert rows == [(800, 1)]

def test_write_read_stage_reconciliation_schema_version_unchanged(db_path):
    # Adding a new table must follow the CREATE TABLE IF NOT EXISTS +
    # standalone-writer pattern without bumping SCHEMA_VERSION (plan §2.6) --
    # same guarantee already relied on by filter_removals/plausibility_audit.
    from fillet.viewer_sqlite import write_read_stage_reconciliation, SCHEMA_VERSION
    before = SCHEMA_VERSION
    write_read_stage_reconciliation(db_path, {
        "S1": reconcile_counts({"raw_reads": 10, "after_dedup": 10}, n_assignment_rows=10, n_maf_reads=10),
    })
    from fillet import viewer_sqlite as _vs
    assert _vs.SCHEMA_VERSION == before


# ──────────────────────────────────────────────────────────────
# viewer_sqlite: write_plausibility_audit
# ──────────────────────────────────────────────────────────────

def test_write_plausibility_audit_creates_table_and_rows(db_path):
    from fillet.viewer_sqlite import write_plausibility_audit
    write_plausibility_audit(db_path, [
        {"sample_id": "S1", "taxid": "9904", "name": "Bos gaurus",
         "plausibility_category": "eco_implausibility_flag", "weight": 0.5,
         "composite_before": 0.49, "composite_after": 0.245, "suppressed": True},
        {"sample_id": "S1", "taxid": "13", "name": "Dolphin",
         "plausibility_category": "organelle_gap_flag", "weight": 0.19,
         "composite_before": 0.6, "composite_after": 0.6, "suppressed": False},
    ])
    con = sqlite3.connect(db_path)
    rows = con.execute(
        "SELECT sample_id, taxid, name, plausibility_category, weight, "
        "composite_before, composite_after, suppressed "
        "FROM plausibility_audit ORDER BY taxid"
    ).fetchall()
    con.close()
    assert rows == [
        ("S1", "13", "Dolphin", "organelle_gap_flag", 0.19, 0.6, 0.6, 0),
        ("S1", "9904", "Bos gaurus", "eco_implausibility_flag", 0.5, 0.49, 0.245, 1),
    ]

def test_write_plausibility_audit_empty_list_is_noop(db_path):
    from fillet.viewer_sqlite import write_plausibility_audit
    write_plausibility_audit(db_path, [])  # must not raise or create the table
    con = sqlite3.connect(db_path)
    exists = con.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name='plausibility_audit'"
    ).fetchone()
    con.close()
    assert exists is None

def test_write_plausibility_audit_upsert_replaces(db_path):
    from fillet.viewer_sqlite import write_plausibility_audit
    write_plausibility_audit(db_path, [{
        "sample_id": "S1", "taxid": "9904", "name": "Bos gaurus",
        "plausibility_category": "eco_implausibility_flag", "weight": 0.5,
        "composite_before": 0.49, "composite_after": 0.49, "suppressed": False,
    }])
    write_plausibility_audit(db_path, [{
        "sample_id": "S1", "taxid": "9904", "name": "Bos gaurus",
        "plausibility_category": "eco_implausibility_flag", "weight": 0.5,
        "composite_before": 0.49, "composite_after": 0.245, "suppressed": True,
    }])
    con = sqlite3.connect(db_path)
    rows = con.execute(
        "SELECT composite_after, suppressed FROM plausibility_audit WHERE taxid='9904'"
    ).fetchall()
    con.close()
    assert rows == [(0.245, 1)]


# ──────────────────────────────────────────────────────────────
# viewer_sqlite: read_plausibility_audit
# ──────────────────────────────────────────────────────────────

def test_read_plausibility_audit_round_trips(db_path):
    from fillet.viewer_sqlite import write_plausibility_audit, read_plausibility_audit
    write_plausibility_audit(db_path, [
        {"sample_id": "S1", "taxid": "9904", "name": "Bos gaurus",
         "plausibility_category": "eco_implausibility_flag", "weight": 0.5,
         "composite_before": 0.49, "composite_after": 0.245, "suppressed": True},
        {"sample_id": "S1", "taxid": "13", "name": "Dolphin",
         "plausibility_category": "organelle_gap_flag", "weight": 0.19,
         "composite_before": 0.6, "composite_after": 0.6, "suppressed": False},
    ])
    rows = read_plausibility_audit(db_path)
    assert len(rows) == 2
    bos = next(r for r in rows if r["taxid"] == "9904")
    assert bos["suppressed"] is True
    assert bos["weight"] == 0.5
    dolphin = next(r for r in rows if r["taxid"] == "13")
    assert dolphin["suppressed"] is False

def test_read_plausibility_audit_filters_by_sample(db_path):
    from fillet.viewer_sqlite import write_plausibility_audit, read_plausibility_audit
    write_plausibility_audit(db_path, [
        {"sample_id": "S1", "taxid": "9904", "name": "Bos gaurus",
         "plausibility_category": "eco_implausibility_flag", "weight": 0.5,
         "composite_before": 0.49, "composite_after": 0.245, "suppressed": True},
        {"sample_id": "S2", "taxid": "13", "name": "Dolphin",
         "plausibility_category": "organelle_gap_flag", "weight": 0.19,
         "composite_before": 0.6, "composite_after": 0.6, "suppressed": False},
    ])
    rows = read_plausibility_audit(db_path, sample_id="S1")
    assert len(rows) == 1
    assert rows[0]["taxid"] == "9904"

def test_read_plausibility_audit_missing_table_returns_empty(db_path):
    from fillet.viewer_sqlite import read_plausibility_audit
    assert read_plausibility_audit(db_path) == []

def test_read_plausibility_audit_missing_db_raises(tmp_path):
    from fillet.viewer_sqlite import read_plausibility_audit
    with pytest.raises(FileNotFoundError):
        read_plausibility_audit(str(tmp_path / "ghost.fillet"))

def test_read_plausibility_audit_path_with_hash_and_space(tmp_path):
    """A .fillet path containing '#' (SQLite's URI-fragment delimiter) or a space
    must round-trip correctly -- an unescaped f"file:{path}?mode=ro" URI silently
    truncates at the '#' instead of raising, which previously made this open the
    wrong file/state rather than a clear error."""
    from fillet.viewer_sqlite import write_plausibility_audit, read_plausibility_audit
    odd_dir = tmp_path / "site #7 (weird name)"
    odd_dir.mkdir()
    p = str(odd_dir / "test.fillet")
    _make_fillet_db(p)
    write_plausibility_audit(p, [
        {"sample_id": "S1", "taxid": "9904", "name": "Bos gaurus",
         "plausibility_category": "eco_implausibility_flag", "weight": 0.5,
         "composite_before": 0.49, "composite_after": 0.245, "suppressed": True},
    ])
    rows = read_plausibility_audit(p)
    assert len(rows) == 1
    assert rows[0]["taxid"] == "9904"


# ──────────────────────────────────────────────────────────────
# read_fate: fate_counts_from_assignments
# ──────────────────────────────────────────────────────────────

def test_fate_counts_from_assignments_basic():
    class A:
        def __init__(self, sid, status): self.sample_id = sid; self.status = status
    assignments = [A("S1", "assigned"), A("S1", "assigned"),
                   A("S1", "unclassified:no_candidate_hits"), A("S2", "assigned")]
    counts = fate_counts_from_assignments(assignments)
    assert counts["S1"]["assigned"] == 2
    assert counts["S1"]["unclassified_no_hits"] == 1
    assert counts["S2"]["assigned"] == 1

def test_fate_counts_with_preprocess_stats():
    class A:
        def __init__(self, sid, status): self.sample_id = sid; self.status = status
    assignments = [A("S1", "assigned")]
    counts = fate_counts_from_assignments(
        assignments,
        preprocess_stats={"raw_reads": 1000, "after_trim": 900,
                          "after_adapter_check": 880, "after_dedup": 800}
    )
    assert counts["S1"]["input"] == 1000
    assert counts["S1"]["dropped_dedup"] == 80
    assert counts["S1"]["passed_preprocessing"] == 800


# ──────────────────────────────────────────────────────────────
# assembly_readiness: constants and helpers
# ──────────────────────────────────────────────────────────────

def test_default_thresholds_keys():
    for gt in ("mito", "chloroplast", "bacteria", "nuclear"):
        assert gt in DEFAULT_THRESHOLDS
        assert "tier_a_reads" in DEFAULT_THRESHOLDS[gt]
        assert "tier_b_reads" in DEFAULT_THRESHOLDS[gt]

def test_correction_factors():
    for gt in ("mito", "chloroplast", "bacteria", "nuclear"):
        assert CORRECTION_FACTORS[gt] >= 1.0

def test_genome_type_sizes_positive():
    for k, v in GENOME_TYPE_SIZES.items():
        assert v > 0

def test_passes_min_tier():
    # 2026-07 audit finding: this test's last line previously asserted
    # `_passes_min_tier("D", "A")` (i.e. tier D always passes any filter,
    # treating D as "better than A") -- this encoded a real bug in
    # assembly_readiness.py's tier-order dict ("D": -1), which contradicts
    # the module's own docstring ("A < B < C < D", D = least-strict/last
    # tier) and made assembly_panel.py's "Any tier" dropdown option (which
    # maps to min_tier="D") silently show ONLY tier-D candidates instead of
    # everything. Now fixed: D is the least strict tier, so it fails a
    # stricter ("A only") filter just like B/C do.
    assert _passes_min_tier("A", "A")
    assert _passes_min_tier("A", "B")
    assert _passes_min_tier("B", "B")
    assert not _passes_min_tier("C", "B")
    assert not _passes_min_tier("C", "A")
    assert not _passes_min_tier("D", "A")
    assert _passes_min_tier("D", "D")

def test_merge_thresholds_no_override():
    thr = _merge_thresholds(None)
    assert thr == DEFAULT_THRESHOLDS

def test_merge_thresholds_with_override():
    thr = _merge_thresholds({"mito": {"tier_a_reads": 25}})
    assert thr["mito"]["tier_a_reads"] == 25
    assert thr["mito"]["tier_b_reads"] == DEFAULT_THRESHOLDS["mito"]["tier_b_reads"]


# ──────────────────────────────────────────────────────────────
# assembly_readiness: _assign_tier
# ──────────────────────────────────────────────────────────────

def test_assign_tier_A():
    thr = DEFAULT_THRESHOLDS["mito"]
    tier, reason = _assign_tier(
        direct_reads=100, n_windows=12, stk=0.20,
        est_depth=5.0, est_breadth_pct=70.0, gt_thr=thr
    )
    assert tier == "A"

def test_assign_tier_B():
    thr = DEFAULT_THRESHOLDS["mito"]
    tier, reason = _assign_tier(
        direct_reads=20, n_windows=5, stk=0.40,
        est_depth=1.0, est_breadth_pct=30.0, gt_thr=thr
    )
    assert tier == "B"

def test_assign_tier_C_insufficient_reads():
    thr = DEFAULT_THRESHOLDS["mito"]
    tier, reason = _assign_tier(
        direct_reads=5, n_windows=2, stk=0.20,
        est_depth=0.3, est_breadth_pct=10.0, gt_thr=thr
    )
    assert tier == "C"
    assert "reads" in reason.lower()

def test_assign_tier_D():
    thr = DEFAULT_THRESHOLDS["bacteria"]
    tier, reason = _assign_tier(
        direct_reads=5000, n_windows=500, stk=0.05,
        est_depth=25.0, est_breadth_pct=85.0, gt_thr=thr
    )
    assert tier == "D"

def test_assign_tier_stk_blocks_A():
    thr = DEFAULT_THRESHOLDS["mito"]
    tier, _ = _assign_tier(
        direct_reads=200, n_windows=15, stk=0.80,  # stk too high
        est_depth=5.0, est_breadth_pct=80.0, gt_thr=thr
    )
    assert tier in ("B", "C")


# ──────────────────────────────────────────────────────────────
# assembly_readiness: _genome_type_from_context
# ──────────────────────────────────────────────────────────────

def test_genome_type_organelles_animals():
    assert _genome_type_from_context("animals", "organelles") == "mito"

def test_genome_type_organelles_plants():
    assert _genome_type_from_context("plants", "organelles") == "chloroplast"

def test_genome_type_nuclear():
    assert _genome_type_from_context("animals", "nuclear") == "nuclear"

def test_genome_type_bacteria():
    assert _genome_type_from_context("bacteria", "nuclear") == "bacteria"

def test_genome_type_bacteria_mode():
    assert _genome_type_from_context("bacteria", "bacteria") == "bacteria"


# ──────────────────────────────────────────────────────────────
# assembly_readiness: _kingdom_from_taxon_map
# ──────────────────────────────────────────────────────────────

def _simple_taxon_map():
    return {
        "1":     ("root",          "no rank",     None),
        "2":     ("Bacteria",      "superkingdom","1"),
        "562":   ("E. coli",       "species",     "2"),
        "33208": ("Metazoa",       "kingdom",     "1"),
        "9901":  ("Bison bison",   "species",     "33208"),
    }

def test_kingdom_bacteria():
    tm = _simple_taxon_map()
    assert _kingdom_from_taxon_map("562", tm) == "bacteria"

def test_kingdom_animals():
    tm = _simple_taxon_map()
    assert _kingdom_from_taxon_map("9901", tm) == "animals"


# ──────────────────────────────────────────────────────────────
# assembly_readiness: get_assembly_candidates
# ──────────────────────────────────────────────────────────────

# W15 (2026-11-26): since the coverage class was redefined (W12) the tier is the EXACT base-level depth of the
# primary reference: A = >=80% of bases at >=3x; B = >=80% at >=1x or >=50% at >=3x (not A); C = >=50% at >=1x
# (not A/B); D = below that; '?' when the taxon has < 10 direct reads or no alignment coordinates. The fixture
# below carries real alignment coordinates (payload_json best_subject_id/best_sstart/best_send/best_slen) so each
# tier is exercised for real; the expected tier is derived here from a brute-force per-base depth array.

_COV_SLEN = 1000
_COV_READ = 50


def _depth_fracs(intervals, slen=_COV_SLEN):
    """(frac >=1x, frac >=3x) by brute force per-base depth (independent of the code under test)."""
    depth = [0] * (slen + 1)
    for a, b in intervals:
        for p in range(a, b + 1):
            depth[p] += 1
    return (sum(1 for p in range(1, slen + 1) if depth[p] >= 1) / slen,
            sum(1 for p in range(1, slen + 1) if depth[p] >= 3) / slen)


def _tiled(step, n, read=_COV_READ, offset=1):
    return [(offset + i * step, offset + i * step + read - 1) for i in range(n)]


# taxid -> (name, parent, intervals, expected tier)
_COV_TAXA = {
    "562":  ("Escherichia coli",     "561",  _tiled(10, 96),  "A"),   # ~5x everywhere (>=3x over ~96%)
    "9901": ("Bison bison",          "9904", _tiled(50, 20),  "B"),   # 100% at 1x, 0% at 3x
    "9902": ("Bison priscus",        "9904", _tiled(50, 12),  "C"),   # 60% at 1x
    "9903": ("Bison latifrons",      "9904", _tiled(0, 10),   "D"),   # all 10 reads on the same 50 bp: 5% at 1x
}


def _make_coverage_db(path: str) -> None:
    assignments = []
    k = 0
    for taxid, (name, _parent, ivs, _tier) in _COV_TAXA.items():
        for a, b in ivs:
            k += 1
            payload = json.dumps({"best_subject_id": f"ACC_{taxid}", "best_sstart": a, "best_send": b,
                                  "best_slen": _COV_SLEN})
            assignments.append((f"k{k}", f"r{k}", "S1", taxid, name, "species", 0.95, 0.1, "assigned", "ok",
                                50, None, payload))
    # '?' (a): 5 direct reads WITH coordinates (< 10 reads);  '?' (b): 12 direct reads WITHOUT coordinates
    for i in range(5):
        k += 1
        assignments.append((f"k{k}", f"r{k}", "S1", "9905", "Bison antiquus", "species", 0.9, 0.1, "assigned", "ok", 50,
                            None, json.dumps({"best_subject_id": "ACC_9905", "best_sstart": 1 + 50 * i,
                                              "best_send": 50 + 50 * i, "best_slen": _COV_SLEN})))
    for i in range(12):
        k += 1
        assignments.append((f"k{k}", f"r{k}", "S1", "9906", "Bison occidentalis", "species", 0.9, 0.1, "assigned",
                            "ok", 50, None, "{}"))
    _make_fillet_db(path, assignments=assignments)
    con = sqlite3.connect(path)
    for taxid, name in (("9902", "Bison priscus"), ("9903", "Bison latifrons"), ("9905", "Bison antiquus"),
                        ("9906", "Bison occidentalis")):
        con.execute("INSERT INTO taxon VALUES (?,?,?,?)", (taxid, "9904", name, "species"))
    reads = {"562": 96, "9901": 20, "9902": 12, "9903": 10, "9905": 5, "9906": 12}
    for taxid, n in reads.items():
        m = json.dumps({"direct_weighted_reads": n, "n_covered_windows": 20, "mean_windows_per_ref": 20.0,
                        "stack_concentration": 0.1, "composite_authenticity": 0.7,
                        "direct_conflicted_fraction": 0.05})
        con.execute("INSERT OR REPLACE INTO summary VALUES (?, 'S1', ?, '')", (taxid, m))
    con.commit()
    con.close()


@pytest.fixture
def cov_db_path(tmp_path):
    p = tmp_path / "cov.fillet"
    _make_coverage_db(str(p))
    return str(p)


def test_coverage_fixture_really_exercises_the_documented_thresholds():
    """The fixture's expected tiers follow from the brute-force depth fractions and the stated cut-offs."""
    for taxid, (_n, _p, ivs, tier) in _COV_TAXA.items():
        f1, f3 = _depth_fracs(ivs)
        if tier == "A":
            assert f3 >= 0.80
        elif tier == "B":
            assert (f1 >= 0.80 or f3 >= 0.50) and f3 < 0.80
        elif tier == "C":
            assert f1 >= 0.50 and f1 < 0.80 and f3 < 0.50
        else:
            assert f1 < 0.50


def test_assembly_tiers_A_B_C_D_and_unknown_are_each_assigned(cov_db_path):
    cands = get_assembly_candidates(cov_db_path, min_tier="?")
    by_id = {c.taxon_id: c for c in cands}
    for taxid, (_n, _p, ivs, tier) in _COV_TAXA.items():
        c = by_id[taxid]
        assert c.tier == tier, (taxid, c.tier, c.tier_reason)
        f1, f3 = _depth_fracs(ivs)
        assert c.cov_ge1 == pytest.approx(f1, abs=1e-9) and c.cov_ge3 == pytest.approx(f3, abs=1e-9)
        assert c.cov_ref_len == _COV_SLEN
    assert by_id["9905"].tier == "?"      # only 5 direct reads: below the 10-read minimum
    assert by_id["9906"].tier == "?"      # 12 direct reads but no alignment coordinates
    assert by_id["9905"].cov_ge3 is None and by_id["9906"].cov_ge3 is None
    # ordered A < B < C < D < ?
    order = [c.tier for c in cands]
    assert order == sorted(order, key=lambda t: {"A": 0, "B": 1, "C": 2, "D": 3, "COMPETITIVE": 4, "?": 5}[t])


@pytest.mark.parametrize("min_tier,expected", [("A", {"A"}), ("B", {"A", "B"}), ("C", {"A", "B", "C"}),
                                               ("D", {"A", "B", "C", "D"}), ("?", {"A", "B", "C", "D", "?"})])
def test_assembly_min_tier_filter_with_coverage(cov_db_path, min_tier, expected):
    got = {c.tier for c in get_assembly_candidates(cov_db_path, min_tier=min_tier)}
    assert got == expected


def test_assembly_tier_boundaries_exact():
    """The pure tier function at the exact documented cut-offs (>=, not >)."""
    from fillet.coarse_coverage import assembly_tier
    assert assembly_tier(1.0, 0.80) == "A" and assembly_tier(1.0, 0.7999) == "B"
    assert assembly_tier(0.80, 0.0) == "B" and assembly_tier(0.7999, 0.50) == "B" and assembly_tier(0.7999, 0.4999) == "C"
    assert assembly_tier(0.50, 0.0) == "C" and assembly_tier(0.4999, 0.0) == "D"
    assert assembly_tier(None, None) == "?" and assembly_tier(0.9, None) == "?"


def test_get_candidates_basic(cov_db_path):
    candidates = get_assembly_candidates(cov_db_path, min_tier="C")
    assert len(candidates) >= 1
    # E. coli: 96 coordinate-bearing reads on one 1 kb reference, ~5x over >90% of it -> coverage class A (bacteria)
    ecoli = next((c for c in candidates if "coli" in c.taxon_name.lower()), None)
    assert ecoli is not None
    assert ecoli.tier == "A"
    assert ecoli.genome_type == "bacteria"
    assert ecoli.primary_accession == "ACC_562"

def test_get_candidates_kingdom_filter(db_path):
    animals = get_assembly_candidates(db_path, kingdom_filter="animals", min_tier="C")
    assert all(c.kingdom == "animals" for c in animals)

def test_get_candidates_min_tier_A(db_path):
    tier_a = get_assembly_candidates(db_path, min_tier="A")
    for c in tier_a:
        assert c.tier in ("A", "D")

def test_get_candidates_sample_id(db_path):
    candidates = get_assembly_candidates(db_path, sample_id="S1", min_tier="C")
    assert all(c.sample_id == "S1" for c in candidates)

def test_get_candidates_nonexistent_db(tmp_path):
    with pytest.raises(FileNotFoundError):
        get_assembly_candidates(str(tmp_path / "ghost.fillet"))

def test_get_candidates_sorted_by_tier(db_path):
    candidates = get_assembly_candidates(db_path, min_tier="C")
    tier_order = {"D": -1, "A": 0, "B": 1, "C": 2, "COMPETITIVE": 3, "?": 4}
    orders = [tier_order.get(c.tier, 5) for c in candidates]
    assert orders == sorted(orders)

def test_get_candidates_ref_mode_noted(db_path):
    candidates = get_assembly_candidates(db_path, min_tier="C")
    # Animals with organelles ref_mode should have no scope note for mito
    bison = next((c for c in candidates if "bison" in c.taxon_name.lower()), None)
    if bison:
        # organelles mode + mito genome = no scope limitation
        assert "nuclear" not in bison.db_scope_note.lower()


# ──────────────────────────────────────────────────────────────
# assembly_readiness: _assess_taxon -- est_breadth_pct cross-accession scaling
# ──────────────────────────────────────────────────────────────

def _bacterium_taxon_map():
    return {
        "562": ("Escherichia coli", "species", "2"),
        "2": ("Bacteria", "superkingdom", None),
    }


def test_assess_taxon_est_breadth_pct_scales_by_unique_references():
    """n_covered_windows is a cross-accession SUM (relic_lca.py's own
    mean_windows_per_ref = n_covered_windows / unique_references convention),
    but ref_size is a SINGLE genome's size -- the expected-window budget must be
    scaled by unique_references or a taxon whose reads are spread thinly across
    many accessions reports the same breadth as one with the same window count
    concentrated on a single genome."""
    thr = _merge_thresholds(None)
    taxon_map = _bacterium_taxon_map()
    # 4,000,000bp bacterial genome / 50bp windows = 80,000 windows/accession.
    # n_covered_windows=8000 -> 10% breadth on exactly 1 accession.
    metrics_one_ref = {
        "direct_hard_reads": 100, "n_covered_windows": 8000, "unique_references": 1,
    }
    cand_one_ref = _assess_taxon(
        "562", metrics_one_ref, taxon_map, "S1", "bacteria", thr, acc_sizes={},
    )
    assert cand_one_ref.est_breadth_pct == pytest.approx(10.0, abs=0.1)

    # SAME n_covered_windows=8000, but spread across 10 accessions -- genuinely
    # thinner real per-accession coverage (~1% each on average), must report
    # a lower breadth, not the same 10%.
    metrics_ten_refs = {
        "direct_hard_reads": 100, "n_covered_windows": 8000, "unique_references": 10,
    }
    cand_ten_refs = _assess_taxon(
        "562", metrics_ten_refs, taxon_map, "S1", "bacteria", thr, acc_sizes={},
    )
    assert cand_ten_refs.est_breadth_pct == pytest.approx(1.0, abs=0.1)


def test_assess_taxon_est_breadth_pct_unchanged_for_default_single_reference():
    """unique_references missing/absent from metrics (older files, or a metrics
    dict that never set it) must default to 1 -- byte-identical to the
    pre-fix single-accession behavior, not silently treated as 0 accessions."""
    thr = _merge_thresholds(None)
    taxon_map = _bacterium_taxon_map()
    metrics_no_unique_refs = {"direct_hard_reads": 100, "n_covered_windows": 8000}
    cand = _assess_taxon(
        "562", metrics_no_unique_refs, taxon_map, "S1", "bacteria", thr, acc_sizes={},
    )
    assert cand.est_breadth_pct == pytest.approx(10.0, abs=0.1)


# ──────────────────────────────────────────────────────────────
# assembly_readiness: format_candidates_table
# ──────────────────────────────────────────────────────────────

def test_format_candidates_table(cov_db_path):
    candidates = get_assembly_candidates(cov_db_path, min_tier="C")
    assert len(candidates) > 0
    out = format_candidates_table(candidates, fmt="table")
    assert "Assembly Readiness" in out
    assert "Class" in out and "Tier" not in out

def test_format_candidates_tsv(cov_db_path):
    candidates = get_assembly_candidates(cov_db_path, min_tier="C")
    out = format_candidates_table(candidates, fmt="tsv")
    lines = out.strip().split("\n")
    assert lines[0].startswith("sample_id")
    assert len(lines) == 1 + len(candidates) and len(candidates) == 3     # A, B, C taxa

def test_format_candidates_json(db_path):
    candidates = get_assembly_candidates(db_path, min_tier="C")
    out = format_candidates_table(candidates, fmt="json")
    parsed = json.loads(out)
    assert isinstance(parsed, list)
    assert all("taxon_name" in c for c in parsed)


# ──────────────────────────────────────────────────────────────
# CLI smoke tests
# ──────────────────────────────────────────────────────────────

def test_cli_assembly_candidates(db_path):
    from fillet.cli import main
    rc = main(["assembly-candidates", db_path, "--min-tier", "C"])
    assert rc == 0

def test_cli_assembly_candidates_tsv(cov_db_path, tmp_path):
    from fillet.cli import main
    out = str(tmp_path / "out.tsv")
    rc = main(["assembly-candidates", cov_db_path, "--format", "tsv", "--output", out])
    assert rc == 0
    assert Path(out).exists()
    content = Path(out).read_text()
    assert "sample_id" in content

def test_cli_read_fate(db_path):
    from fillet.cli import main
    rc = main(["read-fate", db_path])
    assert rc == 0

def test_cli_read_fate_tsv(db_path, tmp_path):
    from fillet.cli import main
    out = str(tmp_path / "fate.tsv")
    rc = main(["read-fate", db_path, "--format", "tsv", "--output", out])
    assert rc == 0
    content = Path(out).read_text()
    assert "stage" in content

def test_cli_assembly_candidates_kingdom_filter(db_path):
    from fillet.cli import main
    rc = main(["assembly-candidates", db_path, "--kingdom", "bacteria"])
    assert rc == 0

def test_cli_assembly_candidates_min_tier_A(db_path):
    from fillet.cli import main
    rc = main(["assembly-candidates", db_path, "--min-tier", "A"])
    assert rc == 0


# ── GUI panel module tests (no Qt display required) ───────────────────────────

def test_assembly_panel_module_constants():
    """Assembly panel module loads and exposes expected tier constants."""
    import importlib
    import importlib.util
    import sys
    # Import without instantiating Qt widgets
    spec = importlib.util.spec_from_file_location(
        "fillet.gui.assembly_panel",   # W44: panels use relative imports now
        Path(__file__).parent.parent / "src" / "fillet" / "gui" / "assembly_panel.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert "A" in mod._TIER_COLORS
    assert "B" in mod._TIER_COLORS
    assert "COMPETITIVE" in mod._TIER_COLORS
    assert set(mod._TIER_ORDER) == {"A", "B", "C", "D", "COMPETITIVE"}
    assert len(mod._COLUMNS) >= 10
    assert "Any tier" in mod._MIN_TIER_MAP


def test_read_fate_panel_module_constants():
    """Read fate panel module loads and exposes expected fate color constants."""
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "fillet.gui.read_fate_panel",   # W44
        Path(__file__).parent.parent / "src" / "fillet" / "gui" / "read_fate_panel.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    # "no_hit" is not a real ReadFateLine.fate value (the real fate string
    # is "unclassified_no_hits" -- see read_fate.py's _build_report()); this
    # test previously asserted the stale/wrong key's presence, encoding a
    # 2026-07-audit-confirmed bug instead of catching it.
    assert "assigned" in mod._FATE_COLORS
    assert "novel" in mod._FATE_COLORS
    assert "unclassified_no_hits" in mod._FATE_COLORS
    assert len(mod._COLUMNS) >= 6


def test_assembly_panel_set_db_path_interface():
    """AssemblyPanel.set_db_path accepts a string path (interface check)."""
    import inspect
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "fillet.gui.assembly_panel",   # W44: panels use relative imports now
        Path(__file__).parent.parent / "src" / "fillet" / "gui" / "assembly_panel.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    sig = inspect.signature(mod.AssemblyPanel.set_db_path)
    params = list(sig.parameters.keys())
    assert "db_path" in params
    assert "self" in params


def test_read_fate_panel_set_db_path_interface():
    """ReadFatePanel.set_db_path accepts a string path (interface check)."""
    import inspect
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "fillet.gui.read_fate_panel",   # W44
        Path(__file__).parent.parent / "src" / "fillet" / "gui" / "read_fate_panel.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    sig = inspect.signature(mod.ReadFatePanel.set_db_path)
    params = list(sig.parameters.keys())
    assert "db_path" in params
    assert "self" in params


def test_analysis_panel_set_db_path_interface():
    """AnalysisPanel.set_db_path method exists and accepts db_path."""
    import inspect
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "fillet.gui.analysis_panel",   # W44
        Path(__file__).parent.parent / "src" / "fillet" / "gui" / "analysis_panel.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert hasattr(mod.AnalysisPanel, "set_db_path")
    sig = inspect.signature(mod.AnalysisPanel.set_db_path)
    assert "db_path" in sig.parameters
