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
    build_pipeline_summary,
    fate_counts_from_assignments,
    format_fate_table,
    read_fate_from_sqlite,
    lookup_read_fate,
    export_all_read_fates,
    reconcile_counts,
    FATE_LABELS,
    STATUS_TO_FATE,
)
from fillet.assembly_readiness import (
    AssemblyCandidate,
    DEFAULT_THRESHOLDS,
    CORRECTION_FACTORS,
    GENOME_TYPE_SIZES,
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

def test_get_candidates_basic(db_path):
    candidates = get_assembly_candidates(db_path, min_tier="C")
    assert len(candidates) >= 1
    # E.coli has 250 reads, 35 windows → should be Tier A for bacteria
    ecoli = next((c for c in candidates if "coli" in c.taxon_name.lower()), None)
    assert ecoli is not None
    assert ecoli.tier in ("A", "B", "D")
    assert ecoli.genome_type == "bacteria"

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
# assembly_readiness: format_candidates_table
# ──────────────────────────────────────────────────────────────

def test_format_candidates_table(db_path):
    candidates = get_assembly_candidates(db_path, min_tier="C")
    assert len(candidates) > 0
    out = format_candidates_table(candidates, fmt="table")
    assert "Assembly Readiness" in out
    assert "Tier" in out

def test_format_candidates_tsv(db_path):
    candidates = get_assembly_candidates(db_path, min_tier="C")
    out = format_candidates_table(candidates, fmt="tsv")
    lines = out.strip().split("\n")
    assert lines[0].startswith("sample_id")
    assert len(lines) >= 2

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

def test_cli_assembly_candidates_tsv(db_path, tmp_path):
    from fillet.cli import main
    out = str(tmp_path / "out.tsv")
    rc = main(["assembly-candidates", db_path, "--format", "tsv", "--output", out])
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
        "assembly_panel",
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
        "read_fate_panel",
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
        "assembly_panel",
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
        "read_fate_panel",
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
        "analysis_panel",
        Path(__file__).parent.parent / "src" / "fillet" / "gui" / "analysis_panel.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert hasattr(mod.AnalysisPanel, "set_db_path")
    sig = inspect.signature(mod.AnalysisPanel.set_db_path)
    assert "db_path" in sig.parameters
