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

def test_status_to_fate_em_demoted():
    assert _status_to_fate("unclassified:em_coherence_lift:unclassified") == "unclassified_em_demoted"

def test_status_to_fate_lca_broad():
    assert _status_to_fate("unclassified:lca_too_broad:family") == "unclassified_lca_broad"

def test_status_to_fate_rank_capped():
    assert _status_to_fate("rank_cap:unclassified(phylum)") == "unclassified_rank_capped"

def test_status_to_fate_empty():
    assert _status_to_fate("") == "unclassified_other"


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
    assert _passes_min_tier("A", "A")
    assert _passes_min_tier("A", "B")
    assert _passes_min_tier("B", "B")
    assert not _passes_min_tier("C", "B")
    assert not _passes_min_tier("C", "A")
    assert _passes_min_tier("D", "A")   # D = de novo = tier -1 → always passes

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
    assert "assigned" in mod._FATE_COLORS
    assert "novel" in mod._FATE_COLORS
    assert "no_hit" in mod._FATE_COLORS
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
