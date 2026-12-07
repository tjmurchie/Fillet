"""Tests for fillet.assembly_readiness -- tier ordering/filtering correctness.

2026-07 audit finding (found while auditing assembly_panel.py's GUI data
bindings -- Tyler: "make sure all of the info that appears in the GUI is
directly linked properly to the real data in the files"): both
_passes_min_tier() and get_assembly_candidates()'s internal sort key used a
tier-order dict with "D": -1, contradicting this module's own stated
ordering ("A < B < C < D < COMPETITIVE < ?"). assembly_panel.py's "Any tier"
dropdown option maps to min_tier="D" -- with the buggy dict,
_passes_min_tier(tier, "D") only returned True for tier=="D" itself (since
order.get(tier) <= -1 is false for A/B/C), so "Any tier" silently hid every
tier-A/B/C candidate instead of showing everything. The sort key had the
same bug, sorting tier-D candidates FIRST instead of last.
"""
from __future__ import annotations

import json
import sqlite3

import pytest

from fillet.assembly_readiness import (
    _passes_min_tier, _assess_taxon, DEFAULT_THRESHOLDS,
    _get_genus_taxid, _get_family_taxid,
    get_assembly_candidates, get_lineage_assembly_stats,
)


class TestPassesMinTier:
    def test_any_tier_min_d_includes_every_letter_tier(self):
        """assembly_panel.py's "Any tier" option maps to min_tier="D" --
        this must include A, B, C, and D, not just D."""
        for tier in ("A", "B", "C", "D"):
            assert _passes_min_tier(tier, "D") is True

    def test_any_tier_excludes_competitive_and_unknown(self):
        assert _passes_min_tier("COMPETITIVE", "D") is False
        assert _passes_min_tier("?", "D") is False

    def test_a_only_excludes_worse_tiers(self):
        assert _passes_min_tier("A", "A") is True
        assert _passes_min_tier("B", "A") is False
        assert _passes_min_tier("C", "A") is False
        assert _passes_min_tier("D", "A") is False

    def test_a_or_b_includes_a_and_b_only(self):
        assert _passes_min_tier("A", "B") is True
        assert _passes_min_tier("B", "B") is True
        assert _passes_min_tier("C", "B") is False
        assert _passes_min_tier("D", "B") is False

    def test_a_b_or_c_excludes_only_d(self):
        assert _passes_min_tier("A", "C") is True
        assert _passes_min_tier("B", "C") is True
        assert _passes_min_tier("C", "C") is True
        assert _passes_min_tier("D", "C") is False


class TestAssessTaxonDirectReadsFallback:
    """2026-07-10 audit finding: _assess_taxon's direct_reads fallback used
    metrics.get("hard_reads", ...) -- hard_reads is cumulative_hard_reads
    (relic_lca.py rolls this up to include every descendant's reads too, via
    `for anc in taxonomy.ancestors(a.assigned_taxid, include_self=True):
    cum_hard[akey] += 1`), not a direct-reads count. A passthrough ancestor
    node (direct_hard_reads == 0, e.g. a genus/family-level LCA collapse
    with all its reads actually resolved to child species) would report
    thousands of "direct" reads scattered across many descendant species --
    nonsensical for assembly viability, which needs reads actually assigned
    to this taxon. Confirmed via direct repro before fixing: a synthetic
    family-rank node with direct_hard_reads=0 but hard_reads=50000 reported
    direct_reads=50000 pre-fix."""

    def _taxon_map(self):
        return {"999": ("Sciuridae", "family", "1")}

    def test_passthrough_node_with_zero_direct_reads_is_excluded(self):
        metrics = {
            "direct_weighted_reads": 0.0,
            "direct_hard_reads": 0,
            "hard_reads": 50000,  # cumulative -- rolled up from descendants
            "n_covered_windows": 2,
            "stack_concentration": 0.9,
        }
        cand = _assess_taxon(
            taxid="999", metrics=metrics, taxon_map=self._taxon_map(),
            sample_id="s1", ref_mode="organelles-prokaryotes",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
        )
        # direct_reads < 1 -> excluded entirely, not reported as a 50000-read candidate
        assert cand is None

    def test_real_direct_reads_used_when_weighted_is_zero(self):
        metrics = {
            "direct_weighted_reads": 0.0,
            "direct_hard_reads": 42,
            "hard_reads": 50000,
            "n_covered_windows": 2,
            "stack_concentration": 0.9,
        }
        cand = _assess_taxon(
            taxid="999", metrics=metrics, taxon_map=self._taxon_map(),
            sample_id="s1", ref_mode="organelles-prokaryotes",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
        )
        assert cand is not None
        assert cand.direct_reads == 42


class TestAssessTaxonFragmentLength:
    """2026-07-10 audit finding: est_depth used metrics.get("mean_read_len", 60)
    -- mean_read_len is not a real TaxonSummary field (always missing), so
    this always silently used the hardcoded 60bp fallback regardless of the
    taxon's actual observed fragment lengths. median_frag_len is the real
    per-taxon field; using it makes the depth estimate reflect real aDNA
    fragment-length variation instead of a constant assumption."""

    def test_median_frag_len_changes_depth_estimate(self):
        taxon_map = {"1": ("Test", "species", "1")}
        base_metrics = {
            "direct_weighted_reads": 100,
            "n_covered_windows": 10,
            "stack_concentration": 0.1,
        }
        short = _assess_taxon(
            taxid="1", metrics={**base_metrics, "median_frag_len": 35.0},
            taxon_map=taxon_map, sample_id="s1", ref_mode="organelles-prokaryotes",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
        )
        long = _assess_taxon(
            taxid="1", metrics={**base_metrics, "median_frag_len": 120.0},
            taxon_map=taxon_map, sample_id="s1", ref_mode="organelles-prokaryotes",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
        )
        # Same read count, different real fragment length -> different depth
        assert long.est_depth > short.est_depth
        assert short.est_depth == pytest.approx(100 * 2.0 * 35.0 / 16500, rel=1e-6)

    def test_missing_median_frag_len_falls_back_to_60bp(self):
        taxon_map = {"1": ("Test", "species", "1")}
        cand = _assess_taxon(
            taxid="1",
            metrics={"direct_weighted_reads": 100, "n_covered_windows": 10, "stack_concentration": 0.1},
            taxon_map=taxon_map, sample_id="s1", ref_mode="organelles-prokaryotes",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
        )
        assert cand.est_depth == pytest.approx(100 * 2.0 * 60.0 / 16500, rel=1e-6)


class TestAssessTaxonBreadthWindowSize:
    """2026-07-11 audit finding (Tyler: assembly-candidate rankings "didn't make
    sense"): est_breadth_pct's denominator used a hardcoded window_size_est of
    1000 bp, but n_covered_windows actually counts distinct 50 bp bins
    (relic_lca.py: "n_covered_windows: count of distinct (accession, 50bp-bin)
    pairs"). This ~20x mismatch made total_windows_est ~20x too SMALL, so
    est_breadth_pct was inflated by ~20x -- a taxon covering only 16 of 330 real
    50bp windows in a 16,500bp mitogenome (4.8% true breadth) computed
    est_breadth_pct = 100% pre-fix (16/16, using the wrong 1kb-window total of
    16), potentially misclassifying a near-empty-coverage taxon as class D
    ('de novo viable, very high breadth')."""

    def test_breadth_uses_50bp_windows_not_1kb(self):
        taxon_map = {"1": ("Test", "species", "1")}
        cand = _assess_taxon(
            taxid="1",
            metrics={"direct_weighted_reads": 100, "n_covered_windows": 16, "stack_concentration": 0.1},
            taxon_map=taxon_map, sample_id="s1", ref_mode="organelles-prokaryotes",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
        )
        # 16,500 bp mito genome / 50 bp windows = 330 total windows -> 16/330 ~= 4.8%
        assert cand.est_breadth_pct == pytest.approx(100.0 * 16 / 330, rel=1e-3)
        # The pre-fix value (100.0, from 16/16 using a 1kb-window total of 16) must NOT occur.
        assert cand.est_breadth_pct < 10.0

    def test_full_coverage_of_a_mito_genome_is_near_100_percent(self):
        taxon_map = {"1": ("Test", "species", "1")}
        cand = _assess_taxon(
            taxid="1",
            # 330 windows = every 50bp bin of a 16,500bp mitogenome covered
            metrics={"direct_weighted_reads": 500, "n_covered_windows": 330, "stack_concentration": 0.1},
            taxon_map=taxon_map, sample_id="s1", ref_mode="organelles-prokaryotes",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
        )
        assert cand.est_breadth_pct == pytest.approx(100.0, rel=1e-3)


class TestAssessTaxonPrimaryAccession:
    """2026-07-11 audit finding (Tyler: assembly candidates "nothing useful was
    populating"): _assess_taxon() used to look up metrics.get("top_accession")/
    metrics.get("best_subject_id") directly on the TaxonSummary metrics_json
    blob -- neither field has ever existed on TaxonSummary (only on the per-read
    ReadAssignment), so primary_accession was always None regardless of real
    data. It must instead be passed in from a real per-taxon aggregation over
    read_assignment.payload_json (see _load_primary_accessions() below)."""

    def test_primary_acc_param_is_used_directly(self):
        taxon_map = {"1": ("Test", "species", "1")}
        cand = _assess_taxon(
            taxid="1",
            metrics={"direct_weighted_reads": 100, "n_covered_windows": 10, "stack_concentration": 0.1},
            taxon_map=taxon_map, sample_id="s1", ref_mode="organelles-prokaryotes",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
            primary_acc="NC_012920.1",
        )
        assert cand.primary_accession == "NC_012920.1"

    def test_no_primary_acc_param_leaves_it_none_not_a_crash(self):
        taxon_map = {"1": ("Test", "species", "1")}
        cand = _assess_taxon(
            taxid="1",
            metrics={"direct_weighted_reads": 100, "n_covered_windows": 10, "stack_concentration": 0.1},
            taxon_map=taxon_map, sample_id="s1", ref_mode="organelles-prokaryotes",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
        )
        assert cand.primary_accession is None

    def test_metrics_json_top_accession_key_is_no_longer_consulted(self):
        """Even if a metrics blob happens to carry a stray 'top_accession' or
        'best_subject_id' key (neither is ever actually written there by
        viewer_sqlite.py), it must NOT be used -- only the primary_acc param."""
        taxon_map = {"1": ("Test", "species", "1")}
        cand = _assess_taxon(
            taxid="1",
            metrics={
                "direct_weighted_reads": 100, "n_covered_windows": 10, "stack_concentration": 0.1,
                "top_accession": "WRONG_SOURCE", "best_subject_id": "ALSO_WRONG",
            },
            taxon_map=taxon_map, sample_id="s1", ref_mode="organelles-prokaryotes",
            thr=DEFAULT_THRESHOLDS, acc_sizes={},
            primary_acc="REAL_ACCESSION.1",
        )
        assert cand.primary_accession == "REAL_ACCESSION.1"


class TestLoadPrimaryAccessions:
    """_load_primary_accessions() aggregates the most-common best_subject_id per
    taxon directly from read_assignment.payload_json -- the real place this
    data lives, unlike the old (always-empty) metrics_json lookup."""

    def _db(self, tmp_path, rows):
        import json
        import sqlite3
        path = tmp_path / "test.fillet"
        con = sqlite3.connect(str(path))
        con.execute(
            "CREATE TABLE read_assignment(read_key TEXT PRIMARY KEY, read_id TEXT, "
            "sample_id TEXT, assigned_taxid TEXT, payload_json TEXT NOT NULL)"
        )
        for i, (taxid, sample_id, acc) in enumerate(rows):
            payload = json.dumps({"best_subject_id": acc}) if acc else "{}"
            con.execute(
                "INSERT INTO read_assignment VALUES (?,?,?,?,?)",
                (f"k{i}", f"r{i}", sample_id, taxid, payload),
            )
        con.commit()
        con.row_factory = sqlite3.Row
        return con

    def test_picks_most_common_accession(self, tmp_path):
        from fillet.assembly_readiness import _load_primary_accessions
        con = self._db(tmp_path, [
            ("9", "s1", "ACC_A"), ("9", "s1", "ACC_A"), ("9", "s1", "ACC_B"),
        ])
        result = _load_primary_accessions(con, "s1")
        assert result["9"] == "ACC_A"

    def test_unclassified_reads_excluded(self, tmp_path):
        from fillet.assembly_readiness import _load_primary_accessions
        con = self._db(tmp_path, [("0", "s1", "SHOULD_NOT_APPEAR"), ("9", "s1", "ACC_A")])
        result = _load_primary_accessions(con, "s1")
        assert "0" not in result
        assert result["9"] == "ACC_A"

    def test_different_sample_excluded(self, tmp_path):
        from fillet.assembly_readiness import _load_primary_accessions
        con = self._db(tmp_path, [("9", "s1", "ACC_A"), ("9", "s2", "ACC_B")])
        result = _load_primary_accessions(con, "s1")
        assert result["9"] == "ACC_A"

    def test_empty_table_returns_empty_dict(self, tmp_path):
        from fillet.assembly_readiness import _load_primary_accessions
        con = self._db(tmp_path, [])
        assert _load_primary_accessions(con, "s1") == {}

    def test_fast_path_uses_best_subject_id_column_not_payload_json(self, tmp_path):
        """C1 fix: a SCHEMA_VERSION 7+ .fillet file persists best_subject_id as
        its own indexed read_assignment column (populated at write time in
        viewer_sqlite.py, straight from the in-memory ReadAssignment). When that
        column exists, _load_primary_accessions() must read it directly (a plain
        indexed column scan) instead of json.loads()-ing payload_json -- prove
        this by making the column and payload_json disagree; the column's value
        must win since it is the one the fast path is supposed to consult."""
        from fillet.assembly_readiness import _load_primary_accessions
        path = tmp_path / "test_fast.fillet"
        con = sqlite3.connect(str(path))
        con.execute(
            "CREATE TABLE read_assignment(read_key TEXT PRIMARY KEY, read_id TEXT, "
            "sample_id TEXT, assigned_taxid TEXT, payload_json TEXT NOT NULL, "
            "best_subject_id TEXT)"
        )
        con.execute(
            "INSERT INTO read_assignment VALUES (?,?,?,?,?,?)",
            ("k0", "r0", "s1", "9",
             json.dumps({"best_subject_id": "WRONG_FROM_PAYLOAD_JSON"}),
             "REAL_FAST_PATH_ACCESSION"),
        )
        con.commit()
        con.row_factory = sqlite3.Row
        result = _load_primary_accessions(con, "s1")
        assert result["9"] == "REAL_FAST_PATH_ACCESSION"

    def test_fast_path_still_excludes_unclassified_and_other_samples(self, tmp_path):
        """Same fast-path column, but confirm the sample_id/assigned_taxid!='0'
        filtering still applies exactly as it does on the slow (payload_json)
        path."""
        from fillet.assembly_readiness import _load_primary_accessions
        path = tmp_path / "test_fast2.fillet"
        con = sqlite3.connect(str(path))
        con.execute(
            "CREATE TABLE read_assignment(read_key TEXT PRIMARY KEY, read_id TEXT, "
            "sample_id TEXT, assigned_taxid TEXT, payload_json TEXT NOT NULL, "
            "best_subject_id TEXT)"
        )
        rows = [
            ("k0", "r0", "s1", "0", "ACC_UNCLASSIFIED"),
            ("k1", "r1", "s1", "9", "ACC_A"),
            ("k2", "r2", "s1", "9", "ACC_A"),
            ("k3", "r3", "s1", "9", "ACC_B"),
            ("k4", "r4", "s2", "9", "ACC_OTHER_SAMPLE"),
        ]
        for key, rid, sid, taxid, acc in rows:
            con.execute(
                "INSERT INTO read_assignment VALUES (?,?,?,?,?,?)",
                (key, rid, sid, taxid, "{}", acc),
            )
        con.commit()
        con.row_factory = sqlite3.Row
        result = _load_primary_accessions(con, "s1")
        assert "0" not in result
        assert result["9"] == "ACC_A"


def _metrics(direct_reads, windows=10, stk=0.1):
    return json.dumps({
        "direct_weighted_reads": direct_reads, "n_covered_windows": windows,
        "stack_concentration": stk,
    })


def _write_lineage_db(path, rows):
    """rows: list of (taxid, name, rank, parent_taxid, direct_reads_or_None).
    A None read count means this taxid gets NO summary row (never itself an
    LCA call target) -- only a taxon table entry."""
    con = sqlite3.connect(str(path))
    con.execute("CREATE TABLE taxon(taxid TEXT, name TEXT, rank TEXT, parent_taxid TEXT)")
    con.execute("CREATE TABLE summary(taxid TEXT, sample_id TEXT, metrics_json TEXT)")
    con.execute("CREATE TABLE pipeline_params(param_key TEXT, param_value TEXT)")
    con.execute("CREATE TABLE read_assignment(read_key TEXT PRIMARY KEY, read_id TEXT, "
                "sample_id TEXT, assigned_taxid TEXT, payload_json TEXT NOT NULL)")
    con.execute("INSERT INTO pipeline_params VALUES ('ref_mode', 'organelles-prokaryotes')")
    for taxid, name, rank, parent, reads in rows:
        con.execute("INSERT INTO taxon VALUES (?,?,?,?)", (taxid, name, rank, parent))
        if reads is not None:
            con.execute("INSERT INTO summary VALUES (?,?,?)", (taxid, "s1", _metrics(reads)))
    con.commit()
    con.close()


class TestGetFamilyTaxid:
    def _taxon_map(self):
        return {
            "1": ("root", "no rank", "1"),
            "10": ("TestFamily", "family", "1"),
            "100": ("TestGenus", "genus", "10"),
            "1000": ("TestSpecies", "species", "100"),
        }

    def test_walks_up_to_family(self):
        assert _get_family_taxid("1000", self._taxon_map()) == "10"

    def test_returns_none_when_no_family_ancestor_exists(self):
        tm = {"1": ("root", "no rank", "1"), "5": ("Orphan", "species", "1")}
        assert _get_family_taxid("5", tm) is None

    def test_genus_and_family_helpers_agree_on_the_same_lineage(self):
        tm = self._taxon_map()
        assert _get_genus_taxid("1000", tm) == "100"
        assert _get_family_taxid("1000", tm) == "10"


class TestSpeciesOnlyFilter:
    """2026-07-23 bug: Assembly Candidates listed genus/family/order/clade-level
    rows (e.g. plant clade "lamiids") mixed in with genuine species candidates,
    because `summary` stores an independent row at EVERY rank an LCA call ever
    landed on. species_only=True must exclude anything above species rank."""

    def test_species_only_excludes_higher_ranks(self, tmp_path):
        db_path = tmp_path / "v.fillet"
        _write_lineage_db(db_path, [
            ("1", "root", "no rank", "1", None),
            ("10", "TestFamily", "family", "1", 300),   # LCA-called at family too
            ("100", "TestGenus", "genus", "10", 200),   # LCA-called at genus too
            ("1000", "TestSpecies", "species", "100", 500),
        ])
        all_cands = get_assembly_candidates(db_path, min_tier="?")
        species_cands = get_assembly_candidates(db_path, min_tier="?", species_only=True)
        assert {c.taxon_id for c in all_cands} == {"10", "100", "1000"}
        assert {c.taxon_id for c in species_cands} == {"1000"}

    def test_species_only_keeps_subspecies(self, tmp_path):
        db_path = tmp_path / "v.fillet"
        _write_lineage_db(db_path, [
            ("1", "root", "no rank", "1", None),
            ("100", "TestGenus", "genus", "1", 200),
            ("1000", "TestSpecies", "species", "100", 500),
            ("1001", "TestSubspecies", "subspecies", "1000", 300),
        ])
        species_cands = get_assembly_candidates(db_path, min_tier="?", species_only=True)
        assert {c.taxon_id for c in species_cands} == {"1000", "1001"}


class TestGetLineageAssemblyStats:
    """Expandable species -> genus/family sub-row data: genus/family stats
    already exist as independent `summary` rows (same mechanism species_only
    filters OUT of the main list) -- this just looks them up for a given
    species taxid, with no new aggregation."""

    def test_returns_genus_and_family_stats_when_both_have_summary_rows(self, tmp_path):
        db_path = tmp_path / "v.fillet"
        _write_lineage_db(db_path, [
            ("1", "root", "no rank", "1", None),
            ("10", "TestFamily", "family", "1", 300),
            ("100", "TestGenus", "genus", "10", 200),
            ("1000", "TestSpecies", "species", "100", 500),
        ])
        stats = get_lineage_assembly_stats(db_path, "1000", sample_id="s1")
        assert stats["genus"] is not None
        assert stats["genus"].taxon_id == "100"
        assert stats["genus"].direct_reads == 200
        assert stats["family"] is not None
        assert stats["family"].taxon_id == "10"
        assert stats["family"].direct_reads == 300

    def test_ancestor_with_no_summary_row_returns_none_not_a_crash(self, tmp_path):
        db_path = tmp_path / "v.fillet"
        _write_lineage_db(db_path, [
            ("1", "root", "no rank", "1", None),
            ("10", "TestFamily", "family", "1", None),   # never itself an LCA call
            ("100", "TestGenus", "genus", "10", None),   # never itself an LCA call
            ("1000", "TestSpecies", "species", "100", 500),
        ])
        stats = get_lineage_assembly_stats(db_path, "1000", sample_id="s1")
        assert stats["genus"] is None
        assert stats["family"] is None

    def test_no_family_ancestor_in_lineage_returns_none_for_family_only(self, tmp_path):
        db_path = tmp_path / "v.fillet"
        _write_lineage_db(db_path, [
            ("1", "root", "no rank", "1", None),
            ("100", "TestGenus", "genus", "1", 200),   # no family rank in this lineage at all
            ("1000", "TestSpecies", "species", "100", 500),
        ])
        stats = get_lineage_assembly_stats(db_path, "1000", sample_id="s1")
        assert stats["genus"] is not None
        assert stats["family"] is None


class TestAssessCandidatesFromSummariesSpeciesOnly:
    """assess_candidates_from_summaries() is the in-process (pre-.fillet)
    equivalent of get_assembly_candidates() used by damage_plots.py -- it
    needed the same species_only gate for the same reason: `summaries`
    carries one independent row per rank an LCA call ever landed on."""

    def _taxonomy(self):
        from fillet.taxonomy import Taxonomy, Taxon
        return Taxonomy(taxa={
            "1": Taxon(taxid="1", parent="1", rank="root", name="root"),
            "10": Taxon(taxid="10", parent="1", rank="family", name="TestFamily"),
            "100": Taxon(taxid="100", parent="10", rank="genus", name="TestGenus"),
            "1000": Taxon(taxid="1000", parent="100", rank="species", name="TestSpecies"),
            "1001": Taxon(taxid="1001", parent="1000", rank="subspecies", name="TestSubspecies"),
        })

    def _summary(self, taxid, name, rank, direct_reads):
        from fillet.relic_lca import TaxonSummary
        return TaxonSummary(
            taxid=taxid, name=name, rank=rank, sample_id="s1",
            direct_hard_reads=direct_reads, cumulative_hard_reads=direct_reads,
            direct_weighted_reads=float(direct_reads), authenticity_tier=1,
            n_covered_windows=10, stack_concentration=0.1,
        )

    def test_species_only_false_includes_every_rank(self):
        from fillet.assembly_readiness import assess_candidates_from_summaries
        summaries = [
            self._summary("10", "TestFamily", "family", 300),
            self._summary("100", "TestGenus", "genus", 200),
            self._summary("1000", "TestSpecies", "species", 500),
        ]
        cands = assess_candidates_from_summaries(summaries, self._taxonomy())
        assert {c.taxon_id for c in cands} == {"10", "100", "1000"}

    def test_species_only_true_excludes_higher_ranks(self):
        from fillet.assembly_readiness import assess_candidates_from_summaries
        summaries = [
            self._summary("10", "TestFamily", "family", 300),
            self._summary("100", "TestGenus", "genus", 200),
            self._summary("1000", "TestSpecies", "species", 500),
        ]
        cands = assess_candidates_from_summaries(summaries, self._taxonomy(), species_only=True)
        assert {c.taxon_id for c in cands} == {"1000"}

    def test_species_only_true_keeps_subspecies(self):
        from fillet.assembly_readiness import assess_candidates_from_summaries
        summaries = [
            self._summary("1000", "TestSpecies", "species", 500),
            self._summary("1001", "TestSubspecies", "subspecies", 300),
        ]
        cands = assess_candidates_from_summaries(summaries, self._taxonomy(), species_only=True)
        assert {c.taxon_id for c in cands} == {"1000", "1001"}
