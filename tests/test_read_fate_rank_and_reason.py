"""Tests for read_fate.rank_distribution_from_tsv / hit_filter_reason_breakdown_from_tsv.

These read read_assignments.tsv rather than the .fillet SQLite because the
SQLite read_assignment table's payload_json is a curated field subset that
excludes n_hits_raw and best_aln_len entirely (see write_viewer_sqlite() in
viewer_sqlite.py) -- both fields these functions need.
"""
from __future__ import annotations

import csv

import pytest

from fillet.read_fate import (
    RANK_BUCKETS,
    HIT_FILTER_REASON_BUCKETS,
    DEFAULT_HIT_FILTER_THRESHOLDS,
    rank_distribution_from_tsv,
    hit_filter_reason_breakdown_from_tsv,
    hit_filter_reason_breakdown_from_ledger,
    hit_filter_reason_column_present,
)

COLUMNS = ["status", "assigned_taxid", "assigned_rank", "n_hits_raw", "best_bitscore",
           "best_aln_len", "best_pident", "best_qcov", "read_len"]


def _write_tsv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in COLUMNS})


class TestRankDistributionFromTsv:
    def test_missing_file_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            rank_distribution_from_tsv(tmp_path / "does_not_exist.tsv")

    def test_buckets_sum_to_total_row_count(self, tmp_path):
        p = tmp_path / "a.read_assignments.tsv"
        _write_tsv(p, [
            {"status": "assigned", "assigned_rank": "species", "n_hits_raw": 5},
            {"status": "assigned", "assigned_rank": "subspecies", "n_hits_raw": 5},
            {"status": "assigned", "assigned_rank": "genus", "n_hits_raw": 5},
            {"status": "assigned", "assigned_rank": "family", "n_hits_raw": 5},
            {"status": "assigned", "assigned_rank": "order", "n_hits_raw": 5},
            {"status": "unclassified:no_candidate_hits", "n_hits_raw": 3},   # not_assigned (aligned)
            {"status": "unclassified:no_candidate_hits", "n_hits_raw": 0},   # not_aligned
        ])
        result = rank_distribution_from_tsv(p)
        assert set(result) == set(RANK_BUCKETS)
        assert sum(result.values()) == 7
        assert result["subspecies_or_below"] == 1
        assert result["species"] == 1
        assert result["genus"] == 1
        assert result["family"] == 1
        assert result["order_or_above"] == 1
        assert result["not_assigned"] == 1
        assert result["not_aligned"] == 1

    def test_missing_n_hits_raw_defaults_to_not_aligned(self, tmp_path):
        # Blank/malformed n_hits_raw must not crash -- treat as 0 (not_aligned)
        # rather than raising, since real TSVs can have blank cells.
        p = tmp_path / "a.read_assignments.tsv"
        _write_tsv(p, [{"status": "unclassified:no_candidate_hits", "n_hits_raw": ""}])
        result = rank_distribution_from_tsv(p)
        assert result["not_aligned"] == 1

    def test_demoted_reads_count_as_not_assigned(self, tmp_path):
        # Post-walk demotions keep a leading "assigned" status token but carry
        # assigned_taxid "0"; they must not be bucketed by their "no rank" label.
        p = tmp_path / "a.read_assignments.tsv"
        _write_tsv(p, [
            {"status": "assigned;conflicted_cross_clade;cross_clade_tie:unclassified(lca_too_broad:cellular organisms)",
             "assigned_taxid": "0", "assigned_rank": "no rank", "n_hits_raw": 4},
            {"status": "assigned;em_coherence_lift:unclassified(lca_too_broad:Mammalia)",
             "assigned_taxid": "0", "assigned_rank": "no rank", "n_hits_raw": 4},
            {"status": "assigned;rank_cap:unclassified", "assigned_taxid": "0",
             "assigned_rank": "no rank", "n_hits_raw": 4},
            {"status": "assigned", "assigned_taxid": "9913", "assigned_rank": "species", "n_hits_raw": 4},
        ])
        result = rank_distribution_from_tsv(p)
        assert result["not_assigned"] == 3
        assert result["order_or_above"] == 0
        assert result["species"] == 1

    def test_unrecognised_rank_falls_back_to_order_or_above(self, tmp_path):
        p = tmp_path / "a.read_assignments.tsv"
        _write_tsv(p, [{"status": "assigned", "assigned_rank": "no rank", "n_hits_raw": 5}])
        result = rank_distribution_from_tsv(p)
        assert result["order_or_above"] == 1


class TestHitFilterReasonBreakdownFromTsv:
    def test_missing_file_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            hit_filter_reason_breakdown_from_tsv(tmp_path / "does_not_exist.tsv")

    def test_only_no_candidate_hits_reads_counted(self, tmp_path):
        p = tmp_path / "a.read_assignments.tsv"
        _write_tsv(p, [
            {"status": "assigned", "n_hits_raw": 5, "best_bitscore": 100},
            {"status": "unclassified:em_coherence_lift", "n_hits_raw": 5, "best_bitscore": 100},
            {"status": "unclassified:no_candidate_hits", "n_hits_raw": 0},
        ])
        result = hit_filter_reason_breakdown_from_tsv(p)
        assert sum(result.values()) == 1   # only the third row counts
        assert result["not_aligned"] == 1

    def test_reason_buckets_match_which_threshold_failed(self, tmp_path):
        thr = DEFAULT_HIT_FILTER_THRESHOLDS
        p = tmp_path / "a.read_assignments.tsv"
        _write_tsv(p, [
            # Fails bitscore only
            {"status": "unclassified:no_candidate_hits", "n_hits_raw": 3,
             "best_bitscore": thr["min_bitscore"] - 1, "best_aln_len": 100,
             "best_pident": 99, "read_len": 100},
            # Fails aln_len only
            {"status": "unclassified:no_candidate_hits", "n_hits_raw": 3,
             "best_bitscore": 999, "best_aln_len": thr["min_aln_len"] - 1,
             "best_pident": 99, "read_len": 100},
            # Fails pident only
            {"status": "unclassified:no_candidate_hits", "n_hits_raw": 3,
             "best_bitscore": 999, "best_aln_len": 100,
             "best_pident": thr["min_pident"] - 1, "read_len": 100},
            # Fails read length (too short)
            {"status": "unclassified:no_candidate_hits", "n_hits_raw": 3,
             "best_bitscore": 999, "best_aln_len": 100,
             "best_pident": 99, "read_len": thr["min_read_len"] - 1},
            # Passes every checkable threshold -> "other" (e.g. evalue/unknown taxid)
            {"status": "unclassified:no_candidate_hits", "n_hits_raw": 3,
             "best_bitscore": 999, "best_aln_len": 100,
             "best_pident": 99, "read_len": 100},
        ])
        result = hit_filter_reason_breakdown_from_tsv(p)
        assert result["low_bitscore"] == 1
        assert result["short_alignment"] == 1
        assert result["low_identity"] == 1
        assert result["read_length"] == 1
        assert result["other"] == 1
        assert sum(result.values()) == 5

    def test_custom_thresholds_change_the_verdict(self, tmp_path):
        p = tmp_path / "a.read_assignments.tsv"
        _write_tsv(p, [
            {"status": "unclassified:no_candidate_hits", "n_hits_raw": 3,
             "best_bitscore": 35, "best_aln_len": 100, "best_pident": 99, "read_len": 100},
        ])
        # Default threshold (40.0) flags this as low_bitscore.
        assert hit_filter_reason_breakdown_from_tsv(p)["low_bitscore"] == 1
        # A looser custom threshold (30.0) should NOT flag it -> falls to "other".
        result = hit_filter_reason_breakdown_from_tsv(p, thresholds={"min_bitscore": 30.0})
        assert result["low_bitscore"] == 0
        assert result["other"] == 1

    def test_all_buckets_present_even_when_empty(self, tmp_path):
        p = tmp_path / "a.read_assignments.tsv"
        _write_tsv(p, [{"status": "assigned", "n_hits_raw": 5, "best_bitscore": 999}])
        result = hit_filter_reason_breakdown_from_tsv(p)
        assert set(result) == set(HIT_FILTER_REASON_BUCKETS)
        assert sum(result.values()) == 0


# ──────────────────────────────────────────────────────────────
# read_fate: hit_filter_reason_column_present / _breakdown_from_ledger
# (read-fate ledger plan, Phase 2 -- exact reasons, not the approximation)
# ──────────────────────────────────────────────────────────────

LEDGER_COLUMNS = ["status", "hit_filter_reason"]


def _write_ledger_tsv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=LEDGER_COLUMNS, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in LEDGER_COLUMNS})


class TestHitFilterReasonColumnPresent:
    def test_missing_file_returns_false(self, tmp_path):
        assert hit_filter_reason_column_present(tmp_path / "nope.tsv") is False

    def test_true_when_column_exists(self, tmp_path):
        p = tmp_path / "a.read_assignments.tsv"
        _write_ledger_tsv(p, [{"status": "assigned", "hit_filter_reason": ""}])
        assert hit_filter_reason_column_present(p) is True

    def test_false_for_legacy_tsv_without_column(self, tmp_path):
        p = tmp_path / "a.read_assignments.tsv"
        _write_tsv(p, [{"status": "assigned", "n_hits_raw": 5}])
        assert hit_filter_reason_column_present(p) is False


class TestHitFilterReasonBreakdownFromLedger:
    def test_missing_file_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            hit_filter_reason_breakdown_from_ledger(tmp_path / "nope.tsv")

    def test_maps_exact_reasons_onto_legacy_buckets(self, tmp_path):
        p = tmp_path / "a.read_assignments.tsv"
        _write_ledger_tsv(p, [
            {"status": "unclassified:no_candidate_hits", "hit_filter_reason": "min_bitscore"},
            {"status": "unclassified:no_candidate_hits", "hit_filter_reason": "max_evalue"},
            {"status": "unclassified:no_candidate_hits", "hit_filter_reason": "min_aln_len"},
            {"status": "unclassified:no_candidate_hits", "hit_filter_reason": "min_pident"},
            {"status": "unclassified:no_candidate_hits", "hit_filter_reason": "min_qcov"},
            {"status": "unclassified:no_candidate_hits", "hit_filter_reason": "min_read_len"},
            {"status": "unclassified:no_candidate_hits", "hit_filter_reason": "max_read_len"},
            {"status": "unclassified:no_candidate_hits", "hit_filter_reason": "unknown_taxid"},
        ])
        result = hit_filter_reason_breakdown_from_ledger(p)
        assert result["low_bitscore"] == 1
        assert result["short_alignment"] == 1
        assert result["low_identity"] == 1
        assert result["low_query_coverage"] == 1
        assert result["read_length"] == 2       # min_read_len + max_read_len both map here
        assert result["other"] == 2             # max_evalue + unknown_taxid both map here
        assert result["not_aligned"] == 0        # n_raw==0 is a separate fate, never reaches here
        assert sum(result.values()) == 8

    def test_only_counts_unclassified_no_hits_fate(self, tmp_path):
        p = tmp_path / "a.read_assignments.tsv"
        _write_ledger_tsv(p, [
            {"status": "assigned", "hit_filter_reason": ""},
            {"status": "unclassified:no_candidate_hits", "hit_filter_reason": "min_bitscore"},
        ])
        result = hit_filter_reason_breakdown_from_ledger(p)
        assert sum(result.values()) == 1

    def test_all_buckets_present_even_when_empty(self, tmp_path):
        p = tmp_path / "a.read_assignments.tsv"
        _write_ledger_tsv(p, [{"status": "assigned", "hit_filter_reason": ""}])
        result = hit_filter_reason_breakdown_from_ledger(p)
        assert set(result) == set(HIT_FILTER_REASON_BUCKETS)
        assert sum(result.values()) == 0
