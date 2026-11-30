"""Tests for fillet.read_ledger -- Phase 3's retroactive-recovery helper
(reconstruct_preprocess_drops) and Phase 5's ledger builder itself
(LedgerRow, build_ledger, write_ledger, ledger_manifest). See
FILLET_READ_FATE_LEDGER_PLAN.md."""
from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path

import pytest

from fillet.read_ledger import (
    _iter_fasta,
    _iter_dropped_by_coiteration,
    reconstruct_preprocess_drops,
    LEDGER_COMPACT_FIELDS,
    LEDGER_FULL_FIELDS,
    FATE_STAGES,
    DECISION_MAKERS,
    decision_maker_is_valid,
    LedgerRow,
    build_ledger,
    write_ledger,
    ledger_manifest,
    ledger_row_to_dict,
    rebuild_ledger,
)


def _write_fasta(path, records):
    with path.open("w", encoding="utf-8") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")


ASSIGN_COLUMNS = [
    "read_id", "sample_id", "assigned_taxid", "assigned_name", "assigned_rank",
    "posterior", "entropy", "status", "reason", "n_hits_raw", "n_hits_used",
    "best_hit_taxid", "best_hit_name", "best_bitscore", "best_pident", "best_qcov",
    "read_sequence", "hit_filter_reason", "hit_filter_breakdown",
]


def _write_assignments(path, rows):
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=ASSIGN_COLUMNS, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in ASSIGN_COLUMNS})


def _assigned_row(read_id, taxid="9606", name="Homo sapiens", sequence="ACGT", **overrides):
    row = {
        "read_id": read_id, "sample_id": "s1", "assigned_taxid": taxid,
        "assigned_name": name, "assigned_rank": "species", "posterior": "0.9",
        "entropy": "0.1", "status": "assigned", "reason": "", "n_hits_raw": "3",
        "n_hits_used": "3", "best_hit_taxid": taxid, "best_hit_name": name,
        "best_bitscore": "200", "best_pident": "98", "best_qcov": "0.9",
        "read_sequence": sequence, "hit_filter_reason": "", "hit_filter_breakdown": "",
    }
    row.update(overrides)
    return row


def _no_candidate_row(read_id, sequence="TTTT", hit_filter_reason="min_bitscore", **overrides):
    row = {
        "read_id": read_id, "sample_id": "s1", "assigned_taxid": "0",
        "assigned_name": "unclassified", "assigned_rank": "no rank", "posterior": "0",
        "entropy": "0", "status": "unclassified:no_candidate_hits",
        "reason": "No hits passed minimal junk filters or mapped to known taxonomy.",
        "n_hits_raw": "2", "n_hits_used": "0", "best_hit_taxid": "", "best_hit_name": "",
        "best_bitscore": "10", "best_pident": "50", "best_qcov": "0.5",
        "read_sequence": sequence, "hit_filter_reason": hit_filter_reason,
        "hit_filter_breakdown": f"{hit_filter_reason}:2" if hit_filter_reason else "",
    }
    row.update(overrides)
    return row


# ──────────────────────────────────────────────────────────────
# Schema stability
# ──────────────────────────────────────────────────────────────

class TestSchema:
    def test_compact_field_count_and_no_duplicates(self):
        assert len(LEDGER_COMPACT_FIELDS) == len(set(LEDGER_COMPACT_FIELDS))
        assert len(LEDGER_COMPACT_FIELDS) > 50

    def test_full_extends_compact_with_reason_and_evidence(self):
        assert LEDGER_FULL_FIELDS[: len(LEDGER_COMPACT_FIELDS)] == LEDGER_COMPACT_FIELDS
        extra = LEDGER_FULL_FIELDS[len(LEDGER_COMPACT_FIELDS):]
        assert set(extra) == {"reason", "alignment_evidence_json"}

    def test_identity_columns_come_first(self):
        assert LEDGER_COMPACT_FIELDS[:6] == (
            "ledger_key", "sample_id", "read_id", "read_occurrence", "template_id", "mate",
        )

    def test_verdict_columns_follow_identity(self):
        assert LEDGER_COMPACT_FIELDS[6:10] == (
            "final_fate", "fate_stage", "decision_maker", "decision_detail",
        )

    def test_ledger_row_dataclass_has_every_compact_and_full_field(self):
        row_fields = set(LedgerRow.__dataclass_fields__)
        assert set(LEDGER_FULL_FIELDS) <= row_fields

    def test_ledger_row_to_dict_compact_excludes_full_extras(self):
        row = LedgerRow(read_id="r1", reason="verbose trace", alignment_evidence_json="[...]")
        d = ledger_row_to_dict(row, tier="compact")
        assert set(d) == set(LEDGER_COMPACT_FIELDS)
        assert "reason" not in d

    def test_ledger_row_to_dict_full_includes_everything(self):
        row = LedgerRow(read_id="r1", reason="verbose trace")
        d = ledger_row_to_dict(row, tier="full")
        assert set(d) == set(LEDGER_FULL_FIELDS)
        assert d["reason"] == "verbose trace"


class TestClosedVocabularies:
    def test_fate_stages_are_the_documented_eight(self):
        assert set(FATE_STAGES) == {
            "preprocess_trim", "preprocess_adapter_remnant", "preprocess_dedup",
            "alignment", "hit_filter", "relic_lca", "post_filter", "passed",
        }

    def test_every_fate_stage_build_ledger_produces_is_in_the_closed_set(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [
            _assigned_row("r1"),
            _no_candidate_row("r2"),
        ])
        dedup_fasta = tmp_path / "s1.dedup.fasta"
        _write_fasta(dedup_fasta, [("r1", "ACGT"), ("r2", "TTTT"), ("r3", "GGGG")])
        rows = list(build_ledger("s1", assignments_tsv_path=assignments, dedup_fasta_path=dedup_fasta))
        for r in rows:
            assert r.fate_stage in FATE_STAGES, r.fate_stage

    def test_decision_maker_is_valid_accepts_literal_members(self):
        for v in DECISION_MAKERS:
            assert decision_maker_is_valid(v)

    def test_decision_maker_is_valid_accepts_dynamic_hit_filter_form(self):
        assert decision_maker_is_valid("RelicLCAClassifier._hit_passes:min_bitscore")
        assert decision_maker_is_valid("RelicLCAClassifier._hit_passes:unknown_taxid")

    def test_decision_maker_is_valid_accepts_dynamic_post_filter_form(self):
        assert decision_maker_is_valid("summarize_assignments:min_composite_authenticity")

    def test_decision_maker_is_valid_rejects_bare_dynamic_prefix(self):
        # The prefix alone (no actual reason/filter name suffix) is not a
        # real value build_ledger() would ever emit.
        assert not decision_maker_is_valid("RelicLCAClassifier._hit_passes:")
        assert not decision_maker_is_valid("summarize_assignments:")

    def test_decision_maker_is_valid_rejects_garbage(self):
        assert not decision_maker_is_valid("made_up_nonsense")

    def test_every_decision_maker_build_ledger_produces_is_valid(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [
            _assigned_row("r1"),
            _no_candidate_row("r2"),
            {**_assigned_row("r3"), "status": "assigned;em_coherence_lift:unclassified"},
            {**_assigned_row("r4"), "status": "rank_cap:unclassified(phylum)"},
            {**_assigned_row("r5"), "status": "unclassified:lca_too_broad:family"},
        ])
        dedup_fasta = tmp_path / "s1.dedup.fasta"
        _write_fasta(dedup_fasta, [(f"r{i}", "ACGT") for i in range(1, 6)] + [("r6", "GGGG")])
        rows = list(build_ledger("s1", assignments_tsv_path=assignments, dedup_fasta_path=dedup_fasta))
        for r in rows:
            assert decision_maker_is_valid(r.decision_maker), r.decision_maker


# ──────────────────────────────────────────────────────────────
# build_ledger: population 1 (read_assignments.tsv)
# ──────────────────────────────────────────────────────────────

class TestBuildLedgerAssignmentsPopulation:
    def test_assigned_read_maps_to_passed(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_assigned_row("r1")])
        rows = list(build_ledger("s1", assignments_tsv_path=assignments))
        assert len(rows) == 1
        r = rows[0]
        assert r.final_fate == "assigned"
        assert r.fate_stage == "passed"
        assert r.decision_maker == ""
        assert r.assigned_taxid == "9606"
        assert r.sequence == "ACGT"
        assert r.ledger_key == "s1::r1::0"

    def test_no_candidate_hits_maps_to_hit_filter_with_exact_reason(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_no_candidate_row("r2", hit_filter_reason="min_pident")])
        rows = list(build_ledger("s1", assignments_tsv_path=assignments))
        r = rows[0]
        assert r.final_fate == "unclassified_no_hits"
        assert r.fate_stage == "hit_filter"
        assert r.decision_maker == "RelicLCAClassifier._hit_passes:min_pident"
        assert r.hit_filter_reason == "min_pident"

    def test_no_candidate_hits_without_exact_reason_falls_back_generic(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_no_candidate_row("r2", hit_filter_reason="")])
        rows = list(build_ledger("s1", assignments_tsv_path=assignments))
        assert rows[0].decision_maker == "RelicLCAClassifier._hit_passes"

    def test_no_alignment_status_maps_to_alignment_stage(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [
            {**_no_candidate_row("r1", sequence="AAAA"), "status": "unclassified:no_alignment", "n_hits_raw": "0"},
        ])
        rows = list(build_ledger("s1", assignments_tsv_path=assignments))
        r = rows[0]
        assert r.final_fate == "no_alignments"
        assert r.fate_stage == "alignment"
        assert r.decision_maker == "lastal:no_alignment"

    def test_read_occurrence_and_ledger_key_for_duplicate_ids(self, tmp_path):
        """Real data: 86,016 records under only 32,741 distinct IDs (plan
        Part 1.2(e)) -- ledger_key must stay unique even when read_id repeats."""
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [
            _assigned_row("dup", sequence="AAAA"),
            _assigned_row("dup", sequence="CCCC"),
            _assigned_row("dup", sequence="GGGG"),
        ])
        rows = list(build_ledger("s1", assignments_tsv_path=assignments))
        assert [r.read_occurrence for r in rows] == ["0", "1", "2"]
        keys = [r.ledger_key for r in rows]
        assert len(set(keys)) == 3
        assert keys == ["s1::dup::0", "s1::dup::1", "s1::dup::2"]
        assert [r.sequence for r in rows] == ["AAAA", "CCCC", "GGGG"]

    def test_template_id_and_mate_stripped_from_pe_suffix(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_assigned_row("frag/1"), _assigned_row("frag/2")])
        rows = list(build_ledger("s1", assignments_tsv_path=assignments))
        assert rows[0].template_id == "frag" and rows[0].mate == "R1"
        assert rows[1].template_id == "frag" and rows[1].mate == "R2"

    def test_merged_read_template_id_equals_read_id(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_assigned_row("merged_frag")])
        rows = list(build_ledger("s1", assignments_tsv_path=assignments))
        assert rows[0].template_id == "merged_frag"
        assert rows[0].mate == "merged"

    def test_origin_tsv_overrides_inferred_mate(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_assigned_row("singleton_read")])
        origin = tmp_path / "s1.read_origin.tsv"
        origin.write_text("read_id\tmate\nsingleton_read\tsingleton\n", encoding="utf-8")
        rows = list(build_ledger("s1", assignments_tsv_path=assignments, origin_tsv_path=origin))
        assert rows[0].mate == "singleton"

    def test_missing_assignments_path_yields_nothing_from_that_population(self, tmp_path):
        rows = list(build_ledger("s1", assignments_tsv_path=tmp_path / "nope.tsv"))
        assert rows == []

    def test_excluded_by_filter_overrides_fate_and_stage(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_assigned_row("r1", taxid="562")])
        removals = tmp_path / "s1.filter_removals.tsv"
        removals.write_text(
            "sample_id\ttaxid\tfilter_name\ns1\t562\tmin_composite_authenticity\n", encoding="utf-8",
        )
        rows = list(build_ledger("s1", assignments_tsv_path=assignments, filter_removals_path=removals))
        r = rows[0]
        # No taxonomy / final_classifications.tsv supplied: the filtered read
        # is NOT declared lost (it is rolled up to an ancestor in the final
        # output) -- its ancestor just cannot be resolved here.
        # (Rolled-up / true-loss cases: tests/test_read_ledger_fix.py.)
        assert r.final_fate == "assigned_filtered_unresolved"
        assert r.fate_stage == "post_filter"
        assert r.decision_maker == "summarize_assignments:min_composite_authenticity"
        assert r.excluded_by_filter == "min_composite_authenticity"
        assert r.taxon_survived_to_report == "0"

    def test_taxon_survived_to_report_true_when_not_removed(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_assigned_row("r1", taxid="9606")])
        rows = list(build_ledger("s1", assignments_tsv_path=assignments))
        assert rows[0].taxon_survived_to_report == "1"

    def test_taxon_survived_to_report_blank_when_unclassified(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_no_candidate_row("r1")])
        rows = list(build_ledger("s1", assignments_tsv_path=assignments))
        assert rows[0].taxon_survived_to_report == ""

    def test_full_tier_fields_carried_through_regardless_of_write_tier(self, tmp_path):
        """build_ledger() always populates reason/alignment_evidence_json on
        the LedgerRow -- it's write_ledger()'s tier param that decides
        whether they're actually written out."""
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [
            {**_no_candidate_row("r1"), "reason": "verbose tree-walk trace here"},
        ])
        rows = list(build_ledger("s1", assignments_tsv_path=assignments))
        assert rows[0].reason == "verbose tree-walk trace here"


# ──────────────────────────────────────────────────────────────
# build_ledger: population 2 (adapter-remnant drops)
# ──────────────────────────────────────────────────────────────

class TestBuildLedgerAdapterRemnantPopulation:
    def test_adapter_dropped_read_gets_a_row(self, tmp_path):
        dropped = tmp_path / "s1.adapter_remnant_dropped.tsv"
        dropped.write_text(
            "read_id\tsequence\tpattern\toffset\tmismatches\n"
            "r_adap\tACGTAGATCGGAATTTT\tAGATCGGAA\t4\t0\n",
            encoding="utf-8",
        )
        rows = list(build_ledger("s1", adapter_dropped_tsv_path=dropped))
        assert len(rows) == 1
        r = rows[0]
        assert r.final_fate == "dropped_adapter"
        assert r.fate_stage == "preprocess_adapter_remnant"
        assert r.decision_maker == "filter_adapters_fasta"
        assert r.adapter_remnant_pattern == "AGATCGGAA"
        assert r.adapter_remnant_offset == "4"
        assert r.adapter_remnant_mismatches == "0"
        assert "pattern=AGATCGGAA" in r.decision_detail
        assert r.sequence == "ACGTAGATCGGAATTTT"

    def test_missing_file_yields_nothing(self, tmp_path):
        rows = list(build_ledger("s1", adapter_dropped_tsv_path=tmp_path / "nope.tsv"))
        assert rows == []


# ──────────────────────────────────────────────────────────────
# build_ledger: population 3 (dedup drops)
# ──────────────────────────────────────────────────────────────

class TestBuildLedgerDedupDroppedPopulation:
    def test_dedup_dropped_read_gets_a_row_with_representative(self, tmp_path):
        dropped = tmp_path / "s1.dedup_dropped.tsv"
        dropped.write_text(
            "read_id\tduplicate_of\tsequence\n"
            "r2\tr1\tACGT\n",
            encoding="utf-8",
        )
        rows = list(build_ledger("s1", dedup_dropped_tsv_path=dropped))
        r = rows[0]
        assert r.final_fate == "dropped_dedup"
        assert r.fate_stage == "preprocess_dedup"
        assert r.decision_maker == "dedup_fasta"
        assert r.dedup_status == "dropped"
        assert r.dedup_representative_id == "r1"
        assert r.decision_detail == "duplicate_of=r1"

    def test_missing_file_yields_nothing(self, tmp_path):
        rows = list(build_ledger("s1", dedup_dropped_tsv_path=tmp_path / "nope.tsv"))
        assert rows == []


# ──────────────────────────────────────────────────────────────
# build_ledger: population 4 (invisible zero-alignment gap)
# ──────────────────────────────────────────────────────────────

class TestBuildLedgerInvisiblePopulation:
    def test_read_in_dedup_fasta_but_absent_from_assignments_gets_a_row(self, tmp_path):
        """The headline finding this whole plan exists to close: reads
        present in dedup.fasta but with no row anywhere else."""
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_assigned_row("r1")])
        dedup_fasta = tmp_path / "s1.dedup.fasta"
        _write_fasta(dedup_fasta, [("r1", "ACGT"), ("r2", "GGGG"), ("r3", "TTTT")])

        rows = list(build_ledger("s1", assignments_tsv_path=assignments, dedup_fasta_path=dedup_fasta))
        by_id = {r.read_id: r for r in rows}
        assert set(by_id) == {"r1", "r2", "r3"}
        assert by_id["r2"].final_fate == "no_alignments"
        assert by_id["r2"].fate_stage == "alignment"
        assert by_id["r2"].decision_maker == "lastal:no_alignment"
        assert by_id["r2"].sequence == "GGGG"
        assert by_id["r2"].status == "unclassified:no_alignment"
        assert by_id["r2"].n_hits_raw == "0"

    def test_empty_when_emit_unaligned_already_covered_everything(self, tmp_path):
        """When emit_unaligned was used at classification time, every
        preprocessed read already has an assignment row -- population 4
        must then be empty, not double-count."""
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [
            _assigned_row("r1"),
            {**_no_candidate_row("r2", sequence="GGGG"), "status": "unclassified:no_alignment", "n_hits_raw": "0"},
        ])
        dedup_fasta = tmp_path / "s1.dedup.fasta"
        _write_fasta(dedup_fasta, [("r1", "ACGT"), ("r2", "GGGG")])

        rows = list(build_ledger("s1", assignments_tsv_path=assignments, dedup_fasta_path=dedup_fasta))
        assert len(rows) == 2  # not 4 -- no duplicate rows for r1/r2

    def test_missing_dedup_fasta_path_is_a_noop_for_this_population(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_assigned_row("r1")])
        rows = list(build_ledger("s1", assignments_tsv_path=assignments, dedup_fasta_path=tmp_path / "nope.fasta"))
        assert len(rows) == 1  # just r1 from assignments, no crash


# ──────────────────────────────────────────────────────────────
# build_ledger: kraken screening join
# ──────────────────────────────────────────────────────────────

class TestBuildLedgerKrakenJoin:
    def test_kraken_fields_joined_by_read_id(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_assigned_row("r1")])
        kraken = tmp_path / "s1.krakenuniq.per_read.tsv"
        kraken.write_text("C\tr1\t9606\t100\t9606:5\n", encoding="utf-8")

        rows = list(build_ledger(
            "s1", assignments_tsv_path=assignments, kraken_per_read_path=kraken,
        ))
        r = rows[0]
        assert r.kraken_status == "C"
        assert r.kraken_taxid == "9606"
        assert r.kraken_hit_groups == "9606:5"

    def test_kraken_taxid_in_last_db_true_when_in_set(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_assigned_row("r1")])
        kraken = tmp_path / "s1.krakenuniq.per_read.tsv"
        kraken.write_text("C\tr1\t9606\t100\t9606:5\n", encoding="utf-8")

        rows = list(build_ledger(
            "s1", assignments_tsv_path=assignments, kraken_per_read_path=kraken,
            kraken_taxid_in_last_db={"9606"},
        ))
        assert rows[0].kraken_taxid_in_last_db == "1"

    def test_kraken_taxid_in_last_db_false_when_not_in_set(self, tmp_path):
        """The single most valuable screening column (plan §2.4): Kraken
        called this read a taxid, but that taxid never made it into the
        subset LAST DB -- exposing exactly why this read has zero alignments."""
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_assigned_row("r1")])
        kraken = tmp_path / "s1.krakenuniq.per_read.tsv"
        kraken.write_text("C\tr1\t12345\t100\t12345:5\n", encoding="utf-8")

        rows = list(build_ledger(
            "s1", assignments_tsv_path=assignments, kraken_per_read_path=kraken,
            kraken_taxid_in_last_db={"9606"},
        ))
        assert rows[0].kraken_taxid_in_last_db == "0"

    def test_kraken_name_resolved_via_taxonomy_when_given(self, tmp_path):
        class _FakeTaxonomy:
            def name(self, taxid):
                return {"9606": "Homo sapiens"}.get(taxid, "")

        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_assigned_row("r1")])
        kraken = tmp_path / "s1.krakenuniq.per_read.tsv"
        kraken.write_text("C\tr1\t9606\t100\t9606:5\n", encoding="utf-8")

        rows = list(build_ledger(
            "s1", assignments_tsv_path=assignments, kraken_per_read_path=kraken,
            taxonomy=_FakeTaxonomy(),
        ))
        assert rows[0].kraken_name == "Homo sapiens"

    def test_missing_kraken_file_leaves_columns_blank(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_assigned_row("r1")])
        rows = list(build_ledger(
            "s1", assignments_tsv_path=assignments, kraken_per_read_path=tmp_path / "nope.tsv",
        ))
        assert rows[0].kraken_status == ""
        assert rows[0].kraken_taxid == ""

    def test_kraken_join_applies_to_invisible_population_too(self, tmp_path):
        assignments = tmp_path / "s1.read_assignments.tsv"
        _write_assignments(assignments, [_assigned_row("r1")])
        dedup_fasta = tmp_path / "s1.dedup.fasta"
        _write_fasta(dedup_fasta, [("r1", "ACGT"), ("r2", "GGGG")])
        kraken = tmp_path / "s1.krakenuniq.per_read.tsv"
        kraken.write_text("C\tr1\t9606\t100\t9606:5\nC\tr2\t12345\t80\t12345:2\n", encoding="utf-8")

        rows = list(build_ledger(
            "s1", assignments_tsv_path=assignments, dedup_fasta_path=dedup_fasta,
            kraken_per_read_path=kraken, kraken_taxid_in_last_db={"9606"},
        ))
        r2 = next(r for r in rows if r.read_id == "r2")
        assert r2.kraken_taxid == "12345"
        assert r2.kraken_taxid_in_last_db == "0"


# ──────────────────────────────────────────────────────────────
# write_ledger / ledger_manifest
# ──────────────────────────────────────────────────────────────

class TestWriteLedger:
    def _rows(self):
        return [
            LedgerRow(ledger_key="s1::r1::0", sample_id="s1", read_id="r1",
                      final_fate="assigned", sequence="ACGT", reason="trace"),
            LedgerRow(ledger_key="s1::r2::0", sample_id="s1", read_id="r2",
                      final_fate="no_alignments", sequence="TTTT", reason="trace2"),
        ]

    def test_csv_gz_round_trip_compact(self, tmp_path):
        out = tmp_path / "s1.read_ledger.csv.gz"
        stats = write_ledger(self._rows(), out, tier="compact", fmt="csv.gz")
        assert stats["n_rows"] == 2
        with gzip.open(out, "rt", encoding="utf-8") as fh:
            reader = list(csv.DictReader(fh))
        assert len(reader) == 2
        assert set(reader[0]) == set(LEDGER_COMPACT_FIELDS)
        assert "reason" not in reader[0]
        assert reader[0]["read_id"] == "r1"

    def test_full_tier_includes_reason(self, tmp_path):
        out = tmp_path / "s1.read_ledger.full.csv.gz"
        write_ledger(self._rows(), out, tier="full", fmt="csv.gz")
        with gzip.open(out, "rt", encoding="utf-8") as fh:
            reader = list(csv.DictReader(fh))
        assert reader[0]["reason"] == "trace"

    def test_tsv_uncompressed(self, tmp_path):
        out = tmp_path / "s1.read_ledger.tsv"
        write_ledger(self._rows(), out, tier="compact", fmt="tsv")
        content = out.read_text(encoding="utf-8")
        assert "\t" in content.splitlines()[0]
        with out.open(newline="", encoding="utf-8") as fh:
            reader = list(csv.DictReader(fh, delimiter="\t"))
        assert len(reader) == 2

    def test_streaming_generator_input_not_a_list(self, tmp_path):
        """write_ledger() must consume a plain generator, not require a
        pre-materialized list (plan Part 2.3: streaming throughout)."""
        def _gen():
            yield LedgerRow(ledger_key="s1::r1::0", read_id="r1", final_fate="assigned")
        out = tmp_path / "s1.read_ledger.csv.gz"
        stats = write_ledger(_gen(), out, tier="compact", fmt="csv.gz")
        assert stats["n_rows"] == 1

    def test_manifest_has_sha256_and_row_count(self, tmp_path):
        out = tmp_path / "s1.read_ledger.csv.gz"
        stats = write_ledger(self._rows(), out, tier="compact", fmt="csv.gz")
        manifest = ledger_manifest(out, "compact", stats["n_rows"])
        assert manifest["n_rows"] == 2
        assert manifest["tier"] == "compact"
        assert len(manifest["sha256"]) == 64  # hex sha256
        assert manifest["fields"] == list(LEDGER_COMPACT_FIELDS)

    def test_manifest_includes_reconciliation_when_given(self, tmp_path):
        out = tmp_path / "s1.read_ledger.csv.gz"
        write_ledger(self._rows(), out, tier="compact", fmt="csv.gz")
        manifest = ledger_manifest(out, "compact", 2, reconciliation={"balances": True})
        assert manifest["reconciliation"] == {"balances": True}

    def test_manifest_sha256_empty_when_file_missing(self, tmp_path):
        manifest = ledger_manifest(tmp_path / "nope.csv.gz", "compact", 0)
        assert manifest["sha256"] == ""


class TestIterFasta:
    def test_basic_records(self, tmp_path):
        p = tmp_path / "a.fasta"
        _write_fasta(p, [("r1", "ACGT"), ("r2", "TTTT")])
        assert list(_iter_fasta(p)) == [("r1", "ACGT"), ("r2", "TTTT")]

    def test_empty_file(self, tmp_path):
        p = tmp_path / "empty.fasta"
        p.write_text("")
        assert list(_iter_fasta(p)) == []

    def test_multiline_sequence_joined(self, tmp_path):
        p = tmp_path / "a.fasta"
        p.write_text(">r1\nACGT\nACGT\n")
        assert list(_iter_fasta(p)) == [("r1", "ACGTACGT")]


class TestIterDroppedByCoiteration:
    def test_detects_middle_and_end_drops(self, tmp_path):
        parent = tmp_path / "parent.fasta"
        child = tmp_path / "child.fasta"
        _write_fasta(parent, [("r1", "AAAA"), ("r2", "CCCC"), ("r3", "GGGG"), ("r4", "TTTT")])
        _write_fasta(child, [("r1", "AAAA"), ("r3", "GGGG")])  # r2, r4 dropped
        dropped = list(_iter_dropped_by_coiteration(parent, child))
        assert dropped == [("r2", "CCCC"), ("r4", "TTTT")]

    def test_zero_drops_when_child_identical(self, tmp_path):
        parent = tmp_path / "parent.fasta"
        child = tmp_path / "child.fasta"
        records = [("r1", "AAAA"), ("r2", "CCCC")]
        _write_fasta(parent, records)
        _write_fasta(child, records)
        assert list(_iter_dropped_by_coiteration(parent, child)) == []

    def test_all_dropped_when_child_empty(self, tmp_path):
        parent = tmp_path / "parent.fasta"
        child = tmp_path / "child.fasta"
        _write_fasta(parent, [("r1", "AAAA"), ("r2", "CCCC")])
        _write_fasta(child, [])
        assert list(_iter_dropped_by_coiteration(parent, child)) == [("r1", "AAAA"), ("r2", "CCCC")]

    def test_raises_when_child_not_a_subsequence(self, tmp_path):
        parent = tmp_path / "parent.fasta"
        child = tmp_path / "child.fasta"
        _write_fasta(parent, [("r1", "AAAA")])
        _write_fasta(child, [("r1", "AAAA"), ("r_ghost", "GGGG")])
        with pytest.raises(ValueError, match="not an order-preserving subsequence"):
            list(_iter_dropped_by_coiteration(parent, child))


class TestReconstructPreprocessDrops:
    def test_full_chain_both_stages_drop_reads(self, tmp_path):
        _write_fasta(tmp_path / "s1.trimmed.fasta", [
            ("r1", "AAAA"), ("r2", "CCCC"), ("r3", "GGGG"), ("r4", "TTTT"),
        ])
        # r2 dropped at adapter-remnant check
        _write_fasta(tmp_path / "s1.adapter-checked.fasta", [
            ("r1", "AAAA"), ("r3", "GGGG"), ("r4", "TTTT"),
        ])
        # r4 dropped at dedup
        _write_fasta(tmp_path / "s1.dedup.fasta", [
            ("r1", "AAAA"), ("r3", "GGGG"),
        ])

        rows = list(reconstruct_preprocess_drops(tmp_path, "s1"))
        by_id = {r["read_id"]: r for r in rows}
        assert by_id["r2"]["dropped_at"] == "adapter_remnant"
        assert by_id["r2"]["sequence"] == "CCCC"
        assert by_id["r4"]["dropped_at"] == "dedup"
        assert by_id["r4"]["sequence"] == "TTTT"
        assert len(rows) == 2

    def test_n_removed_zero_wrinkle_yields_no_adapter_remnant_drops(self, tmp_path):
        # adapter-checked.fasta identical to trimmed.fasta (n_removed == 0
        # case) -- must not misreport drops at that stage.
        records = [("r1", "AAAA"), ("r2", "CCCC")]
        _write_fasta(tmp_path / "s1.trimmed.fasta", records)
        _write_fasta(tmp_path / "s1.adapter-checked.fasta", records)
        _write_fasta(tmp_path / "s1.dedup.fasta", [("r1", "AAAA")])  # r2 dropped at dedup

        rows = list(reconstruct_preprocess_drops(tmp_path, "s1"))
        assert len(rows) == 1
        assert rows[0]["read_id"] == "r2"
        assert rows[0]["dropped_at"] == "dedup"

    def test_adapter_check_disabled_falls_back_to_root_for_dedup(self, tmp_path):
        # No adapter-checked.fasta at all (adapter_check=False for that run).
        _write_fasta(tmp_path / "s1.trimmed.fasta", [("r1", "AAAA"), ("r2", "CCCC")])
        _write_fasta(tmp_path / "s1.dedup.fasta", [("r1", "AAAA")])

        rows = list(reconstruct_preprocess_drops(tmp_path, "s1"))
        assert len(rows) == 1
        assert rows[0]["read_id"] == "r2"
        assert rows[0]["dropped_at"] == "dedup"

    def test_bam_input_uses_from_bam_fasta_as_root(self, tmp_path):
        # BAM input path has no trimmed.fasta -- from_bam.fasta is the root.
        _write_fasta(tmp_path / "s1.from_bam.fasta", [("r1", "AAAA"), ("r2", "CCCC")])
        _write_fasta(tmp_path / "s1.adapter-checked.fasta", [("r1", "AAAA")])
        _write_fasta(tmp_path / "s1.dedup.fasta", [("r1", "AAAA")])

        rows = list(reconstruct_preprocess_drops(tmp_path, "s1"))
        assert len(rows) == 1
        assert rows[0]["read_id"] == "r2"
        assert rows[0]["dropped_at"] == "adapter_remnant"

    def test_missing_dedup_fasta_raises(self, tmp_path):
        _write_fasta(tmp_path / "s1.trimmed.fasta", [("r1", "AAAA")])
        with pytest.raises(FileNotFoundError, match="dedup.fasta not found"):
            list(reconstruct_preprocess_drops(tmp_path, "s1"))

    def test_missing_root_and_checked_raises(self, tmp_path):
        _write_fasta(tmp_path / "s1.dedup.fasta", [("r1", "AAAA")])
        with pytest.raises(FileNotFoundError, match="neither adapter-checked"):
            list(reconstruct_preprocess_drops(tmp_path, "s1"))

    def test_generator_is_streaming_not_eager(self, tmp_path):
        # Calling the function must not itself raise/read anything until
        # iterated -- confirms it's a real generator, not returning a
        # pre-built list under a misleading Iterator type hint.
        import inspect
        assert inspect.isgeneratorfunction(reconstruct_preprocess_drops)


# ──────────────────────────────────────────────────────────────
# rebuild_ledger (read-fate ledger plan, Phase 6: retroactive rebuild)
# ──────────────────────────────────────────────────────────────

class TestRebuildLedger:
    def _make_run(self, tmp_path, sample_id="s1"):
        prep_dir = tmp_path / "RunData" / sample_id / "preprocessing"
        analyses_dir = tmp_path / "Analyses" / sample_id
        prep_dir.mkdir(parents=True)
        analyses_dir.mkdir(parents=True)
        return prep_dir, analyses_dir

    def _write_assignments(self, path, rows):
        cols = ["read_id", "sample_id", "assigned_taxid", "assigned_name", "status", "read_sequence"]
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            for r in rows:
                w.writerow({c: r.get(c, "") for c in cols})

    def test_recovers_adapter_and_dedup_drops_plus_invisible_population(self, tmp_path):
        prep_dir, analyses_dir = self._make_run(tmp_path)
        _write_fasta(prep_dir / "s1.trimmed.fasta", [
            ("r1", "AAAA"), ("r2", "CCCC"), ("r3", "GGGG"), ("r4", "AAAA"), ("r5", "TTTT"),
        ])
        _write_fasta(prep_dir / "s1.adapter-checked.fasta", [
            ("r1", "AAAA"), ("r3", "GGGG"), ("r4", "AAAA"), ("r5", "TTTT"),
        ])
        _write_fasta(prep_dir / "s1.dedup.fasta", [("r1", "AAAA"), ("r3", "GGGG"), ("r5", "TTTT")])
        self._write_assignments(analyses_dir / "s1.read_assignments.tsv", [
            {"read_id": "r1", "sample_id": "s1", "assigned_taxid": "9606",
             "assigned_name": "Homo sapiens", "status": "assigned", "read_sequence": "AAAA"},
        ])

        manifest = rebuild_ledger(tmp_path, "s1", tier="compact", fmt="csv.gz")

        assert manifest["rebuilt_retroactively"] is True
        assert manifest["recovered_adapter_remnant_drops"] == 1
        assert manifest["recovered_dedup_drops"] == 1
        assert manifest["n_rows"] == 5

        ledger_path = Path(manifest["ledger_path"])
        assert ledger_path.exists()
        with gzip.open(ledger_path, "rt", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        by_id = {r["read_id"]: r for r in rows}
        assert by_id["r1"]["final_fate"] == "assigned"
        assert by_id["r2"]["final_fate"] == "dropped_adapter"
        assert by_id["r4"]["final_fate"] == "dropped_dedup"
        assert by_id["r3"]["final_fate"] == "no_alignments"
        assert by_id["r5"]["final_fate"] == "no_alignments"
        assert set(by_id) == {"r1", "r2", "r3", "r4", "r5"}

    def test_manifest_written_to_disk(self, tmp_path):
        prep_dir, analyses_dir = self._make_run(tmp_path)
        _write_fasta(prep_dir / "s1.trimmed.fasta", [("r1", "AAAA")])
        _write_fasta(prep_dir / "s1.dedup.fasta", [("r1", "AAAA")])
        self._write_assignments(analyses_dir / "s1.read_assignments.tsv", [
            {"read_id": "r1", "sample_id": "s1", "assigned_taxid": "9606",
             "assigned_name": "Homo sapiens", "status": "assigned", "read_sequence": "AAAA"},
        ])
        manifest = rebuild_ledger(tmp_path, "s1")
        manifest_path = Path(manifest["manifest_path"])
        assert manifest_path.exists()
        on_disk = json.loads(manifest_path.read_text(encoding="utf-8"))
        assert on_disk["rebuilt_retroactively"] is True

    def test_no_preprocessing_intermediates_still_closes_zero_alignment_gap(self, tmp_path):
        """Even with NOTHING recoverable from preprocessing (e.g. intermediates
        already cleaned up), assignments + dedup.fasta alone still close the
        (larger) zero-alignment gap via build_ledger()'s Population 4."""
        prep_dir, analyses_dir = self._make_run(tmp_path)
        _write_fasta(prep_dir / "s1.dedup.fasta", [("r1", "AAAA"), ("r2", "CCCC")])
        self._write_assignments(analyses_dir / "s1.read_assignments.tsv", [
            {"read_id": "r1", "sample_id": "s1", "assigned_taxid": "9606",
             "assigned_name": "Homo sapiens", "status": "assigned", "read_sequence": "AAAA"},
        ])
        manifest = rebuild_ledger(tmp_path, "s1")
        assert manifest["n_rows"] == 2
        assert manifest["recovered_adapter_remnant_drops"] == 0
        assert manifest["recovered_dedup_drops"] == 0

    def test_missing_dedup_fasta_entirely_still_returns_manifest_from_assignments_only(self, tmp_path):
        prep_dir, analyses_dir = self._make_run(tmp_path)
        self._write_assignments(analyses_dir / "s1.read_assignments.tsv", [
            {"read_id": "r1", "sample_id": "s1", "assigned_taxid": "9606",
             "assigned_name": "Homo sapiens", "status": "assigned", "read_sequence": "AAAA"},
        ])
        manifest = rebuild_ledger(tmp_path, "s1")
        assert manifest["n_rows"] == 1
        assert manifest["recovered_adapter_remnant_drops"] == 0

    def test_falls_back_to_flat_pre_migration_assignments_layout(self, tmp_path):
        """Older runs kept read_assignments.tsv flat at the outdir root
        instead of under Analyses/<sample>/ -- must still be found."""
        prep_dir, analyses_dir = self._make_run(tmp_path)
        _write_fasta(prep_dir / "s1.dedup.fasta", [("r1", "AAAA")])
        self._write_assignments(tmp_path / "s1.read_assignments.tsv", [
            {"read_id": "r1", "sample_id": "s1", "assigned_taxid": "9606",
             "assigned_name": "Homo sapiens", "status": "assigned", "read_sequence": "AAAA"},
        ])
        manifest = rebuild_ledger(tmp_path, "s1")
        assert manifest["n_rows"] == 1

    def test_full_tier_supported(self, tmp_path):
        prep_dir, analyses_dir = self._make_run(tmp_path)
        _write_fasta(prep_dir / "s1.dedup.fasta", [("r1", "AAAA")])
        self._write_assignments(analyses_dir / "s1.read_assignments.tsv", [
            {"read_id": "r1", "sample_id": "s1", "assigned_taxid": "9606",
             "assigned_name": "Homo sapiens", "status": "assigned", "read_sequence": "AAAA"},
        ])
        manifest = rebuild_ledger(tmp_path, "s1", tier="full")
        assert manifest["tier"] == "full"
        with gzip.open(manifest["ledger_path"], "rt", encoding="utf-8") as fh:
            header = fh.readline()
        assert "alignment_evidence_json" in header

    def test_prefers_real_dedup_dropped_file_over_reconstruction(self, tmp_path):
        """A run that had track_read_fate=True but simply never requested a
        ledger already has the real, richer dedup_dropped.tsv (with
        duplicate_of) -- must be used directly, not reconstructed (which
        can only ever recover read_id + sequence, duplicate_of blank)."""
        prep_dir, analyses_dir = self._make_run(tmp_path)
        _write_fasta(prep_dir / "s1.trimmed.fasta", [("r1", "AAAA"), ("r2", "AAAA")])
        _write_fasta(prep_dir / "s1.dedup.fasta", [("r1", "AAAA")])
        (prep_dir / "s1.dedup_dropped.tsv").write_text(
            "read_id\tduplicate_of\tsequence\nr2\tr1\tAAAA\n", encoding="utf-8",
        )
        self._write_assignments(analyses_dir / "s1.read_assignments.tsv", [
            {"read_id": "r1", "sample_id": "s1", "assigned_taxid": "9606",
             "assigned_name": "Homo sapiens", "status": "assigned", "read_sequence": "AAAA"},
        ])
        manifest = rebuild_ledger(tmp_path, "s1")
        assert manifest["used_real_dedup_dropped_file"] is True
        assert manifest["recovered_dedup_drops"] == 0  # not reconstructed -- real file used instead
        with gzip.open(manifest["ledger_path"], "rt", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        r2 = next(r for r in rows if r["read_id"] == "r2")
        assert r2["dedup_representative_id"] == "r1"  # only the real file carries this

    def test_picks_up_real_origin_and_kraken_files_when_present(self, tmp_path):
        prep_dir, analyses_dir = self._make_run(tmp_path)
        screen_dir = tmp_path / "RunData" / "s1" / "screening"
        screen_dir.mkdir(parents=True)
        _write_fasta(prep_dir / "s1.dedup.fasta", [("r1", "AAAA")])
        (prep_dir / "s1.read_origin.tsv").write_text("read_id\tmate\nr1\tsingleton\n", encoding="utf-8")
        (screen_dir / "s1.krakenuniq.per_read.tsv.gz").write_bytes(
            gzip.compress(b"C\tr1\t9606\t100\t9606:5\n")
        )
        self._write_assignments(analyses_dir / "s1.read_assignments.tsv", [
            {"read_id": "r1", "sample_id": "s1", "assigned_taxid": "9606",
             "assigned_name": "Homo sapiens", "status": "assigned", "read_sequence": "AAAA"},
        ])
        manifest = rebuild_ledger(tmp_path, "s1")
        with gzip.open(manifest["ledger_path"], "rt", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert rows[0]["mate"] == "singleton"
        assert rows[0]["kraken_taxid"] == "9606"
