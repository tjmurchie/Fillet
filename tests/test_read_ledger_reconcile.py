"""The read-fate ledger's core invariant (FILLET_READ_FATE_LEDGER_PLAN.md
Part 5): build a synthetic sample spanning every population build_ledger()
combines (dedup-dropped, adapter-dropped, zero-alignment, classified) and
assert every read appears in the ledger EXACTLY ONCE -- no read counted
twice across populations, no read silently missing."""
from __future__ import annotations

import csv

from fillet.read_ledger import build_ledger


ASSIGN_COLUMNS = [
    "read_id", "sample_id", "assigned_taxid", "assigned_name", "assigned_rank",
    "posterior", "entropy", "status", "reason", "n_hits_raw", "n_hits_used",
    "best_hit_taxid", "best_hit_name", "best_bitscore", "best_pident", "best_qcov",
    "read_sequence", "hit_filter_reason", "hit_filter_breakdown",
]


def _write_fasta(path, records):
    with path.open("w", encoding="utf-8") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")


def test_every_read_appears_exactly_once_across_all_populations(tmp_path):
    sample_id = "recon_sample"

    # 60 reads classify successfully (assigned).
    classified_ids = [f"clf_{i}" for i in range(60)]
    # 20 reads pass preprocessing but never align at all (the invisible gap).
    unaligned_ids = [f"unal_{i}" for i in range(20)]
    # 10 reads dropped at dedup.
    dedup_dropped_ids = [f"dedup_{i}" for i in range(10)]
    # 5 reads dropped at the adapter-remnant check.
    adapter_dropped_ids = [f"adap_{i}" for i in range(5)]
    # 5 reads reached alignment but every hit failed filtering.
    no_hit_ids = [f"nohit_{i}" for i in range(5)]

    all_ids = classified_ids + unaligned_ids + dedup_dropped_ids + adapter_dropped_ids + no_hit_ids
    assert len(all_ids) == 100
    assert len(set(all_ids)) == 100  # sanity: no accidental collisions in the fixture itself

    # ── read_assignments.tsv: classified + no-hit reads (65 rows) ──────────
    assignments = tmp_path / f"{sample_id}.read_assignments.tsv"
    with assignments.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=ASSIGN_COLUMNS, delimiter="\t")
        w.writeheader()
        for rid in classified_ids:
            w.writerow({
                "read_id": rid, "sample_id": sample_id, "assigned_taxid": "9606",
                "assigned_name": "Homo sapiens", "assigned_rank": "species",
                "posterior": "0.9", "entropy": "0.1", "status": "assigned", "reason": "",
                "n_hits_raw": "3", "n_hits_used": "3", "best_hit_taxid": "9606",
                "best_hit_name": "Homo sapiens", "best_bitscore": "200", "best_pident": "98",
                "best_qcov": "0.9", "read_sequence": "ACGT", "hit_filter_reason": "",
                "hit_filter_breakdown": "",
            })
        for rid in no_hit_ids:
            w.writerow({
                "read_id": rid, "sample_id": sample_id, "assigned_taxid": "0",
                "assigned_name": "unclassified", "assigned_rank": "no rank",
                "posterior": "0", "entropy": "0", "status": "unclassified:no_candidate_hits",
                "reason": "No hits passed minimal junk filters or mapped to known taxonomy.",
                "n_hits_raw": "2", "n_hits_used": "0", "best_hit_taxid": "", "best_hit_name": "",
                "best_bitscore": "10", "best_pident": "50", "best_qcov": "0.5",
                "read_sequence": "TTTT", "hit_filter_reason": "min_bitscore",
                "hit_filter_breakdown": "min_bitscore:2",
            })

    # ── dedup.fasta: every read that survived preprocessing (85 records) --
    # classified + no_hit + unaligned reads all made it through preprocessing;
    # dedup/adapter-dropped reads did NOT (they're recovered from their own
    # dropped-TSVs instead, never appearing in dedup.fasta).
    dedup_fasta = tmp_path / f"{sample_id}.dedup.fasta"
    # (Records are matched to read_assignments rows by read_id + sequence, so
    # the no-hit reads carry the same sequence their assignment rows do.)
    _write_fasta(dedup_fasta, (
        [(rid, "ACGT") for rid in classified_ids]
        + [(rid, "TTTT") for rid in no_hit_ids]
        + [(rid, "ACGT") for rid in unaligned_ids]
    ))

    # ── dedup_dropped.tsv (10 rows) ────────────────────────────────────────
    dedup_dropped = tmp_path / f"{sample_id}.dedup_dropped.tsv"
    with dedup_dropped.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["read_id", "duplicate_of", "sequence"])
        for rid in dedup_dropped_ids:
            w.writerow([rid, "clf_0", "ACGT"])

    # ── adapter_remnant_dropped.tsv (5 rows) ───────────────────────────────
    adapter_dropped = tmp_path / f"{sample_id}.adapter_remnant_dropped.tsv"
    with adapter_dropped.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["read_id", "sequence", "pattern", "offset", "mismatches"])
        for rid in adapter_dropped_ids:
            w.writerow([rid, "AGATCGGAATTTT", "AGATCGGAA", "0", "0"])

    rows = list(build_ledger(
        sample_id,
        assignments_tsv_path=assignments,
        dedup_fasta_path=dedup_fasta,
        dedup_dropped_tsv_path=dedup_dropped,
        adapter_dropped_tsv_path=adapter_dropped,
    ))

    seen_ids = [r.read_id for r in rows]
    assert len(seen_ids) == 100, f"expected 100 ledger rows, got {len(seen_ids)}"
    assert len(set(seen_ids)) == 100, "every read must appear exactly once"
    assert set(seen_ids) == set(all_ids)

    # Every read's fate_stage/final_fate lands in the population it was
    # constructed to represent -- not just "some row exists somewhere".
    by_id = {r.read_id: r for r in rows}
    for rid in classified_ids:
        assert by_id[rid].final_fate == "assigned"
        assert by_id[rid].fate_stage == "passed"
    for rid in no_hit_ids:
        assert by_id[rid].final_fate == "unclassified_no_hits"
        assert by_id[rid].fate_stage == "hit_filter"
    for rid in unaligned_ids:
        assert by_id[rid].final_fate == "no_alignments"
        assert by_id[rid].fate_stage == "alignment"
    for rid in dedup_dropped_ids:
        assert by_id[rid].final_fate == "dropped_dedup"
        assert by_id[rid].fate_stage == "preprocess_dedup"
    for rid in adapter_dropped_ids:
        assert by_id[rid].final_fate == "dropped_adapter"
        assert by_id[rid].fate_stage == "preprocess_adapter_remnant"


def test_ledger_key_uniqueness_holds_even_across_populations_with_shared_ids(tmp_path):
    """Pathological but real-shaped case: the SAME read_id string appears in
    two different populations (e.g. a naming collision between a dedup-
    dropped read and an unrelated classified read) -- ledger_key must still
    disambiguate via the shared occurrence counter."""
    sample_id = "collide_sample"
    assignments = tmp_path / f"{sample_id}.read_assignments.tsv"
    with assignments.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=ASSIGN_COLUMNS, delimiter="\t")
        w.writeheader()
        w.writerow({
            "read_id": "shared", "sample_id": sample_id, "assigned_taxid": "9606",
            "assigned_name": "Homo sapiens", "assigned_rank": "species", "posterior": "0.9",
            "entropy": "0.1", "status": "assigned", "reason": "", "n_hits_raw": "3",
            "n_hits_used": "3", "best_hit_taxid": "9606", "best_hit_name": "Homo sapiens",
            "best_bitscore": "200", "best_pident": "98", "best_qcov": "0.9",
            "read_sequence": "ACGT", "hit_filter_reason": "", "hit_filter_breakdown": "",
        })
    dedup_dropped = tmp_path / f"{sample_id}.dedup_dropped.tsv"
    with dedup_dropped.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["read_id", "duplicate_of", "sequence"])
        w.writerow(["shared", "other_rep", "TTTT"])

    rows = list(build_ledger(
        sample_id, assignments_tsv_path=assignments, dedup_dropped_tsv_path=dedup_dropped,
    ))
    assert len(rows) == 2
    keys = [r.ledger_key for r in rows]
    assert len(set(keys)) == 2
    assert keys == ["collide_sample::shared::0", "collide_sample::shared::1"]
