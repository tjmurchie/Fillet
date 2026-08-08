"""Tests for the RECONCILIATION MISMATCH section wired into
print_batch_summary() -- surfaces read_fate.reconcile_counts()'s "balances"
invariant loudly at the end of a batch run, instead of leaving it buried in
a per-sample pipeline_summary.json nobody opens (read-fate ledger plan,
Phase 0)."""
from __future__ import annotations

import json

from fillet.batch_display import print_batch_summary


def _write_pipeline_summary(outdir, lib_id, reconciliation):
    d = outdir / "RunData" / lib_id
    d.mkdir(parents=True, exist_ok=True)
    (d / "pipeline_summary.json").write_text(
        json.dumps({"sample_id": lib_id, "reconciliation": reconciliation}),
        encoding="utf-8",
    )


def test_mismatch_printed_when_balances_false(tmp_path, capsys):
    _write_pipeline_summary(tmp_path, "a", {
        "n_after_dedup": 100, "n_assignment_rows": 80, "n_unaligned": 20, "balances": False,
    })
    samples = [{"library_id": "a"}]

    print_batch_summary(outdir=tmp_path, samples=samples, elapsed_sec=1.0, n_ok=1, n_failed=0)
    out = capsys.readouterr().out

    assert "RECONCILIATION MISMATCH" in out
    assert "20" in out
    assert "a (20)" in out


def test_no_mismatch_line_when_balances_true(tmp_path, capsys):
    _write_pipeline_summary(tmp_path, "a", {
        "n_after_dedup": 100, "n_assignment_rows": 100, "n_unaligned": 0, "balances": True,
    })
    samples = [{"library_id": "a"}]

    print_batch_summary(outdir=tmp_path, samples=samples, elapsed_sec=1.0, n_ok=1, n_failed=0)
    out = capsys.readouterr().out

    assert "RECONCILIATION MISMATCH" not in out


def test_missing_pipeline_summary_is_silently_skipped(tmp_path, capsys):
    # No RunData/<lib>/pipeline_summary.json at all (e.g. a pre-Phase-0 run,
    # or the write failed non-fatally) -- must not crash or print a mismatch.
    samples = [{"library_id": "nonexistent"}]
    print_batch_summary(outdir=tmp_path, samples=samples, elapsed_sec=1.0, n_ok=0, n_failed=1)
    out = capsys.readouterr().out
    assert "RECONCILIATION MISMATCH" not in out


def test_multiple_samples_aggregate_total_and_list_each(tmp_path, capsys):
    _write_pipeline_summary(tmp_path, "a", {
        "n_after_dedup": 100, "n_assignment_rows": 90, "n_unaligned": 10, "balances": False,
    })
    _write_pipeline_summary(tmp_path, "b", {
        "n_after_dedup": 50, "n_assignment_rows": 50, "n_unaligned": 0, "balances": True,
    })
    _write_pipeline_summary(tmp_path, "c", {
        "n_after_dedup": 200, "n_assignment_rows": 150, "n_unaligned": 50, "balances": False,
    })
    samples = [{"library_id": "a"}, {"library_id": "b"}, {"library_id": "c"}]

    print_batch_summary(outdir=tmp_path, samples=samples, elapsed_sec=1.0, n_ok=3, n_failed=0)
    out = capsys.readouterr().out

    assert "RECONCILIATION MISMATCH: 60 reads unaccounted across 2 samples" in out
    assert "a (10)" in out
    assert "c (50)" in out
    assert "b (" not in out  # b balances -- must not be listed
