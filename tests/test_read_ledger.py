"""Tests for fillet.read_ledger -- currently just the Phase 3 retroactive-
recovery helper (reconstruct_preprocess_drops); the ledger builder itself
lands in a later phase (see FILLET_READ_FATE_LEDGER_PLAN.md)."""
from __future__ import annotations

import pytest

from fillet.read_ledger import (
    _iter_fasta,
    _iter_dropped_by_coiteration,
    reconstruct_preprocess_drops,
)


def _write_fasta(path, records):
    with path.open("w", encoding="utf-8") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")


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
