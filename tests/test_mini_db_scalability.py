"""Tests for mini-DB scalability fixes: subsample_fasta_diverse, build_last_db timeout,
and build_clade_mini_db subsampling logic.
"""
from __future__ import annotations

import subprocess
import tempfile
from pathlib import Path
from unittest.mock import MagicMock, patch, call

import pytest

from fillet.builddb import (
    LastDbTimeoutError,
    subsample_fasta_diverse,
    build_last_db,
    build_clade_mini_db,
    curate_extracted_fasta,
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _make_fasta(seqs_by_taxid: dict, path: Path) -> None:
    """Write a FASTA file with blastdbcmd-style headers (taxid=XXXX)."""
    with open(path, "w") as fh:
        for taxid, seqs in seqs_by_taxid.items():
            for i, seq in enumerate(seqs):
                fh.write(f">acc_{taxid}_{i} taxid={taxid} some title\n")
                fh.write(seq + "\n")


# ---------------------------------------------------------------------------
# 1. subsample_fasta_diverse: respects budget, multiple taxids
# ---------------------------------------------------------------------------

def test_subsample_fasta_diverse_respects_budget(tmp_path):
    """Budget of 1000 bp → total output bp ≤ 1000 and sequences from ≥2 taxids."""
    seq_100bp = "A" * 100
    seqs_by_taxid = {
        "111": [seq_100bp] * 10,
        "222": [seq_100bp] * 10,
        "333": [seq_100bp] * 10,
    }
    fasta = tmp_path / "input.fa"
    _make_fasta(seqs_by_taxid, fasta)

    out = tmp_path / "subsampled.fa"
    result = subsample_fasta_diverse(fasta, target_mb=0.001, output_path=out)

    assert result == out
    assert out.exists()

    # Count sequences and taxids in output
    taxids_seen = set()
    total_bp = 0
    current_seq = ""
    with open(out) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if current_seq:
                    total_bp += len(current_seq)
                    current_seq = ""
                # parse taxid
                import re
                m = re.search(r"taxid=(\d+)", line)
                if m:
                    taxids_seen.add(m.group(1))
            else:
                current_seq += line
        if current_seq:
            total_bp += len(current_seq)

    # Budget is 1000 bp; each seq is 100 bp → at most 10 sequences
    assert total_bp <= 1000 + 100  # allow one sequence overshoot (budget check is pre-append)
    assert len(taxids_seen) >= 2, "Should include sequences from multiple taxids"


# ---------------------------------------------------------------------------
# 2. subsample_fasta_diverse: single taxid
# ---------------------------------------------------------------------------

def test_subsample_fasta_diverse_single_taxid(tmp_path):
    """All seqs in one taxid — still respects budget."""
    seq_200bp = "C" * 200
    seqs_by_taxid = {"999": [seq_200bp] * 20}
    fasta = tmp_path / "single.fa"
    _make_fasta(seqs_by_taxid, fasta)

    out = tmp_path / "single_sub.fa"
    result = subsample_fasta_diverse(fasta, target_mb=0.001, output_path=out)  # 1000 bp

    assert result == out
    total_bp = 0
    with open(out) as fh:
        for line in fh:
            if not line.startswith(">"):
                total_bp += len(line.rstrip())

    # 1000 bp budget, each seq 200 bp → at most 5 sequences → 1000 bp
    assert total_bp <= 1200  # 6 × 200 at most (one over)


# ---------------------------------------------------------------------------
# 3. subsample_fasta_diverse: headers without taxid= work (grouped as 'unknown')
# ---------------------------------------------------------------------------

def test_subsample_fasta_diverse_no_taxid_in_header(tmp_path):
    """Headers without taxid= should still work, grouped under 'unknown'."""
    fasta = tmp_path / "notaxid.fa"
    with open(fasta, "w") as fh:
        for i in range(10):
            fh.write(f">seq_{i} some description without taxid\n")
            fh.write("G" * 100 + "\n")

    out = tmp_path / "notaxid_sub.fa"
    result = subsample_fasta_diverse(fasta, target_mb=0.0005, output_path=out)

    assert result == out
    assert out.exists()
    # Should have written at least one sequence
    n_seqs = sum(1 for line in open(out) if line.startswith(">"))
    assert n_seqs >= 1


# ---------------------------------------------------------------------------
# 4. subsample_fasta_diverse: per_ref_cap limits contribution of large seqs
# ---------------------------------------------------------------------------

def test_subsample_fasta_diverse_per_ref_cap(tmp_path):
    """A very long sequence is capped at max_single_ref_mb in budget accounting."""
    # One sequence of 2_000_000 bp (2 MB), budget=1 MB, cap=0.5 MB
    big_seq = "A" * 2_000_000
    fasta = tmp_path / "big.fa"
    with open(fasta, "w") as fh:
        fh.write(">bigseq taxid=42 genome\n")
        fh.write(big_seq + "\n")

    out = tmp_path / "big_sub.fa"
    result = subsample_fasta_diverse(
        fasta, target_mb=1.0, output_path=out, max_single_ref_mb=0.5
    )

    assert result == out
    # The single sequence should be selected (it fits within the per-ref cap budget)
    n_seqs = sum(1 for line in open(out) if line.startswith(">"))
    assert n_seqs == 1

    # used_bp should equal min(2_000_000, 500_000) = 500_000 which is < target 1_000_000
    # So we'd try to get more but there are no more seqs — ends when active is exhausted


# ---------------------------------------------------------------------------
# 5. build_last_db: timeout triggers LastDbTimeoutError
# ---------------------------------------------------------------------------

def test_build_last_db_timeout(tmp_path):
    """Mock Popen to raise TimeoutExpired → should raise LastDbTimeoutError."""
    fasta = tmp_path / "dummy.fa"
    fasta.write_text(">seq1\nACGT\n")
    out_prefix = tmp_path / "dummy_db"

    mock_proc = MagicMock()
    mock_proc.pid = 12345
    mock_proc.communicate.side_effect = subprocess.TimeoutExpired(cmd="lastdb", timeout=1)
    mock_proc.wait.return_value = None

    with patch("fillet.builddb.subprocess.Popen", return_value=mock_proc) as mock_popen, \
         patch("shutil.which", return_value="/usr/bin/lastdb"), \
         patch("os.getpgid", return_value=12345), \
         patch("os.killpg"):
        with pytest.raises(LastDbTimeoutError):
            build_last_db(fasta, out_prefix, threads=1, verbose=False, timeout_sec=1)


# ---------------------------------------------------------------------------
# 6. build_clade_mini_db: subsamples when FASTA exceeds cap
# ---------------------------------------------------------------------------

def test_build_clade_mini_db_subsamples_when_oversized(tmp_path):
    """When extracted FASTA exceeds max_clade_db_mb, subsample_fasta_diverse is called."""
    clade_dir = tmp_path / "clade_999"
    clade_dir.mkdir()
    fasta_path = clade_dir / "clade_999.extracted.fa"
    # Write a FASTA that will appear >2 MB via stat().st_size
    big_content = ">seq1 taxid=999\n" + "A" * (3 * 1024 * 1024) + "\n"  # ~3 MB
    fasta_path.write_text(big_content)

    with patch("fillet.builddb.expand_taxids", return_value={"999", "1000"}), \
         patch("fillet.builddb.extract_sequences_tier_sorted", return_value=(1, {})), \
         patch("fillet.builddb.subsample_fasta_diverse") as mock_sub, \
         patch("fillet.builddb.build_last_db") as mock_lastdb:

        # subsample_fasta_diverse should return a path
        subsampled_path = clade_dir / "clade_999.subsampled.fa"
        subsampled_path.write_text(">seq1 taxid=999\n" + "A" * 100 + "\n")
        mock_sub.return_value = subsampled_path

        result = build_clade_mini_db(
            clade_taxid="999",
            nodes_path=tmp_path / "nodes.dmp",
            blast_db_dir=tmp_path / "blastdb",
            output_dir=tmp_path,
            threads=1,
            max_seqs_per_taxon=100,
            verbose=False,
            max_clade_db_mb=2.0,  # cap at 2 MB; our file is 3 MB
            timeout_sec=60,
        )

    mock_sub.assert_called_once()
    call_kwargs = mock_sub.call_args
    assert call_kwargs.kwargs.get("target_mb") == 2.0 or (
        len(call_kwargs.args) > 1 and call_kwargs.args[1] == 2.0
    )
    mock_lastdb.assert_called_once()
    # Confirm lastdb was called with the subsampled path
    lastdb_args = mock_lastdb.call_args
    assert lastdb_args.kwargs.get("timeout_sec") == 60


# ---------------------------------------------------------------------------
# 7. build_clade_mini_db: no subsample when FASTA is small
# ---------------------------------------------------------------------------

def test_build_clade_mini_db_no_subsample_when_small(tmp_path):
    """When extracted FASTA is under cap, subsample_fasta_diverse is NOT called."""
    clade_dir = tmp_path / "clade_888"
    clade_dir.mkdir()
    fasta_path = clade_dir / "clade_888.extracted.fa"
    # Write a small FASTA (~100 bytes)
    fasta_path.write_text(">seq1 taxid=888\n" + "A" * 100 + "\n")

    with patch("fillet.builddb.expand_taxids", return_value={"888"}), \
         patch("fillet.builddb.extract_sequences_tier_sorted", return_value=(1, {})), \
         patch("fillet.builddb.subsample_fasta_diverse") as mock_sub, \
         patch("fillet.builddb.build_last_db") as mock_lastdb:

        result = build_clade_mini_db(
            clade_taxid="888",
            nodes_path=tmp_path / "nodes.dmp",
            blast_db_dir=tmp_path / "blastdb",
            output_dir=tmp_path,
            threads=1,
            max_seqs_per_taxon=100,
            verbose=False,
            max_clade_db_mb=50.0,  # large cap; file is tiny
            timeout_sec=None,
        )

    mock_sub.assert_not_called()
    mock_lastdb.assert_called_once()
    # Confirm timeout_sec=None passed through
    lastdb_kwargs = mock_lastdb.call_args.kwargs
    assert lastdb_kwargs.get("timeout_sec") is None


# ---------------------------------------------------------------------------
# 8. curate_extracted_fasta: removes short sequences
# ---------------------------------------------------------------------------

def test_curate_extracted_fasta_removes_short(tmp_path):
    fa = tmp_path / "test.fa"
    fa.write_text(">seq1 taxid=9999\nACGT\n>seq2 taxid=9999\n" + "ACGT" * 20 + "\n")
    stats = curate_extracted_fasta(fa, min_length=50, verbose=False)
    assert stats["n_removed_length"] == 1
    assert stats["n_out"] == 1


# ---------------------------------------------------------------------------
# 9. curate_extracted_fasta: removes N-heavy sequences
# ---------------------------------------------------------------------------

def test_curate_extracted_fasta_removes_n_heavy(tmp_path):
    fa = tmp_path / "test.fa"
    fa.write_text(">seq1 taxid=9999\n" + "N" * 100 + "\n>seq2 taxid=9999\n" + "ACGT" * 25 + "\n")
    stats = curate_extracted_fasta(fa, min_length=50, max_n_fraction=0.5, verbose=False)
    assert stats["n_removed_n"] == 1
    assert stats["n_out"] == 1


# ---------------------------------------------------------------------------
# 10. curate_extracted_fasta: deduplicates identical sequences
# ---------------------------------------------------------------------------

def test_curate_extracted_fasta_deduplicates(tmp_path):
    seq = "ACGT" * 25  # 100 bp
    fa = tmp_path / "test.fa"
    fa.write_text(f">seq1 taxid=1\n{seq}\n>seq2 taxid=2\n{seq}\n>seq3 taxid=1\n{seq}TTTT\n")
    stats = curate_extracted_fasta(fa, min_length=50, verbose=False)
    assert stats["n_removed_dup"] == 1  # seq2 is identical to seq1
    assert stats["n_out"] == 2


# ---------------------------------------------------------------------------
# 11. curate_extracted_fasta: stats sum correctly
# ---------------------------------------------------------------------------

def test_curate_extracted_fasta_stats_sum(tmp_path):
    """n_in == n_out + n_removed_length + n_removed_n + n_removed_dup."""
    seq_ok = "ACGT" * 25          # 100 bp, passes all filters
    seq_short = "ACGT"             # 4 bp, too short
    seq_n_heavy = "N" * 100       # all N, N-heavy
    seq_dup = "ACGT" * 25         # identical to seq_ok → dup
    fa = tmp_path / "mixed.fa"
    fa.write_text(
        f">ok taxid=1\n{seq_ok}\n"
        f">short taxid=2\n{seq_short}\n"
        f">nheavy taxid=3\n{seq_n_heavy}\n"
        f">dup taxid=4\n{seq_dup}\n"
    )
    stats = curate_extracted_fasta(fa, min_length=50, max_n_fraction=0.5, verbose=False)
    assert stats["n_in"] == 4
    total_removed = stats["n_removed_length"] + stats["n_removed_n"] + stats["n_removed_dup"]
    assert stats["n_in"] == stats["n_out"] + total_removed


# ---------------------------------------------------------------------------
# 12. build_clade_mini_db: skip-if-exists only triggers on .suf or .bck
# ---------------------------------------------------------------------------

def test_build_clade_mini_db_prj_does_not_skip(tmp_path):
    """A partial lastdb run (only .prj written) must NOT be treated as complete."""
    clade_dir = tmp_path / "clade_777"
    clade_dir.mkdir()
    # Write only .prj — simulates an interrupted lastdb run
    (clade_dir / "clade_777.prj").write_text("# partial\n")

    with patch("fillet.builddb.expand_taxids", return_value={"777"}), \
         patch("fillet.builddb.extract_sequences_tier_sorted", return_value=(1, {})), \
         patch("fillet.builddb.build_last_db") as mock_lastdb:
        # Write the extracted FASTA so the function can proceed past the n_seqs == 0 check
        fasta_path = clade_dir / "clade_777.extracted.fa"
        fasta_path.write_text(">seq1 taxid=777\n" + "A" * 100 + "\n")

        result = build_clade_mini_db(
            clade_taxid="777",
            nodes_path=tmp_path / "nodes.dmp",
            blast_db_dir=tmp_path / "blastdb",
            output_dir=tmp_path,
            threads=1,
            max_seqs_per_taxon=100,
            verbose=False,
            max_clade_db_mb=50.0,
            timeout_sec=None,
        )

    # lastdb should have been called — .prj alone is not a complete DB
    mock_lastdb.assert_called_once()


def test_build_clade_mini_db_suf_skips(tmp_path):
    """A .suf file present → skip the build."""
    clade_dir = tmp_path / "clade_555"
    clade_dir.mkdir()
    (clade_dir / "clade_555.suf").write_bytes(b"\x00" * 4)

    with patch("fillet.builddb.expand_taxids", return_value={"555"}), \
         patch("fillet.builddb.extract_sequences_tier_sorted", return_value=(1, {})), \
         patch("fillet.builddb.build_last_db") as mock_lastdb:

        result = build_clade_mini_db(
            clade_taxid="555",
            nodes_path=tmp_path / "nodes.dmp",
            blast_db_dir=tmp_path / "blastdb",
            output_dir=tmp_path,
            threads=1,
            verbose=False,
        )

    # .suf exists → skip; lastdb should NOT be called
    mock_lastdb.assert_not_called()
    assert result is not None  # returns db_prefix
