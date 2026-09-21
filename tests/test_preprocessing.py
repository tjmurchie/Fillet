"""Tests for fillet.preprocessing — pure Python functions (no subprocess calls)."""
from __future__ import annotations

import gzip
import io
import textwrap
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

import fillet.preprocessing as pp
from fillet.preprocessing import (
    _hamming_contains,
    _hamming_find,
    dedup_fasta,
    fastq_to_fasta,
    filter_adapters_fasta,
    find_preprocessor,
    _find_samtools,
    bam_to_fasta,
    run_fastp,
    run_adapterremoval,
    preprocess_reads,
)

# ── helpers ───────────────────────────────────────────────────────────────────

def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")


def write_fastq(path: Path, records: list[tuple[str, str]]) -> None:
    """Write a minimal FASTQ file (quality = all 'I')."""
    with path.open("w") as fh:
        for name, seq in records:
            fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    name = seq = ""
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name:
                records.append((name, seq))
            name = line[1:]
            seq = ""
        else:
            seq += line
    if name:
        records.append((name, seq))
    return records


# ── _hamming_contains ────────────────────────────────────────────────────────

class TestHammingContains:
    def test_exact_match(self):
        assert _hamming_contains("AAACCCAGATCGGAAGGG", "AGATCGGAA", 0)

    def test_no_match(self):
        assert not _hamming_contains("AAACCCGGGTTTCCCGGG", "AGATCGGAA", 0)

    def test_one_mismatch_allowed(self):
        # Change one char in the pattern
        assert _hamming_contains("AAACCCBGATCGGAAGGG", "AGATCGGAA", 1)

    def test_one_mismatch_not_allowed(self):
        assert not _hamming_contains("AAACCCBGATCGGAAGGG", "AGATCGGAA", 0)

    def test_pattern_at_start(self):
        assert _hamming_contains("AGATCGGAAXXX", "AGATCGGAA", 0)

    def test_pattern_at_end(self):
        assert _hamming_contains("XXXAGATCGGAA", "AGATCGGAA", 0)

    def test_pattern_longer_than_seq(self):
        assert not _hamming_contains("AGAT", "AGATCGGAA", 0)

    def test_empty_seq(self):
        assert not _hamming_contains("", "AGATCGGAA", 0)


class TestHammingFind:
    """_hamming_contains is now `_hamming_find(...) is not None` -- these
    tests cover the (offset, mismatches) detail _hamming_contains discards,
    used by filter_adapters_fasta's dropped_path TSV (read-fate ledger plan
    Part 3, Gap C4)."""

    def test_exact_match_returns_offset_and_zero_mismatches(self):
        assert _hamming_find("AAAAGATCGGAAGGG", "AGATCGGAA", 0) == (3, 0)

    def test_no_match_returns_none(self):
        assert _hamming_find("AAACCCGGGTTTCCCGGG", "AGATCGGAA", 0) is None

    def test_one_mismatch_reports_offset_and_count(self):
        # "BGATCGGAA" at offset 3, 1 mismatch (B vs A)
        assert _hamming_find("AAABGATCGGAAGGG", "AGATCGGAA", 1) == (3, 1)

    def test_finds_first_matching_position(self):
        # Two possible match positions -- must return the first (leftmost).
        seq = "AGATCGGAAXXXAGATCGGAA"
        assert _hamming_find(seq, "AGATCGGAA", 0) == (0, 0)

    def test_pattern_longer_than_seq_returns_none(self):
        assert _hamming_find("AGAT", "AGATCGGAA", 0) is None

    def test_hamming_contains_agrees_with_hamming_find(self):
        cases = [
            ("AAACCCAGATCGGAAGGG", "AGATCGGAA", 0),
            ("AAACCCGGGTTTCCCGGG", "AGATCGGAA", 0),
            ("AAACCCBGATCGGAAGGG", "AGATCGGAA", 1),
            ("AAACCCBGATCGGAAGGG", "AGATCGGAA", 0),
        ]
        for seq, pattern, max_mm in cases:
            assert _hamming_contains(seq, pattern, max_mm) == (_hamming_find(seq, pattern, max_mm) is not None)


# ── fastq_to_fasta ───────────────────────────────────────────────────────────

class TestFastqToFasta:
    def test_basic_conversion(self, tmp_path):
        fq = tmp_path / "reads.fastq"
        fa = tmp_path / "reads.fasta"
        write_fastq(fq, [("read1", "ACGTACGT"), ("read2", "TTTTTTTT")])
        n = fastq_to_fasta(fq, fa, min_length=1)
        records = read_fasta(fa)
        assert n == 2
        assert records[0] == ("read1", "ACGTACGT")
        assert records[1] == ("read2", "TTTTTTTT")

    def test_min_length_filter(self, tmp_path):
        fq = tmp_path / "reads.fastq"
        fa = tmp_path / "reads.fasta"
        write_fastq(fq, [
            ("short", "ACGT"),        # len 4 — filtered
            ("ok", "ACGTACGTACGTACGTACGTACGTACGT"),  # len 28 — kept
        ])
        n = fastq_to_fasta(fq, fa, min_length=24)
        records = read_fasta(fa)
        assert n == 1
        assert records[0][0] == "ok"

    def test_header_trimmed_at_space(self, tmp_path):
        fq = tmp_path / "reads.fastq"
        fa = tmp_path / "reads.fasta"
        write_fastq(fq, [("read1 extra info", "ACGTACGT")])
        fastq_to_fasta(fq, fa, min_length=1)
        records = read_fasta(fa)
        assert records[0][0] == "read1"   # space-split, first token only

    def test_empty_input(self, tmp_path):
        fq = tmp_path / "empty.fastq"
        fa = tmp_path / "out.fasta"
        fq.write_text("")
        n = fastq_to_fasta(fq, fa, min_length=1)
        assert n == 0
        assert fa.read_text() == ""

    def test_all_filtered(self, tmp_path):
        fq = tmp_path / "reads.fastq"
        fa = tmp_path / "reads.fasta"
        write_fastq(fq, [("r1", "AC"), ("r2", "TT")])
        n = fastq_to_fasta(fq, fa, min_length=100)
        assert n == 0

    def test_output_dir_created(self, tmp_path):
        fq = tmp_path / "reads.fastq"
        write_fastq(fq, [("r1", "ACGT")])
        fa = tmp_path / "subdir" / "out.fasta"
        fastq_to_fasta(fq, fa, min_length=1)
        assert fa.exists()

    def test_gzipped_input(self, tmp_path):
        fq_gz = tmp_path / "reads.fastq.gz"
        fa = tmp_path / "reads.fasta"
        content = "@read1\nACGTACGT\n+\nIIIIIIII\n"
        with gzip.open(fq_gz, "wt") as fh:
            fh.write(content)
        n = fastq_to_fasta(fq_gz, fa, min_length=1)
        assert n == 1
        records = read_fasta(fa)
        assert records[0] == ("read1", "ACGTACGT")

    def test_mate_suffix_appended_to_name(self, tmp_path):
        fq = tmp_path / "reads.fastq"
        fa = tmp_path / "reads.fasta"
        write_fastq(fq, [("read1", "ACGTACGT")])
        fastq_to_fasta(fq, fa, min_length=1, mate_suffix="/1")
        records = read_fasta(fa)
        assert records[0][0] == "read1/1"

    def test_mate_suffix_not_duplicated_if_already_present(self, tmp_path):
        fq = tmp_path / "reads.fastq"
        fa = tmp_path / "reads.fasta"
        write_fastq(fq, [("read1/2", "ACGTACGT")])
        fastq_to_fasta(fq, fa, min_length=1, mate_suffix="/2")
        records = read_fasta(fa)
        assert records[0][0] == "read1/2"  # not "read1/2/2"

    def test_origin_path_records_mate_for_each_written_read(self, tmp_path):
        """read-fate ledger plan Part 3, Gap C3: written inline in the same
        pass as the FASTA (not a re-read), so the manifest is exactly the
        set of reads this call actually wrote (post length-filtering)."""
        fq = tmp_path / "reads.fastq"
        fa = tmp_path / "reads.fasta"
        origin = tmp_path / "origin.tsv"
        write_fastq(fq, [
            ("kept1", "ACGTACGTACGTACGTACGTACGTACGT"),  # len 28
            ("tooshort", "ACGT"),                          # len 4 -- filtered, must not appear
        ])
        n = fastq_to_fasta(fq, fa, min_length=24, origin_path=origin, origin_mate="merged")
        assert n == 1
        rows = origin.read_text().splitlines()
        assert rows == ["kept1\tmerged"]

    def test_origin_path_accumulates_across_multiple_calls(self, tmp_path):
        """preprocess_reads() calls fastq_to_fasta() once per source file
        (merged, R1, R2, singleton) against the SAME origin_path -- must
        accumulate (append), never truncate on a later call."""
        fq1 = tmp_path / "a.fastq"
        fq2 = tmp_path / "b.fastq"
        fa = tmp_path / "reads.fasta"
        origin = tmp_path / "origin.tsv"
        write_fastq(fq1, [("m1", "ACGTACGT")])
        write_fastq(fq2, [("u1", "TTTTGGGG")])
        fastq_to_fasta(fq1, fa, min_length=1, origin_path=origin, origin_mate="merged")
        fastq_to_fasta(fq2, fa, min_length=1, append=True, origin_path=origin, origin_mate="R1")
        rows = origin.read_text().splitlines()
        assert rows == ["m1\tmerged", "u1\tR1"]

    def test_no_origin_file_when_none(self, tmp_path):
        fq = tmp_path / "reads.fastq"
        fa = tmp_path / "reads.fasta"
        write_fastq(fq, [("r1", "ACGTACGT")])
        fastq_to_fasta(fq, fa, min_length=1, origin_path=None)
        extras = [p.name for p in tmp_path.iterdir() if p.name not in ("reads.fastq", "reads.fasta")]
        assert extras == []

    def test_no_mate_suffix_by_default(self, tmp_path):
        fq = tmp_path / "reads.fastq"
        fa = tmp_path / "reads.fasta"
        write_fastq(fq, [("read1", "ACGTACGT")])
        fastq_to_fasta(fq, fa, min_length=1)
        records = read_fasta(fa)
        assert records[0][0] == "read1"

    def test_mate_suffix_disambiguates_real_illumina_style_unmerged_pair(self, tmp_path):
        """Audit finding (preprocessing.py, 2026-07-08): a real Illumina/
        bcl2fastq2 header has NO whitespace-free mate marker -- it's
        `@<id> <mate>:N:0:<index>` (space before the descriptor), which this
        function's own whitespace-split name parsing drops entirely. Without
        mate_suffix, R1 and R2 of the same unmerged pair write the IDENTICAL
        name into a shared FASTA and get silently grouped as one read by
        io.py:group_hits_by_read downstream."""
        r1_fq = tmp_path / "r1.fastq"
        r2_fq = tmp_path / "r2.fastq"
        write_fastq(r1_fq, [("SRR000:1:1:1:1 1:N:0:INDEX", "ACGTACGT")])
        write_fastq(r2_fq, [("SRR000:1:1:1:1 2:N:0:INDEX", "TTTTAAAA")])

        fa = tmp_path / "shared.fasta"
        fastq_to_fasta(r1_fq, fa, min_length=1, mate_suffix="/1")
        fastq_to_fasta(r2_fq, fa, min_length=1, append=True, mate_suffix="/2")

        records = read_fasta(fa)
        names = [r[0] for r in records]
        assert names == ["SRR000:1:1:1:1/1", "SRR000:1:1:1:1/2"]
        assert len(set(names)) == 2, "R1 and R2 must not collide on the same read_id"


# ── filter_adapters_fasta ────────────────────────────────────────────────────

_ADAPTER_SEQ = "AGATCGGAA"          # TruSeq R1 9-mer
_ADAPTER_RC   = "TTCCGATCT"          # RC of _ADAPTER_SEQ

class TestFilterAdaptersFasta:
    def test_clean_reads_pass_through(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        write_fasta(inp, [
            ("read1", "ACGTACGTACGTACGTACGT"),
            ("read2", "TTTTGGGGCCCCAAAACCCC"),
        ])
        n_in, n_removed = filter_adapters_fasta(inp, out)
        assert n_in == 2
        assert n_removed == 0
        assert len(read_fasta(out)) == 2

    def test_adapter_read_removed(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        adapter_read = "ACGTACGT" + _ADAPTER_SEQ + "TTTTT"
        write_fasta(inp, [
            ("clean", "ACGTACGTACGTACGTACGT"),
            ("contaminated", adapter_read),
        ])
        n_in, n_removed = filter_adapters_fasta(inp, out)
        assert n_in == 2
        assert n_removed == 1
        records = read_fasta(out)
        assert len(records) == 1
        assert records[0][0] == "clean"

    def test_rc_adapter_removed(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        rc_read = "GCGCGCGC" + _ADAPTER_RC + "AAAA"
        write_fasta(inp, [("rc_contaminated", rc_read)])
        n_in, n_removed = filter_adapters_fasta(inp, out)
        assert n_removed == 1

    def test_one_mismatch_still_removed(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        # Change one char in the adapter sequence
        near_adapter = "ACGT" + "BGATCGGAA" + "TTTTT"   # 1 mm
        write_fasta(inp, [("near", near_adapter)])
        n_in, n_removed = filter_adapters_fasta(inp, out, max_mismatches=1)
        assert n_removed == 1

    def test_two_mismatches_not_removed_by_default(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        # 2 mismatches — should pass through at max_mismatches=1
        two_mm = "ACGT" + "BGATCGBAA" + "TTTTT"
        write_fasta(inp, [("two_mm", two_mm)])
        n_in, n_removed = filter_adapters_fasta(inp, out, max_mismatches=1)
        assert n_removed == 0

    def test_all_contaminated(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        write_fasta(inp, [
            ("r1", "ACGT" + _ADAPTER_SEQ + "TTTT"),
            ("r2", "GGGG" + _ADAPTER_SEQ + "CCCC"),
        ])
        n_in, n_removed = filter_adapters_fasta(inp, out)
        assert n_in == 2
        assert n_removed == 2
        assert read_fasta(out) == []

    def test_empty_fasta(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        inp.write_text("")
        n_in, n_removed = filter_adapters_fasta(inp, out)
        assert n_in == 0
        assert n_removed == 0


class TestFilterAdaptersFastaDroppedPath:
    """dropped_path TSV (read-fate ledger plan Part 3, Gap C4) -- records
    which pattern matched, at what offset, with how many mismatches, instead
    of the dropped read's ID and sequence being unconditionally discarded."""

    def test_dropped_tsv_has_header_and_pattern_offset_mismatches(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        dropped = tmp_path / "dropped.tsv"
        adapter_read = "ACGTACGT" + _ADAPTER_SEQ + "TTTTT"
        write_fasta(inp, [("clean", "ACGTACGTACGTACGTACGT"), ("contaminated", adapter_read)])
        n_in, n_removed = filter_adapters_fasta(inp, out, dropped_path=dropped)
        assert n_removed == 1
        lines = dropped.read_text().splitlines()
        assert lines[0] == "read_id\tsequence\tpattern\toffset\tmismatches"
        cols = lines[1].split("\t")
        assert cols[0] == "contaminated"
        assert cols[1] == adapter_read
        assert cols[2] == "AGATCGGAA"
        assert cols[3] == "8"    # offset where the adapter starts
        assert cols[4] == "0"    # exact match

    def test_rc_adapter_reports_correct_pattern(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        dropped = tmp_path / "dropped.tsv"
        rc_read = "GCGCGCGC" + _ADAPTER_RC + "AAAA"
        write_fasta(inp, [("rc_contaminated", rc_read)])
        filter_adapters_fasta(inp, out, dropped_path=dropped)
        cols = dropped.read_text().splitlines()[1].split("\t")
        assert cols[2] == "TTCCGATCT"

    def test_no_dropped_file_when_none(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        write_fasta(inp, [("clean", "ACGTACGTACGTACGTACGT")])
        filter_adapters_fasta(inp, out, dropped_path=None)
        extras = [p.name for p in tmp_path.iterdir() if p.name not in ("in.fasta", "out.fasta")]
        assert extras == []

    def test_header_only_when_nothing_dropped(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        dropped = tmp_path / "dropped.tsv"
        write_fasta(inp, [("clean", "ACGTACGTACGTACGTACGT")])
        filter_adapters_fasta(inp, out, dropped_path=dropped)
        assert dropped.read_text().splitlines() == ["read_id\tsequence\tpattern\toffset\tmismatches"]


# ── dedup_fasta ──────────────────────────────────────────────────────────────

class TestDedupFasta:
    def test_unique_reads_unchanged(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        write_fasta(inp, [("r1", "ACGT"), ("r2", "TTTT")])
        n_in, n_unique = dedup_fasta(inp, out)
        assert n_in == 2
        assert n_unique == 2
        assert len(read_fasta(out)) == 2

    def test_duplicate_removed(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        write_fasta(inp, [
            ("r1", "ACGT"),
            ("r2", "ACGT"),   # exact duplicate
            ("r3", "TTTT"),
        ])
        n_in, n_unique = dedup_fasta(inp, out)
        assert n_in == 3
        assert n_unique == 2
        records = read_fasta(out)
        seqs = [s for _, s in records]
        assert "ACGT" in seqs
        assert "TTTT" in seqs

    def test_case_insensitive_dedup(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        write_fasta(inp, [
            ("r1", "acgt"),
            ("r2", "ACGT"),   # same sequence, different case
        ])
        n_in, n_unique = dedup_fasta(inp, out)
        assert n_unique == 1

    def test_first_occurrence_kept(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        write_fasta(inp, [
            ("first", "ACGT"),
            ("second", "ACGT"),
        ])
        dedup_fasta(inp, out)
        records = read_fasta(out)
        assert records[0][0] == "first"

    def test_all_duplicates(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        write_fasta(inp, [("r1", "AAAA"), ("r2", "AAAA"), ("r3", "AAAA")])
        n_in, n_unique = dedup_fasta(inp, out)
        assert n_in == 3
        assert n_unique == 1

    def test_empty_input(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        inp.write_text("")
        n_in, n_unique = dedup_fasta(inp, out)
        assert n_in == 0
        assert n_unique == 0

    def test_large_unique_set(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        bases = "ACGT"
        records = [(f"r{i}", bases[i % 4] * 20 + str(i).zfill(4))
                   for i in range(200)]
        write_fasta(inp, records)
        n_in, n_unique = dedup_fasta(inp, out)
        assert n_in == 200
        assert n_unique == 200

    def test_output_same_dir(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        write_fasta(inp, [("r1", "ACGT")])
        dedup_fasta(inp, out)
        assert out.exists()

    def test_multi_line_fasta(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        # Multi-line FASTA sequence (80-char wrapping)
        inp.write_text(">r1\nACGT\nACGT\n>r2\nTTTT\n")
        n_in, n_unique = dedup_fasta(inp, out)
        assert n_in == 2
        records = read_fasta(out)
        seqs = {name: seq for name, seq in records}
        assert seqs["r1"] == "ACGTACGT"
        assert seqs["r2"] == "TTTT"


# ── find_preprocessor ─────────────────────────────────────────────────────────

class TestFindPreprocessor:
    def test_found_in_path(self):
        """Lines 44-54: shutil.which returns binary path."""
        with patch("fillet.preprocessing.shutil.which", return_value="/usr/bin/fastp"):
            path, name = find_preprocessor()
        assert path == "/usr/bin/fastp"
        assert name == "fastp"

    def test_specific_preference(self):
        """Line 50: preference != 'auto' uses only that tool."""
        with patch("fillet.preprocessing.shutil.which", return_value="/usr/bin/AdapterRemoval"):
            path, name = find_preprocessor(preference="AdapterRemoval")
        assert name == "AdapterRemoval"

    def test_fallback_to_conda_base(self, tmp_path):
        """Lines 55-58: shutil.which fails, finds binary in conda base."""
        miniforge = tmp_path / "miniforge3" / "bin"
        miniforge.mkdir(parents=True)
        fastp_bin = miniforge / "fastp"
        fastp_bin.touch()
        with patch("fillet.preprocessing.shutil.which", return_value=None):
            with patch("fillet.preprocessing.Path.home", return_value=tmp_path):
                path, name = find_preprocessor()
        assert name == "fastp"
        assert "fastp" in path

    def test_not_found_raises(self):
        """Lines 59-63: nothing found → RuntimeError."""
        with patch("fillet.preprocessing.shutil.which", return_value=None):
            with patch("pathlib.Path.exists", return_value=False):
                with pytest.raises(RuntimeError, match="No read preprocessor"):
                    find_preprocessor()


# ── _find_samtools ────────────────────────────────────────────────────────────

class TestFindSamtools:
    def test_found_in_path(self):
        """Lines 67-69: samtools in PATH."""
        with patch("fillet.preprocessing.shutil.which", return_value="/usr/bin/samtools"):
            result = _find_samtools()
        assert result == "/usr/bin/samtools"

    def test_found_in_miniforge(self, tmp_path):
        """Lines 70-73: samtools in miniforge3/bin."""
        miniforge = tmp_path / "miniforge3" / "bin"
        miniforge.mkdir(parents=True)
        st_bin = miniforge / "samtools"
        st_bin.touch()
        with patch("fillet.preprocessing.shutil.which", return_value=None):
            with patch("fillet.preprocessing.Path.home", return_value=tmp_path):
                result = _find_samtools()
        assert "samtools" in result

    def test_not_found_raises(self):
        """Line 74: not found → RuntimeError."""
        with patch("fillet.preprocessing.shutil.which", return_value=None):
            with patch("pathlib.Path.exists", return_value=False):
                with pytest.raises(RuntimeError, match="samtools not found"):
                    _find_samtools()


# ── bam_to_fasta ──────────────────────────────────────────────────────────────

class TestBamToFasta:
    def _make_fake_proc(self, sam_lines):
        """Return a mock Popen-like object yielding bytes lines."""
        proc = MagicMock()
        raw_lines = [line if isinstance(line, bytes) else line.encode() for line in sam_lines]
        proc.stdout.__iter__ = MagicMock(return_value=iter(raw_lines))
        proc.returncode = 0
        proc.wait.return_value = 0
        return proc

    def test_basic_extraction(self, tmp_path):
        """Lines 93-121: reads are extracted above min_length."""
        sam_line = b"\t".join([
            b"read1", b"0", b"chr1", b"1", b"255", b"30M", b"*", b"0", b"0",
            b"ACGTACGTACGTACGTACGTACGTACGTAC",
        ] + [b"*"] * 5) + b"\n"
        proc = self._make_fake_proc([sam_line])
        with patch("fillet.preprocessing._find_samtools", return_value="/usr/bin/samtools"):
            with patch("fillet.preprocessing.subprocess.Popen", return_value=proc):
                n = bam_to_fasta(tmp_path / "test.bam", tmp_path / "out.fasta", min_length=24)
        assert n == 1
        assert (tmp_path / "out.fasta").read_text().startswith(">read1")

    def test_short_reads_skipped(self, tmp_path):
        """Lines 115-116: reads shorter than min_length are excluded."""
        sam_line = b"\t".join([
            b"read1", b"0", b"chr1", b"1", b"255", b"10M", b"*", b"0", b"0",
            b"ACGTACGTAC",  # 10 bp < min_length=24
        ] + [b"*"] * 5) + b"\n"
        proc = self._make_fake_proc([sam_line])
        with patch("fillet.preprocessing._find_samtools", return_value="/usr/bin/samtools"):
            with patch("fillet.preprocessing.subprocess.Popen", return_value=proc):
                n = bam_to_fasta(tmp_path / "test.bam", tmp_path / "out.fasta", min_length=24)
        assert n == 0

    def test_short_fields_skipped(self, tmp_path):
        """Lines 111-112: SAM line with < 10 fields is skipped."""
        sam_line = b"read1\t0\tchrom\n"
        proc = self._make_fake_proc([sam_line])
        with patch("fillet.preprocessing._find_samtools", return_value="/usr/bin/samtools"):
            with patch("fillet.preprocessing.subprocess.Popen", return_value=proc):
                n = bam_to_fasta(tmp_path / "test.bam", tmp_path / "out.fasta")
        assert n == 0

    def test_nonzero_returncode_raises(self, tmp_path):
        """Lines 119-120: non-zero returncode raises RuntimeError."""
        proc = self._make_fake_proc([])
        proc.returncode = 1
        with patch("fillet.preprocessing._find_samtools", return_value="/usr/bin/samtools"):
            with patch("fillet.preprocessing.subprocess.Popen", return_value=proc):
                with pytest.raises(RuntimeError, match="samtools view failed"):
                    bam_to_fasta(tmp_path / "test.bam", tmp_path / "out.fasta")

    def test_mapped_only_flag(self, tmp_path):
        """Lines 100-101: mapped_only adds -F 4 flag."""
        proc = self._make_fake_proc([])
        with patch("fillet.preprocessing._find_samtools", return_value="/usr/bin/samtools"):
            with patch("fillet.preprocessing.subprocess.Popen", return_value=proc) as mock_popen:
                bam_to_fasta(tmp_path / "test.bam", tmp_path / "out.fasta", mapped_only=True)
        cmd = mock_popen.call_args[0][0]
        assert "-F" in cmd and "4" in cmd

    def test_unmapped_only_flag(self, tmp_path):
        """Lines 102: unmapped_only adds -f 4 flag."""
        proc = self._make_fake_proc([])
        with patch("fillet.preprocessing._find_samtools", return_value="/usr/bin/samtools"):
            with patch("fillet.preprocessing.subprocess.Popen", return_value=proc) as mock_popen:
                bam_to_fasta(tmp_path / "test.bam", tmp_path / "out.fasta", unmapped_only=True)
        cmd = mock_popen.call_args[0][0]
        assert "-f" in cmd and "4" in cmd


# ── run_fastp ─────────────────────────────────────────────────────────────────

class TestRunFastp:
    def test_single_end(self, tmp_path):
        """Lines 279-327: run_fastp SE mode writes correct command."""
        with patch("fillet.preprocessing.subprocess.check_call") as mock_cc:
            merged, ur1, ur2 = run_fastp(
                r1=tmp_path / "r1.fastq.gz",
                r2=None,
                outdir=tmp_path / "out",
                prefix="samp",
            )
        assert ur1 is None and ur2 is None
        cmd = mock_cc.call_args[0][0]
        assert "fastp" in cmd[0]
        assert "--out1" in cmd
        assert "--failed_out" not in cmd   # SE default: omitted entirely, unchanged behavior

    def test_paired_end(self, tmp_path):
        """Lines 296-307: run_fastp PE mode includes merge and out1/out2."""
        with patch("fillet.preprocessing.subprocess.check_call") as mock_cc:
            merged, ur1, ur2 = run_fastp(
                r1=tmp_path / "r1.fastq.gz",
                r2=tmp_path / "r2.fastq.gz",
                outdir=tmp_path / "out",
                prefix="samp",
            )
        cmd = mock_cc.call_args[0][0]
        assert "--merge" in cmd
        assert "--out1" in cmd
        assert "--out2" in cmd
        assert ur1 is not None and ur2 is not None
        # PE default: --failed_out /dev/null, unchanged from before failed_out existed.
        assert cmd[cmd.index("--failed_out") + 1] == "/dev/null"

    def test_paired_end_with_failed_out_uses_real_path(self, tmp_path):
        """read-fate ledger plan Part 3, Gap C1: a real failed_out path
        replaces the /dev/null default, recovering fastp-internal drops."""
        failed = tmp_path / "s.fastp_failed.fastq.gz"
        with patch("fillet.preprocessing.subprocess.check_call") as mock_cc:
            run_fastp(
                r1=tmp_path / "r1.fastq.gz", r2=tmp_path / "r2.fastq.gz",
                outdir=tmp_path / "out", prefix="samp", failed_out=failed,
            )
        cmd = mock_cc.call_args[0][0]
        assert cmd[cmd.index("--failed_out") + 1] == str(failed)

    def test_single_end_with_failed_out_adds_flag(self, tmp_path):
        """SE branch previously never passed --failed_out at all -- a real
        path must now add it (Gap C1 explicitly requires BOTH branches)."""
        failed = tmp_path / "s.fastp_failed.fastq.gz"
        with patch("fillet.preprocessing.subprocess.check_call") as mock_cc:
            run_fastp(
                r1=tmp_path / "r1.fastq.gz", r2=None,
                outdir=tmp_path / "out", prefix="samp", failed_out=failed,
            )
        cmd = mock_cc.call_args[0][0]
        assert "--failed_out" in cmd
        assert cmd[cmd.index("--failed_out") + 1] == str(failed)

    def test_with_dedup(self, tmp_path):
        """Line 313: dedup=True adds --dedup flag."""
        with patch("fillet.preprocessing.subprocess.check_call") as mock_cc:
            run_fastp(tmp_path / "r1.fq", None, tmp_path / "out", "s", dedup=True)
        cmd = mock_cc.call_args[0][0]
        assert "--dedup" in cmd

    def test_with_poly_g(self, tmp_path):
        """Lines 315-317: poly_g_trim=True adds trim_poly_g flags."""
        with patch("fillet.preprocessing.subprocess.check_call") as mock_cc:
            run_fastp(tmp_path / "r1.fq", None, tmp_path / "out", "s", poly_g_trim=True)
        cmd = mock_cc.call_args[0][0]
        assert "--trim_poly_g" in cmd

    def test_with_log(self, tmp_path):
        """Lines 319-323: log_path writes log entry."""
        log = tmp_path / "fastp.log"
        with patch("fillet.preprocessing.subprocess.check_call"):
            run_fastp(tmp_path / "r1.fq", None, tmp_path / "out", "s", log_path=log)
        assert log.exists()
        assert "fastp" in log.read_text()

    # ── dataset-onramps plan: skip_adapter_trim / skip_merge ────────────────

    def test_skip_adapter_trim_pe_uses_disable_flag(self, tmp_path):
        with patch("fillet.preprocessing.subprocess.check_call") as mock_cc:
            merged, ur1, ur2 = run_fastp(
                r1=tmp_path / "r1.fastq.gz", r2=tmp_path / "r2.fastq.gz",
                outdir=tmp_path / "out", prefix="samp", skip_adapter_trim=True,
            )
        cmd = mock_cc.call_args[0][0]
        assert "--disable_adapter_trimming" in cmd
        assert "--adapter_sequence" not in cmd
        assert "--adapter_sequence_r2" not in cmd
        assert merged is not None   # merge still happens (skip_merge not set)

    def test_skip_adapter_trim_se_uses_disable_flag(self, tmp_path):
        with patch("fillet.preprocessing.subprocess.check_call") as mock_cc:
            run_fastp(
                r1=tmp_path / "r1.fastq.gz", r2=None,
                outdir=tmp_path / "out", prefix="samp", skip_adapter_trim=True,
            )
        cmd = mock_cc.call_args[0][0]
        assert "--disable_adapter_trimming" in cmd
        assert "--adapter_sequence" not in cmd

    def test_no_skip_flags_keeps_adapter_sequence(self, tmp_path):
        """Backward-compat: default (skip_adapter_trim=False) unchanged."""
        with patch("fillet.preprocessing.subprocess.check_call") as mock_cc:
            run_fastp(tmp_path / "r1.fastq.gz", None, tmp_path / "out", "samp")
        cmd = mock_cc.call_args[0][0]
        assert "--adapter_sequence" in cmd
        assert "--disable_adapter_trimming" not in cmd

    def test_skip_merge_pe_omits_merge_args_and_returns_none(self, tmp_path):
        with patch("fillet.preprocessing.subprocess.check_call") as mock_cc:
            merged, ur1, ur2 = run_fastp(
                r1=tmp_path / "r1.fastq.gz", r2=tmp_path / "r2.fastq.gz",
                outdir=tmp_path / "out", prefix="samp", skip_merge=True,
            )
        cmd = mock_cc.call_args[0][0]
        assert "--merge" not in cmd
        assert "--merged_out" not in cmd
        assert merged is None
        assert ur1 is not None and ur2 is not None
        assert "--out1" in cmd and "--out2" in cmd

    def test_skip_adapter_trim_and_skip_merge_combined(self, tmp_path):
        with patch("fillet.preprocessing.subprocess.check_call") as mock_cc:
            merged, ur1, ur2 = run_fastp(
                r1=tmp_path / "r1.fastq.gz", r2=tmp_path / "r2.fastq.gz",
                outdir=tmp_path / "out", prefix="samp",
                skip_adapter_trim=True, skip_merge=True,
            )
        cmd = mock_cc.call_args[0][0]
        assert "--disable_adapter_trimming" in cmd
        assert "--merge" not in cmd
        assert merged is None


# ── run_adapterremoval ────────────────────────────────────────────────────────

class TestRunAdapterRemoval:
    def test_single_end(self, tmp_path):
        """Lines 348-392: run_adapterremoval SE mode."""
        with patch("fillet.preprocessing.subprocess.check_call"):
            merged, p1, p2 = run_adapterremoval(
                r1=tmp_path / "r1.fq",
                r2=None,
                outdir=tmp_path / "out",
                prefix="samp",
            )
        assert p1 is None and p2 is None
        assert "truncated" in str(merged)

    def test_paired_end_merges_collapsed(self, tmp_path):
        """Lines 377-390: PE mode concatenates collapsed+truncated into merged."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        # Write fake collapsed gz files that AR2 would produce
        for suffix in [".collapsed.gz", ".collapsed.truncated.gz"]:
            with gzip.open(outdir / f"samp{suffix}", "wb") as f:
                f.write(b"@r1\nACGT\n+\nIIII\n")
        with patch("fillet.preprocessing.subprocess.check_call"):
            merged, p1, p2 = run_adapterremoval(
                r1=tmp_path / "r1.fq",
                r2=tmp_path / "r2.fq",
                outdir=outdir,
                prefix="samp",
            )
        assert merged.exists()
        assert "merged" in str(merged)

    def test_with_log(self, tmp_path):
        """Lines 369-373: log_path writes log entry."""
        log = tmp_path / "ar.log"
        outdir = tmp_path / "out"
        outdir.mkdir()
        with patch("fillet.preprocessing.subprocess.check_call"):
            run_adapterremoval(tmp_path / "r1.fq", None, outdir, "s", log_path=log)
        assert log.exists()
        assert "AdapterRemoval" in log.read_text()

    # ── dataset-onramps plan: skip_adapter_trim / skip_merge ────────────────

    def test_skip_adapter_trim_omits_adapter_args(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()
        with patch("fillet.preprocessing.subprocess.check_call") as mock_cc:
            run_adapterremoval(
                r1=tmp_path / "r1.fq", r2=tmp_path / "r2.fq",
                outdir=outdir, prefix="samp", skip_adapter_trim=True,
            )
        cmd = mock_cc.call_args[0][0]
        assert "--adapter1" not in cmd
        assert "--adapter2" not in cmd

    def test_no_skip_flags_keeps_adapter_args(self, tmp_path):
        """Backward-compat: default (skip_adapter_trim=False) unchanged."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        with patch("fillet.preprocessing.subprocess.check_call") as mock_cc:
            run_adapterremoval(tmp_path / "r1.fq", None, outdir, "samp")
        cmd = mock_cc.call_args[0][0]
        assert "--adapter1" in cmd

    def test_skip_merge_omits_collapse_and_returns_none_merged(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()
        with patch("fillet.preprocessing.subprocess.check_call") as mock_cc:
            merged, p1, p2 = run_adapterremoval(
                r1=tmp_path / "r1.fq", r2=tmp_path / "r2.fq",
                outdir=outdir, prefix="samp", skip_merge=True,
            )
        cmd = mock_cc.call_args[0][0]
        assert "--collapse" not in cmd
        assert merged is None

    def test_skip_merge_se_has_no_effect(self, tmp_path):
        """--collapse never applies to SE anyway; skip_merge must not break SE."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        with patch("fillet.preprocessing.subprocess.check_call"):
            merged, p1, p2 = run_adapterremoval(
                r1=tmp_path / "r1.fq", r2=None,
                outdir=outdir, prefix="samp", skip_merge=True,
            )
        assert p1 is None and p2 is None
        assert "truncated" in str(merged)


# ── preprocess_reads ──────────────────────────────────────────────────────────

class TestPreprocessReads:
    def _make_fastq_gz(self, path: Path, records: list[tuple[str, str]]) -> None:
        with gzip.open(path, "wt", encoding="utf-8") as f:
            for name, seq in records:
                f.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")

    def test_no_input_raises(self, tmp_path):
        """Line 474: no r1/r2/bam raises ValueError."""
        with pytest.raises(ValueError, match="r1/r2.*bam"):
            preprocess_reads(tmp_path, "s")

    def test_bam_path(self, tmp_path):
        """Lines 430-436: BAM input path."""
        raw = tmp_path / "raw.fasta"
        raw.write_text(">r1\n" + "A" * 30 + "\n")
        with patch("fillet.preprocessing.bam_to_fasta", return_value=1) as mock_bam:
            with patch("fillet.preprocessing.filter_adapters_fasta",
                       return_value=(1, 0)) as mock_check:
                with patch("fillet.preprocessing.dedup_fasta",
                           side_effect=lambda inp, out, dropped_path=None, dropped_tsv_path=None: (1, 1) or shutil.copy(str(inp), str(out))):
                    # Create expected intermediate files
                    (tmp_path / "s.from_bam.fasta").write_text(">r1\n" + "A" * 30 + "\n")
                    (tmp_path / "s.adapter-checked.fasta").write_text(">r1\n" + "A" * 30 + "\n")
                    (tmp_path / "s.dedup.fasta").write_text(">r1\n" + "A" * 30 + "\n")
                    fasta, stats = preprocess_reads(
                        tmp_path, "s", bam=tmp_path / "test.bam",
                    )
        assert stats["raw_reads"] == 1
        assert stats["after_trim"] == 1

    def test_fastq_fastp_path(self, tmp_path):
        """Lines 438-471: FASTQ → fastp → FASTA pipeline."""
        outdir = tmp_path / "out"
        outdir.mkdir()

        # Write a tiny merged FASTQ.gz that fastq_to_fasta can parse
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("r1", "A" * 30)])

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=False, adapter_check=False,
                )
        assert stats["after_trim"] == 1

    def test_adapter_check_no_removal(self, tmp_path):
        """Lines 477-482: adapter_check=True with no adapters found → work_fasta unchanged."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("r1", "A" * 30)])

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=False, adapter_check=True,
                )
        assert stats.get("after_adapter_check") == 1

    def test_no_dedup(self, tmp_path):
        """Lines 492-493: dedup=False skips deduplication."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("r1", "A" * 30)])

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=False, adapter_check=False,
                )
        # dedup=False: final fasta is the trimmed fasta, not a .dedup.fasta
        assert fasta.name == "s.trimmed.fasta"

    def test_adapterremoval_path(self, tmp_path):
        """Lines 450-455: FASTQ → AdapterRemoval pipeline."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("r1", "A" * 30)])

        def fake_ar(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/AdapterRemoval", "AdapterRemoval")):
            with patch("fillet.preprocessing.run_adapterremoval", side_effect=fake_ar):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=False, adapter_check=False,
                )
        assert stats["after_trim"] == 1

    def test_unmerged_reads_appended(self, tmp_path):
        """Lines 464-470: unmerged FASTQ files are appended to trimmed FASTA."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        unmerged_r1 = outdir / "s.unmerged_r1.fastq.gz"
        self._make_fastq_gz(merged_fq, [("m1", "A" * 30)])
        self._make_fastq_gz(unmerged_r1, [("u1", "T" * 30)])

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, unmerged_r1, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=False, adapter_check=False,
                )
        # 1 merged + 1 unmerged = 2 reads
        assert stats["after_trim"] == 2
        assert stats.get("unmerged_reads") == 1

    def test_unmerged_r1_and_r2_do_not_collide_on_real_illumina_headers(self, tmp_path):
        """Audit finding (preprocessing.py, 2026-07-08): both unmerged mates
        of the SAME pair get appended into one shared FASTA. A real Illumina/
        bcl2fastq2 header (`@<id> <mate>:N:0:<index>`, mate number after a
        SPACE) has no whitespace-free part distinguishing R1 from R2 --
        fastq_to_fasta's name parsing takes only the first whitespace token,
        so without a mate suffix R1 and R2 write the IDENTICAL name into the
        shared FASTA, and io.py:group_hits_by_read (which groups purely by
        read_id equality) would silently merge their alignment hits into one
        read, conflating two reads' evidence into a single LCA call."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        unmerged_r1 = outdir / "s.unmerged_r1.fastq.gz"
        unmerged_r2 = outdir / "s.unmerged_r2.fastq.gz"
        self._make_fastq_gz(merged_fq, [])
        # Same pair ID, real Illumina-style mate descriptor after a space --
        # the exact header shape that collides without the mate_suffix fix.
        self._make_fastq_gz(unmerged_r1, [("PAIR1 1:N:0:INDEX", "A" * 30)])
        self._make_fastq_gz(unmerged_r2, [("PAIR1 2:N:0:INDEX", "T" * 30)])

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, unmerged_r1, unmerged_r2

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=False, adapter_check=False,
                )
        records = read_fasta(fasta)
        names = [r[0] for r in records]
        assert len(names) == 2
        assert len(set(names)) == 2, (
            f"R1 and R2 of the same unmerged pair must not collide on read_id: {names}"
        )
        assert names == ["PAIR1/1", "PAIR1/2"]

    def test_adapter_check_with_removal(self, tmp_path):
        """Line 482: when adapters are removed, work_fasta switches to checked file."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        # Write a read with adapter sequence AGATCGGAA
        self._make_fastq_gz(merged_fq, [("r_adap", "AGATCGGAAGAGCACACGT" + "A" * 20)])

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=False, adapter_check=True,
                )
        # The adapter read is removed
        assert stats["after_adapter_check"] == 0
        # work_fasta became adapter-checked file
        assert fasta.name == "s.adapter-checked.fasta"

    def test_ar2_singleton_reads_appended_not_lost(self, tmp_path):
        """Real independent bug found while building the read-fate ledger
        (read-fate ledger plan Part 3, Gap C2): AdapterRemoval2's singleton
        output (one mate discarded, the other survived intact) was never
        read by Fillet at all -- those reads vanished silently. Fixed
        unconditionally (not gated behind track_read_fate, since this is a
        correctness fix for real read loss, not new tracking)."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("m1", "A" * 30)])
        singleton_fq = outdir / "s.singleton.truncated.gz"
        self._make_fastq_gz(singleton_fq, [("singleton1", "G" * 30)])

        def fake_ar(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/AdapterRemoval", "AdapterRemoval")):
            with patch("fillet.preprocessing.run_adapterremoval", side_effect=fake_ar):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq", r2=tmp_path / "r2.fq",
                    dedup=False, adapter_check=False,
                )
        records = read_fasta(fasta)
        names = {name for name, _ in records}
        assert "singleton1" in names, "AR2 singleton read must not be silently lost"
        assert stats["after_trim"] == 2
        assert stats.get("singleton_reads") == 1

    def test_ar2_no_singleton_file_is_a_noop(self, tmp_path):
        """Most runs have no singletons at all -- must not error or fabricate
        a stats key when the file doesn't exist."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("m1", "A" * 30)])

        def fake_ar(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/AdapterRemoval", "AdapterRemoval")):
            with patch("fillet.preprocessing.run_adapterremoval", side_effect=fake_ar):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq", r2=tmp_path / "r2.fq",
                    dedup=False, adapter_check=False,
                )
        assert "singleton_reads" not in stats
        assert stats["after_trim"] == 1

    def test_ar2_discarded_path_recorded_when_present(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("m1", "A" * 30)])
        discarded = outdir / "s.discarded.gz"
        with gzip.open(discarded, "wt") as f:
            f.write("@discarded1\nAAAA\n+\nIIII\n")

        def fake_ar(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/AdapterRemoval", "AdapterRemoval")):
            with patch("fillet.preprocessing.run_adapterremoval", side_effect=fake_ar):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq", r2=tmp_path / "r2.fq",
                    dedup=False, adapter_check=False,
                )
        assert stats.get("ar2_discarded_path") == str(discarded)
        # Discarded reads are correctly-excluded reads, never appended to output.
        assert "discarded1" not in {name for name, _ in read_fasta(fasta)}


# ── preprocess_reads: skip_adapter_trim/skip_merge/skip_dedup (dataset-onramps
#    plan, Track B) ────────────────────────────────────────────────────────

class TestPreprocessReadsSkipFlags:
    def _make_fastq_gz(self, path: Path, records: list[tuple[str, str]]) -> None:
        with gzip.open(path, "wt", encoding="utf-8") as f:
            for name, seq in records:
                f.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")

    def test_skip_adapter_trim_alone_threads_into_fastp(self, tmp_path):
        """skip_adapter_trim=True (skip_merge left default False) still calls
        fastp normally (merge still happens) but with skip_adapter_trim=True
        passed through."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("r1", "A" * 30)])
        captured = {}

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            captured.update(kwargs)
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp) as mock_fastp:
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq", r2=tmp_path / "r2.fq",
                    dedup=False, adapter_check=False, skip_adapter_trim=True,
                )
        mock_fastp.assert_called_once()
        assert captured["skip_adapter_trim"] is True
        assert captured["skip_merge"] is False
        assert stats.get("adapter_trim_skipped") is True
        assert "merge_skipped" not in stats

    def test_skip_merge_alone_threads_into_fastp_and_labels_stats(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()
        unmerged_r1 = outdir / "s.unmerged_r1.fastq.gz"
        unmerged_r2 = outdir / "s.unmerged_r2.fastq.gz"
        self._make_fastq_gz(unmerged_r1, [("u1", "A" * 30)])
        self._make_fastq_gz(unmerged_r2, [("u2", "T" * 30)])
        captured = {}

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            captured.update(kwargs)
            return None, unmerged_r1, unmerged_r2   # skip_merge -> no merged bucket

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp) as mock_fastp:
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq", r2=tmp_path / "r2.fq",
                    dedup=False, adapter_check=False, skip_merge=True,
                )
        mock_fastp.assert_called_once()
        assert captured["skip_merge"] is True
        assert captured["skip_adapter_trim"] is False
        assert stats.get("merge_skipped") is True
        assert "adapter_trim_skipped" not in stats
        assert stats["merged_reads"] == 0
        assert stats["after_trim"] == 2
        # trimmed_fasta must exist and hold both unmerged reads (mate-suffixed)
        names = {n for n, _ in read_fasta(fasta)}
        assert names == {"u1/1", "u2/2"}

    def test_both_flags_true_short_circuits_pe(self, tmp_path):
        """The optimization: skip_adapter_trim AND skip_merge both True for a
        FASTQ (PE) sample must bypass find_preprocessor/run_fastp/
        run_adapterremoval entirely -- straight fastq_to_fasta, same
        treatment the BAM path already gets."""
        outdir = tmp_path / "out"
        r1 = tmp_path / "r1.fastq.gz"
        r2 = tmp_path / "r2.fastq.gz"
        self._make_fastq_gz(r1, [("PAIR1 1:N:0:X", "A" * 30)])
        self._make_fastq_gz(r2, [("PAIR1 2:N:0:X", "T" * 30)])

        with patch("fillet.preprocessing.find_preprocessor") as mock_find:
            with patch("fillet.preprocessing.run_fastp") as mock_fastp:
                with patch("fillet.preprocessing.run_adapterremoval") as mock_ar:
                    fasta, stats = preprocess_reads(
                        outdir, "s", r1=r1, r2=r2,
                        dedup=False, adapter_check=False,
                        skip_adapter_trim=True, skip_merge=True,
                    )
        mock_find.assert_not_called()
        mock_fastp.assert_not_called()
        mock_ar.assert_not_called()
        assert stats["adapter_trim_skipped"] is True
        assert stats["merge_skipped"] is True
        assert stats["after_trim"] == 2
        names = {n for n, _ in read_fasta(fasta)}
        assert names == {"PAIR1/1", "PAIR1/2"}

    def test_both_flags_true_short_circuits_single_end(self, tmp_path):
        outdir = tmp_path / "out"
        r1 = tmp_path / "r1.fastq.gz"
        self._make_fastq_gz(r1, [("se1", "A" * 30)])

        with patch("fillet.preprocessing.run_fastp") as mock_fastp:
            with patch("fillet.preprocessing.run_adapterremoval") as mock_ar:
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=r1,
                    dedup=False, adapter_check=False,
                    skip_adapter_trim=True, skip_merge=True,
                )
        mock_fastp.assert_not_called()
        mock_ar.assert_not_called()
        assert stats["merged_reads"] == 1
        assert "unmerged_reads" not in stats
        assert stats["after_trim"] == 1

    def test_skip_dedup_true_dedup_fasta_not_called(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("r1", "A" * 30), ("r2", "A" * 30)])

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                with patch("fillet.preprocessing.dedup_fasta") as mock_dedup:
                    fasta, stats = preprocess_reads(
                        outdir, "s", r1=tmp_path / "r1.fq",
                        dedup=True, adapter_check=False, skip_dedup=True,
                    )
        mock_dedup.assert_not_called()
        assert stats.get("dedup_skipped") is True
        assert fasta.name == "s.trimmed.fasta"   # not deduped -- final == work fasta

    def test_skip_dedup_false_dedup_true_still_dedups(self, tmp_path):
        """Backward-compat: skip_dedup=False (default) with dedup=True still
        dedups exactly as before, no dedup_skipped key."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("r1", "A" * 30), ("r2", "A" * 30)])

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=True, adapter_check=False,
                )
        assert "dedup_skipped" not in stats
        assert stats["after_dedup"] == 1   # r1/r2 are exact dups -> 1 unique
        assert fasta.name == "s.dedup.fasta"

    @pytest.mark.parametrize("skip_adapter_trim,skip_merge,skip_dedup", [
        (False, False, False),
        (True, False, False),
        (False, True, False),
        (False, False, True),
        (True, True, False),
        (True, True, True),
    ])
    def test_filter_adapters_fasta_always_runs_regardless_of_flags(
        self, tmp_path, skip_adapter_trim, skip_merge, skip_dedup,
    ):
        outdir = tmp_path / "out"
        r1 = tmp_path / "r1.fastq.gz"
        r2 = tmp_path / "r2.fastq.gz"
        self._make_fastq_gz(r1, [("p 1:N:0:X", "A" * 30)])
        self._make_fastq_gz(r2, [("p 2:N:0:X", "T" * 30)])
        merged_fq = tmp_path / "premade.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("m1", "A" * 30)])

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                with patch("fillet.preprocessing.filter_adapters_fasta",
                           wraps=pp.filter_adapters_fasta) as mock_filter:
                    fasta, stats = preprocess_reads(
                        outdir, "s", r1=r1, r2=r2,
                        adapter_check=True,
                        skip_adapter_trim=skip_adapter_trim,
                        skip_merge=skip_merge, skip_dedup=skip_dedup,
                    )
        mock_filter.assert_called_once()
        assert "after_adapter_check" in stats

    def test_all_flags_default_false_no_new_stats_keys(self, tmp_path):
        """Backward-compat: default skip_* (all False) must not introduce any
        of the 3 new stats keys -- byte-for-byte identical to pre-change
        behavior."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("r1", "A" * 30)])

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=True, adapter_check=True,
                )
        for key in ("adapter_trim_skipped", "merge_skipped", "dedup_skipped"):
            assert key not in stats

    def test_bam_path_unaffected_by_skip_adapter_trim_and_merge(self, tmp_path):
        """BAM input structurally never runs fastp/AdapterRemoval2 -- passing
        skip_adapter_trim/skip_merge=True must have zero effect (no crash, no
        change in behavior); skip_dedup still applies since dedup_fasta() is
        a shared final step, not tool-specific."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        raw = outdir / "s.from_bam.fasta"
        raw.write_text(">r1\n" + "A" * 30 + "\n")
        with patch("fillet.preprocessing.bam_to_fasta", return_value=1):
            with patch("fillet.preprocessing.dedup_fasta") as mock_dedup:
                fasta, stats = preprocess_reads(
                    outdir, "s", bam=tmp_path / "test.bam",
                    adapter_check=False,
                    skip_adapter_trim=True, skip_merge=True, skip_dedup=True,
                )
        mock_dedup.assert_not_called()
        assert stats["raw_reads"] == 1
        assert stats["after_trim"] == 1
        assert stats.get("dedup_skipped") is True


# ── preprocess_reads: track_read_fate (read-fate ledger plan, Phase 3) ──────

class TestPreprocessReadsTrackReadFate:
    def _make_fastq_gz(self, path: Path, records: list[tuple[str, str]]) -> None:
        with gzip.open(path, "wt", encoding="utf-8") as f:
            for name, seq in records:
                f.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")

    def test_default_off_produces_no_new_files(self, tmp_path):
        """Non-regression: track_read_fate=False (default) must not create
        any of the new tracking outputs."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("r1", "A" * 30), ("r2", "A" * 30)])  # r2 dup of r1

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            assert kwargs.get("failed_out") is None
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=True, adapter_check=True,
                )
        assert "read_origin_path" not in stats
        assert "fastp_failed_path" not in stats
        assert "adapter_remnant_dropped_path" not in stats
        assert "dedup_dropped_tsv_path" not in stats
        for name in ("s.read_origin.tsv", "s.fastp_failed.fastq.gz",
                     "s.adapter_remnant_dropped.tsv", "s.dedup_dropped.tsv"):
            assert not (outdir / name).exists()

    def test_track_read_fate_passes_failed_out_to_fastp(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("r1", "A" * 30)])
        captured = {}

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            captured["failed_out"] = kwargs.get("failed_out")
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=False, adapter_check=False, track_read_fate=True,
                )
        assert captured["failed_out"] == outdir / "s.fastp_failed.fastq.gz"

    def test_track_read_fate_records_adapter_remnant_dropped_path(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("r_adap", "AGATCGGAAGAGCACACGT" + "A" * 20)])

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=False, adapter_check=True, track_read_fate=True,
                )
        assert "adapter_remnant_dropped_path" in stats
        dropped = Path(stats["adapter_remnant_dropped_path"])
        assert "r_adap" in dropped.read_text()

    def test_track_read_fate_records_dedup_dropped_tsv_path(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("r1", "A" * 30), ("r2", "A" * 30)])

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=True, adapter_check=False, track_read_fate=True,
                )
        assert "dedup_dropped_tsv_path" in stats
        dropped = Path(stats["dedup_dropped_tsv_path"])
        rows = dropped.read_text().splitlines()
        assert rows[0] == "read_id\tduplicate_of\tsequence"
        assert rows[1].startswith("r2\tr1\t")

    def test_track_read_fate_read_origin_tags_merged_and_unmerged(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        unmerged_r1 = outdir / "s.unmerged_r1.fastq.gz"
        unmerged_r2 = outdir / "s.unmerged_r2.fastq.gz"
        self._make_fastq_gz(merged_fq, [("m1", "A" * 30)])
        self._make_fastq_gz(unmerged_r1, [("PAIR1 1:N:0:X", "T" * 30)])
        self._make_fastq_gz(unmerged_r2, [("PAIR1 2:N:0:X", "C" * 30)])

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, unmerged_r1, unmerged_r2

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=False, adapter_check=False, track_read_fate=True,
                )
        origin = Path(stats["read_origin_path"])
        rows = dict(l.split("\t") for l in origin.read_text().splitlines()[1:])
        assert rows["m1"] == "merged"
        assert rows["PAIR1/1"] == "R1"
        assert rows["PAIR1/2"] == "R2"

    def test_track_read_fate_read_origin_tags_ar2_singleton(self, tmp_path):
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        singleton_fq = outdir / "s.singleton.truncated.gz"
        self._make_fastq_gz(merged_fq, [("m1", "A" * 30)])
        self._make_fastq_gz(singleton_fq, [("singleton1", "G" * 30)])

        def fake_ar(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/AdapterRemoval", "AdapterRemoval")):
            with patch("fillet.preprocessing.run_adapterremoval", side_effect=fake_ar):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq", r2=tmp_path / "r2.fq",
                    dedup=False, adapter_check=False, track_read_fate=True,
                )
        origin = Path(stats["read_origin_path"])
        rows = dict(l.split("\t") for l in origin.read_text().splitlines()[1:])
        assert rows["singleton1"] == "singleton"

    def test_track_dropped_reads_and_track_read_fate_together(self, tmp_path):
        """The two flags are independent and may both be on at once."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        merged_fq = outdir / "s.merged.fastq.gz"
        self._make_fastq_gz(merged_fq, [("r1", "A" * 30), ("r2", "A" * 30)])

        def fake_fastp(r1, r2, outdir, prefix, **kwargs):
            return merged_fq, None, None

        with patch("fillet.preprocessing.find_preprocessor",
                   return_value=("/usr/bin/fastp", "fastp")):
            with patch("fillet.preprocessing.run_fastp", side_effect=fake_fastp):
                fasta, stats = preprocess_reads(
                    outdir, "s", r1=tmp_path / "r1.fq",
                    dedup=True, adapter_check=False,
                    track_dropped_reads=True, track_read_fate=True,
                )
        assert Path(stats["dedup_dropped_path"]).read_text().splitlines() == ["r2"]
        assert "dedup_dropped_tsv_path" in stats


# ── dedup_fasta dropped_path tracking ────────────────────────────────────────

class TestDedupFastaDroppedPath:
    """Tests for dedup_fasta dropped_path parameter."""

    def test_dropped_names_written(self, tmp_path):
        """Dropped duplicate reads are written to dropped_path."""
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        dropped = tmp_path / "dropped.txt"
        inp.write_text(">r1\nACGT\n>r2\nACGT\n>r3\nTTTT\n")  # r2 is dup of r1
        n_in, n_unique = dedup_fasta(inp, out, dropped_path=dropped)
        assert n_in == 3
        assert n_unique == 2
        names = dropped.read_text().splitlines()
        assert names == ["r2"]

    def test_no_dropped_file_when_no_duplicates(self, tmp_path):
        """When no dups, dropped_path is created but empty."""
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        dropped = tmp_path / "dropped.txt"
        inp.write_text(">r1\nACGT\n>r2\nTTTT\n")
        dedup_fasta(inp, out, dropped_path=dropped)
        assert dropped.read_text() == ""

    def test_no_dropped_file_when_none(self, tmp_path):
        """When dropped_path=None, no file is created."""
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        inp.write_text(">r1\nACGT\n>r2\nACGT\n")
        dedup_fasta(inp, out, dropped_path=None)
        # No dropped file should exist in tmp_path beyond in/out
        extras = [p.name for p in tmp_path.iterdir()
                  if p.name not in ("in.fasta", "out.fasta")]
        assert extras == []

    def test_track_dropped_reads_stat(self, tmp_path):
        """preprocess_reads with track_dropped_reads=True populates dedup_dropped stats."""
        outdir = tmp_path / "out"
        outdir.mkdir()
        inp_fasta = outdir / "s.from_bam.fasta"
        # Write 3 reads, 2 unique
        inp_fasta.write_text(">r1\n" + "A" * 30 + "\n>r2\n" + "A" * 30 + "\n>r3\n" + "G" * 30 + "\n")
        with patch("fillet.preprocessing.bam_to_fasta", return_value=3) as _:
            fasta, stats = preprocess_reads(
                outdir, "s", bam=tmp_path / "test.bam",
                adapter_check=False, track_dropped_reads=True,
            )
        assert stats["dedup_dropped"] == 1
        assert "dedup_dropped_path" in stats
        dropped_path = Path(stats["dedup_dropped_path"])
        assert dropped_path.exists()
        assert "r2" in dropped_path.read_text()


class TestDedupFastaBlake2bKeying:
    """dedup_fasta's `seen` set switched to a blake2b-digest-keyed dict
    (read-fate ledger plan Part 3, Gap C5) -- these confirm the switch is
    byte-identical to the old set-based dedup in its actual OUTPUT (dedup
    correctness must be unaffected), while the new dropped_tsv_path exposes
    the extra duplicate_of/sequence detail the old dropped_path never could."""

    def test_output_identical_to_set_based_dedup_on_randomized_corpus(self, tmp_path):
        import random
        rng = random.Random(12345)
        bases = "ACGT"
        # Build a corpus with real duplicates: 500 unique sequences, each
        # repeated a random 1-4 times, shuffled so duplicates aren't adjacent.
        uniques = ["".join(rng.choice(bases) for _ in range(40)) for _ in range(500)]
        records = []
        for i, seq in enumerate(uniques):
            for _ in range(rng.randint(1, 4)):
                records.append((f"r{len(records)}_{i}", seq))
        rng.shuffle(records)

        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        write_fasta(inp, records)
        n_in, n_unique = dedup_fasta(inp, out)

        assert n_in == len(records)
        assert n_unique == 500
        out_records = read_fasta(out)
        assert len(out_records) == 500
        # Exactly one record survives per unique sequence, and it must be
        # the FIRST occurrence in file order (same guarantee the old
        # set-based implementation made).
        first_seen: dict = {}
        for name, seq in records:
            first_seen.setdefault(seq, name)
        assert {name for name, _ in out_records} == set(first_seen.values())

    def test_dropped_tsv_records_duplicate_of_and_sequence(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        dropped_tsv = tmp_path / "dropped.tsv"
        inp.write_text(">r1\nACGT\n>r2\nACGT\n>r3\nTTTT\n>r4\nACGT\n")
        n_in, n_unique = dedup_fasta(inp, out, dropped_tsv_path=dropped_tsv)
        assert n_in == 4
        assert n_unique == 2
        lines = dropped_tsv.read_text().splitlines()
        assert lines[0] == "read_id\tduplicate_of\tsequence"
        rows = {l.split("\t")[0]: l.split("\t")[1:] for l in lines[1:]}
        assert rows["r2"] == ["r1", "ACGT"]
        assert rows["r4"] == ["r1", "ACGT"]

    def test_dropped_path_and_dropped_tsv_path_independent(self, tmp_path):
        """Both may be requested together (track_dropped_reads AND
        track_read_fate simultaneously) -- legacy bare-name format and the
        widened TSV are two independent, simultaneously-writable outputs."""
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        dropped = tmp_path / "dropped.txt"
        dropped_tsv = tmp_path / "dropped.tsv"
        inp.write_text(">r1\nACGT\n>r2\nACGT\n")
        dedup_fasta(inp, out, dropped_path=dropped, dropped_tsv_path=dropped_tsv)
        assert dropped.read_text().splitlines() == ["r2"]
        assert dropped_tsv.read_text().splitlines()[1] == "r2\tr1\tACGT"

    def test_no_dropped_tsv_file_when_none(self, tmp_path):
        inp = tmp_path / "in.fasta"
        out = tmp_path / "out.fasta"
        inp.write_text(">r1\nACGT\n>r2\nACGT\n")
        dedup_fasta(inp, out, dropped_tsv_path=None)
        extras = [p.name for p in tmp_path.iterdir() if p.name not in ("in.fasta", "out.fasta")]
        assert extras == []


class TestParseFastpStats:
    """The read-funnel counts pulled from fastp's JSON report drive the per-sample
    'Input → adapter-trimmed → merged → dedup' log breakdown."""

    def _write(self, tmp_path, obj):
        import json
        p = tmp_path / "x.fastp.json"
        p.write_text(json.dumps(obj), encoding="utf-8")
        return p

    def test_extracts_funnel_counts(self, tmp_path):
        from fillet.preprocessing import _parse_fastp_stats
        j = self._write(tmp_path, {
            "summary": {"before_filtering": {"total_reads": 2300000}},
            "adapter_cutting": {"adapter_trimmed_reads": 2100000},
            "merged_and_filtered": {"total_reads": 1149856},
        })
        s = _parse_fastp_stats(j)
        assert s["raw_reads"] == 2300000
        assert s["adapter_trimmed_reads"] == 2100000
        assert s["fastp_merged_reads"] == 1149856

    def test_missing_file_returns_empty(self, tmp_path):
        from fillet.preprocessing import _parse_fastp_stats
        assert _parse_fastp_stats(tmp_path / "nope.json") == {}

    def test_partial_json_is_tolerated(self, tmp_path):
        from fillet.preprocessing import _parse_fastp_stats
        s = _parse_fastp_stats(self._write(tmp_path, {"summary": {}}))
        assert s == {}   # no counts present → empty, no crash

    def test_malformed_json_is_tolerated(self, tmp_path):
        from fillet.preprocessing import _parse_fastp_stats
        p = tmp_path / "bad.fastp.json"
        p.write_text("{not json", encoding="utf-8")
        assert _parse_fastp_stats(p) == {}
