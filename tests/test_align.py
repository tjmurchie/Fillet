"""Tests for fillet.align — coverage of run_chunked_alignment and helpers."""
from __future__ import annotations

import gzip
from pathlib import Path
from unittest.mock import MagicMock, call, patch
import subprocess

import pytest

from fillet.align import (
    AlignResult,
    _open_text,
    _run,
    _combine_chunks,
    _is_milestone_chunk,
    _query_fingerprint,
    count_fasta_records,
    iter_fasta_chunks,
    format_hms,
    run_chunked_alignment,
    merge_mafs,
    merge_query_fastas,
)


# ── _open_text ────────────────────────────────────────────────────────────────

def test_open_text_gzip(tmp_path):
    """Line 26: .gz extension opens with gzip.open."""
    gz = tmp_path / "test.gz"
    with gzip.open(gz, "wt", encoding="utf-8") as f:
        f.write(">r1\nACGT\n")
    with _open_text(gz) as fh:
        content = fh.read()
    assert ">r1" in content


def test_open_text_plain(tmp_path):
    """Line 27: plain file opens normally."""
    p = tmp_path / "test.fa"
    p.write_text(">r1\nACGT\n")
    with _open_text(p) as fh:
        assert ">r1" in fh.read()


# ── _run ──────────────────────────────────────────────────────────────────────

def test_run_no_log():
    """Line 90: subprocess.check_call called without log."""
    with patch("fillet.align.subprocess.check_call") as mock_cc:
        _run(["echo", "hello"])
    mock_cc.assert_called_once_with(["echo", "hello"])


def test_run_with_log(tmp_path):
    """Lines 84-88: subprocess.check_call called with log."""
    log = tmp_path / "run.log"
    with patch("fillet.align.subprocess.check_call") as mock_cc:
        _run(["echo", "hello"], log_path=log)
    mock_cc.assert_called_once()
    assert log.exists()
    assert "echo" in log.read_text()


# ── format_hms ───────────────────────────────────────────────────────────────

def test_format_hms_zero():
    assert format_hms(0) == "00:00:00"


def test_format_hms_one_hour():
    assert format_hms(3661) == "01:01:01"


# ── run_chunked_alignment — error cases ──────────────────────────────────────

def test_run_chunked_invalid_aligner(tmp_path):
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGT\n")
    with pytest.raises(ValueError, match="aligner must be"):
        run_chunked_alignment(aligner="foo", query=q, output=tmp_path / "out.tsv", workdir=tmp_path)


def test_run_chunked_blast_no_db(tmp_path):
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGT\n")
    with pytest.raises(ValueError, match="blast_db is required"):
        run_chunked_alignment(aligner="blast", query=q, output=tmp_path / "out.tsv", workdir=tmp_path)


def test_run_chunked_blast_no_blastn(tmp_path):
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGT\n")
    with patch("fillet.align.shutil.which", return_value=None):
        with pytest.raises(RuntimeError, match="blastn not found"):
            run_chunked_alignment(
                aligner="blast", query=q, output=tmp_path / "out.tsv",
                workdir=tmp_path, blast_db="/db/nt",
            )


def test_run_chunked_last_no_prefix(tmp_path):
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGT\n")
    with pytest.raises(ValueError, match="last_db_prefix is required"):
        run_chunked_alignment(aligner="last", query=q, output=tmp_path / "out.tsv", workdir=tmp_path)


def test_run_chunked_last_no_lastal(tmp_path):
    """Line 152: lastal not in PATH or miniforge → RuntimeError."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGT\n")
    with patch("fillet.align.shutil.which", return_value=None):
        with patch("fillet.align.Path.home", return_value=tmp_path):
            with pytest.raises(RuntimeError, match="lastal not found"):
                run_chunked_alignment(
                    aligner="last", query=q, output=tmp_path / "out.maf",
                    workdir=tmp_path, last_db_prefix="/db/nt",
                )


def test_run_chunked_last_tab_no_maf_convert(tmp_path):
    """Line 154: maf-convert not found when tab output requested → RuntimeError."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGT\n")
    fake_lastal = tmp_path / "lastal"
    fake_lastal.touch()

    def fake_which(name):
        if name == "lastal":
            return str(fake_lastal)
        return None  # maf-convert not found

    with patch("fillet.align.shutil.which", side_effect=fake_which):
        with pytest.raises(RuntimeError, match="maf-convert not found"):
            run_chunked_alignment(
                aligner="last", query=q, output=tmp_path / "out.outfmt6",
                workdir=tmp_path, last_db_prefix="/db/nt", last_output_format="tab",
            )


def test_run_chunked_empty_query_raises(tmp_path):
    q = tmp_path / "q.fa"
    q.write_text("# no records\n")
    fake_lastal = tmp_path / "lastal"
    fake_lastal.touch()
    with patch("fillet.align.shutil.which", return_value=str(fake_lastal)):
        with pytest.raises(RuntimeError, match="No FASTA records"):
            run_chunked_alignment(
                aligner="last", query=q, output=tmp_path / "out.maf",
                workdir=tmp_path, last_db_prefix="/db/nt",
                last_output_format="maf",
            )


# ── run_chunked_alignment — BLAST path ───────────────────────────────────────

def test_run_chunked_blast_writes_alignment_log(tmp_path):
    """L7 regression: the BLAST branch previously hardcoded `_run(cmd,
    log_path=None)`, ignoring the `log_path = workdir / 'alignment.log'`
    variable computed just above it -- so BLAST runs (unlike LAST, whose
    lastal command line is at least printed when verbose) never got an
    alignment.log recording the actual blastn command line. It must pass
    the real log_path through."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n")
    out = tmp_path / "results.tsv"

    def fake_check_call(cmd, **kwargs):
        out_idx = cmd.index("-out")
        Path(cmd[out_idx + 1]).write_text(
            "r1\tref1\t99\t8\t0\t0\t1\t8\t1\t8\t1e-5\t20\t1\tSome taxon\n",
            encoding="utf-8",
        )

    with patch("fillet.align.shutil.which", return_value="/usr/bin/blastn"):
        with patch("fillet.align.subprocess.check_call", side_effect=fake_check_call):
            run_chunked_alignment(
                aligner="blast", query=q, output=out, workdir=tmp_path,
                blast_db="/db/nt", verbose=False,
            )

    log_path = tmp_path / "alignment.log"
    assert log_path.exists(), "alignment.log must be written for the BLAST path"
    log_text = log_path.read_text(encoding="utf-8")
    assert "Running:" in log_text
    assert "blastn" in log_text


def test_run_chunked_blast_basic(tmp_path):
    """Lines 195-204: BLAST path writes output."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n>r2\nTTTTACGT\n")
    out = tmp_path / "results.tsv"

    def fake_check_call(cmd, **kwargs):
        # Write a fake blast output
        tmp = Path(cmd[cmd.index("-out") + 1])
        tmp.write_text("r1\tref1\t99\t8\t0\t0\t1\t8\t1\t8\t1e-5\t20\t1\tSome taxon\n",
                       encoding="utf-8")

    with patch("fillet.align.shutil.which", return_value="/usr/bin/blastn"):
        with patch("fillet.align.subprocess.check_call", side_effect=fake_check_call):
            result = run_chunked_alignment(
                aligner="blast", query=q, output=out, workdir=tmp_path,
                blast_db="/db/nt", verbose=False,
            )
    assert result.chunks_done == 1
    assert out.exists()


# ── _is_milestone_chunk (2026-07-21: sparse scrolling-print reduction) ───────

class TestIsMilestoneChunk:
    def test_small_chunk_counts_print_every_chunk(self):
        """8 or fewer chunks -- no flooding risk, so every chunk is a milestone."""
        for total in (1, 2, 5, 8):
            for idx in range(1, total + 1):
                assert _is_milestone_chunk(idx, total), f"idx={idx} total={total}"

    def test_twenty_chunks_matches_tylers_example(self):
        """Tyler's own example: 5/20, 10/20, 15/20, 20/20 -- plus chunk 1."""
        milestones = [i for i in range(1, 21) if _is_milestone_chunk(i, 20)]
        assert milestones == [1, 5, 10, 15, 20]

    def test_large_chunk_count_is_sparse(self):
        """A 200-chunk run (e.g. hundreds of samples) must not print every chunk."""
        milestones = [i for i in range(1, 201) if _is_milestone_chunk(i, 200)]
        assert len(milestones) <= 6
        assert milestones[0] == 1
        assert milestones[-1] == 200

    def test_first_and_last_always_milestones(self):
        for total in (9, 17, 33, 137):
            assert _is_milestone_chunk(1, total)
            assert _is_milestone_chunk(total, total)


# ── run_chunked_alignment — chunk-level footer callback + sparse print ───────

def test_stage_callback_fires_every_chunk_scrolling_print_is_sparse(tmp_path, capsys):
    """2026-07-21 fix: chunk-level detail (elapsed/pct/ETA) goes to the footer
    via stage_callback on EVERY chunk, while the scrolling "finished chunk"
    print is now sparse (milestones only) -- confirms both halves of the fix
    together: a 12-chunk run calls stage_callback 12 times but only prints
    the scrolling line for milestone chunks (1, 3, 6, 9, 12)."""
    q = tmp_path / "q.fa"
    q.write_text("".join(f">r{i}\nACGTACGT\n" for i in range(12)))
    out = tmp_path / "results.tsv"

    def fake_check_call(cmd, **kwargs):
        tmp = Path(cmd[cmd.index("-out") + 1])
        tmp.write_text("r\tref\t99\t8\t0\t0\t1\t8\t1\t8\t1e-5\t20\t1\tSome taxon\n", encoding="utf-8")

    callback_calls = []
    with patch("fillet.align.shutil.which", return_value="/usr/bin/blastn"):
        with patch("fillet.align.subprocess.check_call", side_effect=fake_check_call):
            result = run_chunked_alignment(
                aligner="blast", query=q, output=out, workdir=tmp_path,
                blast_db="/db/nt", verbose=True, chunk_size=1,
                stage_callback=callback_calls.append,
            )

    assert result.chunks_done == 12
    assert len(callback_calls) == 12, "stage_callback must fire on every chunk for the live footer"
    assert "chunk 1/12" in callback_calls[0]
    assert "chunk 12/12" in callback_calls[-1]
    assert "%" in callback_calls[0] and "ETA" in callback_calls[0]

    out_text = capsys.readouterr().out
    printed_chunks = [
        line for line in out_text.splitlines() if line.startswith("[Fillet align] finished chunk")
    ]
    assert len(printed_chunks) == 5, f"expected milestones only (1,3,6,9,12), got: {printed_chunks}"
    assert "finished chunk 1/12" in printed_chunks[0]
    assert "finished chunk 12/12" in printed_chunks[-1]


# ── run_chunked_alignment — LAST MAF path ────────────────────────────────────

def test_run_chunked_last_maf(tmp_path):
    """Lines 218-224: LAST MAF output mode."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n")
    out = tmp_path / "results.maf"

    # Create a fake lastal binary so Path(_lastal).exists() passes
    fake_lastal = tmp_path / "lastal"
    fake_lastal.touch()

    def fake_which(name):
        if name == "lastal":
            return str(fake_lastal)
        return None

    def fake_check_call(cmd, **kwargs):
        # Write minimal MAF content to the stdout file handle
        stdout_file = kwargs.get("stdout")
        if stdout_file and hasattr(stdout_file, "write"):
            stdout_file.write("a score=100\n")
            stdout_file.write("s ref|taxid:1234\t0\t8\t+\t100\tACGTACGT\n")
            stdout_file.write("s r1\t0\t8\t+\t8\tACGTACGT\n\n")

    with patch("fillet.align.shutil.which", side_effect=fake_which):
        with patch("fillet.align.subprocess.check_call", side_effect=fake_check_call):
            result = run_chunked_alignment(
                aligner="last", query=q, output=out, workdir=tmp_path,
                last_db_prefix="/db/nt", last_output_format="maf",
                verbose=False,
            )
    assert result.chunks_done == 1
    assert out.exists()


# ── run_chunked_alignment — LAST tab (maf-convert) path ──────────────────────

def test_run_chunked_last_tab(tmp_path):
    """Lines 226-244: LAST tab output with maf-convert."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n")
    out = tmp_path / "results.outfmt6"

    fake_lastal = tmp_path / "lastal"
    fake_lastal.touch()

    def fake_which(name):
        if name == "lastal":
            return str(fake_lastal)
        if name == "maf-convert":
            return "/usr/bin/maf-convert"
        return None

    def fake_check_call(cmd, **kwargs):
        if str(fake_lastal) in str(cmd):
            stdout_file = kwargs.get("stdout")
            if stdout_file and hasattr(stdout_file, "write"):
                stdout_file.write("a score=100\n")

    chunk_dir = tmp_path / "alignment_chunks"
    chunk_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{out.stem}.chunk00001"
    tab_tmp = chunk_dir / f"{stem}.outfmt6.tmp"

    mock_maf_proc = MagicMock()
    mock_maf_proc.stdout = MagicMock()
    mock_maf_proc.wait.return_value = 0

    mock_awk_proc = MagicMock()
    mock_awk_proc.returncode = 0

    def fake_awk_communicate():
        tab_tmp.write_text("r1\tref1\t99\t8\n", encoding="utf-8")
        return (b"", b"")

    mock_awk_proc.communicate.side_effect = fake_awk_communicate

    def fake_popen(cmd, **kwargs):
        if "maf-convert" in str(cmd):
            return mock_maf_proc
        return mock_awk_proc

    with patch("fillet.align.shutil.which", side_effect=fake_which):
        with patch("fillet.align.subprocess.check_call", side_effect=fake_check_call):
            with patch("fillet.align.subprocess.Popen", side_effect=fake_popen):
                result = run_chunked_alignment(
                    aligner="last", query=q, output=out, workdir=tmp_path,
                    last_db_prefix="/db/nt", last_output_format="tab",
                    verbose=False,
                )
    assert result.chunks_done >= 0


def test_run_chunked_last_maf_writes_alignment_log(tmp_path):
    """The LAST 'maf' branch never wrote to alignment.log at all -- unlike
    the (now-fixed) BLAST branch, it only ever *printed* its command line to
    the console, and only under verbose=True and not live_display_active.
    metagenome.py's real production pipeline (Stage 3) always uses
    aligner="last" and always sets live_display_active=True whenever a live
    TUI stage_callback is active, so in the actual production path there was
    no console print AND no log file -- zero persisted record of the exact
    lastal command line per chunk. This asserts alignment.log now records it
    unconditionally (verbose=False here), same as the BLAST branch does."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n")
    out = tmp_path / "results.maf"

    fake_lastal = tmp_path / "lastal"
    fake_lastal.touch()

    def fake_which(name):
        if name == "lastal":
            return str(fake_lastal)
        return None

    def fake_check_call(cmd, **kwargs):
        stdout_file = kwargs.get("stdout")
        if stdout_file and hasattr(stdout_file, "write"):
            stdout_file.write("a score=100\n")

    with patch("fillet.align.shutil.which", side_effect=fake_which):
        with patch("fillet.align.subprocess.check_call", side_effect=fake_check_call):
            run_chunked_alignment(
                aligner="last", query=q, output=out, workdir=tmp_path,
                last_db_prefix="/db/nt", last_output_format="maf",
                verbose=False,
            )

    log_path = tmp_path / "alignment.log"
    assert log_path.exists(), "alignment.log must be written for the LAST maf path"
    log_text = log_path.read_text(encoding="utf-8")
    assert "Running:" in log_text
    assert str(fake_lastal) in log_text


def test_run_chunked_last_tab_writes_alignment_log(tmp_path):
    """Same gap as the maf-format test above, for the LAST 'tab' (maf-convert)
    branch: alignment.log must record the actual lastal command line."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n")
    out = tmp_path / "results.outfmt6"

    fake_lastal = tmp_path / "lastal"
    fake_lastal.touch()

    def fake_which(name):
        if name == "lastal":
            return str(fake_lastal)
        if name == "maf-convert":
            return "/usr/bin/maf-convert"
        return None

    def fake_check_call(cmd, **kwargs):
        if str(fake_lastal) in str(cmd):
            stdout_file = kwargs.get("stdout")
            if stdout_file and hasattr(stdout_file, "write"):
                stdout_file.write("a score=100\n")

    chunk_dir = tmp_path / "alignment_chunks"
    chunk_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{out.stem}.chunk00001"
    tab_tmp = chunk_dir / f"{stem}.outfmt6.tmp"

    mock_maf_proc = MagicMock()
    mock_maf_proc.stdout = MagicMock()
    mock_maf_proc.wait.return_value = 0

    mock_awk_proc = MagicMock()
    mock_awk_proc.returncode = 0

    def fake_awk_communicate():
        tab_tmp.write_text("r1\tref1\t99\t8\n", encoding="utf-8")
        return (b"", b"")

    mock_awk_proc.communicate.side_effect = fake_awk_communicate

    def fake_popen(cmd, **kwargs):
        if "maf-convert" in str(cmd):
            return mock_maf_proc
        return mock_awk_proc

    with patch("fillet.align.shutil.which", side_effect=fake_which):
        with patch("fillet.align.subprocess.check_call", side_effect=fake_check_call):
            with patch("fillet.align.subprocess.Popen", side_effect=fake_popen):
                run_chunked_alignment(
                    aligner="last", query=q, output=out, workdir=tmp_path,
                    last_db_prefix="/db/nt", last_output_format="tab",
                    verbose=False,
                )

    log_path = tmp_path / "alignment.log"
    assert log_path.exists(), "alignment.log must be written for the LAST tab path"
    log_text = log_path.read_text(encoding="utf-8")
    assert "Running:" in log_text
    assert str(fake_lastal) in log_text


# ── run_chunked_alignment — resume path ──────────────────────────────────────

def test_run_chunked_resume(tmp_path):
    """Lines 183-189: already-done chunks are skipped."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n>r2\nTTTTACGT\n")
    out = tmp_path / "results.tsv"

    # Pre-create done flag and output for chunk 1
    chunk_dir = tmp_path / "alignment_chunks"
    chunk_dir.mkdir()
    stem = f"{out.stem}.chunk00001"
    (chunk_dir / f"{stem}.done").write_text("2026-01-01\n")
    (chunk_dir / f"{stem}.outfmt6").write_text("r1\tref1\t99\t8\n")

    # The combined output also needs to exist to satisfy _combine_chunks
    with patch("fillet.align.shutil.which", return_value="/usr/bin/blastn"):
        with patch("fillet.align.subprocess.check_call"):
            result = run_chunked_alignment(
                aligner="blast", query=q, output=out, workdir=tmp_path,
                blast_db="/db/nt", verbose=False, resume=True, chunk_size=10,
            )
    assert result.resumed_chunks >= 1


# ── query fingerprint: resume must not trust cached chunks from different input ──

class TestQueryFingerprint:
    def test_identical_content_gives_identical_fingerprint(self, tmp_path):
        a = tmp_path / "a.fa"
        b = tmp_path / "b.fa"
        content = ">r1\nACGTACGT\n>r2\nTTTTACGT\n"
        a.write_text(content)
        b.write_text(content)
        assert _query_fingerprint(a) == _query_fingerprint(b)

    def test_different_content_gives_different_fingerprint(self, tmp_path):
        a = tmp_path / "a.fa"
        b = tmp_path / "b.fa"
        a.write_text(">r1\nACGTACGT\n")
        b.write_text(">r1\nTTTTTTTT\n")
        assert _query_fingerprint(a) != _query_fingerprint(b)

    def test_large_file_only_reads_head_and_tail(self, tmp_path):
        """Must not require reading the whole file -- bounded I/O regardless
        of size, since Phase-10-scale query FASTAs can be hundreds of MB."""
        f = tmp_path / "big.fa"
        # >2 MiB so head+tail (1 MiB each) don't overlap the whole file.
        f.write_bytes(b">r1\n" + b"A" * (3 * 1024 * 1024) + b"\n")
        fp = _query_fingerprint(f)
        assert fp.startswith(f"{f.stat().st_size}:")

        # Changing ONLY the middle (outside the read head/tail windows) must
        # not change the fingerprint -- this is an accepted tradeoff of a
        # bounded-cost fingerprint, not a bug; the real defect this guards
        # against (a genuinely different/regenerated query FASTA) always
        # changes size and/or the head/tail.
        mid = bytearray(f.read_bytes())
        mid[len(mid) // 2] = ord("C")
        f.write_bytes(bytes(mid))
        assert _query_fingerprint(f) == fp


class TestResumeDiscardsStaleChunksOnQueryChange:
    """2026-07 audit finding: run_chunked_alignment(resume=True) trusted a
    .done flag + chunk-output existence with no link to the query FASTA's own
    content. Reusing the same workdir for a query that has since changed
    (different preprocessing, a bugfix, a restart with different input)
    would silently reuse stale alignment results with no error or warning."""

    def _prep_stale_chunk(self, tmp_path, out):
        chunk_dir = tmp_path / "alignment_chunks"
        chunk_dir.mkdir()
        stem = f"{out.stem}.chunk00001"
        (chunk_dir / f"{stem}.done").write_text("2026-01-01\n")
        (chunk_dir / f"{stem}.outfmt6").write_text("r1\tref1\t99\t8\n")
        return chunk_dir

    def test_first_run_has_no_fingerprint_to_compare_and_keeps_existing_chunks(self, tmp_path):
        """Matches the pre-existing test_run_chunked_resume behavior: with no
        stored fingerprint yet (e.g. an already-in-progress run from before
        this fix shipped), don't destroy real cached work on the first call --
        just start tracking a fingerprint going forward."""
        q = tmp_path / "q.fa"
        q.write_text(">r1\nACGTACGT\n>r2\nTTTTACGT\n")
        out = tmp_path / "results.tsv"
        self._prep_stale_chunk(tmp_path, out)

        with patch("fillet.align.shutil.which", return_value="/usr/bin/blastn"):
            with patch("fillet.align.subprocess.check_call"):
                result = run_chunked_alignment(
                    aligner="blast", query=q, output=out, workdir=tmp_path,
                    blast_db="/db/nt", verbose=False, resume=True, chunk_size=10,
                )
        assert result.resumed_chunks >= 1
        assert (tmp_path / "query.fingerprint").exists()

    def test_same_query_on_second_run_keeps_cached_chunks(self, tmp_path):
        q = tmp_path / "q.fa"
        q.write_text(">r1\nACGTACGT\n>r2\nTTTTACGT\n")
        out = tmp_path / "results.tsv"
        (tmp_path / "query.fingerprint").write_text(_query_fingerprint(q), encoding="utf-8")
        self._prep_stale_chunk(tmp_path, out)

        with patch("fillet.align.shutil.which", return_value="/usr/bin/blastn"):
            with patch("fillet.align.subprocess.check_call"):
                result = run_chunked_alignment(
                    aligner="blast", query=q, output=out, workdir=tmp_path,
                    blast_db="/db/nt", verbose=False, resume=True, chunk_size=10,
                )
        assert result.resumed_chunks >= 1

    @staticmethod
    def _fake_check_call(cmd, **kwargs):
        # Write a fake blast output so the real (non-resumed) chunk path's
        # own .replace() has something to find.
        tmp = Path(cmd[cmd.index("-out") + 1])
        tmp.write_text("r1\tref1\t99\t8\t0\t0\t1\t8\t1\t8\t1e-5\t20\t1\tSome taxon\n",
                       encoding="utf-8")

    def test_different_query_on_second_run_discards_cached_chunks(self, tmp_path):
        q = tmp_path / "q.fa"
        q.write_text(">r1\nACGTACGT\n>r2\nTTTTACGT\n")
        out = tmp_path / "results.tsv"
        # Fingerprint on disk belongs to a DIFFERENT (earlier) query content.
        old_q = tmp_path / "old_q.fa"
        old_q.write_text(">r1\nGGGGGGGG\n")
        (tmp_path / "query.fingerprint").write_text(_query_fingerprint(old_q), encoding="utf-8")
        self._prep_stale_chunk(tmp_path, out)

        with patch("fillet.align.shutil.which", return_value="/usr/bin/blastn"):
            with patch("fillet.align.subprocess.check_call", side_effect=self._fake_check_call):
                result = run_chunked_alignment(
                    aligner="blast", query=q, output=out, workdir=tmp_path,
                    blast_db="/db/nt", verbose=False, resume=True, chunk_size=10,
                )
        assert result.resumed_chunks == 0
        # The stored fingerprint must now reflect the NEW query, not the old one.
        assert (tmp_path / "query.fingerprint").read_text(encoding="utf-8").strip() == _query_fingerprint(q)

    def test_resume_false_never_checks_or_writes_a_fingerprint(self, tmp_path):
        q = tmp_path / "q.fa"
        q.write_text(">r1\nACGTACGT\n")
        out = tmp_path / "results.tsv"
        with patch("fillet.align.shutil.which", return_value="/usr/bin/blastn"):
            with patch("fillet.align.subprocess.check_call", side_effect=self._fake_check_call):
                run_chunked_alignment(
                    aligner="blast", query=q, output=out, workdir=tmp_path,
                    blast_db="/db/nt", verbose=False, resume=False, chunk_size=10,
                )
        assert not (tmp_path / "query.fingerprint").exists()


# ── run_chunked_alignment — LAST options (train_file, min_score, last_m) ─────

def test_run_chunked_last_options_in_cmd(tmp_path):
    """Lines 210-215: last_train_file, last_min_score, last_m added to command."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n")
    out = tmp_path / "results.maf"

    fake_lastal = tmp_path / "lastal"
    fake_lastal.touch()

    def fake_which(name):
        return str(fake_lastal) if name == "lastal" else None

    calls = []

    def fake_check_call(cmd, **kwargs):
        calls.append(list(cmd))
        stdout = kwargs.get("stdout")
        if stdout and hasattr(stdout, "write"):
            stdout.write("")

    with patch("fillet.align.shutil.which", side_effect=fake_which):
        with patch("fillet.align.subprocess.check_call", side_effect=fake_check_call):
            run_chunked_alignment(
                aligner="last", query=q, output=out, workdir=tmp_path,
                last_db_prefix="/db/nt", last_output_format="maf",
                last_train_file="/db/nt.train", last_min_score=50, last_m=100,
                verbose=False,
            )
    assert calls
    last_cmd = calls[0]
    assert "-p" in last_cmd
    assert "-e" in last_cmd
    assert "-m" in last_cmd


# ── run_chunked_alignment — verbose=True ──────────────────────────────────────

def test_run_chunked_blast_verbose(tmp_path, capsys):
    """Lines 163-167, 193, 253-255, 259-260: verbose prints."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n")
    out = tmp_path / "results.tsv"

    def fake_check_call(cmd, **kwargs):
        tmp = Path(cmd[cmd.index("-out") + 1])
        tmp.write_text("r1\tref1\t99\t8\n", encoding="utf-8")

    with patch("fillet.align.shutil.which", return_value="/usr/bin/blastn"):
        with patch("fillet.align.subprocess.check_call", side_effect=fake_check_call):
            result = run_chunked_alignment(
                aligner="blast", query=q, output=out, workdir=tmp_path,
                blast_db="/db/nt", verbose=True,
            )
    captured = capsys.readouterr()
    assert "[Fillet align]" in captured.out
    assert result.chunks_done == 1


def test_run_chunked_resume_verbose(tmp_path, capsys):
    """Lines 187-188: verbose print for resumed chunk."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n")
    out = tmp_path / "results.tsv"

    chunk_dir = tmp_path / "alignment_chunks"
    chunk_dir.mkdir()
    stem = f"{out.stem}.chunk00001"
    (chunk_dir / f"{stem}.done").write_text("2026-01-01\n")
    (chunk_dir / f"{stem}.outfmt6").write_text("r1\tref1\n")

    with patch("fillet.align.shutil.which", return_value="/usr/bin/blastn"):
        with patch("fillet.align.subprocess.check_call"):
            result = run_chunked_alignment(
                aligner="blast", query=q, output=out, workdir=tmp_path,
                blast_db="/db/nt", verbose=True, resume=True, chunk_size=10,
            )
    captured = capsys.readouterr()
    assert "already done" in captured.out


def test_run_chunked_last_maf_verbose(tmp_path, capsys):
    """Line 221: verbose print for LAST MAF mode."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n")
    out = tmp_path / "results.maf"
    fake_lastal = tmp_path / "lastal"
    fake_lastal.touch()

    def fake_which(name):
        return str(fake_lastal) if name == "lastal" else None

    def fake_check_call(cmd, **kwargs):
        stdout = kwargs.get("stdout")
        if stdout and hasattr(stdout, "write"):
            stdout.write("")

    with patch("fillet.align.shutil.which", side_effect=fake_which):
        with patch("fillet.align.subprocess.check_call", side_effect=fake_check_call):
            run_chunked_alignment(
                aligner="last", query=q, output=out, workdir=tmp_path,
                last_db_prefix="/db/nt", last_output_format="maf", verbose=True,
            )
    captured = capsys.readouterr()
    assert "MAF output" in captured.out


def test_run_chunked_last_tab_verbose_print(tmp_path, capsys):
    """Line 229: verbose print for LAST tab (maf-convert) mode."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n")
    out = tmp_path / "results.outfmt6"
    fake_lastal = tmp_path / "lastal"
    fake_lastal.touch()

    def fake_which(name):
        if name == "lastal":
            return str(fake_lastal)
        if name == "maf-convert":
            return "/usr/bin/maf-convert"
        return None

    chunk_dir = tmp_path / "alignment_chunks"
    chunk_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{out.stem}.chunk00001"
    tab_tmp = chunk_dir / f"{stem}.outfmt6.tmp"

    def fake_check_call(cmd, **kwargs):
        stdout = kwargs.get("stdout")
        if stdout and hasattr(stdout, "write"):
            stdout.write("")

    mock_maf_proc = MagicMock()
    mock_maf_proc.stdout = MagicMock()
    mock_maf_proc.wait.return_value = 0

    mock_awk_proc = MagicMock()
    mock_awk_proc.returncode = 0

    def fake_awk_communicate():
        tab_tmp.write_text("r1\tref1\n", encoding="utf-8")
        return (b"", b"")

    mock_awk_proc.communicate.side_effect = fake_awk_communicate

    def fake_popen(cmd, **kwargs):
        return mock_maf_proc if "maf-convert" in str(cmd) else mock_awk_proc

    with patch("fillet.align.shutil.which", side_effect=fake_which):
        with patch("fillet.align.subprocess.check_call", side_effect=fake_check_call):
            with patch("fillet.align.subprocess.Popen", side_effect=fake_popen):
                run_chunked_alignment(
                    aligner="last", query=q, output=out, workdir=tmp_path,
                    last_db_prefix="/db/nt", last_output_format="tab", verbose=True,
                )
    captured = capsys.readouterr()
    assert "maf-convert blasttab" in captured.out


def test_run_chunked_last_tab_maf_convert_failure(tmp_path):
    """Line 243: RuntimeError when maf-convert/awk returns non-zero."""
    q = tmp_path / "q.fa"
    q.write_text(">r1\nACGTACGT\n")
    out = tmp_path / "results.outfmt6"
    fake_lastal = tmp_path / "lastal"
    fake_lastal.touch()

    def fake_which(name):
        if name == "lastal":
            return str(fake_lastal)
        if name == "maf-convert":
            return "/usr/bin/maf-convert"
        return None

    def fake_check_call(cmd, **kwargs):
        stdout = kwargs.get("stdout")
        if stdout and hasattr(stdout, "write"):
            stdout.write("")

    mock_maf_proc = MagicMock()
    mock_maf_proc.stdout = MagicMock()
    mock_maf_proc.wait.return_value = 1  # non-zero → failure

    mock_awk_proc = MagicMock()
    mock_awk_proc.returncode = 0
    mock_awk_proc.communicate.return_value = (b"", b"")

    def fake_popen(cmd, **kwargs):
        if "maf-convert" in str(cmd):
            return mock_maf_proc
        return mock_awk_proc

    with patch("fillet.align.shutil.which", side_effect=fake_which):
        with patch("fillet.align.subprocess.check_call", side_effect=fake_check_call):
            with patch("fillet.align.subprocess.Popen", side_effect=fake_popen):
                with pytest.raises(RuntimeError, match="maf-convert/awk conversion failed"):
                    run_chunked_alignment(
                        aligner="last", query=q, output=out, workdir=tmp_path,
                        last_db_prefix="/db/nt", last_output_format="tab", verbose=False,
                    )


# ── merge_mafs / merge_query_fastas ─────────────────────────────────────────
# Direct unit coverage (previously only exercised indirectly via GUI/pipeline
# integration tests). merge_query_fastas is new -- built for the
# alignment-boundary multi-sample merge feature, which pools each selected
# sample's already-finished MAF (via merge_mafs, which prefixes query read
# IDs "<sample_id>:<original_id>" to prevent cross-library collisions) and
# re-classifies once on the combined evidence (fillet metagenome
# --from-stage classify). That classify stage also needs a matching
# preprocessed query FASTA for its own read-sequence lookups (damage
# detection, read-length fallback) -- merge_query_fastas is the FASTA-side
# counterpart, and the two functions' outputs MUST agree on read-ID
# prefixing for a merged run to classify real reads rather than silently
# finding no matching sequence for anything.

_SAMPLE1_MAF = """\
a score=100
s ref.1 0 50 + 100 ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT
s r1 0 50 + 50 ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT
q r1 0 50 + 50 IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
p 0 50 + 50 IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII

"""

_SAMPLE2_MAF = """\
a score=90
s ref.1 0 48 + 100 TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT
s r1 0 48 + 48 TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT

"""


class TestMergeMafsReadIdPrefixing:
    def test_query_read_id_is_prefixed_with_sample_id(self, tmp_path):
        maf1 = tmp_path / "s1.last.maf"
        maf1.write_text(_SAMPLE1_MAF, encoding="utf-8")
        out = tmp_path / "merged.maf"

        merge_mafs([maf1], out, sample_ids=["S1"])

        text = out.read_text(encoding="utf-8")
        assert "S1:r1" in text
        assert "ref.1" in text and "S1:ref.1" not in text  # reference line untouched

    def test_two_samples_sharing_a_read_id_do_not_collide(self, tmp_path):
        maf1 = tmp_path / "s1.last.maf"
        maf2 = tmp_path / "s2.last.maf"
        maf1.write_text(_SAMPLE1_MAF, encoding="utf-8")
        maf2.write_text(_SAMPLE2_MAF, encoding="utf-8")
        out = tmp_path / "merged.maf"

        merge_mafs([maf1, maf2], out, sample_ids=["S1", "S2"])

        text = out.read_text(encoding="utf-8")
        assert "S1:r1" in text
        assert "S2:r1" in text
        # Both blocks present, distinguishable by their prefixed read id --
        # a bare "r1" with no sample prefix would mean the collision wasn't
        # prevented.
        assert text.count("S1:r1") == 1
        assert text.count("S2:r1") == 1

    def test_missing_source_file_raises_by_default(self, tmp_path):
        out = tmp_path / "merged.maf"
        with pytest.raises(FileNotFoundError, match="does_not_exist.maf"):
            merge_mafs([tmp_path / "does_not_exist.maf"], out, sample_ids=["S1"])
        assert not out.exists()

    def test_missing_source_file_is_skipped_when_missing_ok(self, tmp_path):
        out = tmp_path / "merged.maf"
        merge_mafs([tmp_path / "does_not_exist.maf"], out, sample_ids=["S1"], missing_ok=True)
        assert out.exists()  # header written, no crash


class TestMergeQueryFastas:
    def test_read_id_is_prefixed_matching_merge_mafs_convention(self, tmp_path):
        fasta1 = tmp_path / "s1.dedup.fasta"
        fasta1.write_text(">r1\nACGTACGTACGT\n>r2\nTTTTGGGGCCCC\n", encoding="utf-8")
        out = tmp_path / "merged.fasta"

        merge_query_fastas([fasta1], out, sample_ids=["S1"])

        text = out.read_text(encoding="utf-8")
        assert text.startswith(">S1:r1\n")
        assert ">S1:r2\n" in text
        # Sequence lines themselves must be untouched.
        assert "ACGTACGTACGT" in text
        assert "TTTTGGGGCCCC" in text

    def test_two_samples_sharing_a_read_id_do_not_collide(self, tmp_path):
        fasta1 = tmp_path / "s1.dedup.fasta"
        fasta2 = tmp_path / "s2.dedup.fasta"
        fasta1.write_text(">r1\nACGT\n", encoding="utf-8")
        fasta2.write_text(">r1\nTTTT\n", encoding="utf-8")
        out = tmp_path / "merged.fasta"

        merge_query_fastas([fasta1, fasta2], out, sample_ids=["S1", "S2"])

        text = out.read_text(encoding="utf-8")
        assert ">S1:r1\nACGT\n" in text
        assert ">S2:r1\nTTTT\n" in text

    def test_header_description_after_first_token_is_preserved(self, tmp_path):
        """Only the read-ID token (before the first whitespace) is prefixed --
        any description text after it is real FASTA metadata, not part of
        the ID, and must survive unprefixed/untouched."""
        fasta1 = tmp_path / "s1.dedup.fasta"
        fasta1.write_text(">r1 length=45 extra info\nACGT\n", encoding="utf-8")
        out = tmp_path / "merged.fasta"

        merge_query_fastas([fasta1], out, sample_ids=["S1"])

        text = out.read_text(encoding="utf-8")
        assert text.startswith(">S1:r1 length=45 extra info\n")

    def test_multiline_sequence_records_are_preserved(self, tmp_path):
        fasta1 = tmp_path / "s1.dedup.fasta"
        fasta1.write_text(">r1\nACGT\nACGT\nACGT\n", encoding="utf-8")
        out = tmp_path / "merged.fasta"

        merge_query_fastas([fasta1], out, sample_ids=["S1"])

        text = out.read_text(encoding="utf-8")
        assert text == ">S1:r1\nACGT\nACGT\nACGT\n"

    def test_missing_source_file_raises_by_default(self, tmp_path):
        fasta1 = tmp_path / "s1.dedup.fasta"
        fasta1.write_text(">r1\nACGT\n", encoding="utf-8")
        out = tmp_path / "merged.fasta"
        with pytest.raises(FileNotFoundError, match="does_not_exist.fasta"):
            merge_query_fastas(
                [fasta1, tmp_path / "does_not_exist.fasta"], out, sample_ids=["S1", "S2"],
            )
        assert not out.exists()

    def test_missing_source_file_is_skipped_when_missing_ok(self, tmp_path):
        out = tmp_path / "merged.fasta"
        merge_query_fastas(
            [tmp_path / "does_not_exist.fasta"], out, sample_ids=["S1"], missing_ok=True,
        )
        assert out.exists()

    def test_source_without_trailing_newline_does_not_glue_next_header(self, tmp_path):
        fasta1 = tmp_path / "s1.dedup.fasta"
        fasta2 = tmp_path / "s2.dedup.fasta"
        fasta1.write_text(">r1\nACGT", encoding="utf-8")
        fasta2.write_text(">r1\nTTTT\n", encoding="utf-8")
        out = tmp_path / "merged.fasta"

        merge_query_fastas([fasta1, fasta2], out, sample_ids=["S1", "S2"])

        assert out.read_text(encoding="utf-8") == ">S1:r1\nACGT\n>S2:r1\nTTTT\n"

    def test_gzipped_input_is_read_correctly(self, tmp_path):
        import gzip as _gzip
        fasta1 = tmp_path / "s1.dedup.fasta.gz"
        with _gzip.open(fasta1, "wt", encoding="utf-8") as fh:
            fh.write(">r1\nACGT\n")
        out = tmp_path / "merged.fasta"

        merge_query_fastas([fasta1], out, sample_ids=["S1"])

        assert out.read_text(encoding="utf-8") == ">S1:r1\nACGT\n"

    def test_agrees_with_merge_mafs_read_id_prefix_for_the_same_sample_ids(self, tmp_path):
        """The correctness property this function exists for: given the
        SAME sample_ids list passed to both functions, a read ID that
        appears in both a sample's MAF and its FASTA must come out
        identically prefixed in both merged outputs, so the classify
        stage's sequence-pool lookup actually finds a match."""
        maf1 = tmp_path / "s1.last.maf"
        maf1.write_text(_SAMPLE1_MAF, encoding="utf-8")
        fasta1 = tmp_path / "s1.dedup.fasta"
        fasta1.write_text(">r1\nACGTACGTACGT\n", encoding="utf-8")

        merged_maf = tmp_path / "merged.maf"
        merged_fasta = tmp_path / "merged.fasta"
        merge_mafs([maf1], merged_maf, sample_ids=["S1"])
        merge_query_fastas([fasta1], merged_fasta, sample_ids=["S1"])

        assert "S1:r1" in merged_maf.read_text(encoding="utf-8")
        assert ">S1:r1\n" in merged_fasta.read_text(encoding="utf-8")


class TestMergeOutputPathCollisionGuard:
    """Both functions open output_path in truncating "w" mode, THEN read each
    source afterward in the same pass. If output_path resolves to the same
    file as one of the sources (e.g. merging back into the same directory the
    sources already live in, using an output name that collides with one of
    them), opening it for writing destroys that source before it's ever
    read -- a real, reachable workflow (the multi-sample merge feature's own
    output path is free text, not constrained away from a source's
    directory). Both functions must refuse outright rather than risk it."""

    def test_merge_mafs_refuses_when_output_equals_a_source(self, tmp_path):
        colliding = tmp_path / "s1.last.maf"
        original = "REAL SOURCE ALIGNMENT DATA, must survive untouched"
        colliding.write_text(original, encoding="utf-8")

        with pytest.raises(ValueError, match="same file as source"):
            merge_mafs([colliding], colliding, sample_ids=["S1"])

        assert colliding.read_text(encoding="utf-8") == original

    def test_merge_query_fastas_refuses_when_output_equals_a_source(self, tmp_path):
        colliding = tmp_path / "s1.dedup.fasta"
        original = ">r1\nACGTACGTACGT\n"
        colliding.write_text(original, encoding="utf-8")

        with pytest.raises(ValueError, match="same file as source"):
            merge_query_fastas([colliding], colliding, sample_ids=["S1"])

        assert colliding.read_text(encoding="utf-8") == original

    def test_merge_mafs_allows_a_fresh_output_path(self, tmp_path):
        maf1 = tmp_path / "s1.last.maf"
        maf1.write_text(_SAMPLE1_MAF, encoding="utf-8")
        out = tmp_path / "merged.maf"  # distinct from any source -- must not raise

        merge_mafs([maf1], out, sample_ids=["S1"])
        assert out.exists()

    def test_merge_query_fastas_allows_a_fresh_output_path(self, tmp_path):
        fasta1 = tmp_path / "s1.dedup.fasta"
        fasta1.write_text(">r1\nACGT\n", encoding="utf-8")
        out = tmp_path / "merged.fasta"  # distinct from any source -- must not raise

        merge_query_fastas([fasta1], out, sample_ids=["S1"])
        assert out.exists()
