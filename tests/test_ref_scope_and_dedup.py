"""Tests for ref-scope filtering, taxid extraction from FASTA, and batch-status enhancements."""
from __future__ import annotations

import json
import tempfile
from pathlib import Path
from unittest.mock import patch

import pytest

from fillet.builddb import (
    filter_fasta_by_scope,
    extract_taxids_from_fasta,
    _header_matches_scope,
)
from fillet.cli import _fmt_elapsed, _parse_iso_ts


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with open(path, "w") as fh:
        for hdr, seq in records:
            fh.write(f">{hdr}\n{seq}\n")


# ---------------------------------------------------------------------------
# _header_matches_scope
# ---------------------------------------------------------------------------

def test_scope_organelle_mitochondria():
    assert _header_matches_scope(">nc_012920 mitochondrion complete genome", "organelle")

def test_scope_organelle_nc_accession():
    """NC_ accession (bacterial genome) must pass organelle scope."""
    assert _header_matches_scope(">nc_000913.3 escherichia coli k12 complete genome", "organelle")

def test_scope_organelle_chloroplast():
    assert _header_matches_scope(">seq1 chloroplast genome", "organelle")

def test_scope_organelle_nuclear_fails():
    """A nuclear chromosome should NOT pass organelle scope."""
    assert not _header_matches_scope(">chr1 homo sapiens chromosome 1 partial", "organelle")

def test_scope_markers_16s():
    assert _header_matches_scope(">ab123456 16s rrna partial", "markers")

def test_scope_markers_coi():
    assert _header_matches_scope(">ku123 coi gene partial cds", "markers")

def test_scope_markers_its():
    assert _header_matches_scope(">jq123456 internal transcribed spacer 1", "markers")

def test_scope_markers_cytb():
    assert _header_matches_scope(">af123 cytochrome b gene", "markers")

def test_scope_markers_nuclear_fails():
    """A whole nuclear genome header should NOT pass markers scope."""
    assert not _header_matches_scope(">cm001234 mus musculus chromosome 4", "markers")

def test_scope_organelle_plus_markers_either():
    """organelle+markers should match either keyword set."""
    assert _header_matches_scope(">seq1 16s rrna gene", "organelle+markers")
    assert _header_matches_scope(">seq2 mitochondrion genome", "organelle+markers")

def test_scope_all_passes_everything():
    assert _header_matches_scope(">random chromosome scaffold whatnot", "all")


# ---------------------------------------------------------------------------
# filter_fasta_by_scope
# ---------------------------------------------------------------------------

def test_filter_scope_all_is_noop(tmp_path):
    fa = tmp_path / "test.fa"
    _write_fasta(fa, [
        ("seq1 nuclear chromosome", "ACGT" * 25),
        ("seq2 mitochondrion", "TTTT" * 25),
    ])
    stats = filter_fasta_by_scope(fa, "all", verbose=False)
    assert stats["n_in"] == 2
    assert stats["n_kept"] == 2
    assert stats["n_removed"] == 0


def test_filter_scope_organelle_keeps_mito_removes_nuclear(tmp_path):
    fa = tmp_path / "test.fa"
    _write_fasta(fa, [
        ("seq1 mitochondrion complete genome taxid=9999", "ACGT" * 25),
        ("seq2 chromosome 1 complete taxid=9999", "TTTT" * 25),
        ("NC_012920 bacteria genome", "GGGG" * 25),
    ])
    stats = filter_fasta_by_scope(fa, "organelle", verbose=False)
    assert stats["n_in"] == 3
    assert stats["n_kept"] == 2    # mito + NC_ pass
    assert stats["n_removed"] == 1  # nuclear chromosome removed

    # Verify file content
    kept_headers = [line.strip() for line in open(fa) if line.startswith(">")]
    assert any("mitochondrion" in h for h in kept_headers)
    assert any("NC_012920" in h for h in kept_headers)
    assert not any("chromosome 1" in h for h in kept_headers)


def test_filter_scope_markers_keeps_16s_removes_genome(tmp_path):
    fa = tmp_path / "test.fa"
    _write_fasta(fa, [
        ("seq1 16s rrna gene partial", "ACGT" * 25),
        ("seq2 full genome", "TTTT" * 25),
        ("seq3 coi gene taxid=1234", "GGGG" * 25),
    ])
    stats = filter_fasta_by_scope(fa, "markers", verbose=False)
    assert stats["n_kept"] == 2   # 16S + COI
    assert stats["n_removed"] == 1  # full genome


def test_filter_scope_organelle_plus_markers(tmp_path):
    fa = tmp_path / "test.fa"
    _write_fasta(fa, [
        ("seq1 chloroplast genome", "ACGT" * 25),
        ("seq2 rbcl gene", "TTTT" * 25),
        ("seq3 random nuclear scaffold", "GGGG" * 25),
    ])
    stats = filter_fasta_by_scope(fa, "organelle+markers", verbose=False)
    assert stats["n_kept"] == 2
    assert stats["n_removed"] == 1


def test_filter_scope_stats_sum(tmp_path):
    """n_in == n_kept + n_removed."""
    fa = tmp_path / "test.fa"
    _write_fasta(fa, [
        ("seq1 mitochondrion", "A" * 100),
        ("seq2 chromosome scaffold", "T" * 100),
        ("seq3 16s rrna", "G" * 100),
        ("seq4 random gene", "C" * 100),
    ])
    stats = filter_fasta_by_scope(fa, "organelle+markers", verbose=False)
    assert stats["n_in"] == stats["n_kept"] + stats["n_removed"]


# ---------------------------------------------------------------------------
# extract_taxids_from_fasta
# ---------------------------------------------------------------------------

def test_extract_taxids_pipe_format(tmp_path):
    """Handles >accession|taxid:XXXX blastdbcmd format."""
    fa = tmp_path / "test.fa"
    fa.write_text(
        ">AC123.1|taxid:9999 Urocitellus parryii\nACGTACGT\n"
        ">AC456.1|taxid:1286181 some bacterium\nTTTT\n"
    )
    taxids = extract_taxids_from_fasta(fa)
    assert taxids == {"9999", "1286181"}


def test_extract_taxids_eq_format(tmp_path):
    """Handles >anything taxid=XXXX alternate tag."""
    fa = tmp_path / "test.fa"
    fa.write_text(
        ">seq1 taxid=9999 ground squirrel\nACGT\n"
        ">seq2 taxid=584 Haemophilus influenzae\nTTTT\n"
    )
    taxids = extract_taxids_from_fasta(fa)
    assert taxids == {"9999", "584"}


def test_extract_taxids_mixed_formats(tmp_path):
    """Handles a mix of both header formats."""
    fa = tmp_path / "test.fa"
    fa.write_text(
        ">AC123|taxid:9999 species A\nACGT\n"
        ">seq2 taxid=1234 species B\nTTTT\n"
        ">seq3 no taxid here\nGGGG\n"
    )
    taxids = extract_taxids_from_fasta(fa)
    assert taxids == {"9999", "1234"}


def test_extract_taxids_deduplicates(tmp_path):
    """Multiple sequences with same taxid return it once."""
    fa = tmp_path / "test.fa"
    fa.write_text(
        ">seq1 taxid=9999 seq A\nACGT\n"
        ">seq2 taxid=9999 seq B\nTTTT\n"
        ">seq3 taxid=9999 seq C\nGGGG\n"
    )
    taxids = extract_taxids_from_fasta(fa)
    assert taxids == {"9999"}


def test_extract_taxids_empty_file(tmp_path):
    fa = tmp_path / "empty.fa"
    fa.write_text("")
    assert extract_taxids_from_fasta(fa) == set()


def test_extract_taxids_no_taxid_headers(tmp_path):
    """File with no taxid annotations returns empty set."""
    fa = tmp_path / "notaxid.fa"
    fa.write_text(">seq1 some description\nACGT\n>seq2 another\nTTTT\n")
    assert extract_taxids_from_fasta(fa) == set()


# ---------------------------------------------------------------------------
# batch-status: elapsed time helpers
# ---------------------------------------------------------------------------

def test_fmt_elapsed_minutes():
    assert _fmt_elapsed("2026-05-22T08:00:00", "2026-05-22T08:05:30") == "5m30s"


def test_fmt_elapsed_hours():
    assert _fmt_elapsed("2026-05-22T08:00:00", "2026-05-22T10:15:00") == "2h15m"


def test_fmt_elapsed_missing_input():
    assert _fmt_elapsed("", "2026-05-22T10:00:00") == ""
    assert _fmt_elapsed("2026-05-22T08:00:00", "") == ""


def test_parse_iso_ts_valid():
    ts = _parse_iso_ts("2026-05-22T08:30:00")
    assert ts is not None
    assert ts > 0


def test_parse_iso_ts_invalid():
    assert _parse_iso_ts("not-a-date") is None
    assert _parse_iso_ts("") is None


# ---------------------------------------------------------------------------
# cmd_batch_status: integration smoke test
# ---------------------------------------------------------------------------

def test_cmd_batch_status_reads_progress(tmp_path, capsys):
    """cmd_batch_status correctly reads batch_progress.json and prints a table."""
    from fillet.cli import cmd_batch_status
    import argparse

    progress = {
        "Sample_A": {
            "status": "complete",
            "started_at": "2026-05-22T08:00:00",
            "completed_at": "2026-05-22T09:30:00",
            "sqlite": str(tmp_path / "Sample_A.viewer.sqlite"),
        },
        "Sample_B": {
            "status": "failed",
            "started_at": "2026-05-22T09:00:00",
            "failed_at": "2026-05-22T09:05:00",
            "error": "blastdbcmd not found",
            "outdir": str(tmp_path / "01_Sample_B"),
        },
        "Sample_C": {
            "status": "pending",
        },
    }
    (tmp_path / "batch_progress.json").write_text(json.dumps(progress))

    args = argparse.Namespace(outdir=str(tmp_path))
    rc = cmd_batch_status(args)
    assert rc == 0

    out = capsys.readouterr().out
    assert "Sample_A" in out
    assert "complete" in out
    assert "Sample_B" in out
    assert "failed" in out
    assert "blastdbcmd" in out   # error summary shown
    assert "1h30m" in out        # elapsed time for Sample_A


# ---------------------------------------------------------------------------
# infer_sample_id
# ---------------------------------------------------------------------------

def test_infer_sample_id_strips_outfmt6():
    from fillet.cli import infer_sample_id
    assert infer_sample_id("/data/sample_A.outfmt6") == "sample_A"


def test_infer_sample_id_strips_gz_outfmt6():
    from fillet.cli import infer_sample_id
    assert infer_sample_id("/data/sample_B.outfmt6.gz") == "sample_B"


def test_infer_sample_id_strips_blasttab():
    from fillet.cli import infer_sample_id
    assert infer_sample_id("runs/lib001.blasttab.gz") == "lib001"


def test_infer_sample_id_unknown_extension_uses_stem():
    from fillet.cli import infer_sample_id
    assert infer_sample_id("run.maf") == "run"


def test_infer_sample_id_bare_name():
    from fillet.cli import infer_sample_id
    assert infer_sample_id("sample_C") == "sample_C"


# ---------------------------------------------------------------------------
# _sample_roles
# ---------------------------------------------------------------------------

def test_sample_roles_extracts_role_column():
    from fillet.cli import _sample_roles
    sheet = {"s1": {"role": "blank"}, "s2": {"role": "sample"}}
    roles = _sample_roles(sheet)
    assert roles["s1"] == "blank"
    assert roles["s2"] == "sample"


def test_sample_roles_fallback_to_type_column():
    from fillet.cli import _sample_roles
    sheet = {"s1": {"type": "negative"}}
    roles = _sample_roles(sheet)
    assert roles["s1"] == "negative"


def test_sample_roles_default_is_sample():
    from fillet.cli import _sample_roles
    sheet = {"s1": {}}  # no role/type columns
    roles = _sample_roles(sheet)
    assert roles["s1"] == "sample"


# ---------------------------------------------------------------------------
# _read_depth_file
# ---------------------------------------------------------------------------

def test_read_depth_file_none_returns_empty():
    from fillet.cli import _read_depth_file
    assert _read_depth_file(None) == {}


def test_read_depth_file_parses_total_reads(tmp_path):
    from fillet.cli import _read_depth_file
    f = tmp_path / "depth.tsv"
    f.write_text("sample_id\ttotal_reads\ns1\t1000\ns2\t500\n")
    result = _read_depth_file(str(f))
    assert result["s1"] == 1000
    assert result["s2"] == 500


def test_read_depth_file_accepts_reads_column(tmp_path):
    from fillet.cli import _read_depth_file
    f = tmp_path / "depth.tsv"
    f.write_text("sample_id\treads\ns1\t2000\n")
    result = _read_depth_file(str(f))
    assert result["s1"] == 2000


def test_read_depth_file_skips_non_numeric(tmp_path):
    from fillet.cli import _read_depth_file
    f = tmp_path / "depth.tsv"
    f.write_text("sample_id\ttotal_reads\ns1\tnot_a_number\n")
    result = _read_depth_file(str(f))
    assert "s1" not in result


# ---------------------------------------------------------------------------
# _read_tsv
# ---------------------------------------------------------------------------

def test_read_tsv_returns_list_of_dicts(tmp_path):
    from fillet.cli import _read_tsv
    f = tmp_path / "data.tsv"
    f.write_text("col1\tcol2\nfoo\tbar\nbaz\tqux\n", encoding="utf-8")
    rows = _read_tsv(str(f))
    assert len(rows) == 2
    assert rows[0]["col1"] == "foo"
    assert rows[1]["col2"] == "qux"


def test_read_tsv_empty_file_returns_empty(tmp_path):
    from fillet.cli import _read_tsv
    f = tmp_path / "empty.tsv"
    f.write_text("col1\tcol2\n", encoding="utf-8")
    rows = _read_tsv(str(f))
    assert rows == []


# ---------------------------------------------------------------------------
# _progress_groups
# ---------------------------------------------------------------------------

def test_progress_groups_yields_all_items_verbose_false():
    from fillet.cli import _progress_groups
    groups = [("r1", [1, 2]), ("r2", [3])]
    result = list(_progress_groups(iter(groups), sid="s1", verbose=False))
    assert result == groups


def test_progress_groups_yields_all_items_verbose_true(capsys):
    from fillet.cli import _progress_groups
    groups = [("r1", [1])] * 15
    result = list(_progress_groups(iter(groups), sid="s1", verbose=True, interval=10))
    assert len(result) == 15
