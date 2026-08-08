"""Tests for `fillet read-fate --rebuild-ledger` (cli.cmd_read_fate),
read-fate ledger plan Phase 6."""
from __future__ import annotations

import csv
import gzip
import sqlite3

import pytest

from fillet.cli import build_parser, cmd_read_fate


def _parse(argv):
    return build_parser().parse_args(argv)


def _make_run(tmp_path, sample_id="s1"):
    prep_dir = tmp_path / "RunData" / sample_id / "preprocessing"
    analyses_dir = tmp_path / "Analyses" / sample_id
    lib_dir = tmp_path / "Libraries"
    prep_dir.mkdir(parents=True)
    analyses_dir.mkdir(parents=True)
    lib_dir.mkdir(parents=True, exist_ok=True)
    sqlite3.connect(str(lib_dir / f"{sample_id}.fillet")).close()
    return prep_dir, analyses_dir


def _write_fasta(path, records):
    with path.open("w", encoding="utf-8") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")


def _write_assignments(path, rows):
    cols = ["read_id", "sample_id", "assigned_taxid", "assigned_name", "status", "read_sequence"]
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})


def test_rebuild_ledger_with_explicit_sample(tmp_path, capsys):
    prep_dir, analyses_dir = _make_run(tmp_path)
    _write_fasta(prep_dir / "s1.trimmed.fasta", [("r1", "AAAA"), ("r2", "CCCC")])
    _write_fasta(prep_dir / "s1.dedup.fasta", [("r1", "AAAA")])
    _write_assignments(analyses_dir / "s1.read_assignments.tsv", [
        {"read_id": "r1", "sample_id": "s1", "assigned_taxid": "9606",
         "assigned_name": "Homo sapiens", "status": "assigned", "read_sequence": "AAAA"},
    ])

    args = _parse(["read-fate", str(tmp_path), "--sample", "s1", "--rebuild-ledger"])
    rc = cmd_read_fate(args)
    assert rc == 0

    ledger_path = analyses_dir / "s1.read_ledger.csv.gz"
    assert ledger_path.exists()
    with gzip.open(ledger_path, "rt", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert {r["read_id"] for r in rows} == {"r1", "r2"}

    err = capsys.readouterr().err
    assert "s1" in err
    assert "2 rows" in err.replace(",", "")


def test_rebuild_ledger_discovers_all_samples_when_no_sample_given(tmp_path, capsys):
    for sid in ("sA", "sB"):
        prep_dir, analyses_dir = _make_run(tmp_path, sid)
        _write_fasta(prep_dir / f"{sid}.dedup.fasta", [("r1", "AAAA")])
        _write_assignments(analyses_dir / f"{sid}.read_assignments.tsv", [
            {"read_id": "r1", "sample_id": sid, "assigned_taxid": "9606",
             "assigned_name": "Homo sapiens", "status": "assigned", "read_sequence": "AAAA"},
        ])

    args = _parse(["read-fate", str(tmp_path), "--rebuild-ledger"])
    rc = cmd_read_fate(args)
    assert rc == 0
    assert (tmp_path / "Analyses" / "sA" / "sA.read_ledger.csv.gz").exists()
    assert (tmp_path / "Analyses" / "sB" / "sB.read_ledger.csv.gz").exists()


def test_rebuild_ledger_no_samples_found_errors_cleanly(tmp_path, capsys):
    args = _parse(["read-fate", str(tmp_path), "--rebuild-ledger"])
    rc = cmd_read_fate(args)
    assert rc == 1
    assert "no samples found" in capsys.readouterr().err.lower()


def test_rebuild_ledger_rejects_fillet_file_path(tmp_path):
    fillet_path = tmp_path / "s1.fillet"
    sqlite3.connect(str(fillet_path)).close()
    args = _parse(["read-fate", str(fillet_path), "--rebuild-ledger"])
    rc = cmd_read_fate(args)
    assert rc == 1


def test_rebuild_ledger_full_tier(tmp_path):
    prep_dir, analyses_dir = _make_run(tmp_path)
    _write_fasta(prep_dir / "s1.dedup.fasta", [("r1", "AAAA")])
    _write_assignments(analyses_dir / "s1.read_assignments.tsv", [
        {"read_id": "r1", "sample_id": "s1", "assigned_taxid": "9606",
         "assigned_name": "Homo sapiens", "status": "assigned", "read_sequence": "AAAA"},
    ])
    args = _parse([
        "read-fate", str(tmp_path), "--sample", "s1", "--rebuild-ledger",
        "--ledger-tier", "full", "--ledger-format", "tsv",
    ])
    rc = cmd_read_fate(args)
    assert rc == 0
    ledger_path = analyses_dir / "s1.read_ledger.tsv"
    assert ledger_path.exists()
    header = ledger_path.read_text(encoding="utf-8").splitlines()[0]
    assert "alignment_evidence_json" in header


def test_rebuild_ledger_continues_past_per_sample_failure(tmp_path, capsys, monkeypatch):
    """One sample failing must not stop the others -- reported per-sample
    with a non-zero exit code, not a crash."""
    prep_dir, analyses_dir = _make_run(tmp_path, "sGood")
    _write_fasta(prep_dir / "sGood.dedup.fasta", [("r1", "AAAA")])
    _write_assignments(analyses_dir / "sGood.read_assignments.tsv", [
        {"read_id": "r1", "sample_id": "sGood", "assigned_taxid": "9606",
         "assigned_name": "Homo sapiens", "status": "assigned", "read_sequence": "AAAA"},
    ])
    _make_run(tmp_path, "sBad")  # no dedup.fasta/assignments at all -- build_ledger degrades to 0 rows, not an error

    import fillet.read_ledger as _rl
    real_rebuild = _rl.rebuild_ledger

    def _flaky(outdir, sample_id, **kwargs):
        if sample_id == "sBad":
            raise RuntimeError("simulated failure")
        return real_rebuild(outdir, sample_id, **kwargs)

    # cmd_read_fate does `from .read_ledger import rebuild_ledger` inside the
    # branch at call time, so patching the read_ledger module attribute is
    # what actually takes effect here.
    monkeypatch.setattr(_rl, "rebuild_ledger", _flaky)

    args = _parse(["read-fate", str(tmp_path), "--rebuild-ledger"])
    rc = cmd_read_fate(args)
    assert rc == 1
    err = capsys.readouterr().err
    assert "sGood" in err
    assert "sBad" in err and "FAILED" in err
    assert (tmp_path / "Analyses" / "sGood" / "sGood.read_ledger.csv.gz").exists()
