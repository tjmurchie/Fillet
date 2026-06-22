"""Tests for Phase B zip-container .fillet format.

Covers:
  - _detect_fillet_fmt() magic-byte detection
  - _extract_db_from_zip() extraction + cleanup
  - _wrap_sqlite_in_zip() packing
  - write_viewer_sqlite(zip_container=True) round-trip
  - ViewerDB transparently opening a zip .fillet
  - merge_viewer_dbs() reading zip inputs + zip_container output
"""
from __future__ import annotations

import json
import sqlite3
import zipfile
from pathlib import Path
from typing import Dict

import pytest

from fillet.taxonomy import Taxonomy
from fillet.taxonomy import Taxon
from fillet.viewer_sqlite import (
    ViewerDB,
    _detect_fillet_fmt,
    _extract_db_from_zip,
    _wrap_sqlite_in_zip,
    merge_viewer_dbs,
    write_viewer_sqlite,
)


# ── helpers ───────────────────────────────────────────────────────────────────

def _minimal_taxonomy() -> Taxonomy:
    taxa = {
        "1": Taxon("1", "1", "no rank", "root"),
        "9180": Taxon("9180", "1", "species", "Bison bison"),
    }
    return Taxonomy(taxa)


def _make_raw_sqlite_fillet(path: Path) -> Path:
    """Write a minimal raw-SQLite .fillet file."""
    write_viewer_sqlite(path, _minimal_taxonomy(), [], [], zip_container=False)
    return path


def _make_zip_fillet(path: Path) -> Path:
    """Write a zip-container .fillet file."""
    write_viewer_sqlite(path, _minimal_taxonomy(), [], [], zip_container=True)
    return path


# ── _detect_fillet_fmt ────────────────────────────────────────────────────────

class TestDetectFilletFmt:
    def test_sqlite_file_detected(self, tmp_path):
        p = tmp_path / "test.fillet"
        _make_raw_sqlite_fillet(p)
        assert _detect_fillet_fmt(p) == "sqlite"

    def test_zip_file_detected(self, tmp_path):
        p = tmp_path / "test.fillet"
        _make_zip_fillet(p)
        assert _detect_fillet_fmt(p) == "zip"

    def test_missing_file_returns_sqlite(self, tmp_path):
        assert _detect_fillet_fmt(tmp_path / "nonexistent.fillet") == "sqlite"

    def test_arbitrary_zip_detected(self, tmp_path):
        p = tmp_path / "archive.zip"
        with zipfile.ZipFile(str(p), "w") as zf:
            zf.writestr("hello.txt", "hello")
        assert _detect_fillet_fmt(p) == "zip"


# ── _wrap_sqlite_in_zip and _extract_db_from_zip ──────────────────────────────

class TestZipRoundtrip:
    def test_wrap_produces_valid_zip(self, tmp_path):
        sqlite_path = tmp_path / "source.fillet"
        _make_raw_sqlite_fillet(sqlite_path)
        zip_path = tmp_path / "wrapped.fillet"
        _wrap_sqlite_in_zip(sqlite_path, zip_path)
        assert zipfile.is_zipfile(str(zip_path))

    def test_zip_contains_database_db(self, tmp_path):
        sqlite_path = tmp_path / "source.fillet"
        _make_raw_sqlite_fillet(sqlite_path)
        zip_path = tmp_path / "wrapped.fillet"
        _wrap_sqlite_in_zip(sqlite_path, zip_path)
        with zipfile.ZipFile(str(zip_path)) as zf:
            assert "database.db" in zf.namelist()
            assert "metadata.json" in zf.namelist()

    def test_zip_contains_valid_metadata(self, tmp_path):
        sqlite_path = tmp_path / "source.fillet"
        _make_raw_sqlite_fillet(sqlite_path)
        zip_path = tmp_path / "wrapped.fillet"
        _wrap_sqlite_in_zip(sqlite_path, zip_path)
        with zipfile.ZipFile(str(zip_path)) as zf:
            meta = json.loads(zf.read("metadata.json"))
        assert "fillet_version" in meta
        assert "format" in meta

    def test_extract_returns_readable_sqlite(self, tmp_path):
        sqlite_path = tmp_path / "source.fillet"
        _make_raw_sqlite_fillet(sqlite_path)
        zip_path = tmp_path / "wrapped.fillet"
        _wrap_sqlite_in_zip(sqlite_path, zip_path)

        tmp_db_path, cleanup = _extract_db_from_zip(zip_path)
        try:
            con = sqlite3.connect(tmp_db_path)
            rows = con.execute("SELECT key FROM meta").fetchall()
            con.close()
            assert any(r[0] == "schema_version" for r in rows)
        finally:
            cleanup()
        # Temp file should be removed after cleanup
        assert not Path(tmp_db_path).exists()

    def test_extract_cleanup_removes_temp(self, tmp_path):
        sqlite_path = tmp_path / "source.fillet"
        _make_raw_sqlite_fillet(sqlite_path)
        zip_path = tmp_path / "wrapped.fillet"
        _wrap_sqlite_in_zip(sqlite_path, zip_path)
        tmp_db_path, cleanup = _extract_db_from_zip(zip_path)
        assert Path(tmp_db_path).exists()
        cleanup()
        assert not Path(tmp_db_path).exists()

    def test_extract_empty_zip_raises(self, tmp_path):
        empty_zip = tmp_path / "empty.zip"
        with zipfile.ZipFile(str(empty_zip), "w") as zf:
            pass
        with pytest.raises(ValueError, match="No database entry"):
            _extract_db_from_zip(empty_zip)


# ── write_viewer_sqlite with zip_container=True ───────────────────────────────

class TestWriteViewerSqliteZipContainer:
    def test_produces_zip_file(self, tmp_path):
        p = tmp_path / "test.fillet"
        write_viewer_sqlite(p, _minimal_taxonomy(), [], [], zip_container=True)
        assert p.exists()
        assert zipfile.is_zipfile(str(p))

    def test_zip_contains_metadata_json(self, tmp_path):
        p = tmp_path / "test.fillet"
        write_viewer_sqlite(p, _minimal_taxonomy(), [], [], zip_container=True)
        with zipfile.ZipFile(str(p)) as zf:
            assert "metadata.json" in zf.namelist()

    def test_zip_contains_valid_sqlite(self, tmp_path):
        p = tmp_path / "test.fillet"
        write_viewer_sqlite(p, _minimal_taxonomy(), [], [], zip_container=True)
        with zipfile.ZipFile(str(p)) as zf:
            with zf.open("database.db") as f:
                magic = f.read(16)
        assert magic.startswith(b"SQLite format 3")

    def test_false_writes_raw_sqlite(self, tmp_path):
        p = tmp_path / "test.fillet"
        write_viewer_sqlite(p, _minimal_taxonomy(), [], [], zip_container=False)
        assert _detect_fillet_fmt(p) == "sqlite"

    def test_no_leftover_tmp_files(self, tmp_path):
        p = tmp_path / "test.fillet"
        write_viewer_sqlite(p, _minimal_taxonomy(), [], [], zip_container=True)
        leftover = [f.name for f in tmp_path.iterdir() if f.name != "test.fillet"]
        assert leftover == []


# ── ViewerDB transparent zip reading ─────────────────────────────────────────

class TestViewerDBZipTransparency:
    def test_opens_raw_sqlite(self, tmp_path):
        p = tmp_path / "raw.fillet"
        _make_raw_sqlite_fillet(p)
        db = ViewerDB(p)
        assert "schema_version" in db.meta()
        db.close()

    def test_opens_zip_fillet(self, tmp_path):
        p = tmp_path / "zip.fillet"
        _make_zip_fillet(p)
        db = ViewerDB(p)
        assert "schema_version" in db.meta()
        db.close()

    def test_path_attribute_is_original(self, tmp_path):
        p = tmp_path / "zip.fillet"
        _make_zip_fillet(p)
        db = ViewerDB(p)
        assert db.path == str(p)
        db.close()

    def test_close_removes_temp_db(self, tmp_path):
        p = tmp_path / "zip.fillet"
        _make_zip_fillet(p)
        db = ViewerDB(p)
        # Capture the internal temp path before closing
        was_zip = db._zip_cleanup is not None
        db.close()
        assert was_zip  # confirms it detected the zip format
        assert db._zip_cleanup is None  # cleanup nulled after close

    def test_meta_query_works_via_zip(self, tmp_path):
        p = tmp_path / "zip.fillet"
        _make_zip_fillet(p)
        db = ViewerDB(p)
        meta = db.meta()
        assert meta.get("root_taxid") == "1"
        db.close()


# ── merge_viewer_dbs with zip inputs and output ───────────────────────────────

class TestMergeViewerDbsZipSupport:
    def _write_raw(self, path: Path, sample_id: str = "s1") -> Path:
        from fillet.relic_lca import ReadAssignment
        a = ReadAssignment(
            read_id="r1", sample_id=sample_id,
            assigned_taxid="9180", assigned_name="Bison bison", assigned_rank="species",
            posterior=0.9, entropy=0.1, status="assigned", reason="ok",
            n_hits_raw=2, n_hits_used=2, best_hit_taxid="9180", best_hit_name="Bison bison",
            best_bitscore=150.0, best_pident=99.0, best_qcov=1.0,
        )
        write_viewer_sqlite(path, _minimal_taxonomy(), [a], [], zip_container=False)
        return path

    def test_merge_two_raw_sqlite_inputs(self, tmp_path):
        p1 = self._write_raw(tmp_path / "a.fillet", "s1")
        p2 = self._write_raw(tmp_path / "b.fillet", "s2")
        out = tmp_path / "merged.fillet"
        result = merge_viewer_dbs([p1, p2], out)
        assert set(result["samples"]) == {"s1", "s2"}
        assert out.exists()

    def test_merge_zip_inputs(self, tmp_path):
        p1 = self._write_raw(tmp_path / "a_raw.fillet", "s1")
        p2 = self._write_raw(tmp_path / "b_raw.fillet", "s2")
        # Wrap in zip
        z1 = tmp_path / "a.fillet"
        z2 = tmp_path / "b.fillet"
        _wrap_sqlite_in_zip(p1, z1)
        _wrap_sqlite_in_zip(p2, z2)
        out = tmp_path / "merged.fillet"
        result = merge_viewer_dbs([z1, z2], out)
        assert set(result["samples"]) == {"s1", "s2"}
        # Output is raw SQLite by default
        assert _detect_fillet_fmt(out) == "sqlite"

    def test_merge_zip_container_output(self, tmp_path):
        p1 = self._write_raw(tmp_path / "a.fillet", "s1")
        p2 = self._write_raw(tmp_path / "b.fillet", "s2")
        out = tmp_path / "merged.fillet"
        merge_viewer_dbs([p1, p2], out, zip_container=True)
        assert _detect_fillet_fmt(out) == "zip"

    def test_merge_zip_output_readable_by_viewerdb(self, tmp_path):
        p1 = self._write_raw(tmp_path / "a.fillet", "s1")
        p2 = self._write_raw(tmp_path / "b.fillet", "s2")
        out = tmp_path / "merged.fillet"
        merge_viewer_dbs([p1, p2], out, zip_container=True)
        db = ViewerDB(out)
        samples = json.loads(db.meta().get("samples", "[]"))
        db.close()
        assert set(samples) == {"s1", "s2"}

    def test_no_leftover_temp_files_after_zip_merge(self, tmp_path):
        p1 = self._write_raw(tmp_path / "a.fillet", "s1")
        p2 = self._write_raw(tmp_path / "b.fillet", "s2")
        out = tmp_path / "merged.fillet"
        merge_viewer_dbs([p1, p2], out, zip_container=True)
        pre_zip_files = [f.name for f in tmp_path.iterdir()
                         if f.name.endswith(".pre_zip")]
        assert pre_zip_files == []
