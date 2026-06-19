"""Tests for fillet.batch — BatchProgress state machine and directory naming."""
from __future__ import annotations

import json
import time
from pathlib import Path

import pytest

from fillet.batch import BatchProgress, _numbered_dir


# ── _numbered_dir ────────────────────────────────────────────────────────────

class TestNumberedDir:
    def test_single_digit_total(self):
        # minimum width is 2, so total=9 → width=max(2,1)=2 → "01_..."
        assert _numbered_dir(1, 9, "SampleA") == "01_SampleA"

    def test_two_digit_total(self):
        assert _numbered_dir(1, 10, "SampleA") == "01_SampleA"
        assert _numbered_dir(10, 10, "SampleA") == "10_SampleA"

    def test_three_digit_total(self):
        assert _numbered_dir(7, 100, "Lib7") == "007_Lib7"
        assert _numbered_dir(100, 100, "Lib7") == "100_Lib7"

    def test_slash_replaced(self):
        result = _numbered_dir(1, 5, "A/B")
        assert "/" not in result
        assert result == "01_A_B"

    def test_backslash_replaced(self):
        result = _numbered_dir(1, 5, r"A\B")
        assert "\\" not in result

    def test_space_replaced(self):
        result = _numbered_dir(1, 5, "Sample 01")
        assert " " not in result
        assert result == "01_Sample_01"

    def test_zero_padding_width(self):
        # total=99 → width=max(2,2)=2
        assert _numbered_dir(3, 99, "X") == "03_X"
        # total=100 → width=max(2,3)=3
        assert _numbered_dir(3, 100, "X") == "003_X"

    def test_minimum_width_two(self):
        # total=1 → len("1")=1 → max(2,1)=2 → zero-padded to 2
        assert _numbered_dir(1, 1, "Solo") == "01_Solo"


# ── BatchProgress ────────────────────────────────────────────────────────────

class TestBatchProgress:
    def test_default_status_is_pending(self, tmp_path):
        bp = BatchProgress(tmp_path / "batch_progress.json")
        assert bp.status("lib1") == "pending"
        assert bp.status("nonexistent") == "pending"

    def test_set_status_persists(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("lib1", "running", started_at="2026-01-01T00:00:00")

        # Reload from disk
        bp2 = BatchProgress(p)
        assert bp2.status("lib1") == "running"

    def test_set_status_progression(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("lib1", "pending")
        bp.set_status("lib1", "running")
        bp.set_status("lib1", "complete")
        assert bp.status("lib1") == "complete"

    def test_set_status_kwargs_stored(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("lib2", "failed", error="timeout", failed_at="2026-01-01T12:00:00")
        raw = json.loads(p.read_text())
        assert raw["lib2"]["error"] == "timeout"
        assert raw["lib2"]["failed_at"] == "2026-01-01T12:00:00"

    def test_sample_outdir(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("lib3", "running", outdir="/results/01_lib3")
        assert bp.sample_outdir("lib3") == "/results/01_lib3"

    def test_sample_outdir_missing(self, tmp_path):
        bp = BatchProgress(tmp_path / "batch_progress.json")
        assert bp.sample_outdir("doesnotexist") is None

    def test_summary_counts(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("lib1", "complete")
        bp.set_status("lib2", "complete")
        bp.set_status("lib3", "failed")
        bp.set_status("lib4", "running")

        s = bp.summary()
        assert s["complete"] == 2
        assert s["failed"] == 1
        assert s["running"] == 1
        assert s.get("pending", 0) == 0

    def test_summary_empty(self, tmp_path):
        bp = BatchProgress(tmp_path / "batch_progress.json")
        s = bp.summary()
        assert all(v == 0 for v in s.values())

    def test_load_existing_json(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        p.write_text(json.dumps({
            "libA": {"status": "complete", "outdir": "/foo"},
            "libB": {"status": "failed", "error": "boom"},
        }), encoding="utf-8")

        bp = BatchProgress(p)
        assert bp.status("libA") == "complete"
        assert bp.status("libB") == "failed"
        assert bp.sample_outdir("libA") == "/foo"

    def test_corrupt_json_graceful(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        p.write_text("{ invalid json !!!}", encoding="utf-8")
        # Should not raise — empty state
        bp = BatchProgress(p)
        assert bp.status("lib1") == "pending"

    def test_overwrites_field_on_update(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("lib1", "running", outdir="/old")
        bp.set_status("lib1", "complete", outdir="/new")
        assert bp.sample_outdir("lib1") == "/new"
        assert bp.status("lib1") == "complete"

    def test_multiple_libs_independent(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("A", "complete")
        bp.set_status("B", "running")
        bp.set_status("C", "pending")

        assert bp.status("A") == "complete"
        assert bp.status("B") == "running"
        assert bp.status("C") == "pending"

    def test_json_file_created_on_first_save(self, tmp_path):
        p = tmp_path / "subdir" / "batch_progress.json"
        bp = BatchProgress(p)
        assert not p.exists()
        bp.set_status("lib1", "running")
        assert p.exists()

    def test_status_with_extra_fields_preserved(self, tmp_path):
        p = tmp_path / "batch_progress.json"
        bp = BatchProgress(p)
        bp.set_status("lib1", "complete", sqlite="/out/lib1.sqlite", taxa_with_reads=42)

        bp2 = BatchProgress(p)
        raw = json.loads(p.read_text())
        assert raw["lib1"]["sqlite"] == "/out/lib1.sqlite"
        assert raw["lib1"]["taxa_with_reads"] == 42

    def test_get_field_returns_stored_value(self, tmp_path):
        bp = BatchProgress(tmp_path / "p.json")
        bp.set_status("lib1", "complete", taxa_with_reads=17)
        assert bp.get_field("lib1", "taxa_with_reads") == 17

    def test_get_field_returns_none_for_missing_lib(self, tmp_path):
        bp = BatchProgress(tmp_path / "p.json")
        assert bp.get_field("doesnotexist", "taxa_with_reads") is None

    def test_get_field_returns_none_for_missing_field(self, tmp_path):
        bp = BatchProgress(tmp_path / "p.json")
        bp.set_status("lib1", "running")
        assert bp.get_field("lib1", "no_such_field") is None
