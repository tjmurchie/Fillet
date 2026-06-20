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


# ── batchmeta: merged_sample + sample_type columns ───────────────────────────

class TestBatchmetaNewColumns:
    def _make_row(self, **kwargs):
        base = {
            "library_id": "L1", "sample_id": "S1", "batch_id": "",
            "platform": "NextSeq1000", "sequencing_type": "PE",
            "library_type": "shotgun", "r1_path": "", "r2_path": "",
            "sample_age_type": "ancient", "material_type": "sediment",
            "material_category": "", "is_control": "FALSE", "control_type": "",
            "age_bp": "", "age_uncertainty": "", "site_name": "", "context": "",
            "latitude": "", "longitude": "", "country": "", "region": "",
            "group": "", "notes": "", "include": "TRUE",
        }
        base.update(kwargs)
        return base

    def _load_row(self, tmp_path, **kwargs):
        import csv
        row = self._make_row(**kwargs)
        tsv = tmp_path / "meta.tsv"
        with open(tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(row.keys()), delimiter="\t")
            w.writeheader()
            w.writerow(row)
        from fillet.batchmeta import load_batch_metadata
        samples = load_batch_metadata(tsv)
        assert len(samples) == 1
        return samples[0]

    def test_merged_sample_parsed(self, tmp_path):
        s = self._load_row(tmp_path, merged_sample="MyGroup", library_id="L1")
        assert s["merged_sample"] == "MyGroup"

    def test_merged_sample_blank_is_none(self, tmp_path):
        s = self._load_row(tmp_path, merged_sample="", library_id="L1")
        assert s["merged_sample"] is None

    def test_sample_type_explicit(self, tmp_path):
        s = self._load_row(tmp_path, sample_type="extraction_blank", library_id="L1")
        assert s["sample_type"] == "extraction_blank"

    def test_sample_type_inferred_from_control_type(self, tmp_path):
        s = self._load_row(tmp_path, is_control="TRUE",
                           control_type="field_negative", library_id="L1")
        assert s["sample_type"] == "field_blank"

    def test_sample_type_default_for_non_control(self, tmp_path):
        s = self._load_row(tmp_path, is_control="FALSE", control_type="", library_id="L1")
        assert s["sample_type"] == "sample"

    def test_get_merged_groups_groups_by_name(self, tmp_path):
        import csv
        rows = [
            {**self._make_row(library_id="L1", merged_sample="G1")},
            {**self._make_row(library_id="L2", merged_sample="G1")},
            {**self._make_row(library_id="L3", merged_sample="G2")},
            {**self._make_row(library_id="L4", merged_sample="")},
        ]
        tsv = tmp_path / "meta.tsv"
        with open(tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        from fillet.batchmeta import load_batch_metadata, get_merged_groups
        samples = load_batch_metadata(tsv)
        groups = get_merged_groups(samples)
        assert set(groups.keys()) == {"G1", "G2"}
        assert [s["library_id"] for s in groups["G1"]] == ["L1", "L2"]
        assert [s["library_id"] for s in groups["G2"]] == ["L3"]

    def test_validate_rejects_unknown_sample_type(self, tmp_path):
        import csv
        row = self._make_row(library_id="L1", sample_type="garbage")
        # sample_type gets stored verbatim when explicitly provided
        tsv = tmp_path / "meta.tsv"
        with open(tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(row.keys()), delimiter="\t")
            w.writeheader()
            w.writerow(row)
        from fillet.batchmeta import load_batch_metadata, validate_batch_metadata
        samples = load_batch_metadata(tsv)
        errors = validate_batch_metadata(samples)
        assert any("unknown sample_type" in e for e in errors)


# ── merge_mafs ───────────────────────────────────────────────────────────────

class TestMergeMAFs:
    _MAF_A = """\
# MAF from sample A
a score=100
s ref_seq1  0 10 + 100 ACGT ACGT AC
s read001   0 10 + 10  ACGT ACGT AC

a score=80
s ref_seq2  5 8  + 100 TTTTTTTT
s read002   0 8  + 8   TTTTTTTT

"""
    _MAF_B = """\
# MAF from sample B
a score=90
s ref_seq1  0 10 + 100 ACGT ACGT AC
s read001   0 10 + 10  ACGT ACGT AC

"""

    def _write_maf(self, path: Path, content: str) -> None:
        path.write_text(content)

    def test_basic_merge_produces_output(self, tmp_path):
        a = tmp_path / "a.maf"
        b = tmp_path / "b.maf"
        self._write_maf(a, self._MAF_A)
        self._write_maf(b, self._MAF_B)
        out = tmp_path / "merged.maf"
        from fillet.align import merge_mafs
        result = merge_mafs([a, b], out, sample_ids=["sA", "sB"])
        assert result == out
        assert out.exists()

    def test_merge_prefixes_query_names(self, tmp_path):
        a = tmp_path / "a.maf"
        b = tmp_path / "b.maf"
        self._write_maf(a, self._MAF_A)
        self._write_maf(b, self._MAF_B)
        out = tmp_path / "merged.maf"
        from fillet.align import merge_mafs
        merge_mafs([a, b], out, sample_ids=["sA", "sB"])
        content = out.read_text()
        assert "sA:read001" in content
        assert "sB:read001" in content

    def test_merge_preserves_all_blocks(self, tmp_path):
        a = tmp_path / "a.maf"
        b = tmp_path / "b.maf"
        self._write_maf(a, self._MAF_A)
        self._write_maf(b, self._MAF_B)
        out = tmp_path / "merged.maf"
        from fillet.align import merge_mafs
        merge_mafs([a, b], out, sample_ids=["sA", "sB"])
        content = out.read_text()
        # 2 blocks from A + 1 from B = 3 total
        assert content.count("a score=") == 3

    def test_merge_skips_missing_file(self, tmp_path):
        a = tmp_path / "a.maf"
        self._write_maf(a, self._MAF_A)
        missing = tmp_path / "missing.maf"
        out = tmp_path / "merged.maf"
        from fillet.align import merge_mafs
        merge_mafs([a, missing], out, sample_ids=["sA", "sMissing"])
        assert out.exists()
        content = out.read_text()
        assert "sA:read001" in content
        # sMissing not in output
        assert "sMissing:" not in content

    def test_merge_infers_ids_from_stems(self, tmp_path):
        a = tmp_path / "sampleA.maf"
        b = tmp_path / "sampleB.maf"
        self._write_maf(a, self._MAF_A)
        self._write_maf(b, self._MAF_B)
        out = tmp_path / "merged.maf"
        from fillet.align import merge_mafs
        merge_mafs([a, b], out)
        content = out.read_text()
        assert "sampleA:read001" in content or "sampleA:" in content
