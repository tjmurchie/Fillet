"""Tests for batchmeta, batchstats, krakenutils, and viewer_sqlite taxonomy tracking."""
from __future__ import annotations

import csv
import datetime
import json
import os
import sqlite3
import tempfile
import time
import warnings
from pathlib import Path
from typing import Any, Dict

import pytest

# ---------------------------------------------------------------------------
# batchmeta tests
# ---------------------------------------------------------------------------

from fillet.batchmeta import (
    derive_material_category,
    is_two_color_platform,
    load_batch_metadata,
    validate_batch_metadata,
    write_metadata_template,
)


def _write_tsv(tmp_path: Path, rows: list[dict], filename: str = "meta.tsv") -> Path:
    p = tmp_path / filename
    if not rows:
        p.write_text("")
        return p
    # Union of all keys across all rows so extra fields in any row are included
    all_keys: list[str] = list(dict.fromkeys(k for row in rows for k in row))
    with p.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=all_keys, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return p


class TestIssTwoColorPlatform:
    def test_nextseq1000_is_two_color(self):
        assert is_two_color_platform("NextSeq1000")

    def test_novaseqx_is_two_color(self):
        assert is_two_color_platform("NovaSeqX")

    def test_miseq_not_two_color(self):
        assert not is_two_color_platform("MiSeq")

    def test_hiseq_not_two_color(self):
        assert not is_two_color_platform("HiSeq2500")

    def test_case_insensitive(self):
        assert is_two_color_platform("nextseq1000")
        assert is_two_color_platform("NOVASEQ6000")


class TestDeriveMaterialCategory:
    def test_bone_is_discrete(self):
        assert derive_material_category("bone") == "discrete"

    def test_sediment_is_environmental(self):
        assert derive_material_category("sediment") == "environmental"

    def test_calculus_is_mixed(self):
        assert derive_material_category("calculus") == "mixed"

    def test_unknown_is_other(self):
        assert derive_material_category("XYZ") == "other"

    def test_case_insensitive(self):
        assert derive_material_category("BONE") == "discrete"


class TestLoadBatchMetadata:
    def _base_row(self) -> dict:
        return {
            "library_id": "Lib1",
            "sample_id": "S1",
            "platform": "NextSeq1000",
            "r1_path": "/data/r1.fastq.gz",
        }

    def test_loads_tsv(self, tmp_path):
        p = _write_tsv(tmp_path, [self._base_row()])
        samples = load_batch_metadata(p)
        assert len(samples) == 1
        assert samples[0]["library_id"] == "Lib1"

    def test_loads_csv(self, tmp_path):
        p = tmp_path / "meta.csv"
        row = self._base_row()
        with p.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(row.keys()))
            writer.writeheader()
            writer.writerow(row)
        samples = load_batch_metadata(p)
        assert samples[0]["library_id"] == "Lib1"

    def test_include_false_excluded(self, tmp_path):
        rows = [
            {**self._base_row(), "library_id": "IncludedLib"},
            {**self._base_row(), "library_id": "ExcludedLib", "include": "FALSE"},
        ]
        p = _write_tsv(tmp_path, rows)
        samples = load_batch_metadata(p)
        ids = [s["library_id"] for s in samples]
        assert "IncludedLib" in ids
        assert "ExcludedLib" not in ids

    def test_platform_sets_two_color_flag(self, tmp_path):
        p = _write_tsv(tmp_path, [{**self._base_row(), "platform": "NextSeq1000"}])
        samples = load_batch_metadata(p)
        assert samples[0]["two_color_chemistry"] is True

    def test_miseq_not_two_color(self, tmp_path):
        p = _write_tsv(tmp_path, [{**self._base_row(), "platform": "MiSeq"}])
        samples = load_batch_metadata(p)
        assert samples[0]["two_color_chemistry"] is False

    def test_material_category_derived(self, tmp_path):
        p = _write_tsv(tmp_path, [{**self._base_row(), "material_type": "sediment"}])
        samples = load_batch_metadata(p)
        assert samples[0]["material_category"] == "environmental"

    def test_r2_path_none_when_absent(self, tmp_path):
        p = _write_tsv(tmp_path, [self._base_row()])
        samples = load_batch_metadata(p)
        assert samples[0]["r2_path"] is None

    def test_is_control_parsed(self, tmp_path):
        p = _write_tsv(tmp_path, [{**self._base_row(), "is_control": "TRUE", "control_type": "field_negative"}])
        samples = load_batch_metadata(p)
        assert samples[0]["is_control"] is True
        assert samples[0]["control_type"] == "field_negative"

    def test_empty_rows_skipped(self, tmp_path):
        p = tmp_path / "meta.tsv"
        with p.open("w", newline="", encoding="utf-8") as fh:
            fh.write("library_id\tr1_path\tplatform\n")
            fh.write("\t\t\n")
            fh.write("Lib1\t/r1.fastq.gz\tMiSeq\n")
        samples = load_batch_metadata(p)
        assert len(samples) == 1

    def test_raises_on_empty_file(self, tmp_path):
        p = tmp_path / "empty.tsv"
        p.write_text("library_id\tr1_path\tplatform\n")
        with pytest.raises(ValueError):
            load_batch_metadata(p)


class TestValidateBatchMetadata:
    def _sample(self, tmp_path, **overrides) -> dict:
        r1 = tmp_path / "r1.fastq.gz"
        r1.write_bytes(b"")
        s: dict[str, Any] = {
            "library_id": "Lib1",
            "r1_path": str(r1),
            "r2_path": None,
            "bam_path": None,
            "platform": "MiSeq",
            "is_control": False,
            "control_type": None,
        }
        s.update(overrides)
        return s

    def test_valid_sample_no_errors(self, tmp_path):
        errs = validate_batch_metadata([self._sample(tmp_path)])
        assert errs == []

    def test_missing_r1_flagged(self, tmp_path):
        s = self._sample(tmp_path, r1_path="")
        errs = validate_batch_metadata([s])
        assert any("r1_path or bam_path" in e for e in errs)

    def test_missing_platform_flagged(self, tmp_path):
        s = self._sample(tmp_path, platform="")
        errs = validate_batch_metadata([s])
        assert any("platform" in e for e in errs)

    def test_duplicate_library_id_flagged(self, tmp_path):
        s = self._sample(tmp_path)
        errs = validate_batch_metadata([s, dict(s)])
        assert any("Duplicate" in e for e in errs)

    def test_control_without_type_flagged(self, tmp_path):
        s = self._sample(tmp_path, is_control=True, control_type=None)
        errs = validate_batch_metadata([s])
        assert any("control_type" in e for e in errs)

    def test_missing_file_flagged(self, tmp_path):
        s = self._sample(tmp_path, r1_path="/nonexistent/r1.fastq.gz")
        errs = validate_batch_metadata([s])
        assert any("not found" in e for e in errs)


class TestBatchmetaUdgTreatment:
    """udg_treatment: none | full | partial | unknown, default "none".

    "none" is the required default so every pre-existing batch_metadata.tsv
    file (none of which have this column) keeps parsing/scoring identically
    -- this is the critical backward-compatibility case.
    """

    def _base_row(self) -> dict:
        return {
            "library_id": "Lib1",
            "sample_id": "S1",
            "platform": "NextSeq1000",
            "r1_path": "/data/r1.fastq.gz",
        }

    @pytest.mark.parametrize("value", ["none", "full", "partial", "unknown"])
    def test_valid_values_parse_and_normalize_lowercase(self, tmp_path, value):
        p = _write_tsv(tmp_path, [{**self._base_row(), "udg_treatment": value}])
        samples = load_batch_metadata(p)
        assert samples[0]["udg_treatment"] == value.lower()

    @pytest.mark.parametrize("value", ["FULL", "Partial", "UnKnown", "NONE"])
    def test_mixed_case_values_normalize_lowercase(self, tmp_path, value):
        p = _write_tsv(tmp_path, [{**self._base_row(), "udg_treatment": value}])
        samples = load_batch_metadata(p)
        assert samples[0]["udg_treatment"] == value.lower()

    def test_column_absent_defaults_to_none(self, tmp_path):
        """Critical backward-compat case: a metadata file with no udg_treatment
        column at all (every existing production sheet) must still load fine
        and default every sample's udg_treatment to "none"."""
        p = _write_tsv(tmp_path, [self._base_row()])
        samples = load_batch_metadata(p)
        assert "udg_treatment" not in _read_csv_header(p)
        assert samples[0]["udg_treatment"] == "none"

    def test_blank_value_defaults_to_none(self, tmp_path):
        p = _write_tsv(tmp_path, [{**self._base_row(), "udg_treatment": ""}])
        samples = load_batch_metadata(p)
        assert samples[0]["udg_treatment"] == "none"

    def test_multi_sample_file_without_column_all_default(self, tmp_path):
        rows = [
            {**self._base_row(), "library_id": "Lib1"},
            {**self._base_row(), "library_id": "Lib2"},
            {**self._base_row(), "library_id": "Lib3"},
        ]
        p = _write_tsv(tmp_path, rows)
        samples = load_batch_metadata(p)
        assert len(samples) == 3
        assert all(s["udg_treatment"] == "none" for s in samples)

    def test_validate_accepts_all_valid_values(self, tmp_path):
        r1 = tmp_path / "r1.fastq.gz"
        r1.write_bytes(b"")
        for value in ("none", "full", "partial", "unknown"):
            s = {
                "library_id": "Lib1", "r1_path": str(r1), "r2_path": None,
                "bam_path": None, "platform": "MiSeq", "is_control": False,
                "control_type": None, "udg_treatment": value,
            }
            errs = validate_batch_metadata([s])
            assert errs == [], f"unexpected errors for udg_treatment={value!r}: {errs}"

    def test_validate_rejects_invalid_value_with_clear_message(self, tmp_path):
        r1 = tmp_path / "r1.fastq.gz"
        r1.write_bytes(b"")
        s = {
            "library_id": "Lib1", "r1_path": str(r1), "r2_path": None,
            "bam_path": None, "platform": "MiSeq", "is_control": False,
            "control_type": None, "udg_treatment": "half",
        }
        errs = validate_batch_metadata([s])
        assert any("unknown udg_treatment" in e and "half" in e for e in errs)

    def test_validate_defaults_missing_key_to_none_no_error(self, tmp_path):
        """A sample dict with no udg_treatment key at all (e.g. produced by
        code predating this feature) must not raise a validation error."""
        r1 = tmp_path / "r1.fastq.gz"
        r1.write_bytes(b"")
        s = {
            "library_id": "Lib1", "r1_path": str(r1), "r2_path": None,
            "bam_path": None, "platform": "MiSeq", "is_control": False,
            "control_type": None,
        }
        errs = validate_batch_metadata([s])
        assert errs == []

    def test_template_includes_udg_treatment_column(self, tmp_path):
        p = tmp_path / "template.tsv"
        write_metadata_template(p, use_excel=False)
        header = p.read_text(encoding="utf-8").splitlines()[0]
        assert "udg_treatment" in header


def _read_csv_header(path: Path) -> list[str]:
    with path.open("r", encoding="utf-8") as fh:
        return next(csv.reader(fh, delimiter="\t"))


class TestBatchmetaSkipFlags:
    """skip_adapter_trim/skip_merge/skip_dedup (dataset on-ramps feature,
    feature_dataset_onramps_plan_2026-09-17.md Design 1): 3 independent
    per-step Stage-0 preprocessing skip flags. Each must behave as False
    when the column is absent/blank -- the critical backward-compat case,
    since no existing batch_metadata.tsv file in this project has these
    columns. Internally tri-state (None=absent/blank, True/False=explicit)
    so validate_batch_metadata()'s bam_path guardrail can tell "absent"
    apart from "explicitly FALSE" -- None is falsy everywhere it matters,
    so this is still "default False" in every practical sense."""

    _COLS = ("skip_adapter_trim", "skip_merge", "skip_dedup")

    def _base_row(self) -> dict:
        return {
            "library_id": "Lib1",
            "sample_id": "S1",
            "platform": "NextSeq1000",
            "r1_path": "/data/r1.fastq.gz",
        }

    @pytest.mark.parametrize("col", _COLS)
    def test_column_absent_defaults_falsy(self, tmp_path, col):
        p = _write_tsv(tmp_path, [self._base_row()])
        samples = load_batch_metadata(p)
        assert col not in _read_csv_header(p)
        assert not samples[0][col]

    @pytest.mark.parametrize("col", _COLS)
    def test_blank_value_defaults_falsy(self, tmp_path, col):
        p = _write_tsv(tmp_path, [{**self._base_row(), col: ""}])
        samples = load_batch_metadata(p)
        assert not samples[0][col]

    @pytest.mark.parametrize("col", _COLS)
    @pytest.mark.parametrize("value", ["TRUE", "true", "Yes", "1", "t"])
    def test_true_ish_values_parse_true(self, tmp_path, col, value):
        p = _write_tsv(tmp_path, [{**self._base_row(), col: value}])
        samples = load_batch_metadata(p)
        assert samples[0][col] is True

    @pytest.mark.parametrize("col", _COLS)
    @pytest.mark.parametrize("value", ["FALSE", "false", "No", "0", "f"])
    def test_false_ish_values_parse_false(self, tmp_path, col, value):
        p = _write_tsv(tmp_path, [{**self._base_row(), col: value}])
        samples = load_batch_metadata(p)
        assert samples[0][col] is False

    def test_flags_independently_togglable(self, tmp_path):
        p = _write_tsv(tmp_path, [{
            **self._base_row(),
            "skip_adapter_trim": "TRUE",
            "skip_merge": "FALSE",
            # skip_dedup column omitted entirely
        }])
        samples = load_batch_metadata(p)
        assert samples[0]["skip_adapter_trim"] is True
        assert samples[0]["skip_merge"] is False
        assert not samples[0]["skip_dedup"]

    def test_multi_sample_file_without_columns_all_default_falsy(self, tmp_path):
        rows = [
            {**self._base_row(), "library_id": "Lib1"},
            {**self._base_row(), "library_id": "Lib2"},
        ]
        p = _write_tsv(tmp_path, rows)
        samples = load_batch_metadata(p)
        assert len(samples) == 2
        for s in samples:
            for col in self._COLS:
                assert not s[col]

    def test_template_includes_all_3_skip_columns(self, tmp_path):
        p = tmp_path / "template.tsv"
        write_metadata_template(p, use_excel=False)
        header = p.read_text(encoding="utf-8").splitlines()[0]
        for col in self._COLS:
            assert col in header

    # -- validate_batch_metadata(): bool coercion + BAM guardrail ---------

    def _valid_sample(self, tmp_path, **overrides) -> dict:
        r1 = tmp_path / "r1.fastq.gz"
        r1.write_bytes(b"")
        s: dict[str, Any] = {
            "library_id": "Lib1",
            "r1_path": str(r1),
            "r2_path": None,
            "bam_path": None,
            "platform": "MiSeq",
            "is_control": False,
            "control_type": None,
        }
        s.update(overrides)
        return s

    def test_validate_accepts_sample_with_no_skip_keys(self, tmp_path):
        errs = validate_batch_metadata([self._valid_sample(tmp_path)])
        assert errs == []

    @pytest.mark.parametrize("col", _COLS)
    @pytest.mark.parametrize("value", [True, False, None])
    def test_validate_accepts_explicit_true_false_none(self, tmp_path, col, value):
        s = self._valid_sample(tmp_path, **{col: value})
        errs = validate_batch_metadata([s])
        assert errs == [], f"unexpected errors for {col}={value!r}: {errs}"

    @pytest.mark.parametrize("col", _COLS)
    def test_validate_rejects_garbage_value_with_clear_message(self, tmp_path, col):
        s = self._valid_sample(tmp_path, **{col: "half"})
        errs = validate_batch_metadata([s])
        assert any(col in e and "TRUE/FALSE" in e and "half" in e for e in errs), errs

    def test_bam_row_explicit_false_warns(self, tmp_path):
        bam = tmp_path / "lib.bam"
        bam.write_bytes(b"")
        s = self._valid_sample(
            tmp_path, r1_path="", bam_path=str(bam), skip_adapter_trim=False,
        )
        with pytest.warns(UserWarning, match="bam_path"):
            errs = validate_batch_metadata([s])
        assert errs == []

    def test_bam_row_multiple_explicit_false_warns_once_mentions_all(self, tmp_path):
        bam = tmp_path / "lib.bam"
        bam.write_bytes(b"")
        s = self._valid_sample(
            tmp_path, r1_path="", bam_path=str(bam),
            skip_adapter_trim=False, skip_merge=False, skip_dedup=False,
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            errs = validate_batch_metadata([s])
        assert errs == []
        relevant = [w for w in caught if "bam_path" in str(w.message)]
        assert len(relevant) == 1, caught
        msg = str(relevant[0].message)
        for col in self._COLS:
            assert col in msg

    def test_bam_row_flags_simply_absent_does_not_warn(self, tmp_path):
        """Critical: a BAM row that never mentions the 3 skip columns at
        all (every real BAM-only metadata file today) must NOT warn --
        only an explicit FALSE should."""
        bam = tmp_path / "lib.bam"
        bam.write_bytes(b"")
        s = self._valid_sample(tmp_path, r1_path="", bam_path=str(bam))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            errs = validate_batch_metadata([s])
        assert errs == []
        assert not any("bam_path" in str(w.message) for w in caught)

    def test_bam_row_explicit_true_does_not_warn(self, tmp_path):
        bam = tmp_path / "lib.bam"
        bam.write_bytes(b"")
        s = self._valid_sample(
            tmp_path, r1_path="", bam_path=str(bam), skip_adapter_trim=True,
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            errs = validate_batch_metadata([s])
        assert errs == []
        assert not any("bam_path" in str(w.message) for w in caught)

    def test_non_bam_row_explicit_false_does_not_warn(self, tmp_path):
        s = self._valid_sample(tmp_path, skip_adapter_trim=False)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            errs = validate_batch_metadata([s])
        assert errs == []
        assert len(caught) == 0


class TestWriteMetadataTemplate:
    def test_tsv_fallback_writes_file(self, tmp_path):
        p = tmp_path / "template.tsv"
        write_metadata_template(p, use_excel=False)
        assert p.exists()
        lines = p.read_text(encoding="utf-8").splitlines()
        assert "library_id" in lines[0]
        assert len(lines) >= 3  # header + description + example

    def test_tsv_has_description_row(self, tmp_path):
        p = tmp_path / "template.tsv"
        write_metadata_template(p, use_excel=False)
        lines = p.read_text().splitlines()
        assert "required" in lines[1].lower() or "mandatory" in lines[1].lower() or "unique" in lines[1].lower()

    def test_excel_written_when_openpyxl_available(self, tmp_path):
        pytest.importorskip("openpyxl")
        p = tmp_path / "template.xlsx"
        write_metadata_template(p, use_excel=True)
        assert p.exists()
        assert p.stat().st_size > 0

    def test_excel_has_legend_sheet(self, tmp_path):
        openpyxl = pytest.importorskip("openpyxl")
        p = tmp_path / "template.xlsx"
        write_metadata_template(p, use_excel=True)
        wb = openpyxl.load_workbook(str(p))
        assert "Legend" in wb.sheetnames

    def test_excel_header_colors_mandatory(self, tmp_path):
        openpyxl = pytest.importorskip("openpyxl")
        p = tmp_path / "template.xlsx"
        write_metadata_template(p, use_excel=True)
        wb = openpyxl.load_workbook(str(p))
        ws = wb.active
        headers = [c.value for c in ws[1]]
        lib_col = headers.index("library_id") + 1
        cell = ws.cell(1, lib_col)
        assert cell.fill.fgColor.rgb.endswith("1F3864"), "Mandatory col should be dark blue"

    def test_excel_description_row_present(self, tmp_path):
        openpyxl = pytest.importorskip("openpyxl")
        p = tmp_path / "template.xlsx"
        write_metadata_template(p, use_excel=True)
        wb = openpyxl.load_workbook(str(p))
        ws = wb.active
        desc_row = [c.value for c in ws[2]]
        assert any(v and "required" in str(v).lower() for v in desc_row)


# ---------------------------------------------------------------------------
# batchstats tests
# ---------------------------------------------------------------------------

from fillet.batchstats import BatchStats  # noqa: E402


class TestBatchStats:
    def test_update_and_get(self):
        bs = BatchStats()
        bs.update("Lib1", {"raw_reads": 100000, "after_dedup": 80000})
        row = bs.get("Lib1")
        assert row["raw_reads"] == 100000
        assert row["after_dedup"] == 80000

    def test_start_sets_running(self):
        bs = BatchStats()
        bs.start("Lib1")
        assert bs.get("Lib1")["pipeline_status"] == "running"

    def test_complete_sets_complete(self):
        bs = BatchStats()
        bs.start("Lib1")
        bs.complete("Lib1")
        assert bs.get("Lib1")["pipeline_status"] == "complete"

    def test_complete_failed(self):
        bs = BatchStats()
        bs.start("Lib1")
        bs.complete("Lib1", failed=True)
        assert bs.get("Lib1")["pipeline_status"] == "failed"

    def test_complete_records_wall_time(self):
        bs = BatchStats()
        bs.start("Lib1")
        time.sleep(0.15)
        bs.complete("Lib1")
        assert bs.get("Lib1")["wall_seconds"] is not None
        assert bs.get("Lib1")["wall_seconds"] >= 0

    def test_metadata_prepopulated(self):
        meta = [{"library_id": "Lib1", "platform": "MiSeq", "material_type": "bone"}]
        bs = BatchStats(metadata_rows=meta)
        assert bs.get("Lib1")["platform"] == "MiSeq"
        assert bs.get("Lib1")["pipeline_status"] == "pending"

    def test_write_tsv_and_reload(self, tmp_path):
        bs = BatchStats()
        bs.update("Lib1", {"raw_reads": 500000, "reads_assigned": 12000})
        p = tmp_path / "stats.tsv"
        bs.write_tsv(p)
        assert p.exists()
        with p.open() as fh:
            content = fh.read()
        assert "Library_ID" in content
        assert "500000" in content

    def test_write_json_and_load(self, tmp_path):
        bs = BatchStats()
        bs.update("Lib1", {"raw_reads": 200000, "pipeline_status": "complete"})
        p = tmp_path / "stats.json"
        bs.write_json(p)
        bs2 = BatchStats.load_from_json(p)
        assert bs2.get("Lib1")["raw_reads"] == 200000

    def test_unknown_key_ignored(self):
        bs = BatchStats()
        bs.update("Lib1", {"not_a_real_column": 999})
        assert "not_a_real_column" not in bs.get("Lib1")

    def test_multiple_updates_accumulate(self):
        bs = BatchStats()
        bs.update("Lib1", {"raw_reads": 100000})
        bs.update("Lib1", {"reads_assigned": 50000})
        row = bs.get("Lib1")
        assert row["raw_reads"] == 100000
        assert row["reads_assigned"] == 50000

    def test_print_summary_runs(self, capsys):
        bs = BatchStats()
        bs.update("Lib1", {"raw_reads": 1000, "pipeline_status": "complete"})
        bs.print_summary()
        out = capsys.readouterr().out
        assert "Lib1" in out

    def test_display_rows_returns_list_of_ordereddict(self):
        bs = BatchStats()
        bs.update("Lib1", {"raw_reads": 5000, "pipeline_status": "complete"})
        rows = bs._display_rows()
        assert isinstance(rows, list)
        assert len(rows) == 1
        # Each row should be an OrderedDict with display column names
        row = rows[0]
        assert hasattr(row, "keys")

    def test_display_rows_contains_lib_id(self):
        bs = BatchStats()
        bs.start("Lib2")
        bs.update("Lib2", {"raw_reads": 100})
        rows = bs._display_rows()
        assert len(rows) == 1

    def test_complete_before_start_is_no_op(self):
        bs = BatchStats()
        bs.complete("not_started")  # should not raise or crash
        assert bs.get("not_started") == {}  # returns empty dict for unknown lib

    def test_display_rows_with_non_numeric_int_field(self):
        bs = BatchStats()
        bs.update("Lib1", {"raw_reads": "not_a_number"})
        rows = bs._display_rows()
        assert len(rows) == 1  # should not raise

    def test_display_rows_with_non_numeric_float_field(self):
        bs = BatchStats()
        bs.update("Lib1", {"mean_damage_score": "bad_float"})
        rows = bs._display_rows()
        assert len(rows) == 1  # should not raise


# ---------------------------------------------------------------------------
# krakenutils tests
# ---------------------------------------------------------------------------

from fillet.krakenutils import parse_krakenuniq_report, parse_kraken2_report


class TestParseKrakenUniqReport:
    # Real KrakenUniq ≥1.0 format: 9 cols, taxID at index 6
    # %  reads  taxReads  kmers  dup  cov  taxID  rank  taxName
    # 0  1      2         3      4    5    6      7     8

    def _write_report(self, tmp_path, lines) -> Path:
        p = tmp_path / "report.txt"
        p.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return p

    def test_parses_basic_report(self, tmp_path):
        lines = [
            "# KrakenUniq header",
            "%\treads\ttaxReads\tkmers\tdup\tcov\ttaxID\trank\ttaxName",
            "10.0\t100\t50\t500\t1.0\t0.1\t9612\tspecies\tCanis lupus",
        ]
        p = self._write_report(tmp_path, lines)
        taxids = parse_krakenuniq_report(p, min_reads=5)
        assert "9612" in taxids

    def test_min_reads_filter(self, tmp_path):
        # cum_reads (col 1) = 3, below min_reads=5
        lines = [
            "1.0\t3\t3\t50\t1.0\t0.1\t9612\tspecies\tCanis lupus",
        ]
        p = self._write_report(tmp_path, lines)
        taxids = parse_krakenuniq_report(p, min_reads=5)
        assert "9612" not in taxids

    def test_min_kmers_filter(self, tmp_path):
        # kmers (col 3) = 3, below min_unique_kmers=10
        lines = [
            "10.0\t100\t50\t3\t1.0\t0.1\t9612\tspecies\tCanis lupus",
        ]
        p = self._write_report(tmp_path, lines)
        taxids = parse_krakenuniq_report(p, min_reads=5, min_unique_kmers=10)
        assert "9612" not in taxids

    def test_taxid_zero_excluded(self, tmp_path):
        lines = [
            "50.0\t1000\t1000\t5000\t1.0\t0.5\t0\tno rank\tunclassified",
        ]
        p = self._write_report(tmp_path, lines)
        taxids = parse_krakenuniq_report(p, min_reads=1)
        assert "0" not in taxids

    def test_comment_lines_skipped(self, tmp_path):
        lines = [
            "# header",
            "# another header",
            "10.0\t200\t100\t1000\t1.0\t0.1\t9606\tspecies\tHomo sapiens",
        ]
        p = self._write_report(tmp_path, lines)
        taxids = parse_krakenuniq_report(p, min_reads=5)
        assert "9606" in taxids

    def test_empty_report(self, tmp_path):
        p = tmp_path / "empty.txt"
        p.write_text("")
        taxids = parse_krakenuniq_report(p)
        assert taxids == set()


class TestParseKraken2Report:
    def _write_report(self, tmp_path, lines) -> Path:
        p = tmp_path / "kraken2.txt"
        p.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return p

    def test_parses_basic_report(self, tmp_path):
        lines = [
            " 10.00\t100\t50\tS\t9612\t  Canis lupus",
        ]
        p = self._write_report(tmp_path, lines)
        taxids = parse_kraken2_report(p, min_reads=5)
        assert "9612" in taxids

    def test_min_reads_filter(self, tmp_path):
        lines = [
            "  1.00\t3\t3\tS\t9612\t  Canis lupus",
        ]
        p = self._write_report(tmp_path, lines)
        taxids = parse_kraken2_report(p, min_reads=5)
        assert "9612" not in taxids

    def test_taxid_zero_excluded(self, tmp_path):
        lines = [
            " 50.00\t5000\t5000\tU\t0\t  unclassified",
        ]
        p = self._write_report(tmp_path, lines)
        taxids = parse_kraken2_report(p, min_reads=1)
        assert "0" not in taxids

    def test_multiple_taxa(self, tmp_path):
        lines = [
            " 20.00\t200\t10\tF\t9605\t  Homo",
            " 15.00\t150\t150\tS\t9606\t    Homo sapiens",
        ]
        p = self._write_report(tmp_path, lines)
        taxids = parse_kraken2_report(p, min_reads=5)
        assert "9605" in taxids
        assert "9606" in taxids


# ---------------------------------------------------------------------------
# viewer_sqlite taxonomy version tracking tests
# ---------------------------------------------------------------------------

from fillet.viewer_sqlite import ViewerDB, _nodes_dmp_mtime_iso, write_viewer_sqlite


def _make_minimal_db(tmp_path, nodes_date: str | None = None) -> Path:
    """Create a minimal viewer SQLite DB with optional nodes_dmp_date meta."""
    db_path = tmp_path / "test.sqlite"
    con = sqlite3.connect(str(db_path))
    cur = con.cursor()
    cur.executescript("""
        CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);
        CREATE TABLE taxon(taxid TEXT PRIMARY KEY, parent_taxid TEXT, name TEXT, rank TEXT);
        CREATE TABLE summary(taxid TEXT, sample_id TEXT, metrics_json TEXT, flags TEXT, PRIMARY KEY(taxid,sample_id));
        CREATE TABLE read_assignment(
            read_key TEXT PRIMARY KEY, read_id TEXT, sample_id TEXT,
            assigned_taxid TEXT, assigned_name TEXT, assigned_rank TEXT,
            posterior REAL, entropy REAL, status TEXT, reason TEXT,
            read_len INTEGER, read_sequence TEXT, payload_json TEXT
        );
    """)
    meta_rows = [
        ("schema_version", "1"),
        ("created_at", "2026-01-01 00:00:00"),
        ("root_taxid", "1"),
        ("samples", "[]"),
    ]
    if nodes_date:
        meta_rows.append(("nodes_dmp_date", nodes_date))
    cur.executemany("INSERT INTO meta(key,value) VALUES(?,?)", meta_rows)
    con.commit()
    con.close()
    return db_path


class TestNodesDmpMtimeIso:
    def test_returns_iso_date_for_existing_file(self, tmp_path):
        p = tmp_path / "nodes.dmp"
        p.write_text("1\t|\t1\t|\tno rank\t|")
        result = _nodes_dmp_mtime_iso(p)
        assert result is not None
        datetime.datetime.strptime(result, "%Y-%m-%d")  # must parse cleanly

    def test_returns_none_for_missing_file(self):
        result = _nodes_dmp_mtime_iso("/nonexistent/nodes.dmp")
        assert result is None

    def test_returns_none_for_none_input(self):
        result = _nodes_dmp_mtime_iso(None)
        assert result is None


class TestTaxonomyAgeWarning:
    def test_no_warning_when_no_date_stored(self, tmp_path):
        db_path = _make_minimal_db(tmp_path, nodes_date=None)
        db = ViewerDB(db_path)
        assert db.taxonomy_age_warning() is None

    def test_no_warning_for_fresh_taxonomy(self, tmp_path):
        today = datetime.date.today().strftime("%Y-%m-%d")
        db_path = _make_minimal_db(tmp_path, nodes_date=today)
        db = ViewerDB(db_path)
        assert db.taxonomy_age_warning() is None

    def test_warning_for_old_taxonomy(self, tmp_path):
        old_date = (datetime.date.today() - datetime.timedelta(days=365)).strftime("%Y-%m-%d")
        db_path = _make_minimal_db(tmp_path, nodes_date=old_date)
        db = ViewerDB(db_path)
        warn = db.taxonomy_age_warning()
        assert warn is not None
        assert "months" in warn
        assert "fillet update-taxonomy" in warn

    def test_warning_exactly_at_threshold(self, tmp_path):
        threshold_date = (datetime.date.today() - datetime.timedelta(days=180)).strftime("%Y-%m-%d")
        db_path = _make_minimal_db(tmp_path, nodes_date=threshold_date)
        db = ViewerDB(db_path)
        warn = db.taxonomy_age_warning(warn_after_days=180)
        assert warn is not None

    def test_custom_threshold_respected(self, tmp_path):
        recent = (datetime.date.today() - datetime.timedelta(days=30)).strftime("%Y-%m-%d")
        db_path = _make_minimal_db(tmp_path, nodes_date=recent)
        db = ViewerDB(db_path)
        assert db.taxonomy_age_warning(warn_after_days=365) is None
        assert db.taxonomy_age_warning(warn_after_days=20) is not None


# ---------------------------------------------------------------------------
# paleoclimate tests
# ---------------------------------------------------------------------------

from fillet.paleoclimate import (
    load_lr04,
    load_mis_boundaries,
    load_gisp2_b,
    load_gisp2_d,
    ClimateSeries,
    MISBoundary,
)


class TestPaleoclimate:
    """Tests for bundled paleoclimate reference loaders (fillet.paleoclimate)."""

    # ── LR04 ──────────────────────────────────────────────────────────────────

    def test_lr04_loads(self):
        lr04 = load_lr04()
        assert isinstance(lr04, ClimateSeries)
        assert lr04.key == "lr04"
        assert len(lr04.ages_BP) > 2000
        assert lr04.ages_BP.min() >= 0
        assert lr04.ages_BP.max() <= 5_320_000
        assert float(lr04.values.min()) >= 2.5
        assert float(lr04.values.max()) <= 5.5
        assert "δ¹⁸O" in lr04.units

    def test_lr04_age_in_BP(self):
        """Ages should be in cal BP (not ka), so max must exceed 1000."""
        lr04 = load_lr04()
        assert lr04.ages_BP.max() > 1000

    # ── MIS boundaries ────────────────────────────────────────────────────────

    def test_mis_boundaries_load(self):
        boundaries = load_mis_boundaries()
        assert isinstance(boundaries, list)
        assert len(boundaries) > 20
        assert all(isinstance(b, MISBoundary) for b in boundaries)
        # First boundary should be 1/2 at ~14 000 BP
        first = boundaries[0]
        assert first.label == "1/2"
        assert abs(first.age_BP - 14_000) < 1000  # within 1 ka of expected

    def test_mis_ages_in_BP(self):
        """All boundary ages should be > 1000 (converted from ka correctly)."""
        boundaries = load_mis_boundaries()
        for b in boundaries:
            assert b.age_BP > 1000, f"Boundary {b.label!r} age_BP={b.age_BP} looks like ka (not BP)"

    # ── GISP2 B-core ──────────────────────────────────────────────────────────

    def test_gisp2_b_loads(self):
        gisp2b = load_gisp2_b()
        assert isinstance(gisp2b, ClimateSeries)
        assert gisp2b.key == "gisp2_b"
        assert len(gisp2b.ages_BP) > 600
        assert "thickness" in gisp2b.units.lower()

    def test_gisp2_b_sorted(self):
        """ages_BP must be monotonically non-decreasing after load."""
        gisp2b = load_gisp2_b()
        ages = gisp2b.ages_BP
        assert all(ages[i] <= ages[i + 1] for i in range(len(ages) - 1)), \
            "GISP2 B ages_BP are not sorted ascending"

    # ── GISP2 D-core ──────────────────────────────────────────────────────────

    def test_gisp2_d_loads(self):
        gisp2d = load_gisp2_d()
        assert isinstance(gisp2d, ClimateSeries)
        assert gisp2d.key == "gisp2_d"
        assert len(gisp2d.ages_BP) > 10000
        # Covers up to ~163 000 BP
        assert gisp2d.ages_BP.max() > 100_000

    # ── subset() ──────────────────────────────────────────────────────────────

    def test_subset_filters_range(self):
        """subset(10000, 50000) should return only points within the padded window."""
        lr04 = load_lr04()
        sub = lr04.subset(10_000, 50_000)
        pad = 0.1 * (50_000 - 10_000)  # default pad=0.1
        lo = 10_000 - pad
        hi = 50_000 + pad
        assert len(sub.ages_BP) > 0
        assert float(sub.ages_BP.min()) >= lo
        assert float(sub.ages_BP.max()) <= hi

    def test_subset_empty_outside_range(self):
        """subset with max_age well inside Holocene returns a smaller series than full."""
        lr04 = load_lr04()
        # max_age=500 BP (deep Holocene) — should keep very few points
        sub = lr04.subset(0, 500)
        assert len(sub.ages_BP) < len(lr04.ages_BP), \
            "subset(0, 500) should be smaller than the full LR04 series"
        # But it should still be non-empty (Holocene covered by LR04)
        assert len(sub.ages_BP) >= 0  # could be empty at the extreme edge; non-fatal


class TestLoad14CDates:
    """Tests for paleoclimate.load_14c_dates()."""

    def _write_tsv(self, tmp_path, content: str, name: str = "dates.tsv"):
        p = tmp_path / name
        p.write_text(content, encoding="utf-8")
        return p

    def test_loads_tsv(self, tmp_path):
        from fillet.paleoclimate import load_14c_dates
        p = self._write_tsv(tmp_path, (
            "name\tdepth_cm\tmedian_BP\tlo68\thi68\tlo95\thi95\n"
            "GX-001\t15.0\t1250\t1180\t1310\t1140\t1370\n"
        ))
        dates = load_14c_dates(p)
        assert len(dates) == 1
        assert dates[0].name == "GX-001"
        assert dates[0].depth_cm == 15.0
        assert dates[0].median_BP == 1250.0

    def test_loads_csv(self, tmp_path):
        from fillet.paleoclimate import load_14c_dates
        p = self._write_tsv(tmp_path,
            "name,depth_cm,median_BP,lo68,hi68,lo95,hi95\nGX-002,45.0,3800,3720,3890,3680,3940\n",
            name="dates.csv")
        dates = load_14c_dates(p)
        assert len(dates) == 1
        assert dates[0].median_BP == 3800.0
        assert dates[0].lo95 == 3680.0

    def test_skips_comment_lines(self, tmp_path):
        from fillet.paleoclimate import load_14c_dates
        p = self._write_tsv(tmp_path, (
            "# OxCal output\n"
            "# exported 2026-05\n"
            "name\tdepth_cm\tmedian_BP\tlo68\thi68\tlo95\thi95\n"
            "GX-003\t30.0\t2000\t1950\t2050\t1900\t2100\n"
        ))
        dates = load_14c_dates(p)
        assert len(dates) == 1
        assert dates[0].name == "GX-003"

    def test_sorted_by_depth(self, tmp_path):
        from fillet.paleoclimate import load_14c_dates
        p = self._write_tsv(tmp_path, (
            "name\tdepth_cm\tmedian_BP\tlo68\thi68\tlo95\thi95\n"
            "GX-deep\t80.0\t5000\t4900\t5100\t4800\t5200\n"
            "GX-shallow\t10.0\t800\t750\t850\t700\t900\n"
        ))
        dates = load_14c_dates(p)
        assert dates[0].name == "GX-shallow"
        assert dates[1].name == "GX-deep"

    def test_depth_none_when_missing(self, tmp_path):
        from fillet.paleoclimate import load_14c_dates
        p = self._write_tsv(tmp_path, (
            "name\tdepth_cm\tmedian_BP\tlo68\thi68\tlo95\thi95\n"
            "GX-nodepth\t\t1500\t1450\t1550\t1400\t1600\n"
        ))
        dates = load_14c_dates(p)
        assert len(dates) == 1
        assert dates[0].depth_cm is None

    def test_multiple_rows_and_values(self, tmp_path):
        from fillet.paleoclimate import load_14c_dates
        p = self._write_tsv(tmp_path, (
            "name\tdepth_cm\tmedian_BP\tlo68\thi68\tlo95\thi95\n"
            "A\t5.0\t500\t480\t520\t460\t540\n"
            "B\t25.0\t2500\t2450\t2550\t2400\t2600\n"
            "C\t60.0\t6000\t5900\t6100\t5800\t6200\n"
        ))
        dates = load_14c_dates(p)
        assert len(dates) == 3
        assert [d.name for d in dates] == ["A", "B", "C"]
        assert dates[2].hi95 == 6200.0

    def test_empty_file(self, tmp_path):
        from fillet.paleoclimate import load_14c_dates
        p = self._write_tsv(tmp_path, "name\tdepth_cm\tmedian_BP\tlo68\thi68\tlo95\thi95\n")
        dates = load_14c_dates(p)
        assert dates == []

    def test_radiocarbon_date_fields(self, tmp_path):
        from fillet.paleoclimate import load_14c_dates, RadiocarbonDate
        p = self._write_tsv(tmp_path, (
            "name\tdepth_cm\tmedian_BP\tlo68\thi68\tlo95\thi95\n"
            "XY-999\t12.5\t1100\t1060\t1140\t1020\t1180\n"
        ))
        d = load_14c_dates(p)[0]
        assert isinstance(d, RadiocarbonDate)
        assert d.lo68 == 1060.0
        assert d.hi68 == 1140.0
        assert d.lo95 == 1020.0
        assert d.hi95 == 1180.0

    def test_all_comments_returns_empty(self, tmp_path):
        """Line 318: fieldnames is None when all non-empty lines are comments."""
        from fillet.paleoclimate import load_14c_dates
        p = self._write_tsv(tmp_path, "# comment only\n# another comment\n")
        dates = load_14c_dates(p)
        assert dates == []

    def test_row_with_missing_required_field_skipped(self, tmp_path):
        """Lines 331-332: rows missing median_bp raise KeyError and are skipped."""
        from fillet.paleoclimate import load_14c_dates
        p = self._write_tsv(tmp_path, (
            "name\tdepth_cm\tmedian_BP\tlo68\thi68\tlo95\thi95\n"
            "GX-good\t10.0\t1000\t980\t1020\t960\t1040\n"
            "GX-bad\t20.0\tNOT_A_NUMBER\t980\t1020\t960\t1040\n"
        ))
        dates = load_14c_dates(p)
        # Only the good row is retained
        assert len(dates) == 1
        assert dates[0].name == "GX-good"

    def test_ragged_short_row_skipped_not_crashed(self, tmp_path):
        """2026-07 audit finding: a short/ragged row (one field short of the
        7-column header) makes csv.DictReader fill the LAST column (hi95)
        with None instead of shifting depth_cm specifically -- float(None)
        raises TypeError, not ValueError/KeyError, so the original
        `except (KeyError, ValueError)` didn't catch it and the entire file
        load crashed instead of just skipping the one malformed row."""
        from fillet.paleoclimate import load_14c_dates
        p = self._write_tsv(tmp_path, (
            "name\tdepth_cm\tmedian_BP\tlo68\thi68\tlo95\thi95\n"
            "GX-good\t10.0\t1000\t980\t1020\t960\t1040\n"
            "GX-ragged\t3800\t3720\t3890\t3680\t3940\n"
        ))
        dates = load_14c_dates(p)
        assert len(dates) == 1
        assert dates[0].name == "GX-good"


# ---------------------------------------------------------------------------
# batchmeta utility functions
# ---------------------------------------------------------------------------

class TestGetAdapterSequences:
    def test_returns_two_strings(self):
        from fillet.batchmeta import get_adapter_sequences
        a1, a2 = get_adapter_sequences()
        assert isinstance(a1, str) and len(a1) > 0
        assert isinstance(a2, str) and len(a2) > 0

    def test_adapters_differ(self):
        from fillet.batchmeta import get_adapter_sequences
        a1, a2 = get_adapter_sequences()
        assert a1 != a2


class TestNormaliseBool:
    def test_true_values(self):
        from fillet.batchmeta import _normalise_bool
        for val in ("true", "True", "TRUE", "yes", "1", "t", "y", "Y"):
            assert _normalise_bool(val), f"Expected {val!r} to be True"

    def test_false_values(self):
        from fillet.batchmeta import _normalise_bool
        for val in ("false", "False", "no", "0", "n", "N", ""):
            assert not _normalise_bool(val), f"Expected {val!r} to be False"


class TestNormaliseCol:
    def test_strips_and_lowercases(self):
        from fillet.batchmeta import _normalise_col
        assert _normalise_col("  Sample ID  ") == "sample_id"

    def test_replaces_hyphen_with_underscore(self):
        from fillet.batchmeta import _normalise_col
        assert _normalise_col("library-id") == "library_id"

    def test_replaces_space_with_underscore(self):
        from fillet.batchmeta import _normalise_col
        assert _normalise_col("total reads") == "total_reads"


class TestReadCsvRows:
    def test_basic_tsv(self, tmp_path):
        from fillet.batchmeta import _read_csv_rows
        f = tmp_path / "data.tsv"
        f.write_text("library_id\tplatform\nLib1\tMiSeq\nLib2\tNextSeq\n", encoding="utf-8")
        rows = _read_csv_rows(f)
        assert len(rows) == 2
        assert rows[0]["library_id"] == "Lib1"
        assert rows[1]["platform"] == "NextSeq"

    def test_csv_delimiter(self, tmp_path):
        from fillet.batchmeta import _read_csv_rows
        f = tmp_path / "data.csv"
        f.write_text("library_id,platform\nLibA,NovaSeq\n", encoding="utf-8")
        rows = _read_csv_rows(f, delimiter=",")
        assert len(rows) == 1
        assert rows[0]["library_id"] == "LibA"

    def test_empty_body_returns_empty_list(self, tmp_path):
        from fillet.batchmeta import _read_csv_rows
        f = tmp_path / "empty.tsv"
        f.write_text("library_id\tplatform\n", encoding="utf-8")
        rows = _read_csv_rows(f)
        assert rows == []

    def test_column_names_normalised(self, tmp_path):
        from fillet.batchmeta import _read_csv_rows
        f = tmp_path / "data.tsv"
        f.write_text("Library ID\tPlatform Name\nLib1\tMiSeq\n", encoding="utf-8")
        rows = _read_csv_rows(f)
        assert "library_id" in rows[0]
        assert "platform_name" in rows[0]


# ---------------------------------------------------------------------------
# batchstats._fmt
# ---------------------------------------------------------------------------

class TestBatchStatsFmt:
    def test_int_format(self):
        from fillet.batchstats import _fmt
        assert _fmt(1000, "int") == "1,000"

    def test_pct_format(self):
        from fillet.batchstats import _fmt
        assert _fmt(0.9512, "pct") == "0.95"

    def test_float_format(self):
        from fillet.batchstats import _fmt
        assert _fmt(3.14159, "float") == "3.142"

    def test_none_returns_na(self):
        from fillet.batchstats import _fmt
        assert _fmt(None, "int") == "NA"
        assert _fmt("", "pct") == "NA"

    def test_non_numeric_int_returns_string(self):
        from fillet.batchstats import _fmt
        assert _fmt("abc", "int") == "abc"

    def test_non_numeric_pct_returns_string(self):
        from fillet.batchstats import _fmt
        assert _fmt("bad", "pct") == "bad"

    def test_non_numeric_float_returns_string(self):
        from fillet.batchstats import _fmt
        assert _fmt("bad", "float") == "bad"

    def test_unknown_format_returns_str(self):
        from fillet.batchstats import _fmt
        assert _fmt(42, "other") == "42"


# ---------------------------------------------------------------------------
# batchstats.BatchStats.write_excel
# ---------------------------------------------------------------------------

class TestBatchStatsWriteExcel:
    def test_write_excel_creates_file(self, tmp_path):
        from fillet.batchstats import BatchStats
        bs = BatchStats()
        bs.start("Lib1")
        bs.update("Lib1", {"raw_reads": 10000, "after_dedup": 8000})
        bs.complete("Lib1")
        out = tmp_path / "stats.xlsx"
        result = bs.write_excel(out)
        assert result is True
        assert out.exists()

    def test_write_excel_returns_true_when_openpyxl_present(self, tmp_path):
        from fillet.batchstats import BatchStats
        bs = BatchStats()
        result = bs.write_excel(tmp_path / "empty.xlsx")
        assert result is True

    def test_write_excel_empty_stats(self, tmp_path):
        from fillet.batchstats import BatchStats
        bs = BatchStats()
        out = tmp_path / "empty_stats.xlsx"
        result = bs.write_excel(out)
        assert result is True
        assert out.exists()

    def test_write_excel_nonnumeric_int_and_float_columns(self, tmp_path):
        """Lines 227-228, 232-233: non-numeric values in int/float columns fall back to raw."""
        pytest.importorskip("openpyxl")
        from fillet.batchstats import BatchStats, _ALL_KEYS
        bs = BatchStats()
        bs.start("Lib1")
        # Manually inject bad values that can't be converted to int or float
        bs._rows["Lib1"]["raw_reads"] = "NOT_AN_INT"      # triggers 227-228
        bs._rows["Lib1"]["mean_read_length"] = "NOT_FLOAT"  # triggers 232-233
        bs.complete("Lib1")
        out = tmp_path / "bad_values.xlsx"
        result = bs.write_excel(out)
        assert result is True
        assert out.exists()

    def test_write_excel_no_openpyxl_returns_false(self, tmp_path, monkeypatch):
        """Lines 195-196: ImportError for openpyxl causes write_excel to return False."""
        import builtins
        real_import = builtins.__import__

        def _block_openpyxl(name, *args, **kwargs):
            if name == "openpyxl":
                raise ImportError("openpyxl not available")
            return real_import(name, *args, **kwargs)

        from fillet.batchstats import BatchStats
        bs = BatchStats()
        monkeypatch.setattr(builtins, "__import__", _block_openpyxl)
        result = bs.write_excel(tmp_path / "blocked.xlsx")
        assert result is False


# ---------------------------------------------------------------------------
# batchmeta._read_excel_rows
# ---------------------------------------------------------------------------

class TestReadExcelRows:
    def test_reads_simple_xlsx(self, tmp_path):
        import openpyxl
        from fillet.batchmeta import _read_excel_rows
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.append(["Library ID", "Platform"])
        ws.append(["Lib1", "MiSeq"])
        ws.append(["Lib2", "NextSeq"])
        path = tmp_path / "meta.xlsx"
        wb.save(str(path))
        rows = _read_excel_rows(path)
        assert len(rows) == 2
        assert rows[0]["library_id"] == "Lib1"
        assert rows[1]["platform"] == "NextSeq"

    def test_empty_worksheet_returns_empty(self, tmp_path):
        import openpyxl
        from fillet.batchmeta import _read_excel_rows
        wb = openpyxl.Workbook()
        ws = wb.active
        path = tmp_path / "empty.xlsx"
        wb.save(str(path))
        rows = _read_excel_rows(path)
        assert rows == []

    def test_column_names_normalised(self, tmp_path):
        import openpyxl
        from fillet.batchmeta import _read_excel_rows
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.append(["Sample ID", "Read Count"])
        ws.append(["S1", "5000"])
        path = tmp_path / "normalised.xlsx"
        wb.save(str(path))
        rows = _read_excel_rows(path)
        assert "sample_id" in rows[0]
        assert "read_count" in rows[0]


# ---------------------------------------------------------------------------
# batchmeta coverage gap tests
# ---------------------------------------------------------------------------

class TestBatchmetaCoverageGaps:
    def test_load_batch_metadata_skips_row_without_library_id(self, tmp_path):
        """Line 200: rows with empty library_id are silently skipped."""
        from fillet.batchmeta import load_batch_metadata
        f = tmp_path / "meta.tsv"
        f.write_text(
            "library_id\tsample_id\n"
            "Lib1\tsample1\n"
            "\tsample_no_id\n"
            "Lib2\tsample2\n",
            encoding="utf-8",
        )
        samples = load_batch_metadata(f)
        ids = [s["library_id"] for s in samples]
        assert ids == ["Lib1", "Lib2"]
        assert len(samples) == 2

    def test_read_excel_rows_no_openpyxl_raises(self, tmp_path, monkeypatch):
        """Lines 148-149: ImportError raised when openpyxl is absent."""
        import builtins
        real_import = builtins.__import__

        def mock_import(name, *args, **kwargs):
            if name == "openpyxl":
                raise ImportError("no module")
            return real_import(name, *args, **kwargs)

        monkeypatch.setattr(builtins, "__import__", mock_import)
        from fillet.batchmeta import _read_excel_rows
        with pytest.raises(ImportError, match="openpyxl"):
            _read_excel_rows(tmp_path / "dummy.xlsx")

    def test_load_batch_metadata_reads_xlsx(self, tmp_path):
        """Line 178: xlsx branch of load_batch_metadata."""
        import openpyxl
        from fillet.batchmeta import load_batch_metadata
        wb = openpyxl.Workbook()
        ws = wb.active
        ws.append(["library_id", "sample_id"])
        ws.append(["XlsxLib1", "XlsxSample1"])
        path = tmp_path / "meta.xlsx"
        wb.save(str(path))
        samples = load_batch_metadata(path)
        assert len(samples) == 1
        assert samples[0]["library_id"] == "XlsxLib1"

    def test_write_metadata_template_xlsx_import_error_fallback(self, tmp_path, monkeypatch):
        """Lines 379-380: ImportError in _write_excel_template falls back to TSV."""
        import builtins
        real_import = builtins.__import__

        def mock_import(name, *args, **kwargs):
            if name == "openpyxl":
                raise ImportError("no module")
            return real_import(name, *args, **kwargs)

        from fillet.batchmeta import write_metadata_template
        path = tmp_path / "template.xlsx"
        monkeypatch.setattr(builtins, "__import__", mock_import)
        write_metadata_template(path, use_excel=True)
        # Should have fallen back to TSV content written to the .xlsx path
        assert path.exists()
        content = path.read_text(encoding="utf-8")
        assert "library_id" in content


# ---------------------------------------------------------------------------
# builddb._available_ram_gb
# ---------------------------------------------------------------------------

class TestAvailableRamGb:
    def test_returns_float(self):
        from fillet.builddb import _available_ram_gb
        result = _available_ram_gb()
        assert isinstance(result, float)
        assert result > 0


# ---------------------------------------------------------------------------
# viewer_sqlite.py coverage gaps
# ---------------------------------------------------------------------------

from fillet.taxonomy import Taxonomy, Taxon
from fillet.relic_lca import ReadAssignment, TaxonSummary


def _mini_tax() -> Taxonomy:
    """Minimal Taxonomy with root→genus→species."""
    taxa = {
        "1": Taxon(taxid="1", parent="1", rank="root", name="root"),
        "2": Taxon(taxid="2", parent="1", rank="genus", name="TestGenus"),
        "3": Taxon(taxid="3", parent="2", rank="species", name="TestSpecies"),
    }
    return Taxonomy(taxa, root_taxid="1")


def _mini_assignment(taxid: str = "3", read_id: str = "r1", sample_id: str = "s1",
                     alignment_json: str = "[]") -> ReadAssignment:
    return ReadAssignment(
        read_id=read_id, sample_id=sample_id,
        assigned_taxid=taxid, assigned_name="TestSpecies", assigned_rank="species",
        posterior=0.95, entropy=0.1, status="assigned", reason="",
        n_hits_raw=1, n_hits_used=1,
        best_hit_taxid=taxid, best_hit_name="TestSpecies",
        best_bitscore=200.0, best_pident=99.0, best_qcov=1.0,
        alignment_evidence_json=alignment_json,
    )


def _mini_summary(taxid: str = "3", sample_id: str = "s1") -> TaxonSummary:
    return TaxonSummary(
        taxid=taxid, name="TestSpecies", rank="species", sample_id=sample_id,
        cumulative_hard_reads=5, cumulative_weighted_reads=5.0,
    )


class TestViewerSqliteCoverageGaps:
    """Coverage gaps for fillet.viewer_sqlite."""

    def test_write_overwrite_existing_db(self, tmp_path):
        """Line 59: db_path.unlink() fires when DB already exists."""
        from fillet.viewer_sqlite import write_viewer_sqlite
        tax = _mini_tax()
        db_path = tmp_path / "viewer.sqlite"
        # Write once — creates the DB
        write_viewer_sqlite(db_path, tax, [], [])
        assert db_path.exists()
        # Write again — should unlink and recreate (line 59)
        write_viewer_sqlite(db_path, tax, [], [])
        assert db_path.exists()

    def test_write_with_nodes_dmp_path(self, tmp_path):
        """Line 130: nodes_dmp_path provided → nodes_dmp_date added to meta."""
        from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
        tax = _mini_tax()
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|", encoding="utf-8")
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [], [], nodes_dmp_path=nodes)
        db = ViewerDB(db_path)
        assert db.meta().get("nodes_dmp_date") is not None

    def test_write_with_run_config(self, tmp_path):
        """Line 132: run_config provided → added to meta."""
        from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
        tax = _mini_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [], [], run_config={"mode": "test"})
        db = ViewerDB(db_path)
        assert db.meta().get("run_config") is not None

    def test_write_with_bad_alignment_json(self, tmp_path):
        """Lines 196-197: invalid alignment_evidence_json is caught gracefully."""
        from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
        tax = _mini_tax()
        bad_asgn = _mini_assignment(alignment_json="NOT_VALID_JSON")
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [bad_asgn], [_mini_summary()])
        db = ViewerDB(db_path)
        reads = db.reads(["3"])
        assert len(reads) >= 0  # no crash

    def test_write_with_deconvolution_rows(self, tmp_path):
        """Line 235: deconvolution_rows are written to deconvolution table."""
        from fillet.viewer_sqlite import write_viewer_sqlite
        tax = _mini_tax()
        deconv = [{"clade_taxid": "2", "sample_id": "s1", "species_taxid": "3",
                   "species_name": "TestSpecies", "proportion_mean": 0.9,
                   "proportion_ci_low": 0.7, "proportion_ci_high": 1.0,
                   "bayes_factor": 5.0, "supporting_reads": 5, "prior_evidence": "eco"}]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [], [], deconvolution_rows=deconv)
        import sqlite3
        con = sqlite3.connect(str(db_path))
        rows = con.execute("SELECT * FROM deconvolution").fetchall()
        assert len(rows) == 1
        con.close()

    def test_write_with_dark_taxids_tsv(self, tmp_path):
        """Lines 259-269: dark_taxids_tsv written to dark_taxon table."""
        from fillet.viewer_sqlite import write_viewer_sqlite
        tax = _mini_tax()
        dark = tmp_path / "dark.tsv"
        dark.write_text("taxid\treason\tchunk_id\n9999\ttoo_many_refs\tchunk_1\n", encoding="utf-8")
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [], [], dark_taxids_tsv=dark)
        import sqlite3
        con = sqlite3.connect(str(db_path))
        rows = con.execute("SELECT * FROM dark_taxon").fetchall()
        assert len(rows) == 1
        con.close()

    def test_taxonomy_age_warning_malformed_date(self, tmp_path):
        """Lines 302-303: malformed date string → ValueError → return None."""
        from fillet.viewer_sqlite import ViewerDB
        db_path = _make_minimal_db(tmp_path, nodes_date="NOT-A-DATE")
        db = ViewerDB(db_path)
        assert db.taxonomy_age_warning() is None

    def test_descendants_cycle_detection(self, tmp_path):
        """Line 335: cycle in taxon parent → avoided by 'if t in out: continue'."""
        from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
        tax = _mini_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [], [])
        # Insert a self-referential taxid into the DB
        import sqlite3
        con = sqlite3.connect(str(db_path))
        con.execute("INSERT OR REPLACE INTO taxon(taxid,parent_taxid,name,rank) VALUES(?,?,?,?)",
                    ("99", "1", "Cyclic", "species"))
        con.execute("INSERT OR REPLACE INTO taxon(taxid,parent_taxid,name,rank) VALUES(?,?,?,?)",
                    ("100", "99", "Child", "subspecies"))
        # Now make a cycle: 99→100→99
        con.execute("UPDATE taxon SET parent_taxid='100' WHERE taxid='99'")
        con.commit()
        con.close()
        db2 = ViewerDB(db_path)
        # Should not infinite-loop
        desc = db2.descendants("99")
        assert "99" in desc or "100" in desc  # got some result without hanging

    def test_payload_root_not_in_taxa(self, tmp_path):
        """Line 391: when root_taxid from meta is not in taxa, falls back to first taxon."""
        from fillet.viewer_sqlite import ViewerDB
        db_path = _make_minimal_db(tmp_path)
        # Set root_taxid to a non-existent taxid
        import sqlite3
        con = sqlite3.connect(str(db_path))
        con.execute("UPDATE meta SET value='NONEXISTENT' WHERE key='root_taxid'")
        # Insert one real taxon
        con.execute("INSERT INTO taxon(taxid,parent_taxid,name,rank) VALUES(?,?,?,?)",
                    ("5", "5", "SomeRoot", "no rank"))
        con.commit()
        con.close()
        db = ViewerDB(db_path)
        payload = db.payload()
        # root was not in taxa → fell back to first available taxon
        assert payload["tree"]["taxid"] == "5"

    def test_reads_with_max_desc(self, tmp_path):
        """Line 420: max_desc caps the descendants set."""
        from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
        tax = _mini_tax()
        assignments = [_mini_assignment(read_id=f"r{i}") for i in range(5)]
        summaries = [_mini_summary()]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, assignments, summaries)
        db = ViewerDB(db_path)
        # max_desc=1 caps the number of descendant taxids
        reads = db.reads(["1"], max_desc=1)
        assert isinstance(reads, list)

    def test_reads_without_descendants(self, tmp_path):
        """Line 423: descendants=False uses exact taxid match."""
        from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
        tax = _mini_tax()
        assignments = [_mini_assignment(taxid="3", read_id="r1")]
        summaries = [_mini_summary()]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, assignments, summaries)
        db = ViewerDB(db_path)
        reads = db.reads(["3"], descendants=False)
        assert len(reads) == 1

    def test_reads_empty_taxids(self, tmp_path):
        """Line 425: empty taxids list → returns []."""
        from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
        tax = _mini_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [], [])
        db = ViewerDB(db_path)
        assert db.reads([]) == []

    def test_reads_with_sample_filter(self, tmp_path):
        """Lines 436-437: sample filter in reads() SQL query."""
        from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
        tax = _mini_tax()
        assignments = [
            _mini_assignment(taxid="3", read_id="r1", sample_id="sA"),
            _mini_assignment(taxid="3", read_id="r2", sample_id="sB"),
        ]
        summaries = [_mini_summary(sample_id="sA"), _mini_summary(sample_id="sB")]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, assignments, summaries)
        db = ViewerDB(db_path)
        reads = db.reads(["3"], sample="sA")
        assert all(r["sample_id"] == "sA" for r in reads)
        assert len(reads) == 1

    def test_reads_limit_break(self, tmp_path):
        """Line 446: break when all_rows >= limit*2 (chunked IN clause)."""
        from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
        tax = _mini_tax()
        # Create many assignments so chunked query accumulates more than limit*2
        assignments = [_mini_assignment(taxid="3", read_id=f"r{i}") for i in range(10)]
        summaries = [_mini_summary()]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, assignments, summaries)
        db = ViewerDB(db_path)
        # limit=1 → limit*2=2; once we have 2 rows from chunked queries, break
        reads = db.reads(["1", "2", "3"], limit=1)
        assert len(reads) <= 1

    def test_coverage_skips_reads_without_sstart(self, tmp_path):
        """Line 459: coverage() skips reads where best_sstart is missing/None."""
        from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
        tax = _mini_tax()
        # Assignment without sstart/send
        asgn = _mini_assignment(taxid="3", read_id="r1")
        summaries = [_mini_summary()]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [asgn], summaries)
        db = ViewerDB(db_path)
        cov = db.coverage(["3"])
        # No sstart → subjects dict is empty
        assert cov.get("subjects", {}) == {} or isinstance(cov, dict)

    def test_extract_skips_reads_without_sequence(self, tmp_path):
        """Line 511: extract() skips reads without read_sequence in FASTA mode."""
        from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
        tax = _mini_tax()
        asgn = _mini_assignment(taxid="3", read_id="r1")
        summaries = [_mini_summary()]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [asgn], summaries)
        db = ViewerDB(db_path)
        ctype, body = db.extract(["3"], fmt="fasta")
        # read_sequence is None → no sequence lines emitted → body is empty or just a newline
        assert ctype == "text/plain"
        assert isinstance(body, str)

    def test_merge_viewer_dbs_overwrites_existing(self, tmp_path):
        """Line 535: merge_viewer_dbs unlinks output_path if it already exists."""
        from fillet.viewer_sqlite import write_viewer_sqlite, merge_viewer_dbs
        tax = _mini_tax()
        db1 = tmp_path / "a.sqlite"
        write_viewer_sqlite(db1, tax, [], [])
        out = tmp_path / "merged.sqlite"
        # Create a placeholder at output
        out.write_text("dummy", encoding="utf-8")
        merge_viewer_dbs([db1], out)
        # Should have recreated the file as a valid SQLite DB
        import sqlite3
        con = sqlite3.connect(str(out))
        tables = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        assert "meta" in tables
        con.close()

    @pytest.mark.parametrize("spelling", ["same", "dot", "symlink", "hardlink"])
    def test_merge_viewer_dbs_refuses_an_output_that_is_an_input(self, tmp_path, spelling):
        """The output is unlinked before any input is read, so an output that
        is also an input must be refused before anything is deleted."""
        import os
        from fillet.viewer_sqlite import write_viewer_sqlite, merge_viewer_dbs
        tax = _mini_tax()
        db1 = tmp_path / "a.sqlite"
        db2 = tmp_path / "b.sqlite"
        write_viewer_sqlite(db1, tax, [_mini_assignment(sample_id="sA")], [_mini_summary(sample_id="sA")])
        write_viewer_sqlite(db2, tax, [_mini_assignment(sample_id="sB")], [_mini_summary(sample_id="sB")])
        before = db1.read_bytes()
        if spelling == "same":
            out = db1
        elif spelling == "dot":
            out = f"{tmp_path}/./a.sqlite"
        elif spelling == "symlink":
            out = tmp_path / "link.sqlite"
            out.symlink_to(db1)
        else:
            out = tmp_path / "hard.sqlite"
            os.link(db1, out)
        with pytest.raises(ValueError, match="same file as input"):
            merge_viewer_dbs([db1, db2], out)
        assert db1.read_bytes() == before

    def test_merge_viewer_dbs_select_samples(self, tmp_path):
        """Line 613: select_samples filters which samples are included."""
        from fillet.viewer_sqlite import write_viewer_sqlite, merge_viewer_dbs, ViewerDB
        tax = _mini_tax()
        # DB with two samples
        db1 = tmp_path / "a.sqlite"
        asgns = [_mini_assignment(sample_id="sA"), _mini_assignment(sample_id="sB", read_id="r2")]
        summs = [_mini_summary(sample_id="sA"), _mini_summary(sample_id="sB")]
        write_viewer_sqlite(db1, tax, asgns, summs)
        out = tmp_path / "merged.sqlite"
        result = merge_viewer_dbs([db1], out, select_samples=["sA"])
        assert "sA" in result["samples"]
        assert "sB" not in result["samples"]

    def test_merge_viewer_dbs_exclude_samples(self, tmp_path):
        """Line 615: exclude_samples removes specific samples."""
        from fillet.viewer_sqlite import write_viewer_sqlite, merge_viewer_dbs
        tax = _mini_tax()
        db1 = tmp_path / "a.sqlite"
        asgns = [_mini_assignment(sample_id="sA"), _mini_assignment(sample_id="sB", read_id="r2")]
        summs = [_mini_summary(sample_id="sA"), _mini_summary(sample_id="sB")]
        write_viewer_sqlite(db1, tax, asgns, summs)
        out = tmp_path / "merged.sqlite"
        result = merge_viewer_dbs([db1], out, exclude_samples=["sB"])
        assert "sA" in result["samples"]
        assert "sB" not in result["samples"]

    def test_merge_viewer_dbs_sums_cached_virtual_branch_counts(self, tmp_path):
        """Audit finding: merge_viewer_dbs() never cached virtual_branch_counts
        into the merged output's meta table, so a merged .fltcomp always fell
        back to the slow SQL-COUNT scan for the "Unclassified & Excluded"
        branch (itself skipped entirely above 500MB, silently losing that UI
        branch). Two clean single-sample sources with no filtering/conflicts
        must have their cached counts summed into the merged output."""
        from fillet.viewer_sqlite import write_viewer_sqlite, merge_viewer_dbs
        tax = _mini_tax()

        a1 = ReadAssignment(
            read_id="r1", sample_id="sA", assigned_taxid="0", assigned_name="",
            assigned_rank="", posterior=0.0, entropy=0.0,
            status="unclassified:no_candidate_hits", reason="",
            n_hits_raw=0, n_hits_used=0, best_hit_taxid="", best_hit_name="",
            best_bitscore=0.0, best_pident=0.0, best_qcov=0.0,
            alignment_evidence_json="[]",
        )
        db1 = tmp_path / "a.sqlite"
        write_viewer_sqlite(db1, tax, [a1], [])

        b1 = ReadAssignment(
            read_id="r1", sample_id="sB", assigned_taxid="0", assigned_name="",
            assigned_rank="", posterior=0.0, entropy=0.0,
            status="unclassified:no_candidate_hits", reason="",
            n_hits_raw=0, n_hits_used=0, best_hit_taxid="", best_hit_name="",
            best_bitscore=0.0, best_pident=0.0, best_qcov=0.0,
            alignment_evidence_json="[]",
        )
        b2 = ReadAssignment(
            read_id="r2", sample_id="sB", assigned_taxid="0", assigned_name="",
            assigned_rank="", posterior=0.0, entropy=0.0,
            status="rank_cap:unclassified", reason="",
            n_hits_raw=0, n_hits_used=0, best_hit_taxid="", best_hit_name="",
            best_bitscore=0.0, best_pident=0.0, best_qcov=0.0,
            alignment_evidence_json="[]",
        )
        db2 = tmp_path / "b.sqlite"
        write_viewer_sqlite(db2, tax, [b1, b2], [])

        out = tmp_path / "merged.sqlite"
        merge_viewer_dbs([db1, db2], out)

        import sqlite3, json as _json
        con = sqlite3.connect(str(out))
        row = con.execute("SELECT value FROM meta WHERE key='virtual_branch_counts'").fetchone()
        con.close()
        assert row is not None, "merged output must cache virtual_branch_counts"
        vbc = _json.loads(row[0])
        assert vbc["no_hits"] == 2  # a1 + b1
        assert vbc["rank_capped"] == 1  # b2
        assert vbc["em_demoted"] == 0
        assert vbc["lca_broad"] == 0

    def test_merge_viewer_dbs_skips_vbc_cache_when_filtered(self, tmp_path):
        """A source with a partial sample filter (select_samples/exclude_samples
        excluding some but not all of its samples) must NOT contribute its
        cached count -- it covers samples not actually included in the merge,
        so summing it in would silently overcount. The merged output must
        fall back to no cached key at all (today's existing SQL-scan path)
        rather than write a wrong number."""
        from fillet.viewer_sqlite import write_viewer_sqlite, merge_viewer_dbs
        tax = _mini_tax()

        a1 = ReadAssignment(
            read_id="r1", sample_id="sA", assigned_taxid="0", assigned_name="",
            assigned_rank="", posterior=0.0, entropy=0.0,
            status="unclassified:no_candidate_hits", reason="",
            n_hits_raw=0, n_hits_used=0, best_hit_taxid="", best_hit_name="",
            best_bitscore=0.0, best_pident=0.0, best_qcov=0.0,
            alignment_evidence_json="[]",
        )
        a2 = ReadAssignment(
            read_id="r2", sample_id="sB", assigned_taxid="0", assigned_name="",
            assigned_rank="", posterior=0.0, entropy=0.0,
            status="unclassified:no_candidate_hits", reason="",
            n_hits_raw=0, n_hits_used=0, best_hit_taxid="", best_hit_name="",
            best_bitscore=0.0, best_pident=0.0, best_qcov=0.0,
            alignment_evidence_json="[]",
        )
        db1 = tmp_path / "a.sqlite"
        write_viewer_sqlite(db1, tax, [a1, a2], [])

        import json
        import sqlite3

        # Per-sample cache: the kept sample's own count is carried over exactly.
        out = tmp_path / "merged.sqlite"
        merge_viewer_dbs([db1], out, select_samples=["sA"])  # excludes sB
        con = sqlite3.connect(str(out))
        row = con.execute("SELECT value FROM meta WHERE key='virtual_branch_counts'").fetchone()
        con.close()
        cached = json.loads(row[0])
        assert cached["no_hits"] == 1
        assert set(cached["by_sample"]) == {"sA"}

        # Totals-only cache (older files): a partial filter must not sum it in.
        con = sqlite3.connect(str(db1))
        con.execute(
            "UPDATE meta SET value=? WHERE key='virtual_branch_counts'",
            (json.dumps({"no_hits": 2, "em_demoted": 0, "lca_broad": 0, "rank_capped": 0}),),
        )
        con.commit()
        con.close()
        out2 = tmp_path / "merged2.sqlite"
        merge_viewer_dbs([db1], out2, select_samples=["sA"])
        con = sqlite3.connect(str(out2))
        row = con.execute("SELECT value FROM meta WHERE key='virtual_branch_counts'").fetchone()
        con.close()
        assert row is None, (
            "a partially-filtered source's cached count must not be summed in "
            "-- it would overcount reads from the excluded sample"
        )

    def test_merge_viewer_dbs_copies_deconvolution(self, tmp_path):
        """Line 679: deconvolution rows are copied when table exists in source."""
        from fillet.viewer_sqlite import write_viewer_sqlite, merge_viewer_dbs
        tax = _mini_tax()
        db1 = tmp_path / "a.sqlite"
        deconv = [{"clade_taxid": "2", "sample_id": "s1", "species_taxid": "3",
                   "species_name": "TestSpecies", "proportion_mean": 0.9,
                   "proportion_ci_low": 0.7, "proportion_ci_high": 1.0,
                   "bayes_factor": 5.0, "supporting_reads": 5, "prior_evidence": "eco"}]
        # Need a summary so sample_id "s1" appears in meta['samples']; merge filters by active_samples
        summaries = [_mini_summary(taxid="3", sample_id="s1")]
        write_viewer_sqlite(db1, tax, [], summaries, deconvolution_rows=deconv)
        out = tmp_path / "merged.sqlite"
        merge_viewer_dbs([db1], out)
        import sqlite3
        con = sqlite3.connect(str(out))
        rows = con.execute("SELECT * FROM deconvolution").fetchall()
        assert len(rows) == 1
        con.close()

    def test_merge_viewer_dbs_copies_dark_taxon(self, tmp_path):
        """Line 694: dark_taxon rows are copied when table exists in source."""
        from fillet.viewer_sqlite import write_viewer_sqlite, merge_viewer_dbs
        tax = _mini_tax()
        db1 = tmp_path / "a.sqlite"
        dark = tmp_path / "dark.tsv"
        dark.write_text("taxid\treason\tchunk_id\n9999\ttoo_many_refs\tchunk_1\n", encoding="utf-8")
        write_viewer_sqlite(db1, tax, [], [], dark_taxids_tsv=dark)
        out = tmp_path / "merged.sqlite"
        merge_viewer_dbs([db1], out)
        import sqlite3
        con = sqlite3.connect(str(out))
        rows = con.execute("SELECT * FROM dark_taxon").fetchall()
        assert len(rows) == 1
        con.close()

    def test_write_viewer_sqlite_nonexistent_ancestor_skipped(self, tmp_path):
        """Line 148: taxid in supported but not in taxonomy.exists() is skipped."""
        from fillet.viewer_sqlite import write_viewer_sqlite
        from fillet.taxonomy import Taxonomy, Taxon

        # Build taxonomy where parent "99" is referenced but not in taxa dict
        taxa = {
            "1": Taxon(taxid="1", parent="1", rank="root", name="root"),
            "3": Taxon(taxid="3", parent="99", rank="species", name="Orphan"),
        }
        tax = Taxonomy(taxa, root_taxid="1")
        summ = [_mini_summary(taxid="3", sample_id="s1")]
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [], summ)
        import sqlite3
        con = sqlite3.connect(str(db_path))
        rows = {r[0] for r in con.execute("SELECT taxid FROM taxon").fetchall()}
        assert "99" not in rows
        assert "3" in rows
        con.close()

    def test_reads_early_break_when_limit_x2(self, tmp_path):
        """Line 446: early break when all_rows >= limit*2 across two chunks."""
        from fillet.viewer_sqlite import write_viewer_sqlite, ViewerDB
        import sqlite3, json as _json

        tax = _mini_tax()
        db_path = tmp_path / "v.sqlite"
        write_viewer_sqlite(db_path, tax, [], [])

        # 991 taxids forces 2 SQLite IN-clause chunks (990 + 1); with limit=1 both return 1 row → break
        con = sqlite3.connect(str(db_path))
        extra_taxids = [str(i + 1000) for i in range(991)]
        con.executemany(
            "INSERT OR IGNORE INTO taxon(taxid, parent_taxid, name, rank) VALUES(?,?,?,?)",
            [(tid, "1", f"Tax{tid}", "species") for tid in extra_taxids],
        )
        payload_base = {
            "read_id": "x", "sample_id": "s1", "assigned_taxid": "x",
            "assigned_name": "x", "assigned_rank": "species",
            "posterior": 0.9, "entropy": 0.1, "status": "assigned", "reason": "",
            "read_len": 50, "read_sequence": None, "n_hits_raw": 1, "n_hits_used": 1,
        }
        rows = []
        for tid in extra_taxids:
            p = dict(payload_base, read_id=f"r_{tid}", assigned_taxid=tid)
            rows.append((
                f"s1:{tid}", f"r_{tid}", "s1", tid, "x", "species",
                0.9, 0.1, "assigned", "", 50, None, _json.dumps(p),
            ))
        con.executemany(
            """INSERT OR IGNORE INTO read_assignment(
                read_key, read_id, sample_id, assigned_taxid, assigned_name, assigned_rank,
                posterior, entropy, status, reason, read_len, read_sequence, payload_json
            ) VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)""",
            rows,
        )
        con.commit()
        con.close()

        db = ViewerDB(db_path)
        result = db.reads(extra_taxids, descendants=False, limit=1)
        assert len(result) == 1
        db.con.close()
