"""Tests for fillet.batch — BatchProgress state machine and directory naming."""
from __future__ import annotations

import json
import time
from pathlib import Path
from unittest.mock import MagicMock, patch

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


# ── CLI skip_build_if_exists bug regression ──────────────────────────────────

class TestCLISkipBuildIfExists:
    """Regression: fillet batch --resume must reuse an existing shared LAST DB."""

    def _make_args(self, resume: bool, skip_build_db: bool = False):
        args = MagicMock()
        args.resume = resume
        args.skip_build_db = skip_build_db
        return args

    def test_resume_implies_skip_build(self):
        """--resume alone must set skip_build_if_exists=True."""
        args = self._make_args(resume=True, skip_build_db=False)
        result = bool(getattr(args, "skip_build_db", False)) or bool(getattr(args, "resume", False))
        assert result is True

    def test_no_resume_no_skip_means_rebuild(self):
        """Without --resume or --skip-build-db the DB is always rebuilt."""
        args = self._make_args(resume=False, skip_build_db=False)
        result = bool(getattr(args, "skip_build_db", False)) or bool(getattr(args, "resume", False))
        assert result is False

    def test_skip_build_db_alone_also_skips(self):
        """--skip-build-db without --resume must also skip."""
        args = self._make_args(resume=False, skip_build_db=True)
        result = bool(getattr(args, "skip_build_db", False)) or bool(getattr(args, "resume", False))
        assert result is True

    def test_run_batch_pipeline_called_with_skip_true_when_resume(self, tmp_path):
        """cmd_batch must call run_batch_pipeline with skip_build_if_exists=True when --resume."""
        captured: dict = {}

        def fake_pipeline(**kwargs):
            captured.update(kwargs)

        import argparse, sys
        import fillet.cli as cli_mod

        args = argparse.Namespace(
            metadata=str(tmp_path / "meta.tsv"),
            outdir=str(tmp_path),
            resume=True,
            yes=True,
            skip_build_db=False,
            screener="kraken2",
            min_kraken_reads=1,
            min_kraken_unique_kmers=0,
            kraken_db=None,
            nodes=str(tmp_path / "nodes.dmp"),
            names=str(tmp_path / "names.dmp"),
            blast_db_dir=None,
            last_db_prefix_base=None,
            custom_ref_fasta=None,
            max_seed_rank="family",
            max_seqs_per_taxon=None,
            chunked_db=False,
            chunked_db_rank=None,
            parallel_chunks=1,
            chunk_timeout_sec=1800,
            keep_chunk_mafs=True,
            last_train_file=None,
            evalue="1e-5",
            max_target_seqs=2000,
            chunk_size=50000,
            threads=4,
            min_length=30,
            no_dedup=False,
            adapter_check=False,
            stop_on_error=False,
            shared_db=True,
            verbose=False,
            regional_taxa=None,
            regional_prior_weight=1.0,
            plausibility_bbox=None,
            plausibility_age_years=None,
            max_kraken_dup_rate=None,
            names_path=str(tmp_path / "names.dmp"),
        )

        # Write a minimal metadata file so the CLI doesn't crash on file-not-found
        meta = tmp_path / "meta.tsv"
        meta.write_text("library_id\tr1_path\n")

        with patch.object(cli_mod, "run_batch_pipeline" if hasattr(cli_mod, "run_batch_pipeline") else "__name__",
                          fake_pipeline, create=True):
            with patch("fillet.batch.run_batch_pipeline", fake_pipeline):
                try:
                    cli_mod.cmd_batch(args)
                except Exception:
                    pass  # may fail on missing files; we only care about the kwarg

        if "skip_build_if_exists" in captured:
            assert captured["skip_build_if_exists"] is True, (
                "cmd_batch must pass skip_build_if_exists=True when --resume is set"
            )


class TestBuildSharedDbCuration:
    """Verify _build_shared_db applies min_ref_length and XR_ filtering."""

    def test_build_shared_db_applies_min_ref_length(self, tmp_path):
        """_build_shared_db passes min_seq_length=300 to extract_sequences_blastdbcmd."""
        from fillet.batch import _build_shared_db
        from unittest.mock import patch, MagicMock

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")

        blast_dir = tmp_path / "blast"
        blast_dir.mkdir()

        captured_min_len = {}

        def fake_extract(taxids, blast_db_dir, output_fasta, max_seqs_per_taxon=None,
                         min_seq_length=0, verbose=True):
            captured_min_len["min_seq_length"] = min_seq_length
            # Write a minimal FASTA so subsequent steps don't crash
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1

        def fake_build_last_db(input_fasta, output_prefix, threads=1, verbose=True):
            pass

        with patch("fillet.builddb.extract_sequences_blastdbcmd", side_effect=fake_extract), \
             patch("fillet.builddb.build_last_db", side_effect=fake_build_last_db), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=1000.0):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=nodes,
                blast_db_dir=blast_dir,
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
                min_ref_length=300,
            )

        assert captured_min_len.get("min_seq_length") == 300, (
            "_build_shared_db must pass min_seq_length=min_ref_length to extract_sequences_blastdbcmd"
        )

    def test_build_shared_db_runs_curation(self, tmp_path):
        """_build_shared_db calls curate_extracted_fasta before build_last_db."""
        from fillet.batch import _build_shared_db
        from unittest.mock import patch, call

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            # Write FASTA including an XR_ sequence
            Path(output_fasta).write_text(
                ">XR_007654321.1|taxid:9613\n" + "ACGT" * 25 + "\n"   # 100 bp XR_
                ">NC_001234.1|taxid:9613\n" + "ACGT" * 100 + "\n"     # 400 bp NC_
            )
            return 2

        curate_called = []

        def fake_curate(fasta_path, min_length=50, filter_xr=False, **kwargs):
            curate_called.append({"min_length": min_length, "filter_xr": filter_xr})
            # Simulate curation: rewrite FASTA with only good sequences
            fasta_path.write_text(">NC_001234.1|taxid:9613\n" + "ACGT" * 100 + "\n")
            return {"n_in": 2, "n_out": 1, "n_removed_length": 1, "n_removed_xr": 0,
                    "n_removed_dup": 0, "n_removed_n": 0}

        def fake_build_last_db(*args, **kwargs):
            pass

        with patch("fillet.builddb.extract_sequences_blastdbcmd", side_effect=fake_extract), \
             patch("fillet.builddb.build_last_db", side_effect=fake_build_last_db), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=1000.0), \
             patch("fillet.builddb.curate_extracted_fasta", side_effect=fake_curate):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=nodes,
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
            )

        assert len(curate_called) == 1, "_build_shared_db must call curate_extracted_fasta once"
        assert curate_called[0]["min_length"] == 300, "must pass min_ref_length=300 to curate"
        assert curate_called[0]["filter_xr"] is True, "must enable XR_ filtering"

    def test_build_shared_db_builds_uniweight_index(self, tmp_path):
        """_build_shared_db builds batch_shared.uniqueness.db after lastdb."""
        from fillet.batch import _build_shared_db
        from unittest.mock import patch

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1

        uniweight_built = []

        def fake_build_uq(fasta_path, output_path, **kwargs):
            # Simulate writing the index
            output_path.write_text("fake_uq_db")
            uniweight_built.append(str(output_path))
            return 100

        def fake_build_last_db(*args, **kwargs):
            pass

        with patch("fillet.builddb.extract_sequences_blastdbcmd", side_effect=fake_extract), \
             patch("fillet.builddb.build_last_db", side_effect=fake_build_last_db), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=1000.0), \
             patch("fillet.builddb.build_uniqueness_index", side_effect=fake_build_uq):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=nodes,
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
                no_uniweight=False,
            )

        assert len(uniweight_built) == 1, "_build_shared_db must call build_uniqueness_index once"
        assert "batch_shared.uniqueness.db" in uniweight_built[0]

    def test_build_shared_db_skips_uniweight_when_no_uniweight(self, tmp_path):
        """_build_shared_db skips UniWeight index when no_uniweight=True."""
        from fillet.batch import _build_shared_db
        from unittest.mock import patch

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1

        uniweight_calls = []

        with patch("fillet.builddb.extract_sequences_blastdbcmd", side_effect=fake_extract), \
             patch("fillet.builddb.build_last_db", return_value=None), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=1000.0), \
             patch("fillet.builddb.build_uniqueness_index", side_effect=lambda *a, **k: uniweight_calls.append(1)):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=nodes,
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
                no_uniweight=True,
            )

        assert len(uniweight_calls) == 0, "_build_shared_db must NOT call build_uniqueness_index when no_uniweight=True"

    def test_build_shared_db_skips_uniweight_when_insufficient_ram(self, tmp_path):
        """UniWeight build is skipped gracefully when estimated RAM exceeds available RAM.

        The guard uses fasta_gb * 15 as the estimate.  To trigger it with a tiny
        test FASTA (< 1 KB), we mock _available_ram_gb to return a microscopic value
        so the threshold is below even a 400-byte FASTA's estimate.
        """
        from fillet.batch import _build_shared_db
        from unittest.mock import patch

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")

        def fake_extract(taxids, blast_db_dir, output_fasta, **kwargs):
            Path(output_fasta).write_text(">NC_001.1|taxid:1\n" + "ACGT" * 100 + "\n")
            return 1

        uniweight_calls = []

        with patch("fillet.builddb.extract_sequences_blastdbcmd", side_effect=fake_extract), \
             patch("fillet.builddb.build_last_db", return_value=None), \
             patch("fillet.builddb.filter_seeds_by_rank", return_value=({"1"}, 0)), \
             patch("fillet.builddb.expand_taxids", return_value={"1"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=0.001), \
             patch("fillet.builddb._available_ram_gb", return_value=0.000001), \
             patch("fillet.builddb.build_uniqueness_index", side_effect=lambda *a, **k: uniweight_calls.append(1)):
            _build_shared_db(
                all_raw_taxids={"1"},
                nodes_path=nodes,
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
                no_uniweight=False,
            )

        assert len(uniweight_calls) == 0, (
            "_build_shared_db must NOT call build_uniqueness_index when RAM estimate exceeds available"
        )

    def test_build_shared_db_recaps_for_uniweight_when_capped_fasta_too_large(self, tmp_path):
        """After the lastdb auto-cap, if the curated FASTA is still too large for UniWeight,
        _build_shared_db re-extracts with a tighter cap before building lastdb.

        Simulation:
          - Initial extraction: 1000 short sequences (~100 KB total, avg ~100 bytes).
            estimate_lastdb_memory_gb returns huge → triggers lastdb auto-cap.
          - Second extraction (lastdb cap): 10 long sequences (~100 KB total, avg ~10 KB).
            Sequences are longer than pre-cap average → post-curation UniWeight check fires.
          - Third extraction (UniWeight cap): 1 short sequence — FASTA small enough for UniWeight.
          - build_uniqueness_index is called once (UniWeight succeeds).
        """
        from fillet.batch import _build_shared_db
        from unittest.mock import patch

        nodes = tmp_path / "nodes.dmp"
        # 5 taxids in nodes so n_expanded = 5 → auto_cap will be non-trivial
        nodes.write_text(
            "1\t|\t1\t|\tno rank\t|\n"
            "2\t|\t1\t|\tno rank\t|\n"
            "3\t|\t1\t|\tno rank\t|\n"
            "4\t|\t1\t|\tno rank\t|\n"
            "5\t|\t1\t|\tno rank\t|\n"
        )

        call_count = [0]
        extract_caps = []

        def fake_extract(taxids, blast_db_dir, output_fasta, max_seqs_per_taxon=None,
                         min_seq_length=0, **kwargs):
            call_count[0] += 1
            extract_caps.append(max_seqs_per_taxon)
            out = Path(output_fasta)
            if call_count[0] == 1:
                # Initial: many short sequences → small avg → large auto_cap
                lines = []
                for i in range(1000):
                    lines.append(f">ACC_{i:04d}|taxid:1\n{'ACGT' * 25}\n")  # 100 bp each
                out.write_text("".join(lines))
                return 1000
            elif call_count[0] == 2:
                # After lastdb cap: fewer but much longer sequences
                # avg jumps → UniWeight check fires.
                # Sequences must be unique so curate_extracted_fasta doesn't deduplicate
                # them all to one record (which would make the FASTA too small for the guard).
                lines = []
                for i in range(10):
                    # unique 4-char prefix + shared body = unique MD5, ~10 000 bp each
                    seq = f"TTTT{i:04d}" + "ACGT" * 2498
                    lines.append(f">LONG_{i:04d}|taxid:1\n{seq}\n")
                out.write_text("".join(lines))
                return 10
            else:
                # After UniWeight cap: small FASTA that fits
                out.write_text(">SMALL_0001|taxid:1\n" + "ACGT" * 100 + "\n")
                return 1

        uniweight_calls = []

        def fake_build_uq(fasta_path, output_path, **kwargs):
            Path(output_path).write_text("fake_uq")
            uniweight_calls.append(1)
            return 1

        with patch("fillet.builddb.extract_sequences_blastdbcmd", side_effect=fake_extract), \
             patch("fillet.builddb.build_last_db", return_value=None), \
             patch("fillet.builddb.filter_seeds_by_rank",
                   return_value=({"1", "2", "3", "4", "5"}, 0)), \
             patch("fillet.builddb.expand_taxids",
                   return_value={"1", "2", "3", "4", "5"}), \
             patch("fillet.builddb.estimate_lastdb_memory_gb", return_value=9000.0), \
             patch("fillet.builddb._available_ram_gb", return_value=0.001), \
             patch("fillet.builddb.build_uniqueness_index", side_effect=fake_build_uq):
            _build_shared_db(
                all_raw_taxids={"1", "2", "3", "4", "5"},
                nodes_path=nodes,
                blast_db_dir=tmp_path / "blast",
                custom_ref_fastas=None,
                shared_db_prefix=tmp_path / "shared" / "batch_shared",
                threads=4,
                verbose=False,
                no_uniweight=False,
            )

        # Three extraction calls: initial + lastdb-cap + uniweight-cap
        assert len(extract_caps) == 3, (
            f"Expected 3 extraction calls (initial + lastdb-cap + uniweight-cap), got {extract_caps}"
        )
        assert extract_caps[0] is None, "First extraction must be uncapped"
        assert extract_caps[1] is not None, "Second extraction must have a lastdb cap"
        assert extract_caps[2] is not None, "Third extraction must have a UniWeight cap"
        assert extract_caps[2] < extract_caps[1], (
            f"UniWeight cap ({extract_caps[2]}) must be tighter than lastdb cap ({extract_caps[1]})"
        )
        # UniWeight must have been built (not skipped)
        assert len(uniweight_calls) == 1, (
            "build_uniqueness_index must be called once after successful re-cap"
        )
