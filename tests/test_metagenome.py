"""Integration tests for run_metagenome_pipeline.

All external I/O and subprocess calls are mocked so tests run without
BLAST databases, Kraken2 binaries, or large reference files.

Mock strategy
-------------
- Top-level imports in metagenome.py (resolved at module import time):
    fillet.metagenome.run_chunked_alignment
    fillet.metagenome.filter_seeds_by_rank
    fillet.metagenome.expand_taxids
    fillet.metagenome.extract_sequences_tier_sorted
    fillet.metagenome.build_last_db
    fillet.metagenome.count_fasta_records
- Lazy imports (resolved inside the function body each call):
    fillet.krakenutils.screen_reads / find_screener
    fillet.preprocessing.preprocess_reads / find_preprocessor
    fillet.cli.cmd_classify
    fillet.builddb.find_default_train_file
"""
from __future__ import annotations

from pathlib import Path
from unittest.mock import MagicMock, patch, call

import pytest

from fillet.align import AlignResult


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

@pytest.fixture()
def fasta_query(tmp_path: Path) -> Path:
    """Minimal one-read FASTA file."""
    p = tmp_path / "sample.fasta"
    p.write_text(">read1\nACGTACGTACGTACGTACGTACGT\n", encoding="utf-8")
    return p


@pytest.fixture()
def nodes_file(tmp_path: Path) -> Path:
    """Tiny nodes.dmp (not read by mocked pipeline calls, but required as arg)."""
    p = tmp_path / "nodes.dmp"
    p.write_text(
        "1\t|\t1\t|\tno rank\t|\n"
        "9606\t|\t9605\t|\tspecies\t|\n"
        "9031\t|\t8782\t|\tspecies\t|\n",
        encoding="utf-8",
    )
    return p


@pytest.fixture()
def pipeline_kwargs(tmp_path: Path, fasta_query: Path, nodes_file: Path) -> dict:
    """Baseline keyword arguments for run_metagenome_pipeline."""
    return dict(
        query=str(fasta_query),
        sample_id="test_sample",
        outdir=str(tmp_path / "out"),
        nodes_path=str(nodes_file),
        blast_db_dir="/fake/blast_db",
        kraken_db="/fake/kraken_db",
        last_train_file="/fake/train.model",
        max_seqs_per_taxon=100,  # bypass memory-cap block in pipeline
        chunked_db=False,        # tests exercise the single-DB path; chunked is tested separately
        verbose=False,
        yes=True,
    )


def _make_mocks(tmp_path: Path) -> dict:
    """Return a dict of MagicMock objects for all pipeline externals."""
    return {
        "screen_reads": MagicMock(return_value=(
            {"9606", "9031"},
            tmp_path / "screen.report",
            "kraken2",
            None,
        )),
        "find_screener": MagicMock(return_value=("/usr/bin/kraken2", "kraken2")),
        "filter_seeds": MagicMock(return_value=({"9606", "9031"}, 2)),
        "expand_taxids": MagicMock(return_value={"9606", "9031", "9603"}),
        "extract_blast": MagicMock(return_value=(150, {})),
        "kingdom_map": MagicMock(return_value={}),
        "filter_ref_seqs": MagicMock(return_value={
            "n_in": 150, "n_out": 150, "n_removed_adapter": 0,
            "n_removed_complexity": 0, "n_removed_n": 0, "n_removed_length": 0,
        }),
        "build_last": MagicMock(return_value=None),
        "align": MagicMock(return_value=AlignResult(output=Path("/fake/out.maf"), chunks_total=3, chunks_done=3, resumed_chunks=1)),
        "classify": MagicMock(return_value=None),
        "count_fasta": MagicMock(return_value=500),
        "find_train": MagicMock(return_value="/fake/train.model"),
        "find_preprocessor": MagicMock(return_value=("/usr/bin/fastp", "fastp")),
        "preprocess_reads": MagicMock(return_value=(
            tmp_path / "preprocessed.fasta",
            {"after_trim": 480, "after_dedup": 450, "after_adapter_check": 450},
        )),
    }


def _apply_mocks(monkeypatch, mocks: dict) -> None:
    monkeypatch.setattr("fillet.krakenutils.screen_reads",    mocks["screen_reads"])
    monkeypatch.setattr("fillet.krakenutils.find_screener",   mocks["find_screener"])
    monkeypatch.setattr("fillet.metagenome.filter_seeds_by_rank",        mocks["filter_seeds"])
    monkeypatch.setattr("fillet.metagenome.expand_taxids",               mocks["expand_taxids"])
    monkeypatch.setattr("fillet.metagenome.extract_sequences_tier_sorted", mocks["extract_blast"])
    monkeypatch.setattr("fillet.builddb.build_taxon_kingdom_map_from_nodes", mocks["kingdom_map"])
    monkeypatch.setattr("fillet.builddb.filter_reference_sequences",      mocks["filter_ref_seqs"])
    monkeypatch.setattr("fillet.metagenome.build_last_db",               mocks["build_last"])
    monkeypatch.setattr("fillet.metagenome.run_chunked_alignment",        mocks["align"])
    monkeypatch.setattr("fillet.cli.cmd_classify",                        mocks["classify"])
    monkeypatch.setattr("fillet.metagenome.count_fasta_records",          mocks["count_fasta"])
    monkeypatch.setattr("fillet.builddb.find_default_train_file",         mocks["find_train"])
    monkeypatch.setattr("fillet.preprocessing.find_preprocessor",         mocks["find_preprocessor"])
    monkeypatch.setattr("fillet.preprocessing.preprocess_reads",          mocks["preprocess_reads"])


# ---------------------------------------------------------------------------
# Stage sequencing tests
# ---------------------------------------------------------------------------

class TestPipelineStageSequencing:
    def test_all_stages_called_with_fasta_query(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs)

        mocks["screen_reads"].assert_called_once()
        mocks["filter_seeds"].assert_called_once()
        mocks["expand_taxids"].assert_called_once()
        mocks["extract_blast"].assert_called_once()
        mocks["build_last"].assert_called_once()
        mocks["align"].assert_called_once()
        mocks["classify"].assert_called_once()

    def test_preprocessing_stage_called_with_fastq(
        self, tmp_path, nodes_file, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        r1 = tmp_path / "r1.fastq.gz"
        r1.write_text("@r1\nACGT\n+\nIIII\n")

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            fastq_r1=str(r1),
            sample_id="pe_sample",
            outdir=str(tmp_path / "out_pe"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )

        mocks["preprocess_reads"].assert_called_once()
        mocks["screen_reads"].assert_called_once()
        mocks["align"].assert_called_once()
        mocks["classify"].assert_called_once()

    def test_preprocessing_not_called_for_fasta_query(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs)

        mocks["preprocess_reads"].assert_not_called()


# ---------------------------------------------------------------------------
# max_seed_rank / filter_seeds_by_rank integration
# ---------------------------------------------------------------------------

class TestMaxSeedRank:
    def test_filter_called_with_max_seed_rank(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs, max_seed_rank="genus")

        args, kwargs = mocks["filter_seeds"].call_args
        assert args[2] == "genus" or kwargs.get("max_seed_rank") == "genus"

    def test_filter_receives_screener_taxids(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        screener_taxids = {"111", "222", "333"}
        mocks = _make_mocks(tmp_path)
        mocks["screen_reads"].return_value = (
            screener_taxids, tmp_path / "report", "kraken2", None
        )
        mocks["filter_seeds"].return_value = (screener_taxids, 0)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs)

        filter_call_args = mocks["filter_seeds"].call_args[0]
        passed_taxids = set(filter_call_args[0])
        assert passed_taxids == screener_taxids

    def test_expand_receives_filtered_taxids(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        filtered = {"9606", "9031"}
        mocks = _make_mocks(tmp_path)
        mocks["filter_seeds"].return_value = (filtered, 5)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs)

        expand_call_args = mocks["expand_taxids"].call_args[0]
        assert set(expand_call_args[0]) == filtered

    def test_high_rank_seeds_dropped_count_in_result(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        # filter_seeds_by_rank drops 10 high-rank seeds — this is reported via disp
        # but does not raise. The pipeline should still complete.
        mocks = _make_mocks(tmp_path)
        mocks["filter_seeds"].return_value = ({"9606"}, 10)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(**pipeline_kwargs)

        assert isinstance(result, dict)
        mocks["classify"].assert_called_once()


# ---------------------------------------------------------------------------
# taxid_file bypass
# ---------------------------------------------------------------------------

class TestTaxidFileBypass:
    def test_screen_reads_not_called_with_taxid_file(
        self, tmp_path, nodes_file, fasta_query, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        taxid_file = tmp_path / "taxids.txt"
        taxid_file.write_text("9606\n9031\n", encoding="utf-8")

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="bypass_sample",
            outdir=str(tmp_path / "out_bypass"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            taxid_file=str(taxid_file),
            last_train_file="/fake/train",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )

        mocks["screen_reads"].assert_not_called()
        mocks["filter_seeds"].assert_called_once()
        mocks["align"].assert_called_once()

    def test_taxids_from_file_passed_to_filter(
        self, tmp_path, nodes_file, fasta_query, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        taxid_file = tmp_path / "taxids.txt"
        taxid_file.write_text("1111\n2222\n3333\n", encoding="utf-8")

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="file_sample",
            outdir=str(tmp_path / "out_file"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            taxid_file=str(taxid_file),
            last_train_file="/fake/train",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )

        filter_taxids = set(mocks["filter_seeds"].call_args[0][0])
        assert filter_taxids == {"1111", "2222", "3333"}


# ---------------------------------------------------------------------------
# skip_build_if_exists
# ---------------------------------------------------------------------------

class TestSkipBuildIfExists:
    def test_build_last_not_called_when_db_exists(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        # Create the sentinel file that _db_exists() checks for (.suf extension)
        last_prefix = tmp_path / "out" / "subset_last_db" / "test_sample"
        last_prefix.parent.mkdir(parents=True, exist_ok=True)
        (last_prefix.parent / (last_prefix.name + ".suf")).touch()

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs, skip_build_if_exists=True)

        mocks["build_last"].assert_not_called()
        mocks["extract_blast"].assert_not_called()
        # Alignment and classify still run
        mocks["align"].assert_called_once()
        mocks["classify"].assert_called_once()

    def test_build_last_called_when_skip_false(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs, skip_build_if_exists=False)

        mocks["build_last"].assert_called_once()

    def test_verbose_logs_when_db_already_exists(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        """verbose=True with existing DB triggers info and stage_done log lines."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        last_prefix = tmp_path / "out" / "subset_last_db" / "test_sample"
        last_prefix.parent.mkdir(parents=True, exist_ok=True)
        (last_prefix.parent / (last_prefix.name + ".suf")).touch()

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(
            **{**pipeline_kwargs, "verbose": True},
            skip_build_if_exists=True,
        )

        mocks["build_last"].assert_not_called()
        assert result["n_sequences"] == "cached"


# ---------------------------------------------------------------------------
# Error conditions
# ---------------------------------------------------------------------------

class TestErrorConditions:
    def test_empty_screener_result_raises(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        mocks["screen_reads"].return_value = (set(), tmp_path / "report", "kraken2", None)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        with pytest.raises(RuntimeError, match="No taxa found"):
            run_metagenome_pipeline(**pipeline_kwargs)

    def test_no_blast_db_and_no_custom_refs_raises(
        self, tmp_path, nodes_file, fasta_query, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        with pytest.raises(ValueError, match="blast-db-dir"):
            run_metagenome_pipeline(
                query=str(fasta_query),
                sample_id="no_db_sample",
                outdir=str(tmp_path / "out_nodb"),
                nodes_path=str(nodes_file),
                blast_db_dir=None,          # no BLAST DB
                custom_ref_fastas=None,     # no custom refs either
                kraken_db="/fake/kraken_db",
                last_train_file="/fake/train",
                max_seqs_per_taxon=100,
                verbose=False,
                yes=True,
            )

    def test_no_query_and_no_fastq_raises(
        self, tmp_path, nodes_file, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        with pytest.raises(ValueError, match="query"):
            run_metagenome_pipeline(
                sample_id="no_input_sample",
                outdir=str(tmp_path / "out_noinput"),
                nodes_path=str(nodes_file),
                blast_db_dir="/fake/blast_db",
                kraken_db="/fake/kraken_db",
                last_train_file="/fake/train",
                verbose=False,
                yes=True,
            )

    def test_count_fasta_exception_does_not_abort(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        """count_fasta_records raising is silently swallowed; pipeline completes."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        mocks["count_fasta"].side_effect = OSError("fake IO error")

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(**pipeline_kwargs)
        assert "taxids_from_screener" in result

    def test_no_kraken_db_no_taxid_file_raises(
        self, tmp_path, nodes_file, fasta_query, monkeypatch
    ):
        """do_screening=True with kraken_db=None and taxid_file=None raises ValueError."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        with pytest.raises(ValueError, match="kraken-db"):
            run_metagenome_pipeline(
                query=str(fasta_query),
                sample_id="no_kraken_sample",
                outdir=str(tmp_path / "out_nokraken"),
                nodes_path=str(nodes_file),
                blast_db_dir="/fake/blast_db",
                kraken_db=None,
                taxid_file=None,
                last_train_file="/fake/train",
                max_seqs_per_taxon=100,
                verbose=False,
                yes=True,
            )


# ---------------------------------------------------------------------------
# last_threads parameter
# ---------------------------------------------------------------------------

class TestLastThreadsParam:
    def test_last_threads_overrides_threads_for_alignment(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs, threads=16, last_threads=8)

        _, kwargs = mocks["align"].call_args
        assert kwargs.get("last_threads") == 8

    def test_threads_used_when_last_threads_not_set(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs, threads=24)

        _, kwargs = mocks["align"].call_args
        assert kwargs.get("last_threads") == 24


# ---------------------------------------------------------------------------
# Return dict
# ---------------------------------------------------------------------------

class TestReturnDict:
    def test_result_has_expected_keys(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(**pipeline_kwargs)

        assert "taxids_from_screener" in result
        assert "taxids_expanded" in result
        assert "n_sequences" in result
        assert "align_chunks" in result
        assert "align_resumed" in result

    def test_result_includes_maf_path(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        """2026-07 audit finding: result["maf_path"] was never set anywhere in
        run_metagenome_pipeline() -- only a SEPARATE local dict written to
        pipeline_runtime.json had a "maf_path" key. batch.py's merged-replicate
        (.fltmerge) logic reads exactly this key off the RETURNED result dict for
        every completed sample (`r.get("maf_path")`) to find each one's MAF for
        merge_mafs() -- since the key was always missing, maf_paths_for_group was
        always empty, the `< 2` completed-count check always fired, and no
        merged-replicate group was ever actually merged via `fillet batch`."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(**pipeline_kwargs)

        expected_maf = (
            Path(pipeline_kwargs["outdir"]) / "RunData" / "test_sample"
            / "alignment" / "test_sample.last.maf"
        )
        assert result.get("maf_path") == str(expected_maf), (
            f"expected result['maf_path'] == {expected_maf}, got {result.get('maf_path')!r}"
        )
        assert "last_db_prefix" in result

    def test_taxids_from_screener_matches_mock(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        mocks["screen_reads"].return_value = (
            {"a", "b", "c", "d", "e"}, tmp_path / "r", "kraken2", None
        )
        mocks["filter_seeds"].return_value = ({"a", "b", "c", "d", "e"}, 0)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(**pipeline_kwargs)

        assert result["taxids_from_screener"] == 5

    def test_align_chunks_from_mock(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        mocks["align"].return_value = AlignResult(output=Path("/fake/out.maf"), chunks_total=7, chunks_done=7, resumed_chunks=3)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(**pipeline_kwargs)

        assert result["align_chunks"] == 7
        assert result["align_resumed"] == 3

    def test_sqlite_path_none_when_classify_writes_nothing(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(**pipeline_kwargs)

        # cmd_classify is mocked — no .sqlite written → path is None
        assert result.get("sqlite_path") is None

    def test_sqlite_path_set_when_file_exists(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        outdir = tmp_path / "out"

        def _write_sqlite(*a, **kw):
            lib_dir = outdir / "Libraries"
            lib_dir.mkdir(parents=True, exist_ok=True)
            (lib_dir / "test_sample.fillet").touch()

        mocks["classify"].side_effect = _write_sqlite

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(**pipeline_kwargs)

        assert result["sqlite_path"] is not None
        assert result["sqlite_path"].endswith(".fillet")


# ---------------------------------------------------------------------------
# from_stage tests
# ---------------------------------------------------------------------------

class TestFromStage:
    """Tests for --from-stage step-into functionality."""

    def _base_kwargs(self, tmp_path: Path, nodes_file: Path) -> dict:
        return dict(
            sample_id="fs_sample",
            outdir=str(tmp_path / "out"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )

    def test_from_classify_skips_screen_build_align(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """from_stage=classify runs only SmartLCA; all other stages skipped."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        outdir = tmp_path / "out"
        outdir.mkdir(parents=True, exist_ok=True)
        query = tmp_path / "reads.fasta"
        query.write_text(">r1\nACGT\n")

        # Create fake MAF and LAST DB so validation passes
        maf = outdir / "fs_sample.last.maf"
        maf.write_text("# fake maf\n")
        db_dir = outdir / "subset_last_db"
        db_dir.mkdir(parents=True, exist_ok=True)
        (db_dir / "fs_sample.suf").write_text("")

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            **self._base_kwargs(tmp_path, nodes_file),
            query=str(query),
            from_stage="classify",
        )

        mocks["screen_reads"].assert_not_called()
        mocks["filter_seeds"].assert_not_called()
        mocks["expand_taxids"].assert_not_called()
        mocks["extract_blast"].assert_not_called()
        mocks["build_last"].assert_not_called()
        mocks["align"].assert_not_called()
        mocks["classify"].assert_called_once()

    def test_from_classify_explicit_maf(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """--maf overrides default MAF path when from_stage=classify."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        outdir = tmp_path / "out"
        outdir.mkdir(parents=True, exist_ok=True)
        query = tmp_path / "reads.fasta"
        query.write_text(">r1\nACGT\n")
        explicit_maf = tmp_path / "my.custom.maf"
        explicit_maf.write_text("# custom maf\n")
        db_dir = outdir / "subset_last_db"
        db_dir.mkdir(parents=True, exist_ok=True)
        (db_dir / "fs_sample.suf").write_text("")

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            **self._base_kwargs(tmp_path, nodes_file),
            query=str(query),
            from_stage="classify",
            maf_path=str(explicit_maf),
        )
        mocks["classify"].assert_called_once()

    def test_from_classify_missing_maf_raises(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """from_stage=classify with no MAF file raises FileNotFoundError."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        outdir = tmp_path / "out"
        outdir.mkdir(parents=True, exist_ok=True)
        query = tmp_path / "reads.fasta"
        query.write_text(">r1\nACGT\n")
        db_dir = outdir / "subset_last_db"
        db_dir.mkdir(parents=True, exist_ok=True)
        (db_dir / "fs_sample.suf").write_text("")

        from fillet.metagenome import run_metagenome_pipeline
        import pytest
        with pytest.raises(FileNotFoundError, match="MAF file"):
            run_metagenome_pipeline(
                **self._base_kwargs(tmp_path, nodes_file),
                query=str(query),
                from_stage="classify",
            )

    def test_from_align_skips_screen_and_build(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """from_stage=align runs alignment + classification; skips screen/build."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        outdir = tmp_path / "out"
        outdir.mkdir(parents=True, exist_ok=True)
        query = tmp_path / "reads.fasta"
        query.write_text(">r1\nACGT\n")
        db_dir = outdir / "subset_last_db"
        db_dir.mkdir(parents=True, exist_ok=True)
        (db_dir / "fs_sample.suf").write_text("")

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            **self._base_kwargs(tmp_path, nodes_file),
            query=str(query),
            from_stage="align",
        )

        mocks["screen_reads"].assert_not_called()
        mocks["filter_seeds"].assert_not_called()
        mocks["expand_taxids"].assert_not_called()
        mocks["extract_blast"].assert_not_called()
        mocks["build_last"].assert_not_called()
        mocks["align"].assert_called_once()
        mocks["classify"].assert_called_once()

    def test_from_align_missing_db_raises(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """from_stage=align with no existing DB raises FileNotFoundError."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        outdir = tmp_path / "out"
        outdir.mkdir(parents=True, exist_ok=True)
        query = tmp_path / "reads.fasta"
        query.write_text(">r1\nACGT\n")
        # No DB created

        from fillet.metagenome import run_metagenome_pipeline
        import pytest
        with pytest.raises(FileNotFoundError, match="LAST DB"):
            run_metagenome_pipeline(
                **self._base_kwargs(tmp_path, nodes_file),
                query=str(query),
                from_stage="align",
            )

    def test_from_classify_auto_discovers_query(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """from_stage=classify without --query finds the dedup.fasta from preprocessing."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        outdir = tmp_path / "out"
        prep_dir = outdir / "preprocessing"
        prep_dir.mkdir(parents=True, exist_ok=True)
        (prep_dir / "fs_sample.dedup.fasta").write_text(">r1\nACGT\n")

        maf = outdir / "fs_sample.last.maf"
        maf.write_text("# fake maf\n")
        db_dir = outdir / "subset_last_db"
        db_dir.mkdir(parents=True, exist_ok=True)
        (db_dir / "fs_sample.suf").write_text("")

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            **self._base_kwargs(tmp_path, nodes_file),
            # no query — should auto-discover
            from_stage="classify",
        )
        mocks["classify"].assert_called_once()

    def test_from_build_db_auto_discovers_screening_report(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """from_stage=build-db without --taxid-file finds the existing krakenuniq report."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        outdir = tmp_path / "out"
        outdir.mkdir(parents=True, exist_ok=True)
        screen_dir = outdir / "screening"
        screen_dir.mkdir(parents=True, exist_ok=True)
        report = screen_dir / "fs_sample.krakenuniq.report.txt"
        report.write_text("# fake krakenuniq report\n%\treads\ttaxReads\tkmers\tdup\tcov\ttaxID\trank\ttaxName\n")

        query = tmp_path / "reads.fasta"
        query.write_text(">r1\nACGTACGTACGTACGTACGTACGT\n")

        parse_mock = MagicMock(return_value={"9999", "55153"})
        monkeypatch.setattr("fillet.krakenutils.parse_krakenuniq_report", parse_mock)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            **self._base_kwargs(tmp_path, nodes_file),
            query=str(query),
            from_stage="build-db",
        )

        parse_mock.assert_called_once()
        mocks["screen_reads"].assert_not_called()
        mocks["extract_blast"].assert_called_once()
        mocks["align"].assert_called_once()
        mocks["classify"].assert_called_once()

    def test_from_build_db_missing_report_raises(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """from_stage=build-db without report and no --taxid-file raises ValueError."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        outdir = tmp_path / "out"
        outdir.mkdir(parents=True, exist_ok=True)
        query = tmp_path / "reads.fasta"
        query.write_text(">r1\nACGTACGTACGTACGTACGTACGT\n")

        from fillet.metagenome import run_metagenome_pipeline
        with pytest.raises(ValueError, match="build-db"):
            run_metagenome_pipeline(
                **self._base_kwargs(tmp_path, nodes_file),
                query=str(query),
                from_stage="build-db",
            )

    def test_from_build_db_with_explicit_taxid_file(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """from_stage=build-db with taxid_file bypasses auto-discovery."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        outdir = tmp_path / "out"
        outdir.mkdir(parents=True, exist_ok=True)
        query = tmp_path / "reads.fasta"
        query.write_text(">r1\nACGTACGTACGTACGTACGTACGT\n")

        taxid_file = tmp_path / "taxids.txt"
        taxid_file.write_text("9606\n10090\n", encoding="utf-8")

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            **self._base_kwargs(tmp_path, nodes_file),
            query=str(query),
            from_stage="build-db",
            taxid_file=str(taxid_file),
        )

        mocks["screen_reads"].assert_not_called()
        mocks["extract_blast"].assert_called_once()
        mocks["align"].assert_called_once()


class TestBatchMetagenomePipelineForwardsSimMetadataFile:
    """Simulation Mode Phase F's --simulation-metadata support: every
    per-sample align+classify call site inside run_batch_metagenome_pipeline
    must forward sim_metadata_file, otherwise the flag silently does nothing
    for `fillet batch-metagenome` even though the parameter exists on
    run_batch_metagenome_pipeline's own signature -- same regression class
    as batch.py's lca_overrides/sim_metadata_file forwarding checks
    (test_batch.py). Since pipeline/TUI unification Phase D.2, both of this
    function's call sites go through the shared run_sample_align_classify()
    adapter (metagenome.py) -- sim_metadata_file is now forwarded via the
    single shared AlignClassifyConfig construction, not repeated at each
    call site, so that's the one place a dropped/mistyped value would hide."""

    def test_forwards_sim_metadata_file(self):
        import ast
        import inspect
        import fillet.metagenome as metagenome_mod

        source = inspect.getsource(metagenome_mod.run_batch_metagenome_pipeline)
        tree = ast.parse(source)

        config_calls = [
            node for node in ast.walk(tree)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "AlignClassifyConfig"
        ]
        assert len(config_calls) >= 1, (
            "expected an AlignClassifyConfig(...) construction in "
            "run_batch_metagenome_pipeline"
        )
        for call in config_calls:
            kwargs_by_name = {kw.arg: kw.value for kw in call.keywords}
            assert "sim_metadata_file" in kwargs_by_name, (
                f"AlignClassifyConfig(...) at line {call.lineno} is missing sim_metadata_file"
            )
            value_src = ast.unparse(kwargs_by_name["sim_metadata_file"])
            assert value_src == "sim_metadata_file", (
                f"AlignClassifyConfig(...) at line {call.lineno} passes "
                f"sim_metadata_file={value_src!r}, expected the real sim_metadata_file variable"
            )

        # Both per-sample call sites (Phase 2's first-sample build-db,
        # Phase 3's per-remaining-sample align) must actually route through
        # the shared adapter -- confirms the config isn't built but unused.
        call_sites = [
            node for node in ast.walk(tree)
            if isinstance(node, ast.Call)
            and (
                (isinstance(node.func, ast.Name) and node.func.id == "run_sample_align_classify")
                or (
                    isinstance(node.func, ast.Name) and node.func.id == "_guarded"
                    and node.args and isinstance(node.args[0], ast.Name)
                    and node.args[0].id == "run_sample_align_classify"
                )
            )
        ]
        assert len(call_sites) >= 2, (
            f"expected >=2 run_sample_align_classify call sites in "
            f"run_batch_metagenome_pipeline, found {len(call_sites)}"
        )


class TestBatchMetagenomePipelineForwardsAfterDedupOverride:
    """reads_per_million's denominator plumbing (see
    TestSampleDepthsOverrideCliWiring in test_cli.py for the consumer side):
    both of run_batch_metagenome_pipeline's run_sample_align_classify call
    sites skip Stage 0 (an already-screened `query` is supplied), so
    run_metagenome_pipeline's own prep_stats stays {} and could never derive
    after_dedup_override itself -- each call site must forward it explicitly
    from screened[sid]["preprocess_stats"]["after_dedup"], exactly mirroring
    how sim_dedup_dropped_path is already forwarded from the sibling
    dedup_dropped_path key in the same dict. A call site silently missing
    this kwarg leaves rpm's denominator falling back to assignment-row counts
    for `fillet batch-metagenome` specifically, even though the same fix
    already works for `fillet batch`."""

    def test_every_call_site_forwards_after_dedup_override(self):
        import ast
        import inspect
        import fillet.metagenome as metagenome_mod

        source = inspect.getsource(metagenome_mod.run_batch_metagenome_pipeline)
        tree = ast.parse(source)

        call_sites = [
            node for node in ast.walk(tree)
            if isinstance(node, ast.Call)
            and (
                (isinstance(node.func, ast.Name) and node.func.id == "run_sample_align_classify")
                or (
                    isinstance(node.func, ast.Name) and node.func.id == "_guarded"
                    and node.args and isinstance(node.args[0], ast.Name)
                    and node.args[0].id == "run_sample_align_classify"
                )
            )
        ]
        assert len(call_sites) >= 2, (
            f"expected >=2 run_sample_align_classify call sites in "
            f"run_batch_metagenome_pipeline, found {len(call_sites)}"
        )
        for call in call_sites:
            kwargs_by_name = {kw.arg: kw.value for kw in call.keywords}
            assert "after_dedup_override" in kwargs_by_name, (
                f"run_sample_align_classify(...) call at line {call.lineno} is missing "
                f"after_dedup_override -- reads_per_million will silently fall back to "
                f"assignment-row counts for this call site"
            )
            assert "sim_dedup_dropped_path" in kwargs_by_name, (
                f"run_sample_align_classify(...) call at line {call.lineno} is missing "
                f"sim_dedup_dropped_path (sanity check that the AST match itself is sound)"
            )
            # Should read (directly, or via an intermediate variable -- both
            # patterns are used at the two real call sites) from the same
            # screened[sid]["preprocess_stats"]["after_dedup"] key as its
            # sim_dedup_dropped_path sibling reads "dedup_dropped_path" from
            # -- not a literal None/0 that would silently no-op the override.
            value_src = ast.unparse(kwargs_by_name["after_dedup_override"])
            assert "after_dedup" in value_src, (
                f"run_sample_align_classify(...) call at line {call.lineno} passes "
                f"after_dedup_override={value_src!r}, expected it derived (directly or via an "
                f"intermediate variable) from preprocess_stats[\"after_dedup\"] like its "
                f"sim_dedup_dropped_path sibling"
            )
            if "[" in value_src:  # the direct-expression call site, not the variable-name one
                assert "preprocess_stats" in value_src, (
                    f"run_sample_align_classify(...) call at line {call.lineno} passes "
                    f"after_dedup_override={value_src!r} without going through preprocess_stats"
                )


class TestRpmDenominatorSelfDescribes:
    """run_metagenome_pipeline writes a "rpm_denominator" pipeline_param
    ("input_reads" vs "assignment_rows") so a downstream consumer comparing
    reads_per_million across files can detect a denominator mismatch instead
    of silently comparing two different things (see the comment above its
    write site in metagenome.py). It is derived from whether
    classify_args.__sample_depths_override__ (set from after_dedup_override,
    see D2 above) or classify_args.depth_file ended up populated -- confirms
    that plumbing actually reaches this specific self-describing field, not
    just reads_per_million's own arithmetic."""

    def _write_pipeline_params_spy(self, monkeypatch):
        spy = MagicMock(return_value=None)
        monkeypatch.setattr("fillet.viewer_sqlite.write_pipeline_params", spy)
        return spy

    def _make_classify_create_fillet(self, tmp_path, sample_id):
        def _side_effect(classify_args):
            flat = tmp_path / "out" / f"{sample_id}.fillet"
            flat.parent.mkdir(parents=True, exist_ok=True)
            import sqlite3
            con = sqlite3.connect(str(flat))
            con.close()
            return None
        return _side_effect

    def test_input_reads_when_after_dedup_override_given(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        mocks["classify"].side_effect = self._make_classify_create_fillet(tmp_path, "test_sample")
        _apply_mocks(monkeypatch, mocks)
        spy = self._write_pipeline_params_spy(monkeypatch)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs, after_dedup_override=450)

        assert spy.called, "write_pipeline_params was never called (rpm_denominator write silently skipped/failed)"
        args, kwargs = spy.call_args
        params = args[2] if len(args) >= 3 else kwargs["params"]
        assert params["rpm_denominator"] == "input_reads", (
            f"expected rpm_denominator='input_reads' when after_dedup_override is set, "
            f"got {params['rpm_denominator']!r}"
        )

    def test_assignment_rows_when_no_override_and_no_depth_file(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        mocks["classify"].side_effect = self._make_classify_create_fillet(tmp_path, "test_sample")
        _apply_mocks(monkeypatch, mocks)
        spy = self._write_pipeline_params_spy(monkeypatch)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs)

        assert spy.called, "write_pipeline_params was never called (rpm_denominator write silently skipped/failed)"
        args, kwargs = spy.call_args
        params = args[2] if len(args) >= 3 else kwargs["params"]
        assert params["rpm_denominator"] == "assignment_rows", (
            f"expected rpm_denominator='assignment_rows' with no override/depth-file, "
            f"got {params['rpm_denominator']!r}"
        )


class TestCompositeVersionPipelineParam:
    """run_metagenome_pipeline writes an explicit "composite_version" pipeline_param
    (Cluster 2c) naming which TaxonSummary field (composite_authenticity="1" vs.
    composite_authenticity_v2="2") is the official/gating score for this file --
    consumers must branch on this field, never on whether composite_authenticity_v2
    happens to be populated. It records the value the run actually used: the flag if
    given, else the merged default_config.toml + --config value."""

    def _write_pipeline_params_spy(self, monkeypatch):
        spy = MagicMock(return_value=None)
        monkeypatch.setattr("fillet.viewer_sqlite.write_pipeline_params", spy)
        return spy

    def _make_classify_create_fillet(self, tmp_path, sample_id):
        def _side_effect(classify_args):
            flat = tmp_path / "out" / f"{sample_id}.fillet"
            flat.parent.mkdir(parents=True, exist_ok=True)
            import sqlite3
            con = sqlite3.connect(str(flat))
            con.close()
            return None
        return _side_effect

    def test_composite_version_without_flag_records_shipped_default(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        mocks["classify"].side_effect = self._make_classify_create_fillet(tmp_path, "test_sample")
        _apply_mocks(monkeypatch, mocks)
        spy = self._write_pipeline_params_spy(monkeypatch)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs)

        assert spy.called, "write_pipeline_params was never called (composite_version write silently skipped/failed)"
        args, kwargs = spy.call_args
        params = args[2] if len(args) >= 3 else kwargs["params"]
        # No flag and no config file: the classifier gates with default_config.toml's
        # value, so the provenance must say so.
        assert params["composite_version"] == "hybrid_above_genus", (
            f"expected the shipped default 'hybrid_above_genus', got "
            f"{params.get('composite_version')!r}"
        )

    def test_composite_version_from_config_file_is_recorded(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        mocks["classify"].side_effect = self._make_classify_create_fillet(tmp_path, "test_sample")
        _apply_mocks(monkeypatch, mocks)
        spy = self._write_pipeline_params_spy(monkeypatch)
        cfg_path = tmp_path / "hybrid.toml"
        cfg_path.write_text('[summary]\ncomposite_version = "hybrid"\n', encoding="utf-8")

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs, config=str(cfg_path))

        assert spy.called
        args, kwargs = spy.call_args
        params = args[2] if len(args) >= 3 else kwargs["params"]
        assert params["composite_version"] == "hybrid", (
            f"a run whose config file selects 'hybrid' must record it, got "
            f"{params.get('composite_version')!r}"
        )

    def test_composite_version_hybrid_is_recorded_not_silently_overwritten(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        """Found during Cluster 6's final review: composite_version was previously
        HARDCODED to "1" at the pipeline_params write site regardless of what the
        real run actually used -- a "hybrid" run would silently record "1" in its own
        provenance while ALSO correctly recording min_composite_authenticity_v2
        alongside it (that one came from the generic QUICK_LCA_FLAGS loop, which was
        never reached for composite_version because the hardcoded key already
        "existed" in the params dict), producing an internally inconsistent record
        that lies about which filter actually gated the output. This asserts the
        real run-time value is what gets written."""
        mocks = _make_mocks(tmp_path)
        mocks["classify"].side_effect = self._make_classify_create_fillet(tmp_path, "test_sample")
        _apply_mocks(monkeypatch, mocks)
        spy = self._write_pipeline_params_spy(monkeypatch)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            **pipeline_kwargs,
            lca_overrides={"composite_version": "hybrid", "min_composite_authenticity_v2": 0.44},
        )

        assert spy.called
        args, kwargs = spy.call_args
        params = args[2] if len(args) >= 3 else kwargs["params"]
        assert params["composite_version"] == "hybrid", (
            f"a hybrid run's own provenance must record 'hybrid', not silently stay "
            f"'1' -- got {params.get('composite_version')!r}"
        )
        assert params["min_composite_authenticity_v2"] == "0.44"


# ---------------------------------------------------------------------------
# run_batch_metagenome_pipeline tests
# ---------------------------------------------------------------------------

class TestBatchMetagenomePipeline:
    """Unit tests for run_batch_metagenome_pipeline.

    run_metagenome_pipeline and run_screening_phase are mocked at the metagenome
    module level so no external processes run.  parse_krakenuniq_report is mocked
    at the krakenutils module level (lazy import inside the function body).
    """

    # ── helpers ──────────────────────────────────────────────────────────────

    def _nodes(self, tmp_path: Path) -> str:
        p = tmp_path / "nodes.dmp"
        p.write_text(
            "1\t|\t1\t|\tno rank\t|\n"
            "9999\t|\t55153\t|\tspecies\t|\n",
            encoding="utf-8",
        )
        return str(p)

    def _sample(self, tmp_path: Path, sid: str, gid: str = "g1") -> dict:
        outdir = tmp_path / sid
        outdir.mkdir(parents=True, exist_ok=True)
        fasta = outdir / "preprocessing" / f"{sid}.dedup.fasta"
        fasta.parent.mkdir(parents=True, exist_ok=True)
        fasta.write_text(f">{sid}_r1\nACGT\n", encoding="utf-8")
        return {
            "sample_id": sid,
            "outdir": str(outdir),
            "group_id": gid,
            "query": str(fasta),
        }

    def _screening_result(self, fasta_path: str, taxids: set) -> dict:
        return {"query": fasta_path, "raw_taxids": taxids, "preprocess_stats": {}}

    # ── core sequencing ───────────────────────────────────────────────────────

    def test_two_samples_same_group_one_db_build(
        self, tmp_path, monkeypatch
    ):
        """Two samples in one group → run_metagenome_pipeline called twice (not three)."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        s2 = self._sample(tmp_path, "s2", "g1")

        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
        ])
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1, s2],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        # Phase 2: first sample → build-db; Phase 3: second sample → align
        assert pipeline_mock.call_count == 2

    def test_first_sample_gets_build_db_stage(
        self, tmp_path, monkeypatch
    ):
        """First sample in a group is called with from_stage='build-db'."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        s2 = self._sample(tmp_path, "s2", "g1")

        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
        ])
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1, s2],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        first_call_kwargs = pipeline_mock.call_args_list[0][1]
        assert first_call_kwargs.get("from_stage") == "build-db"

    def test_remaining_samples_get_align_stage(
        self, tmp_path, monkeypatch
    ):
        """Samples after the first in a group are called with from_stage='align'."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        s2 = self._sample(tmp_path, "s2", "g1")
        s3 = self._sample(tmp_path, "s3", "g1")

        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
            self._screening_result(s3["query"], {"48086"}),
        ])
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1, s2, s3],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        # calls: Phase2=s1(build-db), Phase3=s2(align), s3(align)
        assert pipeline_mock.call_count == 3
        second_call_kwargs = pipeline_mock.call_args_list[1][1]
        third_call_kwargs  = pipeline_mock.call_args_list[2][1]
        assert second_call_kwargs.get("from_stage") == "align"
        assert third_call_kwargs.get("from_stage")  == "align"

    def test_sequential_phase3_failure_is_collected_and_raised(
        self, tmp_path, monkeypatch
    ):
        """Pipeline/TUI unification Phase D.1: with default threads=16/
        threads_per_sample=16, _n_parallel is 1 (the sequential fallback,
        no ThreadPoolExecutor) -- _run_one's (sample_id, exception) return
        was previously discarded there, so a Phase-3 sample failure was
        printed but never collected into errors/never raised, unlike the
        concurrent branch. A fully-sequential run could silently exit 0
        despite every sample failing. Confirms the fix: this must now raise,
        matching the concurrent branch's existing behavior."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        s2 = self._sample(tmp_path, "s2", "g1")

        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
        ])

        def _pipeline_side_effect(**kwargs):
            if kwargs.get("from_stage") == "align":
                raise RuntimeError("simulated Phase 3 failure")
            return {}

        pipeline_mock = MagicMock(side_effect=_pipeline_side_effect)
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        with pytest.raises(RuntimeError, match="simulated Phase 3 failure"):
            run_batch_metagenome_pipeline(
                samples=[s1, s2],
                shared_db_outdir=str(tmp_path / "shared_dbs"),
                nodes_path=nodes,
                blast_db_dir="/fake/blast",
                verbose=False,
                # defaults: threads=16, threads_per_sample=16 -> _n_parallel=1
                # (the sequential branch this test specifically targets)
            )

    # ── taxid union ───────────────────────────────────────────────────────────

    def test_taxid_union_written_to_file(
        self, tmp_path, monkeypatch
    ):
        """Union of all group taxids is written to a file before building the DB."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        s2 = self._sample(tmp_path, "s2", "g1")

        taxids_s1 = {"9999", "55153"}
        taxids_s2 = {"48086", "9612"}
        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], taxids_s1),
            self._screening_result(s2["query"], taxids_s2),
        ])
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1, s2],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        taxid_file = tmp_path / "shared_dbs" / "g1" / "g1.taxids.txt"
        assert taxid_file.exists(), "taxid file not written"
        written = set(taxid_file.read_text().split())
        assert written == taxids_s1 | taxids_s2

    def test_taxid_file_path_passed_to_first_sample(
        self, tmp_path, monkeypatch
    ):
        """The taxid file path is forwarded to run_metagenome_pipeline for build-db."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")

        screen_mock = MagicMock(return_value=self._screening_result(s1["query"], {"9999"}))
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        call_kwargs = pipeline_mock.call_args_list[0][1]
        assert "taxid_file" in call_kwargs
        assert call_kwargs["taxid_file"] is not None

    # ── fossil table ──────────────────────────────────────────────────────────

    def test_fossil_table_reaches_both_call_sites(
        self, tmp_path, monkeypatch
    ):
        """--fossil-table was defined on the batch-metagenome CLI subparser
        but run_batch_metagenome_pipeline() had no fossil_table parameter at
        all, and cmd_batch_metagenome() never forwarded it -- a silent no-op
        with the same bug shape as H6. Confirms the fix: a real fossil table
        (with no site/age restriction, so it matches every sample -- this
        sample sheet has no site_name/age_BP columns to filter on) reaches
        run_metagenome_pipeline's fossil_taxa_override for BOTH the Phase 2
        first-sample build-db call and the Phase 3 remaining-sample align
        call."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        s2 = self._sample(tmp_path, "s2", "g1")

        fossil_table = tmp_path / "fossils.tsv"
        fossil_table.write_text(
            "taxon\tevidence_type\tsource\n"
            "9999\tbone\tSmith2020\n",
            encoding="utf-8",
        )

        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
        ])
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1, s2],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            fossil_table=str(fossil_table),
            verbose=False,
        )

        assert pipeline_mock.call_count == 2
        first_kwargs = pipeline_mock.call_args_list[0][1]
        second_kwargs = pipeline_mock.call_args_list[1][1]
        assert first_kwargs.get("fossil_taxa_override") == {"9999"}
        assert second_kwargs.get("fossil_taxa_override") == {"9999"}
        assert any("9999" in ev for ev in (first_kwargs.get("fos_evidence_texts_override") or []))

    def test_no_fossil_table_means_no_override(
        self, tmp_path, monkeypatch
    ):
        """Sanity check: omitting --fossil-table (the default) must not
        inject a fossil_taxa_override, matching pre-existing behavior."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")

        screen_mock = MagicMock(return_value=self._screening_result(s1["query"], {"9999"}))
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        call_kwargs = pipeline_mock.call_args_list[0][1]
        assert call_kwargs.get("fossil_taxa_override") is None

    # ── two groups ────────────────────────────────────────────────────────────

    def test_two_groups_two_db_builds(
        self, tmp_path, monkeypatch
    ):
        """Samples in different groups each get their own DB build."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "ga")
        s2 = self._sample(tmp_path, "s2", "gb")

        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
        ])
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1, s2],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        # Both samples are group leaders → both get from_stage='build-db'
        assert pipeline_mock.call_count == 2
        stages = [c[1].get("from_stage") for c in pipeline_mock.call_args_list]
        assert stages.count("build-db") == 2

    def test_two_groups_separate_taxid_files(
        self, tmp_path, monkeypatch
    ):
        """Each group writes its own taxid file in its own subdirectory."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "ga")
        s2 = self._sample(tmp_path, "s2", "gb")

        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
        ])
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        shared = tmp_path / "shared_dbs"
        run_batch_metagenome_pipeline(
            samples=[s1, s2],
            shared_db_outdir=str(shared),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        assert (shared / "ga" / "ga.taxids.txt").exists()
        assert (shared / "gb" / "gb.taxids.txt").exists()

    # ── resume: shared DB already exists ─────────────────────────────────────

    def test_existing_shared_db_skips_build_for_all_samples(
        self, tmp_path, monkeypatch
    ):
        """If chunk_plan.json exists at the shared DB path, skip build-db for all samples."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        s2 = self._sample(tmp_path, "s2", "g1")

        # Pre-create the sentinel that _db_exists() checks
        shared = tmp_path / "shared_dbs"
        db_dir = shared / "g1"
        db_dir.mkdir(parents=True, exist_ok=True)
        (db_dir / "chunk_plan.json").write_text('{"chunks": []}', encoding="utf-8")

        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
        ])
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1, s2],
            shared_db_outdir=str(shared),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        # DB exists → Phase 2 skipped entirely; Phase 3 aligns both samples
        assert pipeline_mock.call_count == 2
        stages = [c[1].get("from_stage") for c in pipeline_mock.call_args_list]
        assert all(s == "align" for s in stages), f"Expected all align, got {stages}"

    # ── existing screening report reused ─────────────────────────────────────

    def test_existing_screening_report_not_rescreened(
        self, tmp_path, monkeypatch
    ):
        """When a screening report + query already exist, run_screening_phase is skipped."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")

        # Create an existing KrakenUniq report for s1
        outdir = Path(s1["outdir"])
        screen_dir = outdir / "screening"
        screen_dir.mkdir(parents=True, exist_ok=True)
        report = screen_dir / "s1.krakenuniq.report.txt"
        report.write_text(
            "%\treads\ttaxReads\tkmers\tdup\tcov\ttaxID\trank\ttaxName\n",
            encoding="utf-8",
        )

        parse_mock = MagicMock(return_value={"9999"})
        screen_mock = MagicMock()
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.krakenutils.parse_krakenuniq_report", parse_mock)
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        screen_mock.assert_not_called()
        parse_mock.assert_called_once()

    # ── shared DB prefix passed to Phase 3 ───────────────────────────────────

    def test_shared_db_prefix_passed_to_remaining_samples(
        self, tmp_path, monkeypatch
    ):
        """Remaining samples receive the group's shared DB prefix as last_db_prefix."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        s2 = self._sample(tmp_path, "s2", "g1")

        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
        ])
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        shared = tmp_path / "shared_dbs"
        run_batch_metagenome_pipeline(
            samples=[s1, s2],
            shared_db_outdir=str(shared),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        # Phase 3 call (second call) should have last_db_prefix pointing to shared/g1/g1
        phase3_kwargs = pipeline_mock.call_args_list[1][1]
        expected_prefix = shared / "g1" / "g1"
        assert Path(phase3_kwargs["last_db_prefix"]) == expected_prefix

    def test_verbose_prints_when_group_db_exists(
        self, tmp_path, monkeypatch, capsys
    ):
        """verbose=True prints group-DB-exists message when shared DB already built."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")

        shared = tmp_path / "shared_dbs"
        db_dir = shared / "g1"
        db_dir.mkdir(parents=True, exist_ok=True)
        (db_dir / "chunk_plan.json").write_text('{"chunks": []}', encoding="utf-8")

        screen_mock = MagicMock(return_value=self._screening_result(s1["query"], {"9999"}))
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)
        # verbose=True would otherwise construct a real LiveBatchDisplay, which
        # opens /dev/tty and (on a real interactive terminal, unlike this
        # sandbox) actually engages the scroll-region footer for the duration
        # of this unit test -- mock it, matching TestBatchMetagenomeLiveDisplayWiring.
        monkeypatch.setattr("fillet.metagenome.LiveBatchDisplay", MagicMock(return_value=MagicMock()))

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1],
            shared_db_outdir=str(shared),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=True,
        )

        captured = capsys.readouterr()
        assert "shared DB exists" in captured.out

    def test_verbose_prints_phase3_remaining_message(
        self, tmp_path, monkeypatch, capsys
    ):
        """verbose=True prints Phase 3 message when there are remaining samples."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        s2 = self._sample(tmp_path, "s2", "g1")

        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
        ])
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)
        # See test_verbose_prints_when_group_db_exists's comment: verbose=True
        # constructs a real LiveBatchDisplay unless mocked.
        monkeypatch.setattr("fillet.metagenome.LiveBatchDisplay", MagicMock(return_value=MagicMock()))

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1, s2],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=True,
        )

        captured = capsys.readouterr()
        assert "Phase 3" in captured.out


class TestBatchMetagenomeLiveDisplayWiring:
    """Pipeline/TUI unification Phase D.2: run_batch_metagenome_pipeline now
    constructs one LiveBatchDisplay for its sequential Phase 1/2 work
    (mirroring run_pipeline's own construction in batch.py), stopping it
    before Phase 3's (unchanged) BatchSamplesDisplay/plain-print handling
    takes over. These tests mock LiveBatchDisplay itself so they verify the
    calling contract (set_phase/sample_starting/sample_done/sample_failed/
    stop, and the stop-before-handoff ordering) without touching a real
    terminal.
    """

    def _nodes(self, tmp_path: Path) -> str:
        p = tmp_path / "nodes.dmp"
        p.write_text(
            "1\t|\t1\t|\tno rank\t|\n"
            "9999\t|\t55153\t|\tspecies\t|\n",
            encoding="utf-8",
        )
        return str(p)

    def _sample(self, tmp_path: Path, sid: str, gid: str = "g1") -> dict:
        outdir = tmp_path / sid
        outdir.mkdir(parents=True, exist_ok=True)
        fasta = outdir / "preprocessing" / f"{sid}.dedup.fasta"
        fasta.parent.mkdir(parents=True, exist_ok=True)
        fasta.write_text(f">{sid}_r1\nACGT\n", encoding="utf-8")
        return {
            "sample_id": sid,
            "outdir": str(outdir),
            "group_id": gid,
            "query": str(fasta),
        }

    def _screening_result(self, fasta_path: str, taxids: set) -> dict:
        return {"query": fasta_path, "raw_taxids": taxids, "preprocess_stats": {}}

    def _mock_display_class(self, monkeypatch):
        """Patches fillet.metagenome.LiveBatchDisplay with a MagicMock class
        and returns the single instance it will produce (side_effect=lambda
        so every call to the class returns the SAME mock, matching the real
        code's one-instance-per-run construction)."""
        instance = MagicMock(name="live_display_instance")
        cls_mock = MagicMock(return_value=instance)
        monkeypatch.setattr("fillet.metagenome.LiveBatchDisplay", cls_mock)
        return cls_mock, instance

    def test_phases_and_samples_fire_for_two_samples_one_group(
        self, tmp_path, monkeypatch
    ):
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        s2 = self._sample(tmp_path, "s2", "g1")

        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
        ])
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)
        _cls, instance = self._mock_display_class(monkeypatch)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1, s2],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        instance.start.assert_called_once()
        phase_calls = [c.args[:2] for c in instance.set_phase.call_args_list]
        assert (1, 3) in phase_calls
        assert (2, 3) in phase_calls
        # Phase 1: both samples screened (neither has an existing report on disk).
        started_ids = [c.args[1] for c in instance.sample_starting.call_args_list]
        assert started_ids.count("s1") == 2  # once in Phase 1 (screen), once in Phase 2 (build-db)
        assert started_ids.count("s2") == 1  # Phase 1 only -- s2 is aligned in Phase 3, untracked by this display
        assert instance.sample_done.call_count == 3
        instance.sample_failed.assert_not_called()
        instance.stop.assert_called_once()

    def test_phase2_sample_done_reports_real_taxa_with_reads(
        self, tmp_path, monkeypatch
    ):
        """Phase 2's sample_done(fsid, ..., taxa=...) must reflect the actual
        post-classification taxa_with_reads count from run_metagenome_pipeline's
        own return value (matching run_pipeline's identical convention in
        batch.py), not the pre-classification screened-taxid union -- an
        adversarial-review finding from this feature's own verification pass."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")

        # 3 screened taxids reach Phase 2, but only 1 survives classification.
        screen_mock = MagicMock(return_value=self._screening_result(s1["query"], {"9999", "55153", "48086"}))
        pipeline_mock = MagicMock(return_value={"taxa_with_reads": 1})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)
        _cls, instance = self._mock_display_class(monkeypatch)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        # call [0] is Phase 1's screening sample_done (taxa=3 screened taxids);
        # call [1] is Phase 2's build-db sample_done, the one under test.
        done_call = instance.sample_done.call_args_list[1]
        assert done_call.kwargs.get("taxa") == 1

    def test_reused_screening_report_skips_sample_starting_and_done(
        self, tmp_path, monkeypatch
    ):
        """A sample with an existing screening report + FASTA on disk is
        loaded instantly (no in-progress period this run) -- mirrors
        run_pipeline's own resumed-and-skipped samples, which likewise never
        call sample_starting/sample_done. See the "reusing existing
        screening report" branch in run_batch_metagenome_pipeline."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")

        report_dir = Path(s1["outdir"]) / "screening"
        report_dir.mkdir(parents=True, exist_ok=True)
        (report_dir / "s1.krakenuniq.report.txt").write_text("fake report\n", encoding="utf-8")

        monkeypatch.setattr(
            "fillet.krakenutils.parse_krakenuniq_report",
            MagicMock(return_value={"9999"}),
        )
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)
        _cls, instance = self._mock_display_class(monkeypatch)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        # Only Phase 2's build-db call touches the display for s1 -- Phase 1's
        # report-reuse path is instant and untracked.
        started_ids = [c.args[1] for c in instance.sample_starting.call_args_list]
        assert started_ids == ["s1"]
        instance.stop.assert_called_once()

    def test_phase1_failure_calls_sample_failed_then_stops_and_raises(
        self, tmp_path, monkeypatch
    ):
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")

        screen_mock = MagicMock(side_effect=RuntimeError("simulated screening failure"))
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        _cls, instance = self._mock_display_class(monkeypatch)

        from fillet.metagenome import run_batch_metagenome_pipeline
        with pytest.raises(RuntimeError, match="simulated screening failure"):
            run_batch_metagenome_pipeline(
                samples=[s1],
                shared_db_outdir=str(tmp_path / "shared_dbs"),
                nodes_path=nodes,
                blast_db_dir="/fake/blast",
                verbose=False,
            )

        instance.sample_failed.assert_called_once_with("s1")
        instance.stop.assert_called_once()

    def test_phase2_failure_calls_sample_failed_then_stops_and_raises(
        self, tmp_path, monkeypatch
    ):
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")

        screen_mock = MagicMock(return_value=self._screening_result(s1["query"], {"9999"}))
        pipeline_mock = MagicMock(side_effect=RuntimeError("simulated build-db failure"))
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)
        _cls, instance = self._mock_display_class(monkeypatch)

        from fillet.metagenome import run_batch_metagenome_pipeline
        with pytest.raises(RuntimeError, match="simulated build-db failure"):
            run_batch_metagenome_pipeline(
                samples=[s1],
                shared_db_outdir=str(tmp_path / "shared_dbs"),
                nodes_path=nodes,
                blast_db_dir="/fake/blast",
                verbose=False,
            )

        instance.sample_failed.assert_called_once_with("s1")
        instance.stop.assert_called_once()

    def test_stopped_before_batch_samples_display_starts(
        self, tmp_path, monkeypatch
    ):
        """The clean hand-off (Phase D.2's investigation point 7): LiveBatchDisplay
        must fully stop() before BatchSamplesDisplay is constructed/started for
        Phase 3's concurrent work, never the reverse or concurrently."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        s2 = self._sample(tmp_path, "s2", "g1")
        s3 = self._sample(tmp_path, "s3", "g1")

        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
            self._screening_result(s3["query"], {"48086"}),
        ])
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)
        _cls, live_instance = self._mock_display_class(monkeypatch)

        events: list = []
        live_instance.stop.side_effect = lambda: events.append("live_display.stop")

        batch_samples_instance = MagicMock(name="batch_samples_display_instance")
        batch_samples_instance.start.side_effect = lambda: events.append("batch_samples_display.start")
        batch_samples_cls = MagicMock(
            side_effect=lambda *a, **kw: events.append("BatchSamplesDisplay()") or batch_samples_instance
        )
        monkeypatch.setattr("fillet.metagenome.BatchSamplesDisplay", batch_samples_cls)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1, s2, s3],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes,
            blast_db_dir="/fake/blast",
            verbose=True,
            # threads=8 / threads_per_sample=4 -> _n_parallel=2, forcing the
            # concurrent Phase 3 branch that constructs BatchSamplesDisplay.
            threads=8,
            threads_per_sample=4,
        )

        assert "live_display.stop" in events
        assert "BatchSamplesDisplay()" in events
        assert events.index("live_display.stop") < events.index("BatchSamplesDisplay()")


class TestBatchMetagenomeBenchmarkMode:
    """Benchmark Mode Phase E (stretch, previously deferred): --benchmark for
    `fillet batch-metagenome`. Phase 1 (screening) and Phase 2 (per-group
    shared-DB build) are sequential, so they get real step-level tracking;
    Phase 3 (align+classify) runs samples CONCURRENTLY via ThreadPoolExecutor
    -- ResourceTracker's single-current-step design can't safely attribute
    per-sample steps there, so it's tracked as ONE coarse step covering the
    whole phase instead. Deliberately not a subclass of
    TestBatchMetagenomePipeline (would silently re-collect and re-run all of
    its unrelated tests too) -- small fixture helpers duplicated instead."""

    def _nodes(self, tmp_path: Path) -> str:
        p = tmp_path / "nodes.dmp"
        p.write_text(
            "1\t|\t1\t|\tno rank\t|\n"
            "9999\t|\t55153\t|\tspecies\t|\n",
            encoding="utf-8",
        )
        return str(p)

    def _sample(self, tmp_path: Path, sid: str, gid: str = "g1") -> dict:
        outdir = tmp_path / sid
        outdir.mkdir(parents=True, exist_ok=True)
        fasta = outdir / "preprocessing" / f"{sid}.dedup.fasta"
        fasta.parent.mkdir(parents=True, exist_ok=True)
        fasta.write_text(f">{sid}_r1\nACGT\n", encoding="utf-8")
        return {
            "sample_id": sid,
            "outdir": str(outdir),
            "group_id": gid,
            "query": str(fasta),
        }

    def _screening_result(self, fasta_path: str, taxids: set) -> dict:
        return {"query": fasta_path, "raw_taxids": taxids, "preprocess_stats": {}}

    def test_benchmark_off_by_default_never_constructs_tracker(self, tmp_path, monkeypatch):
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        s2 = self._sample(tmp_path, "s2", "g1")
        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
        ])
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", MagicMock(return_value={}))
        tracker_mock = MagicMock()
        monkeypatch.setattr("fillet.benchmarking.ResourceTracker", tracker_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[s1, s2], shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes, blast_db_dir="/fake/blast", verbose=False,
        )
        tracker_mock.assert_not_called()

    def test_benchmark_on_writes_csv_with_expected_step_names(self, tmp_path, monkeypatch):
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        s2 = self._sample(tmp_path, "s2", "g1")
        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
        ])
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", MagicMock(return_value={}))

        from fillet.metagenome import run_batch_metagenome_pipeline
        shared_db_outdir = tmp_path / "shared_dbs"
        run_batch_metagenome_pipeline(
            samples=[s1, s2], shared_db_outdir=str(shared_db_outdir),
            nodes_path=nodes, blast_db_dir="/fake/blast", verbose=False,
            benchmark=True,
        )
        csv_path = shared_db_outdir / "Benchmarks" / "benchmark.csv"
        assert csv_path.exists()
        step_names = csv_path.read_text(encoding="utf-8")
        assert "Phase 1: Screening" in step_names
        assert "Phase 2 [g1]: build shared DB" in step_names
        assert "Phase 3" in step_names

    def test_phase3_concurrent_samples_get_one_coarse_step_not_per_sample(self, tmp_path, monkeypatch):
        """The actual concurrency-safety point of this fix: with >1 sample
        remaining and enough thread budget to run them in parallel, Phase 3
        must appear as exactly ONE tracker step, never one per sample (which
        would race on ResourceTracker's single-current-step state)."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        s2 = self._sample(tmp_path, "s2", "g1")
        s3 = self._sample(tmp_path, "s3", "g1")
        screen_mock = MagicMock(side_effect=[
            self._screening_result(s1["query"], {"9999"}),
            self._screening_result(s2["query"], {"55153"}),
            self._screening_result(s3["query"], {"48086"}),
        ])
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", MagicMock(return_value={}))

        from fillet.metagenome import run_batch_metagenome_pipeline
        shared_db_outdir = tmp_path / "shared_dbs"
        run_batch_metagenome_pipeline(
            samples=[s1, s2, s3], shared_db_outdir=str(shared_db_outdir),
            nodes_path=nodes, blast_db_dir="/fake/blast", verbose=False,
            benchmark=True, threads=32, threads_per_sample=4,  # -> _n_parallel = 8
        )
        import csv
        csv_path = shared_db_outdir / "Benchmarks" / "benchmark.csv"
        with open(csv_path, newline="", encoding="utf-8") as fh:
            step_names = [row["step_name"] for row in csv.DictReader(fh)]
        phase3_rows = [n for n in step_names if n.startswith("Phase 3")]
        assert len(phase3_rows) == 1, (
            f"expected exactly 1 coarse Phase 3 step regardless of sample count, "
            f"got {len(phase3_rows)}: {phase3_rows}"
        )

    def test_exception_in_screening_still_flushes_benchmark_output(self, tmp_path, monkeypatch):
        """A failure inside Phase 1 (before Phase 2/3 ever run) must not
        silently discard whatever benchmark data was already collected --
        same bug class run_batch_pipeline's own benchmark wiring hit
        (7 raise/escape sites, not just the bottom of the function)."""
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        screen_mock = MagicMock(side_effect=RuntimeError("screening blew up"))
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", MagicMock(return_value={}))

        from fillet.metagenome import run_batch_metagenome_pipeline
        shared_db_outdir = tmp_path / "shared_dbs"
        with pytest.raises(RuntimeError, match="screening blew up"):
            run_batch_metagenome_pipeline(
                samples=[s1], shared_db_outdir=str(shared_db_outdir),
                nodes_path=nodes, blast_db_dir="/fake/blast", verbose=False,
                benchmark=True,
            )
        csv_path = shared_db_outdir / "Benchmarks" / "benchmark.csv"
        assert csv_path.exists(), (
            "benchmark.csv must exist even though the pipeline raised -- "
            "the original exception must still propagate (checked above), "
            "but benchmark output collected before the failure must not be lost"
        )

    def test_benchmark_output_override_path_respected(self, tmp_path, monkeypatch):
        nodes = self._nodes(tmp_path)
        s1 = self._sample(tmp_path, "s1", "g1")
        screen_mock = MagicMock(return_value=self._screening_result(s1["query"], {"9999"}))
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", MagicMock(return_value={}))

        from fillet.metagenome import run_batch_metagenome_pipeline
        custom_path = tmp_path / "custom_bench.csv"
        run_batch_metagenome_pipeline(
            samples=[s1], shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=nodes, blast_db_dir="/fake/blast", verbose=False,
            benchmark=True, benchmark_output=str(custom_path),
        )
        assert custom_path.exists()


class TestCmdBatchMetagenomeForwardsBenchmarkFlags:
    """--benchmark/--benchmark-output must reach run_batch_metagenome_pipeline
    from `fillet batch-metagenome`, mirroring cmd_batch's own equivalent
    forwarding check (test_batch.py) -- the CLI-layer half of wiring bmet
    into Benchmark Mode Phase E."""

    def _samples_tsv(self, tmp_path):
        p = tmp_path / "samples.tsv"
        p.write_text("sample_id\toutdir\tquery\ns1\t" + str(tmp_path / "s1") + "\t"
                     + str(tmp_path / "s1.fasta") + "\n", encoding="utf-8")
        return p

    def test_forwards_benchmark_flags(self, tmp_path):
        import fillet.cli as cli_mod
        from fillet.cli import build_parser
        from unittest.mock import patch

        captured: dict = {}

        def fake_pipeline(*_a, **kwargs):
            captured.update(kwargs)

        samples_tsv = self._samples_tsv(tmp_path)
        bench_out = tmp_path / "custom_bench.csv"

        parser = build_parser()
        args = parser.parse_args([
            "batch-metagenome", "--samples", str(samples_tsv),
            "--shared-db-dir", str(tmp_path / "shared_dbs"),
            "--nodes", str(tmp_path / "nodes.dmp"), "--yes",
            "--benchmark", "--benchmark-output", str(bench_out),
        ])

        with patch("fillet.metagenome.run_batch_metagenome_pipeline", fake_pipeline):
            cli_mod.cmd_batch_metagenome(args)

        assert captured.get("benchmark") is True
        assert captured.get("benchmark_output") == str(bench_out)

    def test_benchmark_defaults_off(self, tmp_path):
        import fillet.cli as cli_mod
        from fillet.cli import build_parser
        from unittest.mock import patch

        captured: dict = {}

        def fake_pipeline(*_a, **kwargs):
            captured.update(kwargs)

        samples_tsv = self._samples_tsv(tmp_path)

        parser = build_parser()
        args = parser.parse_args([
            "batch-metagenome", "--samples", str(samples_tsv),
            "--shared-db-dir", str(tmp_path / "shared_dbs"),
            "--nodes", str(tmp_path / "nodes.dmp"), "--yes",
        ])

        with patch("fillet.metagenome.run_batch_metagenome_pipeline", fake_pipeline):
            cli_mod.cmd_batch_metagenome(args)

        assert captured.get("benchmark") is False
        assert captured.get("benchmark_output") is None


# ---------------------------------------------------------------------------
# Kingdom-aware chunked DB wiring tests
# ---------------------------------------------------------------------------

class TestKingdomAwareChunkedDB:
    """Verify that build_chunked_db receives mask_cp_ir and taxon_kingdoms correctly."""

    def _chunked_mocks(self, tmp_path):
        from fillet.builddb import ChunkSpec
        fake_chunk = ChunkSpec(
            chunk_id="superkingdom_1_root",
            root_taxid="1",
            taxids={"9606", "9031"},
            db_prefix=tmp_path / "chunks" / "superkingdom_1_root",
            fasta_path=tmp_path / "chunks" / "superkingdom_1_root.fa",
        )
        mocks = _make_mocks(tmp_path)
        mocks["build_chunk_plan"]   = MagicMock(return_value=([fake_chunk], {"options": []}))
        mocks["save_chunk_plan"]    = MagicMock(return_value=None)
        mocks["build_chunked_db"]   = MagicMock(return_value=None)
        mocks["kingdom_map"]        = MagicMock(return_value={"9606": "animals", "9031": "animals"})
        mocks["avail_mem"]          = MagicMock(return_value=100.0)
        return mocks

    def _apply(self, monkeypatch, mocks):
        _apply_mocks(monkeypatch, mocks)
        monkeypatch.setattr("fillet.builddb.build_chunk_plan",                   mocks["build_chunk_plan"])
        monkeypatch.setattr("fillet.builddb.save_chunk_plan",                    mocks["save_chunk_plan"])
        monkeypatch.setattr("fillet.builddb.build_chunked_db",                   mocks["build_chunked_db"])
        monkeypatch.setattr("fillet.builddb.build_taxon_kingdom_map_from_nodes", mocks["kingdom_map"])
        monkeypatch.setattr("fillet.builddb.available_memory_gb",                mocks["avail_mem"])

    def _run(self, tmp_path, fasta_query, nodes_path, monkeypatch, mocks, run_id="ck"):
        self._apply(monkeypatch, mocks)
        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id=run_id,
            outdir=str(tmp_path / f"out_{run_id}"),
            nodes_path=nodes_path,
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=True,
            chunked_db_rank="superkingdom",
            verbose=False,
            yes=True,
        )

    def test_mask_cp_ir_true_when_nodes_path_provided(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        mocks = self._chunked_mocks(tmp_path)
        self._run(tmp_path, fasta_query, str(nodes_file), monkeypatch, mocks)
        kw = mocks["build_chunked_db"].call_args[1]
        assert kw["mask_cp_ir"] is True

    def test_taxon_kingdoms_passed_to_build_chunked_db(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        mocks = self._chunked_mocks(tmp_path)
        self._run(tmp_path, fasta_query, str(nodes_file), monkeypatch, mocks)
        kw = mocks["build_chunked_db"].call_args[1]
        assert kw["taxon_kingdoms"] == {"9606": "animals", "9031": "animals"}

    def test_kingdom_map_called_with_chunk_taxids_and_nodes(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        mocks = self._chunked_mocks(tmp_path)
        self._run(tmp_path, fasta_query, str(nodes_file), monkeypatch, mocks)
        mocks["kingdom_map"].assert_called_once()
        pos_args, kw_args = mocks["kingdom_map"].call_args
        # first positional arg: set of taxids from chunk
        taxids_arg = pos_args[0] if pos_args else kw_args.get("taxids", kw_args.get("taxid_set"))
        assert taxids_arg == {"9606", "9031"}
        # second positional arg: nodes_path string
        nodes_arg = pos_args[1] if len(pos_args) > 1 else kw_args.get("nodes_path")
        assert str(nodes_file) in str(nodes_arg)

    def test_mask_cp_ir_false_when_nodes_path_none(
        self, tmp_path, fasta_query, monkeypatch
    ):
        mocks = self._chunked_mocks(tmp_path)
        self._run(tmp_path, fasta_query, None, monkeypatch, mocks, run_id="ck_nonodes")
        kw = mocks["build_chunked_db"].call_args[1]
        assert kw["mask_cp_ir"] is False

    def test_kingdom_map_not_called_when_nodes_path_none(
        self, tmp_path, fasta_query, monkeypatch
    ):
        mocks = self._chunked_mocks(tmp_path)
        self._run(tmp_path, fasta_query, None, monkeypatch, mocks, run_id="ck_nonodes2")
        mocks["kingdom_map"].assert_not_called()

    def test_taxon_kingdoms_none_when_nodes_path_none(
        self, tmp_path, fasta_query, monkeypatch
    ):
        mocks = self._chunked_mocks(tmp_path)
        self._run(tmp_path, fasta_query, None, monkeypatch, mocks, run_id="ck_nonodes3")
        kw = mocks["build_chunked_db"].call_args[1]
        assert kw["taxon_kingdoms"] is None


class TestChunkedDbPerChunkMemoryCap:
    """M10: the RAM auto-cap (suggest_max_seqs_per_taxon) was previously
    computed ONCE from the whole run's BFS-expanded taxid count (n_expanded,
    often hundreds of thousands) and applied uniformly to every chunk in the
    default chunked-DB path -- even though build_chunk_plan() already has its
    own independent per-chunk RAM-safety mechanism (it picks a partition rank
    specifically so the LARGEST chunk's estimated peak RAM fits the same 40%-
    of-available-RAM budget). Small chunks got the same restrictive global
    cap as the whole run for no RAM benefit, systematically thinning their
    reference coverage. Fixed by re-scaling the per-taxon cap using the
    largest chunk's own taxid count instead of the whole run's n_expanded."""

    def _chunked_mocks(self, tmp_path, chunk_taxids, n_expanded_simulated=50_000):
        from fillet.builddb import ChunkSpec
        fake_chunk = ChunkSpec(
            chunk_id="superkingdom_1_root",
            root_taxid="1",
            taxids=set(chunk_taxids),
            db_prefix=tmp_path / "chunks" / "superkingdom_1_root",
            fasta_path=tmp_path / "chunks" / "superkingdom_1_root.fa",
        )
        mocks = _make_mocks(tmp_path)
        # Simulate a whole-run BFS-expanded taxid set MUCH larger than any one
        # chunk -- the exact scenario that made the pre-fix global cap
        # unnecessarily restrictive for small chunks.
        mocks["expand_taxids"]      = MagicMock(return_value={str(i) for i in range(n_expanded_simulated)})
        mocks["build_chunk_plan"]   = MagicMock(return_value=([fake_chunk], {"options": []}))
        mocks["save_chunk_plan"]    = MagicMock(return_value=None)
        mocks["build_chunked_db"]   = MagicMock(return_value=None)
        mocks["kingdom_map"]        = MagicMock(return_value={t: "animals" for t in chunk_taxids})
        mocks["avail_mem"]          = MagicMock(return_value=100.0)
        return mocks

    def _apply(self, monkeypatch, mocks):
        _apply_mocks(monkeypatch, mocks)
        monkeypatch.setattr("fillet.builddb.build_chunk_plan",                   mocks["build_chunk_plan"])
        monkeypatch.setattr("fillet.builddb.save_chunk_plan",                    mocks["save_chunk_plan"])
        monkeypatch.setattr("fillet.builddb.build_chunked_db",                   mocks["build_chunked_db"])
        monkeypatch.setattr("fillet.builddb.build_taxon_kingdom_map_from_nodes", mocks["kingdom_map"])
        monkeypatch.setattr("fillet.builddb.available_memory_gb",                mocks["avail_mem"])

    def _run(self, tmp_path, fasta_query, nodes_path, monkeypatch, mocks, run_id="ck", **override_kwargs):
        self._apply(monkeypatch, mocks)
        from fillet.metagenome import run_metagenome_pipeline
        kwargs = dict(
            query=str(fasta_query),
            sample_id=run_id,
            outdir=str(tmp_path / f"out_{run_id}"),
            nodes_path=nodes_path,
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=None,  # unset -- auto-cap must engage
            chunked_db=True,
            chunked_db_rank="superkingdom",
            verbose=False,
            yes=True,
        )
        kwargs.update(override_kwargs)
        run_metagenome_pipeline(**kwargs)

    def test_chunk_cap_uses_largest_chunk_taxid_count_not_whole_run_n_expanded(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        # A tiny 2-taxid chunk against a simulated 50,000-taxid whole-run
        # expansion: the pre-fix cap (derived from 50,000) is far smaller
        # than the correct cap (derived from the chunk's own 2 taxids).
        mocks = self._chunked_mocks(tmp_path, {"9606", "9031"})
        self._run(tmp_path, fasta_query, str(nodes_file), monkeypatch, mocks)

        kw = mocks["build_chunked_db"].call_args[1]
        cap_used = kw["max_seqs_per_taxon"]

        from fillet.builddb import suggest_max_seqs_per_taxon
        whole_run_cap = suggest_max_seqs_per_taxon(50_000, 100.0)
        chunk_cap = suggest_max_seqs_per_taxon(2, 100.0)

        assert cap_used == chunk_cap, (
            f"expected the per-chunk-rescaled cap ({chunk_cap:,}, from the "
            f"chunk's own 2 taxids), got {cap_used!r}"
        )
        assert cap_used > whole_run_cap * 100, (
            f"cap should be derived from the 2-taxid chunk (~{chunk_cap:,}), not the "
            f"50,000-taxid whole run (~{whole_run_cap:,}); got {cap_used!r}"
        )

    def test_explicit_max_seqs_per_taxon_is_never_rescaled(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """An explicit --max-seqs-per-taxon must reach build_chunked_db()
        verbatim -- the per-chunk auto-rescale only fills in when unset."""
        mocks = self._chunked_mocks(tmp_path, {"9606", "9031"})
        self._run(tmp_path, fasta_query, str(nodes_file), monkeypatch, mocks,
                   max_seqs_per_taxon=42)

        kw = mocks["build_chunked_db"].call_args[1]
        assert kw["max_seqs_per_taxon"] == 42


class TestChunkedDbForceRebuildWiring:
    """Real production incident (2026-08-14, LBL-1p-Shg-current): force_rebuild
    used to be hardcoded to (_from == 2), meaning EVERY `--from-stage build-db`
    invocation unconditionally forced every chunk to fully re-extract+re-index
    from scratch -- even a chunk whose extraction (or full index) already
    existed and was reusable via the new marker feature in _build_one_chunk.
    That's what --from-stage build-db is FOR (resuming at this stage); forcing
    a full rebuild is what skip_build_if_exists=False already means (see
    test_batch.py's test_force_rebuild_ignores_existing_db_when_skip_build_if_exists_false
    for the sibling _build_shared_db path). force_rebuild is now tied to that
    same flag instead, so --from-stage build-db can actually resume."""

    def _chunked_mocks(self, tmp_path):
        from fillet.builddb import ChunkSpec
        fake_chunk = ChunkSpec(
            chunk_id="superkingdom_1_root",
            root_taxid="1",
            taxids={"9606", "9031"},
            db_prefix=tmp_path / "chunks" / "superkingdom_1_root",
            fasta_path=tmp_path / "chunks" / "superkingdom_1_root.fa",
        )
        mocks = _make_mocks(tmp_path)
        mocks["build_chunk_plan"] = MagicMock(return_value=([fake_chunk], {"options": []}))
        mocks["save_chunk_plan"] = MagicMock(return_value=None)
        mocks["build_chunked_db"] = MagicMock(return_value=None)
        mocks["avail_mem"] = MagicMock(return_value=100.0)
        return mocks

    def _apply(self, monkeypatch, mocks):
        _apply_mocks(monkeypatch, mocks)
        monkeypatch.setattr("fillet.builddb.build_chunk_plan", mocks["build_chunk_plan"])
        monkeypatch.setattr("fillet.builddb.save_chunk_plan", mocks["save_chunk_plan"])
        monkeypatch.setattr("fillet.builddb.build_chunked_db", mocks["build_chunked_db"])
        monkeypatch.setattr("fillet.builddb.available_memory_gb", mocks["avail_mem"])

    def _run(self, tmp_path, fasta_query, nodes_file, monkeypatch, mocks, run_id, **overrides):
        self._apply(monkeypatch, mocks)
        kwargs = dict(
            query=str(fasta_query),
            sample_id=run_id,
            outdir=str(tmp_path / f"out_{run_id}"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=True,
            chunked_db_rank="superkingdom",
            verbose=False,
            yes=True,
        )
        kwargs.update(overrides)
        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**kwargs)

    def test_fresh_run_default_does_not_force_rebuild(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        mocks = self._chunked_mocks(tmp_path)
        self._run(tmp_path, fasta_query, nodes_file, monkeypatch, mocks, "fresh")
        kw = mocks["build_chunked_db"].call_args[1]
        assert kw["force_rebuild"] is False

    def test_from_stage_build_db_does_not_force_rebuild(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """The exact real-world scenario: --from-stage build-db must NOT
        unconditionally wipe every chunk -- this is the actual fix."""
        mocks = self._chunked_mocks(tmp_path)
        taxid_file = tmp_path / "taxids.txt"
        taxid_file.write_text("9606\n9031\n")
        self._run(
            tmp_path, fasta_query, nodes_file, monkeypatch, mocks, "from_build_db",
            from_stage="build-db", taxid_file=str(taxid_file),
        )
        kw = mocks["build_chunked_db"].call_args[1]
        assert kw["force_rebuild"] is False

    def test_skip_build_if_exists_false_forces_rebuild_regardless_of_from_stage(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """The explicit escape hatch: skip_build_if_exists=False must still
        force a full rebuild -- both with and without --from-stage build-db."""
        mocks = self._chunked_mocks(tmp_path)
        self._run(
            tmp_path, fasta_query, nodes_file, monkeypatch, mocks, "no_skip",
            skip_build_if_exists=False,
        )
        kw = mocks["build_chunked_db"].call_args[1]
        assert kw["force_rebuild"] is True

    def test_from_stage_build_db_plus_skip_build_if_exists_false_forces_rebuild(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        mocks = self._chunked_mocks(tmp_path)
        taxid_file = tmp_path / "taxids2.txt"
        taxid_file.write_text("9606\n9031\n")
        self._run(
            tmp_path, fasta_query, nodes_file, monkeypatch, mocks, "from_build_db_no_skip",
            from_stage="build-db", taxid_file=str(taxid_file), skip_build_if_exists=False,
        )
        kw = mocks["build_chunked_db"].call_args[1]
        assert kw["force_rebuild"] is True


class TestKingdomAwareNonChunkedDB:
    """Parity check: the legacy non-chunked ("single mode") DB-build path
    (chunked_db=False) must use the SAME kingdom-aware tiered extraction +
    adapter/low-complexity filtering as the chunked path, not the old flat
    extract_sequences_blastdbcmd with no reference curation. Fixed 2026-07-08
    alongside the equivalent bug in batch.py's _build_shared_db."""

    def test_tier_sorted_extraction_used_with_ref_mode_and_kingdoms(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        mocks["kingdom_map"].return_value = {"9606": "animals", "9031": "animals", "9603": "animals"}
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="nonchunked_parity",
            outdir=str(tmp_path / "out_nc_parity"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            ref_mode="organelles-prokaryotes",
            verbose=False,
            yes=True,
        )

        mocks["extract_blast"].assert_called_once()
        kw = mocks["extract_blast"].call_args[1]
        assert kw["ref_mode"] == "organelles-prokaryotes"
        assert kw["taxon_kingdoms"] == {"9606": "animals", "9031": "animals", "9603": "animals"}
        mocks["filter_ref_seqs"].assert_called_once()

    def test_kingdom_map_not_called_when_nodes_path_none(
        self, tmp_path, fasta_query, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="nonchunked_nonodes",
            outdir=str(tmp_path / "out_nc_nonodes"),
            nodes_path=None,
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )
        mocks["kingdom_map"].assert_not_called()
        kw = mocks["extract_blast"].call_args[1]
        assert kw["taxon_kingdoms"] is None

    def test_mask_cp_ir_true_when_nodes_path_provided(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """L4: chloroplast inverted-repeat masking is applied in the chunked
        (default) path (build_chunked_db's mask_cp_ir=(taxon_kingdoms is not
        None)) but was silently omitted in this legacy --no-chunked-db path's
        own filter_reference_sequences() call -- must now mirror the same
        condition (a taxon-kingdom map was built, i.e. nodes_path was given)."""
        mocks = _make_mocks(tmp_path)
        mocks["kingdom_map"].return_value = {"9606": "animals", "9031": "animals", "9603": "animals"}
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="nonchunked_maskcpir",
            outdir=str(tmp_path / "out_nc_maskcpir"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )

        mocks["filter_ref_seqs"].assert_called_once()
        kw = mocks["filter_ref_seqs"].call_args[1]
        assert kw.get("mask_cp_ir") is True

    def test_mask_cp_ir_false_when_nodes_path_none(
        self, tmp_path, fasta_query, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="nonchunked_maskcpir_nonodes",
            outdir=str(tmp_path / "out_nc_maskcpir_nonodes"),
            nodes_path=None,
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )

        mocks["filter_ref_seqs"].assert_called_once()
        kw = mocks["filter_ref_seqs"].call_args[1]
        assert kw.get("mask_cp_ir") is False


class TestNonChunkedDBExtractionMarkerResume:
    """Same real incident class as TestBuildSharedDbExtractionMarkerResume
    (test_batch.py) and TestBuildOneChunkExtractionMarkerResume (test_builddb.py),
    applied to the single-sample `fillet metagenome` non-chunked (chunked_db=False)
    path: a restart that finds the reference FASTA already fully extracted+curated
    but the lastdb index missing (interrupted between the two, or the index was
    never written because build_last_db is mocked in these tests -- which
    incidentally reproduces the real "index missing" condition without extra
    setup) must skip straight to rebuilding the index, not redo the extraction."""

    def _run(self, tmp_path, fasta_query, nodes_file, monkeypatch, extract_side_effect, **overrides):
        mocks = _make_mocks(tmp_path)
        mocks["extract_blast"] = MagicMock(side_effect=extract_side_effect)
        _apply_mocks(monkeypatch, mocks)
        monkeypatch.setattr(
            "fillet.builddb.curate_extracted_fasta",
            MagicMock(return_value={
                "n_in": 1, "n_out": 1, "n_removed_dup": 0,
                "n_removed_length": 0, "n_removed_n": 0, "n_removed_xr": 0,
            }),
        )
        kwargs = dict(
            query=str(fasta_query),
            sample_id="marker_resume",
            outdir=str(tmp_path / "out_marker_resume"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )
        kwargs.update(overrides)
        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**kwargs)
        return mocks

    def _write_fasta(self, taxids, blast_db_dir, output_fasta, **kwargs):
        Path(output_fasta).write_text(">NC_001.1|taxid:9606\n" + "ACGT" * 100 + "\n")
        return 1, {}

    def test_second_run_reuses_marker_skips_extraction(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        # First run: fresh extraction, writes the FASTA + marker. build_last_db
        # is mocked (doesn't write real index files), so on a second run the
        # top-level "LAST DB already exists" check is False -- exactly
        # reproducing "extraction done, index missing" without extra setup.
        self._run(tmp_path, fasta_query, nodes_file, monkeypatch, self._write_fasta)

        mocks2 = self._run(tmp_path, fasta_query, nodes_file, monkeypatch, self._write_fasta)
        mocks2["extract_blast"].assert_not_called()
        mocks2["build_last"].assert_called_once()

    def test_mismatched_ref_mode_does_not_reuse(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        self._run(tmp_path, fasta_query, nodes_file, monkeypatch, self._write_fasta,
                   ref_mode="organelles-prokaryotes")

        mocks2 = self._run(tmp_path, fasta_query, nodes_file, monkeypatch, self._write_fasta,
                            ref_mode="full")  # differs from the first run's marker
        mocks2["extract_blast"].assert_called_once()
        mocks2["build_last"].assert_called_once()

    def test_first_run_writes_marker_file(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        self._run(tmp_path, fasta_query, nodes_file, monkeypatch, self._write_fasta)
        fasta_path = tmp_path / "out_marker_resume" / "subset_last_db" / "marker_resume.combined.fa"
        if not fasta_path.exists():
            # last_db_prefix layout may differ by version; fall back to a search.
            candidates = list((tmp_path / "out_marker_resume").rglob("*.combined.fa"))
            assert candidates, "no combined.fa produced by the fresh run"
            fasta_path = candidates[0]
        assert (fasta_path.parent / (fasta_path.name + ".done")).exists()


# ---------------------------------------------------------------------------
# Boolean LCA override forwarding to classify stage
# ---------------------------------------------------------------------------

class TestBooleanLcaOverrideForwarding:
    """Verify that suppress_unclassified_nodes and cross_clade_graduated_off flow
    from lca_overrides through run_metagenome_pipeline to cmd_classify args."""

    def _run_with_overrides(self, tmp_path, fasta_query, nodes_file, monkeypatch, lca_overrides):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="flag_test",
            outdir=str(tmp_path / "out_flags"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
            lca_overrides=lca_overrides,
        )
        classify_args = mocks["classify"].call_args[0][0]
        return classify_args

    def test_suppress_unclassified_nodes_forwarded_when_true(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        args = self._run_with_overrides(
            tmp_path, fasta_query, nodes_file, monkeypatch,
            {"suppress_unclassified_nodes": True},
        )
        assert args.suppress_unclassified_nodes is True

    def test_suppress_unclassified_nodes_false_by_default(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        args = self._run_with_overrides(
            tmp_path, fasta_query, nodes_file, monkeypatch,
            {},
        )
        assert args.suppress_unclassified_nodes is False

    def test_cross_clade_graduated_off_forwarded(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        args = self._run_with_overrides(
            tmp_path, fasta_query, nodes_file, monkeypatch,
            {"cross_clade_graduated_off": True},
        )
        assert args.cross_clade_graduated_off is True


# ---------------------------------------------------------------------------
# metagenome private utility functions
# ---------------------------------------------------------------------------

class TestMetagenomePrivateUtils:
    def test_load_taxids_from_file(self, tmp_path):
        from fillet.metagenome import _load_taxids_from_file
        f = tmp_path / "taxids.txt"
        f.write_text("9606\n9031\n# comment line\n9603\n\n")
        result = _load_taxids_from_file(f)
        assert result == {"9606", "9031", "9603"}

    def test_load_taxids_skips_comment_lines(self, tmp_path):
        from fillet.metagenome import _load_taxids_from_file
        f = tmp_path / "taxids.txt"
        f.write_text("# header\n9606\n")
        result = _load_taxids_from_file(f)
        assert result == {"9606"}
        assert "# header" not in result

    def test_db_exists_false_when_no_sentinel(self, tmp_path):
        from fillet.metagenome import _db_exists
        assert not _db_exists(tmp_path / "mydb")

    def test_db_exists_true_when_suf_file_present(self, tmp_path):
        from fillet.metagenome import _db_exists
        (tmp_path / "mydb.suf").touch()
        assert _db_exists(tmp_path / "mydb")

    def test_db_exists_true_when_chunk_plan_present(self, tmp_path):
        from fillet.metagenome import _db_exists
        (tmp_path / "chunk_plan.json").touch()
        assert _db_exists(tmp_path / "prefix")

    def test_append_fasta_appends_records(self, tmp_path):
        from fillet.metagenome import _append_fasta
        src = tmp_path / "src.fasta"
        dst = tmp_path / "dst.fasta"
        src.write_text(">r1\nACGT\n>r2\nTGCA\n")
        dst.write_text(">existing\nAAAA\n")
        count = _append_fasta(src, dst)
        assert count == 2
        content = dst.read_text()
        assert ">r1" in content
        assert ">r2" in content
        assert ">existing" in content


# ---------------------------------------------------------------------------
# run_screening_phase
# ---------------------------------------------------------------------------

class TestPrintPreprocessStats:
    """print_preprocess_stats() was extracted out of run_screening_phase() so
    batch.py's screening-resume path (an already-screened sample, cached stats
    reloaded from BatchProgress) can reprint the exact same read-fate detail as a
    fresh run instead of just an abbreviated one-liner -- Tyler explicitly asked
    for this, 2026-07-08 ("I'd also like for the 1/7, 2/7 etc to still display the
    full stage 0 preprocessing"). Both callers must produce identical output for
    the same stats dict."""

    def test_prints_full_read_funnel(self, capsys):
        from fillet.metagenome import print_preprocess_stats

        print_preprocess_stats({
            "raw_reads": 2300000, "adapter_trimmed_reads": 2299997,
            "merged_reads": 1149834, "unmerged_reads": 332,
            "after_trim": 1141418, "after_adapter_check": 1141418,
            "after_dedup": 939334, "dedup_dropped": 202084,
        }, "garg_up_bac_euk")

        out = capsys.readouterr().out
        assert "[garg_up_bac_euk]   Input reads:         2,300,000" in out
        assert "Adapter-trimmed:     2,299,997" in out
        assert "Merged (PE overlap): 1,149,834  (+ 332 unmerged mates kept (2 per pair))" in out
        assert "After dedup:         939,334  (dropped 202,084 duplicates)" in out

    def test_missing_fields_are_skipped_not_crashed(self, capsys):
        from fillet.metagenome import print_preprocess_stats

        print_preprocess_stats({}, "s1")

        out = capsys.readouterr().out
        assert "Input reads" not in out
        assert "Adapter-trimmed" not in out
        # after_dedup always prints, falling back to "?" when absent
        assert "After dedup:         ?" in out


class TestReconstructPreprocessStatsFromDisk:
    """Samples screened by a run from BEFORE preprocess_stats started being cached
    (2026-07-08) have a batch_progress.json entry with nothing to reprint on
    resume -- Tyler asked for this to be backfilled rather than just fixed going
    forward, since it left the CURRENT Yukon run's already-screened samples still
    showing nothing. This reconstructs what it can from files preprocess_reads()
    leaves on disk: raw_reads from the fastp JSON, after_trim/after_adapter_check/
    after_dedup/dedup_dropped by counting FASTA records. Cannot recover the
    merged/unmerged breakdown -- those intermediate FASTQs are deleted by
    preprocess_reads() itself once trimmed.fasta is built."""

    def _write_fastp_json(self, path, raw_reads=2300000, adapter_trimmed=2299997):
        import json
        path.write_text(json.dumps({
            "summary": {"before_filtering": {"total_reads": raw_reads}},
            "adapter_cutting": {"adapter_trimmed_reads": adapter_trimmed},
            "merged_and_filtered": {"total_reads": 1149834},
        }))

    def _write_fasta(self, path, n_records):
        path.write_text("".join(f">r{i}\nACGT\n" for i in range(n_records)))

    def test_recovers_all_recoverable_fields(self, tmp_path):
        from fillet.metagenome import reconstruct_preprocess_stats_from_disk

        self._write_fastp_json(tmp_path / "garg_up.fastp.json")
        self._write_fasta(tmp_path / "garg_up.trimmed.fasta", 100)
        self._write_fasta(tmp_path / "garg_up.adapter-checked.fasta", 95)
        self._write_fasta(tmp_path / "garg_up.dedup.fasta", 80)

        stats = reconstruct_preprocess_stats_from_disk(tmp_path, "garg_up")

        assert stats["raw_reads"] == 2300000
        assert stats["after_trim"] == 100
        assert stats["after_adapter_check"] == 95
        assert stats["after_dedup"] == 80
        assert stats["dedup_dropped"] == 15  # 95 - 80, from after_adapter_check not after_trim

    def test_falls_back_to_after_trim_when_no_adapter_check_file(self, tmp_path):
        """adapter_check=False in the original run means no *.adapter-checked.fasta
        exists -- dedup_dropped must be computed against after_trim instead."""
        from fillet.metagenome import reconstruct_preprocess_stats_from_disk

        self._write_fasta(tmp_path / "garg_up.trimmed.fasta", 100)
        self._write_fasta(tmp_path / "garg_up.dedup.fasta", 90)

        stats = reconstruct_preprocess_stats_from_disk(tmp_path, "garg_up")

        assert "after_adapter_check" not in stats
        assert stats["after_dedup"] == 90
        assert stats["dedup_dropped"] == 10

    def test_missing_files_produce_partial_not_crash(self, tmp_path):
        from fillet.metagenome import reconstruct_preprocess_stats_from_disk

        stats = reconstruct_preprocess_stats_from_disk(tmp_path, "nonexistent")

        assert stats == {}

    def test_output_feeds_print_preprocess_stats_cleanly(self, tmp_path, capsys):
        """End-to-end: reconstructed stats must render sensibly through the same
        print function fresh-screened samples use, gracefully omitting the
        unrecoverable Merged (PE overlap) line rather than printing garbage."""
        from fillet.metagenome import reconstruct_preprocess_stats_from_disk, print_preprocess_stats

        self._write_fastp_json(tmp_path / "garg_up.fastp.json")
        self._write_fasta(tmp_path / "garg_up.trimmed.fasta", 100)
        self._write_fasta(tmp_path / "garg_up.adapter-checked.fasta", 95)
        self._write_fasta(tmp_path / "garg_up.dedup.fasta", 80)

        stats = reconstruct_preprocess_stats_from_disk(tmp_path, "garg_up")
        print_preprocess_stats(stats, "garg_up")

        out = capsys.readouterr().out
        assert "Input reads:         2,300,000" in out
        assert "Merged (PE overlap)" not in out  # not recoverable -- must not fabricate
        assert "Adapter-remnant chk: 95  (dropped 5)" in out
        assert "After dedup:         80  (dropped 15 duplicates)" in out


class TestRunScreeningPhase:
    """Tests for the standalone run_screening_phase function (lines 113-191)."""

    from fillet.metagenome import run_screening_phase

    def test_query_only_with_taxid_file(self, tmp_path):
        """Lines 113-160: query + taxid_file path (no preprocessing, no screening)."""
        from fillet.metagenome import run_screening_phase
        q = tmp_path / "reads.fasta"
        q.write_text(">r1\nACGT\n")
        taxid_file = tmp_path / "taxids.txt"
        taxid_file.write_text("9606\n9031\n")
        result = run_screening_phase(
            query=q, sample_id="s1", outdir=tmp_path / "out",
            taxid_file=taxid_file, verbose=False,
        )
        assert "9606" in result["raw_taxids"]
        assert result["taxids_from_screener"] == 2

    def test_no_query_no_fastq_raises(self, tmp_path):
        """Line 151: neither query nor r1/bam raises ValueError."""
        from fillet.metagenome import run_screening_phase
        with pytest.raises(ValueError, match="Provide --query"):
            run_screening_phase(sample_id="s1", outdir=tmp_path / "out", verbose=False)

    def test_no_kraken_db_raises(self, tmp_path):
        """Line 163: taxid_file=None and no kraken_db raises ValueError."""
        from fillet.metagenome import run_screening_phase
        q = tmp_path / "reads.fasta"
        q.write_text(">r1\nACGT\n")
        with pytest.raises(ValueError, match="--kraken-db is required"):
            run_screening_phase(
                query=q, sample_id="s1", outdir=tmp_path / "out", verbose=False,
            )

    def test_empty_taxa_from_screener_raises(self, tmp_path, monkeypatch):
        """Lines 181-185: screener returns no taxa → RuntimeError."""
        from fillet.metagenome import run_screening_phase
        q = tmp_path / "reads.fasta"
        q.write_text(">r1\nACGT\n")
        monkeypatch.setattr(
            "fillet.krakenutils.screen_reads",
            MagicMock(return_value=(set(), tmp_path / "report.txt", "krakenuniq", None)),
        )
        with pytest.raises(RuntimeError, match="No taxa found"):
            run_screening_phase(
                query=q, sample_id="s1", outdir=tmp_path / "out",
                kraken_db="/fake/db", verbose=False,
            )

    def test_screener_returns_taxids(self, tmp_path, monkeypatch):
        """Lines 164-191: kraken_db given → screen_reads called, taxids returned."""
        from fillet.metagenome import run_screening_phase
        q = tmp_path / "reads.fasta"
        q.write_text(">r1\nACGT\n")
        monkeypatch.setattr(
            "fillet.krakenutils.screen_reads",
            MagicMock(return_value=({"9606"}, tmp_path / "screen.txt", "krakenuniq", None)),
        )
        result = run_screening_phase(
            query=q, sample_id="s1", outdir=tmp_path / "out",
            kraken_db="/fake/db", verbose=False,
        )
        assert "9606" in result["raw_taxids"]
        assert result["taxids_from_screener"] == 1

    def test_screener_unclassified_fraction_computed(self, tmp_path, monkeypatch):
        """2026-07 audit finding: this function -- the one batch.py's shared-DB
        Phase 1 loop actually calls -- never computed screener_unclassified_fraction
        at all, unlike run_metagenome_pipeline()'s own (separate) Stage 1 screening
        block. Left batch_stats.tsv's Classified_Reads/Pct_Classified columns
        always empty for every `fillet batch` run, since batch.py had nothing to
        derive them from."""
        from fillet.metagenome import run_screening_phase
        q = tmp_path / "reads.fasta"
        q.write_text(">r1\nACGT\n")
        report = tmp_path / "screen.krakenuniq.report.txt"
        # KrakenUniq >=1.0 format: 9 tab-separated columns, taxid at index 6,
        # unclassified row has taxid "0". 25% unclassified (25.00, taxid 0).
        report.write_text(
            "%\treads\ttaxReads\tkmers\tdup\tcov\ttaxID\trank\tname\n"
            "25.00\t250\t250\t100\t1.0\t1.0\t0\tno rank\tunclassified\n"
            "75.00\t750\t750\t100\t1.0\t1.0\t9606\tspecies\tHomo sapiens\n"
        )
        monkeypatch.setattr(
            "fillet.krakenutils.screen_reads",
            MagicMock(return_value=({"9606"}, report, "krakenuniq", None)),
        )
        result = run_screening_phase(
            query=q, sample_id="s1", outdir=tmp_path / "out",
            kraken_db="/fake/db", verbose=False,
        )
        assert result["screener_unclassified_fraction"] == pytest.approx(0.25)

    def test_screener_verbose(self, tmp_path, monkeypatch, capsys):
        """Lines 166-188: verbose=True prints stage info."""
        from fillet.metagenome import run_screening_phase
        q = tmp_path / "reads.fasta"
        q.write_text(">r1\nACGT\n")
        monkeypatch.setattr(
            "fillet.krakenutils.screen_reads",
            MagicMock(return_value=({"9606"}, tmp_path / "screen.txt", "krakenuniq", None)),
        )
        run_screening_phase(
            query=q, sample_id="s1", outdir=tmp_path / "out",
            kraken_db="/fake/db", verbose=True,
        )
        captured = capsys.readouterr()
        assert "Stage 1" in captured.out or "s1" in captured.out

    def test_fastq_preprocessing_path(self, tmp_path, monkeypatch):
        """Lines 120-148: fastq_r1 given → preprocessing runs then screening skipped via taxid_file."""
        from fillet.metagenome import run_screening_phase
        preprocessed = tmp_path / "preprocessed.fasta"
        preprocessed.write_text(">r1\nACGT\n")
        mock_preprocess = MagicMock(return_value=(
            preprocessed,
            {"after_trim": 100, "after_dedup": 90, "after_adapter_check": 90},
        ))
        monkeypatch.setattr("fillet.preprocessing.preprocess_reads", mock_preprocess)
        monkeypatch.setattr(
            "fillet.preprocessing.find_preprocessor",
            MagicMock(return_value=("/usr/bin/fastp", "fastp")),
        )
        taxid_file = tmp_path / "taxids.txt"
        taxid_file.write_text("9606\n")
        result = run_screening_phase(
            fastq_r1=tmp_path / "r1.fq", sample_id="s1",
            outdir=tmp_path / "out", taxid_file=taxid_file, verbose=False,
        )
        mock_preprocess.assert_called_once()
        assert result["query"] == str(preprocessed)

    def test_skip_flags_forwarded_to_preprocess_reads(self, tmp_path, monkeypatch):
        """Dataset-onramps feature (feature_dataset_onramps_plan_2026-09-17.md):
        run_screening_phase's own skip_adapter_trim/skip_merge/skip_dedup
        params -- batch.py's Phase 1 shared-DB screening call site -- must
        reach preprocess_reads()."""
        from fillet.metagenome import run_screening_phase
        preprocessed = tmp_path / "preprocessed.fasta"
        preprocessed.write_text(">r1\nACGT\n")
        mock_preprocess = MagicMock(return_value=(
            preprocessed,
            {"after_trim": 100, "after_dedup": 90, "after_adapter_check": 90},
        ))
        monkeypatch.setattr("fillet.preprocessing.preprocess_reads", mock_preprocess)
        monkeypatch.setattr(
            "fillet.preprocessing.find_preprocessor",
            MagicMock(return_value=("/usr/bin/fastp", "fastp")),
        )
        taxid_file = tmp_path / "taxids.txt"
        taxid_file.write_text("9606\n")
        run_screening_phase(
            fastq_r1=tmp_path / "r1.fq", sample_id="s1",
            outdir=tmp_path / "out", taxid_file=taxid_file, verbose=False,
            skip_adapter_trim=True, skip_merge=True, skip_dedup=True,
        )
        call_kwargs = mock_preprocess.call_args.kwargs
        assert call_kwargs["skip_adapter_trim"] is True
        assert call_kwargs["skip_merge"] is True
        assert call_kwargs["skip_dedup"] is True

    def test_skip_flags_default_false_backward_compat(self, tmp_path, monkeypatch):
        """Backward compat: no skip_* kwargs passed at all (every pre-existing
        call site) must still produce the exact same preprocess_reads() call
        as before this feature existed -- all 3 flags False."""
        from fillet.metagenome import run_screening_phase
        preprocessed = tmp_path / "preprocessed.fasta"
        preprocessed.write_text(">r1\nACGT\n")
        mock_preprocess = MagicMock(return_value=(
            preprocessed,
            {"after_trim": 100, "after_dedup": 90, "after_adapter_check": 90},
        ))
        monkeypatch.setattr("fillet.preprocessing.preprocess_reads", mock_preprocess)
        monkeypatch.setattr(
            "fillet.preprocessing.find_preprocessor",
            MagicMock(return_value=("/usr/bin/fastp", "fastp")),
        )
        taxid_file = tmp_path / "taxids.txt"
        taxid_file.write_text("9606\n")
        run_screening_phase(
            fastq_r1=tmp_path / "r1.fq", sample_id="s1",
            outdir=tmp_path / "out", taxid_file=taxid_file, verbose=False,
        )
        call_kwargs = mock_preprocess.call_args.kwargs
        assert call_kwargs["skip_adapter_trim"] is False
        assert call_kwargs["skip_merge"] is False
        assert call_kwargs["skip_dedup"] is False


# ---------------------------------------------------------------------------
# _open_fasta with gzip
# ---------------------------------------------------------------------------

class TestOpenFastaGzip:
    def test_gzip_path(self, tmp_path):
        """Lines 66-67: _open_fasta opens .gz files."""
        import gzip
        from fillet.metagenome import _open_fasta
        gz = tmp_path / "reads.fa.gz"
        with gzip.open(gz, "wt", encoding="utf-8") as f:
            f.write(">r1\nACGT\n")
        with _open_fasta(gz) as fh:
            content = fh.read()
        assert ">r1" in content


# ---------------------------------------------------------------------------
# Verbose output coverage (lines 319-447, 460-562+)
# ---------------------------------------------------------------------------

class TestVerboseOutputCoverage:
    """Run pipeline with verbose=True to cover print/banner branches."""

    def test_verbose_pipeline_all_stages(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """Lines 430-447, 460+: verbose=True path covers banner and stage output."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        from fillet.metagenome import run_metagenome_pipeline

        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="s_verbose",
            outdir=str(tmp_path / "out_verbose"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=True,
            yes=True,
        )

    def test_verbose_pipeline_no_train_file(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """Lines 318-320: last_train_file=None → find_default_train_file called."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        from fillet.metagenome import run_metagenome_pipeline

        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="s_notrain",
            outdir=str(tmp_path / "out_notrain"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file=None,
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )
        mocks["find_train"].assert_called()

    def test_verbose_pipeline_with_fastq_r1(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """Lines 432-447, 460-474: verbose=True with fastq_r1 (preprocessing path)."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        from fillet.metagenome import run_metagenome_pipeline

        run_metagenome_pipeline(
            fastq_r1=str(tmp_path / "r1.fq"),
            sample_id="s_fastq",
            outdir=str(tmp_path / "out_fastq"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=True,
            yes=True,
        )

    def test_from_stage_screen_no_query_raises(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """Line 345: from_stage='screen', no query, auto-discovery fails → ValueError."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        from fillet.metagenome import run_metagenome_pipeline

        with pytest.raises(ValueError, match="--from-stage"):
            run_metagenome_pipeline(
                sample_id="s_err",
                outdir=str(tmp_path / "out_err"),
                nodes_path=str(nodes_file),
                blast_db_dir="/fake/blast_db",
                kraken_db="/fake/kraken_db",
                last_train_file="/fake/train.model",
                from_stage="screen",
                max_seqs_per_taxon=100,
                chunked_db=False,
                verbose=False,
                yes=True,
            )

    def test_existing_runtime_log_loaded(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """Lines 420-424: existing pipeline_runtime.json is read and updated."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        from fillet.metagenome import run_metagenome_pipeline
        import json as _json

        outdir = tmp_path / "out_log"
        outdir.mkdir()
        runtime_log = outdir / "pipeline_runtime.json"
        runtime_log.write_text(_json.dumps({"prior_key": "prior_val"}), encoding="utf-8")

        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="s_log",
            outdir=str(outdir),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )
        # The pipeline ran without raising; runtime log was read and written.
        # Pre-existing bug (found by independent audit, 2026-07-15): `json`
        # was used at this exact read-modify-write site but never imported
        # anywhere in the module -- every call raised NameError, silently
        # swallowed by a bare `except Exception: pass`, so this OLD assertion
        # (file exists + is valid JSON) passed regardless, since PipelineDisplay
        # itself also writes to runtime_path independently. Checking for the
        # "config" key specifically is what actually exercises this snippet.
        assert runtime_log.exists()
        updated = _json.loads(runtime_log.read_text())
        assert isinstance(updated, dict)
        assert "config" in updated, "the config snapshot was never merged in and written"
        assert updated["config"]["sample_id"] == "s_log"
        assert updated.get("prior_key") == "prior_val", "prior runtime_log content must be preserved, not clobbered"

    def test_pipeline_summary_json_written(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """The missing `json` import (independent audit, 2026-07-15) also
        silently broke this second, unrelated write site: pipeline_summary.json
        was never actually written by any call to run_metagenome_pipeline, in
        any mode, ever -- the NameError was swallowed by the same bare
        `except Exception: pass` pattern."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        from fillet.metagenome import run_metagenome_pipeline

        outdir = tmp_path / "out_summary"
        outdir.mkdir()

        result = run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="s_summary",
            outdir=str(outdir),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )

        assert "pipeline_summary_path" in result, "pipeline_summary.json write must have succeeded"
        ps_path = Path(result["pipeline_summary_path"])
        assert ps_path.exists()
        import json as _json
        _json.loads(ps_path.read_text(encoding="utf-8"))  # must parse as valid JSON

    def test_verbose_pipeline_bam_input(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """Line 434, 462: verbose=True with bam input shows BAM banner."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        from fillet.metagenome import run_metagenome_pipeline

        run_metagenome_pipeline(
            bam=str(tmp_path / "test.bam"),
            sample_id="s_bam",
            outdir=str(tmp_path / "out_bam"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=True,
            yes=True,
        )

    def test_verbose_pipeline_fastq_r2(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """Line 438, 466: verbose=True with fastq_r2 shows R2 banner."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        from fillet.metagenome import run_metagenome_pipeline

        run_metagenome_pipeline(
            fastq_r1=str(tmp_path / "r1.fq"),
            fastq_r2=str(tmp_path / "r2.fq"),
            sample_id="s_pe",
            outdir=str(tmp_path / "out_pe"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=True,
            yes=True,
        )

    def test_verbose_pipeline_taxid_file_skip_screening(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """Lines 613-623: verbose=True with taxid_file (skip_screening) path."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        from fillet.metagenome import run_metagenome_pipeline

        taxid_file = tmp_path / "taxids.txt"
        taxid_file.write_text("9606\n9031\n")
        mocks["filter_seeds"].return_value = ({"9606", "9031"}, 0)
        mocks["expand_taxids"].return_value = {"9606", "9031"}

        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="s_taxidfile",
            outdir=str(tmp_path / "out_taxidfile"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            taxid_file=str(taxid_file),
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=True,
            yes=True,
        )

    def test_verbose_pipeline_custom_refs(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """Lines 444-446: verbose=True with custom_ref_fastas shows refs."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        mocks["extract_blast"].return_value = (0, {})  # no NT sequences
        from fillet.metagenome import run_metagenome_pipeline

        taxid_file = tmp_path / "taxids.txt"
        taxid_file.write_text("9606\n")
        custom_ref = tmp_path / "custom.fa"
        custom_ref.write_text(">custom_ref\nACGTACGT\n")

        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="s_custom",
            outdir=str(tmp_path / "out_custom"),
            nodes_path=str(nodes_file),
            taxid_file=str(taxid_file),
            custom_ref_fastas=[str(custom_ref)],
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=True,
            yes=True,
        )


# ---------------------------------------------------------------------------
# BatchStats: read_assignments.tsv parsed after classify (lines 906-928, 1127-1152)
# ---------------------------------------------------------------------------

class TestBatchStatsAssignmentParsing:
    """Classify mock writes a fake read_assignments.tsv; pipeline parses it."""

    def _run(self, tmp_path, fasta_query, nodes_file, monkeypatch, tsv_rows, sample_id="s_stats"):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        outdir = tmp_path / f"out_{sample_id}"

        def _classify_writes_tsv(args):
            # Real cmd_classify writes read_assignments.tsv under analyses_outdir
            # (falling back to outdir when unset, e.g. a bare `fillet classify`
            # call) -- mirror that here so this mock matches reality.
            out = Path(getattr(args, "analyses_outdir", None) or args.outdir)
            out.mkdir(parents=True, exist_ok=True)
            # classify_args uses prefix= for the sample name, not sample_id=
            tsv = out / f"{args.prefix}.read_assignments.tsv"
            tsv.write_text(tsv_rows, encoding="utf-8")

        mocks["classify"].side_effect = _classify_writes_tsv

        from fillet.metagenome import run_metagenome_pipeline
        return run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id=sample_id,
            outdir=str(outdir),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )

    def test_assigned_unassigned_counted(self, tmp_path, fasta_query, nodes_file, monkeypatch):
        """Lines 906-928: reads_assigned + reads_unassigned parsed from TSV."""
        rows = (
            "read_id\tassigned_taxid\tassigned_name\tdamage_score\n"
            "r1\t9606\tHomo sapiens\t0.00\n"
            "r2\t9031\tGallus gallus\t0.00\n"
            "r3\t0\tunclassified\t0.00\n"
        )
        result = self._run(tmp_path, fasta_query, nodes_file, monkeypatch, rows)
        assert result["reads_assigned"] == 2
        assert result["reads_unassigned"] == 1
        assert result["taxa_with_reads"] == 2
        assert result["pct_assigned"] == pytest.approx(200 / 3, rel=1e-6)

    def test_damage_scores_averaged(self, tmp_path, fasta_query, nodes_file, monkeypatch):
        """Lines 1131-1152: damage_score > 0 rows collected; mean computed."""
        rows = (
            "read_id\tassigned_taxid\tassigned_name\tdamage_score\n"
            "r1\t9606\tHomo sapiens\t0.40\n"
            "r2\t9606\tHomo sapiens\t0.60\n"
            "r3\t9031\tGallus gallus\t0.00\n"
        )
        result = self._run(tmp_path, fasta_query, nodes_file, monkeypatch, rows,
                           sample_id="s_dmg")
        assert result["reads_with_damage"] == 2
        assert result["mean_damage_score"] == pytest.approx(0.50, abs=1e-9)

    def test_no_damage_reads_mean_zero(self, tmp_path, fasta_query, nodes_file, monkeypatch):
        """Lines 1151-1152: no damage_score > 0 → mean_damage_score == 0.0."""
        rows = (
            "read_id\tassigned_taxid\tassigned_name\tdamage_score\n"
            "r1\t9606\tHomo sapiens\t0.00\n"
        )
        result = self._run(tmp_path, fasta_query, nodes_file, monkeypatch, rows,
                           sample_id="s_nodmg")
        assert result["reads_with_damage"] == 0
        assert result["mean_damage_score"] == 0.0


# ---------------------------------------------------------------------------
# Read-stage reconciliation (read-fate ledger plan, Phase 0)
# ---------------------------------------------------------------------------

class TestReadStageReconciliation:
    """Every run must produce a reconcile_counts()-shaped block, both in
    pipeline_summary.json and (when a .fillet exists) the
    read_stage_reconciliation SQLite table -- this is the structural
    guarantee that the zero-LAST-hit population (a read that passes
    preprocessing but never gets a row in read_assignments.tsv) becomes
    measurable instead of silently vanishing."""

    def test_reconciliation_detects_invisible_zero_alignment_read(
        self, tmp_path, nodes_file, monkeypatch
    ):
        import json as _json
        import sqlite3 as _sqlite3
        from fillet.metagenome import run_metagenome_pipeline, _DIR_RUNDATA

        sample_id = "s_reconcile"
        outdir = tmp_path / "out_reconcile"
        maf_path = outdir / _DIR_RUNDATA / sample_id / "alignment" / f"{sample_id}.last.maf"

        # preprocess_stats is only populated for fastq input (query=FASTA
        # skips the preprocessing stage entirely) -- see
        # test_preprocessing_not_called_for_fasta_query above.
        r1 = tmp_path / "reconcile_r1.fastq.gz"
        r1.write_text("@r1\nACGT\n+\nIIII\n")

        mocks = _make_mocks(tmp_path)
        # 4 reads passed preprocessing; only 3 (r1,r2,r3) get any LAST
        # alignment block at all -- r4 is the invisible zero-alignment read.
        mocks["preprocess_reads"].return_value = (
            tmp_path / "preprocessed.fasta",
            {"raw_reads": 5, "after_trim": 5, "after_adapter_check": 5, "after_dedup": 4},
        )

        def _classify_side_effect(args):
            maf_path.parent.mkdir(parents=True, exist_ok=True)
            maf_path.write_text(
                "a score=100\n"
                "s ref1|taxid:9606 0 10 + 100 ACGTACGTAC\n"
                "s r1 0 10 + 12 ACGTACGTAC\n"
                "\n"
                "a score=90\n"
                "s ref2|taxid:9606 0 10 + 100 ACGTACGTAC\n"
                "s r2 0 10 + 12 ACGTACGTAC\n"
                "\n"
                "a score=80\n"
                "s ref3|taxid:9031 0 10 + 100 ACGTACGTAC\n"
                "s r3 0 10 + 12 ACGTACGTAC\n"
                "\n",
                encoding="utf-8",
            )
            out = Path(getattr(args, "analyses_outdir", None) or args.outdir)
            out.mkdir(parents=True, exist_ok=True)
            (out / f"{args.prefix}.read_assignments.tsv").write_text(
                "read_id\tassigned_taxid\tassigned_name\tdamage_score\tstatus\n"
                "r1\t9606\tHomo sapiens\t0.00\tassigned\n"
                "r2\t9606\tHomo sapiens\t0.00\tassigned\n"
                "r3\t0\tunclassified\t0.00\tunclassified:no_candidate_hits\n",
                encoding="utf-8",
            )
            lib_dir = outdir / "Libraries"
            lib_dir.mkdir(parents=True, exist_ok=True)
            (lib_dir / f"{sample_id}.fillet").touch()

        mocks["classify"].side_effect = _classify_side_effect
        _apply_mocks(monkeypatch, mocks)

        result = run_metagenome_pipeline(
            fastq_r1=str(r1),
            sample_id=sample_id,
            outdir=str(outdir),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )

        ps = _json.loads(Path(result["pipeline_summary_path"]).read_text(encoding="utf-8"))
        rec = ps["reconciliation"]
        assert rec["n_after_dedup"] == 4
        assert rec["n_in_maf"] == 3
        assert rec["n_assignment_rows"] == 3
        assert rec["n_unaligned"] == 1
        assert rec["balances"] is False, "4 preprocessed reads but only 3 assignment rows must NOT balance"

        con = _sqlite3.connect(result["sqlite_path"])
        row = con.execute(
            "SELECT n_after_dedup, n_in_maf, n_assignment_rows, n_unaligned, balances "
            "FROM read_stage_reconciliation WHERE sample_id=?",
            (sample_id,),
        ).fetchone()
        con.close()
        assert row == (4, 3, 3, 1, 0)

    def test_reconciliation_balances_when_every_read_gets_a_row(
        self, tmp_path, nodes_file, monkeypatch
    ):
        from fillet.metagenome import run_metagenome_pipeline, _DIR_RUNDATA

        sample_id = "s_balanced"
        outdir = tmp_path / "out_balanced"
        maf_path = outdir / _DIR_RUNDATA / sample_id / "alignment" / f"{sample_id}.last.maf"

        r1 = tmp_path / "balanced_r1.fastq.gz"
        r1.write_text("@r1\nACGT\n+\nIIII\n")

        mocks = _make_mocks(tmp_path)
        mocks["preprocess_reads"].return_value = (
            tmp_path / "preprocessed.fasta",
            {"raw_reads": 2, "after_trim": 2, "after_adapter_check": 2, "after_dedup": 2},
        )

        def _classify_side_effect(args):
            maf_path.parent.mkdir(parents=True, exist_ok=True)
            maf_path.write_text(
                "a score=100\n"
                "s ref1|taxid:9606 0 10 + 100 ACGTACGTAC\n"
                "s r1 0 10 + 12 ACGTACGTAC\n"
                "\n"
                "a score=90\n"
                "s ref2|taxid:9606 0 10 + 100 ACGTACGTAC\n"
                "s r2 0 10 + 12 ACGTACGTAC\n"
                "\n",
                encoding="utf-8",
            )
            out = Path(getattr(args, "analyses_outdir", None) or args.outdir)
            out.mkdir(parents=True, exist_ok=True)
            (out / f"{args.prefix}.read_assignments.tsv").write_text(
                "read_id\tassigned_taxid\tassigned_name\tdamage_score\tstatus\n"
                "r1\t9606\tHomo sapiens\t0.00\tassigned\n"
                "r2\t9606\tHomo sapiens\t0.00\tassigned\n",
                encoding="utf-8",
            )

        mocks["classify"].side_effect = _classify_side_effect
        _apply_mocks(monkeypatch, mocks)

        result = run_metagenome_pipeline(
            fastq_r1=str(r1),
            sample_id=sample_id,
            outdir=str(outdir),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )

        import json as _json
        ps = _json.loads(Path(result["pipeline_summary_path"]).read_text(encoding="utf-8"))
        assert ps["reconciliation"]["balances"] is True
        assert ps["reconciliation"]["n_unaligned"] == 0


# ---------------------------------------------------------------------------
# emit_unaligned_reads flag threading (read-fate ledger plan, Phase 1)
# ---------------------------------------------------------------------------

class TestEmitUnalignedReadsThreading:
    """run_metagenome_pipeline's emit_unaligned_reads param has no bare CLI
    flag on `metagenome`/`batch` yet (deferred to Phase 5, tied to the
    read-ledger flag) -- but it must still reach cmd_classify's args
    correctly when passed programmatically, since AlignClassifyConfig
    (batch.py's real per-sample config) already carries the field."""

    def test_default_false_reaches_classify_args(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        captured = {}
        mocks = _make_mocks(tmp_path)

        def _capture(args):
            captured["emit_unaligned_reads"] = getattr(args, "emit_unaligned_reads", "MISSING")

        mocks["classify"].side_effect = _capture
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs)

        assert captured["emit_unaligned_reads"] is False

    def test_true_reaches_classify_args(
        self, tmp_path, pipeline_kwargs, monkeypatch
    ):
        captured = {}
        mocks = _make_mocks(tmp_path)

        def _capture(args):
            captured["emit_unaligned_reads"] = getattr(args, "emit_unaligned_reads", "MISSING")

        mocks["classify"].side_effect = _capture
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**{**pipeline_kwargs, "emit_unaligned_reads": True})

        assert captured["emit_unaligned_reads"] is True

    def test_align_classify_config_default_matches_run_metagenome_pipeline(self):
        """AlignClassifyConfig (batch.py's real per-sample config) and
        run_metagenome_pipeline must agree on the default, or a caller that
        constructs one without explicitly setting the field gets a silently
        different behavior than a direct run_metagenome_pipeline() call."""
        import inspect
        from fillet.metagenome import AlignClassifyConfig, run_metagenome_pipeline

        cfg_default = AlignClassifyConfig().emit_unaligned_reads
        sig_default = inspect.signature(run_metagenome_pipeline).parameters["emit_unaligned_reads"].default
        assert cfg_default is False
        assert sig_default is False


class TestTrackReadFateThreading:
    """run_metagenome_pipeline's track_read_fate param (read-fate ledger plan
    Phase 3) must reach preprocess_reads() -- same no-bare-CLI-flag-yet
    scoping as emit_unaligned_reads above (deferred to Phase 5's read-ledger
    flag)."""

    def test_default_false_reaches_preprocess_reads(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        r1 = tmp_path / "trf_r1.fastq.gz"
        r1.write_text("@r1\nACGT\n+\nIIII\n")

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            fastq_r1=str(r1), sample_id="s_trf_default",
            outdir=str(tmp_path / "out_trf_default"),
            nodes_path=str(nodes_file), blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db", last_train_file="/fake/train.model",
            max_seqs_per_taxon=100, chunked_db=False, verbose=False, yes=True,
        )
        assert mocks["preprocess_reads"].call_args.kwargs.get("track_read_fate") is False

    def test_true_reaches_preprocess_reads(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        r1 = tmp_path / "trf_r1_true.fastq.gz"
        r1.write_text("@r1\nACGT\n+\nIIII\n")

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            fastq_r1=str(r1), sample_id="s_trf_true",
            outdir=str(tmp_path / "out_trf_true"),
            nodes_path=str(nodes_file), blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db", last_train_file="/fake/train.model",
            max_seqs_per_taxon=100, chunked_db=False, verbose=False, yes=True,
            track_read_fate=True,
        )
        assert mocks["preprocess_reads"].call_args.kwargs.get("track_read_fate") is True

    def test_screen_reads_receives_track_read_fate(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query), sample_id="s_screen_trf",
            outdir=str(tmp_path / "out_screen_trf"),
            nodes_path=str(nodes_file), blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db", last_train_file="/fake/train.model",
            max_seqs_per_taxon=100, chunked_db=False, verbose=False, yes=True,
            track_read_fate=True,
        )
        assert mocks["screen_reads"].call_args.kwargs.get("track_read_fate") is True

    def test_screen_per_read_path_recorded_when_file_present(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """read-fate ledger plan Phase 4: metagenome.py records the per-read
        screening path beside ku_screened_out_path, using the deterministic
        naming convention screen_reads() itself writes to (its own return
        signature is unchanged to protect its several other callers)."""
        mocks = _make_mocks(tmp_path)
        outdir = tmp_path / "out_screen_perread"

        def _fake_screen_reads(**kwargs):
            screen_dir = Path(kwargs["outdir"])
            screen_dir.mkdir(parents=True, exist_ok=True)
            (screen_dir / f"{kwargs['sample_id']}.kraken2.per_read.tsv.gz").write_bytes(b"")
            return {"9606", "9031"}, screen_dir / "screen.report", "kraken2", None

        mocks["screen_reads"].side_effect = _fake_screen_reads
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(
            query=str(fasta_query), sample_id="s_screen_perread",
            outdir=str(outdir),
            nodes_path=str(nodes_file), blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db", last_train_file="/fake/train.model",
            max_seqs_per_taxon=100, chunked_db=False, verbose=False, yes=True,
            track_read_fate=True,
        )
        assert "screen_per_read_path" in result
        assert result["screen_per_read_path"].endswith("s_screen_perread.kraken2.per_read.tsv.gz")

    def test_screen_per_read_path_absent_when_track_read_fate_false(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(
            query=str(fasta_query), sample_id="s_screen_off",
            outdir=str(tmp_path / "out_screen_off"),
            nodes_path=str(nodes_file), blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db", last_train_file="/fake/train.model",
            max_seqs_per_taxon=100, chunked_db=False, verbose=False, yes=True,
        )
        assert "screen_per_read_path" not in result

    def test_raw_taxids_set_exposed_in_result(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """read-fate ledger plan Phase 4: the actual post-threshold taxid
        SET (not just its count) must be recoverable from result, matching
        run_screening_phase()'s pre-existing result["raw_taxids"] -- future
        ledger-building needs the real set for kraken_taxid_in_last_db."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(
            query=str(fasta_query), sample_id="s_raw_taxids",
            outdir=str(tmp_path / "out_raw_taxids"),
            nodes_path=str(nodes_file), blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db", last_train_file="/fake/train.model",
            max_seqs_per_taxon=100, chunked_db=False, verbose=False, yes=True,
        )
        assert result["raw_taxids"] == {"9606", "9031"}

    def test_align_classify_config_default_matches_run_metagenome_pipeline(self):
        import inspect
        from fillet.metagenome import AlignClassifyConfig, run_metagenome_pipeline

        cfg_default = AlignClassifyConfig().track_read_fate
        sig_default = inspect.signature(run_metagenome_pipeline).parameters["track_read_fate"].default
        assert cfg_default is False
        assert sig_default is False


# ---------------------------------------------------------------------------
# read_ledger build (read-fate ledger plan, Phase 5)
# ---------------------------------------------------------------------------

class TestReadLedgerBuild:
    def test_read_ledger_off_by_default_produces_no_ledger(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(
            query=str(fasta_query), sample_id="s_ledger_off",
            outdir=str(tmp_path / "out_ledger_off"),
            nodes_path=str(nodes_file), blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db", last_train_file="/fake/train.model",
            max_seqs_per_taxon=100, chunked_db=False, verbose=False, yes=True,
        )
        assert "read_ledger_path" not in result

    def test_read_ledger_compact_builds_a_real_ledger_from_assignments(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """End-to-end: read_ledger='compact' actually produces a readable
        ledger file from the classify mock's own read_assignments.tsv, with
        emit_unaligned_reads/track_read_fate auto-enabled per D7."""
        mocks = _make_mocks(tmp_path)
        outdir = tmp_path / "out_ledger_compact"
        captured_classify_args = {}

        def _fake_classify(args):
            captured_classify_args["emit_unaligned_reads"] = getattr(args, "emit_unaligned_reads", None)
            out = Path(getattr(args, "analyses_outdir", None) or args.outdir)
            out.mkdir(parents=True, exist_ok=True)
            (out / f"{args.prefix}.read_assignments.tsv").write_text(
                "read_id\tassigned_taxid\tassigned_name\tassigned_rank\tposterior\tentropy\t"
                "status\treason\tn_hits_raw\tn_hits_used\tbest_hit_taxid\tbest_hit_name\t"
                "best_bitscore\tbest_pident\tbest_qcov\tread_sequence\thit_filter_reason\thit_filter_breakdown\n"
                "r1\t9606\tHomo sapiens\tspecies\t0.9\t0.1\tassigned\t\t3\t3\t9606\tHomo sapiens\t"
                "200\t98\t0.9\tACGT\t\t\n",
                encoding="utf-8",
            )
            lib_dir = outdir / "Libraries"
            lib_dir.mkdir(parents=True, exist_ok=True)
            (lib_dir / "s_ledger_compact.fillet").touch()

        mocks["classify"].side_effect = _fake_classify
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(
            query=str(fasta_query), sample_id="s_ledger_compact",
            outdir=str(outdir),
            nodes_path=str(nodes_file), blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db", last_train_file="/fake/train.model",
            max_seqs_per_taxon=100, chunked_db=False, verbose=False, yes=True,
            read_ledger="compact",
        )

        assert captured_classify_args["emit_unaligned_reads"] is True, (
            "read_ledger != 'off' must auto-enable emit_unaligned_reads (plan D7)"
        )
        assert "read_ledger_path" in result
        ledger_path = Path(result["read_ledger_path"])
        assert ledger_path.exists()
        assert ledger_path.name.endswith(".read_ledger.csv.gz")

        import gzip, csv as _csv
        with gzip.open(ledger_path, "rt", encoding="utf-8") as fh:
            rows = list(_csv.DictReader(fh))
        assert len(rows) == 1
        assert rows[0]["read_id"] == "r1"
        assert rows[0]["final_fate"] == "assigned"
        assert rows[0]["sequence"] == "ACGT"

        manifest_path = Path(result["read_ledger_manifest_path"])
        assert manifest_path.exists()
        import json as _json
        manifest = _json.loads(manifest_path.read_text(encoding="utf-8"))
        assert manifest["n_rows"] == 1
        assert manifest["tier"] == "compact"

        # Manifest also lands in the .fillet SQLite database.
        import sqlite3
        con = sqlite3.connect(result["sqlite_path"])
        row = con.execute("SELECT tier, n_rows FROM read_ledger_manifest").fetchone()
        con.close()
        assert row == ("compact", 1)

    def test_read_ledger_in_db_writes_full_rows_to_sqlite(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        outdir = tmp_path / "out_ledger_in_db"

        def _fake_classify(args):
            out = Path(getattr(args, "analyses_outdir", None) or args.outdir)
            out.mkdir(parents=True, exist_ok=True)
            (out / f"{args.prefix}.read_assignments.tsv").write_text(
                "read_id\tassigned_taxid\tstatus\tread_sequence\n"
                "r1\t9606\tassigned\tACGT\n",
                encoding="utf-8",
            )
            lib_dir = outdir / "Libraries"
            lib_dir.mkdir(parents=True, exist_ok=True)
            (lib_dir / "s_ledger_in_db.fillet").touch()

        mocks["classify"].side_effect = _fake_classify
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(
            query=str(fasta_query), sample_id="s_ledger_in_db",
            outdir=str(outdir),
            nodes_path=str(nodes_file), blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db", last_train_file="/fake/train.model",
            max_seqs_per_taxon=100, chunked_db=False, verbose=False, yes=True,
            read_ledger="compact", read_ledger_in_db=True,
        )

        import sqlite3
        con = sqlite3.connect(result["sqlite_path"])
        rows = con.execute("SELECT read_id, sample_id FROM read_ledger").fetchall()
        con.close()
        assert rows == [("r1", "s_ledger_in_db")]

    def test_read_ledger_survives_missing_assignments_file(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """Non-fatal degradation: classify mock writes nothing at all --
        the ledger block must not crash the whole pipeline run."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(
            query=str(fasta_query), sample_id="s_ledger_no_assign",
            outdir=str(tmp_path / "out_ledger_no_assign"),
            nodes_path=str(nodes_file), blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db", last_train_file="/fake/train.model",
            max_seqs_per_taxon=100, chunked_db=False, verbose=False, yes=True,
            read_ledger="compact",
        )
        # Ledger still gets written (just with 0 rows), no crash.
        assert "read_ledger_path" in result


# ---------------------------------------------------------------------------
# Chunked alignment path (lines 983-1025)
# ---------------------------------------------------------------------------

class TestChunkedAlignPath:
    """from_stage=align + chunked_db=True → _use_chunked_align path covered."""

    def test_chunked_align_calls_builddb_functions(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """Lines 985-1025: chunked alignment path via fillet.builddb helpers."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        sample_id = "ch_sample"
        outdir = tmp_path / "out_chunked"
        outdir.mkdir(parents=True, exist_ok=True)

        # chunk_plan.json at last_db_prefix.parent satisfies both _db_exists and
        # _use_chunked_align checks.
        db_dir = outdir / "subset_last_db"
        db_dir.mkdir(parents=True, exist_ok=True)
        (db_dir / "chunk_plan.json").write_text('{"chunks": []}', encoding="utf-8")

        fake_maf = tmp_path / "chunk1.maf"
        fake_maf.write_text("# maf\n")

        load_plan_mock = MagicMock(return_value=[MagicMock()])
        align_chunked_mock = MagicMock(return_value=[fake_maf])
        merge_mafs_mock = MagicMock(return_value=500)
        monkeypatch.setattr("fillet.builddb.load_chunk_plan", load_plan_mock)
        monkeypatch.setattr("fillet.builddb.align_chunked", align_chunked_mock)
        monkeypatch.setattr("fillet.builddb.merge_chunked_mafs", merge_mafs_mock)

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id=sample_id,
            outdir=str(outdir),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=True,
            from_stage="align",
            verbose=False,
            yes=True,
        )

        load_plan_mock.assert_called_once()
        align_chunked_mock.assert_called_once()
        merge_mafs_mock.assert_called_once()
        assert result["align_chunks"] == 1
        assert result["align_blocks"] == 500

    def test_chunked_align_verbose_covers_print_paths(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """Lines 986-1025 (verbose branch): stage_start, info, merge info covered."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        sample_id = "ch_verbose"
        outdir = tmp_path / "out_chv"
        outdir.mkdir(parents=True, exist_ok=True)
        db_dir = outdir / "subset_last_db"
        db_dir.mkdir(parents=True, exist_ok=True)
        (db_dir / "chunk_plan.json").write_text('{"chunks": []}', encoding="utf-8")

        fake_maf = tmp_path / "chv1.maf"
        fake_maf.write_text("# maf\n")

        monkeypatch.setattr("fillet.builddb.load_chunk_plan", MagicMock(return_value=[MagicMock()]))
        monkeypatch.setattr("fillet.builddb.align_chunked", MagicMock(return_value=[fake_maf]))
        monkeypatch.setattr("fillet.builddb.merge_chunked_mafs", MagicMock(return_value=42))

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id=sample_id,
            outdir=str(outdir),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=True,
            from_stage="align",
            verbose=True,
            yes=True,
        )


# ---------------------------------------------------------------------------
# from_stage=classify verbose alignment-skip message (line 983)
# ---------------------------------------------------------------------------

class TestFromClassifyVerbose:
    """from_stage=classify with verbose=True covers the alignment-skip info line."""

    def test_verbose_classify_alignment_skip_message(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """Line 983: disp.info('Alignment skipped') printed when verbose=True."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        sample_id = "fs_v"
        outdir = tmp_path / "out_fs_v"
        outdir.mkdir(parents=True, exist_ok=True)
        query = tmp_path / "reads.fasta"
        query.write_text(">r1\nACGT\n")

        maf = outdir / f"{sample_id}.last.maf"
        maf.write_text("# fake maf\n")
        db_dir = outdir / "subset_last_db"
        db_dir.mkdir(parents=True, exist_ok=True)
        (db_dir / f"{sample_id}.suf").write_text("")

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(
            query=str(query),
            sample_id=sample_id,
            outdir=str(outdir),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            from_stage="classify",
            verbose=True,
            yes=True,
        )
        assert result["align_resumed"] == "skipped"


# ---------------------------------------------------------------------------
# Batch pipeline: reuse existing KrakenUniq report (lines 1272, 1293)
# ---------------------------------------------------------------------------

class TestBatchReuseExistingReport:
    """When an existing screening report + query exist, parse_krakenuniq_report is
    called directly (skipping run_screening_phase) and the verbose path is covered."""

    def _nodes(self, tmp_path):
        p = tmp_path / "nodes.dmp"
        p.write_text("1\t|\t1\t|\tno rank\t|\n9999\t|\t1\t|\tspecies\t|\n", encoding="utf-8")
        return str(p)

    def test_reuse_existing_report_skips_screening(self, tmp_path, monkeypatch):
        """Lines 1272/1285-1293: existing report + query → parse_krakenuniq_report called."""
        # Create outdir + screening report + dedup.fasta
        sid = "s_reuse"
        outdir = tmp_path / sid
        outdir.mkdir(parents=True, exist_ok=True)

        screen_dir = outdir / "screening"
        screen_dir.mkdir(parents=True, exist_ok=True)
        report = screen_dir / f"{sid}.krakenuniq.report.txt"
        report.write_text("# fake report\n")

        # auto_query path (from s.get("query"))
        query_file = tmp_path / "reads.fasta"
        query_file.write_text(">r1\nACGT\n")

        sample = {
            "sample_id": sid,
            "outdir": str(outdir),
            "group_id": "g1",
            "query": str(query_file),
        }

        parse_mock = MagicMock(return_value={"9999"})
        screen_mock = MagicMock()
        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.krakenutils.parse_krakenuniq_report", parse_mock)
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", screen_mock)
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[sample],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=self._nodes(tmp_path),
            blast_db_dir="/fake/blast",
            verbose=False,
        )

        parse_mock.assert_called_once()
        screen_mock.assert_not_called()

    def test_reuse_existing_report_verbose_print(self, tmp_path, monkeypatch, capsys):
        """Line 1272: verbose=True prints 'reusing existing screening report' message."""
        sid = "s_reuse_v"
        outdir = tmp_path / sid
        outdir.mkdir(parents=True, exist_ok=True)
        screen_dir = outdir / "screening"
        screen_dir.mkdir(parents=True, exist_ok=True)
        (screen_dir / f"{sid}.krakenuniq.report.txt").write_text("# fake\n")

        query_file = tmp_path / "reads2.fasta"
        query_file.write_text(">r1\nACGT\n")

        sample = {
            "sample_id": sid,
            "outdir": str(outdir),
            "group_id": "g1",
            "query": str(query_file),
        }

        monkeypatch.setattr("fillet.krakenutils.parse_krakenuniq_report",
                            MagicMock(return_value={"9999"}))
        monkeypatch.setattr("fillet.metagenome.run_screening_phase", MagicMock())
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline",
                            MagicMock(return_value={}))
        # See TestBatchMetagenomeLiveDisplayWiring: verbose=True constructs a
        # real LiveBatchDisplay (opens /dev/tty) unless mocked.
        monkeypatch.setattr("fillet.metagenome.LiveBatchDisplay", MagicMock(return_value=MagicMock()))

        from fillet.metagenome import run_batch_metagenome_pipeline
        run_batch_metagenome_pipeline(
            samples=[sample],
            shared_db_outdir=str(tmp_path / "shared_dbs"),
            nodes_path=self._nodes(tmp_path),
            blast_db_dir="/fake/blast",
            verbose=True,
        )

        captured = capsys.readouterr()
        assert "reusing existing screening report" in captured.out


# ---------------------------------------------------------------------------
# memory_preflight_prompt called from within the pipeline (lines 906-928)
# ---------------------------------------------------------------------------

class TestMemoryPreflightInPipeline:
    """Cover lines 906-928: monolithic (non-chunked) DB path with max_seqs_per_taxon=None.

    The extract mock must create the FASTA so fasta_path.exists() is True.
    memory_preflight_prompt is patched to return -1 (fine, no action).
    """

    def _make_extract_side_effect(self, sample_id, outdir):
        """Return a side_effect that creates the expected combined.fa."""
        def _create(*, taxids, blast_db_dir, output_fasta, verbose=False,
                    max_seqs_per_taxon=None, **kwargs):
            Path(output_fasta).parent.mkdir(parents=True, exist_ok=True)
            Path(output_fasta).write_text(">seq1\nACGT\n", encoding="utf-8")
            return 1, {}
        return _create

    def test_preflight_returns_fine(self, tmp_path, fasta_query, nodes_file, monkeypatch):
        """Lines 906-918: memory_preflight_prompt returns -1 → no cap applied."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        sample_id = "mpp_fine"
        outdir = tmp_path / "out_mpp_fine"

        mocks["extract_blast"].side_effect = self._make_extract_side_effect(
            sample_id, outdir
        )
        monkeypatch.setattr(
            "fillet.builddb.available_memory_gb", MagicMock(return_value=500.0)
        )
        # suggest_max_seqs_per_taxon auto-sets _eff_max_seqs at line 737-740;
        # return None to keep _eff_max_seqs=None so line 905 condition is entered.
        monkeypatch.setattr(
            "fillet.builddb.suggest_max_seqs_per_taxon", MagicMock(return_value=None)
        )
        monkeypatch.setattr(
            "fillet.builddb.memory_preflight_prompt", MagicMock(return_value=-1)
        )

        from fillet.metagenome import run_metagenome_pipeline
        result = run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id=sample_id,
            outdir=str(outdir),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=None,
            chunked_db=False,
            verbose=False,
            yes=True,
        )
        assert result is not None

    def test_preflight_applies_cap(self, tmp_path, fasta_query, nodes_file, monkeypatch):
        """Lines 920-931: preflight returns a cap → _downsample_fasta_by_taxon called."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        sample_id = "mpp_cap"
        outdir = tmp_path / "out_mpp_cap"

        mocks["extract_blast"].side_effect = self._make_extract_side_effect(
            sample_id, outdir
        )
        monkeypatch.setattr(
            "fillet.builddb.available_memory_gb", MagicMock(return_value=10.0)
        )
        # Keep _eff_max_seqs=None so line 905 condition is entered.
        monkeypatch.setattr(
            "fillet.builddb.suggest_max_seqs_per_taxon", MagicMock(return_value=None)
        )
        # Returns an integer cap → triggers _downsample_fasta_by_taxon
        monkeypatch.setattr(
            "fillet.builddb.memory_preflight_prompt", MagicMock(return_value=200)
        )
        downsample_mock = MagicMock(return_value=50)
        monkeypatch.setattr("fillet.builddb._downsample_fasta_by_taxon", downsample_mock)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id=sample_id,
            outdir=str(outdir),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=None,
            chunked_db=False,
            verbose=False,
            yes=True,
        )
        downsample_mock.assert_called_once()

    def test_preflight_aborts_on_zero(self, tmp_path, fasta_query, nodes_file, monkeypatch):
        """Line 919: preflight returns 0 → RuntimeError('Aborted') raised."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        sample_id = "mpp_abort"
        outdir = tmp_path / "out_mpp_abort"
        mocks["extract_blast"].side_effect = self._make_extract_side_effect(sample_id, outdir)
        monkeypatch.setattr("fillet.builddb.available_memory_gb", MagicMock(return_value=10.0))
        monkeypatch.setattr("fillet.builddb.suggest_max_seqs_per_taxon", MagicMock(return_value=None))
        monkeypatch.setattr("fillet.builddb.memory_preflight_prompt", MagicMock(return_value=0))

        from fillet.metagenome import run_metagenome_pipeline
        with pytest.raises(RuntimeError, match="Aborted"):
            run_metagenome_pipeline(
                query=str(fasta_query),
                sample_id=sample_id,
                outdir=str(outdir),
                nodes_path=str(nodes_file),
                blast_db_dir="/fake/blast_db",
                kraken_db="/fake/kraken_db",
                last_train_file="/fake/train.model",
                max_seqs_per_taxon=None,
                chunked_db=False,
                verbose=False,
                yes=True,
            )

    def test_preflight_applies_cap_verbose(self, tmp_path, fasta_query, nodes_file, monkeypatch):
        """Line 928: verbose=True after cap applied → disp.info printed."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        sample_id = "mpp_cap_v"
        outdir = tmp_path / "out_mpp_cap_v"
        mocks["extract_blast"].side_effect = self._make_extract_side_effect(sample_id, outdir)
        monkeypatch.setattr("fillet.builddb.available_memory_gb", MagicMock(return_value=10.0))
        monkeypatch.setattr("fillet.builddb.suggest_max_seqs_per_taxon", MagicMock(return_value=None))
        monkeypatch.setattr("fillet.builddb.memory_preflight_prompt", MagicMock(return_value=200))
        # Must create out_path so fasta_path.stat() at line 929 succeeds
        def _fake_downsample(tmp_in, out_path, cap, **kwargs):
            Path(out_path).write_text(">seq_capped\nACGT\n", encoding="utf-8")
            return 1
        monkeypatch.setattr("fillet.builddb._downsample_fasta_by_taxon", _fake_downsample)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id=sample_id,
            outdir=str(outdir),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=None,
            chunked_db=False,
            verbose=True,
            yes=True,
        )


class TestRunMetagenomePipelineCallsHealthcheckPreflight:
    """run_metagenome_pipeline's own Stage 2 DB-build path (used standalone,
    and internally by run_batch_metagenome_pipeline's group-DB build) must
    run the BLAST DB integrity pre-flight check before committing to
    expensive extraction/lastdb-build work -- refuses to silently build a
    reference database from a corrupted NT snapshot."""

    def test_healthcheck_called_when_building_db(self, tmp_path, pipeline_kwargs, monkeypatch):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        mock_hc = MagicMock(return_value=None)
        monkeypatch.setattr("fillet.builddb.db_healthcheck_preflight", mock_hc)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs)

        mock_hc.assert_called_once()
        call_args, call_kwargs = mock_hc.call_args
        assert call_args[0] == "/fake/blast_db"
        assert call_kwargs.get("skip") is False

    def test_skip_db_healthcheck_flag_forwarded(self, tmp_path, pipeline_kwargs, monkeypatch):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        mock_hc = MagicMock(return_value=None)
        monkeypatch.setattr("fillet.builddb.db_healthcheck_preflight", mock_hc)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**{**pipeline_kwargs, "skip_db_healthcheck": True})

        mock_hc.assert_called_once()
        _, call_kwargs = mock_hc.call_args
        assert call_kwargs.get("skip") is True

    def test_healthcheck_failure_aborts_before_extraction(self, tmp_path, pipeline_kwargs, monkeypatch):
        from fillet.builddb import BlastDbIntegrityError

        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        monkeypatch.setattr(
            "fillet.builddb.db_healthcheck_preflight",
            MagicMock(side_effect=BlastDbIntegrityError("simulated corruption")),
        )

        from fillet.metagenome import run_metagenome_pipeline
        with pytest.raises(BlastDbIntegrityError):
            run_metagenome_pipeline(**pipeline_kwargs)

        mocks["extract_blast"].assert_not_called()
        mocks["build_last"].assert_not_called()

    def test_not_called_when_last_db_already_exists(self, tmp_path, pipeline_kwargs, monkeypatch):
        """skip_build_if_exists + an already-built LAST DB doesn't fetch
        anything new from blast_db_dir, so it doesn't need to re-verify it."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        mock_hc = MagicMock(return_value=None)
        monkeypatch.setattr("fillet.builddb.db_healthcheck_preflight", mock_hc)

        from fillet.metagenome import _SampleDirs
        dirs = _SampleDirs(Path(pipeline_kwargs["outdir"]), pipeline_kwargs["sample_id"])
        dirs.makedirs()
        dirs.last_db_prefix.parent.mkdir(parents=True, exist_ok=True)
        Path(str(dirs.last_db_prefix) + ".suf").write_bytes(b"fake-lastdb-suffix-array")

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**{**pipeline_kwargs, "skip_build_if_exists": True})

        mock_hc.assert_not_called()


# ---------------------------------------------------------------------------
# Auto-suggest max_seqs_per_taxon verbose print (line 742)
# ---------------------------------------------------------------------------

class TestAutoSuggestVerbose:
    """Cover line 742: suggest_max_seqs_per_taxon returns non-None + verbose=True."""

    def test_auto_suggest_verbose_print(self, tmp_path, fasta_query, nodes_file, monkeypatch):
        """Lines 741-745: auto-cap suggested and verbose=True → disp.info called."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        monkeypatch.setattr("fillet.builddb.available_memory_gb", MagicMock(return_value=200.0))
        # Return non-None cap → triggers verbose print
        monkeypatch.setattr("fillet.builddb.suggest_max_seqs_per_taxon", MagicMock(return_value=500))

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="auto_sug",
            outdir=str(tmp_path / "out_auto_sug"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=None,
            chunked_db=False,
            verbose=True,
            yes=True,
        )


class TestUniquenessIndexPipelineWiring:
    """UQ-D: verify uniqueness_index is threaded through run_metagenome_pipeline → cmd_classify."""

    def test_uniqueness_index_passed_to_classify_args(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """When uniqueness_index is set, classify_args.uniqueness_index receives the path string."""
        from unittest.mock import MagicMock
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        captured = {}

        def _capture_classify(args):
            captured["uniqueness_index"] = getattr(args, "uniqueness_index", None)

        monkeypatch.setattr("fillet.cli.cmd_classify", _capture_classify)

        from fillet.metagenome import run_metagenome_pipeline
        uq_path = "/fake/eukaryota.uniqueness.sqlite3"
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="uq_test",
            outdir=str(tmp_path / "out_uq"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
            uniqueness_index=uq_path,
        )

        assert captured.get("uniqueness_index") == uq_path, (
            f"Expected classify_args.uniqueness_index=={uq_path!r}, got {captured.get('uniqueness_index')!r}"
        )

    def test_uniqueness_index_none_by_default(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """uniqueness_index defaults to None when not supplied."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        captured = {}

        def _capture_classify(args):
            captured["uniqueness_index"] = getattr(args, "uniqueness_index", "MISSING")

        monkeypatch.setattr("fillet.cli.cmd_classify", _capture_classify)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="uq_default",
            outdir=str(tmp_path / "out_uq_def"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )

        assert captured.get("uniqueness_index") is None

    def test_from_classify_discovers_index_via_last_db_prefix(
        self, tmp_path, nodes_file, monkeypatch
    ):
        """2026-07 audit finding: the auto-discovery call at the top of
        run_metagenome_pipeline (before last_db_prefix is resolved to its
        legacy/default fallback) omitted last_db_prefix entirely, even though the
        function's own docstring lists <last_db_prefix>.uniqueness.db as the ONE
        reliable location in batch/shared-DB mode. Harmless for a full default run
        -- the later Stage 2 auto-build/reuse block recomputes the same path from
        last_db_prefix directly and finds it there regardless -- but that later
        block is gated on `_from <= 3` (build-db/align/screen), so a
        --from-stage classify resume (matching this project's own documented
        UniqWeight-classify-REDO workflow against an already-built shared batch
        DB) skips it and depends on auto-discovery alone. This test isolates that
        exact path: no explicit uniqueness_index, from_stage="classify" (so the
        later block never runs), and a real pre-built index sitting at
        <last_db_prefix>.uniqueness.db must still be found."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        captured = {}

        def _capture_classify(args):
            captured["uniqueness_index"] = getattr(args, "uniqueness_index", "MISSING")

        monkeypatch.setattr("fillet.cli.cmd_classify", _capture_classify)

        outdir = tmp_path / "out_uq_discover"
        outdir.mkdir(parents=True, exist_ok=True)
        query = tmp_path / "reads.fasta"
        query.write_text(">r1\nACGT\n")

        shared_db_prefix = tmp_path / "shared_last_db" / "batch_shared"
        shared_db_prefix.parent.mkdir(parents=True, exist_ok=True)
        (shared_db_prefix.parent / f"{shared_db_prefix.name}.suf").write_text("")
        uq_path = shared_db_prefix.parent / f"{shared_db_prefix.name}.uniqueness.db"
        uq_path.write_bytes(b"SQLite format 3\x00" + b"\x00" * 16)

        maf = outdir / "shared_sample.last.maf"
        maf.write_text("# fake maf\n")

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(query),
            sample_id="shared_sample",
            outdir=str(outdir),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            last_db_prefix=str(shared_db_prefix),
            from_stage="classify",
            maf_path=str(maf),
            chunked_db=False,
            verbose=False,
            yes=True,
        )

        assert captured.get("uniqueness_index") == str(uq_path), (
            f"expected the pre-built index at {uq_path} to be auto-discovered via "
            f"last_db_prefix, got {captured.get('uniqueness_index')!r}"
        )


class TestMiniDbAndThreadsPipelineWiring:
    """2026-07 audit finding: classify_args used to set no_mini_db=not use_mini_db,
    but cmd_classify's deconvolution call reads getattr(args, 'mini_db', False) --
    a different attribute never set on the namespace -- so --mini-db was silently
    inert for `fillet metagenome`/`batch-metagenome`/`batch`. classify_args also
    never set `threads` at all, so deconvolution's mini-DB builds always used the
    hardcoded default of 8 threads regardless of the pipeline's own --threads."""

    def test_mini_db_true_forwarded_as_mini_db_attr(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        captured = {}

        def _capture_classify(args):
            captured["mini_db"] = getattr(args, "mini_db", "MISSING")

        monkeypatch.setattr("fillet.cli.cmd_classify", _capture_classify)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="minidb_test",
            outdir=str(tmp_path / "out_minidb"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
            use_mini_db=True,
        )

        assert captured.get("mini_db") is True, (
            f"Expected classify_args.mini_db is True when use_mini_db=True, "
            f"got {captured.get('mini_db')!r}"
        )

    def test_mini_db_false_by_default(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        captured = {}

        def _capture_classify(args):
            captured["mini_db"] = getattr(args, "mini_db", "MISSING")

        monkeypatch.setattr("fillet.cli.cmd_classify", _capture_classify)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="minidb_default",
            outdir=str(tmp_path / "out_minidb_def"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
        )

        assert captured.get("mini_db") is False

    def test_threads_forwarded_to_classify_args(
        self, tmp_path, fasta_query, nodes_file, monkeypatch
    ):
        """The pipeline's own --threads must reach deconvolution's mini-DB builds,
        not silently fall back to cmd_classify's hardcoded default of 8."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        captured = {}

        def _capture_classify(args):
            captured["threads"] = getattr(args, "threads", "MISSING")

        monkeypatch.setattr("fillet.cli.cmd_classify", _capture_classify)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="threads_test",
            outdir=str(tmp_path / "out_threads"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db",
            kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model",
            max_seqs_per_taxon=100,
            chunked_db=False,
            verbose=False,
            yes=True,
            threads=64,
        )

        assert captured.get("threads") == 64, (
            f"Expected classify_args.threads==64, got {captured.get('threads')!r}"
        )


class TestAutoUniqWeightIndex:
    """UniqWeight index auto-build from subset FASTA during build-db stage."""

    def test_auto_build_non_chunked(self, tmp_path, fasta_query, nodes_file, monkeypatch):
        """When combined.fa exists after non-chunked DB build, uniqueness.db is created
        and passed as uniqueness_index to classify."""
        from unittest.mock import MagicMock
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        # Make extract_blast actually write a tiny FASTA so auto-build triggers
        outdir = tmp_path / "out_uq_auto"

        def _write_fasta(*args, output_fasta, **kwargs):
            output_fasta = Path(output_fasta)
            output_fasta.parent.mkdir(parents=True, exist_ok=True)
            # Sequence must be ≥ default min_ref_length=300 bp to survive curation
            output_fasta.write_text(">NC_000001|taxid:9606 Homo\n" + "ACGT" * 100 + "\n")
            return 1, {}

        monkeypatch.setattr("fillet.metagenome.extract_sequences_tier_sorted", _write_fasta)
        monkeypatch.setattr("fillet.builddb.build_taxon_kingdom_map_from_nodes", lambda *a, **k: {})
        monkeypatch.setattr("fillet.builddb.filter_reference_sequences", lambda *a, **k: {
            "n_in": 1, "n_out": 1, "n_removed_adapter": 0, "n_removed_complexity": 0,
            "n_removed_n": 0, "n_removed_length": 0,
        })

        captured = {}

        def _cap_classify(args):
            captured["uq"] = getattr(args, "uniqueness_index", None)

        monkeypatch.setattr("fillet.cli.cmd_classify", _cap_classify)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="uq_auto",
            outdir=str(outdir),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast",
            kraken_db="/fake/kraken",
            last_train_file="/fake/train.model",
            chunked_db=False,
            verbose=False,
            yes=True,
        )

        # uniqueness_index should point to the auto-built .uniqueness.db
        assert captured.get("uq") is not None
        uq_path = Path(captured["uq"])
        assert uq_path.exists()
        assert uq_path.suffix == ".db"
        assert "uniqueness" in uq_path.name

    def test_auto_build_skipped_when_no_fasta(self, tmp_path, fasta_query, nodes_file, monkeypatch):
        """When combined.fa was not created (mocked extract returns nothing), no auto-build occurs."""
        from unittest.mock import MagicMock
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        captured = {}

        def _cap_classify(args):
            captured["uq"] = getattr(args, "uniqueness_index", None)

        monkeypatch.setattr("fillet.cli.cmd_classify", _cap_classify)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="uq_no_fa",
            outdir=str(tmp_path / "out_no_fa"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast",
            kraken_db="/fake/kraken",
            last_train_file="/fake/train.model",
            chunked_db=False,
            verbose=False,
            yes=True,
        )

        # Mock did not create the FASTA → no auto-build → None
        assert captured.get("uq") is None

    def test_explicit_index_not_overwritten(self, tmp_path, fasta_query, nodes_file, monkeypatch):
        """A caller-supplied uniqueness_index is never replaced by auto-build."""
        from unittest.mock import MagicMock
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        supplied_path = "/explicit/my_index.db"
        captured = {}

        def _cap_classify(args):
            captured["uq"] = getattr(args, "uniqueness_index", None)

        monkeypatch.setattr("fillet.cli.cmd_classify", _cap_classify)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(
            query=str(fasta_query),
            sample_id="uq_explicit",
            outdir=str(tmp_path / "out_explicit"),
            nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast",
            kraken_db="/fake/kraken",
            last_train_file="/fake/train.model",
            chunked_db=False,
            verbose=False,
            yes=True,
            uniqueness_index=supplied_path,
        )

        assert captured.get("uq") == supplied_path


class TestAutoDiscoverBarcodeIndex:
    """Regression tests for the barcode index discovery bug (2026-07-02): the
    index is written by build_barcode_index() alongside the LAST DB prefix
    (e.g. shared_last_db/batch_shared.barcode_index.tsv), not in blast_db_dir —
    so discovery must search near last_db_prefix, not just blast_db_dir."""

    def test_found_next_to_last_db_prefix(self, tmp_path):
        from fillet.metagenome import _auto_discover_barcode_index

        db_dir = tmp_path / "shared_last_db"
        db_dir.mkdir()
        last_db_prefix = db_dir / "batch_shared"
        bc_tsv = db_dir / "batch_shared.barcode_index.tsv"
        bc_tsv.write_text("accession\tis_barcode\tlocus_type\tlength\n")

        found = _auto_discover_barcode_index(blast_db_dir="/some/unrelated/nt/dir", last_db_prefix=last_db_prefix)
        assert found == bc_tsv

    def test_not_found_when_only_in_unrelated_blast_db_dir(self, tmp_path):
        """Before the fix, this is the scenario that silently failed: the index
        exists next to the LAST DB but discovery only checked blast_db_dir."""
        from fillet.metagenome import _auto_discover_barcode_index

        blast_db_dir = tmp_path / "nt"
        blast_db_dir.mkdir()
        last_db_prefix = tmp_path / "shared_last_db" / "batch_shared"  # parent dir doesn't even exist

        found = _auto_discover_barcode_index(blast_db_dir=str(blast_db_dir), last_db_prefix=last_db_prefix)
        assert found is None

    def test_backward_compat_blast_db_dir_still_searched(self, tmp_path):
        """Standalone (non-batch) mode has no last_db_prefix-adjacent index; the
        original blast_db_dir search must keep working."""
        from fillet.metagenome import _auto_discover_barcode_index

        blast_db_dir = tmp_path / "nt"
        blast_db_dir.mkdir()
        bc_tsv = blast_db_dir / "legacy.barcode_index.tsv"
        bc_tsv.write_text("accession\tis_barcode\tlocus_type\tlength\n")

        found = _auto_discover_barcode_index(blast_db_dir=str(blast_db_dir), last_db_prefix=None)
        assert found == bc_tsv

    def test_last_db_prefix_takes_priority_over_blast_db_dir(self, tmp_path):
        from fillet.metagenome import _auto_discover_barcode_index

        blast_db_dir = tmp_path / "nt"
        blast_db_dir.mkdir()
        (blast_db_dir / "stale.barcode_index.tsv").write_text("accession\tis_barcode\tlocus_type\tlength\n")

        db_dir = tmp_path / "shared_last_db"
        db_dir.mkdir()
        last_db_prefix = db_dir / "batch_shared"
        fresh_tsv = db_dir / "batch_shared.barcode_index.tsv"
        fresh_tsv.write_text("accession\tis_barcode\tlocus_type\tlength\n")

        found = _auto_discover_barcode_index(blast_db_dir=str(blast_db_dir), last_db_prefix=last_db_prefix)
        assert found == fresh_tsv

    def test_returns_none_when_neither_given(self):
        from fillet.metagenome import _auto_discover_barcode_index

        assert _auto_discover_barcode_index() is None


class TestAutoDiscoverUniqWeightIndex:
    """Phase 9: the UniqWeight index is written at <last_db_prefix>.uniqueness.db by
    the batch/pipeline build. blast_db_dir is often None in batch runs, so discovery
    must find it near last_db_prefix — otherwise UniqWeight silently never engages."""

    @staticmethod
    def _fake_sqlite(path):
        # discovery only magic-byte-checks the first 6 bytes (b"SQLite").
        path.write_bytes(b"SQLite format 3\x00" + b"\x00" * 32)

    def test_found_next_to_last_db_prefix(self, tmp_path):
        from fillet.metagenome import _auto_discover_uniweight_index
        db_dir = tmp_path / "shared_last_db"
        db_dir.mkdir()
        last_db_prefix = db_dir / "batch_shared"
        uq = db_dir / "batch_shared.uniqueness.db"
        self._fake_sqlite(uq)
        found = _auto_discover_uniweight_index(blast_db_dir=None, last_db_prefix=last_db_prefix)
        assert found == uq

    def test_rejects_non_sqlite_at_last_db_prefix(self, tmp_path):
        """A gzip/TSV masquerading as the index (the Phase 6/7 wrong-file bug) must
        be rejected by the magic-byte check, not returned."""
        from fillet.metagenome import _auto_discover_uniweight_index
        db_dir = tmp_path / "shared_last_db"
        db_dir.mkdir()
        last_db_prefix = db_dir / "batch_shared"
        (db_dir / "batch_shared.uniqueness.db").write_bytes(b"\x1f\x8b" + b"\x00" * 32)  # gzip magic
        found = _auto_discover_uniweight_index(blast_db_dir=None, last_db_prefix=last_db_prefix)
        assert found is None

    def test_backward_compat_blast_db_dir_still_searched(self, tmp_path):
        from fillet.metagenome import _auto_discover_uniweight_index
        blast_db_dir = tmp_path / "nt"
        blast_db_dir.mkdir()
        uq = blast_db_dir / "legacy.uniqueness.db"
        self._fake_sqlite(uq)
        found = _auto_discover_uniweight_index(blast_db_dir=str(blast_db_dir), last_db_prefix=None)
        assert found == uq

    def test_returns_none_when_neither_given(self):
        from fillet.metagenome import _auto_discover_uniweight_index
        assert _auto_discover_uniweight_index() is None


class TestAlignClassifyConfigAndAdapter:
    """Pipeline/TUI unification Phase D.1: AlignClassifyConfig + run_sample_
    align_classify() collapse the ~55-60-kwarg run_metagenome_pipeline(...)
    call that used to be independently duplicated at every per-sample
    align+classify call site (run_pipeline's Phase 3 loop and legacy
    per-library loop in batch.py; run_batch_metagenome_pipeline's group-DB-
    build and Phase 3 _run_one in this file) into one shared config object
    + one thin adapter -- that triplication was a real drift risk (the same
    class of bug as this project's em_coherence_lift/lca_too_broad cross-
    file categorization mismatch), not just verbose."""

    def test_config_and_adapter_signatures_are_disjoint_and_valid(self):
        """Every AlignClassifyConfig field and every run_sample_align_
        classify explicit parameter must be a real run_metagenome_pipeline
        parameter name, with zero overlap between the two (a param can't be
        both a shared-config field AND an explicit adapter arg -- that would
        make **kwargs collide with a duplicate-keyword TypeError)."""
        import dataclasses
        import inspect
        from fillet.metagenome import (
            AlignClassifyConfig, run_sample_align_classify, run_metagenome_pipeline,
        )

        cfg_fields = {f.name for f in dataclasses.fields(AlignClassifyConfig)}
        adapter_sig = inspect.signature(run_sample_align_classify)
        adapter_explicit = {n for n in adapter_sig.parameters if n not in ("sample", "cfg")}
        rmp_params = set(inspect.signature(run_metagenome_pipeline).parameters.keys())

        assert cfg_fields & adapter_explicit == set(), (
            f"AlignClassifyConfig fields and adapter explicit params must be disjoint, "
            f"found overlap: {cfg_fields & adapter_explicit}"
        )
        not_real = (cfg_fields | adapter_explicit) - rmp_params
        assert not_real == set(), (
            f"AlignClassifyConfig/adapter reference param(s) that don't exist on "
            f"run_metagenome_pipeline: {not_real}"
        )

    def test_adapter_forwards_every_config_field_unmodified(self):
        from unittest.mock import patch
        import fillet.metagenome as mm
        from fillet.metagenome import AlignClassifyConfig, run_sample_align_classify

        captured = {}

        def fake(**kwargs):
            captured.update(kwargs)
            return {"ok": True}

        cfg = AlignClassifyConfig(nodes_path="n.dmp", evalue="1e-99", chunked_db=False)
        with patch.object(mm, "run_metagenome_pipeline", fake):
            result = run_sample_align_classify(
                {"library_id": "L1"}, cfg,
                query="q.fasta", sample_id="L1", outdir="/tmp/out",
                last_db_prefix="/tmp/db", threads=4,
            )
        assert result == {"ok": True}
        assert captured["nodes_path"] == "n.dmp"
        assert captured["evalue"] == "1e-99"
        assert captured["chunked_db"] is False
        # Every config field must reach run_metagenome_pipeline, not just a
        # cherry-picked subset -- this is the actual point of the adapter.
        import dataclasses
        for f in dataclasses.fields(cfg):
            assert f.name in captured, f"config field {f.name!r} never reached run_metagenome_pipeline"

    def test_adapter_forwards_explicit_per_call_args(self):
        from unittest.mock import patch
        import fillet.metagenome as mm
        from fillet.metagenome import AlignClassifyConfig, run_sample_align_classify

        captured = {}

        def fake(**kwargs):
            captured.update(kwargs)
            return {"ok": True}

        cfg = AlignClassifyConfig()
        with patch.object(mm, "run_metagenome_pipeline", fake):
            run_sample_align_classify(
                {"library_id": "L1"}, cfg,
                query="q.fasta", sample_id="L1", outdir="/tmp/out",
                last_db_prefix="/tmp/db", threads=4,
                from_stage="align", maf_path="/tmp/x.maf", taxid_file="/tmp/t.txt",
                lca_overrides={"min_composite_authenticity": 0.2},
                fossil_taxa_override=["9606"], fos_evidence_texts_override=["evidence"],
            )
        assert captured["from_stage"] == "align"
        assert captured["maf_path"] == "/tmp/x.maf"
        assert captured["taxid_file"] == "/tmp/t.txt"
        assert captured["lca_overrides"] == {"min_composite_authenticity": 0.2}
        assert captured["fossil_taxa_override"] == ["9606"]
        assert captured["fos_evidence_texts_override"] == ["evidence"]

    def test_config_is_frozen(self):
        from fillet.metagenome import AlignClassifyConfig
        import dataclasses

        cfg = AlignClassifyConfig(nodes_path="n.dmp")
        with pytest.raises(dataclasses.FrozenInstanceError):
            cfg.nodes_path = "other.dmp"

    def test_dataclasses_replace_overrides_a_single_field(self):
        """batch.py's Phase 3 uses dataclasses.replace(align_classify_cfg,
        kraken_db=None) to get a 'screening already done' variant of the
        shared config without duplicating all other fields -- confirm this
        actually produces an independent, correctly-overridden copy."""
        from fillet.metagenome import AlignClassifyConfig
        import dataclasses

        cfg = AlignClassifyConfig(nodes_path="n.dmp", kraken_db="/data/krakendb")
        cfg2 = dataclasses.replace(cfg, kraken_db=None)
        assert cfg2.kraken_db is None
        assert cfg2.nodes_path == "n.dmp"
        assert cfg.kraken_db == "/data/krakendb"  # original untouched

    def test_adapter_reads_udg_treatment_from_sample_dict(self):
        """UDG-treatment feature (feature_udg_treatment_plan_2026-09-17.md):
        `sample` is the adapter's first positional arg specifically so callers
        can add a new per-sample override key without touching any of the
        adapter's 3 call sites (see its docstring). udg_treatment is the first
        such key -- pulled straight off the batch-metadata sample dict here
        and forwarded to run_metagenome_pipeline()'s own udg_treatment param."""
        from unittest.mock import patch
        import fillet.metagenome as mm
        from fillet.metagenome import AlignClassifyConfig, run_sample_align_classify

        captured = {}

        def fake(**kwargs):
            captured.update(kwargs)
            return {"ok": True}

        cfg = AlignClassifyConfig()
        with patch.object(mm, "run_metagenome_pipeline", fake):
            run_sample_align_classify(
                {"library_id": "L1", "udg_treatment": "full"}, cfg,
                query="q.fasta", sample_id="L1", outdir="/tmp/out",
                last_db_prefix="/tmp/db", threads=4,
            )
        assert captured["udg_treatment"] == "full"

    def test_adapter_defaults_udg_treatment_to_none_when_key_absent(self):
        """Critical backward-compat case: a sample dict from a batch_metadata.tsv
        with no udg_treatment column at all (or any hand-built sample dict
        predating this feature) must still resolve to "none" -- byte-for-byte
        the same value run_metagenome_pipeline()'s own default already produces,
        so nothing changes for any existing caller/dataset."""
        from unittest.mock import patch
        import fillet.metagenome as mm
        from fillet.metagenome import AlignClassifyConfig, run_sample_align_classify

        captured = {}

        def fake(**kwargs):
            captured.update(kwargs)
            return {"ok": True}

        cfg = AlignClassifyConfig()
        with patch.object(mm, "run_metagenome_pipeline", fake):
            run_sample_align_classify(
                {"library_id": "L1"}, cfg,  # no "udg_treatment" key at all
                query="q.fasta", sample_id="L1", outdir="/tmp/out",
                last_db_prefix="/tmp/db", threads=4,
            )
        assert captured["udg_treatment"] == "none"

    def test_adapter_reads_skip_flags_from_sample_dict(self):
        """Dataset-onramps feature (feature_dataset_onramps_plan_2026-09-17.md):
        skip_adapter_trim/skip_merge/skip_dedup are read straight off the
        batch-metadata sample dict the same way udg_treatment is (see above),
        `or False` normalizing load_batch_metadata()'s tri-state None/True/
        False to the plain bool run_metagenome_pipeline() expects."""
        from unittest.mock import patch
        import fillet.metagenome as mm
        from fillet.metagenome import AlignClassifyConfig, run_sample_align_classify

        captured = {}

        def fake(**kwargs):
            captured.update(kwargs)
            return {"ok": True}

        cfg = AlignClassifyConfig()
        with patch.object(mm, "run_metagenome_pipeline", fake):
            run_sample_align_classify(
                {
                    "library_id": "L1",
                    "skip_adapter_trim": True,
                    "skip_merge": True,
                    "skip_dedup": True,
                }, cfg,
                query="q.fasta", sample_id="L1", outdir="/tmp/out",
                last_db_prefix="/tmp/db", threads=4,
            )
        assert captured["skip_adapter_trim"] is True
        assert captured["skip_merge"] is True
        assert captured["skip_dedup"] is True

    def test_adapter_defaults_skip_flags_to_false_when_key_absent(self):
        """Critical backward-compat case: a sample dict with no skip_* columns
        at all (every pre-existing batch_metadata.tsv/hand-built sample dict)
        must resolve to plain False -- byte-for-byte the same value
        run_metagenome_pipeline()'s own default already produces."""
        from unittest.mock import patch
        import fillet.metagenome as mm
        from fillet.metagenome import AlignClassifyConfig, run_sample_align_classify

        captured = {}

        def fake(**kwargs):
            captured.update(kwargs)
            return {"ok": True}

        cfg = AlignClassifyConfig()
        with patch.object(mm, "run_metagenome_pipeline", fake):
            run_sample_align_classify(
                {"library_id": "L1"}, cfg,  # no skip_* keys at all
                query="q.fasta", sample_id="L1", outdir="/tmp/out",
                last_db_prefix="/tmp/db", threads=4,
            )
        assert captured["skip_adapter_trim"] is False
        assert captured["skip_merge"] is False
        assert captured["skip_dedup"] is False

    def test_adapter_normalizes_tristate_none_to_false(self):
        """load_batch_metadata() returns skip_* as tri-state None (blank cell,
        column present) -- must normalize to False too, not leak None through
        to run_metagenome_pipeline()/preprocess_reads() as a truthy-looking
        non-bool value."""
        from unittest.mock import patch
        import fillet.metagenome as mm
        from fillet.metagenome import AlignClassifyConfig, run_sample_align_classify

        captured = {}

        def fake(**kwargs):
            captured.update(kwargs)
            return {"ok": True}

        cfg = AlignClassifyConfig()
        with patch.object(mm, "run_metagenome_pipeline", fake):
            run_sample_align_classify(
                {
                    "library_id": "L1",
                    "skip_adapter_trim": None,
                    "skip_merge": None,
                    "skip_dedup": None,
                }, cfg,
                query="q.fasta", sample_id="L1", outdir="/tmp/out",
                last_db_prefix="/tmp/db", threads=4,
            )
        assert captured["skip_adapter_trim"] is False
        assert captured["skip_merge"] is False
        assert captured["skip_dedup"] is False


class TestUdgTreatmentPipelineWiring:
    """UDG-treatment feature: run_metagenome_pipeline's udg_treatment param
    must reach cmd_classify via classify_args.__udg_treatment_override__ --
    same dunder-override convention already used for fossil_taxa_override
    (see run_metagenome_pipeline's own comment there)."""

    def test_udg_treatment_passed_to_classify_args(
        self, tmp_path, pipeline_kwargs, monkeypatch,
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**{**pipeline_kwargs, "udg_treatment": "full"})

        classify_args = mocks["classify"].call_args[0][0]
        assert getattr(classify_args, "__udg_treatment_override__", None) == "full"

    def test_udg_treatment_defaults_to_none(
        self, tmp_path, pipeline_kwargs, monkeypatch,
    ):
        """Backward compat: a caller that never passes udg_treatment at all
        (every pre-existing call site, before this feature existed) must still
        produce the exact same "none" override -- a scoring no-op end to end."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs)  # no udg_treatment kwarg

        classify_args = mocks["classify"].call_args[0][0]
        assert getattr(classify_args, "__udg_treatment_override__", None) == "none"


class TestDatasetOnrampsSkipFlagsPipelineWiring:
    """Dataset-onramps feature (feature_dataset_onramps_plan_2026-09-17.md):
    run_metagenome_pipeline's skip_adapter_trim/skip_merge/skip_dedup params
    must reach preprocess_reads() -- the actual Stage 0 call -- when a
    fastq_r1 input (not a directly-supplied query) triggers do_preprocess."""

    def _fastq_pipeline_kwargs(self, pipeline_kwargs, tmp_path):
        kwargs = dict(pipeline_kwargs)
        kwargs["query"] = None
        kwargs["fastq_r1"] = str(tmp_path / "r1.fastq.gz")
        return kwargs

    def test_skip_flags_reach_preprocess_reads(
        self, tmp_path, pipeline_kwargs, monkeypatch,
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**{
            **self._fastq_pipeline_kwargs(pipeline_kwargs, tmp_path),
            "skip_adapter_trim": True,
            "skip_merge": True,
            "skip_dedup": True,
        })

        call_kwargs = mocks["preprocess_reads"].call_args.kwargs
        assert call_kwargs["skip_adapter_trim"] is True
        assert call_kwargs["skip_merge"] is True
        assert call_kwargs["skip_dedup"] is True

    def test_skip_flags_default_false_backward_compat(
        self, tmp_path, pipeline_kwargs, monkeypatch,
    ):
        """Backward compat: a caller that never passes any skip_* kwarg at
        all (every pre-existing call site, before this feature existed) must
        still produce the exact same preprocess_reads() call as before --
        all 3 flags False, a scoring/behavior no-op end to end."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**self._fastq_pipeline_kwargs(pipeline_kwargs, tmp_path))

        call_kwargs = mocks["preprocess_reads"].call_args.kwargs
        assert call_kwargs["skip_adapter_trim"] is False
        assert call_kwargs["skip_merge"] is False
        assert call_kwargs["skip_dedup"] is False


class TestPhase3NowRespectsAdapterCheckFlag:
    """Independent verification of Phase D.1's adapter extraction (commit
    3f2f58c) found a real, previously-unacknowledged behavior change: the OLD
    run_pipeline Phase 3 (shared-DB) run_metagenome_pipeline(...) call never
    passed adapter_check at all, so it always ran with the function's
    hardcoded default (True) regardless of --no-adapter-check -- silently
    re-running the Hamming-1 adapter-remnant check a SECOND time on a FASTA
    Phase 1 had already checked (see the "apply the same adapter remnant
    check... for FASTQ inputs" comment at this exact call site -- its intent
    was always to mirror the flag, not hardcode True). Since AlignClassify
    Config now unconditionally includes adapter_check=adapter_check, Phase 3
    correctly skips this redundant pass when the user says --no-adapter-check.
    This is a genuine fix, not a regression -- confirmed here with a direct
    test, not left as an undocumented side effect."""

    def test_adapter_check_true_runs_the_check_on_a_directly_supplied_query(
        self, tmp_path, pipeline_kwargs, monkeypatch,
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        fake_filter = MagicMock(return_value=(1, 0))
        monkeypatch.setattr("fillet.preprocessing.filter_adapters_fasta", fake_filter)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**{**pipeline_kwargs, "adapter_check": True})

        assert fake_filter.call_count == 1, (
            "adapter_check=True must run the adapter-remnant check on a "
            "directly-supplied query FASTA"
        )

    def test_adapter_check_false_skips_the_check_on_a_directly_supplied_query(
        self, tmp_path, pipeline_kwargs, monkeypatch,
    ):
        """The specific behavior Phase 3 silently ignored before this
        refactor: --no-adapter-check (adapter_check=False) must skip this
        redundant re-check entirely when query is supplied directly (the
        exact shape of run_pipeline's Phase 3 call)."""
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)
        fake_filter = MagicMock(return_value=(1, 0))
        monkeypatch.setattr("fillet.preprocessing.filter_adapters_fasta", fake_filter)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**{**pipeline_kwargs, "adapter_check": False})

        assert fake_filter.call_count == 0, (
            "adapter_check=False must skip the adapter-remnant check entirely "
            "-- this was silently ignored for run_pipeline's Phase 3 before "
            "the AlignClassifyConfig refactor made adapter_check reach it at all"
        )


class TestAnalysesOutdirRouting:
    """run_metagenome_pipeline must point cmd_classify at Analyses/<sample>/
    (via classify_args.analyses_outdir) instead of leaving damage plots/
    supplementary report/sim+deconv TSVs flat in the bare outdir -- see
    cli.py's cmd_classify handling of the same attribute."""

    def test_classify_args_gets_per_sample_analyses_outdir(
        self, tmp_path, pipeline_kwargs, monkeypatch,
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs)

        classify_args = mocks["classify"].call_args[0][0]
        expected = Path(pipeline_kwargs["outdir"]) / "Analyses" / pipeline_kwargs["sample_id"]
        assert Path(classify_args.analyses_outdir) == expected

    def test_analyses_outdir_is_created_up_front(
        self, tmp_path, pipeline_kwargs, monkeypatch,
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        run_metagenome_pipeline(**pipeline_kwargs)

        expected = Path(pipeline_kwargs["outdir"]) / "Analyses" / pipeline_kwargs["sample_id"]
        assert expected.is_dir()

    def test_two_samples_get_distinct_analyses_subdirs(
        self, tmp_path, fasta_query, nodes_file, monkeypatch,
    ):
        mocks = _make_mocks(tmp_path)
        _apply_mocks(monkeypatch, mocks)

        from fillet.metagenome import run_metagenome_pipeline
        outdir = tmp_path / "shared_out"
        common = dict(
            query=str(fasta_query), outdir=str(outdir), nodes_path=str(nodes_file),
            blast_db_dir="/fake/blast_db", kraken_db="/fake/kraken_db",
            last_train_file="/fake/train.model", max_seqs_per_taxon=100,
            chunked_db=False, verbose=False, yes=True,
        )
        run_metagenome_pipeline(sample_id="sampleA", **common)
        run_metagenome_pipeline(sample_id="sampleB", **common)

        calls = mocks["classify"].call_args_list
        analyses_dirs = {Path(c[0][0].analyses_outdir) for c in calls}
        assert analyses_dirs == {outdir / "Analyses" / "sampleA", outdir / "Analyses" / "sampleB"}


class TestWriteOutputReadme:
    """write_output_readme() introspects the actual v0.9 directory layout
    under an outdir and writes a plain-text index -- a single `fillet
    metagenome` run only ever populates a subset of Libraries/RunData/
    Analyses/Metadata/Comparisons/Merged-Replicates, so only sections that
    actually exist should be listed."""

    def test_creates_readme_and_returns_its_path(self, tmp_path):
        from fillet.metagenome import write_output_readme

        path = write_output_readme(tmp_path)
        assert path == tmp_path / "README.txt"
        assert path.exists()

    def test_lists_only_directories_that_actually_have_content(self, tmp_path):
        from fillet.metagenome import write_output_readme, _DIR_LIBRARIES, _DIR_ANALYSES

        (tmp_path / _DIR_LIBRARIES).mkdir()
        (tmp_path / _DIR_LIBRARIES / "sample1.fillet").write_text("x")
        # RunData/ and Metadata/ deliberately left empty/absent.

        text = write_output_readme(tmp_path).read_text()
        assert _DIR_LIBRARIES in text
        assert "sample1.fillet" in text
        assert _DIR_ANALYSES not in text  # never created -> not mentioned

    def test_lists_analyses_subdirectories(self, tmp_path):
        from fillet.metagenome import write_output_readme, _DIR_ANALYSES

        (tmp_path / _DIR_ANALYSES / "sample1").mkdir(parents=True)
        (tmp_path / _DIR_ANALYSES / "sample1" / "sample1_damage_plots.pdf").write_text("x")

        text = write_output_readme(tmp_path).read_text()
        assert _DIR_ANALYSES in text
        assert "sample1" in text

    def test_lists_batch_root_summary_files_when_present(self, tmp_path):
        from fillet.metagenome import write_output_readme

        (tmp_path / "batch_progress.json").write_text("{}")
        text = write_output_readme(tmp_path).read_text()
        assert "batch_progress.json" in text

    def test_creates_outdir_if_missing(self, tmp_path):
        from fillet.metagenome import write_output_readme

        target = tmp_path / "does_not_exist_yet"
        path = write_output_readme(target)
        assert path.exists()
        assert target.is_dir()


def _merge_pipeline_mock(extra=None):
    """Stand-in for run_metagenome_pipeline() that leaves its .fillet where
    the real pipeline does (<outdir>/Libraries/<sample_id>.fillet) and
    returns that path, as the real one does."""
    def _fake(**kwargs):
        lib = Path(kwargs["outdir"]) / "Libraries"
        lib.mkdir(parents=True, exist_ok=True)
        fillet = lib / f"{kwargs['sample_id']}.fillet"
        fillet.write_text("fake", encoding="utf-8")
        result = {"sqlite_path": str(fillet), "fillet_path": str(fillet)}
        result.update(extra or {})
        return result
    return MagicMock(side_effect=_fake)


class TestMergeSamplesAtAlignmentStage:
    """merge_samples_at_alignment_stage() pools 2+ already-aligned samples'
    MAF + preprocessed query FASTA into one combined pseudo-sample and
    classifies it ONCE via --from-stage classify, skipping re-preprocessing
    and re-screening entirely -- faster than a FASTQ/screening-stage merge
    since every source was already independently preprocessed+screened."""

    def _make_source(self, tmp_path, sample_id, last_db_prefix="/db/nt", blast_db_dir=None):
        from fillet.metagenome import MergeSampleSource

        maf = tmp_path / f"{sample_id}.last.maf"
        maf.write_text(
            f"a score=100\ns ref.1 0 10 + 100 ACGTACGTAC\ns r1 0 10 + 10 ACGTACGTAC\n\n",
            encoding="utf-8",
        )
        fasta = tmp_path / f"{sample_id}.dedup.fasta"
        fasta.write_text(">r1\nACGTACGTAC\n", encoding="utf-8")
        return MergeSampleSource(
            sample_id=sample_id, maf_path=str(maf), query_fasta_path=str(fasta),
            last_db_prefix=last_db_prefix, blast_db_dir=blast_db_dir,
        )

    def _touch_taxdump(self, tmp_path):
        """A names.dmp/nodes.dmp pair that just needs to EXIST -- these tests
        mock out run_metagenome_pipeline(), so nothing ever actually parses
        the content."""
        nodes = tmp_path / "taxdump" / "nodes.dmp"
        nodes.parent.mkdir(parents=True, exist_ok=True)
        nodes.write_text("", encoding="utf-8")
        (nodes.parent / "names.dmp").write_text("", encoding="utf-8")
        return str(nodes)

    def test_requires_at_least_two_sources(self, tmp_path):
        from fillet.metagenome import merge_samples_at_alignment_stage

        src = self._make_source(tmp_path, "S1")
        with pytest.raises(ValueError, match="at least 2"):
            merge_samples_at_alignment_stage(
                [src], "merged", tmp_path / "out", nodes_path="n.dmp", verbose=False,
            )

    def test_refuses_mismatched_reference_databases(self, tmp_path):
        from fillet.metagenome import merge_samples_at_alignment_stage

        src1 = self._make_source(tmp_path, "S1", last_db_prefix="/db/nt_v1")
        src2 = self._make_source(tmp_path, "S2", last_db_prefix="/db/nt_v2")
        with pytest.raises(ValueError, match="different reference databases"):
            merge_samples_at_alignment_stage(
                [src1, src2], "merged", tmp_path / "out", nodes_path="n.dmp", verbose=False,
            )

    def test_same_reference_database_is_allowed(self, tmp_path, monkeypatch):
        from fillet.metagenome import merge_samples_at_alignment_stage

        pipeline_mock = _merge_pipeline_mock({"ok": True})
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        src1 = self._make_source(tmp_path, "S1", last_db_prefix="/db/nt")
        src2 = self._make_source(tmp_path, "S2", last_db_prefix="/db/nt")
        result = merge_samples_at_alignment_stage(
            [src1, src2], "merged", tmp_path / "out", nodes_path=self._touch_taxdump(tmp_path), verbose=False,
        )
        assert result["ok"] is True
        assert result["fillet_path"] == str(tmp_path / "out" / "merged.fillet")
        assert (tmp_path / "out" / "merged.fillet").exists()
        pipeline_mock.assert_called_once()

    def test_merges_mafs_and_fastas_with_consistent_read_id_prefixes(self, tmp_path, monkeypatch):
        """The correctness property this function exists for: the merged MAF
        and merged FASTA must use the SAME read-ID prefix for each source,
        so the classify stage's sequence-pool lookup actually finds reads."""
        from fillet.metagenome import merge_samples_at_alignment_stage

        pipeline_mock = _merge_pipeline_mock()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        out = tmp_path / "out"
        merge_samples_at_alignment_stage(
            [src1, src2], "merged", out, nodes_path=self._touch_taxdump(tmp_path), verbose=False,
        )

        work = out / "merged_merge_work"
        merged_maf_text = (work / "merged.last.maf").read_text(encoding="utf-8")
        merged_fasta_text = (work / "merged.dedup.fasta").read_text(encoding="utf-8")
        assert "S1:r1" in merged_maf_text and "S2:r1" in merged_maf_text
        assert ">S1:r1\n" in merged_fasta_text and ">S2:r1\n" in merged_fasta_text

    def test_calls_pipeline_with_from_stage_classify_and_merged_paths(self, tmp_path, monkeypatch):
        """Must skip straight to classification (--from-stage classify) on
        the merged evidence, not re-run preprocessing/screening/alignment."""
        from fillet.metagenome import merge_samples_at_alignment_stage

        pipeline_mock = _merge_pipeline_mock()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        out = tmp_path / "out"
        merge_samples_at_alignment_stage(
            [src1, src2], "merged", out, nodes_path=self._touch_taxdump(tmp_path), verbose=False,
        )

        pipeline_mock.assert_called_once()
        kwargs = pipeline_mock.call_args.kwargs
        work = out / "merged_merge_work"
        assert kwargs.get("from_stage") == "classify"
        assert kwargs.get("sample_id") == "merged"
        assert str(kwargs.get("outdir")) == str(work)
        assert str(kwargs.get("maf_path")) == str(work / "merged.last.maf")
        assert str(kwargs.get("query")) == str(work / "merged.dedup.fasta")
        assert kwargs.get("last_db_prefix") == "/db/nt"

    def test_falls_back_to_blast_db_dir_when_last_db_prefix_absent(self, tmp_path, monkeypatch):
        from fillet.metagenome import merge_samples_at_alignment_stage

        pipeline_mock = _merge_pipeline_mock()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        src1 = self._make_source(tmp_path, "S1", last_db_prefix=None, blast_db_dir="/data/nt")
        src2 = self._make_source(tmp_path, "S2", last_db_prefix=None, blast_db_dir="/data/nt")
        merge_samples_at_alignment_stage(
            [src1, src2], "merged", tmp_path / "out", nodes_path=self._touch_taxdump(tmp_path), verbose=False,
        )
        pipeline_mock.assert_called_once()

    def test_refuses_mismatched_blast_db_dir_when_last_db_prefix_absent(self, tmp_path):
        from fillet.metagenome import merge_samples_at_alignment_stage

        src1 = self._make_source(tmp_path, "S1", last_db_prefix=None, blast_db_dir="/data/nt_v1")
        src2 = self._make_source(tmp_path, "S2", last_db_prefix=None, blast_db_dir="/data/nt_v2")
        with pytest.raises(ValueError, match="different reference databases"):
            merge_samples_at_alignment_stage(
                [src1, src2], "merged", tmp_path / "out", nodes_path="n.dmp", verbose=False,
            )

    def test_names_dmp_auto_derived_from_nodes_path_sibling(self, tmp_path, monkeypatch):
        from fillet.metagenome import merge_samples_at_alignment_stage

        pipeline_mock = _merge_pipeline_mock()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        nodes_path = self._touch_taxdump(tmp_path)
        expected_names = str(Path(nodes_path).parent / "names.dmp")
        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        merge_samples_at_alignment_stage(
            [src1, src2], "merged", tmp_path / "out", nodes_path=nodes_path, verbose=False,
        )
        pipeline_mock.assert_called_once()
        assert str(pipeline_mock.call_args.kwargs.get("names_path")) == expected_names

    def test_missing_names_dmp_raises_clear_error_not_from_deep_inside_taxonomy(self, tmp_path):
        from fillet.metagenome import merge_samples_at_alignment_stage

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("", encoding="utf-8")
        # deliberately no names.dmp written alongside it

        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        with pytest.raises(ValueError, match="names.dmp"):
            merge_samples_at_alignment_stage(
                [src1, src2], "merged", tmp_path / "out", nodes_path=str(nodes), verbose=False,
            )

    def test_explicit_names_path_overrides_auto_derivation(self, tmp_path, monkeypatch):
        from fillet.metagenome import merge_samples_at_alignment_stage

        pipeline_mock = _merge_pipeline_mock()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("", encoding="utf-8")
        # no sibling names.dmp -- only the explicitly-passed one exists
        explicit_names = tmp_path / "elsewhere" / "names.dmp"
        explicit_names.parent.mkdir(parents=True, exist_ok=True)
        explicit_names.write_text("", encoding="utf-8")

        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        merge_samples_at_alignment_stage(
            [src1, src2], "merged", tmp_path / "out", nodes_path=str(nodes),
            names_path=str(explicit_names), verbose=False,
        )
        pipeline_mock.assert_called_once()

    def test_lca_overrides_default_to_cli_floor_when_caller_passes_none(self, tmp_path, monkeypatch):
        """run_sample_align_classify() only applies what's explicitly in
        lca_overrides (it bypasses argparse's own default-filling entirely),
        so lca_overrides=None must still behave like a real CLI invocation --
        which always applies _QUICK_LCA_CLI_DEFAULTS -- not like the bare,
        unfiltered library defaults."""
        from fillet.cli import _QUICK_LCA_CLI_DEFAULTS
        from fillet.metagenome import merge_samples_at_alignment_stage

        pipeline_mock = _merge_pipeline_mock()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        merge_samples_at_alignment_stage(
            [src1, src2], "merged", tmp_path / "out",
            nodes_path=self._touch_taxdump(tmp_path), verbose=False,
        )
        pipeline_mock.assert_called_once()
        applied = pipeline_mock.call_args.kwargs.get("lca_overrides")
        for key, val in _QUICK_LCA_CLI_DEFAULTS.items():
            assert applied.get(key) == val

    def test_lca_overrides_caller_value_wins_over_cli_floor(self, tmp_path, monkeypatch):
        from fillet.metagenome import merge_samples_at_alignment_stage

        pipeline_mock = _merge_pipeline_mock()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        merge_samples_at_alignment_stage(
            [src1, src2], "merged", tmp_path / "out",
            nodes_path=self._touch_taxdump(tmp_path), verbose=False,
            lca_overrides={"min_composite_authenticity": 0.0},
        )
        pipeline_mock.assert_called_once()
        applied = pipeline_mock.call_args.kwargs.get("lca_overrides")
        assert applied.get("min_composite_authenticity") == 0.0

    # -- up-front validation and output placement -------------------------

    def _run(self, tmp_path, monkeypatch, sources, **kw):
        from fillet.metagenome import merge_samples_at_alignment_stage

        pipeline_mock = _merge_pipeline_mock()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)
        kw.setdefault("merged_name", "merged")
        result = merge_samples_at_alignment_stage(
            sources, kw.pop("merged_name"), tmp_path / "out",
            nodes_path=self._touch_taxdump(tmp_path), verbose=False, **kw,
        )
        return result, pipeline_mock

    def test_missing_source_maf_is_an_error_naming_it(self, tmp_path, monkeypatch):
        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        Path(src2.maf_path).unlink()
        with pytest.raises(ValueError, match=r"S2: alignment MAF .*S2\.last\.maf"):
            self._run(tmp_path, monkeypatch, [src1, src2])
        assert not (tmp_path / "out").exists()

    def test_missing_source_query_fasta_is_an_error(self, tmp_path, monkeypatch):
        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        Path(src1.query_fasta_path).unlink()
        with pytest.raises(ValueError, match="S1: query FASTA"):
            self._run(tmp_path, monkeypatch, [src1, src2])

    def test_duplicate_sample_ids_are_an_error_naming_them(self, tmp_path, monkeypatch):
        src1 = self._make_source(tmp_path, "S1")
        (tmp_path / "other").mkdir()
        src2 = self._make_source(tmp_path / "other", "S1")
        src3 = self._make_source(tmp_path, "S2")
        with pytest.raises(ValueError, match="more than once: S1"):
            self._run(tmp_path, monkeypatch, [src1, src2, src3])

    def test_merged_name_equal_to_a_source_sample_is_an_error(self, tmp_path, monkeypatch):
        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        with pytest.raises(ValueError, match="same as one of the source samples"):
            self._run(tmp_path, monkeypatch, [src1, src2], merged_name="S2")

    def test_output_path_equal_to_a_source_fillet_is_refused(self, tmp_path, monkeypatch):
        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        source_db = tmp_path / "S1.fillet"
        source_db.write_text("source", encoding="utf-8")
        src1.fillet_path = str(source_db)
        with pytest.raises(ValueError, match="one of the merge's own source files"):
            self._run(tmp_path, monkeypatch, [src1, src2], output_path=source_db, overwrite=True)
        assert source_db.read_text(encoding="utf-8") == "source"

    def test_existing_output_needs_overwrite(self, tmp_path, monkeypatch):
        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        target = tmp_path / "out" / "merged.fillet"
        target.parent.mkdir(parents=True)
        target.write_text("old", encoding="utf-8")
        with pytest.raises(ValueError, match="already exists"):
            self._run(tmp_path, monkeypatch, [src1, src2])
        assert target.read_text(encoding="utf-8") == "old"
        result, _ = self._run(tmp_path, monkeypatch, [src1, src2], overwrite=True)
        assert result["fillet_path"] == str(target)
        assert target.read_text(encoding="utf-8") == "fake"

    def test_output_path_that_is_a_directory_is_refused(self, tmp_path, monkeypatch):
        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        target = tmp_path / "a_dir"
        target.mkdir()
        with pytest.raises(ValueError, match="is a directory"):
            self._run(tmp_path, monkeypatch, [src1, src2], output_path=target, overwrite=True)
        assert list(target.iterdir()) == []

    def test_explicit_output_path_receives_the_database(self, tmp_path, monkeypatch):
        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        target = tmp_path / "elsewhere" / "pooled.fillet"
        result, _ = self._run(tmp_path, monkeypatch, [src1, src2], output_path=target)
        assert result["fillet_path"] == str(target)
        assert target.exists()
        assert result["merge_work_dir"] == str(target.parent / "merged_merge_work")

    def test_a_second_merge_never_reuses_the_first_working_folder(self, tmp_path, monkeypatch):
        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        first, _ = self._run(tmp_path, monkeypatch, [src1, src2])
        second, mock2 = self._run(tmp_path, monkeypatch, [src1, src2], overwrite=True)
        assert first["merge_work_dir"] != second["merge_work_dir"]
        assert str(mock2.call_args.kwargs["outdir"]) == second["merge_work_dir"]

    def test_pipeline_without_a_fillet_is_an_error(self, tmp_path, monkeypatch):
        from fillet.metagenome import merge_samples_at_alignment_stage

        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", MagicMock(return_value={}))
        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        with pytest.raises(RuntimeError, match="without producing a .fillet"):
            merge_samples_at_alignment_stage(
                [src1, src2], "merged", tmp_path / "out",
                nodes_path=self._touch_taxdump(tmp_path), verbose=False,
            )


class TestMergeSamplesAtScreeningStage:
    """merge_samples_at_screening_stage() pools 2+ samples' already-
    preprocessed (but not yet screened) query FASTAs into one combined
    pseudo-sample and screens+aligns+classifies it ONCE via --from-stage
    screen -- skips redoing the expensive, inherently per-FASTQ-library
    preprocessing step, unlike merge_samples_at_alignment_stage() this
    doesn't require sources to share a prior reference database since
    screening/alignment happen fresh against whatever DB the caller gives."""

    def _make_source(self, tmp_path, sample_id):
        from fillet.metagenome import ScreeningMergeSampleSource

        fasta = tmp_path / f"{sample_id}.dedup.fasta"
        fasta.write_text(">r1\nACGTACGTAC\n", encoding="utf-8")
        return ScreeningMergeSampleSource(sample_id=sample_id, query_fasta_path=str(fasta))

    def _touch_taxdump(self, tmp_path):
        nodes = tmp_path / "taxdump" / "nodes.dmp"
        nodes.parent.mkdir(parents=True, exist_ok=True)
        nodes.write_text("", encoding="utf-8")
        (nodes.parent / "names.dmp").write_text("", encoding="utf-8")
        return str(nodes)

    def test_requires_at_least_two_sources(self, tmp_path):
        from fillet.metagenome import merge_samples_at_screening_stage

        src = self._make_source(tmp_path, "S1")
        with pytest.raises(ValueError, match="at least 2"):
            merge_samples_at_screening_stage(
                [src], "merged", tmp_path / "out", nodes_path="n.dmp",
                kraken_db="/db/kraken", blast_db_dir="/db/nt", verbose=False,
            )

    def test_names_dmp_auto_derived_from_nodes_path_sibling(self, tmp_path, monkeypatch):
        from fillet.metagenome import merge_samples_at_screening_stage

        pipeline_mock = _merge_pipeline_mock()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        nodes_path = self._touch_taxdump(tmp_path)
        expected_names = str(Path(nodes_path).parent / "names.dmp")
        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        merge_samples_at_screening_stage(
            [src1, src2], "merged", tmp_path / "out", nodes_path=nodes_path,
            kraken_db="/db/kraken", blast_db_dir="/db/nt", verbose=False,
        )
        pipeline_mock.assert_called_once()
        assert str(pipeline_mock.call_args.kwargs.get("names_path")) == expected_names

    def test_missing_names_dmp_raises_clear_error(self, tmp_path):
        from fillet.metagenome import merge_samples_at_screening_stage

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("", encoding="utf-8")
        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        with pytest.raises(ValueError, match="names.dmp"):
            merge_samples_at_screening_stage(
                [src1, src2], "merged", tmp_path / "out", nodes_path=str(nodes),
                kraken_db="/db/kraken", blast_db_dir="/db/nt", verbose=False,
            )

    def test_merges_fastas_with_consistent_read_id_prefixes(self, tmp_path, monkeypatch):
        from fillet.metagenome import merge_samples_at_screening_stage

        pipeline_mock = _merge_pipeline_mock()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        out = tmp_path / "out"
        merge_samples_at_screening_stage(
            [src1, src2], "merged", out, nodes_path=self._touch_taxdump(tmp_path),
            kraken_db="/db/kraken", blast_db_dir="/db/nt", verbose=False,
        )
        merged_fasta_text = (out / "merged_merge_work" / "merged.dedup.fasta").read_text(encoding="utf-8")
        assert ">S1:r1\n" in merged_fasta_text and ">S2:r1\n" in merged_fasta_text

    def test_calls_pipeline_with_from_stage_screen_and_no_prior_last_db_requirement(self, tmp_path, monkeypatch):
        """Must resume AFTER preprocessing (--from-stage screen) on the
        merged query, with last_db_prefix left None so the pipeline builds a
        fresh one -- unlike alignment-stage merge, there is no existing MAF/
        LAST DB to reuse since screening hasn't happened yet."""
        from fillet.metagenome import merge_samples_at_screening_stage

        pipeline_mock = _merge_pipeline_mock()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        out = tmp_path / "out"
        merge_samples_at_screening_stage(
            [src1, src2], "merged", out, nodes_path=self._touch_taxdump(tmp_path),
            kraken_db="/db/kraken", blast_db_dir="/db/nt", verbose=False,
        )
        pipeline_mock.assert_called_once()
        kwargs = pipeline_mock.call_args.kwargs
        assert kwargs.get("from_stage") == "screen"
        assert kwargs.get("sample_id") == "merged"
        assert kwargs.get("last_db_prefix") is None
        assert str(kwargs.get("outdir")) == str(out / "merged_merge_work")
        assert str(kwargs.get("query")) == str(out / "merged_merge_work" / "merged.dedup.fasta")
        assert str(kwargs.get("kraken_db")) == "/db/kraken"
        assert str(kwargs.get("blast_db_dir")) == "/db/nt"
        # A subset LAST DB left by an earlier merge must never be reused.
        assert kwargs.get("skip_build_if_exists") is False

    def test_missing_source_fasta_and_duplicate_ids_are_errors(self, tmp_path, monkeypatch):
        from fillet.metagenome import merge_samples_at_screening_stage

        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", _merge_pipeline_mock())
        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        kw = dict(nodes_path=self._touch_taxdump(tmp_path), kraken_db="/db/kraken",
                  blast_db_dir="/db/nt", verbose=False)
        with pytest.raises(ValueError, match="more than once: S1"):
            merge_samples_at_screening_stage([src1, src1, src2], "merged", tmp_path / "out", **kw)
        Path(src2.query_fasta_path).unlink()
        with pytest.raises(ValueError, match="S2: query FASTA"):
            merge_samples_at_screening_stage([src1, src2], "merged", tmp_path / "out", **kw)

    def test_database_lands_at_output_path(self, tmp_path, monkeypatch):
        from fillet.metagenome import merge_samples_at_screening_stage

        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", _merge_pipeline_mock())
        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        target = tmp_path / "res" / "pooled.fillet"
        result = merge_samples_at_screening_stage(
            [src1, src2], "merged", tmp_path / "out", nodes_path=self._touch_taxdump(tmp_path),
            kraken_db="/db/kraken", blast_db_dir="/db/nt", verbose=False, output_path=target,
        )
        assert result["fillet_path"] == str(target)
        assert target.exists()

    def test_lca_overrides_default_to_cli_floor_when_caller_passes_none(self, tmp_path, monkeypatch):
        from fillet.cli import _QUICK_LCA_CLI_DEFAULTS
        from fillet.metagenome import merge_samples_at_screening_stage

        pipeline_mock = _merge_pipeline_mock()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        merge_samples_at_screening_stage(
            [src1, src2], "merged", tmp_path / "out", nodes_path=self._touch_taxdump(tmp_path),
            kraken_db="/db/kraken", blast_db_dir="/db/nt", verbose=False,
        )
        pipeline_mock.assert_called_once()
        applied = pipeline_mock.call_args.kwargs.get("lca_overrides")
        for key, val in _QUICK_LCA_CLI_DEFAULTS.items():
            assert applied.get(key) == val

    def test_lca_overrides_caller_value_wins_over_cli_floor(self, tmp_path, monkeypatch):
        from fillet.metagenome import merge_samples_at_screening_stage

        pipeline_mock = _merge_pipeline_mock()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        src1 = self._make_source(tmp_path, "S1")
        src2 = self._make_source(tmp_path, "S2")
        merge_samples_at_screening_stage(
            [src1, src2], "merged", tmp_path / "out", nodes_path=self._touch_taxdump(tmp_path),
            kraken_db="/db/kraken", blast_db_dir="/db/nt", verbose=False,
            lca_overrides={"min_composite_authenticity": 0.0},
        )
        pipeline_mock.assert_called_once()
        applied = pipeline_mock.call_args.kwargs.get("lca_overrides")
        assert applied.get("min_composite_authenticity") == 0.0

    def test_to_screening_merge_source_requires_query(self):
        from fillet.metagenome import _SampleInfo

        info = _SampleInfo(db_path="unused", sample_id="s1")
        with pytest.raises(ValueError, match="no preprocessed query FASTA"):
            info.to_screening_merge_source()

    def test_to_screening_merge_source_happy_path(self):
        from fillet.metagenome import _SampleInfo

        info = _SampleInfo(db_path="unused", sample_id="s1", query="/data/s1.dedup.fasta")
        src = info.to_screening_merge_source()
        assert src.sample_id == "s1"
        assert src.query_fasta_path == "/data/s1.dedup.fasta"
