"""Integration tests for v0.9 directory layout and new CLI commands.

Tests:
  - _SampleDirs produces correct v0.9 paths
  - _setup_batch_dirs creates expected folder structure
  - migrate-output CLI moves files correctly
  - fillet versions runs without error
  - fillet export-unassigned round-trip
  - fillet versions --methods output is non-empty
  - .fillet extension used by run_metagenome_pipeline sqlite output
"""
from __future__ import annotations

import argparse
import json
import sqlite3
from pathlib import Path
from unittest.mock import patch

import pytest


# ── _SampleDirs path correctness ────────────────────────────────────────────

class TestSampleDirs:
    def test_fillet_path_in_libraries(self, tmp_path):
        from fillet.metagenome import _SampleDirs, FILLET_EXT
        sdirs = _SampleDirs(tmp_path, "MySample")
        assert sdirs.fillet_path == tmp_path / "Libraries" / f"MySample{FILLET_EXT}"

    def test_last_db_prefix_in_rundata(self, tmp_path):
        from fillet.metagenome import _SampleDirs
        sdirs = _SampleDirs(tmp_path, "MySample")
        assert "RunData" in str(sdirs.last_db_prefix)
        assert "MySample" in str(sdirs.last_db_prefix)

    def test_maf_path_in_rundata(self, tmp_path):
        from fillet.metagenome import _SampleDirs
        sdirs = _SampleDirs(tmp_path, "MySample")
        assert "RunData" in str(sdirs.maf_path)

    def test_screen_dir_in_rundata(self, tmp_path):
        from fillet.metagenome import _SampleDirs
        sdirs = _SampleDirs(tmp_path, "MySample")
        assert "RunData" in str(sdirs.screen_dir)

    def test_fillet_ext_constant(self):
        from fillet.metagenome import FILLET_EXT, FLTCOMP_EXT, FLTMERGE_EXT
        assert FILLET_EXT == ".fillet"
        assert FLTCOMP_EXT == ".fltcomp"
        assert FLTMERGE_EXT == ".fltmerge"


# ── _setup_batch_dirs ────────────────────────────────────────────────────────

class TestSetupBatchDirs:
    def test_creates_standard_dirs(self, tmp_path):
        from fillet.metagenome import _setup_batch_dirs
        _setup_batch_dirs(tmp_path)
        for d in ("Libraries", "RunData", "Analyses", "Metadata",
                  "Libraries/Batched-Compare", "Libraries/Merged-Replicates", "Benchmarks"):
            assert (tmp_path / d).is_dir(), f"Missing directory: {d}"

    def test_idempotent(self, tmp_path):
        from fillet.metagenome import _setup_batch_dirs
        _setup_batch_dirs(tmp_path)
        _setup_batch_dirs(tmp_path)  # second call should not raise
        assert (tmp_path / "Libraries").is_dir()


# ── migrate-output CLI ───────────────────────────────────────────────────────

class TestMigrateOutput:
    SAMPLE = "LBL_1p"  # has underscore → passes migration heuristic

    def _make_legacy_layout(self, root: Path) -> None:
        """Create a pre-v0.9 flat layout."""
        root.mkdir(parents=True, exist_ok=True)
        # .viewer.sqlite at root level
        db = root / f"{self.SAMPLE}.viewer.sqlite"
        con = sqlite3.connect(str(db))
        con.execute("CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL)")
        con.execute(f"INSERT INTO meta VALUES('samples','[\"{self.SAMPLE}\"]')")
        con.commit()
        con.close()
        # per-sample subdir
        sample_dir = root / self.SAMPLE
        sample_dir.mkdir()
        (sample_dir / "pipeline_runtime.json").write_text("{}")

    def test_dry_run_moves_nothing(self, tmp_path):
        self._make_legacy_layout(tmp_path)
        args = argparse.Namespace(outdir=str(tmp_path), dry_run=True)
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(args)
        assert rc == 0
        # original file still present
        assert (tmp_path / f"{self.SAMPLE}.viewer.sqlite").exists()
        assert not (tmp_path / "Libraries" / f"{self.SAMPLE}.fillet").exists()

    def test_migrate_renames_sqlite(self, tmp_path):
        self._make_legacy_layout(tmp_path)
        args = argparse.Namespace(outdir=str(tmp_path), dry_run=False)
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(args)
        assert rc == 0
        assert not (tmp_path / f"{self.SAMPLE}.viewer.sqlite").exists()
        assert (tmp_path / "Libraries" / f"{self.SAMPLE}.fillet").exists()

    def test_migrate_creates_standard_dirs(self, tmp_path):
        self._make_legacy_layout(tmp_path)
        args = argparse.Namespace(outdir=str(tmp_path), dry_run=False)
        from fillet.cli import cmd_migrate_output
        cmd_migrate_output(args)
        for d in ("Libraries", "RunData", "Analyses", "Metadata",
                  "Libraries/Batched-Compare", "Libraries/Merged-Replicates", "Benchmarks"):
            assert (tmp_path / d).is_dir()

    def test_migrate_moves_sample_subdir(self, tmp_path):
        self._make_legacy_layout(tmp_path)
        args = argparse.Namespace(outdir=str(tmp_path), dry_run=False)
        from fillet.cli import cmd_migrate_output
        cmd_migrate_output(args)
        assert (tmp_path / "RunData" / self.SAMPLE).is_dir()
        assert not (tmp_path / self.SAMPLE).is_dir()

    def test_missing_outdir_returns_error(self, tmp_path):
        args = argparse.Namespace(outdir=str(tmp_path / "missing"), dry_run=False)
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(args)
        assert rc == 1


class TestMigrateOutputPerSampleFiles:
    """Extended migrate-output coverage: the flat per-sample TSV/HTML/JSON
    litter (read_assignments.tsv etc.) and benchmark/comparison files that
    cmd_classify's own analyses_outdir fix does NOT retroactively move for
    already-completed runs -- this is the tool for those."""

    SUFFIXES = (
        ".read_assignments.tsv", ".taxon_summary.tsv", ".filter_removals.tsv",
        ".plausibility_audit.tsv", ".viewer.html", ".viewer.json",
    )

    def _make_flat_per_sample_files(self, root: Path, *samples: str) -> None:
        root.mkdir(parents=True, exist_ok=True)
        for sample in samples:
            for suffix in self.SUFFIXES:
                (root / f"{sample}{suffix}").write_text("x")

    def test_dry_run_moves_nothing(self, tmp_path):
        self._make_flat_per_sample_files(tmp_path, "garg_up")
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=True))
        assert rc == 0
        for suffix in self.SUFFIXES:
            assert (tmp_path / f"garg_up{suffix}").exists()
        assert not (tmp_path / "Analyses" / "garg_up").exists()

    def test_moves_all_six_file_types_per_sample(self, tmp_path):
        self._make_flat_per_sample_files(tmp_path, "garg_up", "garg_up_damage")
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=False))
        assert rc == 0
        for sample in ("garg_up", "garg_up_damage"):
            for suffix in self.SUFFIXES:
                assert (tmp_path / "Analyses" / sample / f"{sample}{suffix}").exists()
                assert not (tmp_path / f"{sample}{suffix}").exists()

    def test_content_preserved_across_move(self, tmp_path):
        tmp_path.mkdir(parents=True, exist_ok=True)
        (tmp_path / "garg_up.read_assignments.tsv").write_text("read_id\tassigned_taxid\nr1\t9606\n")
        from fillet.cli import cmd_migrate_output
        cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=False))
        moved = tmp_path / "Analyses" / "garg_up" / "garg_up.read_assignments.tsv"
        assert moved.read_text() == "read_id\tassigned_taxid\nr1\t9606\n"

    def test_sample_with_no_fillet_yet_still_migrates(self, tmp_path):
        """The six file types are matched directly at the root by suffix,
        not derived from an existing Libraries/*.fillet stem list -- a
        sample doesn't need a .fillet present for its flat files to move."""
        self._make_flat_per_sample_files(tmp_path, "orphan_sample")
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=False))
        assert rc == 0
        assert (tmp_path / "Analyses" / "orphan_sample" / "orphan_sample.read_assignments.tsv").exists()


class TestMigrateOutputBenchmarkFiles:
    def test_moves_flat_benchmark_files_into_benchmarks_dir(self, tmp_path):
        tmp_path.mkdir(parents=True, exist_ok=True)
        (tmp_path / "benchmark.csv").write_text("x")
        (tmp_path / "benchmark_summary.csv").write_text("x")
        (tmp_path / "benchmark_context.json").write_text("{}")
        (tmp_path / "benchmark_benchmark_dashboard.png").write_text("x")
        (tmp_path / "benchmark_benchmark_dashboard.pdf").write_text("x")
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=False))
        assert rc == 0
        for name in ("benchmark.csv", "benchmark_summary.csv", "benchmark_context.json",
                     "benchmark_benchmark_dashboard.png", "benchmark_benchmark_dashboard.pdf"):
            assert (tmp_path / "Benchmarks" / name).exists()
            assert not (tmp_path / name).exists()

    def test_merges_legacy_comparison_dir_into_benchmarks(self, tmp_path):
        """The ad hoc comparison/ (singular) convention from a manual TAS
        benchmarking session -- a top-level file plus a figures/ subdir,
        matching the real layout found in production Phase11 output."""
        tmp_path.mkdir(parents=True, exist_ok=True)
        comparison_dir = tmp_path / "comparison"
        (comparison_dir).mkdir()
        (comparison_dir / "taxonomic_accuracy_score.py").write_text("# script")
        figures_dir = comparison_dir / "figures"
        figures_dir.mkdir()
        (figures_dir / "classifier_tas_summary.csv").write_text("label,method\n")
        (figures_dir / "fig1_rightness_vs_wrongness.png").write_text("x")

        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=False))
        assert rc == 0
        assert (tmp_path / "Benchmarks" / "taxonomic_accuracy_score.py").exists()
        assert (tmp_path / "Benchmarks" / "figures" / "classifier_tas_summary.csv").exists()
        assert (tmp_path / "Benchmarks" / "figures" / "fig1_rightness_vs_wrongness.png").exists()
        # legacy dir removed once empty
        assert not comparison_dir.exists()

    def test_dry_run_does_not_touch_comparison_dir(self, tmp_path):
        tmp_path.mkdir(parents=True, exist_ok=True)
        comparison_dir = tmp_path / "comparison"
        comparison_dir.mkdir()
        (comparison_dir / "classifier_tas_summary.csv").write_text("label,method\n")

        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=True))
        assert rc == 0
        assert comparison_dir.exists()
        assert (comparison_dir / "classifier_tas_summary.csv").exists()
        assert not (tmp_path / "Benchmarks" / "classifier_tas_summary.csv").exists()

    def test_no_comparison_dir_is_a_silent_noop_for_that_step(self, tmp_path):
        tmp_path.mkdir(parents=True, exist_ok=True)
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=False))
        assert rc == 0
        assert (tmp_path / "Benchmarks").is_dir()


class TestMigrateOutputNestsComparisonsAndMergedReplicatesUnderLibraries:
    """Comparisons/ and Merged-Replicates/ moved from top-level to nested
    under Libraries/ (renamed Batched-Compare/) -- migrate-output must move
    an already-completed run's existing top-level dirs into their new home."""

    def test_moves_top_level_comparisons_into_libraries_batched_compare(self, tmp_path):
        tmp_path.mkdir(parents=True, exist_ok=True)
        comps_dir = tmp_path / "Comparisons"
        comps_dir.mkdir()
        (comps_dir / "Yukon.fltcomp").write_text("fake sqlite bytes")
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=False))
        assert rc == 0
        assert (tmp_path / "Libraries" / "Batched-Compare" / "Yukon.fltcomp").read_text() == "fake sqlite bytes"
        assert not comps_dir.exists()

    def test_moves_top_level_merged_replicates_into_libraries(self, tmp_path):
        tmp_path.mkdir(parents=True, exist_ok=True)
        merged_dir = tmp_path / "Merged-Replicates"
        (merged_dir / "REP1").mkdir(parents=True)
        (merged_dir / "REP1" / "merged.last.maf").write_text("x")
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=False))
        assert rc == 0
        assert (tmp_path / "Libraries" / "Merged-Replicates" / "REP1" / "merged.last.maf").exists()
        assert not merged_dir.exists()

    def test_dry_run_does_not_move_comparisons(self, tmp_path):
        tmp_path.mkdir(parents=True, exist_ok=True)
        comps_dir = tmp_path / "Comparisons"
        comps_dir.mkdir()
        (comps_dir / "Yukon.fltcomp").write_text("x")
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=True))
        assert rc == 0
        assert (comps_dir / "Yukon.fltcomp").exists()
        assert not (tmp_path / "Libraries" / "Batched-Compare" / "Yukon.fltcomp").exists()

    def test_no_top_level_comparisons_is_a_noop(self, tmp_path):
        tmp_path.mkdir(parents=True, exist_ok=True)
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=False))
        assert rc == 0
        assert (tmp_path / "Libraries" / "Batched-Compare").is_dir()
        assert not any((tmp_path / "Libraries" / "Batched-Compare").iterdir())

    def test_already_migrated_run_is_a_noop(self, tmp_path):
        """A run that already has the new nested layout must not error or
        try to move Libraries/Batched-Compare into itself."""
        tmp_path.mkdir(parents=True, exist_ok=True)
        already_nested = tmp_path / "Libraries" / "Batched-Compare"
        already_nested.mkdir(parents=True)
        (already_nested / "Yukon.fltcomp").write_text("x")
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=False))
        assert rc == 0
        assert (already_nested / "Yukon.fltcomp").read_text() == "x"


class TestMigrateOutputMergesRunDataNumberedDirs:
    """batch.py's now-removed numbered-dir scheme ('RunData/01_sample/',
    holding only a screen_taxids.txt resume-cache file) left every
    already-completed run with two directories per sample -- migrate-output
    must merge the numbered one into the real RunData/sample/ dir."""

    def _make_split_rundata(self, root: Path, lib_id: str = "garg_up") -> Path:
        root.mkdir(parents=True, exist_ok=True)
        numbered = root / "RunData" / f"01_{lib_id}"
        (numbered / "screening").mkdir(parents=True)
        (numbered / "screening" / f"{lib_id}.screen_taxids.txt").write_text("9606\n")
        real = root / "RunData" / lib_id
        real.mkdir(parents=True)
        (real / "pipeline_runtime.json").write_text("{}")
        return numbered

    def test_merges_numbered_dir_contents_into_real_dir(self, tmp_path):
        self._make_split_rundata(tmp_path)
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=False))
        assert rc == 0
        assert (tmp_path / "RunData" / "garg_up" / "screening" / "garg_up.screen_taxids.txt").read_text() == "9606\n"
        assert (tmp_path / "RunData" / "garg_up" / "pipeline_runtime.json").exists()
        assert not (tmp_path / "RunData" / "01_garg_up").exists()

    def test_dry_run_does_not_merge(self, tmp_path):
        numbered = self._make_split_rundata(tmp_path)
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=True))
        assert rc == 0
        assert numbered.exists()
        assert not (tmp_path / "RunData" / "garg_up" / "screening" / "garg_up.screen_taxids.txt").exists()

    def test_duplicate_file_at_destination_is_skipped_not_overwritten(self, tmp_path):
        """A file already present at the destination is never overwritten --
        conservative by design, even though in THIS specific case (a stale
        resume-cache duplicate) it would likely be safe to discard. Since the
        skipped source file is deliberately left in place, its numbered
        parent directory is deliberately NOT removed either -- correctly
        surfacing the leftover for the user to resolve rather than silently
        deleting something that might not always be a true duplicate."""
        numbered = self._make_split_rundata(tmp_path)
        real_dup = tmp_path / "RunData" / "garg_up" / "screening" / "garg_up.screen_taxids.txt"
        real_dup.parent.mkdir(parents=True, exist_ok=True)
        real_dup.write_text("ALREADY THE REAL ONE\n")
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=False))
        assert rc == 0
        # real destination content untouched
        assert real_dup.read_text() == "ALREADY THE REAL ONE\n"
        # skipped source file (and therefore its now-stale numbered parent) is left in place
        assert numbered.exists()
        assert (numbered / "screening" / "garg_up.screen_taxids.txt").read_text() == "9606\n"

    def test_no_numbered_dirs_is_a_noop(self, tmp_path):
        tmp_path.mkdir(parents=True, exist_ok=True)
        (tmp_path / "RunData" / "garg_up").mkdir(parents=True)
        from fillet.cli import cmd_migrate_output
        rc = cmd_migrate_output(argparse.Namespace(outdir=str(tmp_path), dry_run=False))
        assert rc == 0
        assert (tmp_path / "RunData" / "garg_up").is_dir()


# ── fillet versions ──────────────────────────────────────────────────────────

class TestVersionsCLI:
    def test_versions_returns_zero(self, tmp_path, capsys):
        args = argparse.Namespace(
            export=None, methods=False,
            nodes=None, blast_db_dir=None, kraken_db=None,
        )
        from fillet.cli import cmd_versions
        rc = cmd_versions(args)
        assert rc == 0

    def test_versions_methods_returns_string(self, tmp_path, capsys):
        args = argparse.Namespace(
            export=None, methods=True,
            nodes=None, blast_db_dir=None, kraken_db=None,
        )
        from fillet.cli import cmd_versions
        rc = cmd_versions(args)
        assert rc == 0
        captured = capsys.readouterr()
        assert "Fillet" in captured.out or len(captured.out) > 20

    def test_versions_export_tsv(self, tmp_path):
        out = tmp_path / "versions.tsv"
        args = argparse.Namespace(
            export=str(out), methods=False,
            nodes=None, blast_db_dir=None, kraken_db=None,
        )
        from fillet.cli import cmd_versions
        rc = cmd_versions(args)
        assert rc == 0
        assert out.exists()
        content = out.read_text()
        assert "component" in content
        assert "fillet" in content


# ── export-unassigned round-trip ─────────────────────────────────────────────

class TestExportUnassignedIntegration:
    def _make_fillet(self, path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        con = sqlite3.connect(str(path))
        con.executescript(
            "CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);"
            "INSERT INTO meta VALUES('samples','[\"S1\"]');"
            "CREATE TABLE read_assignment("
            "read_key TEXT PRIMARY KEY, read_id TEXT, sample_id TEXT,"
            "assigned_taxid TEXT, assigned_name TEXT, assigned_rank TEXT,"
            "posterior REAL, entropy REAL, status TEXT, reason TEXT,"
            "read_len INTEGER, read_sequence TEXT, payload_json TEXT NOT NULL);"
        )
        rows = [
            ("S1:r1", "r1", "S1", "9606", "Homo sapiens", "species", 0.95, 0.1, "assigned", "", 100, "ACGT", "{}"),
            # assigned_taxid "0" is the real sentinel relic_lca.py writes for every
            # genuinely unclassified read; the export filter keys on this, not `status`.
            ("S1:r2", "r2", "S1", "0", "", "", 0.0, 1.0, "no_hits", "no_blast_hits", 80, "TTTT", "{}"),
            ("S1:r3", "r3", "S1", "0", "", "", 0.0, 1.0, "em_demoted", "low_posterior", 90, "CCCC", "{}"),
        ]
        con.executemany("INSERT INTO read_assignment VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)", rows)
        con.commit()
        con.close()

    def test_stdout_output(self, tmp_path, capsys):
        db = tmp_path / "Libraries" / "S1.fillet"
        self._make_fillet(db)
        args = argparse.Namespace(db=str(db), output=None, status=None, sample=None, max_reads=0)
        from fillet.cli import cmd_export_unassigned
        rc = cmd_export_unassigned(args)
        assert rc == 0
        captured = capsys.readouterr()
        lines = captured.out.strip().splitlines()
        assert len(lines) == 3  # header + 2 unassigned

    def test_file_output(self, tmp_path):
        db = tmp_path / "Libraries" / "S1.fillet"
        self._make_fillet(db)
        out = tmp_path / "unassigned.tsv"
        args = argparse.Namespace(db=str(db), output=str(out), status=None, sample=None, max_reads=0)
        from fillet.cli import cmd_export_unassigned
        rc = cmd_export_unassigned(args)
        assert rc == 0
        assert out.exists()
        lines = out.read_text().splitlines()
        assert lines[0].startswith("read_id\t")
        assert len(lines) == 3

    def test_v09_path_in_libraries(self, tmp_path):
        """Verify the Libraries/ subdirectory is the natural home for export-unassigned input."""
        db = tmp_path / "Libraries" / "Sample1.fillet"
        self._make_fillet(db)
        assert db.exists()
        args = argparse.Namespace(db=str(db), output=None, status=None, sample=None, max_reads=0)
        from fillet.cli import cmd_export_unassigned
        assert cmd_export_unassigned(args) == 0


# ── supplementary-report CLI integration ─────────────────────────────────────

class TestSupplementaryReportIntegration:
    def _make_fillet(self, path: Path) -> None:
        from fillet.relic_lca import ReadAssignment, TaxonSummary
        from fillet.taxonomy import Taxonomy
        from fillet.viewer_sqlite import write_viewer_sqlite
        import tempfile

        nodes = "1\t|\t1\t|\tno rank\t|\n9\t|\t1\t|\tspecies\t|\n"
        names = ("1\t|\tall\t|\t\t|\tscientific name\t|\n"
                 "9\t|\tBison bison\t|\t\t|\tscientific name\t|\n")
        with tempfile.TemporaryDirectory() as d:
            nodes_p = Path(d) / "nodes.dmp"
            names_p = Path(d) / "names.dmp"
            nodes_p.write_text(nodes)
            names_p.write_text(names)
            tax = Taxonomy.from_paths(nodes=str(nodes_p), names=str(names_p))

        assignments = [
            ReadAssignment(
                read_id="r1", sample_id="S1", assigned_taxid="9",
                assigned_name="Bison bison", assigned_rank="species",
                posterior=0.95, entropy=0.1, status="assigned", reason="",
                n_hits_raw=1, n_hits_used=1,
                best_hit_taxid="9", best_hit_name="Bison bison",
                best_bitscore=200.0, best_pident=97.0, best_evalue=1e-40, best_qcov=1.0,
            ),
        ]
        summaries = [TaxonSummary(
            taxid="9", name="Bison bison", rank="species", sample_id="S1",
            direct_hard_reads=1, cumulative_hard_reads=1,
        )]
        path.parent.mkdir(parents=True, exist_ok=True)
        write_viewer_sqlite(path, tax, assignments, summaries)

    def test_writes_tsv_next_to_input_by_default(self, tmp_path):
        db = tmp_path / "Libraries" / "Sample1.fillet"
        self._make_fillet(db)
        args = argparse.Namespace(db=str(db), output=None, write_xlsx=False)
        from fillet.cli import cmd_supplementary_report
        assert cmd_supplementary_report(args) == 0
        out = db.with_suffix(".supplementary_report.tsv")
        assert out.exists()
        lines = [l for l in out.read_text().splitlines() if not l.startswith("#")]
        assert lines[0].split("\t")[:4] == ["sample_id", "taxid", "name", "rank"]
        assert "Bison bison" in lines[1]

    def test_custom_output_prefix(self, tmp_path):
        db = tmp_path / "Libraries" / "Sample1.fillet"
        self._make_fillet(db)
        out_prefix = tmp_path / "custom_name"
        args = argparse.Namespace(db=str(db), output=str(out_prefix), write_xlsx=False)
        from fillet.cli import cmd_supplementary_report
        assert cmd_supplementary_report(args) == 0
        assert (tmp_path / "custom_name.supplementary_report.tsv").exists()

    def test_missing_db_returns_error(self, tmp_path):
        args = argparse.Namespace(db=str(tmp_path / "nope.fillet"), output=None, write_xlsx=False)
        from fillet.cli import cmd_supplementary_report
        assert cmd_supplementary_report(args) == 1

    def _make_fillet_with_simulation(self, path: Path) -> None:
        """Same fixture as _make_fillet, plus a simulation_summary row --
        exercises cmd_supplementary_report's new simulation-section folding
        (Simulation Mode Phase B follow-up, deferred at the time it shipped)."""
        from fillet.relic_lca import ReadAssignment, TaxonSummary
        from fillet.taxonomy import Taxonomy
        from fillet.viewer_sqlite import write_viewer_sqlite
        import tempfile

        nodes = "1\t|\t1\t|\tno rank\t|\n9\t|\t1\t|\tspecies\t|\n"
        names = ("1\t|\tall\t|\t\t|\tscientific name\t|\n"
                 "9\t|\tBison bison\t|\t\t|\tscientific name\t|\n")
        with tempfile.TemporaryDirectory() as d:
            nodes_p = Path(d) / "nodes.dmp"
            names_p = Path(d) / "names.dmp"
            nodes_p.write_text(nodes)
            names_p.write_text(names)
            tax = Taxonomy.from_paths(nodes=str(nodes_p), names=str(names_p))

        assignments = [
            ReadAssignment(
                read_id="r1", sample_id="S1", assigned_taxid="9",
                assigned_name="Bison bison", assigned_rank="species",
                posterior=0.95, entropy=0.1, status="assigned", reason="",
                n_hits_raw=1, n_hits_used=1,
                best_hit_taxid="9", best_hit_name="Bison bison",
                best_bitscore=200.0, best_pident=97.0, best_evalue=1e-40, best_qcov=1.0,
            ),
        ]
        summaries = [TaxonSummary(
            taxid="9", name="Bison bison", rank="species", sample_id="S1",
            direct_hard_reads=1, cumulative_hard_reads=1,
        )]
        sim_taxon_rows = [{
            "taxid": "9", "name": "Bison bison", "n_simulated": 100,
            "n_TP_exact": 90, "n_near_TP": 5, "n_pTP": 0, "n_FP_moderate": 3,
            "n_FP_severe": 2, "n_unclassified": 0, "n_TN": 0,
            "recall": 0.95, "divergence": 0.1, "mean_tas": 0.92,
        }]
        path.parent.mkdir(parents=True, exist_ok=True)
        write_viewer_sqlite(
            path, tax, assignments, summaries,
            simulation_sample_id="S1", simulation_read_rows=[],
            simulation_taxon_rows=sim_taxon_rows,
        )

    def test_simulation_section_folded_in_when_fillet_has_simulation_data(self, tmp_path):
        db = tmp_path / "Libraries" / "Sample1.fillet"
        self._make_fillet_with_simulation(db)
        args = argparse.Namespace(db=str(db), output=None, write_xlsx=False)
        from fillet.cli import cmd_supplementary_report
        assert cmd_supplementary_report(args) == 0
        sim_out = db.with_suffix(".supplementary_report_simulation.tsv")
        assert sim_out.exists()
        lines = sim_out.read_text().splitlines()
        header = lines[0].split("\t")
        assert header[0] == "taxid"
        data = dict(zip(header, lines[1].split("\t")))
        assert data["name"] == "Bison bison"
        assert data["n_TP_exact"] == "90"

    def test_no_simulation_section_when_fillet_has_no_simulation_data(self, tmp_path):
        """A regular (non-simulation) .fillet file must not get an empty
        simulation companion file -- matches Simulation Mode's established
        "absence means not run" convention."""
        db = tmp_path / "Libraries" / "Sample1.fillet"
        self._make_fillet(db)
        args = argparse.Namespace(db=str(db), output=None, write_xlsx=False)
        from fillet.cli import cmd_supplementary_report
        assert cmd_supplementary_report(args) == 0
        assert not db.with_suffix(".supplementary_report_simulation.tsv").exists()

    def test_recall_formatted_consistently_regenerated_vs_fresh(self, tmp_path):
        """Independent-verification finding (2026-07-15): ViewerDB.simulation_summary()
        (the regeneration path this command uses) returns raw floats -- must render
        with the same f"{x:.6g}" formatting a fresh --simulation run's
        taxon_summaries_to_rows() already uses, not full double precision. Uses a
        value (11/30) whose raw Python float repr ("0.36666666666666664") does NOT
        coincidentally match its 6-sig-fig form ("0.366667"), so this actually
        discriminates pre-fix from post-fix (unlike "nice" values like 0.95).
        Updates `divergence` (not `recall`, which simulation_summary() always
        recomputes from n_simulated/n_unclassified/n_TN rather than reading the
        stored column -- divergence/mean_tas are weighted averages of the stored
        per-row value instead, which for this single-sample fixture reduces to
        the stored value itself)."""
        db = tmp_path / "Libraries" / "Sample1.fillet"
        self._make_fillet_with_simulation(db)
        import sqlite3
        con = sqlite3.connect(str(db))
        con.execute("UPDATE simulation_summary SET divergence=? WHERE taxid='9'", (11 / 30,))
        con.commit()
        con.close()
        args = argparse.Namespace(db=str(db), output=None, write_xlsx=False)
        from fillet.cli import cmd_supplementary_report
        assert cmd_supplementary_report(args) == 0
        sim_out = db.with_suffix(".supplementary_report_simulation.tsv")
        lines = sim_out.read_text().splitlines()
        header = lines[0].split("\t")
        data = dict(zip(header, lines[1].split("\t")))
        assert data["divergence"] == "0.366667"

    def test_multi_sample_simulation_summary_warns_about_aggregation(self, tmp_path, capsys):
        """Independent-verification finding (2026-07-15): a merged/multi-sample
        .fillet file's Simulation Summary section is aggregated across ALL
        samples with no sample_id column (ViewerDB.simulation_summary() with no
        sample_id arg), unlike the main report sheet which keeps one row per
        (sample_id, taxid) -- a real inconsistency between the two sections of
        the same output that could mislead a paper-writing user. Not redesigned
        (that's the same pre-existing convention fillet score-simulation itself
        uses on an unscoped multi-sample .fillet file) -- just made visible."""
        db = tmp_path / "Libraries" / "Merged.fillet"
        self._make_fillet_with_simulation(db)
        import sqlite3
        con = sqlite3.connect(str(db))
        con.execute(
            "INSERT INTO simulation_summary(taxid, sample_id, name, n_simulated) "
            "VALUES ('9', 'S2', 'Bison bison', 50)"
        )
        con.commit()
        con.close()
        args = argparse.Namespace(db=str(db), output=None, write_xlsx=False)
        from fillet.cli import cmd_supplementary_report
        assert cmd_supplementary_report(args) == 0
        err = capsys.readouterr().err
        assert "aggregated across 2 samples" in err

    def test_single_sample_simulation_summary_no_warning(self, tmp_path, capsys):
        db = tmp_path / "Libraries" / "Sample1.fillet"
        self._make_fillet_with_simulation(db)
        args = argparse.Namespace(db=str(db), output=None, write_xlsx=False)
        from fillet.cli import cmd_supplementary_report
        assert cmd_supplementary_report(args) == 0
        err = capsys.readouterr().err
        assert "aggregated across" not in err


class TestPlotClimateFileMutualExclusion:
    """Audit finding (2026-07-15, cli.py Tier 3 follow-up): `--climate-file`
    (a user-supplied custom climate CSV) and the bundled reference-curve
    overlay flags (--show-lr04/--show-gisp2-b/--show-gisp2-d/--show-mis/
    --14c-dates) are genuinely mutually exclusive at the plot.py function
    level (stratigraphic_with_paleoclimate() has no parameter for a custom
    climate series at all) -- combining them used to silently drop the
    user's --climate-file with zero indication. cmd_plot must now warn."""

    def _write_tsv(self, path: Path) -> None:
        path.write_text(
            "sample_id\tname\trank\tcumulative_hard_reads\tdepth_cm\tage_BP\n"
            "s1\tBison bison\tspecies\t10\t10\t500\n",
            encoding="utf-8",
        )

    def _base_args(self, tmp_path: Path, tsv: Path, out: Path, **overrides) -> argparse.Namespace:
        defaults = dict(
            input=[str(tsv)], plot_type="strat-climate", out=str(out),
            metric="cumulative_hard_reads", rank=None, top_n=20, min_reads=1,
            taxa=None, samples=None, title=None, normalize=False, log_scale=False,
            dpi=150, width=None, height=None, climate_file=None, climate_label="Climate proxy",
            show_lr04=False, show_gisp2_b=False, show_gisp2_d=False, show_mis=False,
            use_age=False, dates_14c=None,
        )
        defaults.update(overrides)
        return argparse.Namespace(**defaults)

    def test_warns_when_climate_file_combined_with_bundled_overlay(self, tmp_path, capsys):
        tsv = tmp_path / "taxon_summary.tsv"
        self._write_tsv(tsv)
        climate_csv = tmp_path / "custom_climate.csv"
        climate_csv.write_text("age_BP,value\n500,1.0\n", encoding="utf-8")
        out = tmp_path / "out.png"

        args = self._base_args(tmp_path, tsv, out, climate_file=str(climate_csv), show_lr04=True)
        from fillet.cli import cmd_plot
        assert cmd_plot(args) == 0
        err = capsys.readouterr().err
        assert "WARNING" in err
        assert "--climate-file is ignored" in err

    def test_no_warning_when_only_climate_file_given(self, tmp_path, capsys):
        tsv = tmp_path / "taxon_summary.tsv"
        self._write_tsv(tsv)
        climate_csv = tmp_path / "custom_climate.csv"
        climate_csv.write_text("age_BP,value\n500,1.0\n", encoding="utf-8")
        out = tmp_path / "out.png"

        args = self._base_args(tmp_path, tsv, out, climate_file=str(climate_csv))
        from fillet.cli import cmd_plot
        assert cmd_plot(args) == 0
        err = capsys.readouterr().err
        assert "WARNING" not in err

    def test_no_warning_when_only_bundled_overlay_given(self, tmp_path, capsys):
        tsv = tmp_path / "taxon_summary.tsv"
        self._write_tsv(tsv)
        out = tmp_path / "out.png"

        args = self._base_args(tmp_path, tsv, out, show_lr04=True)
        from fillet.cli import cmd_plot
        assert cmd_plot(args) == 0
        err = capsys.readouterr().err
        assert "WARNING" not in err


# ── score-simulation CLI integration ─────────────────────────────────────────

class TestScoreSimulationIntegration:
    def _write_nt_index(self, path: Path) -> None:
        import gzip
        with gzip.open(path, "wt") as fh:
            fh.write("NC_1.1\t9606\t1000\tHomo sapiens chromosome\n")
            fh.write("NC_2.1\t10090\t1000\tMus musculus chromosome\n")

    def _write_taxonomy_tsv(self, path: Path) -> None:
        path.write_text(
            "taxid\tparent_taxid\trank\tname\n"
            "1\t1\tno rank\troot\n"
            "10\t1\tgenus\tGenus G\n"
            "9606\t10\tspecies\tHomo sapiens\n"
            "10090\t10\tspecies\tMus musculus\n"
        )

    def _write_read_assignments_tsv(self, path: Path) -> None:
        path.write_text(
            "read_id\tsample_id\tassigned_taxid\tassigned_name\tstatus\n"
            "NC_1.1:+:1:50:a/1\tS1\t9606\tHomo sapiens\tassigned\n"
            "NC_2.1:+:1:50:b/1\tS1\t10090\tMus musculus\tassigned\n"
            "NC_1.1:+:60:110:c/1\tS1\t0\t\tunclassified_no_hits\n"
        )

    def _make_fillet_db(self, path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        con = sqlite3.connect(str(path))
        con.execute(
            "CREATE TABLE read_assignment(read_key TEXT PRIMARY KEY, read_id TEXT, "
            "sample_id TEXT, assigned_taxid TEXT, payload_json TEXT NOT NULL)"
        )
        rows = [
            ("S1:r1", "NC_1.1:+:1:50:a/1", "S1", "9606"),
            ("S1:r2", "NC_2.1:+:1:50:b/1", "S1", "10090"),
            ("S2:r1", "NC_1.1:+:200:250:d/1", "S2", "9606"),
        ]
        con.executemany("INSERT INTO read_assignment VALUES(?,?,?,?,'{}')", rows)
        con.commit()
        con.close()

    def _base_args(self, tmp_path, **overrides):
        defaults = dict(
            sample=None, output=None, sim_min_resolution_fraction=0.5,
            sim_dedup_dropped_file=None,
            taxonomy_tsv=None, nodes=None, names=None, root_taxid="1",
        )
        defaults.update(overrides)
        return argparse.Namespace(**defaults)

    def test_tsv_input_writes_both_outputs(self, tmp_path):
        ra_tsv = tmp_path / "S1.read_assignments.tsv"
        self._write_read_assignments_tsv(ra_tsv)
        nt_idx = tmp_path / "nt_accession_index.tsv.gz"
        self._write_nt_index(nt_idx)
        tax_tsv = tmp_path / "taxonomy.tsv"
        self._write_taxonomy_tsv(tax_tsv)

        args = self._base_args(tmp_path, input=str(ra_tsv), sim_nt_index=str(nt_idx),
                                taxonomy_tsv=str(tax_tsv))
        from fillet.cli import cmd_score_simulation
        assert cmd_score_simulation(args) == 0

        reads_out = tmp_path / "S1.read_assignments.simulation_reads.tsv"
        summary_out = tmp_path / "S1.read_assignments.simulation_summary.tsv"
        assert reads_out.exists() and summary_out.exists()
        reads_lines = reads_out.read_text().splitlines()
        assert reads_lines[0].split("\t") == [
            "read_id", "true_taxid", "called_taxid", "category",
            "lineage_recall", "lineage_divergence", "tas", "fp_specificity",
        ]
        assert len(reads_lines) == 4  # header + 3 reads
        assert "TP_exact" in reads_out.read_text()
        assert "unclassified" in reads_out.read_text()

    def test_summary_tsv_header_includes_n_tp_conservative(self, tmp_path):
        """2026-07-15: cmd_score_simulation's hardcoded summary TSV fieldnames
        list originally omitted the new n_TP_conservative field -- since
        write_tsv() uses csv.DictWriter(..., extrasaction="ignore"), the
        column would have been silently dropped from every `fillet
        score-simulation` summary output rather than raising any error."""
        ra_tsv = tmp_path / "S1.read_assignments.tsv"
        self._write_read_assignments_tsv(ra_tsv)
        nt_idx = tmp_path / "nt_accession_index.tsv.gz"
        self._write_nt_index(nt_idx)
        tax_tsv = tmp_path / "taxonomy.tsv"
        self._write_taxonomy_tsv(tax_tsv)

        args = self._base_args(tmp_path, input=str(ra_tsv), sim_nt_index=str(nt_idx),
                                taxonomy_tsv=str(tax_tsv))
        from fillet.cli import cmd_score_simulation
        assert cmd_score_simulation(args) == 0

        summary_out = tmp_path / "S1.read_assignments.simulation_summary.tsv"
        header = summary_out.read_text().splitlines()[0].split("\t")
        assert "n_TP_conservative" in header

    def test_fillet_db_input_with_sample_filter(self, tmp_path):
        db = tmp_path / "run.fillet"
        self._make_fillet_db(db)
        nt_idx = tmp_path / "nt_accession_index.tsv.gz"
        self._write_nt_index(nt_idx)
        tax_tsv = tmp_path / "taxonomy.tsv"
        self._write_taxonomy_tsv(tax_tsv)

        out_prefix = tmp_path / "s1_only"
        args = self._base_args(tmp_path, input=str(db), sample="S1", sim_nt_index=str(nt_idx),
                                taxonomy_tsv=str(tax_tsv), output=str(out_prefix))
        from fillet.cli import cmd_score_simulation
        assert cmd_score_simulation(args) == 0

        reads_out = tmp_path / "s1_only.simulation_reads.tsv"
        assert reads_out.exists()
        rows = reads_out.read_text().splitlines()[1:]
        assert len(rows) == 2  # only S1's 2 reads, S2's excluded by --sample
        assert all("NC_1.1:+:1:50:a/1" in r or "NC_2.1:+:1:50:b/1" in r for r in rows)

    def test_fillet_db_input_with_sample_persists_into_db(self, tmp_path, capsys):
        """Phase D: --sample scopes results to one sample_id, unambiguous
        enough to persist into the .fillet database itself, not just TSVs."""
        from fillet.viewer_sqlite import ViewerDB
        db = tmp_path / "run.fillet"
        self._make_fillet_db(db)
        nt_idx = tmp_path / "nt_accession_index.tsv.gz"
        self._write_nt_index(nt_idx)
        tax_tsv = tmp_path / "taxonomy.tsv"
        self._write_taxonomy_tsv(tax_tsv)

        args = self._base_args(tmp_path, input=str(db), sample="S1", sim_nt_index=str(nt_idx),
                                taxonomy_tsv=str(tax_tsv))
        from fillet.cli import cmd_score_simulation
        assert cmd_score_simulation(args) == 0
        captured = capsys.readouterr()
        assert "Persisted simulation results into" in captured.out

        viewer = ViewerDB(db)
        assert viewer.has_simulation_data() is True
        summary = viewer.simulation_summary(sample_id="S1")
        assert summary  # non-empty

    def test_fillet_db_input_without_sample_does_not_persist(self, tmp_path, capsys):
        """No --sample means results span an unknown mix of samples (no
        per-read sample attribution survives an unfiltered load) -- must NOT
        guess a sample_id and write DB rows under the wrong key."""
        from fillet.viewer_sqlite import ViewerDB
        db = tmp_path / "run.fillet"
        self._make_fillet_db(db)
        nt_idx = tmp_path / "nt_accession_index.tsv.gz"
        self._write_nt_index(nt_idx)
        tax_tsv = tmp_path / "taxonomy.tsv"
        self._write_taxonomy_tsv(tax_tsv)

        args = self._base_args(tmp_path, input=str(db), sim_nt_index=str(nt_idx),
                                taxonomy_tsv=str(tax_tsv))
        from fillet.cli import cmd_score_simulation
        assert cmd_score_simulation(args) == 0
        captured = capsys.readouterr()
        assert "not persisted" in captured.out

        viewer = ViewerDB(db)
        assert viewer.has_simulation_data() is False

    def test_missing_input_returns_error(self, tmp_path):
        args = self._base_args(tmp_path, input=str(tmp_path / "nope.tsv"),
                                sim_nt_index=str(tmp_path / "idx.tsv.gz"))
        from fillet.cli import cmd_score_simulation
        assert cmd_score_simulation(args) == 1

    def test_neither_nt_index_nor_manifest_returns_error(self, tmp_path):
        """--nt-index used to be required=True at the argparse level; now
        that a manifest is an equally-valid alternative, cmd_score_simulation
        itself must enforce at-least-one-of rather than silently proceeding
        with no resolution source at all."""
        ra_tsv = tmp_path / "S1.read_assignments.tsv"
        self._write_read_assignments_tsv(ra_tsv)
        args = self._base_args(tmp_path, input=str(ra_tsv), sim_nt_index=None, sim_manifest=None)
        from fillet.cli import cmd_score_simulation
        assert cmd_score_simulation(args) == 1

    def test_manifest_alone_no_nt_index_resolves_ground_truth(self, tmp_path):
        """The actual new capability: a manifest alone (no NT index at all)
        is sufficient to score a run, for accessions the current NT
        snapshot no longer covers."""
        ra_tsv = tmp_path / "S1.read_assignments.tsv"
        self._write_read_assignments_tsv(ra_tsv)
        manifest = tmp_path / "manifest.csv"
        manifest.write_text(
            "accession,taxid\nNC_1.1,9606\nNC_2.1,10090\n", encoding="utf-8",
        )
        tax_tsv = tmp_path / "taxonomy.tsv"
        self._write_taxonomy_tsv(tax_tsv)
        args = self._base_args(tmp_path, input=str(ra_tsv), sim_nt_index=None,
                                sim_manifest=str(manifest), taxonomy_tsv=str(tax_tsv))
        from fillet.cli import cmd_score_simulation
        assert cmd_score_simulation(args) == 0
        reads_out = tmp_path / "S1.read_assignments.simulation_reads.tsv"
        assert reads_out.exists()
        assert "TP_exact" in reads_out.read_text()

    def test_low_resolution_rate_returns_error_not_garbage_output(self, tmp_path):
        # accessions in read headers don't exist in the (empty-of-matches) index
        ra_tsv = tmp_path / "S1.read_assignments.tsv"
        self._write_read_assignments_tsv(ra_tsv)
        nt_idx = tmp_path / "empty_index.tsv.gz"
        import gzip
        with gzip.open(nt_idx, "wt") as fh:
            fh.write("NC_UNRELATED.1\t1\t10\ttitle\n")
        tax_tsv = tmp_path / "taxonomy.tsv"
        self._write_taxonomy_tsv(tax_tsv)

        args = self._base_args(tmp_path, input=str(ra_tsv), sim_nt_index=str(nt_idx),
                                taxonomy_tsv=str(tax_tsv))
        from fillet.cli import cmd_score_simulation
        assert cmd_score_simulation(args) == 1
        assert not (tmp_path / "S1.read_assignments.simulation_reads.tsv").exists()

    def test_dedup_dropped_file_produces_tn_rows(self, tmp_path):
        ra_tsv = tmp_path / "S1.read_assignments.tsv"
        self._write_read_assignments_tsv(ra_tsv)
        nt_idx = tmp_path / "nt_accession_index.tsv.gz"
        self._write_nt_index(nt_idx)
        tax_tsv = tmp_path / "taxonomy.tsv"
        self._write_taxonomy_tsv(tax_tsv)
        dedup_dropped = tmp_path / "S1.dedup_dropped.txt"
        # A duplicate of an already-classified read's own accession -- simulates
        # a PCR duplicate of the Homo sapiens read that never reached classification.
        dedup_dropped.write_text("NC_1.1:+:500:550:dup/1\n")

        args = self._base_args(tmp_path, input=str(ra_tsv), sim_nt_index=str(nt_idx),
                                taxonomy_tsv=str(tax_tsv), sim_dedup_dropped_file=str(dedup_dropped))
        from fillet.cli import cmd_score_simulation
        assert cmd_score_simulation(args) == 0

        reads_out = tmp_path / "S1.read_assignments.simulation_reads.tsv"
        summary_out = tmp_path / "S1.read_assignments.simulation_summary.tsv"
        reads_text = reads_out.read_text()
        assert "NC_1.1:+:500:550:dup/1" in reads_text
        assert "\tTN\t" in reads_text
        summary_lines = summary_out.read_text().splitlines()
        assert summary_lines[0].split("\t")[:1] == ["taxid"]
        assert "n_TN" in summary_lines[0].split("\t")

    def test_missing_dedup_dropped_file_returns_error(self, tmp_path):
        ra_tsv = tmp_path / "S1.read_assignments.tsv"
        self._write_read_assignments_tsv(ra_tsv)
        nt_idx = tmp_path / "nt_accession_index.tsv.gz"
        self._write_nt_index(nt_idx)
        tax_tsv = tmp_path / "taxonomy.tsv"
        self._write_taxonomy_tsv(tax_tsv)

        args = self._base_args(tmp_path, input=str(ra_tsv), sim_nt_index=str(nt_idx),
                                taxonomy_tsv=str(tax_tsv),
                                sim_dedup_dropped_file=str(tmp_path / "nope.txt"))
        from fillet.cli import cmd_score_simulation
        assert cmd_score_simulation(args) == 1

    def test_simulation_metadata_written_as_tsv(self, tmp_path):
        ra_tsv = tmp_path / "S1.read_assignments.tsv"
        self._write_read_assignments_tsv(ra_tsv)
        nt_idx = tmp_path / "nt_accession_index.tsv.gz"
        self._write_nt_index(nt_idx)
        tax_tsv = tmp_path / "taxonomy.tsv"
        self._write_taxonomy_tsv(tax_tsv)
        meta_file = tmp_path / "meta.tsv"
        meta_file.write_text("damage_nick\t0.03\n")

        args = self._base_args(tmp_path, input=str(ra_tsv), sim_nt_index=str(nt_idx),
                                taxonomy_tsv=str(tax_tsv), sim_metadata_file=str(meta_file))
        from fillet.cli import cmd_score_simulation
        assert cmd_score_simulation(args) == 0

        metadata_out = tmp_path / "S1.read_assignments.simulation_metadata.tsv"
        assert metadata_out.exists()
        assert "damage_nick" in metadata_out.read_text()

    def test_malformed_simulation_metadata_returns_error(self, tmp_path):
        ra_tsv = tmp_path / "S1.read_assignments.tsv"
        self._write_read_assignments_tsv(ra_tsv)
        nt_idx = tmp_path / "nt_accession_index.tsv.gz"
        self._write_nt_index(nt_idx)
        tax_tsv = tmp_path / "taxonomy.tsv"
        self._write_taxonomy_tsv(tax_tsv)
        meta_file = tmp_path / "meta.tsv"
        meta_file.write_text("no tab on this line\n")

        args = self._base_args(tmp_path, input=str(ra_tsv), sim_nt_index=str(nt_idx),
                                taxonomy_tsv=str(tax_tsv), sim_metadata_file=str(meta_file))
        from fillet.cli import cmd_score_simulation
        assert cmd_score_simulation(args) == 1

    def test_simulation_metadata_persists_into_db_regardless_of_sample_filter(self, tmp_path):
        """Unlike read/taxon rows, metadata is run-level -- persisted whenever
        the input is a .fillet file, even without --sample scoping it."""
        from fillet.viewer_sqlite import ViewerDB
        db = tmp_path / "run.fillet"
        self._make_fillet_db(db)
        nt_idx = tmp_path / "nt_accession_index.tsv.gz"
        self._write_nt_index(nt_idx)
        tax_tsv = tmp_path / "taxonomy.tsv"
        self._write_taxonomy_tsv(tax_tsv)
        meta_file = tmp_path / "meta.tsv"
        meta_file.write_text("sim_age_bp\t13000\n")

        args = self._base_args(tmp_path, input=str(db), sim_nt_index=str(nt_idx),
                                taxonomy_tsv=str(tax_tsv), sim_metadata_file=str(meta_file))
        from fillet.cli import cmd_score_simulation
        assert cmd_score_simulation(args) == 0

        viewer = ViewerDB(db)
        assert viewer.simulation_metadata() == {"sim_age_bp": "13000"}


# ── --simulation inline pipeline hook (fired from cmd_classify, and therefore
# every metagenome/batch/bmet run too, since they all build a classify_args
# Namespace and call cmd_classify internally) ───────────────────────────────

class TestInlineSimulationScoring:
    def _assignments(self):
        from fillet.relic_lca import ReadAssignment
        common = dict(
            sample_id="S1", assigned_name="", assigned_rank="", posterior=0.0,
            entropy=0.0, reason="", n_hits_raw=1, n_hits_used=1,
            best_hit_taxid="", best_hit_name="", best_bitscore=100.0,
            best_pident=95.0, best_evalue=1e-30, best_qcov=0.9,
        )
        return [
            ReadAssignment(read_id="NC_1.1:+:1:50:a/1", assigned_taxid="9606",
                            status="assigned", **common),
            ReadAssignment(read_id="NC_2.1:+:1:50:b/1", assigned_taxid="0",
                            status="unclassified_no_hits", **common),
        ]

    def _taxonomy(self):
        from fillet.taxonomy import Taxon, Taxonomy
        return Taxonomy({
            "1": Taxon("1", "1", "no rank", "root"),
            "10": Taxon("10", "1", "genus", "Genus G"),
            "9606": Taxon("9606", "10", "species", "Homo sapiens"),
        })

    def _nt_index(self, tmp_path):
        import gzip
        p = tmp_path / "idx.tsv.gz"
        with gzip.open(p, "wt") as fh:
            fh.write("NC_1.1\t9606\t1000\ttitle\n")
        return p

    def test_writes_outputs_when_configured(self, tmp_path, capsys):
        from fillet.cli import _run_inline_simulation_scoring
        args = argparse.Namespace(
            simulation=True, sim_nt_index=str(self._nt_index(tmp_path)),
            sim_min_resolution_fraction=0.5, prefix="S1",
        )
        result = _run_inline_simulation_scoring(args, self._assignments(), self._taxonomy(), tmp_path)
        reads_out = tmp_path / "S1.simulation_reads.tsv"
        summary_out = tmp_path / "S1.simulation_summary.tsv"
        assert reads_out.exists() and summary_out.exists()
        assert "TP_exact" in reads_out.read_text()
        captured = capsys.readouterr()
        assert "Wrote:" in captured.out

        # Phase D: the return value feeds write_viewer_sqlite()'s DB
        # persistence -- must match what was written to the TSVs, not just
        # print success and discard the data.
        assert result is not None
        read_rows, taxon_rows, sim_metadata = result
        # Only NC_1.1's accession is in this fixture's nt_index (_nt_index()) --
        # NC_2.1 never resolves, so ground truth only covers the first read.
        assert {r["read_id"] for r in read_rows} == {"NC_1.1:+:1:50:a/1"}
        assert len(taxon_rows) >= 1
        # No --simulation-metadata given -- Phase F metadata is {}, not None,
        # so callers can always pass it straight to write_viewer_sqlite().
        assert sim_metadata == {}

    def test_summary_tsv_header_includes_n_tp_conservative(self, tmp_path):
        """2026-07-15: the inline --simulation classify hook has its OWN
        hardcoded summary-TSV fieldnames list (separate from cmd_score_simulation's
        standalone one) -- must independently include the new field too, or it
        would be silently dropped here even after the standalone path was fixed."""
        from fillet.cli import _run_inline_simulation_scoring
        args = argparse.Namespace(
            simulation=True, sim_nt_index=str(self._nt_index(tmp_path)),
            sim_min_resolution_fraction=0.5, prefix="S1",
        )
        _run_inline_simulation_scoring(args, self._assignments(), self._taxonomy(), tmp_path)
        summary_out = tmp_path / "S1.simulation_summary.tsv"
        header = summary_out.read_text().splitlines()[0].split("\t")
        assert "n_TP_conservative" in header

    def test_missing_nt_index_warns_and_skips_without_crashing(self, tmp_path, capsys):
        from fillet.cli import _run_inline_simulation_scoring
        args = argparse.Namespace(
            simulation=True, sim_nt_index=None, sim_min_resolution_fraction=0.5, prefix="S1",
        )
        result = _run_inline_simulation_scoring(args, self._assignments(), self._taxonomy(), tmp_path)
        assert not (tmp_path / "S1.simulation_reads.tsv").exists()
        assert result is None
        captured = capsys.readouterr()
        assert "WARNING" in captured.err
        assert "--simulation-nt-index" in captured.err

    def test_unresolvable_ground_truth_warns_and_skips_without_crashing(self, tmp_path, capsys):
        import gzip
        from fillet.cli import _run_inline_simulation_scoring
        empty_idx = tmp_path / "empty.tsv.gz"
        with gzip.open(empty_idx, "wt") as fh:
            fh.write("NC_UNRELATED.1\t1\t10\ttitle\n")
        args = argparse.Namespace(
            simulation=True, sim_nt_index=str(empty_idx),
            sim_min_resolution_fraction=0.5, prefix="S1",
        )
        result = _run_inline_simulation_scoring(args, self._assignments(), self._taxonomy(), tmp_path)
        assert not (tmp_path / "S1.simulation_reads.tsv").exists()
        assert result is None
        captured = capsys.readouterr()
        assert "WARNING" in captured.err
        assert "scoring skipped for S1" in captured.err

    def test_dedup_dropped_path_produces_tn_row(self, tmp_path, capsys):
        # A duplicate read of the already-classified Homo sapiens read, dropped
        # at dedup before ever reaching `assignments` -- must score TN, not
        # UNCLASSIFIED, once sim_dedup_dropped_path is supplied.
        from fillet.cli import _run_inline_simulation_scoring
        dedup_dropped = tmp_path / "S1.dedup_dropped.txt"
        dedup_dropped.write_text("NC_1.1:+:900:950:dup/1\n")
        args = argparse.Namespace(
            simulation=True, sim_nt_index=str(self._nt_index(tmp_path)),
            sim_min_resolution_fraction=0.5, prefix="S1",
            sim_dedup_dropped_path=str(dedup_dropped),
        )
        _run_inline_simulation_scoring(args, self._assignments(), self._taxonomy(), tmp_path)
        reads_text = (tmp_path / "S1.simulation_reads.tsv").read_text()
        assert "NC_1.1:+:900:950:dup/1" in reads_text
        assert "\tTN\t" in reads_text
        summary_header = (tmp_path / "S1.simulation_summary.tsv").read_text().splitlines()[0]
        assert "n_TN" in summary_header.split("\t")

    def test_missing_dedup_dropped_path_warns_but_still_writes_normal_output(self, tmp_path, capsys):
        # A best-effort gap (e.g. stale path from an interrupted run) must not
        # abort the whole --simulation scoring pass -- only TN accounting is lost.
        from fillet.cli import _run_inline_simulation_scoring
        args = argparse.Namespace(
            simulation=True, sim_nt_index=str(self._nt_index(tmp_path)),
            sim_min_resolution_fraction=0.5, prefix="S1",
            sim_dedup_dropped_path=str(tmp_path / "nonexistent.dedup_dropped.txt"),
        )
        _run_inline_simulation_scoring(args, self._assignments(), self._taxonomy(), tmp_path)
        assert (tmp_path / "S1.simulation_reads.tsv").exists()
        captured = capsys.readouterr()
        assert "WARNING" in captured.err
        assert "could not incorporate dedup-dropped reads" in captured.err
        assert "TP_exact" in (tmp_path / "S1.simulation_reads.tsv").read_text()

    def test_no_dedup_dropped_path_attribute_at_all_is_backward_compatible(self, tmp_path):
        # Namespaces built before Phase C (no sim_dedup_dropped_path attribute)
        # must behave exactly as before -- getattr(..., None) fallback.
        from fillet.cli import _run_inline_simulation_scoring
        args = argparse.Namespace(
            simulation=True, sim_nt_index=str(self._nt_index(tmp_path)),
            sim_min_resolution_fraction=0.5, prefix="S1",
        )
        _run_inline_simulation_scoring(args, self._assignments(), self._taxonomy(), tmp_path)
        assert (tmp_path / "S1.simulation_reads.tsv").exists()

    def test_simulation_metadata_file_parsed_written_and_returned(self, tmp_path, capsys):
        """Phase F: --simulation-metadata is parsed, written to its own sidecar
        TSV, and threaded through the return value for DB persistence."""
        from fillet.cli import _run_inline_simulation_scoring
        meta_file = tmp_path / "meta.tsv"
        meta_file.write_text("sim_tool\tgargammel+ART\nsim_age_bp\t20000\n")
        args = argparse.Namespace(
            simulation=True, sim_nt_index=str(self._nt_index(tmp_path)),
            sim_min_resolution_fraction=0.5, prefix="S1",
            sim_metadata_file=str(meta_file),
        )
        result = _run_inline_simulation_scoring(args, self._assignments(), self._taxonomy(), tmp_path)
        assert result is not None
        _read_rows, _taxon_rows, sim_metadata = result
        assert sim_metadata == {"sim_tool": "gargammel+ART", "sim_age_bp": "20000"}

        metadata_out = tmp_path / "S1.simulation_metadata.tsv"
        assert metadata_out.exists()
        metadata_lines = metadata_out.read_text().splitlines()
        assert metadata_lines[0].split("\t") == ["key", "label", "value"]
        assert any("gargammel+ART" in line for line in metadata_lines)
        captured = capsys.readouterr()
        assert "S1.simulation_metadata.tsv" in captured.out

    def test_missing_simulation_metadata_file_warns_but_still_scores(self, tmp_path, capsys):
        from fillet.cli import _run_inline_simulation_scoring
        args = argparse.Namespace(
            simulation=True, sim_nt_index=str(self._nt_index(tmp_path)),
            sim_min_resolution_fraction=0.5, prefix="S1",
            sim_metadata_file=str(tmp_path / "nope.tsv"),
        )
        result = _run_inline_simulation_scoring(args, self._assignments(), self._taxonomy(), tmp_path)
        assert result is not None
        _read_rows, _taxon_rows, sim_metadata = result
        assert sim_metadata == {}
        assert (tmp_path / "S1.simulation_reads.tsv").exists()
        captured = capsys.readouterr()
        assert "WARNING" in captured.err
        assert "--simulation-metadata" in captured.err

    def test_no_simulation_metadata_attribute_at_all_is_backward_compatible(self, tmp_path):
        # Namespaces built before Phase F (no sim_metadata_file attribute)
        # must behave exactly as before -- getattr(..., None) fallback.
        from fillet.cli import _run_inline_simulation_scoring
        args = argparse.Namespace(
            simulation=True, sim_nt_index=str(self._nt_index(tmp_path)),
            sim_min_resolution_fraction=0.5, prefix="S1",
        )
        result = _run_inline_simulation_scoring(args, self._assignments(), self._taxonomy(), tmp_path)
        assert result is not None
        assert result[2] == {}
        assert not (tmp_path / "S1.simulation_metadata.tsv").exists()


class TestSimulationCliFlagParsing:
    """--simulation / --simulation-nt-index / --simulation-min-resolution-fraction
    parse with the expected dest names on every subcommand that gets them."""

    @pytest.mark.parametrize("subcmd,extra", [
        ("classify", ["--input", "x", "--outdir", "y", "--nodes", "z", "--names", "w"]),
        ("metagenome", ["--outdir", "y", "--sample-id", "s1", "--nodes", "z", "--names", "w"]),
        ("batch", ["--metadata", "x", "--outdir", "y", "--nodes", "z", "--names", "w"]),
        ("batch-metagenome", ["--samples", "x", "--shared-db-dir", "d",
                              "--nodes", "z", "--names", "w"]),
    ])
    def test_simulation_flags_parse_with_expected_dests(self, subcmd, extra):
        from fillet.cli import build_parser
        parser = build_parser()
        ns = parser.parse_args([
            subcmd, *extra,
            "--simulation", "--simulation-nt-index", "idx.tsv.gz",
            "--simulation-ground-truth-manifest", "manifest.csv",
            "--simulation-min-resolution-fraction", "0.7",
            "--simulation-metadata", "meta.tsv",
        ])
        assert ns.simulation is True
        assert ns.sim_nt_index == "idx.tsv.gz"
        assert ns.sim_manifest == "manifest.csv"
        assert ns.sim_min_resolution_fraction == 0.7
        assert ns.sim_metadata_file == "meta.tsv"

    def test_simulation_defaults_off(self):
        from fillet.cli import build_parser
        parser = build_parser()
        ns = parser.parse_args(["classify", "--input", "x", "--outdir", "y", "--nodes", "z", "--names", "w"])
        assert ns.simulation is False
        assert ns.sim_nt_index is None
        assert ns.sim_manifest is None
        assert ns.sim_min_resolution_fraction == 0.5
        assert ns.sim_metadata_file is None

    def test_score_simulation_has_simulation_metadata_flag(self):
        from fillet.cli import build_parser
        parser = build_parser()
        ns = parser.parse_args([
            "score-simulation", "in.tsv", "--nt-index", "idx.tsv.gz",
            "--taxonomy-tsv", "tax.tsv", "--simulation-metadata", "meta.tsv",
        ])
        assert ns.sim_metadata_file == "meta.tsv"

    def test_score_simulation_has_manifest_flag_and_nt_index_is_optional(self):
        """--nt-index used to be required=True; a ground-truth manifest is
        now an equally-valid alternative resolution source, so parsing
        --manifest alone (with no --nt-index at all) must succeed at the
        argparse level -- cmd_score_simulation itself enforces the real
        at-least-one-of-{--nt-index,--manifest} requirement."""
        from fillet.cli import build_parser
        parser = build_parser()
        ns = parser.parse_args([
            "score-simulation", "in.tsv", "--manifest", "manifest.csv",
            "--taxonomy-tsv", "tax.tsv",
        ])
        assert ns.sim_manifest == "manifest.csv"
        assert ns.sim_nt_index is None

    def test_cli_forwards_sim_metadata_file_to_each_pipeline_entry_point(self):
        """cmd_batch/cmd_metagenome/cmd_batch_metagenome must each forward
        sim_metadata_file=getattr(args, "sim_metadata_file", None) into their
        respective run_*_pipeline(...) call -- caught as a real gap while
        wiring Phase F: run_batch_pipeline/run_metagenome_pipeline/
        run_batch_metagenome_pipeline all gained a sim_metadata_file
        PARAMETER, but the CLI's own call sites weren't passing a value into
        it at all, so --simulation-metadata was silently inert everywhere
        except direct `fillet classify` use."""
        import ast
        import inspect
        import fillet.cli as cli_mod

        source = inspect.getsource(cli_mod)
        tree = ast.parse(source)
        target_fns = {"run_batch_pipeline", "run_pipeline", "run_batch_metagenome_pipeline"}
        call_sites = [
            node for node in ast.walk(tree)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id in target_fns
        ]
        assert len(call_sites) >= 3, (
            f"expected >=3 pipeline-entry-point call sites in cli.py, found {len(call_sites)}"
        )
        for call in call_sites:
            kwarg_names = {kw.arg for kw in call.keywords}
            assert "sim_metadata_file" in kwarg_names, (
                f"{call.func.id} call at cli.py:{call.lineno} is missing "
                "sim_metadata_file=getattr(args, \"sim_metadata_file\", None)"
            )

    def test_cli_forwards_sim_manifest_to_each_pipeline_entry_point(self):
        """Same forwarding-gap regression class as sim_metadata_file above,
        checked up front this time rather than after the fact: cmd_batch/
        cmd_metagenome/cmd_batch_metagenome must each pass
        sim_manifest=getattr(args, "sim_manifest", None) into their
        respective run_*_pipeline(...) call, or --simulation-ground-truth-
        manifest would be silently inert everywhere except direct
        `fillet classify` use."""
        import ast
        import inspect
        import fillet.cli as cli_mod

        source = inspect.getsource(cli_mod)
        tree = ast.parse(source)
        target_fns = {"run_batch_pipeline", "run_pipeline", "run_batch_metagenome_pipeline"}
        call_sites = [
            node for node in ast.walk(tree)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id in target_fns
        ]
        assert len(call_sites) >= 3, (
            f"expected >=3 pipeline-entry-point call sites in cli.py, found {len(call_sites)}"
        )
        for call in call_sites:
            kwarg_names = {kw.arg for kw in call.keywords}
            assert "sim_manifest" in kwarg_names, (
                f"{call.func.id} call at cli.py:{call.lineno} is missing "
                "sim_manifest=getattr(args, \"sim_manifest\", None)"
            )


class TestBenchmarkCliFlagParsing:
    """Benchmark Mode Phase A wired --benchmark/--benchmark-output into
    `fillet batch` (per-top-level-phase granularity); Phase E (stretch,
    2026-07) added `fillet classify` (coarse: read+classify /
    summarize+deconvolve / write-reports steps, see cmd_classify), `fillet
    metagenome` (also coarse), and `fillet batch-metagenome` (mixed
    granularity -- see add_benchmark_args()'s docstring in cli.py for the
    concurrency-safety reasoning behind Phase 3's coarse tracking)."""

    def test_benchmark_flags_parse_on_batch(self):
        from fillet.cli import build_parser
        parser = build_parser()
        ns = parser.parse_args([
            "batch", "--metadata", "x", "--outdir", "y", "--nodes", "z",
            "--benchmark", "--benchmark-output", "bench.csv",
        ])
        assert ns.benchmark is True
        assert ns.benchmark_output == "bench.csv"

    def test_benchmark_defaults_off_on_batch(self):
        from fillet.cli import build_parser
        parser = build_parser()
        ns = parser.parse_args(["batch", "--metadata", "x", "--outdir", "y", "--nodes", "z"])
        assert ns.benchmark is False
        assert ns.benchmark_output is None

    def test_benchmark_flags_parse_on_classify(self):
        from fillet.cli import build_parser
        parser = build_parser()
        ns = parser.parse_args([
            "classify", "--input", "x", "--outdir", "y", "--nodes", "z", "--names", "w",
            "--benchmark", "--benchmark-output", "bench.csv",
        ])
        assert ns.benchmark is True
        assert ns.benchmark_output == "bench.csv"

    def test_benchmark_defaults_off_on_classify(self):
        from fillet.cli import build_parser
        parser = build_parser()
        ns = parser.parse_args([
            "classify", "--input", "x", "--outdir", "y", "--nodes", "z", "--names", "w",
        ])
        assert ns.benchmark is False
        assert ns.benchmark_output is None

    def test_benchmark_flags_parse_on_metagenome(self):
        from fillet.cli import build_parser
        parser = build_parser()
        ns = parser.parse_args([
            "metagenome", "--outdir", "y", "--sample-id", "s1", "--nodes", "z", "--names", "w",
            "--benchmark", "--benchmark-output", "bench.csv",
        ])
        assert ns.benchmark is True
        assert ns.benchmark_output == "bench.csv"

    def test_benchmark_defaults_off_on_metagenome(self):
        from fillet.cli import build_parser
        parser = build_parser()
        ns = parser.parse_args([
            "metagenome", "--outdir", "y", "--sample-id", "s1", "--nodes", "z", "--names", "w",
        ])
        assert ns.benchmark is False
        assert ns.benchmark_output is None

    def test_benchmark_flags_parse_on_batch_metagenome(self):
        # Phase E stretch scope, now wired (2026-07-14): Phase 1 (screening)
        # and Phase 2 (per-group shared-DB build) are sequential and get real
        # step-level tracking; Phase 3 (align+classify) runs concurrently via
        # ThreadPoolExecutor and is tracked as ONE coarse step instead (see
        # run_batch_metagenome_pipeline's own docstring/comments).
        from fillet.cli import build_parser
        parser = build_parser()
        ns = parser.parse_args([
            "batch-metagenome", "--samples", "x", "--shared-db-dir", "d",
            "--nodes", "z", "--names", "w",
            "--benchmark", "--benchmark-output", "bench.csv",
        ])
        assert ns.benchmark is True
        assert ns.benchmark_output == "bench.csv"

    def test_benchmark_defaults_off_on_batch_metagenome(self):
        from fillet.cli import build_parser
        parser = build_parser()
        ns = parser.parse_args([
            "batch-metagenome", "--samples", "x", "--shared-db-dir", "d",
            "--nodes", "z", "--names", "w",
        ])
        assert ns.benchmark is False
        assert ns.benchmark_output is None


class TestClassifyBenchmarkModePhaseE:
    """Phase E (stretch): cmd_classify's own --benchmark support. Static
    source checks mirroring test_batch.py's benchmark-wiring regression
    tests -- a heavy full end-to-end classify invocation (real BLAST hits,
    taxonomy dump, acc2taxid, etc.) is disproportionate to what's a
    mechanical 'is the tracker created/stepped/finalized at the right
    points' check."""

    def test_tracker_only_created_when_benchmark_flag_is_set(self):
        import inspect
        import fillet.cli as cli_mod

        source = inspect.getsource(cli_mod.cmd_classify)
        assert 'getattr(args, "benchmark", False)' in source, (
            "cmd_classify must gate ResourceTracker creation on args.benchmark "
            "-- internal callers (run_metagenome_pipeline's constructed "
            "classify_args Namespace) never set benchmark=True, so an "
            "ungated tracker would start polling on every classify call"
        )

    def test_at_least_two_start_step_boundaries(self):
        import inspect
        import fillet.cli as cli_mod

        source = inspect.getsource(cli_mod.cmd_classify)
        assert source.count("tracker.start_step(") >= 2, (
            "expected >=2 tracker.start_step(...) phase boundaries in cmd_classify "
            "(read+classify / summarize+deconvolve / write-reports)"
        )

    def test_finalize_called_at_normal_completion_and_every_raise_site(self):
        import ast
        import inspect
        import fillet.cli as cli_mod

        source = inspect.getsource(cli_mod.cmd_classify)
        tree = ast.parse(source)

        def _calls_finalize(stmt):
            return (
                isinstance(stmt, ast.Expr)
                and isinstance(stmt.value, ast.Call)
                and isinstance(stmt.value.func, ast.Name)
                and stmt.value.func.id == "finalize_benchmark_tracker"
            )

        raise_count = 0
        finalized_before_raise = 0

        class _Visitor(ast.NodeVisitor):
            def visit(self, node):
                for body in (getattr(node, "body", None), getattr(node, "orelse", None)):
                    if not isinstance(body, list):
                        continue
                    for i, stmt in enumerate(body):
                        if isinstance(stmt, ast.Raise):
                            nonlocal raise_count
                            raise_count += 1
                            prev = body[i - 1] if i > 0 else None
                            if prev is not None and _calls_finalize(prev):
                                nonlocal finalized_before_raise
                                finalized_before_raise += 1
                super().generic_visit(node)

        _Visitor().visit(tree)
        assert raise_count >= 2, f"expected >=2 raise statements, found {raise_count}"
        assert finalized_before_raise == raise_count, (
            f"{raise_count - finalized_before_raise} of {raise_count} raise "
            "statement(s) in cmd_classify are not preceded by a call to "
            "finalize_benchmark_tracker(...) -- benchmark output would be "
            "silently lost on that exit path"
        )
        assert source.count("finalize_benchmark_tracker(tracker, outdir, benchmark_output, verbose)") == raise_count + 1, (
            "expected one finalize_benchmark_tracker(...) call per raise site "
            "plus exactly one more at normal completion"
        )

    def test_end_to_end_writes_benchmark_csv_and_summary(self, tmp_path, monkeypatch):
        """A real (if minimal) `fillet classify --benchmark` run must produce
        benchmark.csv + benchmark_summary.csv + benchmark_context.json
        alongside the usual outputs."""
        import fillet.cli as cli_mod
        from fillet.cli import build_parser

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text(
            "1\t|\t1\t|\tno rank\t|\n"
            "9606\t|\t1\t|\tspecies\t|\n"
        )
        names = tmp_path / "names.dmp"
        names.write_text(
            "1\t|\troot\t|\t\t|\tscientific name\t|\n"
            "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n"
        )
        acc2taxid = tmp_path / "acc2taxid.tsv"
        acc2taxid.write_text("ACC1\t9606\n")
        blast_hits = tmp_path / "hits.tsv"
        blast_hits.write_text(
            "read1\tACC1\t100.0\t50\t0\t0\t1\t50\t1\t50\t1e-30\t95.0\n"
        )
        outdir = tmp_path / "out"

        parser = build_parser()
        args = parser.parse_args([
            "classify", "--input", str(blast_hits), "--outdir", str(outdir),
            "--nodes", str(nodes), "--names", str(names),
            "--acc2taxid", str(acc2taxid),
            "--no-viewer", "--no-deconvolve", "--no-supplementary-report",
            "--no-damage-plots", "--em-iterations", "0",
            "--benchmark",
        ])
        rc = cli_mod.cmd_classify(args)
        assert rc == 0
        assert (outdir / "Benchmarks" / "benchmark.csv").exists()
        assert (outdir / "Benchmarks" / "benchmark_summary.csv").exists()
        assert (outdir / "Benchmarks" / "benchmark_context.json").exists()

    def test_end_to_end_no_benchmark_files_when_flag_not_set(self, tmp_path):
        import fillet.cli as cli_mod
        from fillet.cli import build_parser

        nodes = tmp_path / "nodes.dmp"
        nodes.write_text(
            "1\t|\t1\t|\tno rank\t|\n"
            "9606\t|\t1\t|\tspecies\t|\n"
        )
        names = tmp_path / "names.dmp"
        names.write_text(
            "1\t|\troot\t|\t\t|\tscientific name\t|\n"
            "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n"
        )
        acc2taxid = tmp_path / "acc2taxid.tsv"
        acc2taxid.write_text("ACC1\t9606\n")
        blast_hits = tmp_path / "hits.tsv"
        blast_hits.write_text(
            "read1\tACC1\t100.0\t50\t0\t0\t1\t50\t1\t50\t1e-30\t95.0\n"
        )
        outdir = tmp_path / "out"

        parser = build_parser()
        args = parser.parse_args([
            "classify", "--input", str(blast_hits), "--outdir", str(outdir),
            "--nodes", str(nodes), "--names", str(names),
            "--acc2taxid", str(acc2taxid),
            "--no-viewer", "--no-deconvolve", "--no-supplementary-report",
            "--no-damage-plots", "--em-iterations", "0",
        ])
        rc = cli_mod.cmd_classify(args)
        assert rc == 0
        assert not (outdir / "benchmark.csv").exists()


class TestMetagenomeBenchmarkModePhaseE:
    """Phase E (stretch) originally gave cmd_metagenome its own bespoke
    ResourceTracker + stage_callback + try/finally, mirroring cmd_classify.
    Pipeline/TUI unification Phase B (2026-07-14, 'full parity' scope) routed
    cmd_metagenome through the shared run_pipeline() engine instead (the same
    one `fillet batch` uses) -- that engine already owns ResourceTracker
    construction/stepping/finalization internally (with strictly finer
    per-phase granularity than cmd_metagenome's old coarse single-step
    version), so cmd_metagenome's own bespoke tracker code was deleted
    entirely. These tests now check the actual current contract: --benchmark/
    --benchmark-output are forwarded into run_pipeline(...), and the
    confirmation prompt still gates whether run_pipeline (and therefore any
    tracker) runs at all."""

    def test_cmd_metagenome_has_no_bespoke_tracker_code_left(self):
        """The old bespoke ResourceTracker/_bench_stage_cb wiring must be
        fully gone -- if it reappeared, run_pipeline's own tracker and
        cmd_metagenome's old one could double-track or fight over stdout."""
        import inspect
        import fillet.cli as cli_mod

        source = inspect.getsource(cli_mod.cmd_metagenome)
        assert "ResourceTracker(" not in source
        assert "_bench_stage_cb" not in source
        assert "run_metagenome_pipeline" not in source

    def test_benchmark_flags_forwarded_to_run_pipeline(self, tmp_path):
        import fillet.cli as cli_mod
        from fillet.cli import build_parser

        captured = {}

        def fake_run_pipeline(samples, **kwargs):
            captured.update(kwargs)
            return {}

        query = tmp_path / "reads.fasta"
        query.write_text(">read1\nACGT\n")
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
        outdir = tmp_path / "out"

        parser = build_parser()
        args = parser.parse_args([
            "metagenome", "--query", str(query), "--sample-id", "s1",
            "--outdir", str(outdir), "--nodes", str(nodes), "--yes",
            "--benchmark", "--benchmark-output", str(tmp_path / "bench.csv"),
        ])
        with patch("fillet.batch.run_pipeline", fake_run_pipeline):
            rc = cli_mod.cmd_metagenome(args)
        assert rc == 0
        assert captured["benchmark"] is True
        assert captured["benchmark_output"] == str(tmp_path / "bench.csv")

    def test_benchmark_defaults_off_when_flag_not_set(self, tmp_path):
        import fillet.cli as cli_mod
        from fillet.cli import build_parser

        captured = {}

        def fake_run_pipeline(samples, **kwargs):
            captured.update(kwargs)
            return {}

        query = tmp_path / "reads.fasta"
        query.write_text(">read1\nACGT\n")
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
        outdir = tmp_path / "out"

        parser = build_parser()
        args = parser.parse_args([
            "metagenome", "--query", str(query), "--sample-id", "s1",
            "--outdir", str(outdir), "--nodes", str(nodes), "--yes",
        ])
        with patch("fillet.batch.run_pipeline", fake_run_pipeline):
            rc = cli_mod.cmd_metagenome(args)
        assert rc == 0
        assert captured["benchmark"] is False
        assert captured["benchmark_output"] is None

    def test_end_to_end_writes_benchmark_csv_when_flag_set(self, tmp_path):
        """A real (mocked-at-run_metagenome_pipeline-only) `fillet metagenome
        --benchmark` run must produce benchmark.csv/summary/context, now
        written by run_pipeline's own tracker rather than cmd_metagenome's."""
        import fillet.batch as batch_mod
        import fillet.metagenome as metagenome_mod
        import fillet.cli as cli_mod
        from fillet.cli import build_parser

        def _fake_pipeline(**kwargs):
            return {"library_id": kwargs.get("sample_id")}

        query = tmp_path / "reads.fasta"
        query.write_text(">read1\nACGT\n")
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
        outdir = tmp_path / "out"

        parser = build_parser()
        args = parser.parse_args([
            "metagenome", "--query", str(query), "--sample-id", "s1",
            "--outdir", str(outdir), "--nodes", str(nodes), "--yes",
            "--benchmark",
        ])
        with patch.object(metagenome_mod, "run_metagenome_pipeline", _fake_pipeline):
            rc = cli_mod.cmd_metagenome(args)
        assert rc == 0
        assert (outdir / "Benchmarks" / "benchmark.csv").exists()
        assert (outdir / "Benchmarks" / "benchmark_summary.csv").exists()
        assert (outdir / "Benchmarks" / "benchmark_context.json").exists()

    def test_end_to_end_no_benchmark_files_when_flag_not_set(self, tmp_path):
        import fillet.batch as batch_mod
        import fillet.metagenome as metagenome_mod
        import fillet.cli as cli_mod
        from fillet.cli import build_parser

        def _fake_pipeline(**kwargs):
            return {"library_id": kwargs.get("sample_id")}

        query = tmp_path / "reads.fasta"
        query.write_text(">read1\nACGT\n")
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
        outdir = tmp_path / "out"

        parser = build_parser()
        args = parser.parse_args([
            "metagenome", "--query", str(query), "--sample-id", "s1",
            "--outdir", str(outdir), "--nodes", str(nodes), "--yes",
        ])
        with patch.object(metagenome_mod, "run_metagenome_pipeline", _fake_pipeline):
            rc = cli_mod.cmd_metagenome(args)
        assert rc == 0
        assert not (outdir / "benchmark.csv").exists()

    def test_finalize_called_even_when_pipeline_raises(self, tmp_path):
        """run_pipeline's own _finalize_benchmark_tracker-before-every-raise
        guarantee (see test_batch.py's TestBenchmarkTrackerFinalizedOnEvery
        ExitPath) must hold end-to-end through cmd_metagenome too."""
        import fillet.batch as batch_mod
        import fillet.metagenome as metagenome_mod
        import fillet.cli as cli_mod
        from fillet.cli import build_parser

        def _failing_pipeline(**kwargs):
            raise RuntimeError("simulated pipeline failure")

        query = tmp_path / "reads.fasta"
        query.write_text(">read1\nACGT\n")
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
        outdir = tmp_path / "out"

        parser = build_parser()
        args = parser.parse_args([
            "metagenome", "--query", str(query), "--sample-id", "s1",
            "--outdir", str(outdir), "--nodes", str(nodes), "--yes",
            "--benchmark",
        ])
        with patch.object(metagenome_mod, "run_metagenome_pipeline", _failing_pipeline):
            with pytest.raises(RuntimeError, match="simulated pipeline failure"):
                cli_mod.cmd_metagenome(args)
        assert (outdir / "Benchmarks" / "benchmark.csv").exists(), (
            "benchmark output must still be written when the pipeline raises"
        )

    def test_tracker_creation_gated_behind_the_confirmation_prompt(self):
        """Independent adversarial verification (pre-Phase-B) found a real
        gap: an earlier version created the ResourceTracker (and started its
        live sampler thread) BEFORE the "Proceed? [Y/n]" prompt, so declining
        silently discarded an already-started tracker/thread with no
        benchmark output ever written. Now that run_pipeline (not
        cmd_metagenome) owns tracker creation, the equivalent guarantee is
        structural: run_pipeline must not even be called until after the
        prompt returns -- checked statically since the prompt's `return 1`
        already makes this true by construction."""
        import inspect
        import fillet.cli as cli_mod

        source = inspect.getsource(cli_mod.cmd_metagenome)
        prompt_idx = source.index('input("  Proceed? [Y/n]: ")')
        run_pipeline_idx = source.index("run_pipeline(\n")
        assert run_pipeline_idx > prompt_idx, (
            "run_pipeline(...) (which owns ResourceTracker construction) must be "
            "called after the confirmation prompt, not before it -- otherwise "
            "declining the prompt could run the pipeline anyway"
        )

    def test_declining_the_prompt_never_calls_run_pipeline(self, tmp_path):
        """The behavioral regression test for the gap above: declining the
        prompt must mean run_pipeline (and therefore any ResourceTracker) is
        never invoked at all."""
        import fillet.cli as cli_mod
        from fillet.cli import build_parser

        def _fail_if_called(samples, **kwargs):
            pytest.fail("run_pipeline must not be called when the prompt is declined")

        query = tmp_path / "reads.fasta"
        query.write_text(">read1\nACGT\n")
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
        outdir = tmp_path / "out"

        parser = build_parser()
        args = parser.parse_args([
            "metagenome", "--query", str(query), "--sample-id", "s1",
            "--outdir", str(outdir), "--nodes", str(nodes),
            "--benchmark",
        ])
        with patch("builtins.input", lambda *_a, **_k: "n"):
            with patch("fillet.batch.run_pipeline", _fail_if_called):
                rc = cli_mod.cmd_metagenome(args)
        assert rc == 1
