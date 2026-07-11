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
        for d in ("Libraries", "RunData", "Analyses", "Metadata", "Comparisons"):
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
        for d in ("Libraries", "RunData", "Analyses", "Metadata", "Comparisons"):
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
            ("S1:r2", "r2", "S1", "", "", "", 0.0, 1.0, "no_hits", "no_blast_hits", 80, "TTTT", "{}"),
            ("S1:r3", "r3", "S1", "", "", "", 0.0, 1.0, "em_demoted", "low_posterior", 90, "CCCC", "{}"),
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
