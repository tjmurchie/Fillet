"""Tests for fillet.versions and viewer_sqlite pipeline provenance features."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict
from unittest.mock import MagicMock

import pytest


# ── versions.py ──────────────────────────────────────────────────────────────

class TestCollectVersions:
    def test_returns_dict(self):
        from fillet.versions import collect_versions
        v = collect_versions()
        assert isinstance(v, dict)

    def test_fillet_key_present(self):
        from fillet.versions import collect_versions
        v = collect_versions()
        assert "fillet" in v
        assert v["fillet"]["version"] != ""

    def test_python_key_present(self):
        from fillet.versions import collect_versions
        v = collect_versions()
        assert "python" in v
        assert "3." in v["python"]["version"]

    def test_external_tools_present(self):
        from fillet.versions import collect_versions
        v = collect_versions()
        for tool in ("lastal", "fastp", "blastdbcmd"):
            assert tool in v, f"Missing tool key: {tool}"

    def test_nodes_dmp_triggers_ncbi_taxonomy(self, tmp_path):
        nodes = tmp_path / "nodes.dmp"
        nodes.write_text("1\t|\t1\t|\tno rank\t|\n")
        from fillet.versions import collect_versions
        v = collect_versions(nodes_dmp_path=nodes)
        assert "ncbi_taxonomy" in v
        assert v["ncbi_taxonomy"]["version"] != ""


class TestVersionsAsRows:
    def test_rows_have_required_keys(self):
        from fillet.versions import collect_versions, versions_as_rows
        v = collect_versions()
        rows = versions_as_rows(v)
        assert len(rows) > 0
        for row in rows:
            assert "component" in row
            assert "version" in row
            assert "path" in row
            assert "notes" in row


class TestVersionsAsTsv:
    def test_tsv_has_header(self):
        from fillet.versions import collect_versions, versions_as_tsv
        v = collect_versions()
        tsv = versions_as_tsv(v)
        assert tsv.startswith("component\tversion\tpath\tnotes\n")

    def test_tsv_contains_fillet(self):
        from fillet.versions import collect_versions, versions_as_tsv
        v = collect_versions()
        tsv = versions_as_tsv(v)
        assert "fillet" in tsv


class TestParseVersionLine:
    """2026-07-10 audit finding: the version-extraction regex required a
    decimal point (\\d+\\.\\d+), so LAST's own version scheme -- a bare
    integer build number, e.g. "lastal 1650" -- never matched and fell back
    to returning the ENTIRE raw string. Confirmed via direct repro against
    the real installed `lastal --version`/`blastdbcmd --version` before
    fixing: the generated methods-section paragraph read "Sequence
    alignment used LAST vlastal 1650." instead of "...LAST v1650."."""

    def test_dotted_version_still_matches(self):
        from fillet.versions import _parse_version_line
        assert _parse_version_line("KrakenUniq version 1.0.4") == "1.0.4"

    def test_dotless_build_number_matches(self):
        from fillet.versions import _parse_version_line
        assert _parse_version_line("lastal 1650") == "1650"

    def test_plus_suffixed_version_matches(self):
        # The trailing \b word-boundary means a "+"-only suffix (no word
        # char after it) doesn't get captured -- matches real, unchanged
        # behavior for blastdbcmd's real "2.16.0+" version string.
        from fillet.versions import _parse_version_line
        assert _parse_version_line("blastdbcmd: 2.16.0+") == "2.16.0"

    def test_no_digits_falls_back_to_raw_text(self):
        from fillet.versions import _parse_version_line
        assert _parse_version_line("USAGE") == "USAGE"

    def test_none_input_returns_none(self):
        from fillet.versions import _parse_version_line
        assert _parse_version_line(None) is None

    def test_v_prefixed_version_glued_to_digits_keeps_leading_digit(self):
        """Discovered while adding regression coverage for the M15 seqkit
        fix: seqkit's real output is "seqkit v2.9.0" -- the "v" is glued
        directly to the digits with no space, so the old regex's leading
        \\b couldn't fire between "v" and "2" (both are \\w) and silently
        dropped the leading "2", parsing it as "9.0" instead of "2.9.0".
        Confirmed via direct repro against the real installed seqkit before
        fixing."""
        from fillet.versions import _parse_version_line
        assert _parse_version_line("seqkit v2.9.0") == "2.9.0"


class TestLooksLikeVersion:
    def test_digit_leading_string_is_a_version(self):
        from fillet.versions import _looks_like_version
        assert _looks_like_version("2.16.0") is True
        assert _looks_like_version("1650") is True

    def test_usage_banner_is_not_a_version(self):
        from fillet.versions import _looks_like_version
        assert _looks_like_version("USAGE") is False

    def test_none_or_empty_is_not_a_version(self):
        from fillet.versions import _looks_like_version
        assert _looks_like_version(None) is False
        assert _looks_like_version("") is False


class TestToolVersionFlagFallback:
    """2026-07-10 audit finding: _tool_version tried --version then -v, but
    BLAST+ tools (blastdbcmd/blastn) only understand the single-dash
    -version flag -- --version prints a USAGE banner (non-empty output, so
    the old "if not raw" fallback check never triggered) that got
    misparsed as the literal string "USAGE". Confirmed via direct repro:
    real `blastdbcmd --version` returns a USAGE dump; real `blastdbcmd
    -version` returns "2.16.0+"."""

    def test_prefers_first_flag_that_looks_like_a_version(self, monkeypatch):
        import shutil as _shutil
        from fillet import versions as versions_mod
        monkeypatch.setattr(_shutil, "which", lambda name: "/usr/bin/" + name)

        def fake_run(cmd):
            if cmd[1] == "--version":
                return "fastp 1.3.3"
            return None
        monkeypatch.setattr(versions_mod, "_run_version", fake_run)
        ver, path = versions_mod._tool_version("fastp")
        assert ver == "1.3.3"

    def test_falls_through_to_single_dash_version_flag(self, monkeypatch):
        import shutil as _shutil
        from fillet import versions as versions_mod
        monkeypatch.setattr(_shutil, "which", lambda name: "/usr/bin/blastdbcmd")

        def fake_run(cmd):
            if cmd[1] == "--version":
                return "USAGE"  # BLAST+'s real behavior for the wrong flag
            if cmd[1] == "-version":
                return "blastdbcmd: 2.16.0+"
            return None
        monkeypatch.setattr(versions_mod, "_run_version", fake_run)
        ver, path = versions_mod._tool_version("blastdbcmd")
        assert ver == "2.16.0"

    def test_returns_not_found_when_binary_missing(self, monkeypatch):
        import shutil as _shutil
        monkeypatch.setattr(_shutil, "which", lambda name: None)
        from fillet.versions import _tool_version
        ver, path = _tool_version("nonexistent_tool_xyz")
        assert ver == "not found"
        assert path == ""

    def test_no_flag_looks_like_version_falls_back_to_first_attempt(self, monkeypatch):
        import shutil as _shutil
        from fillet import versions as versions_mod
        monkeypatch.setattr(_shutil, "which", lambda name: "/usr/bin/mystery_tool")
        monkeypatch.setattr(versions_mod, "_run_version", lambda cmd: "USAGE")
        ver, path = versions_mod._tool_version("mystery_tool")
        assert ver == "USAGE"


class TestSeqkitBareVersionSubcommand:
    """M15 audit finding: _tool_version() tried --version/-version/-v in
    turn for every tracked tool, but the real installed seqkit (v2.9.0)
    rejects all three with "unknown flag: --version" -- the actual working
    invocation is the bare subcommand `seqkit version` (no dash), which was
    never tried. Confirmed via direct repro against the real installed
    seqkit before fixing: `seqkit --version`/`-version`/`-v` all print
    "Error: unknown flag: --version" (or -version/-v) plus a USAGE dump,
    while `seqkit version` (bare subcommand) prints "seqkit v2.9.0"."""

    def test_seqkit_falls_through_to_bare_version_subcommand(self, monkeypatch):
        import shutil as _shutil
        from fillet import versions as versions_mod
        monkeypatch.setattr(_shutil, "which", lambda name: "/usr/local/bin/seqkit")

        def fake_run(cmd):
            if cmd[1] in ("--version", "-version", "-v"):
                return "unknown flag: --version"
            if cmd[1] == "version":
                return "seqkit v2.9.0"
            return None
        monkeypatch.setattr(versions_mod, "_run_version", fake_run)
        ver, path = versions_mod._tool_version("seqkit", extra_flags=("version",))
        assert ver == "2.9.0"

    def test_collect_versions_resolves_seqkit_via_bare_subcommand(self, monkeypatch):
        import shutil as _shutil
        from fillet import versions as versions_mod
        monkeypatch.setattr(
            _shutil, "which",
            lambda name: ("/usr/local/bin/seqkit" if name == "seqkit" else None),
        )

        def fake_run(cmd):
            if cmd[0] == "seqkit" and cmd[1] == "version":
                return "seqkit v2.9.0"
            return "unknown flag: --version"
        monkeypatch.setattr(versions_mod, "_run_version", fake_run)
        v = versions_mod.collect_versions()
        assert v["seqkit"]["version"] == "2.9.0"

    def test_without_the_fix_seqkit_would_report_the_error_string(self, monkeypatch):
        """Sanity check that the pre-fix flag set (--version/-version/-v
        only, no bare "version" subcommand) genuinely reproduces the
        reported garbage-string bug against seqkit's real behavior."""
        import shutil as _shutil
        from fillet import versions as versions_mod
        monkeypatch.setattr(_shutil, "which", lambda name: "/usr/local/bin/seqkit")

        def fake_run(cmd):
            if cmd[1] in ("--version", "-version", "-v"):
                return "unknown flag: --version"
            return "seqkit v2.9.0"  # only reachable via the bare subcommand
        monkeypatch.setattr(versions_mod, "_run_version", fake_run)
        ver, path = versions_mod._tool_version("seqkit")  # no extra_flags: pre-fix flag set
        assert ver == "unknown flag: --version"


class TestNcbiNtDateParsing:
    """H2 companion fix (versions.py scope): collect_versions() previously
    ran blastdbcmd -info through _run_version, which only returns the FIRST
    line of output -- but the "Date:" field (the real DB snapshot date) is
    never on the first line of real blastdbcmd -info output (confirmed
    against a real production NT BLAST DB: line 1 is "Database: ...", the
    Date line appears further down after a blank line), so it was silently
    dropped and only a truncated, unparsed notes string was kept, falling
    back to file mtime for "version". Confirmed via direct repro against a
    real production NT BLAST DB (blastdbcmd -info's real multi-line
    output)."""

    _REAL_INFO_OUTPUT = (
        "Database: Nucleotide collection (nt)\n"
        "\t126,516,861 sequences; 3,871,845,567,731 total bases\n"
        "\n"
        "Date: Jun 10, 2026  3:01 PM\tLongest sequence: 99,996,439 bases\n"
        "\n"
        "BLASTDB Version: 5\n"
    )

    def test_parse_blastdb_info_date_extracts_and_normalizes_date(self):
        from fillet.versions import _parse_blastdb_info_date
        assert _parse_blastdb_info_date(self._REAL_INFO_OUTPUT) == "2026-06-10"

    def test_parse_blastdb_info_date_none_when_missing(self):
        from fillet.versions import _parse_blastdb_info_date
        assert _parse_blastdb_info_date("Database: nt\nno date field here\n") is None
        assert _parse_blastdb_info_date(None) is None

    def test_run_version_would_miss_the_date_line(self):
        """Demonstrates the root cause: _run_version only returns the first
        line, which never contains "Date:" in real blastdbcmd -info output."""
        first_line = self._REAL_INFO_OUTPUT.strip().splitlines()[0]
        assert "Date:" not in first_line

    def test_collect_versions_uses_parsed_date_for_ncbi_nt_version(self, monkeypatch, tmp_path):
        from fillet import versions as versions_mod
        # A stale/irrelevant mtime should NOT win once a real Date: is parsed.
        nal = tmp_path / "nt.nal"
        nal.write_text("fake")
        monkeypatch.setattr(
            versions_mod, "_run_full_output",
            lambda cmd, timeout=30: self._REAL_INFO_OUTPUT,
        )
        v = versions_mod.collect_versions(blast_db_dir=tmp_path)
        assert v["ncbi_nt"]["version"] == "2026-06-10"
        assert "2026-06-10" in v["ncbi_nt"]["notes"]

    def test_collect_versions_falls_back_to_mtime_when_no_date_field(self, monkeypatch, tmp_path):
        from fillet import versions as versions_mod
        nal = tmp_path / "nt.nal"
        nal.write_text("fake")
        monkeypatch.setattr(versions_mod, "_run_full_output", lambda cmd, timeout=30: None)
        v = versions_mod.collect_versions(blast_db_dir=tmp_path)
        # No parseable Date field available: falls back to file mtime, not "unknown".
        assert v["ncbi_nt"]["version"] != "unknown"


class TestVersionsMethodsParagraph:
    def test_paragraph_mentions_fillet(self):
        from fillet.versions import collect_versions, versions_methods_paragraph
        v = collect_versions()
        para = versions_methods_paragraph(v)
        assert "Fillet" in para

    def test_paragraph_is_string(self):
        from fillet.versions import collect_versions, versions_methods_paragraph
        v = collect_versions()
        para = versions_methods_paragraph(v)
        assert isinstance(para, str)
        assert len(para) > 50


# ── viewer_sqlite pipeline_params ────────────────────────────────────────────

@pytest.fixture
def minimal_fillet(tmp_path) -> Path:
    """Create a minimal .fillet SQLite with meta + pipeline_params tables."""
    import sqlite3
    db = tmp_path / "sample.fillet"
    con = sqlite3.connect(str(db))
    con.executescript(
        "CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);"
        "INSERT INTO meta VALUES('samples','[\"S1\"]');"
        "CREATE TABLE pipeline_params("
        "stage TEXT NOT NULL, param_key TEXT NOT NULL, param_value TEXT,"
        "PRIMARY KEY(stage, param_key));"
    )
    con.commit()
    con.close()
    return db


class TestWritePipelineParams:
    def test_writes_rows(self, minimal_fillet):
        from fillet.viewer_sqlite import write_pipeline_params
        import sqlite3
        write_pipeline_params(minimal_fillet, "classify", {
            "fillet_version": "0.9.0",
            "evalue": "1e-5",
        })
        con = sqlite3.connect(str(minimal_fillet))
        rows = dict(con.execute(
            "SELECT param_key, param_value FROM pipeline_params WHERE stage='classify'"
        ).fetchall())
        con.close()
        assert rows["fillet_version"] == "0.9.0"
        assert rows["evalue"] == '"1e-5"' or rows["evalue"] == "1e-5"

    def test_upsert_overwrites(self, minimal_fillet):
        from fillet.viewer_sqlite import write_pipeline_params
        import sqlite3
        write_pipeline_params(minimal_fillet, "classify", {"evalue": "1e-5"})
        write_pipeline_params(minimal_fillet, "classify", {"evalue": "1e-10"})
        con = sqlite3.connect(str(minimal_fillet))
        val = con.execute(
            "SELECT param_value FROM pipeline_params WHERE stage='classify' AND param_key='evalue'"
        ).fetchone()[0]
        con.close()
        assert "1e-10" in val

    def test_different_stages_coexist(self, minimal_fillet):
        from fillet.viewer_sqlite import write_pipeline_params
        import sqlite3
        write_pipeline_params(minimal_fillet, "preprocess", {"tool": "fastp"})
        write_pipeline_params(minimal_fillet, "classify", {"tool": "relic-lca"})
        con = sqlite3.connect(str(minimal_fillet))
        stages = {r[0] for r in con.execute("SELECT DISTINCT stage FROM pipeline_params").fetchall()}
        con.close()
        assert {"preprocess", "classify"} == stages


class TestDiffPipelineParams:
    def _make_db(self, tmp_path: Path, sample_id: str, evalue: str, blast_db: str) -> Path:
        import sqlite3
        db = tmp_path / f"{sample_id}.fillet"
        con = sqlite3.connect(str(db))
        import json
        con.executescript(
            "CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);"
            f"INSERT INTO meta VALUES('samples','{json.dumps([sample_id])}');"
            "CREATE TABLE pipeline_params("
            "stage TEXT NOT NULL, param_key TEXT NOT NULL, param_value TEXT,"
            "PRIMARY KEY(stage, param_key));"
        )
        con.executemany(
            "INSERT INTO pipeline_params VALUES(?,?,?)",
            [("classify", "evalue", evalue), ("classify", "blast_db_dir", blast_db)],
        )
        con.commit()
        con.close()
        return db

    def test_identical_params_returns_empty(self, tmp_path):
        db1 = self._make_db(tmp_path, "S1", "1e-5", "/db")
        db2 = self._make_db(tmp_path, "S2", "1e-5", "/db")
        from fillet.viewer_sqlite import diff_pipeline_params
        diff = diff_pipeline_params([db1, db2])
        assert diff == {}

    def test_differing_param_detected(self, tmp_path):
        db1 = self._make_db(tmp_path, "S1", "1e-5", "/db")
        db2 = self._make_db(tmp_path, "S2", "1e-10", "/db")
        from fillet.viewer_sqlite import diff_pipeline_params
        diff = diff_pipeline_params([db1, db2])
        assert "classify.evalue" in diff
        assert "classify.blast_db_dir" not in diff

    def test_diff_returns_sample_mapping(self, tmp_path):
        db1 = self._make_db(tmp_path, "S1", "1e-5", "/db")
        db2 = self._make_db(tmp_path, "S2", "1e-10", "/db")
        from fillet.viewer_sqlite import diff_pipeline_params
        diff = diff_pipeline_params([db1, db2])
        assert "S1" in diff["classify.evalue"]
        assert "S2" in diff["classify.evalue"]

    def test_three_dbs_all_same(self, tmp_path):
        db1 = self._make_db(tmp_path, "S1", "1e-5", "/db")
        db2 = self._make_db(tmp_path, "S2", "1e-5", "/db")
        db3 = self._make_db(tmp_path, "S3", "1e-5", "/db")
        from fillet.viewer_sqlite import diff_pipeline_params
        diff = diff_pipeline_params([db1, db2, db3])
        assert diff == {}

    def test_missing_params_table_graceful(self, tmp_path):
        import sqlite3
        db = tmp_path / "noparam.fillet"
        con = sqlite3.connect(str(db))
        con.executescript(
            "CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);"
            "INSERT INTO meta VALUES('samples','[\"S1\"]');"
        )
        con.commit()
        con.close()
        db2 = self._make_db(tmp_path, "S2", "1e-5", "/db")
        from fillet.viewer_sqlite import diff_pipeline_params
        diff = diff_pipeline_params([db, db2])
        assert isinstance(diff, dict)


# ── export-unassigned CLI ────────────────────────────────────────────────────

class TestExportUnassigned:
    def _make_fillet(self, tmp_path: Path) -> Path:
        import sqlite3, json as _json
        db = tmp_path / "sample.fillet"
        con = sqlite3.connect(str(db))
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
            # genuinely unclassified read (see viewer_sqlite.py's own
            # __unclassified__ virtual-branch test) -- this is what the export
            # filter now keys on, not the `status` string.
            ("S1:r2", "r2", "S1", "0", "", "", 0.0, 1.0, "no_hits", "no_blast_hits", 80, "TTTT", "{}"),
            ("S1:r3", "r3", "S1", "0", "", "", 0.0, 1.0, "lca_broad", "lca_above_rank_cap", 90, "CCCC",
             _json.dumps({"top_hits": [{"accession": "NC_001.1", "bitscore": 150.0, "identity": 0.95,
                                        "taxid": "9606", "taxname": "Homo sapiens"}]})),
            # Real production reads carry quality-annotation tags appended to a
            # SUCCESSFULLY classified status (e.g. "assigned;conflicted_cross_clade"),
            # not a different enum value -- this row regression-tests that such a
            # read is correctly treated as ASSIGNED, not exported as unassigned
            # (the bug: a naive `status != 'assigned'` filter wrongly matched it).
            ("S1:r4", "r4", "S1", "9607", "Mus musculus", "species", 0.70, 1.2,
             "assigned;conflicted_cross_clade", "", 85, "GGGG", "{}"),
        ]
        con.executemany("INSERT INTO read_assignment VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)", rows)
        con.commit()
        con.close()
        return db

    def test_exports_unassigned_reads(self, tmp_path):
        import argparse, csv, io
        db = self._make_fillet(tmp_path)
        out = tmp_path / "out.tsv"
        args = argparse.Namespace(db=str(db), output=str(out), status=None, sample=None, max_reads=0)
        from fillet.cli import cmd_export_unassigned
        rc = cmd_export_unassigned(args)
        assert rc == 0
        lines = out.read_text().splitlines()
        assert len(lines) == 3  # header + 2 unassigned reads
        assert "r2" in lines[1] or "r2" in lines[2]

    def test_excludes_assigned_reads(self, tmp_path):
        import argparse
        db = self._make_fillet(tmp_path)
        out = tmp_path / "out.tsv"
        args = argparse.Namespace(db=str(db), output=str(out), status=None, sample=None, max_reads=0)
        from fillet.cli import cmd_export_unassigned
        cmd_export_unassigned(args)
        content = out.read_text()
        assert "r1" not in content  # assigned read should not appear
        # Regression test: a successfully classified read whose status carries a
        # quality-annotation tag (e.g. "assigned;conflicted_cross_clade") must also
        # be excluded -- it is NOT unassigned, it is assigned with an annotation.
        # Confirmed against real production data during the 2026-10 audit: this
        # exact pattern made export-unassigned emit ~99.7% successfully-classified
        # reads as if unassigned.
        assert "r4" not in content

    def test_status_filter(self, tmp_path):
        import argparse
        db = self._make_fillet(tmp_path)
        out = tmp_path / "out.tsv"
        args = argparse.Namespace(db=str(db), output=str(out), status=["no_hits"], sample=None, max_reads=0)
        from fillet.cli import cmd_export_unassigned
        cmd_export_unassigned(args)
        lines = out.read_text().splitlines()
        assert len(lines) == 2  # header + only no_hits read
        assert "r2" in lines[1]

    def test_top_hit_fields_populated_from_payload(self, tmp_path):
        import argparse, csv as _csv
        db = self._make_fillet(tmp_path)
        out = tmp_path / "out.tsv"
        args = argparse.Namespace(db=str(db), output=str(out), status=["lca_broad"], sample=None, max_reads=0)
        from fillet.cli import cmd_export_unassigned
        cmd_export_unassigned(args)
        lines = out.read_text().splitlines()
        row = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
        assert row["top_hit_accession"] == "NC_001.1"
        assert row["top_hit_taxname"] == "Homo sapiens"

    def test_max_reads_limit(self, tmp_path):
        import argparse
        db = self._make_fillet(tmp_path)
        out = tmp_path / "out.tsv"
        args = argparse.Namespace(db=str(db), output=str(out), status=None, sample=None, max_reads=1)
        from fillet.cli import cmd_export_unassigned
        cmd_export_unassigned(args)
        lines = out.read_text().splitlines()
        assert len(lines) == 2  # header + exactly 1 read

    def test_missing_db_returns_error(self, tmp_path):
        import argparse
        args = argparse.Namespace(db=str(tmp_path / "missing.fillet"), output=None, status=None, sample=None, max_reads=0)
        from fillet.cli import cmd_export_unassigned
        rc = cmd_export_unassigned(args)
        assert rc == 1

    def test_works_against_zip_format_fillet(self, tmp_path):
        """A .fillet file may be a Phase-B zip container, not raw SQLite
        (viewer_sqlite.py's _wrap_sqlite_in_zip/_detect_fillet_fmt). This
        command used a bare sqlite3.connect() and crashed with
        "file is not a database" on any zip-format .fillet, unlike every
        other read path (ViewerDB) which handles both transparently."""
        import argparse
        from fillet.viewer_sqlite import _wrap_sqlite_in_zip

        sqlite_db = self._make_fillet(tmp_path)
        zip_db = tmp_path / "zipped.fillet"
        _wrap_sqlite_in_zip(sqlite_db, zip_db)

        out = tmp_path / "out.tsv"
        args = argparse.Namespace(db=str(zip_db), output=str(out), status=None, sample=None, max_reads=0)
        from fillet.cli import cmd_export_unassigned
        rc = cmd_export_unassigned(args)
        assert rc == 0
        lines = out.read_text().splitlines()
        assert len(lines) == 3  # header + 2 unassigned reads, same as the sqlite-format test

    def test_zip_format_temp_file_cleaned_up(self, tmp_path):
        import argparse
        import glob
        import tempfile
        from fillet.viewer_sqlite import _wrap_sqlite_in_zip

        sqlite_db = self._make_fillet(tmp_path)
        zip_db = tmp_path / "zipped.fillet"
        _wrap_sqlite_in_zip(sqlite_db, zip_db)

        before = set(glob.glob(str(Path(tempfile.gettempdir()) / "*fillet_tmp.db")))
        out = tmp_path / "out.tsv"
        args = argparse.Namespace(db=str(zip_db), output=str(out), status=None, sample=None, max_reads=0)
        from fillet.cli import cmd_export_unassigned
        cmd_export_unassigned(args)
        after = set(glob.glob(str(Path(tempfile.gettempdir()) / "*fillet_tmp.db")))
        assert after == before  # no leftover extracted temp DB


# ── merge CLI overwrite guard ─────────────────────────────────────────────────
# 2026-10 audit finding: `fillet merge -i a.fillet b.fillet -o a.fillet` unlinked
# `a.fillet` (via merge_viewer_dbs's unconditional overwrite) BEFORE reading any
# input, then "succeeded" having read zero rows from the now-empty output file --
# irrecoverable, silent loss of a source database reported as a successful merge.
# Even a non-overlapping `-o` pointing at any pre-existing file was destroyed with
# no prompt. This is now a hard pre-flight check in main()'s merge branch, before
# merge_viewer_dbs is ever called.

class TestCliMergeOverwriteGuard:
    def _make_db(self, path: Path, sample: str = "S1") -> None:
        from fillet.relic_lca import ReadAssignment
        from fillet.taxonomy import Taxon, Taxonomy
        from fillet.viewer_sqlite import write_viewer_sqlite
        tax = Taxonomy(
            {"1": Taxon(taxid="1", parent="1", rank="root", name="root")},
            root_taxid="1",
        )
        a = ReadAssignment(
            read_id="r1", sample_id=sample,
            assigned_taxid="1", assigned_name="root", assigned_rank="root",
            posterior=0.5, entropy=0.0, status="assigned", reason="",
            n_hits_raw=1, n_hits_used=1,
            best_hit_taxid="1", best_hit_name="root",
            best_bitscore=10.0, best_pident=90.0, best_qcov=0.5,
        )
        write_viewer_sqlite(path, tax, [a], [])

    def test_refuses_when_output_equals_an_input(self, tmp_path):
        from fillet.cli import main
        a = tmp_path / "a.fillet"
        b = tmp_path / "b.fillet"
        self._make_db(a, "S1")
        self._make_db(b, "S2")
        before = a.read_bytes()
        rc = main(["merge", "-i", str(a), str(b), "-o", str(a)])
        assert rc == 1
        assert a.read_bytes() == before  # source untouched

    def test_refuses_when_output_equals_an_input_even_with_overwrite(self, tmp_path):
        """--overwrite must NOT bypass the input/output-identity refusal --
        there is no legitimate reason to ever allow this, overwrite or not."""
        from fillet.cli import main
        a = tmp_path / "a.fillet"
        b = tmp_path / "b.fillet"
        self._make_db(a, "S1")
        self._make_db(b, "S2")
        before = a.read_bytes()
        rc = main(["merge", "-i", str(a), str(b), "-o", str(a), "--overwrite"])
        assert rc == 1
        assert a.read_bytes() == before

    def test_refuses_when_output_exists_without_overwrite_flag(self, tmp_path):
        from fillet.cli import main
        a = tmp_path / "a.fillet"
        b = tmp_path / "b.fillet"
        out = tmp_path / "out.fillet"
        self._make_db(a, "S1")
        self._make_db(b, "S2")
        out.write_bytes(b"not a real db, just needs to exist")
        before = out.read_bytes()
        rc = main(["merge", "-i", str(a), str(b), "-o", str(out)])
        assert rc == 1
        assert out.read_bytes() == before  # pre-existing unrelated file untouched

    def test_overwrite_flag_allows_replacing_existing_output(self, tmp_path):
        from fillet.cli import main
        a = tmp_path / "a.fillet"
        b = tmp_path / "b.fillet"
        out = tmp_path / "out.fillet"
        self._make_db(a, "S1")
        self._make_db(b, "S2")
        out.write_bytes(b"stale placeholder")
        rc = main(["merge", "-i", str(a), str(b), "-o", str(out), "--overwrite"])
        assert rc == 0
        assert out.read_bytes() != b"stale placeholder"

    def test_succeeds_when_output_is_new(self, tmp_path):
        from fillet.cli import main
        a = tmp_path / "a.fillet"
        b = tmp_path / "b.fillet"
        out = tmp_path / "merged.fillet"
        self._make_db(a, "S1")
        self._make_db(b, "S2")
        rc = main(["merge", "-i", str(a), str(b), "-o", str(out)])
        assert rc == 0
        assert out.exists()


def _fake_stage_merge_pipeline():
    """Stand-in for run_metagenome_pipeline() that leaves its .fillet where
    the real pipeline does (<outdir>/Libraries/<sample_id>.fillet)."""
    def _fake(**kwargs):
        lib = Path(kwargs["outdir"]) / "Libraries"
        lib.mkdir(parents=True, exist_ok=True)
        fillet = lib / f"{kwargs['sample_id']}.fillet"
        fillet.write_text("fake", encoding="utf-8")
        return {"sqlite_path": str(fillet), "fillet_path": str(fillet)}
    return MagicMock(side_effect=_fake)


class TestCliMergeAlignmentStage:
    """`fillet merge --stage alignment` exposes the GUI's alignment-boundary
    merge (pool already-aligned evidence, classify once, skip
    re-preprocessing/re-screening) via the CLI too, sharing the SAME
    underlying discovery/merge logic rather than a second,
    independently-maintained implementation."""

    def _make_single_sample_db(self, path: Path, sample_id: str, last_db_prefix="/db/nt") -> None:
        from fillet.relic_lca import ReadAssignment
        from fillet.taxonomy import Taxon, Taxonomy
        from fillet.viewer_sqlite import write_viewer_sqlite
        tax = Taxonomy(
            {"1": Taxon(taxid="1", parent="1", rank="root", name="root")}, root_taxid="1",
        )
        a = ReadAssignment(
            read_id="r1", sample_id=sample_id,
            assigned_taxid="1", assigned_name="root", assigned_rank="root",
            posterior=0.5, entropy=0.0, status="assigned", reason="",
            n_hits_raw=1, n_hits_used=1,
            best_hit_taxid="1", best_hit_name="root",
            best_bitscore=10.0, best_pident=90.0, best_qcov=0.5,
        )
        write_viewer_sqlite(path, tax, [a], [])

        outdir = path.parent
        maf = outdir / f"{sample_id}.last.maf"
        maf.write_text(
            "a score=100\ns ref.1 0 10 + 100 ACGTACGTAC\ns r1 0 10 + 10 ACGTACGTAC\n\n",
            encoding="utf-8",
        )
        fasta = outdir / f"{sample_id}.dedup.fasta"
        fasta.write_text(">r1\nACGTACGTAC\n", encoding="utf-8")
        (outdir / "pipeline_runtime.json").write_text(
            json.dumps({
                "config": {
                    "sample_id": sample_id, "last_db_prefix": last_db_prefix,
                    "blast_db_dir": None, "query": str(fasta), "maf_path": str(maf),
                    "outdir": str(outdir),
                }
            }),
            encoding="utf-8",
        )

    def test_merges_two_single_sample_dbs_at_alignment_stage(self, tmp_path, monkeypatch):
        from fillet.cli import main

        a_dir, b_dir = tmp_path / "a", tmp_path / "b"
        a_dir.mkdir(); b_dir.mkdir()
        self._make_single_sample_db(a_dir / "S1.fillet", "S1")
        self._make_single_sample_db(b_dir / "S2.fillet", "S2")

        pipeline_mock = _fake_stage_merge_pipeline()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        nodes_path = tmp_path / "nodes.dmp"
        nodes_path.write_text("", encoding="utf-8")
        (tmp_path / "names.dmp").write_text("", encoding="utf-8")

        out = tmp_path / "merged.fillet"
        rc = main([
            "merge", "-i", str(a_dir / "S1.fillet"), str(b_dir / "S2.fillet"),
            "-o", str(out), "--stage", "alignment", "--nodes", str(nodes_path),
        ])
        assert rc == 0
        assert out.exists()
        pipeline_mock.assert_called_once()
        kwargs = pipeline_mock.call_args.kwargs
        assert kwargs.get("from_stage") == "classify"
        assert kwargs.get("sample_id") == "merged"
        merged_maf_text = Path(kwargs["maf_path"]).read_text(encoding="utf-8")
        assert "S1:r1" in merged_maf_text and "S2:r1" in merged_maf_text

    def test_refuses_multi_sample_input(self, tmp_path):
        from fillet.cli import main
        from fillet.relic_lca import ReadAssignment
        from fillet.taxonomy import Taxon, Taxonomy
        from fillet.viewer_sqlite import write_viewer_sqlite

        tax = Taxonomy({"1": Taxon(taxid="1", parent="1", rank="root", name="root")}, root_taxid="1")
        a1 = ReadAssignment(
            read_id="r1", sample_id="S1", assigned_taxid="1", assigned_name="root",
            assigned_rank="root", posterior=0.5, entropy=0.0, status="assigned", reason="",
            n_hits_raw=1, n_hits_used=1, best_hit_taxid="1", best_hit_name="root",
            best_bitscore=10.0, best_pident=90.0, best_qcov=0.5,
        )
        a2 = ReadAssignment(
            read_id="r2", sample_id="S2", assigned_taxid="1", assigned_name="root",
            assigned_rank="root", posterior=0.5, entropy=0.0, status="assigned", reason="",
            n_hits_raw=1, n_hits_used=1, best_hit_taxid="1", best_hit_name="root",
            best_bitscore=10.0, best_pident=90.0, best_qcov=0.5,
        )
        multi = tmp_path / "multi.fillet"
        write_viewer_sqlite(multi, tax, [a1, a2], [])

        single_dir = tmp_path / "single"
        single_dir.mkdir()
        self._make_single_sample_db(single_dir / "S3.fillet", "S3")

        rc = main([
            "merge", "-i", str(multi), str(single_dir / "S3.fillet"),
            "-o", str(tmp_path / "out.fillet"), "--stage", "alignment",
        ])
        assert rc == 1

    def test_refuses_mismatched_reference_databases(self, tmp_path, monkeypatch):
        from fillet.cli import main

        a_dir, b_dir = tmp_path / "a", tmp_path / "b"
        a_dir.mkdir(); b_dir.mkdir()
        self._make_single_sample_db(a_dir / "S1.fillet", "S1", last_db_prefix="/db/nt_v1")
        self._make_single_sample_db(b_dir / "S2.fillet", "S2", last_db_prefix="/db/nt_v2")

        pipeline_mock = MagicMock(return_value={})
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        rc = main([
            "merge", "-i", str(a_dir / "S1.fillet"), str(b_dir / "S2.fillet"),
            "-o", str(tmp_path / "out.fillet"), "--stage", "alignment",
        ])
        assert rc == 1
        pipeline_mock.assert_not_called()

    def test_requires_nodes_when_not_auto_discoverable(self, tmp_path):
        from fillet.cli import main

        a_dir, b_dir = tmp_path / "a", tmp_path / "b"
        a_dir.mkdir(); b_dir.mkdir()
        self._make_single_sample_db(a_dir / "S1.fillet", "S1")
        self._make_single_sample_db(b_dir / "S2.fillet", "S2")
        # No pipeline_params table/nodes_path recorded in these minimal DBs,
        # so auto-discovery via _discover_nodes_path() will find nothing.
        rc = main([
            "merge", "-i", str(a_dir / "S1.fillet"), str(b_dir / "S2.fillet"),
            "-o", str(tmp_path / "out.fillet"), "--stage", "alignment",
        ])
        assert rc == 1


class TestCliMergeScreeningStage:
    """`fillet merge --stage screening` exposes the GUI's screening-boundary
    merge (pool already-preprocessed-but-not-screened query reads, screen+
    align+classify once) via the CLI, sharing the same underlying discovery/
    merge logic as --stage alignment."""

    def _make_single_sample_db(self, path: Path, sample_id: str, kraken_db="/db/kraken", blast_db_dir="/db/nt") -> None:
        from fillet.relic_lca import ReadAssignment
        from fillet.taxonomy import Taxon, Taxonomy
        from fillet.viewer_sqlite import write_viewer_sqlite
        tax = Taxonomy(
            {"1": Taxon(taxid="1", parent="1", rank="root", name="root")}, root_taxid="1",
        )
        a = ReadAssignment(
            read_id="r1", sample_id=sample_id,
            assigned_taxid="1", assigned_name="root", assigned_rank="root",
            posterior=0.5, entropy=0.0, status="assigned", reason="",
            n_hits_raw=1, n_hits_used=1,
            best_hit_taxid="1", best_hit_name="root",
            best_bitscore=10.0, best_pident=90.0, best_qcov=0.5,
        )
        write_viewer_sqlite(path, tax, [a], [])

        outdir = path.parent
        fasta = outdir / f"{sample_id}.dedup.fasta"
        fasta.write_text(">r1\nACGTACGTAC\n", encoding="utf-8")
        (outdir / "pipeline_runtime.json").write_text(
            json.dumps({
                "config": {
                    "sample_id": sample_id, "kraken_db": kraken_db,
                    "blast_db_dir": blast_db_dir, "query": str(fasta),
                    "outdir": str(outdir),
                }
            }),
            encoding="utf-8",
        )

    def test_merges_two_single_sample_dbs_at_screening_stage(self, tmp_path, monkeypatch):
        from fillet.cli import main

        a_dir, b_dir = tmp_path / "a", tmp_path / "b"
        a_dir.mkdir(); b_dir.mkdir()
        self._make_single_sample_db(a_dir / "S1.fillet", "S1")
        self._make_single_sample_db(b_dir / "S2.fillet", "S2")

        pipeline_mock = _fake_stage_merge_pipeline()
        monkeypatch.setattr("fillet.metagenome.run_metagenome_pipeline", pipeline_mock)

        nodes_path = tmp_path / "nodes.dmp"
        nodes_path.write_text("", encoding="utf-8")
        (tmp_path / "names.dmp").write_text("", encoding="utf-8")

        out = tmp_path / "merged.fillet"
        rc = main([
            "merge", "-i", str(a_dir / "S1.fillet"), str(b_dir / "S2.fillet"),
            "-o", str(out), "--stage", "screening", "--nodes", str(nodes_path),
        ])
        assert rc == 0
        assert out.exists()
        pipeline_mock.assert_called_once()
        kwargs = pipeline_mock.call_args.kwargs
        assert kwargs.get("from_stage") == "screen"
        assert kwargs.get("sample_id") == "merged"
        assert str(kwargs.get("kraken_db")) == "/db/kraken"
        assert str(kwargs.get("blast_db_dir")) == "/db/nt"
        merged_fasta_text = Path(kwargs["query"]).read_text(encoding="utf-8")
        assert "S1:r1" in merged_fasta_text and "S2:r1" in merged_fasta_text

    def test_refuses_multi_sample_input(self, tmp_path):
        from fillet.cli import main
        from fillet.relic_lca import ReadAssignment
        from fillet.taxonomy import Taxon, Taxonomy
        from fillet.viewer_sqlite import write_viewer_sqlite

        tax = Taxonomy({"1": Taxon(taxid="1", parent="1", rank="root", name="root")}, root_taxid="1")
        a1 = ReadAssignment(
            read_id="r1", sample_id="S1", assigned_taxid="1", assigned_name="root",
            assigned_rank="root", posterior=0.5, entropy=0.0, status="assigned", reason="",
            n_hits_raw=1, n_hits_used=1, best_hit_taxid="1", best_hit_name="root",
            best_bitscore=10.0, best_pident=90.0, best_qcov=0.5,
        )
        a2 = ReadAssignment(
            read_id="r2", sample_id="S2", assigned_taxid="1", assigned_name="root",
            assigned_rank="root", posterior=0.5, entropy=0.0, status="assigned", reason="",
            n_hits_raw=1, n_hits_used=1, best_hit_taxid="1", best_hit_name="root",
            best_bitscore=10.0, best_pident=90.0, best_qcov=0.5,
        )
        multi = tmp_path / "multi.fillet"
        write_viewer_sqlite(multi, tax, [a1, a2], [])

        single_dir = tmp_path / "single"
        single_dir.mkdir()
        self._make_single_sample_db(single_dir / "S3.fillet", "S3")

        rc = main([
            "merge", "-i", str(multi), str(single_dir / "S3.fillet"),
            "-o", str(tmp_path / "out.fillet"), "--stage", "screening",
        ])
        assert rc == 1

    def test_requires_kraken_db_when_not_auto_discoverable(self, tmp_path):
        from fillet.cli import main

        a_dir, b_dir = tmp_path / "a", tmp_path / "b"
        a_dir.mkdir(); b_dir.mkdir()
        self._make_single_sample_db(a_dir / "S1.fillet", "S1", kraken_db=None)
        self._make_single_sample_db(b_dir / "S2.fillet", "S2", kraken_db=None)

        nodes_path = tmp_path / "nodes.dmp"
        nodes_path.write_text("", encoding="utf-8")
        (tmp_path / "names.dmp").write_text("", encoding="utf-8")

        rc = main([
            "merge", "-i", str(a_dir / "S1.fillet"), str(b_dir / "S2.fillet"),
            "-o", str(tmp_path / "out.fillet"), "--stage", "screening", "--nodes", str(nodes_path),
        ])
        assert rc == 1

    def test_requires_nodes_when_not_auto_discoverable(self, tmp_path):
        from fillet.cli import main

        a_dir, b_dir = tmp_path / "a", tmp_path / "b"
        a_dir.mkdir(); b_dir.mkdir()
        self._make_single_sample_db(a_dir / "S1.fillet", "S1")
        self._make_single_sample_db(b_dir / "S2.fillet", "S2")
        rc = main([
            "merge", "-i", str(a_dir / "S1.fillet"), str(b_dir / "S2.fillet"),
            "-o", str(tmp_path / "out.fillet"), "--stage", "screening",
        ])
        assert rc == 1
