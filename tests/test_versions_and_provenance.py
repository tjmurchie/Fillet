"""Tests for fillet.versions and viewer_sqlite pipeline provenance features."""
from __future__ import annotations

from pathlib import Path
from typing import Any, Dict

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
