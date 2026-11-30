"""W97: version 1.1.0 consistency, commit lookup, palaeo-database missing warning, packaging."""
import json
import logging
import re
import subprocess
import sys
from pathlib import Path

import pytest

import fillet
from fillet import palaeo_db, runinfo

ROOT = Path(__file__).resolve().parent.parent


def test_version_is_1_1_0_everywhere():
    assert fillet.__version__ == "1.1.0"
    assert re.search(r'^version = "1\.1\.0"', (ROOT / "pyproject.toml").read_text(), re.M)
    assert re.search(r"^version: 1\.1\.0", (ROOT / "CITATION.cff").read_text(), re.M)
    assert "version-1.1.0-" in (ROOT / "README.md").read_text()
    assert "## [1.1.0] - unreleased" in (ROOT / "CHANGELOG.md").read_text()


def test_package_data_includes_palaeo_db_and_manifest():
    txt = (ROOT / "pyproject.toml").read_text()
    assert "data/palaeo_db/*.sqlite" in txt
    assert "data/palaeo_db/*.json" in txt


def test_commit_from_env(monkeypatch):
    monkeypatch.setenv("FILLET_COMMIT", "abc123def456")
    assert runinfo.fillet_version_commit() == ("1.1.0", "abc123def456")


def test_commit_release_fallback(monkeypatch, tmp_path):
    monkeypatch.delenv("FILLET_COMMIT", raising=False)
    monkeypatch.setattr(runinfo, "_checkout_roots", lambda p: [])
    monkeypatch.setattr(runinfo, "_commit_from_build_info", lambda p: "")
    assert runinfo.fillet_version_commit() == ("1.1.0", "release 1.1.0")


def test_commit_from_build_info(tmp_path):
    (tmp_path / "_build_info.json").write_text(json.dumps({"commit": "0123456789abcdef"}))
    assert runinfo._commit_from_build_info(tmp_path) == "0123456789ab"
    (tmp_path / "_build_info.json").write_text("{not json")
    assert runinfo._commit_from_build_info(tmp_path) == ""


def test_commit_from_git_files(tmp_path):
    sha = "a" * 40
    g = tmp_path / ".git"
    (g / "refs" / "heads").mkdir(parents=True)
    (g / "HEAD").write_text("ref: refs/heads/main\n")
    (g / "refs" / "heads" / "main").write_text(sha + "\n")
    (tmp_path / "pyproject.toml").write_text("")
    pkg = tmp_path / "src" / "fillet"
    pkg.mkdir(parents=True)
    assert runinfo._commit_from_git_files(pkg) == "a" * 12
    # packed-refs fallback
    (g / "refs" / "heads" / "main").unlink()
    (g / "packed-refs").write_text(f"# pack-refs\n{'b' * 40} refs/heads/main\n")
    assert runinfo._commit_from_git_files(pkg) == "b" * 12
    # detached HEAD
    (g / "HEAD").write_text("c" * 40 + "\n")
    assert runinfo._commit_from_git_files(pkg) == "c" * 12


def test_commit_git_files_ignores_unrelated_enclosing_repo(tmp_path):
    (tmp_path / ".git").mkdir()
    (tmp_path / ".git" / "HEAD").write_text("d" * 40 + "\n")
    pkg = tmp_path / "venv" / "site-packages" / "fillet"
    pkg.mkdir(parents=True)
    assert runinfo._checkout_roots(pkg) == []


def test_write_build_info_script(tmp_path):
    (tmp_path / "src" / "fillet").mkdir(parents=True)
    r = subprocess.run([sys.executable, "-B", str(ROOT / "tools" / "write_build_info.py"), str(tmp_path)],
                       capture_output=True, text=True, timeout=60)
    assert r.returncode == 0, r.stderr
    data = json.loads((tmp_path / "src" / "fillet" / "_build_info.json").read_text())
    assert data["commit"] == "unknown"        # tmp_path is not a git repo


def test_missing_palaeo_db_warns_once(tmp_path, caplog):
    from fillet import palaeo_geo
    missing = tmp_path / "nope.sqlite"
    palaeo_db._MISSING_WARNED.discard(str(missing))
    with caplog.at_level(logging.WARNING, logger="fillet.palaeo_db"):
        assert palaeo_geo.builtin_raw_records(missing) == []
        assert palaeo_geo.builtin_raw_records(missing) == []
    msgs = [r.getMessage() for r in caplog.records if "palaeo plausibility database" in r.getMessage()]
    assert len(msgs) == 1
    assert "500 years" in msgs[0] and "FILLET_PALAEO_DB" in msgs[0]


def test_present_palaeo_db_no_warning(tmp_path, caplog):
    from fillet import palaeo_geo
    db = tmp_path / "ok.sqlite"
    palaeo_db.write_builtin_palaeo_db([], db)
    with caplog.at_level(logging.WARNING, logger="fillet.palaeo_db"):
        palaeo_geo.builtin_raw_records(db)
    assert not [r for r in caplog.records if "MISSING" in r.getMessage()]


def test_runinfo_and_verify_report_missing_palaeo_db(monkeypatch, tmp_path):
    monkeypatch.setenv("FILLET_PALAEO_DB", str(tmp_path / "absent.sqlite"))
    run = tmp_path / "run"
    run.mkdir()
    info = runinfo.collect_run_info(run)
    assert info["palaeo_db"]["available"] is False
    assert "500 years" in info["palaeo_db"]["warning"]
    assert "WARNING" in runinfo.render_readme(info, [])
    assert "WARN:" in runinfo.write_verify(run).read_text()


def test_runinfo_palaeo_db_present(monkeypatch, tmp_path):
    db = tmp_path / "p.sqlite"
    palaeo_db.write_builtin_palaeo_db([], db)
    monkeypatch.setenv("FILLET_PALAEO_DB", str(db))
    info = runinfo.collect_run_info(tmp_path)
    assert info["palaeo_db"]["available"] is True
    assert "warning" not in info["palaeo_db"]
