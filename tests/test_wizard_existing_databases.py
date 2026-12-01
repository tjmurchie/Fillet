"""``userconfig.save_existing_databases`` (Pre-setup "Already have the databases?"): registers and saves, never raises.

Every test redirects the paths file and the registry into ``tmp_path``; the real ``~/.config`` is never touched."""
from __future__ import annotations

import os
from pathlib import Path

import pytest

from fillet import dbregistry
from fillet.wizard import userconfig


@pytest.fixture()
def env(tmp_path, monkeypatch):
    paths_file = tmp_path / "cfg" / "user_paths.toml"
    registry = tmp_path / "cfg" / "databases.json"
    monkeypatch.setenv("FILLET_USER_PATHS", str(paths_file))
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(registry))
    return paths_file, registry


def make_dbs(root: Path):
    nt = root / "blastdb" / "2026-07-20"
    nt.mkdir(parents=True)
    (nt / "nt.nal").write_text("x")
    tax = root / "taxdb" / "2026-06-11"
    tax.mkdir(parents=True)
    (tax / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n")
    (tax / "names.dmp").write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n")
    kr = root / "kraken" / "KrakenUniq-RefKingKeep_NT2026-07-20"
    kr.mkdir(parents=True)
    (kr / "database.kdb").write_text("x")
    return nt, tax, kr


def test_check_database_says_what_it_found_or_why_not(tmp_path):
    nt, tax, kr = make_dbs(tmp_path)
    ok, line, folder = userconfig.check_database("taxonomy", str(tax))
    assert ok and "taxonomy" in line.lower() and "2026-06-11" in line and folder == str(tax)
    assert userconfig.check_database("taxonomy", str(tax / "nodes.dmp"))[2] == str(tax)          # a nodes.dmp file works too
    assert userconfig.check_database("nt_blast", str(nt))[0] and userconfig.check_database("kraken", str(kr))[0]
    ok, line, _ = userconfig.check_database("taxonomy", str(nt))
    assert not ok and "not a NCBI taxonomy" in line
    empty = tmp_path / "empty"
    empty.mkdir()
    assert userconfig.check_database("taxonomy", str(empty))[1] == "no nodes.dmp and names.dmp in this folder"
    assert userconfig.check_database("kraken", str(tmp_path / "missing"))[0] is False
    assert userconfig.check_database("kraken", "  ") == (False, "", "")


def test_save_registers_and_writes_the_paths_file_the_way_the_build_flow_does(env, tmp_path):
    paths_file, registry = env
    nt, tax, kr = make_dbs(tmp_path)
    result = userconfig.save_existing_databases(str(nt), str(tax), str(kr))
    assert result.ok and result.paths_file == str(paths_file) and result.registry_file == str(registry)
    assert set(result.saved) == {"nt_blastdb", "taxdb", "kraken_db"} and not result.problems
    assert str(paths_file) in result.message and str(registry) in result.message
    data = userconfig.load(paths_file)
    assert data.values["nt_blastdb"] == str(nt) and data.values["taxdb"] == str(tax)
    assert data.values["kraken_db"] == str(kr) and data.values["kraken_db_name"] == kr.name
    entries = dbregistry.load().entries
    assert sorted(e.kind for e in entries) == ["kraken", "nt_blast", "taxonomy"]
    assert {e.registered_how for e in entries} == {"registered_manually"}
    # saving again is idempotent: no duplicate registry entries
    assert userconfig.save_existing_databases(str(nt), str(tax), str(kr)).ok
    assert len(dbregistry.load().entries) == 3
    # a new run is filled from the file
    assert userconfig.prefill_options("batch")["blast-db-dir"] == str(nt)


def test_a_bad_folder_is_reported_and_not_stored_while_the_good_ones_are(env, tmp_path):
    paths_file, _ = env
    nt, tax, _kr = make_dbs(tmp_path)
    wrong = tmp_path / "nothing"
    wrong.mkdir()
    result = userconfig.save_existing_databases(str(nt), str(tax), str(wrong))
    assert result.ok and set(result.saved) == {"nt_blastdb", "taxdb"}
    assert "kraken_db" in result.problems and "Not saved" in result.message
    assert "kraken_db" not in userconfig.load(paths_file).values


def test_nothing_valid_writes_nothing(env, tmp_path):
    paths_file, registry = env
    result = userconfig.save_existing_databases("", str(tmp_path), "")
    assert not result.ok and not paths_file.exists() and not registry.exists()
    assert "Nothing was saved" in result.message
    assert not userconfig.save_existing_databases().ok


def test_a_damaged_paths_file_is_left_alone_and_reported(env, tmp_path):
    paths_file, _ = env
    paths_file.parent.mkdir(parents=True)
    paths_file.write_text("this is = = not toml [[[")
    nt, tax, kr = make_dbs(tmp_path)
    result = userconfig.save_existing_databases(str(nt), str(tax), str(kr))
    assert not result.ok and "unchanged" in result.message.lower() or "not written" in result.message
    assert paths_file.read_text() == "this is = = not toml [[["
    assert str(paths_file) in result.message
