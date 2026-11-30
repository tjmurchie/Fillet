"""The build commands register what they built, and a registry problem never fails them.

The heavy tools (downloads, krakenuniq-build, LAST) are replaced by fakes that only create small stand-in trees.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from fillet import cli, dbregistry as R

from dbregistry_support import make_kraken, make_last, make_nt, make_taxonomy


@pytest.fixture
def regfile(tmp_path, monkeypatch):
    path = tmp_path / "cfg" / "databases.json"
    monkeypatch.setenv(R.ENV_VAR, str(path))
    return path


@pytest.fixture
def unwritable(tmp_path, monkeypatch):
    """A registry path whose parent is a regular file, so no write can succeed."""
    blocker = tmp_path / "blocker"
    blocker.write_text("x")
    monkeypatch.setenv(R.ENV_VAR, str(blocker / "sub" / "databases.json"))


def _registered_lines(text: str):
    return [ln for ln in text.splitlines() if ln.startswith("registered in ")]


# ------------------------------------------------------------------------------- fakes

@pytest.fixture
def fake_download_nt(tmp_path, monkeypatch):
    def fake(outdir, **kwargs):
        nt = Path(str(outdir))
        nt.mkdir(parents=True, exist_ok=True)
        (nt / "nt.000.nhr").write_bytes(b"x")
        (nt / "nt.000.nin").write_bytes(b"x")
        tax = make_taxonomy(tmp_path / "fake_tax", "2026-06-11")
        return {"outdir": nt, "accession_index_path": None, "healthcheck": None,
                "taxonomy": {"outdir": tax, "nodes_path": tax / "nodes.dmp", "names_path": tax / "names.dmp"},
                "manifest": None, "manifest_path": None}
    monkeypatch.setattr("fillet.dbfetch.download_nt", fake)


def test_download_nt_registers_nt_and_taxonomy_with_one_line(tmp_path, regfile, fake_download_nt, capsys):
    out = tmp_path / "nt_out" / "2026-07-20"
    assert cli.main(["download-nt", "--outdir", str(out)]) == 0
    captured = capsys.readouterr()
    assert _registered_lines(captured.out) == ["registered in %s" % regfile]
    ids = sorted(e.id for e in R.load().entries)
    assert ids == ["nt-2026-07-20", "tax-2026-06-11"]
    assert {e.registered_how for e in R.load().entries} == {"built_by_fillet"}


def test_update_taxonomy_registers(tmp_path, regfile, monkeypatch, capsys):
    tax = make_taxonomy(tmp_path / "t", "2026-06-11")
    monkeypatch.setattr("fillet.dbfetch.download_taxonomy",
                        lambda outdir, **kw: {"outdir": tax, "nodes_path": tax / "nodes.dmp", "names_path": tax / "names.dmp"})
    assert cli.main(["update-taxonomy", "--outdir", str(tmp_path / "t")]) == 0
    assert _registered_lines(capsys.readouterr().out) == ["registered in %s" % regfile]
    (entry,) = R.load().entries
    assert entry.kind == "taxonomy" and entry.dates["taxonomy_date"] == "2026-06-11"


def test_build_kraken_db_registers_and_links(tmp_path, regfile, monkeypatch, capsys):
    tax = make_taxonomy(tmp_path / "w", "2026-06-11")
    nt = make_nt(tmp_path / "w", "2026-07-20")
    R.register(str(tax))
    R.register(str(nt))
    kdir = make_kraken(tmp_path / "w", "KrakenUniq-RefKingKeep_NT2026-07-20", "2026-07-20", tax)
    monkeypatch.setattr("fillet.dbfetch.build_kraken_db", lambda *a, **kw: {"db_dir": kdir, "manifest_path": kdir / "fillet_manifest.json"})
    rc = cli.main(["build-kraken-db", "--db-dir", str(tmp_path / "w" / "kraken"), "--blast-db-dir", str(nt),
                   "--nodes", str(tax / "nodes.dmp"), "--accession-index", str(nt / "idx.tsv.gz")])
    assert rc == 0
    assert _registered_lines(capsys.readouterr().out) == ["registered in %s" % regfile]
    k = R.find("kraken-NT2026-07-20")
    assert k.registered_how == "built_by_fillet" and k.links["built_from_nt"] == "nt-2026-07-20"
    assert k.links["built_from_taxonomy"] == "tax-2026-06-11"


def test_build_palaeo_db_registers_the_output_file(tmp_path, regfile, monkeypatch, capsys):
    out = tmp_path / "p" / "palaeo.sqlite"
    out.parent.mkdir()
    out.write_bytes(b"sqlite")
    (out.parent / "fillet_manifest.json").write_text(json.dumps(
        {"build_id": "FILLET-PALAEO-2026-09-01-aaaa1111", "artifact_type": "palaeo_db",
         "created_at": "2026-09-01T00:00:00+00:00", "file_fingerprints": {"palaeo.sqlite": {}}}))
    monkeypatch.setattr("fillet.palaeo_dbfetch.build_palaeo_db", lambda *a, **kw: {"output": out})
    assert cli.main(["build-palaeo-db", "--output", str(out)]) == 0
    assert _registered_lines(capsys.readouterr().out) == ["registered in %s" % regfile]
    (entry,) = R.load().entries
    assert entry.kind == "palaeo" and entry.path == str(out) and entry.build_id == "FILLET-PALAEO-2026-09-01-aaaa1111"


def test_build_db_registers_the_last_prefix(tmp_path, regfile, monkeypatch, capsys):
    prefix = make_last(tmp_path)
    monkeypatch.setattr("fillet.builddb.build_subset_db",
                        lambda **kw: {"n_taxids": 1, "n_sequences": 2, "output_prefix": str(prefix)})
    rc = cli.main(["build-db", "--taxids", "9606", "--nodes", "n", "--blast-db-dir", "b", "--out-prefix", str(prefix)])
    assert rc == 0
    assert _registered_lines(capsys.readouterr().out) == ["registered in %s" % regfile]
    (entry,) = R.load().entries
    assert entry.kind == "last" and entry.path == str(prefix)


# ------------------------------------------------------------------ failure tolerance

def test_unwritable_registry_never_fails_download_nt(tmp_path, unwritable, fake_download_nt, capsys):
    assert cli.main(["download-nt", "--outdir", str(tmp_path / "nt" / "2026-07-20")]) == 0
    captured = capsys.readouterr()
    assert _registered_lines(captured.out) == []
    notes = [ln for ln in captured.err.splitlines() if ln.startswith("note: could not record")]
    assert len(notes) == 1


def test_unwritable_registry_never_fails_the_other_commands(tmp_path, unwritable, monkeypatch, capsys):
    tax = make_taxonomy(tmp_path / "t", "2026-06-11")
    prefix = make_last(tmp_path)
    kdir = make_kraken(tmp_path / "w", "k", "2026-07-20", tax)
    monkeypatch.setattr("fillet.dbfetch.download_taxonomy",
                        lambda outdir, **kw: {"outdir": tax, "nodes_path": tax / "nodes.dmp", "names_path": tax / "names.dmp"})
    monkeypatch.setattr("fillet.dbfetch.build_kraken_db", lambda *a, **kw: {"db_dir": kdir})
    monkeypatch.setattr("fillet.builddb.build_subset_db", lambda **kw: {"n_taxids": 1, "n_sequences": 2, "output_prefix": str(prefix)})
    assert cli.main(["update-taxonomy", "--outdir", str(tmp_path / "t")]) == 0
    assert cli.main(["build-kraken-db", "--db-dir", "d", "--blast-db-dir", "b", "--nodes", "n", "--accession-index", "i"]) == 0
    assert cli.main(["build-db", "--taxids", "9606", "--nodes", "n", "--blast-db-dir", "b", "--out-prefix", str(prefix)]) == 0
    err = capsys.readouterr().err
    assert err.count("note: could not record") == 3


def test_corrupt_registry_does_not_fail_and_is_repaired(tmp_path, regfile, fake_download_nt, capsys):
    regfile.parent.mkdir(parents=True)
    regfile.write_text("{oops")
    assert cli.main(["download-nt", "--outdir", str(tmp_path / "nt" / "2026-07-20")]) == 0
    assert len(R.load().entries) == 2 and (regfile.parent / "databases.json.corrupt").exists()


def test_a_crash_inside_the_hook_is_swallowed(tmp_path, regfile, fake_download_nt, monkeypatch, capsys):
    def boom(items, **kw):
        raise RuntimeError("unexpected")
    monkeypatch.setattr("fillet.dbregistry.register_built", boom)
    assert cli.main(["download-nt", "--outdir", str(tmp_path / "nt" / "2026-07-20")]) == 0
    assert "note: could not record" in capsys.readouterr().err


def test_failed_builds_register_nothing(tmp_path, regfile, monkeypatch, capsys):
    def fail(*a, **kw):
        raise RuntimeError("download broke")
    monkeypatch.setattr("fillet.dbfetch.download_nt", fail)
    assert cli.main(["download-nt", "--outdir", str(tmp_path / "x")]) == 1
    assert not regfile.exists() and _registered_lines(capsys.readouterr().out) == []


def test_register_built_returns_false_and_prints_one_note(tmp_path, unwritable, capsys):
    ok = R.register_built([("taxonomy", str(make_taxonomy(tmp_path, "2026-06-11")))])
    out = capsys.readouterr()
    assert ok is False and out.out == "" and out.err.count("\n") == 1


def test_register_built_with_a_path_that_is_not_a_database_is_a_note_not_a_crash(tmp_path, regfile, capsys):
    assert R.register_built([("nt_blast", str(tmp_path / "nothing"))]) is False
    err = capsys.readouterr().err
    assert "Traceback" not in err and "does not exist" in err and not regfile.exists()
