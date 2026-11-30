"""``fillet db list|register|forget|scan`` (registry file always under tmp_path)."""
from __future__ import annotations

import json

import pytest

from fillet import cli, dbregistry as R

from dbregistry_support import make_kraken, make_nt, make_taxonomy


@pytest.fixture
def regfile(tmp_path, monkeypatch):
    path = tmp_path / "cfg" / "databases.json"
    monkeypatch.setenv(R.ENV_VAR, str(path))
    return path


def test_list_on_an_empty_registry(regfile, capsys):
    assert cli.main(["db", "list"]) == 0
    assert "No databases registered" in capsys.readouterr().out


def test_register_then_list_shows_dates(regfile, tmp_path, capsys):
    nt = make_nt(tmp_path, "2026-07-20", manifest_date="2026-07-20")
    assert cli.main(["db", "register", str(nt)]) == 0
    capsys.readouterr()
    assert cli.main(["db", "list"]) == 0
    out = capsys.readouterr().out
    assert "nt-2026-07-20" in out and "2026-07-20" in out and "registered_manually" in out and str(nt) in out
    assert cli.main(["db", "list", "--json", "--kind", "nt_blast"]) == 0
    assert json.loads(capsys.readouterr().out)[0]["id"] == "nt-2026-07-20"


def test_register_options(regfile, tmp_path, capsys):
    tax = make_taxonomy(tmp_path, "2026-06-11", dump_date="2026-06-11")
    nt = make_nt(tmp_path, "2026-07-27")
    R.register(str(tax))
    kr = make_kraken(tmp_path, "k", None, None, manifest=False)
    assert cli.main(["db", "register", str(nt), "--id", "mynt", "--nt-snapshot-date", "2026-07-20", "--notes", "hi"]) == 0
    assert cli.main(["db", "register", str(kr), "--nt-snapshot-date", "2026-07-20", "--taxonomy-date", "2026-06-11",
                     "--link-nt", "mynt", "--link-taxonomy", "tax-2026-06-11", "--skew-note", "intended"]) == 0
    reg = R.load()
    assert reg.find("mynt").dates["nt_snapshot_date"] == "2026-07-20" and reg.find("mynt").notes == "hi"
    k = next(e for e in reg.entries if e.kind == "kraken")
    assert k.links == {"skew_note": "intended", "built_from_nt": "mynt", "built_from_taxonomy": "tax-2026-06-11"}
    assert R.propose_combinations(reg.entries)[0].skew.level == "info"


def test_register_checks_link_ids_against_the_registry(regfile, tmp_path, capsys):
    nt = make_nt(tmp_path, "2026-07-20")
    tax = make_taxonomy(tmp_path, "2026-06-11")
    kr = make_kraken(tmp_path, "k", None, None, manifest=False)
    R.register(str(nt))
    R.register(str(tax))
    assert cli.main(["db", "register", str(kr), "--link-nt", "no-such-id"]) == 1
    assert "--link-nt no-such-id is not in the registry" in capsys.readouterr().err
    assert cli.main(["db", "register", str(kr), "--link-nt", "tax-2026-06-11"]) == 1
    assert "not a nt_blast one" in capsys.readouterr().err
    assert cli.main(["db", "register", str(kr), "--link-taxonomy", "nt-2026-07-20"]) == 1
    assert not any(e.kind == "kraken" for e in R.load().entries)
    assert cli.main(["db", "register", str(kr), "--link-nt", "nt-2026-07-20", "--link-taxonomy", "tax-2026-06-11"]) == 0


def test_register_errors_exit_1(regfile, tmp_path, capsys):
    assert cli.main(["db", "register", str(tmp_path / "missing"), "--kind", "nt_blast"]) == 1
    assert cli.main(["db", "register", str(tmp_path)]) == 1
    assert "Error:" in capsys.readouterr().err
    assert not regfile.exists()


def test_forget_leaves_files(regfile, tmp_path, capsys):
    nt = make_nt(tmp_path, "2026-07-20")
    R.register(str(nt))
    assert cli.main(["db", "forget", "nt-2026-07-20"]) == 0
    assert (nt / "nt.000.nhr").exists() and R.load().entries == []
    assert cli.main(["db", "forget", "nt-2026-07-20"]) == 1


def test_scan_is_read_only_without_the_flag(regfile, tmp_path, capsys):
    make_nt(tmp_path, "2026-07-20")
    make_taxonomy(tmp_path, "2026-06-11")
    assert cli.main(["db", "scan", str(tmp_path)]) == 0
    out = capsys.readouterr().out
    assert "nt-2026-07-20" in out and "new" in out and "nothing was registered" in out
    assert not regfile.exists()


def test_scan_register_adds_and_reports(regfile, tmp_path, capsys):
    make_nt(tmp_path, "2026-07-20")
    assert cli.main(["db", "scan", str(tmp_path), "--register"]) == 0
    out = capsys.readouterr().out
    assert "registered in %s" % regfile in out
    assert [e.id for e in R.load().entries] == ["nt-2026-07-20"]
    assert cli.main(["db", "scan", str(tmp_path), "--register", "--json"]) == 0
    assert json.loads(capsys.readouterr().out.split("\n", 0)[0])[0]["status"] == "known"


def test_scan_register_into_unwritable_registry_exits_1(tmp_path, monkeypatch, capsys):
    blocker = tmp_path / "b"
    blocker.write_text("x")
    monkeypatch.setenv(R.ENV_VAR, str(blocker / "x" / "databases.json"))
    make_nt(tmp_path / "d", "2026-07-20")
    assert cli.main(["db", "scan", str(tmp_path / "d"), "--register"]) == 1
    assert "Error:" in capsys.readouterr().err


def test_db_needs_a_subcommand():
    with pytest.raises(SystemExit):
        cli.main(["db"])
