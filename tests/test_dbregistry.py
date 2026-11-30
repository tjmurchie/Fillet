"""Core of the local database registry: round trip, tolerant load, atomic write, location, forget."""
from __future__ import annotations

import json
import os

import pytest

from fillet import dbregistry as R

from dbregistry_support import make_nt, make_taxonomy


@pytest.fixture
def regfile(tmp_path, monkeypatch):
    path = tmp_path / "cfg" / "databases.json"
    monkeypatch.setenv(R.ENV_VAR, str(path))
    return path


def test_env_override_wins(regfile, monkeypatch):
    monkeypatch.setenv("XDG_CONFIG_HOME", "/somewhere/else")
    assert R.registry_path() == str(regfile)


def test_xdg_config_home_is_honoured(tmp_path, monkeypatch):
    monkeypatch.delenv(R.ENV_VAR, raising=False)
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "xdg"))
    assert R.registry_path() == str(tmp_path / "xdg" / "fillet" / "databases.json")


def test_default_location_is_dot_config(tmp_path, monkeypatch):
    monkeypatch.delenv(R.ENV_VAR, raising=False)
    monkeypatch.delenv("XDG_CONFIG_HOME", raising=False)
    monkeypatch.setenv("HOME", str(tmp_path))
    assert R.registry_path() == str(tmp_path / ".config" / "fillet" / "databases.json")


def test_missing_file_gives_empty_registry_without_warning(regfile):
    reg = R.load()
    assert reg.entries == [] and reg.warnings == [] and not reg.corrupt


def test_round_trip(regfile, tmp_path):
    nt = make_nt(tmp_path, "2026-07-20", manifest_date="2026-07-20")
    entry = R.register(str(nt))
    assert entry.id == "nt-2026-07-20" and entry.kind == "nt_blast"
    assert entry.dates == {"nt_snapshot_date": "2026-07-20"} and entry.date_sources["nt_snapshot_date"] == "manifest"
    assert entry.build_id == "FILLET-NT-2026-07-20-abcd1234" and entry.size_bytes == 123
    assert entry.manifest_path.endswith("fillet_manifest.json")
    raw = json.loads(regfile.read_text())
    assert raw["schema_version"] == R.SCHEMA_VERSION and len(raw["entries"]) == 1
    again = R.load()
    assert [e.to_dict() for e in again.entries] == [entry.to_dict()]
    assert R.find("nt-2026-07-20").path == str(nt)
    assert [e.id for e in R.list_entries("nt_blast")] == ["nt-2026-07-20"] and R.list_entries("kraken") == []


def test_register_same_path_updates_instead_of_duplicating(regfile, tmp_path):
    tax = make_taxonomy(tmp_path, "2026-06-11")
    first = R.register(str(tax), notes="one")
    second = R.register(str(tax), notes="two")
    assert first.id == second.id and len(R.load().entries) == 1 and R.load().entries[0].notes == "two"


def test_taxonomy_file_path_is_stored_as_its_folder(regfile, tmp_path):
    tax = make_taxonomy(tmp_path, "2026-06-11")
    entry = R.register(str(tax / "nodes.dmp"))
    assert entry.kind == "taxonomy" and entry.path == str(tax) and entry.dates == {"taxonomy_date": "2026-06-11"}


def test_folder_date_is_labelled_and_explicit_date_overrides(regfile, tmp_path):
    nt = make_nt(tmp_path, "2026-07-27")
    entry = R.register(str(nt), dates={"nt_snapshot_date": "2026-07-20"})
    assert entry.dates["nt_snapshot_date"] == "2026-07-20" and entry.date_sources["nt_snapshot_date"] == "explicit"
    plain = R.register(str(make_nt(tmp_path / "b", "2026-01-02")))
    assert plain.date_sources["nt_snapshot_date"] == "folder_name"


def test_bad_inputs_raise_registry_error(regfile, tmp_path):
    nt = make_nt(tmp_path, "2026-07-20")
    with pytest.raises(R.RegistryError):
        R.register(str(nt), dates={"nt_snapshot_date": "July 20"})
    with pytest.raises(R.RegistryError):
        R.register(str(nt), dates={"bogus": "2026-01-01"})
    with pytest.raises(R.RegistryError):
        R.register(str(tmp_path / "not_a_db"))
    with pytest.raises(R.RegistryError):
        R.register(str(nt), kind="nonsense")


def test_id_collision_between_different_paths_gets_a_suffix(regfile, tmp_path):
    a = R.register(str(make_nt(tmp_path / "a", "2026-07-20")))
    b = R.register(str(make_nt(tmp_path / "b", "2026-07-20")))
    assert (a.id, b.id) == ("nt-2026-07-20", "nt-2026-07-20-2")
    with pytest.raises(R.RegistryError):
        R.register(str(make_nt(tmp_path / "c", "2026-07-21")), entry_id="nt-2026-07-20")


@pytest.mark.parametrize("content", ["{not json", "[]", '{"entries": 5}', "", "\x00\x01"])
def test_corrupt_file_is_tolerated(regfile, content):
    regfile.parent.mkdir(parents=True)
    regfile.write_text(content)
    reg = R.load()
    assert reg.entries == [] and reg.corrupt and reg.warnings


def test_corrupt_file_is_backed_up_before_the_next_save(regfile, tmp_path):
    regfile.parent.mkdir(parents=True)
    regfile.write_text("{broken")
    R.register(str(make_taxonomy(tmp_path, "2026-06-11")))
    assert (regfile.parent / "databases.json.corrupt").read_text() == "{broken"
    assert len(R.load().entries) == 1


def test_bad_entries_are_skipped_with_a_warning(regfile):
    regfile.parent.mkdir(parents=True)
    good = {"id": "a", "kind": "kraken", "path": "/x"}
    regfile.write_text(json.dumps({"schema_version": 1, "entries": [good, {"id": "b"}, 7, dict(good)]}))
    reg = R.load()
    assert [e.id for e in reg.entries] == ["a"] and len(reg.warnings) == 3


def test_newer_schema_is_read_but_never_overwritten(regfile, tmp_path):
    regfile.parent.mkdir(parents=True)
    text = json.dumps({"schema_version": 99, "entries": [{"id": "a", "kind": "kraken", "path": "/x"}]})
    regfile.write_text(text)
    reg = R.load()
    assert reg.newer and [e.id for e in reg.entries] == ["a"]
    with pytest.raises(R.RegistryError):
        R.register(str(make_taxonomy(tmp_path, "2026-06-11")))
    assert regfile.read_text() == text


def test_migrate_scaffold_runs_registered_steps(monkeypatch):
    monkeypatch.setattr(R, "SCHEMA_VERSION", 2)
    monkeypatch.setitem(R.MIGRATIONS, 1, lambda raw: dict(raw, migrated=True))
    out = R.migrate({"schema_version": 1, "entries": []})
    assert out["schema_version"] == 2 and out["migrated"] is True
    with pytest.raises(ValueError):
        R.migrate({"schema_version": "x"})


def test_save_is_atomic_failure_keeps_the_old_file(regfile, tmp_path, monkeypatch):
    R.register(str(make_taxonomy(tmp_path, "2026-06-11")))
    before = regfile.read_text()

    def boom(src, dst):
        raise OSError("disk full")

    monkeypatch.setattr(R.os, "replace", boom)
    with pytest.raises(R.RegistryError):
        R.register(str(make_nt(tmp_path, "2026-07-20")))
    monkeypatch.undo()
    assert regfile.read_text() == before
    assert [p.name for p in regfile.parent.iterdir() if p.name.endswith(".tmp")] == []


def test_save_uses_a_temporary_file_in_the_same_folder(regfile, tmp_path, monkeypatch):
    seen = {}
    real = os.replace

    def spy(src, dst):
        seen["src"], seen["dst"] = src, dst
        return real(src, dst)

    monkeypatch.setattr(R.os, "replace", spy)
    R.register(str(make_taxonomy(tmp_path, "2026-06-11")))
    assert os.path.dirname(seen["src"]) == os.path.dirname(seen["dst"]) == str(regfile.parent)
    assert seen["src"].endswith(".tmp") and seen["dst"] == str(regfile)


def test_unwritable_location_raises_registry_error(tmp_path, monkeypatch):
    blocker = tmp_path / "file"
    blocker.write_text("x")
    monkeypatch.setenv(R.ENV_VAR, str(blocker / "sub" / "databases.json"))
    with pytest.raises(R.RegistryError):
        R.register(str(make_taxonomy(tmp_path, "2026-06-11")))


def test_forget_removes_only_the_entry_never_files(regfile, tmp_path):
    nt = make_nt(tmp_path, "2026-07-20")
    before = sorted(p.name for p in nt.iterdir())
    R.register(str(nt))
    gone = R.forget("nt-2026-07-20")
    assert gone.path == str(nt) and R.load().entries == []
    assert sorted(p.name for p in nt.iterdir()) == before
    with pytest.raises(R.RegistryError):
        R.forget("nt-2026-07-20")


def test_forget_clears_links_that_pointed_at_it(regfile, tmp_path):
    from dbregistry_support import make_kraken
    tax = make_taxonomy(tmp_path, "2026-06-11")
    nt = make_nt(tmp_path, "2026-07-20")
    R.register(str(tax))
    R.register(str(nt))
    k = R.register(str(make_kraken(tmp_path, "KrakenUniq-RefKingKeep_NT2026-07-20", "2026-07-20", tax)))
    assert k.links["built_from_nt"] == "nt-2026-07-20" and k.links["built_from_taxonomy"] == "tax-2026-06-11"
    R.forget("nt-2026-07-20", save_now=True)
    assert "built_from_nt" not in R.find(k.id).links


def test_load_returns_a_fresh_object_each_time(regfile, tmp_path):
    R.register(str(make_taxonomy(tmp_path, "2026-06-11")))
    a, b = R.load(), R.load()
    a.entries.clear()
    assert len(b.entries) == 1
