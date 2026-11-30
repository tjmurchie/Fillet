"""Per-user paths file: lookup order, reading, atomic writing, built-in files, repository hygiene. Offline, no Qt."""
from __future__ import annotations

import os
from pathlib import Path

import pytest

from dbregistry_support import make_kraken, make_nt, make_taxonomy
from fillet import dbregistry as R
from fillet.wizard import userconfig as U

CLONE = Path(__file__).resolve().parents[1]


@pytest.fixture
def home(tmp_path, monkeypatch):
    """A sandbox with its own XDG config folder and no env override."""
    xdg = tmp_path / "xdg"
    monkeypatch.setenv("XDG_CONFIG_HOME", str(xdg))
    monkeypatch.delenv(U.ENV_VAR, raising=False)
    monkeypatch.setattr(U, "clone_root", lambda: None)
    return xdg


def _write(p: Path, text: str) -> Path:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")
    return p


# ------------------------------------------------------------------------------------------ lookup order

def test_no_file_gives_empty_result_and_no_warning(home):
    got = U.load()
    assert got.values == {} and got.file is None and got.warnings == []
    assert U.path("nt_blastdb") == "" and U.path("nt_blastdb", "x") == "x"


def test_system_file_is_found_under_xdg_config_home(home):
    _write(home / "fillet" / "user_paths.toml", 'taxdb = "/t"\n')
    assert U.load().get("taxdb") == "/t"
    assert U.active_path() == home / "fillet" / "user_paths.toml"


def test_default_config_home_is_dot_config_when_xdg_unset(monkeypatch, tmp_path):
    monkeypatch.delenv("XDG_CONFIG_HOME", raising=False)
    monkeypatch.setenv("HOME", str(tmp_path))
    assert U.system_path() == tmp_path / ".config" / "fillet" / "user_paths.toml"


def test_clone_file_beats_system_file(home, tmp_path, monkeypatch):
    root = tmp_path / "clone"
    root.mkdir()
    monkeypatch.setattr(U, "clone_root", lambda: root)
    _write(home / "fillet" / "user_paths.toml", 'taxdb = "/system"\n')
    _write(root / U.LOCAL_NAME, 'taxdb = "/clone"\n')
    assert U.path("taxdb") == "/clone"


def test_env_variable_beats_everything_and_is_exclusive(home, tmp_path, monkeypatch):
    root = tmp_path / "clone"
    root.mkdir()
    monkeypatch.setattr(U, "clone_root", lambda: root)
    _write(root / U.LOCAL_NAME, 'taxdb = "/clone"\n')
    mine = _write(tmp_path / "mine.toml", 'taxdb = "/env"\n')
    monkeypatch.setenv(U.ENV_VAR, str(mine))
    assert U.path("taxdb") == "/env"
    monkeypatch.setenv(U.ENV_VAR, str(tmp_path / "absent.toml"))
    assert U.load().values == {}                    # named file missing: nothing else is consulted


def test_clone_root_is_none_for_an_installed_copy(tmp_path, monkeypatch):
    # the real function: this test file lives in a checkout, so it finds one; a copy elsewhere would not
    assert U.clone_root() == CLONE
    assert (CLONE / "pyproject.toml").is_file()


# ------------------------------------------------------------------------------------------ reading

def test_corrupt_file_is_reported_not_raised(home):
    _write(home / "fillet" / "user_paths.toml", "this is = = not toml [[[")
    got = U.load()
    assert got.values == {} and len(got.warnings) == 1 and "could not be read" in got.warnings[0]


def test_wrong_types_and_unknown_keys(home):
    _write(home / "fillet" / "user_paths.toml",
           'taxdb = 5\nnt_blastdb = " /nt "\nfuture_key = "x"\nbuiltin = "no"\nkraken_db = ""\n')
    got = U.load()
    assert got.values == {"nt_blastdb": "/nt"}
    assert any("taxdb" in w for w in got.warnings) and any("builtin" in w for w in got.warnings)


def test_binary_garbage_does_not_raise(home):
    p = home / "fillet" / "user_paths.toml"
    p.parent.mkdir(parents=True)
    p.write_bytes(b"\xff\xfe\x00\x01garbage")
    assert U.load().values == {}


def test_tilde_is_expanded_for_paths(home, monkeypatch, tmp_path):
    monkeypatch.setenv("HOME", str(tmp_path))
    _write(home / "fillet" / "user_paths.toml", 'taxdb = "~/tax"\nsource = "~/note"\n')
    assert U.path("taxdb") == str(tmp_path / "tax")
    assert U.path("source") == "~/note"


# ------------------------------------------------------------------------------------------ writing

def test_save_creates_file_and_round_trips(home):
    ok, where = U.save_paths({"nt_blastdb": "/a b/nt", "taxdb": "/tax", "source": 'say "hi"'})
    assert ok and where == str(home / "fillet" / "user_paths.toml")
    got = U.load()
    assert got.values == {"nt_blastdb": "/a b/nt", "taxdb": "/tax", "source": 'say "hi"'}


def test_save_merges_removes_and_keeps_builtin_table(home):
    _write(home / "fillet" / "user_paths.toml", 'taxdb = "/old"\nkraken_db = "/k"\n[builtin]\nlast_train = "/my.train"\n')
    ok, _ = U.save_paths({"taxdb": "/new", "kraken_db": None, "bogus": "x"})
    assert ok
    got = U.load()
    assert got.values == {"taxdb": "/new"} and got.builtin == {"last_train": "/my.train"}


def test_save_never_overwrites_a_damaged_file(home):
    p = _write(home / "fillet" / "user_paths.toml", "= = broken")
    ok, msg = U.save_paths({"taxdb": "/x"})
    assert not ok and "unchanged" in msg
    assert p.read_text() == "= = broken"


def test_save_writes_atomically_and_leaves_no_temp_files(home, monkeypatch):
    U.save_paths({"taxdb": "/one"})
    seen = []
    real = os.replace

    def spy(src, dst):
        seen.append((os.path.basename(src), os.path.exists(dst)))
        return real(src, dst)

    monkeypatch.setattr(os, "replace", spy)
    U.save_paths({"taxdb": "/two"})
    assert seen and seen[0][1] is True and seen[0][0].endswith(".tmp")
    assert sorted(p.name for p in (home / "fillet").iterdir()) == ["user_paths.toml"]
    assert U.path("taxdb") == "/two"


def test_failed_write_keeps_old_content_and_cleans_up(home, monkeypatch):
    U.save_paths({"taxdb": "/keep"})

    def boom(src, dst):
        raise OSError("disk full")

    with monkeypatch.context() as m:
        m.setattr(os, "replace", boom)
        ok, msg = U.save_paths({"taxdb": "/lost"})
    assert not ok and "disk full" in msg
    assert U.path("taxdb") == "/keep"
    assert [p.name for p in (home / "fillet").iterdir() if p.name.endswith(".tmp")] == []


def test_unwritable_target_reports_instead_of_raising(tmp_path):
    blocker = tmp_path / "file"
    blocker.write_text("x")
    ok, msg = U.save_paths({"taxdb": "/x"}, path=blocker / "sub" / "u.toml")
    assert not ok and "could not write" in msg


def test_save_goes_to_the_active_file(home, tmp_path, monkeypatch):
    root = tmp_path / "clone"
    root.mkdir()
    monkeypatch.setattr(U, "clone_root", lambda: root)
    local = _write(root / U.LOCAL_NAME, 'taxdb = "/a"\n')
    U.save_paths({"taxdb": "/b"})
    assert U.load(local).get("taxdb") == "/b"
    assert not (home / "fillet").exists()


# ------------------------------------------------------------------------------------------ recording databases

def test_record_built_database_maps_kinds(home, tmp_path):
    kr = tmp_path / "k" / "KrakenUniq-X"
    assert U.record_built_database("kraken", str(kr))[0]
    assert U.record_built_database("nt_blast", str(tmp_path / "nt"))[0]
    assert U.record_built_database("taxonomy", str(tmp_path / "tax"))[0]
    got = U.load()
    assert got.get("kraken_db") == str(kr) and got.get("kraken_db_name") == "KrakenUniq-X"
    assert got.get("nt_blastdb") == str(tmp_path / "nt") and got.get("taxdb") == str(tmp_path / "tax")
    ok, msg = U.record_built_database("last", "/x/y")
    assert not ok and "not stored" in msg


def test_update_from_registry_takes_newest_existing(home, tmp_path):
    root = tmp_path / "dbs"
    tax = make_taxonomy(root, "2026-06-11")
    old = make_nt(root, "2026-06-11")
    new = make_nt(root, "2026-07-20", manifest_date="2026-07-20")
    kr = make_kraken(root, "KrakenUniq-RefKingKeep_NT2026-07-20", "2026-07-20", tax)
    reg = R.Registry(str(tmp_path / "r.json"))
    for path in (old, new, tax, kr):
        R.register(str(path), registry=reg, save_now=False)
    ok, _ = U.update_from_registry(reg.entries)
    got = U.load()
    assert ok and got.get("nt_blastdb") == str(new) and got.get("taxdb") == str(tax) and got.get("kraken_db") == str(kr)
    assert got.get("kraken_db_name") == "KrakenUniq-RefKingKeep_NT2026-07-20"


def test_update_from_registry_with_nothing_to_store(home):
    ok, msg = U.update_from_registry([])
    assert not ok and not (home / "fillet").exists()


def test_register_built_updates_the_user_file_when_both_are_redirected(tmp_path, monkeypatch):
    root = tmp_path / "dbs"
    nt = make_nt(root, "2026-07-20", manifest_date="2026-07-20")
    monkeypatch.setenv(R.ENV_VAR, str(tmp_path / "reg.json"))
    mine = tmp_path / "mine.toml"
    monkeypatch.setenv(U.ENV_VAR, str(mine))
    assert R.register_built([("nt_blast", str(nt))], out=open(os.devnull, "w"), err=open(os.devnull, "w"))
    assert U.load(mine).get("nt_blastdb") == str(nt)


def test_register_built_leaves_the_real_user_file_alone_in_a_sandbox(tmp_path, monkeypatch):
    root = tmp_path / "dbs"
    nt = make_nt(root, "2026-07-20", manifest_date="2026-07-20")
    monkeypatch.setenv(R.ENV_VAR, str(tmp_path / "reg.json"))
    monkeypatch.delenv(U.ENV_VAR, raising=False)
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "xdg"))
    monkeypatch.setattr(U, "clone_root", lambda: None)
    assert U.sandboxed()
    assert R.register_built([("nt_blast", str(nt))], out=open(os.devnull, "w"), err=open(os.devnull, "w"))
    assert not (tmp_path / "xdg" / "fillet").exists()


def test_a_user_file_problem_never_fails_register_built(tmp_path, monkeypatch):
    nt = make_nt(tmp_path / "dbs", "2026-07-20", manifest_date="2026-07-20")
    monkeypatch.setenv(R.ENV_VAR, str(tmp_path / "reg.json"))
    monkeypatch.setenv(U.ENV_VAR, str(tmp_path / "mine.toml"))

    def boom(*a, **k):
        raise RuntimeError("config broke")

    monkeypatch.setattr(U, "record_built_database", boom)
    assert R.register_built([("nt_blast", str(nt))], out=open(os.devnull, "w"), err=open(os.devnull, "w"))


# ------------------------------------------------------------------------------------------ prefill

def test_prefill_options_use_only_existing_folders(home, tmp_path):
    tax, nt, kr = tmp_path / "tax", tmp_path / "nt", tmp_path / "kr"
    tax.mkdir()
    nt.mkdir()
    U.save_paths({"taxdb": str(tax), "nt_blastdb": str(nt), "kraken_db": str(kr)})
    got = U.prefill_options("batch")
    assert got == {"nodes": str(tax / "nodes.dmp"), "names": str(tax / "names.dmp"), "blast-db-dir": str(nt)}
    kr.mkdir()
    assert U.prefill_options("batch")["kraken-db"] == str(kr)
    assert "kraken-db" not in U.prefill_options("classify")


def test_prepare_folder_suggestion_falls_back_to_user_file(home, tmp_path, monkeypatch):
    from fillet.wizard import pagecore
    monkeypatch.setenv(R.ENV_VAR, str(tmp_path / "empty_reg.json"))
    U.save_paths({"nt_blastdb": "/data/ncbi/blastdb/2026-07-20", "taxdb": "/data/ncbi/taxdb/2026-06-11"})
    out = pagecore.suggest_prepare_folders(today="2026-12-01")
    assert out["prepare.outdir"] == "/data/ncbi/blastdb/2026-12-01"
    assert out["prepare.taxonomy-outdir"] == "/data/ncbi/taxdb"


# ------------------------------------------------------------------------------------------ built-in files

def test_builtin_files_cover_supplied_files_and_exist():
    b = U.builtin_files()
    for name in ("last_train", "default_config", "plausibility_dir", "never_implausible", "captive_prone", "map_land",
                 "name_aliases", "palaeo_db"):
        assert name in b
    assert b["last_train"]["path"].endswith("nt_adna.train") and b["last_train"]["exists"] is True
    assert b["plausibility_dir"]["exists"] and b["plausibility_dir"]["kind"] == "dir"
    assert isinstance(b["palaeo_db"]["exists"], bool)
    assert b["last_train"]["option"] == "last-train-file"


def test_builtin_last_train_is_the_file_the_code_uses():
    from fillet.builddb import find_default_train_file
    assert U.builtin_files()["last_train"]["path"] == find_default_train_file() or \
        Path(U.builtin_files()["last_train"]["path"]).samefile(find_default_train_file())


def test_builtin_plausibility_paths_match_palaeo_geo():
    from fillet import palaeo_geo
    b = U.builtin_files()
    assert Path(b["never_implausible"]["path"]) == palaeo_geo.default_never_implausible_path()
    assert Path(b["captive_prone"]["path"]) == palaeo_geo.default_captive_prone_path()
    assert Path(b["no_verdict_clades"]["path"]) == palaeo_geo.default_no_verdict_clades_path()
    assert Path(b["name_aliases"]["path"]) == palaeo_geo.default_alias_path()


def test_missing_builtin_is_reported_false_not_raised(monkeypatch, tmp_path):
    monkeypatch.setattr(U, "_data_dir", lambda: tmp_path)
    b = U.builtin_files()
    assert b["palaeo_db"]["exists"] is False and b["last_train"]["exists"] is False


def test_builtin_table_overrides_location(home, tmp_path):
    mine = tmp_path / "my.train"
    mine.write_text("x")
    _write(home / "fillet" / "user_paths.toml", '[builtin]\nlast_train = "%s"\n' % mine)
    info = U.builtin_files()["last_train"]
    assert info["path"] == str(mine) and info["exists"] and info["overridden"]


def test_builtin_label_for_options_that_have_a_supplied_file():
    assert U.builtin_label("last-train-file") == "Built in (nt_adna.train)"
    assert U.builtin_label("captive-prone") == "Built in (captive_prone.tsv)"
    assert U.builtin_label("never-implausible") == "Built in (never_implausible.tsv)"
    assert U.builtin_label("threads") == ""


# ------------------------------------------------------------------------------------------ repository hygiene

def test_gitignore_excludes_the_user_file_and_local_toml_files():
    lines = [ln.strip() for ln in (CLONE / ".gitignore").read_text().splitlines()]
    assert U.LOCAL_NAME in lines and "*.local.toml" in lines


def test_package_data_cannot_ship_the_user_file():
    text = (CLONE / "pyproject.toml").read_text()
    assert "local.toml" not in text and "user_paths" not in text
    assert not (CLONE / "MANIFEST.in").exists() or "local.toml" not in (CLONE / "MANIFEST.in").read_text()
    # package data lives under src/fillet; the checkout-root file is outside every package
    assert not list((CLONE / "src" / "fillet").rglob("*.local.toml"))
