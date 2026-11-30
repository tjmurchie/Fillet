"""Qt-free tests of the database consistency work: one taxonomy date source, the NT/Kraken/taxonomy pairing check, saved
paths versus the registry (never switched silently), completion markers of detached builds, the sandbox rule and the
generated prepare script's marker call. Fake folders only; nothing is built and no large file is read."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from fillet import dbregistry as R
from fillet.wizard import completion, dbstatus, pagecore, userconfig

NT_DATE = "2026-07-20"


def _utime(path: Path, text_epoch: int) -> None:
    os.utime(path, (text_epoch, text_epoch))


def _make_nt(root: Path, name: str, manifest_date: str = "") -> Path:
    nt = root / "blastdb" / name
    nt.mkdir(parents=True)
    (nt / "nt.000.nhr").write_bytes(b"x")
    (nt / "nt.000.nin").write_bytes(b"x")
    (nt / "nt.nal").write_text("TITLE nt\n")
    if manifest_date:
        (nt / "fillet_manifest.json").write_text(json.dumps({"source": {"nt_snapshot_date": manifest_date}}))
    return nt


def _make_tax(root: Path, name: str, epoch: int = 1781000000) -> Path:
    tax = root / "taxdb" / name
    tax.mkdir(parents=True)
    (tax / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n")
    (tax / "names.dmp").write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n")
    _utime(tax / "nodes.dmp", epoch)
    return tax


def _make_kraken(root: Path, name: str, nt_date: str = NT_DATE, tax_version: str = "2026-06-09", tax_path: str = "") -> Path:
    kr = root / "kraken" / name
    kr.mkdir(parents=True)
    (kr / "database.kdb").write_bytes(b"k")
    (kr / "database.idx").write_bytes(b"i")
    (kr / "taxDB").write_bytes(b"t")
    (kr / "fillet_manifest.json").write_text(json.dumps({
        "build_id": "B1", "created_at": "2026-09-09T00:00:00+00:00",
        "source": {"nt_snapshot_date": nt_date, "ncbi_taxonomy": {"version": tax_version, "path": tax_path}}}))
    return kr


@pytest.fixture
def env(tmp_path, monkeypatch):
    monkeypatch.setenv("FILLET_USER_PATHS", str(tmp_path / "user_paths.toml"))
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(tmp_path / "registry.json"))
    monkeypatch.setenv("FILLET_LAUNCHED_RUNS", str(tmp_path / "launched_runs.json"))
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "cfg"))
    return tmp_path


# ------------------------------------------------------------------------------------------------ taxonomy date

def test_taxonomy_info_file_date_and_folder(tmp_path):
    tax = _make_tax(tmp_path, "2026-06-11")
    info = dbstatus.taxonomy_info(str(tax))
    assert info.dump == "2026-06-09" and info.dump_source == "file date" and info.folder == "2026-06-11"
    assert info.display == "taxonomy file date 2026-06-09 (folder 2026-06-11)"
    assert dbstatus.taxonomy_info(str(tax / "nodes.dmp")).display == info.display        # a nodes.dmp path works too


def test_taxonomy_info_prefers_kraken_manifest_record(tmp_path):
    tax = _make_tax(tmp_path, "2026-06-11", epoch=_epoch("2026-06-12"))
    kr = _make_kraken(tmp_path, "k", tax_version="2026-06-12", tax_path=str(tax))
    info = dbstatus.taxonomy_info(str(tax), str(kr))
    assert info.dump == "2026-06-12" and info.dump_source == "Kraken manifest"
    assert info.display == "taxonomy dump 2026-06-12 (folder 2026-06-11)"


def test_taxonomy_info_same_dates_and_missing(tmp_path):
    tax = _make_tax(tmp_path, "2026-06-09")
    assert dbstatus.taxonomy_info(str(tax)).display == "taxonomy file date 2026-06-09"
    bare = tmp_path / "taxdb" / "2026-01-02"
    bare.mkdir(parents=True)
    assert dbstatus.taxonomy_info(str(bare)).display == "taxonomy folder 2026-01-02 (dump date not available)"
    assert dbstatus.taxonomy_info("").display == "taxonomy date not recorded"


def test_every_surface_uses_the_same_taxonomy_text(tmp_path):
    from fillet.wizard import provenance
    tax = _make_tax(tmp_path, "2026-06-11")
    nt = _make_nt(tmp_path, NT_DATE)
    kr = _make_kraken(tmp_path, "k", tax_path=str(tax))
    expected = dbstatus.taxonomy_display(str(tax), str(kr))
    facts = pagecore.database_facts(str(tax / "nodes.dmp"), str(tax / "names.dmp"), str(nt), str(kr))
    assert facts.taxonomy == expected
    provenance._db_dates_cached.cache_clear()
    assert expected.endswith(provenance.db_dates(str(nt), str(tax / "nodes.dmp"), str(kr))["taxonomy"])
    st = dbstatus.check_part("taxonomy", str(tax), str(kr))
    assert dbstatus.headline(st) == expected
    assert expected[0].upper() + expected[1:] in dbstatus.detail_lines(st)[0]


def _epoch(day: str) -> int:
    from datetime import datetime, timezone
    return int(datetime.strptime(day + " 12:00", "%Y-%m-%d %H:%M").replace(tzinfo=timezone.utc).timestamp())


def test_one_taxonomy_date_on_the_databases_page_tyler_like_folders(tmp_path):
    """Folder named 2026-06-11, dump 2026-06-12: the Kraken line shows the manifest VERSION, never the folder name."""
    from fillet.wizard import preflight
    tax = _make_tax(tmp_path, "2026-06-11", epoch=_epoch("2026-06-12"))
    nt = _make_nt(tmp_path, "2026-07-20", "2026-07-20")
    kr = _make_kraken(tmp_path, "kraken-uniq_nt_db", tax_version="2026-06-12", tax_path=str(tax))
    facts = pagecore.database_facts(str(tax / "nodes.dmp"), str(tax / "names.dmp"), str(nt), str(kr))
    assert facts.taxonomy == "taxonomy dump 2026-06-12 (folder 2026-06-11)"
    assert "taxonomy 2026-06-12 (manifest)" in facts.kraken and "2026-06-11" not in facts.kraken
    assert not [i for i in preflight.check_db_dates(str(tax / "nodes.dmp"), str(nt), str(kr))
                if i.code in ("DB_DATE_MISMATCH", "DB_DATE_UNKNOWN")]
    assert not [t for t in facts.consistency if "could not be determined" in t[1]]


def test_check_db_dates_uses_the_dump_date_for_an_undated_folder_and_flags_a_real_difference(tmp_path):
    from fillet.wizard import preflight
    tax = _make_tax(tmp_path, "latest", epoch=_epoch("2026-06-12"))
    kr = _make_kraken(tmp_path, "k", tax_version="2026-06-12", tax_path=str(tax))
    assert not [i for i in preflight.check_db_dates(str(tax / "nodes.dmp"), None, str(kr))]
    other = _make_kraken(tmp_path, "k2", tax_version="2026-01-02", tax_path="/elsewhere/2026-01-02")
    issues = preflight.check_db_dates(str(tax / "nodes.dmp"), None, str(other))
    assert [i.code for i in issues] == ["DB_DATE_MISMATCH"] and "2026-01-02" in issues[0].message


REAL_TAX = os.environ.get("FILLET_TEST_TAXDB") or os.path.join(os.sep, "nonexistent-fillet-test-data", "taxdb")
REAL_KRAKEN = os.environ.get("FILLET_TEST_KRAKEN_OLD_DB") or os.path.join(os.sep, "nonexistent-fillet-test-data", "kraken_old_db")


@pytest.mark.skipif(not os.path.isfile(REAL_TAX + "/nodes.dmp"), reason="the real taxonomy folder is not on this machine")
def test_real_taxonomy_read_only():
    """Read only: stats nodes.dmp and, when present, reads the small Kraken manifest. Nothing is written."""
    info = dbstatus.taxonomy_info(REAL_TAX, REAL_KRAKEN if os.path.isdir(REAL_KRAKEN) else "")
    assert info.folder == "2026-06-11" and info.dump
    assert info.display.startswith(("taxonomy dump ", "taxonomy file date ")) and "(folder 2026-06-11)" in info.display


# ------------------------------------------------------------------------------------------------ pairing

def test_pairing_paired(tmp_path):
    tax = _make_tax(tmp_path, "2026-06-11")
    nt = _make_nt(tmp_path, NT_DATE)
    kr = _make_kraken(tmp_path, "k", tax_path=str(tax))
    p = dbstatus.pairing_check(str(nt), str(tax), str(kr))
    assert p.nt == "paired" and p.tax == "paired" and p.all_paired
    assert p.nt_text.startswith("NT snapshot: paired")


def test_pairing_nt_not_paired_names_both_dates(tmp_path):
    tax = _make_tax(tmp_path, "2026-06-11")
    nt = _make_nt(tmp_path, "2026-09-14")
    kr = _make_kraken(tmp_path, "k", tax_path=str(tax))
    p = dbstatus.pairing_check(str(nt), str(tax), str(kr))
    assert p.nt == "not_paired" and p.any_not_paired
    assert "NOT paired (NT 2026-09-14 vs Kraken built from 2026-07-20)" in p.nt_text


def test_pairing_taxonomy_not_paired(tmp_path):
    tax = _make_tax(tmp_path, "2026-06-11")
    other = _make_tax(tmp_path, "2026-10-01", epoch=1790000000)
    nt = _make_nt(tmp_path, NT_DATE)
    kr = _make_kraken(tmp_path, "k", tax_path=str(tax))
    p = dbstatus.pairing_check(str(nt), str(other), str(kr))
    assert p.tax == "not_paired" and "NOT paired" in p.tax_text and "Kraken built with taxonomy 2026-06-09" in p.tax_text


def test_pairing_makes_no_claim_without_kraken_or_manifest(tmp_path):
    tax = _make_tax(tmp_path, "2026-06-11")
    nt = _make_nt(tmp_path, NT_DATE)
    none = dbstatus.pairing_check(str(nt), str(tax), "")
    assert none.nt == "no_kraken" and not none.all_paired and "paired (" not in none.nt_text
    bare = tmp_path / "kraken" / "bare"
    bare.mkdir(parents=True)
    (bare / "database.kdb").write_bytes(b"k")
    (bare / "database.idx").write_bytes(b"i")
    (bare / "taxDB").write_bytes(b"t")
    unknown = dbstatus.pairing_check(str(nt), str(tax), str(bare))
    assert unknown.nt == "unknown" and unknown.tax == "unknown" and "no build manifest" in unknown.nt_text


def test_pagecore_never_claims_consistency_without_a_kraken_manifest(tmp_path):
    tax = _make_tax(tmp_path, "2026-06-11")
    nt = _make_nt(tmp_path, NT_DATE)
    facts = pagecore.database_facts(str(tax / "nodes.dmp"), str(tax / "names.dmp"), str(nt), None)
    text = " ".join(t for _lvl, t in facts.consistency)
    assert "consistent with the Kraken" not in text and "dates agree" not in text
    assert "No screening database is set" in text
    kr = _make_kraken(tmp_path, "k", tax_path=str(tax))
    facts = pagecore.database_facts(str(tax / "nodes.dmp"), str(tax / "names.dmp"), str(nt), str(kr))
    levels = dict((t.split(":")[0], lvl) for lvl, t in facts.consistency if t.startswith(("NT snapshot", "Taxonomy")))
    assert levels == {"NT snapshot": "ok", "Taxonomy": "ok"}


def test_pagecore_warns_when_nt_is_not_the_kraken_snapshot(tmp_path):
    tax = _make_tax(tmp_path, "2026-06-11")
    nt = _make_nt(tmp_path, "2026-09-14")
    kr = _make_kraken(tmp_path, "k", tax_path=str(tax))
    facts = pagecore.database_facts(str(tax / "nodes.dmp"), str(tax / "names.dmp"), str(nt), str(kr))
    assert any(lvl == "warning" and "NOT paired (NT 2026-09-14 vs Kraken built from 2026-07-20)" in t for lvl, t in facts.consistency)


def test_check_all_carries_the_pairing_verdict(tmp_path):
    tax = _make_tax(tmp_path, "2026-06-11")
    nt = _make_nt(tmp_path, "2026-09-14")
    kr = _make_kraken(tmp_path, "k", tax_path=str(tax))
    status = dbstatus.check_all({"nt": str(nt), "taxonomy": str(tax), "kraken": str(kr)})
    assert status.all_valid and status.pairing.nt == "not_paired"


# ------------------------------------------------------------------------------------------------ saved paths vs registry

def _register(root: Path, nt: Path, tax: Path = None, kr: Path = None) -> None:
    items = [("nt_blast", str(nt))]
    if tax is not None:
        items.append(("taxonomy", str(tax)))
    if kr is not None:
        items.append(("kraken", str(kr)))
    reg = R.load()
    for kind, path in items:
        R.register(path, kind, how="built_by_fillet", registry=reg, save_now=False)
    R.save(reg)


def test_newer_registered_nt_is_offered_never_switched(env):
    old = _make_nt(env, "2026-07-20", "2026-07-20")
    new = _make_nt(env, "2026-09-14", "2026-09-14")
    userconfig.save_paths({"nt_blastdb": str(old)})
    _register(env, old)
    _register(env, new)
    notices = dbstatus.newer_than_saved()
    assert [n.part for n in notices] == ["nt"]
    n = notices[0]
    assert n.new_path == str(new) and n.stored_path == str(old)
    assert n.text == "A newer database was built (NT 2026-09-14): use it?"
    assert userconfig.load().get("nt_blastdb") == str(old)            # nothing was switched
    assert dbstatus.configured_paths()["nt"] == str(old)               # the saved path still wins
    assert any("saved path" in line and str(new) in line for line in dbstatus.saved_vs_registry_differences())


def test_keep_saved_paths_is_remembered_and_use_it_saves(env):
    old = _make_nt(env, "2026-07-20", "2026-07-20")
    new = _make_nt(env, "2026-09-14", "2026-09-14")
    userconfig.save_paths({"nt_blastdb": str(old)})
    _register(env, old)
    _register(env, new)
    n = dbstatus.newer_than_saved()[0]
    assert dbstatus.decline_notice(n)
    assert dbstatus.newer_than_saved() == []
    assert [x.part for x in dbstatus.newer_than_saved(include_dismissed=True)] == ["nt"]
    ok, _ = dbstatus.accept_notice(n)
    assert ok and userconfig.load().get("nt_blastdb") == str(new)
    assert dbstatus.newer_than_saved(include_dismissed=True) == []


def test_dismissal_file_lives_in_the_user_config_folder_not_the_checkout(env, monkeypatch):
    cfg = env / "xdg"
    monkeypatch.delenv("FILLET_USER_PATHS", raising=False)
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)
    monkeypatch.delenv("FILLET_SANDBOX", raising=False)
    monkeypatch.delenv("FILLET_DB_REGISTRY", raising=False)
    monkeypatch.setenv("XDG_CONFIG_HOME", str(cfg))
    path = userconfig.dismissed_path()
    assert path == cfg / "fillet" / "user_paths.dismissed.json"
    root = userconfig.clone_root()
    assert root is None or root not in path.parents
    assert userconfig.dismiss_notice("k1") and userconfig.dismissed_notices() == ["k1"]
    monkeypatch.setenv("FILLET_USER_PATHS", str(env / "p" / "mine.toml"))
    assert userconfig.dismissed_path() == env / "p" / "mine.dismissed.json"
    gi = open(os.path.join(os.path.dirname(os.path.dirname(__file__)), ".gitignore")).read()
    assert "*.dismissed.json" in gi


def test_use_it_and_keep_do_nothing_in_a_sandboxed_run(env, monkeypatch):
    old = _make_nt(env, "2026-07-20", "2026-07-20")
    new = _make_nt(env, "2026-09-14", "2026-09-14")
    userconfig.save_paths({"nt_blastdb": str(old)})
    _register(env, old)
    _register(env, new)
    n = dbstatus.newer_than_saved()[0]
    target = userconfig.target_path()
    before = target.read_text()
    monkeypatch.setenv("FILLET_SANDBOX", "1")
    monkeypatch.delenv("FILLET_USER_PATHS", raising=False)
    monkeypatch.setenv("XDG_CONFIG_HOME", str(env / "xdg2"))
    ok, _msg = dbstatus.accept_notice(n)
    assert not ok and not dbstatus.decline_notice(n)
    assert not (env / "xdg2").exists() and target.read_text() == before


def test_no_notice_when_saved_is_newest_or_nothing_saved(env):
    old = _make_nt(env, "2026-07-20", "2026-07-20")
    new = _make_nt(env, "2026-09-14", "2026-09-14")
    _register(env, old)
    _register(env, new)
    assert dbstatus.newer_than_saved() == []                              # nothing saved: filled from the registry, no question
    userconfig.save_paths({"nt_blastdb": str(new)})
    assert dbstatus.newer_than_saved() == []


def test_missing_saved_folder_is_reported(env):
    new = _make_nt(env, "2026-09-14", "2026-09-14")
    userconfig.save_paths({"nt_blastdb": str(env / "gone")})
    _register(env, new)
    (n,) = dbstatus.newer_than_saved()
    assert n.reason == "stored_missing" and "is not there" in n.text


def test_build_marker_is_a_candidate_even_without_a_registry_entry(env):
    old = _make_nt(env, "2026-07-20", "2026-07-20")
    new = _make_nt(env, "2026-09-14", "2026-09-14")
    userconfig.save_paths({"nt_blastdb": str(old)})
    marker = {"status": "ok", "built": [{"kind": "nt_blast", "path": str(new), "snapshot": "2026-09-14"}]}
    (n,) = dbstatus.newer_than_saved(markers=[marker])
    assert n.source == "build marker" and n.new_path == str(new)


# ------------------------------------------------------------------------------------------------ sandbox rule

def test_sandboxed_rule(monkeypatch, tmp_path):
    for k in ("FILLET_SANDBOX", "FILLET_USER_PATHS", "FILLET_DB_REGISTRY", "PYTEST_CURRENT_TEST"):
        monkeypatch.delenv(k, raising=False)
    assert not userconfig.sandboxed()
    monkeypatch.setenv("FILLET_DB_REGISTRY", "/mnt/shared/lab/registry.json")          # a real shared registry
    assert not userconfig.sandboxed()
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(tmp_path / "registry.json"))          # inside the temp folder
    assert userconfig.sandboxed()
    monkeypatch.setenv("FILLET_USER_PATHS", str(tmp_path / "p.toml"))                  # both redirected: a real, redirected run
    assert not userconfig.sandboxed()
    monkeypatch.setenv("FILLET_SANDBOX", "1")
    assert userconfig.sandboxed()
    monkeypatch.delenv("FILLET_SANDBOX")
    monkeypatch.delenv("FILLET_USER_PATHS")
    monkeypatch.delenv("FILLET_DB_REGISTRY")
    monkeypatch.setenv("PYTEST_CURRENT_TEST", "x")
    assert userconfig.sandboxed()


def test_register_built_updates_paths_file_for_a_real_run(monkeypatch, tmp_path):
    for k in ("FILLET_SANDBOX", "PYTEST_CURRENT_TEST"):
        monkeypatch.delenv(k, raising=False)
    monkeypatch.setenv("FILLET_USER_PATHS", str(tmp_path / "paths.toml"))
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(tmp_path / "registry.json"))
    nt = _make_nt(tmp_path, "2026-09-14", "2026-09-14")
    assert R.register_built([("nt_blast", str(nt))])
    assert userconfig.load().get("nt_blastdb") == str(nt)


# ------------------------------------------------------------------------------------------------ completion markers

def test_completion_write_and_read(env, monkeypatch):
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)
    nt = _make_nt(env, "2026-09-14", "2026-09-14")
    tax = _make_tax(env, "2026-06-11")
    state = env / "run.launch_state"
    state.mkdir()
    rc = completion.main(["write", "--state-dir", str(state), "--name", "dbs", "--nt", str(nt), "--taxonomy", str(env / "taxdb")])
    assert rc == 0
    marker = completion.read_marker(str(state))
    assert marker["status"] == "ok" and marker["kind"] == "prepare-databases" and marker["finished"]
    parts = {b["part"]: b for b in marker["built"]}
    assert parts["nt"]["snapshot"] == "2026-09-14" and parts["nt"]["kind"] == "nt_blast"
    assert parts["taxonomy"]["path"] == str(tax)                       # the dated sub-folder is resolved
    assert marker["paths_file"].startswith("updated")
    saved = userconfig.load()
    assert saved.get("nt_blastdb") == str(nt) and saved.get("taxdb") == str(tax)


def test_completion_failed_build_updates_nothing(env, monkeypatch):
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)
    nt = _make_nt(env, "2026-09-14", "2026-09-14")
    state = env / "s"
    state.mkdir()
    completion.main(["write", "--state-dir", str(state), "--exit-code", "1", "--nt", str(nt)])
    marker = completion.read_marker(str(state))
    assert marker["status"] == "failed" and marker["built"] == []
    assert userconfig.load().get("nt_blastdb") == ""
    state2 = env / "s2"
    state2.mkdir()
    completion.main(["write", "--state-dir", str(state2), "--exit-code", "143"])
    assert completion.read_marker(str(state2))["status"] == "interrupted"


def test_completion_sandboxed_run_leaves_paths_file_alone(env, monkeypatch):
    monkeypatch.setenv("FILLET_SANDBOX", "1")
    nt = _make_nt(env, "2026-09-14", "2026-09-14")
    state = env / "s"
    state.mkdir()
    completion.main(["write", "--state-dir", str(state), "--nt", str(nt)])
    assert "sandboxed" in completion.read_marker(str(state))["paths_file"]
    assert userconfig.load().get("nt_blastdb") == ""


def test_completion_kraken_auto_named_subfolder_is_resolved(env):
    parent = env / "kraken"
    kr = _make_kraken(env, "KrakenUniq_NT2026-07-20")
    assert completion.resolve_built("kraken", str(parent)) == str(kr)
    assert completion.resolve_built("kraken", str(kr)) == str(kr)
    assert completion.resolve_built("nt", str(env / "nope")) == ""


def test_scan_markers_unprocessed_then_seen(env):
    from fillet.wizard import monitor
    state = env / "a.launch_state"
    state.mkdir()
    marker = completion.write_marker(str(state), kind="prepare-databases", status="ok", name="a", remember=False,
                                     built=[{"part": "nt", "kind": "nt_blast", "path": str(env), "snapshot": "2026-09-14"}])
    assert monitor.record_launch(name="a", workflow="prepare-databases", mode="screen", session="s", script=str(env / "a.sh"),
                                 state_dir=str(state), log="", outdir="", folder=str(env))
    found = completion.scan_markers()
    assert len(found) == 1 and found[0]["name"] == "a"
    text = completion.marker_text(found[0])
    assert "finished" in text and "NT 2026-09-14" in text and "'a'" in text
    assert completion.mark_seen(found[0])
    assert completion.scan_markers() == []
    assert len(completion.scan_markers(include_seen=True)) == 1
    assert marker["finished"]


def test_prepare_script_writes_the_completion_marker(tmp_path):
    from fillet.wizard import launch
    import wizard_golden_support as gold
    state = gold._state("prepare-databases", "dbs", {"prepare.taxonomy-outdir": str(tmp_path / "tax"),
                                                     "prepare.outdir": str(tmp_path / "nt")}, {"python": "/bin/true", "method": "foreground"})
    text = launch.build_prepare_script(state)
    assert "-m fillet.wizard.completion write" in text and '--exit-code "${rc}"' in text
    assert '--nt "${NT_DIR}"' in text and '--taxonomy "${TAX_DIR}"' in text
    # the call comes after the signal handling and before the exit code file is written
    assert text.index("fillet.wizard.completion") < text.index('echo "${rc}" > "${STATE_DIR}/exit_code"')
    result = subprocess.run(["bash", "-n", "/dev/stdin"], input=text, text=True, capture_output=True)
    assert result.returncode == 0, result.stderr
