"""Database set-up and site flow fixes (Qt-free, offline): finished-product tests, folder suggestions, hand-off choice,
progress parsing, taxonomy resolution and the text twin of the site flow."""
from __future__ import annotations

import io
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

import pytest

from fillet import dbregistry
from fillet.wizard import launch, pagecore, plausmodel, runctl
from fillet.wizard.text_wizard import WORKFLOW_MENU, run_text_wizard

BASH = shutil.which("bash") or "/bin/bash"


@pytest.fixture
def regfile(tmp_path, monkeypatch):
    path = tmp_path / "cfg" / "databases.json"
    monkeypatch.setenv(dbregistry.ENV_VAR, str(path))
    return path


def _present(key: str, tmp_path: Path, **variables: str) -> bool:
    lines = ["%s=%s" % (k, subprocess.list2cmdline([v]) if False else "'%s'" % v) for k, v in variables.items()]
    script = "\n".join(lines) + "\npresent_%s() {\n  %s\n}\npresent_%s\n" % (key, launch._PRESENT_TESTS[key], key)
    return subprocess.run([BASH, "-c", script], cwd=str(tmp_path)).returncode == 0


# ------------------------------------------------------------------------------------------- B1 / B2

def test_the_kraken_step_is_done_only_when_the_manifest_exists(tmp_path):
    kraken = tmp_path / "kraken"
    kraken.mkdir()
    (kraken / "database.kdb").write_text("x")                           # created before the build finishes
    assert not _present("kraken", tmp_path, KRAKEN_DIR=str(kraken))
    (kraken / "fillet_manifest.json").write_text("{}")
    assert _present("kraken", tmp_path, KRAKEN_DIR=str(kraken))


def test_a_fixed_kraken_folder_does_not_count_a_finished_build_in_a_sub_folder(tmp_path):
    sub = tmp_path / "kraken" / "2026-06-11_KrakenUniq-RefKingKeep_x"
    sub.mkdir(parents=True)
    (sub / "fillet_manifest.json").write_text("{}")
    assert not _present("kraken", tmp_path, KRAKEN_DIR=str(tmp_path / "kraken"))


def _auto_kraken_present(tmp_path: Path, expected_name: str, kraken: Path) -> bool:
    """Run the automatic-name 'present' test with a stand-in Python that answers with *expected_name*."""
    stub = tmp_path / "py"
    stub.write_text("#!/bin/sh\necho %s\n" % expected_name)
    stub.chmod(0o755)
    step = launch.Step("kraken", "k", "build-kraken-db", [], extra={"auto_name": "1"})
    script = ("PYTHON='%s'\nKRAKEN_DIR='%s'\nKRAKEN_BLAST_DIR=/x\nKRAKEN_NAME_PREFIX=''\nKRAKEN_NAME_SUFFIX=''\n"
              "present_kraken() {\n  %s\n}\npresent_kraken\n" % (stub, kraken, launch._present_test(step)))
    return subprocess.run([BASH, "-c", script], cwd=str(tmp_path)).returncode == 0


def test_an_older_auto_named_kraken_build_does_not_count_as_present(tmp_path):
    kraken = tmp_path / "kraken"
    old = kraken / "KrakenUniq-RefKingKeep_NT2026-06-11"
    old.mkdir(parents=True)
    (old / "fillet_manifest.json").write_text("{}")
    assert not _auto_kraken_present(tmp_path, "KrakenUniq-RefKingKeep_NT2026-11-01", kraken)
    new = kraken / "KrakenUniq-RefKingKeep_NT2026-11-01"
    new.mkdir()
    assert not _auto_kraken_present(tmp_path, "KrakenUniq-RefKingKeep_NT2026-11-01", kraken)      # no manifest yet
    (new / "fillet_manifest.json").write_text("{}")
    assert _auto_kraken_present(tmp_path, "KrakenUniq-RefKingKeep_NT2026-11-01", kraken)


def test_the_auto_name_snippet_builds_the_same_name_as_the_build():
    from fillet.manifest import generate_kraken_db_name
    assert "get_nt_snapshot_date(sys.argv[1]), sys.argv[2], sys.argv[3]" in launch._KRAKEN_AUTO_PRESENT
    assert generate_kraken_db_name("2026-11-01", "p", "s") == "p_KrakenUniq-RefKingKeep_NT2026-11-01_s"


def test_the_taxonomy_step_needs_both_files(tmp_path):
    tax = tmp_path / "tax"
    dated = tax / "2026-06-11"
    dated.mkdir(parents=True)
    (dated / "nodes.dmp").write_text("x")
    assert not _present("taxonomy", tmp_path, TAX_DIR=str(tax))
    (dated / "names.dmp").write_text("x")
    assert _present("taxonomy", tmp_path, TAX_DIR=str(tax))


def test_the_page_checks_the_expected_auto_named_folder(tmp_path):
    nt = tmp_path / "nt"
    nt.mkdir()
    (nt / "fillet_manifest.json").write_text(json.dumps({"source": {"nt_snapshot_date": "2026-11-01"}}))
    kraken = tmp_path / "kraken"
    old = kraken / "KrakenUniq-RefKingKeep_NT2026-06-11"
    old.mkdir(parents=True)
    (old / "fillet_manifest.json").write_text("{}")
    got = pagecore.prepare_presence(None, str(nt), str(kraken), auto_name=True)
    assert "kraken" not in got
    new = kraken / "KrakenUniq-RefKingKeep_NT2026-11-01"
    new.mkdir()
    (new / "fillet_manifest.json").write_text("{}")
    got = pagecore.prepare_presence(None, str(nt), str(kraken), auto_name=True)
    assert pagecore.step_will_skip(got["kraken"]) and "NT2026-11-01" in got["kraken"]
    assert "kraken" not in pagecore.prepare_presence(None, str(nt), str(kraken), auto_name=True, prefix="x")


def test_an_old_screening_database_is_not_offered_with_a_new_nt():
    start = "2026-11-13T10:00:00+00:00"

    class E:
        def __init__(self, kind, nt_date, registered_at, id):
            self.kind, self.nt_date, self.registered_at, self.id = kind, nt_date, registered_at, id

    old_k = E("kraken", "2026-06-11", "2026-06-12T00:00:00+00:00", "k_old")
    new_nt = E("nt_blast", "2026-11-01", "2026-11-13T12:00:00+00:00", "nt_new")
    same_k = E("kraken", "2026-11-01", "2026-06-12T00:00:00+00:00", "k_same")
    assert [e.id for e in pagecore.drop_stale_screening([old_k, new_nt], start)] == ["nt_new"]
    assert [e.id for e in pagecore.drop_stale_screening([same_k, new_nt], start)] == ["k_same", "nt_new"]
    assert len(pagecore.drop_stale_screening([old_k, new_nt], None)) == 2


def test_a_registry_entry_with_a_none_date_does_not_break_the_folder_suggestion():
    entry = _Entry("kraken", "/db/k/2026-06-11", "2026-06-12T00:00:00+00:00", dates={"a": None})
    assert pagecore.suggest_prepare_folders([entry])["prepare.db-dir"] == "/db/k"


def test_prepare_and_site_sessions_use_the_name_the_script_starts(tmp_path):
    from fillet.wizard import emit
    import re
    for workflow in ("prepare-databases", "prepare-site"):
        state = _session_state(workflow)
        assert emit.session_name(state) == "fillet_prepare_%s" % emit.safe_name(state.name)
    state = _session_state("prepare-databases")
    state.launch["session"] = "mine"
    assert emit.session_name(state) == "mine"
    run = _session_state("batch")
    assert emit.session_name(run) == "fillet_%s" % emit.safe_name(run.name)
    import wizard_golden_support as gold
    state = gold.SCENARIOS["prepare_databases"]()
    text = launch.build_prepare_script(state)
    assert re.search(r"^SESSION=%s$" % emit.session_name(state), text, re.M)


def _session_state(workflow: str):
    import wizard_golden_support as gold
    return gold._state(workflow, "my run", {}, {})


def test_presence_notes_tell_finished_from_partial_work(tmp_path):
    nt = tmp_path / "nt"
    nt.mkdir()
    (nt / "nt.00.nin").write_text("x")
    kraken = tmp_path / "kraken"
    kraken.mkdir()
    for name in ("database.kdb", "database.idx", "taxDB"):
        (kraken / name).write_text("x")
    got = pagecore.prepare_presence(None, str(nt), str(kraken))
    assert not pagecore.step_will_skip(got["nt"]) and "resumes" in got["nt"]
    assert "kraken" not in got or not pagecore.step_will_skip(got["kraken"])
    (nt / "fillet_manifest.json").write_text("{}")
    (kraken / "fillet_manifest.json").write_text("{}")
    got = pagecore.prepare_presence(None, str(nt), str(kraken))
    assert pagecore.step_will_skip(got["nt"]) and pagecore.step_will_skip(got["kraken"])


# ----------------------------------------------------------------------------------------------- B3

class _Entry:
    def __init__(self, kind, path, registered_at="", dates=None, id="e"):
        self.kind, self.path, self.registered_at, self.dates, self.id = kind, path, registered_at, dates or {}, id


def test_a_new_nt_download_gets_a_dated_folder_beside_the_registered_one():
    old = _Entry("nt_blast", "/db/blastdb/2026-06-11", "2026-06-12T00:00:00+00:00")
    got = pagecore.suggest_prepare_folders([old], today="2026-11-13")
    assert got["prepare.outdir"] == "/db/blastdb/2026-11-13"
    tax = _Entry("taxonomy", "/db/taxdb/2026-06-11", "2026-06-12T00:00:00+00:00")
    assert pagecore.suggest_prepare_folders([tax], today="2026-11-13")["prepare.taxonomy-outdir"] == "/db/taxdb"


# ----------------------------------------------------------------------------------------------- B4

def test_the_hand_off_prefers_what_the_chain_just_registered():
    start = "2026-11-13T10:00:00+00:00"
    old_nt = _Entry("nt_blast", "/db/b/2026-06-11", "2026-06-12T00:00:00+00:00", id="nt_old")
    old_kr = _Entry("kraken", "/db/k/old", "2026-06-12T00:00:00+00:00", id="kr_old")
    old_tax = _Entry("taxonomy", "/db/t/2026-06-11", "2026-06-12T00:00:00+00:00", id="tax_old")
    new_nt = _Entry("nt_blast", "/db/b/2026-11-13", "2026-11-13T12:00:00+00:00", id="nt_new")
    new_tax = _Entry("taxonomy", "/db/t/2026-11-13", "2026-11-13T10:30:00+00:00", id="tax_new")
    kept = pagecore.newest_per_kind([old_nt, old_kr, old_tax, new_nt, new_tax], start)
    assert [e.id for e in kept] == ["kr_old", "nt_new", "tax_new"]       # no fresh kraken: its newest entry stays
    assert [e.id for e in pagecore.newest_per_kind([old_nt, new_nt], None)] == ["nt_old", "nt_new"]


def test_fresh_database_set_leaves_older_snapshots_out(tmp_path, regfile):
    def nt(day):
        folder = tmp_path / "blastdb" / day
        folder.mkdir(parents=True)
        (folder / "nt.00.nin").write_text("x")
        (folder / "fillet_manifest.json").write_text(json.dumps({"source": {"nt_snapshot_date": day}}))
        return folder

    def tax(day):
        folder = tmp_path / "taxdb" / day
        folder.mkdir(parents=True)
        (folder / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n")
        (folder / "names.dmp").write_text("1\t|\troot\t|\n")
        return folder

    dbregistry.register(str(nt("2026-06-11")))
    dbregistry.register(str(tax("2026-06-11")))
    time.sleep(1.1)
    started = dbregistry._now()
    time.sleep(1.1)
    dbregistry.register(str(nt("2026-11-13")))
    entries, best = pagecore.fresh_database_set([str(tmp_path / "blastdb"), str(tmp_path / "taxdb")], False, started)
    assert [os.path.basename(e.path) for e in entries if e.kind == "nt_blast"] == ["2026-11-13"]
    assert best is not None and best.nt is not None and best.nt.path.endswith("2026-11-13")


# ----------------------------------------------------------------------------------------------- B6

def test_a_numbered_line_outside_a_prepare_step_does_not_change_the_label():
    prog = runctl.RunProgress()
    prog.feed("STAGE 2/6  ──  Alignment")
    prog.feed("[3/10] some output line")
    assert prog.label == "Stage 2/6 Alignment"
    chain = runctl.RunProgress(prepare_steps=2)
    chain.feed("[run ] Step 2: download the NT BLAST database")
    chain.feed("  [3/10] volume nt.02")
    assert "part 3 of 10" in chain.label


# ----------------------------------------------------------------------------------------------- S5

def test_the_registered_taxonomy_is_found_inside_a_dated_folder(tmp_path, regfile):
    parent = tmp_path / "taxdb"
    dated = parent / "2026-06-11"
    dated.mkdir(parents=True)
    (dated / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n")
    (dated / "names.dmp").write_text("1\t|\troot\t|\n")
    dbregistry.register(str(dated), "taxonomy")
    nodes, names, _id = plausmodel.registered_taxonomy()
    assert nodes == str(dated / "nodes.dmp") and names == str(dated / "names.dmp")


def test_a_registered_taxonomy_without_its_files_is_not_offered(tmp_path, regfile):
    folder = tmp_path / "taxdb" / "2026-06-11"
    folder.mkdir(parents=True)
    (folder / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n")
    (folder / "names.dmp").write_text("1\t|\troot\t|\n")
    entry = dbregistry.register(str(folder), "taxonomy")
    (folder / "nodes.dmp").unlink()
    assert entry is not None and plausmodel.registered_taxonomy() is None


# --------------------------------------------------------------------------------------------- twin

def test_the_text_wizard_offers_set_up_a_site_and_writes_its_files(tmp_path):
    assert any(title == "Set up a site" for _key, title, _note in WORKFLOW_MENU)
    number = [i for i, (_k, title, _n) in enumerate(WORKFLOW_MENU, start=1) if title == "Set up a site"][0]
    answers = [str(number), "yukon", "", "1", "-33.5", "151.2", "2", "14000", "", "", str(tmp_path / "out")]
    out = io.StringIO()
    code = run_text_wizard(stdin=io.StringIO("\n".join(answers) + "\n"), out=out, folder=str(tmp_path / "out"), skip_tutorial=True)
    text = out.getvalue()
    assert "Set up a site" in text and "--point=-33.5,151.2" in text and "--age-years 14000" in text
    assert code in (0, 1)
    assert (tmp_path / "out" / "prepare_site_yukon.sh").exists()
