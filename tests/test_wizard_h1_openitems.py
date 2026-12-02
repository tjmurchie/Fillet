"""Open review items closed in one pass: taxonomy pairing rule, one date rule for the registry, tool requirements,
resume-path hardening, hand-off script bookkeeping, text twin, display check, lease and title details.

All Qt-free and offline. Nothing is downloaded and no real database is changed."""
from __future__ import annotations

import errno
import io
import json
import os
import stat
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from fillet import dbregistry as R
from fillet.wizard import (buildspecs, cli_args, completion, dbchoice, dbstatus, drafts, emit, helpcore, launch, plaushandoff as ph,
                           pagecore, preflight, provenance, readiness as rd, resume as rs, runner, sitegeo, text_wizard)
from fillet.wizard.catalogue import SITE_WORKFLOW
from fillet.wizard.state import WizardState

import wizard_validate_support as S
from dbregistry_support import make_kraken, make_nt, make_taxonomy


def _epoch(day: str) -> int:
    from datetime import datetime, timezone
    return int(datetime.strptime(day + " 12:00", "%Y-%m-%d %H:%M").replace(tzinfo=timezone.utc).timestamp())


# ------------------------------------------------------------------------------------------------ taxonomy pairing

@pytest.mark.parametrize("recorded, here, file_date, verdict, word", [
    ({"path": "/db/tax/2026-06-11", "version": "2026-06-12"}, "/db/tax/2026-06-11", "2026-06-12", "paired", "same folder"),
    ({"path": "/db/tax/2026-06-11", "version": "2026-06-12"}, "/db/tax/2026-06-11", "2026-09-01", "not_paired", "changed after the build"),
    ({"path": "/db/old/2026-06-12", "version": "2026-06-12"}, "/db/tax/2026-06-11", "2026-06-12", "unknown", "probably the same"),
    ({"path": "/db/old/x", "version": "2026-01-02"}, "/db/tax/2026-06-11", "2026-06-12", "not_paired", "different folder"),
    ({"path": "", "version": "2026-06-12"}, "/db/tax/2026-06-11", "2026-06-12", "unknown", "recorded no folder"),
    ({"path": "", "version": "2026-06-11"}, "/db/tax/2026-06-11", "2026-06-12", "not_paired", "recorded 2026-06-11"),
    ({"path": "/db/old/2026-01-02", "version": "unknown"}, "/db/tax/2026-06-11", "", "not_paired", "different dates"),
    ({"path": "/db/old/latest", "version": ""}, "/db/tax/latest", "", "unknown", "cannot be matched"),
    ({"path": "", "version": ""}, "/db/tax/2026-06-11", "2026-06-12", "unknown", "no usable date"),
])
def test_taxonomy_match_reports_verdict_and_reason(recorded, here, file_date, verdict, word):
    got, why = dbstatus.taxonomy_match(recorded, here, file_date)
    assert got == verdict and word in why


def test_a_folder_name_alone_is_never_evidence_of_pairing(tmp_path):
    """The recorded version equals the folder NAME of this taxonomy, but the files carry another date: not paired."""
    tax = tmp_path / "taxdb" / "2026-06-11"
    tax.mkdir(parents=True)
    (tax / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n")
    (tax / "names.dmp").write_text("1\t|\troot\t|\n")
    os.utime(tax / "nodes.dmp", (_epoch("2026-09-01"), _epoch("2026-09-01")))
    kr = make_kraken(tmp_path / "dbs", "k", "2026-07-20", tax)
    manifest = json.loads((Path(kr) / "fillet_manifest.json").read_text())
    manifest["source"]["ncbi_taxonomy"] = {"version": "2026-06-11", "path": ""}
    (Path(kr) / "fillet_manifest.json").write_text(json.dumps(manifest))
    nt = make_nt(tmp_path / "dbs", "2026-07-20", manifest_date="2026-07-20")
    p = dbstatus.pairing_check(str(nt), str(tax), str(kr))
    assert p.tax == "not_paired" and "NOT paired" in p.tax_text and "2026-09-01" in p.tax_text


def test_pairing_with_another_folder_and_the_same_date_is_unknown_with_a_reason(tmp_path):
    tax = tmp_path / "taxdb" / "copy"
    tax.mkdir(parents=True)
    (tax / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n")
    (tax / "names.dmp").write_text("1\t|\troot\t|\n")
    os.utime(tax / "nodes.dmp", (_epoch("2026-06-12"), _epoch("2026-06-12")))
    kr = tmp_path / "dbs" / "kraken"
    kr.mkdir(parents=True)
    (kr / "database.kdb").write_bytes(b"k")
    (kr / "database.idx").write_bytes(b"i")
    (kr / "taxDB").write_bytes(b"t")
    (kr / "fillet_manifest.json").write_text(json.dumps({"source": {"nt_snapshot_date": "2026-07-20", "ncbi_taxonomy": {
        "version": "2026-06-12", "path": "/original/taxdb/2026-06-11"}}}))
    p = dbstatus.pairing_check("", str(tax), str(kr))
    assert p.tax == "unknown" and "probably the same taxonomy" in p.tax_text and "/original/taxdb/2026-06-11" in p.tax_text
    assert not p.any_not_paired


def test_file_date_is_labelled_as_a_file_date_not_a_dump_date(tmp_path):
    tax = tmp_path / "taxdb" / "2026-06-11"
    tax.mkdir(parents=True)
    (tax / "nodes.dmp").write_text("x")
    os.utime(tax / "nodes.dmp", (_epoch("2026-06-12"), _epoch("2026-06-12")))
    assert dbstatus.taxonomy_info(str(tax)).display == "taxonomy file date 2026-06-12 (folder 2026-06-11)"


# ------------------------------------------------------------------------------------------------ one date rule everywhere

@pytest.fixture
def tyler(tmp_path, monkeypatch):
    """Tyler-like set: taxonomy folder 2026-06-11 whose nodes.dmp is dated 2026-06-12, NT 2026-07-20, Kraken built from both."""
    monkeypatch.setenv(R.ENV_VAR, str(tmp_path / "cfg" / "databases.json"))
    monkeypatch.setenv("FILLET_USER_PATHS", str(tmp_path / "user_paths.toml"))
    root = tmp_path / "dbs"
    tax = make_taxonomy(root, "2026-06-11")
    os.utime(Path(tax) / "nodes.dmp", (_epoch("2026-06-12"), _epoch("2026-06-12")))
    nt = make_nt(root, "2026-07-20", manifest_date="2026-07-20")
    kr = make_kraken(root, "KrakenUniq-RefKingKeep_NT2026-07-20", "2026-07-20", tax, tax_version="2026-06-12")
    R.register_scan(R.scan([str(root)]))
    return SimpleNamespace(registry=R.load(), tax=str(tax), nt=str(nt), kraken=str(kr), root=root)


def test_registry_provenance_and_status_use_the_same_taxonomy_dates(tyler):
    reg = tyler.registry
    tax_entry = next(e for e in reg.entries if e.kind == "taxonomy")
    kr_entry = next(e for e in reg.entries if e.kind == "kraken")
    info = dbstatus.taxonomy_info(tyler.tax, tyler.kraken)
    assert info.dump == "2026-06-12" and info.folder == "2026-06-11"
    assert dbstatus.registry_taxonomy_date(tax_entry) == "2026-06-12"          # the dump date, not the folder name
    assert dbstatus.registry_taxonomy_date(kr_entry) == "2026-06-12"           # the manifest version, not the recorded folder name
    sel = dbchoice.select(reg, taxonomy=tax_entry.id, kraken=kr_entry.id)
    assert sel.provenance["taxonomy_date"] == "2026-06-12" and sel.provenance["kraken_taxonomy_date"] == "2026-06-12"
    assert "dump 2026-06-12" in sel.provenance["taxonomy_display"] or "file date 2026-06-12" in sel.provenance["taxonomy_display"]
    rows = {r.id: r for r in dbchoice.registry_view(reg)}
    assert "taxonomy 2026-06-12" in rows[kr_entry.id].badge and "2026-06-11" not in rows[kr_entry.id].badge.split("taxonomy")[1]
    lines = provenance.db_choice_lines(sel.provenance)
    assert any("taxonomy 2026-06-12" in line for line in lines if line.startswith("Kraken"))
    # the page, the provenance block and the status panel say the same thing about the taxonomy
    facts = pagecore.database_facts(os.path.join(tyler.tax, "nodes.dmp"), os.path.join(tyler.tax, "names.dmp"), tyler.nt, tyler.kraken)
    assert facts.taxonomy == info.display
    assert "taxonomy 2026-06-12 (manifest)" in facts.kraken
    provenance._db_dates_cached.cache_clear()
    assert provenance.db_dates(tyler.nt, os.path.join(tyler.tax, "nodes.dmp"), tyler.kraken)["taxonomy"] == info.display[len("taxonomy "):]
    assert dbstatus.headline(dbstatus.check_part("taxonomy", tyler.tax, tyler.kraken)) == info.display
    assert not [i for i in preflight.check_db_dates(os.path.join(tyler.tax, "nodes.dmp"), tyler.nt, tyler.kraken)
                if i.code in ("DB_DATE_MISMATCH", "DB_DATE_UNKNOWN")]


def test_check_db_dates_flags_a_changed_taxonomy_in_the_same_folder(tyler):
    os.utime(os.path.join(tyler.tax, "nodes.dmp"), (_epoch("2026-10-10"), _epoch("2026-10-10")))
    issues = preflight.check_db_dates(os.path.join(tyler.tax, "nodes.dmp"), tyler.nt, tyler.kraken)
    assert [i.code for i in issues if i.code == "DB_DATE_MISMATCH"] and "changed after the build" in " ".join(i.message for i in issues)


# ------------------------------------------------------------------------------------------------ tools: one source of truth

def _opts(**kw):
    values = {k.replace("_", "-"): v for k, v in kw.items()}
    return values.get


def test_tool_needed_rules():
    need = helpcore.tool_needed
    batch = _opts(blast_db_dir="/nt")
    assert need("fastp", "batch", batch) and need("lastal", "batch", batch) and need("lastdb", "batch", batch)
    assert need("blastdbcmd", "batch", batch)
    reuse = _opts(blast_db_dir="/nt", last_db_prefix="/x/db")
    assert not need("lastdb", "batch", reuse) and not need("blastdbcmd", "batch", reuse) and need("lastal", "batch", reuse)
    assert not need("blastdbcmd", "batch", _opts(blast_db_dir="/nt", skip_build_db=True))
    assert not need("blastdbcmd", "batch", _opts())                                   # no NT folder, nothing to extract from
    assert not need("fastp", "batch", _opts(from_stage="align")) and need("lastal", "batch", _opts(from_stage="align"))
    assert not need("lastal", "classify", _opts()) and not need("fastp", "classify", _opts())
    assert need("AdapterRemoval", "batch", _opts(preprocess_tool="AdapterRemoval")) and not need("fastp", "batch", _opts(preprocess_tool="AdapterRemoval"))
    assert not need("fastp", "prepare-databases", batch)


def test_welcome_flags_and_readiness_agree(tmp_path):
    by = {s.name: s for s in helpcore.TOOLS}
    assert by["fastp"].required and by["lastal"].required
    assert not by["lastdb"].required and not by["blastdbcmd"].required            # conditional, with a stated condition
    assert by["lastdb"].when_needed and by["blastdbcmd"].when_needed
    state = WizardState(workflow="batch", name="demo")
    state.set_option("blast-db-dir", "/nt")
    checks = rd.run_checks(state, method="screen", which=lambda name: None, flyguide=lambda: "/f", meminfo=lambda: (None, None),
                           free_gb=lambda p: 1000.0, exists=lambda p: False)
    blockers = {c.key for c in checks if c.status == rd.BLOCKER}
    assert {"fastp", "lastal", "lastdb", "blastdbcmd"} <= blockers
    want = {n for n in ("fastp", "lastal", "lastdb", "blastdbcmd") if helpcore.tool_needed(n, "batch", state.options.get)}
    assert want <= blockers
    state.set_option("last-db-prefix", "/x/db")
    again = rd.run_checks(state, method="screen", which=lambda name: None, flyguide=lambda: "/f", meminfo=lambda: (None, None),
                          free_gb=lambda p: 1000.0, exists=lambda p: False)
    keys = {c.key for c in again if c.status == rd.BLOCKER}
    assert "lastdb" not in keys and "blastdbcmd" not in keys and {"fastp", "lastal"} <= keys     # no false stop when a LAST database is reused


# ------------------------------------------------------------------------------------------------ resume paths

def test_resume_rejects_loops_fifos_big_files_and_other_markers(tmp_path):
    loop = tmp_path / "loop"
    os.symlink(str(loop), str(loop))
    with pytest.raises(rs.ResumeError, match="symbolic link loop"):
        rs.parse(str(loop))
    fifo = tmp_path / "pipe"
    os.mkfifo(str(fifo))
    with pytest.raises(rs.ResumeError, match="not a regular file"):
        rs.parse(str(fifo))
    big = tmp_path / "big.json"
    big.write_bytes(b" " * (rs.MAX_MARKER_BYTES + 10))
    with pytest.raises(rs.ResumeError, match="too large"):
        rs.parse(str(big))
    with pytest.raises(rs.ResumeError, match="does not exist"):
        rs.parse(str(tmp_path / "missing"))
    with pytest.raises(rs.ResumeError, match="not usable|does not exist"):
        rs.parse("a\0b")
    with pytest.raises(rs.ResumeError, match="no path"):
        rs.parse("  ")
    other = tmp_path / "other.json"
    other.write_text(json.dumps({"kind": "something", "status": "ok"}))
    with pytest.raises(rs.ResumeError, match="only plausibility"):
        rs.parse(str(other))
    sdir = tmp_path / "state"
    completion.write_marker(str(sdir), kind=completion.KIND_DATABASES, status="ok", remember=False)
    with pytest.raises(rs.ResumeError, match="a database build"):
        rs.parse(str(sdir))
    with pytest.raises(rs.ResumeError, match="a database build"):
        rs.parse(str(sdir / "completion.json"))
    completion.write_marker(str(tmp_path / "plaus"), kind="plausibility", status="ok", remember=False, extra={"output": "/t.tsv"})
    assert rs.parse(str(tmp_path / "plaus")).kind == "marker"


def test_resume_errors_exit_with_code_two_and_monitor_cannot_be_combined(tmp_path):
    import argparse
    parser = argparse.ArgumentParser()
    cli_args.add_parsers(parser.add_subparsers(dest="cmd"))
    loop = tmp_path / "loop"
    os.symlink(str(loop), str(loop))
    err = io.StringIO()
    assert runner.wizard_main(parser.parse_args(["wizard", "--resume", str(loop)]), err=err) == 2
    assert "symbolic link loop" in err.getvalue()
    err = io.StringIO()
    assert runner.wizard_main(parser.parse_args(["wizard", "--monitor", "--resume", str(tmp_path)]), err=err) == 2
    assert "cannot be combined" in err.getvalue()


# ------------------------------------------------------------------------------------------------ hand-off bookkeeping

def _regional_spec(tmp_path):
    site = sitegeo.SiteSpec(name="lake", lat=60.0, lon=-135.0, mode="point")
    return site, buildspecs.regional_spec(site, str(tmp_path / "sites"), python="python")


def test_handoff_fingerprint_equals_the_prepare_site_fingerprint(tmp_path):
    site, spec = _regional_spec(tmp_path)
    state = WizardState(workflow=SITE_WORKFLOW, name="lake")
    state.site.update(sitegeo.table_from_spec(site))
    inv = emit.build_invocation(state, folder=str(tmp_path / "sites"))
    assert ph.spec_fingerprint(spec) == launch.site_fingerprint(inv.steps[0])
    assert ph.spec_fingerprint(SimpleNamespace(kind="samples", argv=("a",) * 9)) == ""


def test_handoff_script_records_start_time_and_clears_a_stale_marker_and_writes_exit_before_finishing(tmp_path):
    _site, spec = _regional_spec(tmp_path)
    text = ph.build_script(spec, python="python")
    assert 'record_start_time "$$" > "${STATE_DIR}/starttime"' in text
    assert 'rm -f "${STATE_DIR}/finished" "${STATE_DIR}/completion.json"' in text
    assert text.index('"${STATE_DIR}/exit_code"\n    date') < text.index("fillet.wizard.plaushandoff finish")
    assert "--spec-sha" in text
    assert subprocess.run(["bash", "-n", "/dev/stdin"], input=text, capture_output=True, text=True).returncode == 0


def test_handoff_finish_writes_spec_sha_only_for_a_table_with_taxa(tmp_path):
    spec = SimpleNamespace(kind="regional")
    table = tmp_path / "lake.regional_taxa.tsv"
    table.write_text("taxon_id\tname\n")
    args = SimpleNamespace(state_dir=str(tmp_path / "s"), exit_code=0, name="lake", build_kind="regional", folder=str(tmp_path),
                           table=str(table), registry_id="", registry_note="", profile="", resume_draft="", resume_page="plausibility",
                           offer_reopen=False, spec_sha="abc123")
    ph.finish(args, environ={}, stdin=io.StringIO(), out=io.StringIO(), err=io.StringIO())
    assert not os.path.exists(ph.spec_file(str(table)))                                # header only: built again next time
    table.write_text("taxon_id\tname\n9606\tHomo sapiens\n")
    ph.finish(args, environ={}, stdin=io.StringIO(), out=io.StringIO(), err=io.StringIO())
    assert Path(ph.spec_file(str(table))).read_text().strip() == "abc123"
    assert spec.kind == "regional"


def test_resolve_built_kraken_takes_only_the_expected_folder(tmp_path):
    parent = tmp_path / "kraken"
    for name in ("old_NT2026-01-01", "new_NT2026-07-20"):
        d = parent / name
        d.mkdir(parents=True)
        (d / "fillet_manifest.json").write_text("{}")
    os.utime(parent / "old_NT2026-01-01" / "fillet_manifest.json", (_epoch("2099-01-01"), _epoch("2099-01-01")))   # the newest by mtime
    assert completion.resolve_built("kraken", str(parent)).endswith("old_NT2026-01-01")                       # no name: the newest child
    assert completion.resolve_built("kraken", str(parent), "new_NT2026-07-20").endswith("new_NT2026-07-20")
    assert completion.resolve_built("kraken", str(parent), "missing_NT") == ""


def test_prepare_script_passes_the_exact_kraken_name_inputs(tmp_path):
    import wizard_golden_support as gold
    state = gold.SCENARIOS["prepare_databases"]()
    text = launch.build_prepare_script(state)
    assert '--kraken-blast-dir "${KRAKEN_BLAST_DIR}" --kraken-prefix "${KRAKEN_NAME_PREFIX}" --kraken-suffix "${KRAKEN_NAME_SUFFIX}"' in text


# ------------------------------------------------------------------------------------------------ text twin

def _text_session(answers, folder, **kw):
    out = io.StringIO()
    stdin = io.StringIO("".join(a + "\n" for a in answers))
    code = text_wizard.run_text_wizard(None, stdin=stdin, out=out, folder=str(folder), skip_tutorial=True, **kw)
    return code, out.getvalue()


def test_text_twin_prints_the_exact_start_command_and_says_it_starts_nothing(tmp_path):
    world = S.build_world(tmp_path / "w")
    folder = tmp_path / "profiles"
    answers = ["1", "good", "", str(world.sheet), "no", str(world.nodes), str(world.nt), str(world.kraken), "1"] \
        + [""] * 10 + [str(world.outdir), "", "screen", str(folder)]
    code, text = _text_session(answers, folder)
    assert "never starts the run" in text and "How will you start the run?" in text
    assert "Nothing has been started. To start the run, copy and run this command:" in text
    assert "bash %s --screen" % (folder / "launch_good.sh") in text
    none = _text_session(answers[:-2] + ["none", str(folder / "b")], folder / "b")[1]
    assert "bash %s\n" % (folder / "b" / "launch_good.sh") in none
    assert text_wizard.start_command("/a b/x.sh", "nohup") == "bash '/a b/x.sh' --nohup"


def test_text_twin_asks_for_the_fossil_table_and_fills_databases_from_the_saved_paths(tmp_path, monkeypatch):
    world = S.build_world(tmp_path / "w")
    monkeypatch.setenv("FILLET_USER_PATHS", str(tmp_path / "paths.toml"))
    monkeypatch.setenv(R.ENV_VAR, str(tmp_path / "registry.json"))
    (tmp_path / "paths.toml").write_text('taxdb = "%s"\nnt_blastdb = "%s"\nkraken_db = "%s"\n' % (
        world.nodes.parent, world.nt, world.kraken))
    fossil = tmp_path / "fossil.tsv"
    fossil.write_text("taxon\nBison\n")
    folder = tmp_path / "profiles"
    # every database question takes Enter; the fossil question gets a path
    answers = ["1", "saved", "", str(world.sheet), "no", "", "", "", "1", str(fossil)] + [""] * 9 + [str(world.outdir), "", "none", str(folder)]
    code, text = _text_session(answers, folder)
    assert "saved on this computer are offered" in text and "== Fossil table ==" in text
    from fillet.wizard.profile import load_profile
    state = load_profile(str(folder / "saved.fillet_run.toml"))
    assert state.options["nodes"] == str(world.nodes) and state.options["blast-db-dir"] == str(world.nt)
    assert state.options["kraken-db"] == str(world.kraken) and state.options["fossil-table"] == str(fossil)


def test_text_twin_asks_no_deprecated_setting():
    state = WizardState(workflow="batch", name="x")
    for _key, _question, ids in text_wizard.KEY_DECISIONS:
        for rid in ids:
            rec = state.catalogue.find(rid)
            assert rec is not None and rec.status != "deprecated", rid


def test_a_profile_with_a_deprecated_setting_is_warned_about():
    from fillet.wizard.validate import validate
    state = WizardState(workflow="batch", name="x")
    state.set_option("ref-scope", "organelle")
    report = validate(state, tiers=("cheap",))
    item = next(i for i in report.issues if i.code == "OPTION_DEPRECATED")
    assert item.severity == "warning" and item.field == "ref-scope" and "Superseded" in item.message


# ------------------------------------------------------------------------------------------------ small things

def test_display_check(monkeypatch):
    assert runner.display_missing({}, "linux") is True
    assert runner.display_missing({"DISPLAY": ":0"}, "linux") is False
    assert runner.display_missing({"WAYLAND_DISPLAY": "wayland-0"}, "linux") is False
    assert runner.display_missing({"QT_QPA_PLATFORM": "offscreen"}, "linux") is False
    assert runner.display_missing({}, "darwin") is False
    assert "fillet wizard --text" in runner.NO_DISPLAY


def test_skip_tutorial_stays_accepted_but_is_not_listed_in_help():
    import argparse
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="cmd")
    cli_args.add_parsers(sub)
    assert parser.parse_args(["wizard", "--skip-tutorial"]).skip_tutorial is True
    assert parser.parse_args(["wizard", "--skip-presetup"]).skip_tutorial is True
    help_text = sub.choices["wizard"].format_help()
    assert "--skip-presetup" in help_text and "--skip-tutorial" not in help_text


def test_a_reused_process_id_does_not_keep_a_crashed_draft_alive(tmp_path, monkeypatch):
    session = drafts.DraftSession(root=tmp_path)
    session.dir.mkdir(parents=True)
    session.heartbeat()
    lease = json.loads((session.dir / drafts.LEASE).read_text())
    assert lease["starttime"] and drafts.lease_is_live(lease)
    assert drafts.lease_is_live(dict(lease, starttime="1")) is False                  # same pid, another process
    assert drafts.lease_is_live({k: v for k, v in lease.items() if k != "starttime"}) is True   # an old lease still works


def test_shortcuts_reach_steps_ten_to_twelve():
    pytest.importorskip("qtpy")
    from fillet.gui.launch_wizard import window
    assert dict(window.EXTRA_STEP_KEYS) == {10: "Alt+0", 11: "Ctrl+Alt+1", 12: "Ctrl+Alt+2"}
    assert "Alt+0" in window.SHORTCUTS_MARKDOWN
