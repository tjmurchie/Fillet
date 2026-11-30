"""Qt-free tests of the run monitor helpers: time text, the launched-runs record, path resolution, snapshots, progress.

No process is started or signalled; state folders and logs are written by hand into tmp_path.
"""
from __future__ import annotations

import io
import json
import os
import time
from pathlib import Path

import pytest

from fillet.wizard import emit, monitor, runctl
from fillet.wizard.state import WizardState


@pytest.fixture(autouse=True)
def _records(tmp_path, monkeypatch):
    monkeypatch.setenv(monitor.RECORDS_ENV, str(tmp_path / "cfg" / "launched_runs.json"))


def make_run(tmp_path, name="demo", exit_code="running", started="2026-01-01T10:00:00", finished="", log_text="", workflow="batch"):
    folder = tmp_path / "files"
    folder.mkdir(exist_ok=True)
    outdir = tmp_path / "out"
    outdir.mkdir(exist_ok=True)
    prefix = {"batch": "launch_", "prepare-databases": "prepare_databases_", "prepare-site": "prepare_site_"}[workflow]
    script = folder / ("%s%s.sh" % (prefix, name))
    script.write_text("#!/usr/bin/env bash\nNAME=%s\nSESSION=fillet_%s\nPYTHON=/usr/bin/python3\nOUTDIR=%s\nFOLDER=%s\n"
                      "DEFAULT_MODE=screen\n" % (name, name, outdir, folder))
    sdir = folder / ("%s.launch_state" % name)
    sdir.mkdir()
    if started:
        (sdir / "started").write_text(started + "\n")
    if exit_code:
        (sdir / "exit_code").write_text(exit_code + "\n")
    if finished:
        (sdir / "finished").write_text(finished + "\n")
    log = runctl.console_log_path(str(outdir), str(folder), name, workflow)
    Path(log).write_text(log_text)
    return str(script), str(sdir), log, str(outdir)


# ------------------------------------------------------------------------------------- time helpers

def test_format_duration_covers_seconds_hours_and_days():
    assert monitor.format_duration(0) == "0:00"
    assert monitor.format_duration(65) == "1:05"
    assert monitor.format_duration(3 * 3600 + 4 * 60 + 5) == "03:04:05"
    assert monitor.format_duration(2 * 86400 + 3600 + 61) == "2d 01:01:01"
    assert monitor.format_duration(None) == "-" and monitor.format_duration(-5) == "0:00"


def test_format_remaining_is_coarse_and_readable():
    assert monitor.format_remaining(30) == "under 2 min"
    assert monitor.format_remaining(40 * 60) == "about 40 min"
    assert monitor.format_remaining(3 * 3600 + 600) == "about 3 h 10 min"
    assert monitor.format_remaining(3 * 86400 + 5 * 3600) == "about 3 days 5 h"


def test_eta_seconds_projects_the_pace_and_refuses_when_it_cannot_tell():
    assert monitor.eta_seconds(100, 0.25) == pytest.approx(300)
    assert monitor.eta_seconds(100, 0.5) == pytest.approx(100)
    assert monitor.eta_seconds(100, 0.01) is None          # too early to project
    assert monitor.eta_seconds(100, 1.0) is None and monitor.eta_seconds(100, None) is None and monitor.eta_seconds(0, 0.5) is None
    assert monitor.eta_seconds(None, 0.5) is None


def test_eta_text_prefers_the_pace_then_the_runs_own_eta_then_says_unavailable():
    assert "about 5 min" in monitor.eta_text(100, 0.25)
    assert monitor.eta_text(100, None) == "ETA unavailable"
    assert monitor.eta_text(None, None) == "ETA unavailable"
    text = monitor.eta_text(100, None, log_eta=3600)
    assert "about 60 min" in text and "printed by the run" in text
    assert monitor.eta_text(100, 1.0, log_eta=3600) == "ETA unavailable"


# ------------------------------------------------------------------------------------- log progress

def test_run_progress_reads_batch_library_counts_and_the_runs_own_eta():
    prog = runctl.RunProgress()
    for line in ("┌─ [1/4]  lib1", "└─ ✓  lib1", "┌─ [2/4]  lib2",
                 "  [██████░░░░░░░░░░░░]  1/4  ETA 02:30:00"):
        prog.feed(line)
    assert prog.units_total == 4 and prog.units_done == 1
    assert prog.count_text() == "1 of 4 libraries done"
    assert prog.log_eta_s == 2 * 3600 + 30 * 60
    assert prog.fraction == pytest.approx(0.25)


def test_run_progress_count_text_for_prepare_steps_and_for_unknown():
    prog = runctl.RunProgress(prepare_steps=5)
    prog.feed("[skip] taxonomy: already present")
    assert prog.count_text() == "1 of 5 steps done"
    assert runctl.RunProgress().count_text() == ""


def test_scan_log_folds_carriage_return_updates_and_returns_the_last_line(tmp_path):
    log = tmp_path / "x.log"
    log.write_text("STAGE 1/2  ──  Alignment\r  [███░░░░░░░]   40.0%\r  [█████░░░░░]   50.0%\nlast words\n")
    prog, last, size = monitor.scan_log(str(log))
    assert last == "last words" and size == log.stat().st_size
    assert prog.fraction == pytest.approx(0.25)


def test_scan_log_of_a_huge_log_reads_only_the_end(tmp_path):
    log = tmp_path / "x.log"
    log.write_text("junk line that is quite long indeed\n" * 100 + "STAGE 2/2  ──  Last stage\n")
    prog, last, _size = monitor.scan_log(str(log), limit=200)
    assert last == "STAGE 2/2  ──  Last stage" and "Last stage" in prog.label
    assert monitor.scan_log(str(tmp_path / "missing.log"))[1:] == ("", 0)


# ----------------------------------------------------------------------------------------- records

def test_record_and_list_launches_newest_first_and_replace_by_state_dir(tmp_path):
    p = tmp_path / "r.json"
    common = dict(workflow="batch", mode="screen", session="s", script="/a/launch_x.sh", log="/a/l.log", outdir="/o", folder="/a")
    assert monitor.record_launch(name="one", state_dir="/a/one.launch_state", path=p, when=100, **common)
    assert monitor.record_launch(name="two", state_dir="/a/two.launch_state", path=p, when=200, **common)
    assert monitor.record_launch(name="one", state_dir="/a/one.launch_state", path=p, when=300, steps=4, **common)
    runs = monitor.list_runs(path=p)
    assert [r["name"] for r in runs] == ["one", "two"] and runs[0]["steps"] == 4
    assert monitor.list_runs(limit=1, path=p)[0]["name"] == "one"
    assert json.loads(p.read_text())["version"] == 1


def test_records_survive_a_corrupt_file_and_are_capped(tmp_path):
    p = tmp_path / "r.json"
    p.write_text("{not json")
    assert monitor.list_runs(path=p) == []
    common = dict(name="n", workflow="batch", mode="screen", session="s", script="", log="", outdir="", folder="")
    for i in range(monitor.MAX_RECORDS + 5):
        assert monitor.record_launch(state_dir="/s/%d.launch_state" % i, path=p, when=i, **common)
    assert len(monitor.list_runs(limit=10000, path=p)) == monitor.MAX_RECORDS


def test_a_corrupt_record_file_is_kept_aside_before_it_is_replaced(tmp_path):
    p = tmp_path / "r.json"
    p.write_text("{not json")
    assert monitor.record_launch(name="n", workflow="batch", mode="screen", session="s", script="", state_dir="/s", log="",
                                 outdir="", folder="", path=p)
    assert (tmp_path / "r.json.corrupt").read_text() == "{not json"
    assert [r["state_dir"] for r in monitor.list_runs(path=p)] == ["/s"]


def test_concurrent_record_launches_keep_every_record(tmp_path):
    import threading
    p = tmp_path / "r.json"
    common = dict(name="n", workflow="batch", mode="screen", session="s", script="", log="", outdir="", folder="")
    threads = [threading.Thread(target=monitor.record_launch, kwargs=dict(state_dir="/s/%d" % i, path=p, when=i, **common))
               for i in range(8)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert len(monitor.list_runs(path=p)) == 8


def test_record_launch_never_raises_when_the_folder_cannot_be_written(tmp_path):
    blocker = tmp_path / "file"
    blocker.write_text("x")
    assert monitor.record_launch(name="n", workflow="batch", mode="screen", session="s", script="", state_dir="/s", log="",
                                 outdir="", folder="", path=blocker / "sub" / "r.json") is False


def test_records_path_honours_the_override_and_xdg(monkeypatch, tmp_path):
    monkeypatch.delenv(monitor.RECORDS_ENV)
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "xdg"))
    assert monitor.records_path() == tmp_path / "xdg" / "fillet" / "launched_runs.json"
    monkeypatch.setenv(monitor.RECORDS_ENV, str(tmp_path / "elsewhere.json"))
    assert monitor.records_path() == tmp_path / "elsewhere.json"


# ------------------------------------------------------------------------------------- resolution

def test_resolve_from_state_folder_script_and_containing_folder(tmp_path):
    script, sdir, log, outdir = make_run(tmp_path)
    for target in (sdir, script, os.path.dirname(script)):
        ref, why = monitor.resolve_target(target, records=[])
        assert ref is not None, why
        assert ref.name == "demo" and ref.workflow == "batch" and ref.state_dir == sdir and ref.script == script
        assert ref.log == log and ref.outdir == outdir and ref.session == "fillet_demo" and ref.mode == "screen"


def test_resolve_prepare_scripts_use_their_own_console_log(tmp_path):
    script, sdir, log, _out = make_run(tmp_path, name="dbs", workflow="prepare-databases")
    ref, _why = monitor.resolve_target(sdir, records=[])
    assert ref.workflow == "prepare-databases" and ref.log == log and log.endswith("prepare_databases_dbs.console.log")


def test_resolve_output_folder_through_the_record_and_by_console_log(tmp_path):
    script, sdir, log, outdir = make_run(tmp_path)
    monitor.record_launch(name="demo", workflow="batch", mode="nohup", session="s", script=script, state_dir=sdir, log=log,
                          outdir=outdir, folder=os.path.dirname(script), steps=3)
    ref, _why = monitor.resolve_target(outdir)
    assert ref.state_dir == sdir and ref.mode == "nohup" and ref.steps == 3
    ref, _why = monitor.resolve_target(outdir, records=[])                  # no record: the console log still identifies it
    assert ref.log == log and ref.state_dir == ""


def test_resolve_reports_why_it_cannot(tmp_path):
    assert monitor.resolve_target("", records=[])[0] is None
    ref, why = monitor.resolve_target(str(tmp_path / "nope"), records=[])
    assert ref is None and "does not exist" in why
    (tmp_path / "plain").mkdir()
    ref, why = monitor.resolve_target(str(tmp_path / "plain"), records=[])
    assert ref is None and "not a run folder" in why
    notes = tmp_path / "notes.txt"
    notes.write_text("x")
    ref, why = monitor.resolve_target(str(notes), records=[])
    assert ref is None and "not a launch script" in why


def test_resolve_a_folder_with_two_runs_asks_for_one(tmp_path):
    make_run(tmp_path, name="a")
    make_run(tmp_path, name="b")
    ref, why = monitor.resolve_target(str(tmp_path / "files"), records=[])
    assert ref is None and "several runs" in why and "a.launch_state" in why


# ------------------------------------------------------------------------------------- snapshots

def test_snapshot_of_a_finished_run_reports_exit_elapsed_and_full_progress(tmp_path):
    script, sdir, log, _o = make_run(tmp_path, exit_code="0", finished="2026-01-01T12:30:00",
                                     log_text="STAGE 1/1  ──  Only\n  ✓  [00:01:00]  STAGE 1/1  ──  Only\nPipeline complete  [02:30:00]\n")
    ref, _ = monitor.resolve_target(sdir, records=[])
    snap = monitor.snapshot(ref)
    assert snap.state == "finished" and snap.exit_code == 0 and snap.fraction == 1.0 and snap.percent == 100
    assert snap.elapsed == pytest.approx(2.5 * 3600) and snap.eta == ""
    text = "\n".join(monitor.describe(ref, snap))
    assert "finished (exit code 0)" in text and "Elapsed:  02:30:00" in text and "Pipeline complete" in text


@pytest.mark.parametrize("code,state", [("130", "stopped"), ("143", "stopped"), ("1", "failed"), ("2", "failed")])
def test_snapshot_classifies_exit_codes(tmp_path, code, state):
    _s, sdir, _l, _o = make_run(tmp_path, exit_code=code, finished="2026-01-01T10:05:00")
    ref, _ = monitor.resolve_target(sdir, records=[])
    snap = monitor.snapshot(ref)
    assert snap.state == state and snap.exit_code == int(code)


def test_snapshot_of_a_running_run_gives_an_estimate_and_a_vanished_process_is_lost(tmp_path):
    script, sdir, log, _o = make_run(
        tmp_path, log_text="┌─ [1/2]  a\n└─ ✓  a\n┌─ [2/2]  b\n")
    Path(sdir, "pid").write_text("%d\n" % os.getpid())                      # the test process: alive, but its command line is not the script
    Path(sdir, "starttime").write_text("%s\n" % runctl.read_starttime(os.getpid()))
    ref, _ = monitor.resolve_target(sdir, records=[])
    started = monitor.read_stamp(os.path.join(sdir, "started"))
    snap = monitor.snapshot(ref, now=started + 600)
    assert snap.state == "lost"                                           # exit_code says running, the process is not this run
    assert snap.elapsed == pytest.approx(600) and snap.fraction == pytest.approx(0.5)
    assert snap.count == "1 of 2 libraries done"
    running = monitor.Snapshot(state="running", elapsed=600, fraction=0.5)
    assert monitor.eta_text(running.elapsed, running.fraction).startswith("ETA about 10 min")


def test_snapshot_without_a_state_folder_is_not_started(tmp_path):
    ref = monitor.RunRef(name="x", workflow="batch", state_dir=str(tmp_path / "nope"), log=str(tmp_path / "none.log"))
    snap = monitor.snapshot(ref)
    assert snap.state == "not-started" and snap.elapsed is None and snap.last_line == ""


def test_read_stamp_rejects_garbage(tmp_path):
    f = tmp_path / "started"
    f.write_text("not a date\n")
    assert monitor.read_stamp(str(f)) is None and monitor.read_stamp(str(tmp_path / "missing")) is None


# -------------------------------------------------------------------------------------- text report

def test_text_main_reports_one_run_and_lists_recent_runs(tmp_path):
    script, sdir, log, outdir = make_run(tmp_path, exit_code="0", finished="2026-01-01T10:10:00", log_text="Pipeline complete  [00:10:00]\n")
    out, err = io.StringIO(), io.StringIO()
    assert monitor.text_main(sdir, out=out, err=err) == 0
    assert "State:    finished (exit code 0)" in out.getvalue()
    out = io.StringIO()
    assert monitor.text_main(None, out=out) == 0 and "No run started" in out.getvalue()
    monitor.record_launch(name="demo", workflow="batch", mode="screen", session="s", script=script, state_dir=sdir, log=log,
                          outdir=outdir, folder=os.path.dirname(script))
    out = io.StringIO()
    assert monitor.text_main(None, out=out) == 0
    assert "finished" in out.getvalue() and "demo" in out.getvalue() and sdir in out.getvalue()
    err = io.StringIO()
    assert monitor.text_main(str(tmp_path / "gone"), out=io.StringIO(), err=err) == 2 and "does not exist" in err.getvalue()


def test_monitor_hints_name_every_way_to_watch_the_run(tmp_path):
    script, sdir, log, outdir = make_run(tmp_path)
    ref, _ = monitor.resolve_target(sdir, records=[])
    text = "\n".join(monitor.monitor_hints(ref))
    assert "screen -r fillet_demo" in text and "tail -f" in text and log in text
    assert "fillet wizard --monitor" in text and sdir in text and "--monitor --text" in text
    assert "keeps running" in text
    ref.mode = "nohup"
    assert "screen -r" not in "\n".join(monitor.monitor_hints(ref))


# --------------------------------------------------------------------------- after-starting policy

@pytest.mark.parametrize("workflow,method,expected", [
    ("batch", "screen", "close"), ("metagenome", "nohup", "close"), ("classify", "terminal", "close"),
    ("prepare-databases", "screen", "close"), ("prepare-site", "screen", "keep"), ("batch", "foreground", "keep"),
    ("batch", "none", "keep"), ("prepare-databases", "foreground", "keep")])
def test_default_after_launch(workflow, method, expected):
    assert emit.default_after_launch(workflow, method) == expected


def test_after_launch_choice_is_stored_but_a_run_in_the_window_always_keeps_it_open():
    state = WizardState(workflow="batch", name="x")
    assert emit.after_launch(state) == "close"
    state.launch["after"] = "keep"
    assert emit.after_launch(state) == "keep"
    state.launch.update(after="close", method="foreground")
    assert emit.after_launch(state) == "keep"
    state.launch.update(after="bogus", method="screen")
    assert emit.after_launch(state) == "close"


def test_the_after_key_round_trips_through_a_profile(tmp_path):
    from fillet.wizard import profile
    state = WizardState(workflow="batch", name="x")
    state.launch["after"] = "keep"
    path = tmp_path / "x.fillet_run.toml"
    profile.save_profile(state, str(path))
    loaded = profile.load_profile(str(path))
    assert loaded.launch.get("after") == "keep"
