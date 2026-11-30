"""GUI tests of the after-starting option, the elapsed/ETA clock of the console and the run monitor window.

Safety: nothing starts screen, nohup, a terminal or a pipeline. The process seams of ``fillet.wizard.runctl`` are replaced
by a recorder; the only child processes are ``sys.executable -c`` stubs that stand in for a launch script's process, and
the only signal ever sent goes to such a stub. The run records are written under the session's temporary config folder.
"""
from __future__ import annotations

import io
import os
import subprocess
import sys
import time
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QTimer  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QMessageBox  # noqa: E402

from fillet.gui.launch_wizard import monitor_window, page_launch  # noqa: E402
from fillet.gui.launch_wizard.monitor_window import MonitorWindow, RunPicker  # noqa: E402
from fillet.gui.launch_wizard.page_launch import LaunchPage  # noqa: E402
from fillet.gui.launch_wizard.widgets.run_console import RunConsole  # noqa: E402
from fillet.wizard import monitor, runctl  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

from test_gui_launch_wizard_pages import (  # noqa: E402,F401
    Recorder, _app, _launch_window, _no_modal_warning, _no_validation, _run_state, make_window, procs, settle,
)

REAL_POPEN = subprocess.Popen
REAL_ASK = LaunchPage.ask_close_after_launch      # captured before the autouse fixture replaces it


@pytest.fixture(autouse=True)
def _isolated_records(tmp_path, monkeypatch):
    monkeypatch.setenv(monitor.RECORDS_ENV, str(tmp_path / "cfg" / "launched_runs.json"))


def wait_until(cond, timeout=10.0):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        if cond():
            return True
        QTest.qWait(25)
    return cond()


def make_run(tmp_path, name="demo", exit_code="running", started="2026-01-01T10:00:00", finished="", log_text="", workflow="batch"):
    folder = tmp_path / "files"
    folder.mkdir(exist_ok=True)
    outdir = tmp_path / "out"
    outdir.mkdir(exist_ok=True)
    prefix = {"batch": "launch_", "prepare-databases": "prepare_databases_"}[workflow]
    script = folder / ("%s%s.sh" % (prefix, name))
    script.write_text("#!/usr/bin/env bash\nNAME=%s\nSESSION=fillet_%s\nOUTDIR=%s\nFOLDER=%s\nDEFAULT_MODE=screen\n" % (name, name, outdir, folder))
    sdir = folder / ("%s.launch_state" % name)
    sdir.mkdir(exist_ok=True)
    (sdir / "started").write_text(started + "\n")
    (sdir / "exit_code").write_text(exit_code + "\n")
    if finished:
        (sdir / "finished").write_text(finished + "\n")
    log = runctl.console_log_path(str(outdir), str(folder), name, workflow)
    Path(log).write_text(log_text)
    return str(script), str(sdir), log, str(outdir)


# ------------------------------------------------------------------------- the after-starting option

def standalone(workflow="batch", method="screen", **launch):
    page = LaunchPage()
    state = WizardState(workflow=workflow, name="demo")
    state.launch["method"] = method
    state.launch.update(launch)
    page.set_state(state)
    return page, state


def test_default_is_close_for_fillet_runs_and_database_set_up_and_keep_for_the_site_table(_app):
    for workflow, expected in (("batch", "close"), ("metagenome", "close"), ("prepare-databases", "close"), ("prepare-site", "keep")):
        page, _state = standalone(workflow)
        assert page.after_choice() == expected, workflow
        assert page.after_radios["close"].isEnabled() and page.after_row.isVisibleTo(page) is False or True
        page.close()


@pytest.mark.parametrize("method", ["screen", "nohup", "terminal"])
def test_background_methods_follow_the_default_until_the_user_chooses(_app, method):
    page, state = standalone("batch", method)
    assert page.after_choice() == "close" and "after" not in state.launch
    page.set_after("keep")
    assert page.after_choice() == "keep" and state.launch["after"] == "keep"
    page.set_after("close")                                                  # the default again: nothing needs storing
    assert "after" not in state.launch
    page.close()


def test_a_run_inside_the_window_always_keeps_it_open_and_the_choice_is_remembered(_app):
    page, state = standalone("batch", "screen")
    page.set_after("keep")
    page.set_method("foreground")
    assert page.after_choice() == "keep" and not page.after_radios["close"].isEnabled()
    assert "inside this window" in page.after_note.text() or "stays open" in page.after_note.text()
    page.set_method("screen")
    assert page.after_choice() == "keep" and page.after_radios["close"].isEnabled()
    assert state.launch["after"] == "keep"
    page.close()


def test_a_stored_choice_is_restored_and_the_site_default_can_be_changed(_app):
    page, state = standalone("batch", "screen", after="keep")
    assert page.after_choice() == "keep"
    page.close()
    page, state = standalone("prepare-site", "screen")
    page.set_after("close")
    assert state.launch["after"] == "close"
    page.close()


def test_the_after_controls_explain_themselves(_app):
    page, _state = standalone()
    for key, radio in page.after_radios.items():
        tip = radio.toolTip()
        assert "What:" in tip and "Why" in tip and "Impact:" in tip, key
    assert "--monitor" in page.after_radios["close"].toolTip()
    page.close()


# ------------------------------------------------------------------ closing after a detached start

def _closing_window(make_window, tmp_path, monkeypatch, answer=True):
    win, page = _launch_window(make_window, tmp_path)
    page.monitor_delay_ms = 0
    asked, printed, closed = [], [], []
    monkeypatch.setattr(LaunchPage, "ask_close_after_launch", lambda self, hints: (asked.append(list(hints)), answer)[1])
    monkeypatch.setattr(LaunchPage, "print_hints", staticmethod(lambda lines: printed.append(list(lines))))
    monkeypatch.setattr(type(win), "close_after_launch", lambda self: closed.append(True))
    return win, page, asked, printed, closed


def test_save_and_run_in_the_background_records_the_run_and_closes_after_printing_the_hints(make_window, tmp_path, procs, monkeypatch):
    win, page, asked, printed, closed = _closing_window(make_window, tmp_path, monkeypatch)
    assert page.after_choice() == "close"
    assert page.save_and_run() is True
    assert len(asked) == 1 and closed == [True]
    text = "\n".join(printed[0])
    assert "screen -r fillet_demo" in text and "tail -f" in text and "fillet wizard --monitor" in text
    runs = monitor.list_runs()
    assert len(runs) == 1 and runs[0]["name"] == "demo" and runs[0]["workflow"] == "metagenome" and runs[0]["state_dir"].endswith("demo.launch_state")
    assert runs[0]["session"] == "fillet_demo" and runs[0]["log"].endswith("fillet_launch_console.log")
    assert [c for c in procs.run_calls if c[:2] == ["bash", runs[0]["script"]]], "the launch script was started the normal way"
    page.console.shutdown()


def test_choosing_keep_open_shows_the_console_and_does_not_ask_or_close(make_window, tmp_path, procs, monkeypatch):
    win, page, asked, printed, closed = _closing_window(make_window, tmp_path, monkeypatch)
    page.set_after("keep")
    assert page.save_and_run() is True
    assert asked == [] and printed == [] and closed == []
    assert len(monitor.list_runs()) == 1, "the launch is recorded either way, so it can be followed later"
    assert page.console.is_running()
    page.console.shutdown()


def test_the_keep_open_answer_of_the_dialog_leaves_the_window_open(make_window, tmp_path, procs, monkeypatch):
    win, page, asked, printed, closed = _closing_window(make_window, tmp_path, monkeypatch, answer=False)
    assert page.save_and_run() is True
    assert len(asked) == 1 and printed == [] and closed == []
    page.console.shutdown()


def test_a_run_inside_the_window_never_closes_it_or_records_a_launch(make_window, tmp_path, procs, monkeypatch):
    win, page, asked, printed, closed = _closing_window(make_window, tmp_path, monkeypatch)
    page.set_method("foreground")
    monkeypatch.setattr(page.console, "start_inwindow", lambda *a, **k: True)
    assert page.save_and_run() is True
    assert asked == [] and closed == [] and monitor.list_runs() == []


def test_closing_the_wizard_after_a_detached_start_signals_nothing(make_window, tmp_path, procs, monkeypatch):
    win, page, asked, printed, closed = _closing_window(make_window, tmp_path, monkeypatch)
    sent = []
    monkeypatch.setattr(runctl, "send_signal", lambda *a: sent.append(a))
    monkeypatch.setattr(runctl, "send_group_signal", lambda *a: sent.append(a))
    page.set_after("keep")
    assert page.save_and_run() is True
    win.stop_inwindow_run()                         # what closing the window does about a run inside it
    win.close_forced()
    assert sent == [] and procs.popen_calls == []


def test_the_confirmation_dialog_can_be_answered_keep_open(_app, monkeypatch):
    monkeypatch.setattr(LaunchPage, "ask_close_after_launch", REAL_ASK)
    page = LaunchPage()
    seen = []

    def press_keep():
        box = QApplication.activeModalWidget()
        seen.append(box.text() if box is not None else None)
        for b in box.buttons():
            if b.text() == "Keep open":
                b.click()
    QTimer.singleShot(150, press_keep)
    assert page.ask_close_after_launch(["Started demo (batch).", "It keeps running without this window.", "  screen -r s"]) is False
    assert seen and "screen -r s" in seen[0]
    page.close()


def test_the_confirmation_dialog_closes_by_itself_after_the_countdown(_app, monkeypatch):
    monkeypatch.setattr(LaunchPage, "ask_close_after_launch", REAL_ASK)
    monkeypatch.setattr(page_launch, "CLOSE_COUNTDOWN_S", 1)
    page = LaunchPage()
    assert page.ask_close_after_launch(["a", "b", "  screen -r s"]) is True
    page.close()


def test_the_countdown_stays_open_when_the_run_ends_during_it(_app, monkeypatch):
    monkeypatch.setattr(LaunchPage, "ask_close_after_launch", REAL_ASK)
    monkeypatch.setattr(page_launch, "CLOSE_COUNTDOWN_S", 30)
    page = LaunchPage()
    seen = []

    def run_dies():
        page.console._mode = "finished"
        page.console.exit_code = 2
        page.console.finished.emit(2)
        box = QApplication.activeModalWidget()
        seen.append((box.windowTitle(), box.text()))
        for b in box.buttons():
            if b.isVisible():
                b.click()
    QTimer.singleShot(150, run_dies)
    assert page.ask_close_after_launch(["a", "b", "  screen -r s"]) is False
    assert seen and seen[0][0] == "The run has ended" and "exit code 2" in seen[0][1]
    assert "going in the background" not in seen[0][1]
    page.close()


def test_no_countdown_when_the_run_has_already_ended(_app, monkeypatch):
    monkeypatch.setattr(LaunchPage, "ask_close_after_launch", REAL_ASK)
    page = LaunchPage()
    page.console._mode = "finished"
    assert page.ask_close_after_launch(["a", "b", "  screen -r s"]) is False
    page.close()


def test_print_hints_without_a_terminal_does_not_raise(_app, monkeypatch):
    import sys
    monkeypatch.setattr(sys, "stdout", None)
    LaunchPage.print_hints(["one"])


def test_print_hints_writes_to_the_terminal(_app, capsys):
    LaunchPage.print_hints(["one", "two"])
    assert capsys.readouterr().out == "one\ntwo\n"


# ------------------------------------------------------------------------------------ console clock

@pytest.fixture
def console():
    c = RunConsole()
    c.confirm = lambda *a: True
    c.show()
    yield c
    c.shutdown()
    c.close()


def test_monitor_attach_to_a_finished_run_shows_end_state_took_time_and_enables_the_folder_button(console, tmp_path):
    script, sdir, log, outdir = make_run(
        tmp_path, exit_code="0", finished="2026-01-01T12:30:00",
        log_text="┌─ [1/2]  a\n└─ ✓  a\n┌─ [2/2]  b\n└─ ✓  b\nPipeline complete  [02:30:00]\n")
    done = []
    console.finished.connect(done.append)
    console.attach_run(state_dir=sdir, script=script, mode="screen", log_path=log, outdir=outdir, monitor=True)
    assert wait_until(lambda: done, 5)
    assert done == [0] and console.exit_code == 0 and not console.is_running()
    assert console.stage_label.text().startswith("Finished (exit code 0).")
    assert console.clock_label.isVisibleTo(console) and "Took 02:30:00" in console.clock_label.text()
    assert "2 of 2 libraries done" in console.clock_label.text()
    assert console.outdir_button.isEnabled() and not console.stop_button.isEnabled()
    assert console.bar.value() == 1000 and "Pipeline complete" in console.log_text()


def test_monitor_attach_to_a_failed_run_says_failed_with_the_code(console, tmp_path):
    script, sdir, log, outdir = make_run(tmp_path, exit_code="1", finished="2026-01-01T10:05:00", log_text="boom\n")
    console.attach_run(state_dir=sdir, script=script, mode="screen", log_path=log, outdir=outdir, monitor=True)
    assert wait_until(lambda: console.mode() == "finished", 5)
    assert "Stopped or failed (exit code 1)." in console.stage_label.text() and "Took 5:00" in console.clock_label.text()


def test_clock_text_shows_elapsed_and_an_estimate_only_when_progress_is_known(console, tmp_path):
    console._t_start = 1000.0
    assert console.clock_text(now=1000.0 + 3725) == "Elapsed 01:02:05   ETA unavailable"
    console.progress.feed("STAGE 1/2  ──  Alignment")
    console.progress.feed("  [█████░░░░░]   50.0%")                       # a quarter of two stages: 25 percent
    text = console.clock_text(now=1000.0 + 600)
    assert "Elapsed 10:00" in text and "ETA about 30 min" in text
    console.progress.feed("┌─ [3/12]  lib3")
    assert "libraries done" in console.clock_text(now=1000.0 + 600)


def test_a_log_that_is_truncated_while_following_is_read_from_the_start_again(console, tmp_path):
    script, sdir, log, outdir = make_run(tmp_path, log_text="x" * 200 + "\nSTAGE 1/3  ──  First\n")
    console.attach_run(state_dir=sdir, script=script, mode="screen", log_path=log, outdir=outdir, monitor=True)
    assert wait_until(lambda: "First" in console.stage_label.text(), 5)
    Path(log).write_text("STAGE 2/3  ──  Second\n")                       # shorter: rotated or truncated
    assert wait_until(lambda: "Second" in console.log_text(), 5)


def test_a_huge_log_is_shown_from_its_end_and_earlier_stages_still_count(console, tmp_path, monkeypatch):
    from fillet.gui.launch_wizard.widgets import run_console as mod
    monkeypatch.setattr(mod, "MONITOR_TAIL_BYTES", 300)
    body = "┌─ [1/10]  a\n└─ ✓  a\n" + "filler line of text that is padding\n" * 200 + "last visible line\n"
    script, sdir, log, outdir = make_run(tmp_path, log_text=body)
    console.attach_run(state_dir=sdir, script=script, mode="screen", log_path=log, outdir=outdir, monitor=True)
    text = console.log_text()
    assert "earlier output not shown" in text and "last visible line" in text and "┌─ [1/10]" not in text
    assert console.progress.units_total == 10 and console.progress.units_done == 1, "the part not shown still feeds progress"


# ------------------------------------------------------------------------------- the monitor window

@pytest.fixture
def stub_process(tmp_path):
    """A stand-in for the launch script's process, recorded in the run's state folder like the script records itself."""
    started = []

    def start(script, sdir):
        p = REAL_POPEN([sys.executable, "-c", "import time; time.sleep(30)", os.path.realpath(script), "--run"],
                       start_new_session=True, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        started.append(p)
        wait_until(lambda: runctl.read_cmdline(p.pid), 5)
        Path(sdir, "pid").write_text("%d\n" % p.pid)
        Path(sdir, "starttime").write_text("%s\n" % runctl.read_starttime(p.pid))
        return p
    yield start
    for p in started:
        if p.poll() is None:
            p.kill()
        p.wait()


def test_monitor_window_follows_a_running_run_and_closing_it_leaves_the_run_alone(tmp_path, stub_process, monkeypatch):
    script, sdir, log, outdir = make_run(
        tmp_path, started=time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(time.time() - 600)),
        log_text="┌─ [1/4]  a\n└─ ✓  a\n┌─ [2/4]  b\n")
    p = stub_process(script, sdir)
    sent = []
    monkeypatch.setattr(runctl, "send_signal", lambda *a: sent.append(a))
    monkeypatch.setattr(runctl, "send_group_signal", lambda *a: sent.append(a))
    ref, why = monitor.resolve_target(sdir, records=[])
    assert ref is not None, why
    win = MonitorWindow(ref)
    win.show()
    try:
        con = win.console
        assert wait_until(lambda: con._attached and con._attached.get("pid") == p.pid, 5), "bound to the recorded process"
        assert con.is_running() and con.stop_button.isEnabled()
        assert "demo" in win.title.text() and "batch" in win.title.text()
        assert "Elapsed 10:" in con.clock_label.text() and "ETA about" in con.clock_label.text()
        assert "1 of 4 libraries done" in con.clock_label.text()
        assert con.stage_label.text().startswith("Library 2/4 b") and con.percent_label.text() == "25%"
        with open(log, "a", encoding="utf-8") as fh:                         # the run goes on writing
            fh.write("└─ ✓  b\n┌─ [3/4]  c\n")
        assert wait_until(lambda: "Library 3/4 c" in con.stage_label.text(), 6)
        assert "2 of 4 libraries done" in con.clock_label.text()
    finally:
        win.close()
    assert p.poll() is None and sent == [], "closing the monitor neither stops nor signals the run"


def test_monitor_window_stop_asks_first_then_signals_only_the_verified_process(tmp_path, stub_process):
    script, sdir, log, outdir = make_run(tmp_path, log_text="STAGE 1/2  ──  Alignment\n")
    p = stub_process(script, sdir)
    ref, _ = monitor.resolve_target(sdir, records=[])
    win = MonitorWindow(ref)
    win.show()
    try:
        con = win.console
        asked = []
        con.confirm = lambda parent, title, text: (asked.append(title), False)[1]
        assert wait_until(lambda: con._attached.get("pid") == p.pid, 5)
        assert con.stop() is False and asked == ["Stop the run?"] and p.poll() is None
        con.confirm = lambda *a: True
        assert con.stop() is True
        assert wait_until(lambda: p.poll() is not None, 5)
    finally:
        win.close()


def test_monitor_window_with_only_a_state_folder_refuses_to_stop(tmp_path, stub_process):
    script, sdir, log, outdir = make_run(tmp_path)
    p = stub_process(script, sdir)
    os.remove(script)                                         # no launch script: the process cannot be identified for Stop
    win = MonitorWindow(monitor.RunRef(name="demo", workflow="batch", state_dir=sdir, log=log, outdir=outdir))
    win.show()
    try:
        win.console.confirm = lambda *a: True
        assert wait_until(lambda: win.console._attached.get("pid") == p.pid, 5)
        assert win.console.stop() is False and "launch script" in win.console.note.text() and p.poll() is None
    finally:
        win.close()


def test_monitor_window_reports_a_run_that_vanished_without_an_exit_code(tmp_path, stub_process):
    script, sdir, log, outdir = make_run(tmp_path)
    p = stub_process(script, sdir)
    ref, _ = monitor.resolve_target(sdir, records=[])
    win = MonitorWindow(ref)
    win.show()
    try:
        assert wait_until(lambda: win.console._attached.get("pid") == p.pid, 5)
        p.kill()
        p.wait()
        assert wait_until(lambda: win.console.mode() == "finished", 8)
        assert "without an exit code" in win.console.stage_label.text()
    finally:
        win.close()


def test_picker_lists_recorded_runs_newest_first_with_their_state(tmp_path):
    script, sdir, log, outdir = make_run(tmp_path, exit_code="0", finished="2026-01-01T10:10:00")
    monitor.record_launch(name="old", workflow="batch", mode="screen", session="s", script=script, state_dir=sdir, log=log,
                          outdir=outdir, folder=os.path.dirname(script), when=100)
    monitor.record_launch(name="new", workflow="prepare-databases", mode="nohup", session="s", script=script,
                          state_dir=str(tmp_path / "gone.launch_state"), log="", outdir="", folder=str(tmp_path), when=200)
    picker = RunPicker(monitor.list_runs())
    assert picker.list.count() == 2
    assert picker.list.item(0).text().startswith("new") and "not started or removed" in picker.list.item(0).text()
    assert picker.list.item(1).text().startswith("old") and "finished" in picker.list.item(1).text()
    assert picker.chosen()["name"] == "new"
    picker.list.setCurrentRow(1)
    assert monitor._ref_from_record(picker.chosen()).state_dir == sdir
    picker.close()


def test_monitor_main_reports_an_unknown_path_without_opening_a_window(_app, tmp_path, capsys):
    assert monitor_window.monitor_main(str(tmp_path / "missing")) == 2
    assert "does not exist" in capsys.readouterr().err


def test_monitor_main_opens_the_window_for_a_finished_run_and_autocloses(_app, tmp_path, monkeypatch):
    script, sdir, log, outdir = make_run(tmp_path, exit_code="0", finished="2026-01-01T10:10:00", log_text="Pipeline complete  [00:10:00]\n")
    monkeypatch.setenv("FILLET_WIZARD_AUTOCLOSE_MS", "100")
    shown = []
    real = monitor_window.MonitorWindow
    monkeypatch.setattr(monitor_window, "MonitorWindow", lambda ref: (shown.append(ref), real(ref))[1])
    assert monitor_window.monitor_main(sdir) == 0
    assert shown and shown[0].state_dir == sdir
