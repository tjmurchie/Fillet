"""Review fixes for the Save-and-launch page, the Review page, the run console and the window close path.

Nothing here starts a real run: process seams are recorders, and the only child processes are ``sys.executable -c``
stand-ins that these tests start and signal themselves.
"""
from __future__ import annotations

import os
import signal
import subprocess
import sys
import time
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QMessageBox, QWizard  # noqa: E402

from fillet.gui.launch_wizard.widgets.run_console import RunConsole  # noqa: E402
from fillet.gui.launch_wizard.window import KEY_TO_ID  # noqa: E402
from fillet.wizard import reviewmodel, runctl  # noqa: E402
from fillet.wizard.issues import issue, make_report  # noqa: E402

# fixtures and helpers of the pages tests (imported by name so pytest finds the fixtures)
from test_gui_launch_wizard_pages import (  # noqa: E402,F401
    Recorder, _app, _launch_window, _no_modal_warning, _no_validation, _run_state, make_window, procs, settle,
)

REAL_POPEN = subprocess.Popen


def wait_until(cond, timeout=15.0):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        if cond():
            return True
        QTest.qWait(25)
    return cond()


@pytest.fixture
def console():
    c = RunConsole()
    c.confirm = lambda *a: True
    c.show()
    yield c
    if c.is_running():
        c.shutdown(stop_inwindow=True)
        wait_until(lambda: not c.is_running(), 10)
    c.shutdown()
    c.close()


@pytest.fixture
def background(tmp_path):
    """A stand-in for the launch script's process, plus the state folder the script would write."""
    procs_started = []
    script = str(tmp_path / "launch_run.sh")
    sdir = runctl.state_dir(str(tmp_path), "run")
    os.makedirs(sdir)

    def start(write_starttime=True):
        p = REAL_POPEN([sys.executable, "-c", "import time; time.sleep(20)", os.path.realpath(script), "--run"],
                       start_new_session=True, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        procs_started.append(p)
        wait_until(lambda: runctl.read_cmdline(p.pid), 5)
        Path(sdir, "pid").write_text("%d\n" % p.pid)
        if write_starttime:
            Path(sdir, "starttime").write_text("%s\n" % runctl.read_starttime(p.pid))
        Path(sdir, "started").write_text("2026-01-01T00:00:00\n")
        Path(sdir, "exit_code").write_text("running\n")
        return p
    yield script, sdir, start
    for p in procs_started:
        if p.poll() is None:
            p.kill()
        p.wait()


def _attach(console, tmp_path, script, sdir):
    log = tmp_path / "fillet_launch_console.log"
    log.write_text("")
    console.attach_run(state_dir=sdir, script=script, mode="screen", log_path=str(log), outdir="")
    return log


# ------------------------------------------------------------------------------------------ console

def test_attached_run_whose_process_died_without_an_exit_code_ends_as_such(console, tmp_path, background):
    script, sdir, start = background
    p = start()
    _attach(console, tmp_path, script, sdir)
    done = []
    console.finished.connect(done.append)
    assert wait_until(lambda: console._attached and console._attached.get("pid") == p.pid, 5)     # bound to the recorded process
    p.kill()
    p.wait()
    assert wait_until(lambda: console.mode() == "finished", 8)
    assert console.exit_code is None and done == [-1]
    assert "without an exit code" in console.stage_label.text() and not console.is_running()
    assert "exit code" in console.note.text() and not console.stop_button.isEnabled()


def test_a_dead_process_with_a_written_exit_code_still_reports_that_code(console, tmp_path, background):
    script, sdir, start = background
    p = start()
    _attach(console, tmp_path, script, sdir)
    assert wait_until(lambda: console._attached and console._attached.get("pid") == p.pid, 5)
    Path(sdir, "exit_code").write_text("130\n")
    p.kill()
    p.wait()
    assert wait_until(lambda: console.mode() == "finished", 8)
    assert console.exit_code == 130


def test_a_reused_pid_with_another_start_time_is_not_followed_and_not_signalled(console, tmp_path, background):
    script, sdir, start = background
    p = start()
    Path(sdir, "starttime").write_text("1\n")                         # not the start time of the process behind the pid
    _attach(console, tmp_path, script, sdir)
    assert console.stop() is False and console.signals_sent == []
    assert "start time" in console.note.text() and p.poll() is None
    assert wait_until(lambda: console.mode() == "finished", 8)         # it is also not mistaken for this run's process
    assert console.exit_code is None


def test_stop_refuses_a_run_that_recorded_no_start_time(console, tmp_path, background):
    script, sdir, start = background
    p = start(write_starttime=False)
    _attach(console, tmp_path, script, sdir)
    assert console.stop() is False and console.signals_sent == []
    assert "start time" in console.note.text() and p.poll() is None


def test_a_background_run_that_never_records_a_process_id_is_given_up_after_the_grace_period(console, tmp_path, background, monkeypatch):
    script, sdir, start = background
    monkeypatch.setattr("fillet.gui.launch_wizard.widgets.run_console.ATTACH_GRACE_S", 0)
    _attach(console, tmp_path, script, sdir)
    assert wait_until(lambda: console.mode() == "finished", 8)
    assert console.exit_code is None and "never recorded a process id" in console.note.text()


def test_progress_bar_has_a_percent_text(console):
    console.feed_line("  [██████░░░░░░░░░░░░]   42.5%")
    assert console.percent_label.text() in ("43%", "42%") and console.bar.value() > 0
    console.clear()
    assert console.percent_label.text() == ""


def test_progress_bar_lines_share_one_updating_line_even_without_carriage_returns(console):
    for p in (10, 40, 90):
        console.feed_line("  [" + "█" * (p // 10) + "░" * (10 - p // 10) + "]   %d.0%%" % p)
    console.feed_line("final line")
    lines = [l for l in console.log_text().splitlines() if l]
    assert lines[-1] == "final line" and sum("%" in l for l in lines) == 1 and "90.0%" in lines[0]


def test_stop_dialog_text_is_accurate(console):
    asked = []
    console.confirm = lambda parent, title, text: (asked.append(text), False)[1]
    p = REAL_POPEN([sys.executable, "-c", "import time; time.sleep(20)"], start_new_session=True)
    try:
        console._proc, console._mode = p, "inwindow"
        console.stop()
    finally:
        p.kill()
        p.wait()
    assert asked and "finishes what it is doing" not in asked[0] and "stops now" in asked[0]


def test_reader_thread_survives_a_deleted_console(tmp_path):
    from fillet.gui.launch_wizard.widgets import run_console as mod
    c = RunConsole()
    c.confirm = lambda *a: True
    assert c.start_inwindow([sys.executable, "-c", "import time\nprint('x', flush=True)\ntime.sleep(0.5)\nprint('y', flush=True)"])
    proc = c._proc
    c.shutdown()
    c.setParent(None)
    c.deleteLater()
    del c
    QTest.qWait(50)
    assert wait_until(lambda: proc.poll() is not None, 10)             # reaped, not left as a zombie, and nothing raised
    assert mod is not None


# ------------------------------------------------------------------------------------------ launch page

def test_footer_save_is_hidden_on_the_launch_page_only(make_window, tmp_path, procs):
    win, page = _launch_window(make_window, tmp_path)
    button = win.button(QWizard.WizardButton.CustomButton3)
    assert not button.isVisibleTo(win)
    assert win.jump_to(KEY_TO_ID["review"])
    settle()
    assert button.isVisibleTo(win)
    assert win.jump_to(KEY_TO_ID["launch"])
    settle()
    assert not button.isVisibleTo(win)


def test_the_save_buttons_live_in_the_fixed_footer_not_the_scrolling_content(make_window, tmp_path, procs):
    win, page = _launch_window(make_window, tmp_path)
    for button in (page.save_button, page.check_button, page.run_button, page.show_button):
        assert page._footer.isAncestorOf(button) and not page._content.isAncestorOf(button)
    assert not page._footer.isHidden()


def test_blocked_run_reason_is_a_visible_line_under_the_buttons(make_window, tmp_path, procs):
    win, page = _launch_window(make_window, tmp_path)
    page.set_method("none")
    assert not page.run_button.isEnabled()
    assert page.reason_label.isVisibleTo(page) and "Do not run" in page.reason_label.text()
    page.set_method("screen")
    assert page.run_button.isEnabled() and page.reason_label.text() == "" and not page.reason_label.isVisibleTo(page)


def test_the_screen_session_field_only_shows_for_screen(make_window, tmp_path, procs):
    win, page = _launch_window(make_window, tmp_path)
    assert page.session_row.isVisibleTo(page)
    for method in ("nohup", "terminal", "foreground", "none"):
        page.set_method(method)
        assert not page.session_row.isVisibleTo(page), method
    page.set_method("screen")
    assert page.session_row.isVisibleTo(page)


def test_detached_methods_say_that_they_add_yes(make_window, tmp_path, procs):
    win, page = _launch_window(make_window, tmp_path)
    for method in ("screen", "nohup", "none"):
        page.set_method(method)
        assert "--yes" in page.method_note.text(), method
    for method in ("foreground", "terminal"):
        page.set_method(method)
        assert "--yes" not in page.method_note.text(), method


def test_warnings_are_acknowledged_once_per_distinct_warning_set(make_window, tmp_path, procs):
    reports = {"r": make_report([issue("SHEET_NO_CONTROLS", "no controls", page="samples")], ("cheap", "medium"))}

    def validator(st, tiers=(), **kw):
        return reports["r"]
    win, page = _launch_window(make_window, tmp_path, validate_fn=validator)
    win.runner.run_now()
    assert win.runner.wait_idle(10)
    page.monitor_delay_ms = 0
    asked = []
    page.confirm_warnings = lambda ws: (asked.append(sorted(w.message for w in ws)), True)[1]
    assert page.save_and_run() is True
    assert asked == [["no controls"]]
    page.console.shutdown()
    page.console._mode = "idle"                                          # the first attached run is over
    assert page.save_and_run() is True
    assert asked == [["no controls"]], "the same warning set is not asked about again"
    page.console.shutdown()
    page.console._mode = "idle"
    reports["r"] = make_report([issue("SHEET_NO_CONTROLS", "no controls", page="samples"),
                                issue("SHEET_AGE_LARGE", "no age", page="samples")], ("cheap", "medium"))
    page.on_report(reports["r"])
    assert page.save_and_run() is True
    assert asked[-1] == ["no age", "no controls"] and len(asked) == 2, "a changed warning set is asked about again"
    page.console.shutdown()


# ------------------------------------------------------------------------------------------ review page

def test_long_changed_list_starts_collapsed_and_a_short_one_does_not(make_window, tmp_path, procs, monkeypatch):
    win = make_window(_run_state(), validate_fn=_no_validation)
    win.restart()
    rows = [reviewmodel.ChangedRow("o%d" % i, "Option %d" % i, "x", "y", "why", "advanced") for i in range(12)]
    monkeypatch.setattr(reviewmodel, "changed_rows", lambda state: rows)
    win.jump_to(KEY_TO_ID["review"])
    settle(300)
    page = win.pages[KEY_TO_ID["review"]]
    assert page.changed_box.title() == "Changed from default (12)"
    assert page.changed_collapsible() and not page.changed_body.isVisibleTo(page) and page.changed_toggle.isVisibleTo(page)
    assert page.changed_toggle.text() == "Show all 12 changes"
    page.changed_toggle.click()
    assert page.changed_body.isVisibleTo(page) and page.changed_toggle.text() == "Hide the list"
    monkeypatch.setattr(reviewmodel, "changed_rows", lambda state: rows[:3])
    page.refresh()
    assert not page.changed_collapsible() and page.changed_body.isVisibleTo(page) and not page.changed_toggle.isVisibleTo(page)


def test_review_summary_does_not_repeat_the_registry_dates(make_window, tmp_path, procs):
    win = make_window(_run_state(), validate_fn=_no_validation)
    win.restart()
    win.jump_to(KEY_TO_ID["review"])
    settle(300)
    page = win.pages[KEY_TO_ID["review"]]
    assert "NT database nt-2026-07-20 (snapshot 2026-07-20)" in page.summary_text
    assert "NT snapshot date:" not in page.summary_text and "Taxonomy date:" not in page.summary_text, page.summary_text


def test_preview_boxes_are_taller_when_open(make_window, tmp_path, procs):
    win = make_window(_run_state(), validate_fn=_no_validation)
    win.restart()
    win.jump_to(KEY_TO_ID["review"])
    settle(300)
    box = win.pages[KEY_TO_ID["review"]].previews["script"]
    assert box.edit.minimumHeight() >= 240 and box.edit.maximumHeight() >= 480 and not box.is_expanded()


# ------------------------------------------------------------------------------------------ closing the window

def test_close_asks_both_questions_before_any_signal_is_sent(make_window, tmp_path, monkeypatch):
    win = make_window(_run_state(), validate_fn=_no_validation)
    win.restart()
    page = win.pages[KEY_TO_ID["launch"]]
    assert page.console.start_inwindow([sys.executable, "-c", "import time; time.sleep(20)"])
    proc = page.console._proc
    win._mark_dirty()
    B = QMessageBox.StandardButton
    asked = []
    answers = {"A run is going": B.Yes, "Save changes?": B.Cancel}

    def question(parent, title, text, buttons=B.Yes | B.No, default=B.NoButton):
        asked.append(title)
        return answers[title]
    monkeypatch.setattr(QMessageBox, "question", staticmethod(question))
    try:
        win.reject()
        assert asked == ["A run is going", "Save changes?"]
        assert page.console.signals_sent == [] and proc.poll() is None, "Cancel in 'Save changes?' must leave the run alone"
        answers["Save changes?"] = B.Discard
        win.reject()
        assert page.console.signals_sent == [int(signal.SIGINT)]
        assert wait_until(lambda: proc.poll() is not None, 10)
    finally:
        if proc.poll() is None:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
        win.close_forced()
