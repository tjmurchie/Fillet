"""Main-window integration and save-while-running guard of the launch wizard (offscreen, no real run is started)."""
from __future__ import annotations

import os
import signal
import sys

import pytest  # noqa: F401
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QMessageBox  # noqa: E402

from fillet.gui.launch_wizard.window import FilletLaunchWizard, KEY_TO_ID  # noqa: E402
from fillet.wizard import emit  # noqa: E402

from test_gui_launch_wizard_gateb import wait_until  # noqa: E402,F401
from test_gui_launch_wizard_pages import (  # noqa: E402,F401
    Recorder, _app, _launch_window, _no_modal_warning, _no_validation, _run_state, make_window, procs, settle,
)


def _question_patch(monkeypatch, answers, asked):
    B = QMessageBox.StandardButton

    def question(parent, title, text, buttons=B.Yes | B.No, default=B.NoButton):
        asked.append(title)
        return answers[title]
    monkeypatch.setattr(QMessageBox, "question", staticmethod(question))


def test_main_window_close_asks_the_open_wizard_first_and_stays_open_when_it_refuses(tmp_path, monkeypatch):
    from fillet.gui import main_window as mw
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(tmp_path / "databases.json"))
    win = mw.FilletMainWindow()
    win.show()
    B = QMessageBox.StandardButton
    asked = []
    answers = {"Save changes?": B.Cancel}
    _question_patch(monkeypatch, answers, asked)
    try:
        wizard = win.open_launch_wizard()
        assert wizard is not None and wizard.isVisible()
        wizard._mark_dirty()
        assert win.close() is False, "the wizard refused, so the main window must stay open"
        assert asked == ["Save changes?"] and wizard.isVisible() and win.isVisible()
        answers["Save changes?"] = B.Discard
        assert win.close() is True
        assert asked == ["Save changes?", "Save changes?"] and not wizard.isVisible()
    finally:
        wizard = getattr(win, "_launch_wizard", None)
        if wizard is not None and wizard.isVisible():
            wizard.close_forced()
        win.close()


def test_main_window_close_with_a_running_inwindow_run_asks_before_stopping_it(tmp_path, monkeypatch):
    from fillet.gui import main_window as mw
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(tmp_path / "databases.json"))
    win = mw.FilletMainWindow()
    win.show()
    B = QMessageBox.StandardButton
    asked = []
    answers = {"A run is going": B.No}
    _question_patch(monkeypatch, answers, asked)
    wizard = win.open_launch_wizard()
    page = wizard.pages[KEY_TO_ID["launch"]]
    assert page.console.start_inwindow([sys.executable, "-c", "import time; time.sleep(20)"])
    proc = page.console._proc
    try:
        assert win.close() is False
        assert asked == ["A run is going"] and proc.poll() is None and page.console.signals_sent == []
        answers["A run is going"] = B.Yes
        assert win.close() is True
        assert page.console.signals_sent == [int(signal.SIGINT)]
        assert wait_until(lambda: proc.poll() is not None, 10)
    finally:
        if proc.poll() is None:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
        if wizard.isVisible():
            wizard.close_forced()
        win.close()


def test_reopening_the_wizard_does_not_accumulate_instances(tmp_path, monkeypatch):
    from fillet.gui import main_window as mw
    monkeypatch.setenv("FILLET_DB_REGISTRY", str(tmp_path / "databases.json"))
    win = mw.FilletMainWindow()
    win.show()
    try:
        for _ in range(3):
            wizard = win.open_launch_wizard()
            wizard.close_forced()
            QTest.qWait(30)
        win.open_launch_wizard()
        QTest.qWait(30)
        from qtpy.QtCore import QCoreApplication, QEvent
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        assert len(win.findChildren(FilletLaunchWizard)) == 1
        win._launch_wizard.close_forced()
    finally:
        win.close()


def test_save_into_the_same_run_is_refused_while_its_run_is_going(make_window, tmp_path, monkeypatch):
    win, page = _launch_window(make_window, tmp_path)
    folder = str(tmp_path / "saved")
    assert page.save() is not None
    assert page.console.start_inwindow([sys.executable, "-c", "import time; time.sleep(20)"])
    proc = page.console._proc
    page._running_target = (os.path.realpath(folder), emit.safe_name(win.state.name))
    notes = []
    monkeypatch.setattr(page, "notify", lambda title, text: notes.append((title, text)))
    boxes = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: boxes.append(a[1:3]) or QMessageBox.StandardButton.Ok)
    try:
        before = (tmp_path / "saved" / ("%s.fillet_run.toml" % emit.safe_name(win.state.name))).read_text()
        assert page.save() is None and notes and "still going" in notes[-1][1]
        assert page.save_and_check() is False
        assert win.save_to(folder) is None and boxes and "still going" in boxes[-1][1]
        after = (tmp_path / "saved" / ("%s.fillet_run.toml" % emit.safe_name(win.state.name))).read_text()
        assert before == after, "the running run's settings file must not be rewritten"
        # another folder, or another name, is still allowed
        other = str(tmp_path / "elsewhere")
        assert win.save_to(other) is not None
        # the same folder through a symlink is the same run
        link = tmp_path / "link_to_saved"
        os.symlink(folder, str(link))
        assert page.save_block_reason(str(link))
    finally:
        os.killpg(proc.pid, signal.SIGKILL)
        proc.wait()
    wait_until(lambda: not page.console.is_running(), 10)
    assert page.save_block_reason(folder) == ""
