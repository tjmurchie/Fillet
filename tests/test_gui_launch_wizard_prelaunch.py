"""Launch readiness on the Review and Save-and-launch pages, the pre-launch reminder, the plausibility launch model and
``fillet wizard --resume``. Fakes only: no process, screen session or build is ever started."""
from __future__ import annotations

import io
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QSettings  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QDialog, QMessageBox  # noqa: E402

import wizard_golden_support as gold  # noqa: E402
from fillet.gui.launch_wizard import build_launch  # noqa: E402
from fillet.gui.launch_wizard.page_launch import LaunchPage  # noqa: E402
from fillet.gui.launch_wizard.widgets import prelaunch_dialog as pd  # noqa: E402
from fillet.gui.launch_wizard.window import KEY_TO_ID, FilletLaunchWizard  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import completion, launch, monitor, plaushandoff, plausmodel, prelaunch, readiness, resume as rs, runctl  # noqa: E402
from fillet.wizard.buildprogress import BuildSpec  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def settle(ms: int = 220):
    QTest.qWait(ms)
    assert wait_for_tasks(10)
    QTest.qWait(10)


def _no_validation(state, tiers=(), **kwargs):
    return make_report([], tiers)


@pytest.fixture(autouse=True)
def _quiet_boxes(monkeypatch):
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: QMessageBox.StandardButton.Ok)
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: QMessageBox.StandardButton.Ok)
    monkeypatch.setattr(LaunchPage, "ask_close_after_launch", lambda self, hints: False)


class Recorder:
    def __init__(self):
        self.run_calls, self.popen_calls = [], []

    def popen(self, argv, **kw):
        self.popen_calls.append(list(argv))
        return subprocess.CompletedProcess(argv, 0)

    def run(self, argv, **kw):
        self.run_calls.append(list(argv))
        if argv[:2] == ["screen", "-ls"]:
            return subprocess.CompletedProcess(argv, 0, stdout="No Sockets found.\n", stderr="")
        return subprocess.CompletedProcess(argv, 0, stdout="Started in the screen session.\n", stderr="")


@pytest.fixture
def procs(monkeypatch):
    rec = Recorder()
    monkeypatch.setattr(runctl, "popen", rec.popen)
    monkeypatch.setattr(runctl, "run", rec.run)
    return rec


@pytest.fixture
def make_window():
    made = []

    def build(state=None, **kw):
        win = FilletLaunchWizard(state or WizardState(workflow="batch", name="demo"), validate_fn=_no_validation, **kw)
        win.resize(1280, 800)
        made.append(win)
        return win

    yield build
    for win in made:
        win.close_forced()


def _run_state():
    state = gold.metagenome_pe_fastq()
    state.name = "demo"
    return state


def _launch_window(make_window, tmp_path):
    win = make_window(_run_state())
    win.restart()
    win.save_folder = str(tmp_path / "saved")
    assert win.jump_to(KEY_TO_ID["launch"])
    settle()
    page = win.pages[KEY_TO_ID["launch"]]
    page.monitor_delay_ms = 0
    return win, page


# ------------------------------------------------------------------------------------------------ the dialogs

def test_the_reminder_dialog_shows_the_command_and_the_per_task_checkbox_and_remembers_the_choice(monkeypatch):
    reminder = prelaunch.reminder_for("run", "screen", command="bash /x/launch_a.sh --screen", session="fillet_a", log="/x/a.log",
                                      warnings=["Output folder already holds results"])
    dialog = pd.ReminderDialog(reminder)
    assert "screen -r fillet_a" in dialog.text_label.text()
    assert dialog.command_edit.toPlainText() == "bash /x/launch_a.sh --screen"
    assert dialog.dont_show.text() == "Don't show this again for Fillet runs"
    assert not dialog.warning_label.isHidden() and "already holds results" in dialog.warning_label.text()
    assert dialog.continue_button.text() == "Continue" and dialog.cancel_button.text() == "Cancel"
    dialog.copy_button.click()
    assert QApplication.clipboard().text() == "bash /x/launch_a.sh --screen"
    assert pd.wanted("run")
    shown = []

    def fake_exec(self):
        shown.append(self)
        self.dont_show.setChecked(True)
        return QDialog.DialogCode.Accepted

    monkeypatch.setattr(pd.ReminderDialog, "exec", fake_exec)
    assert pd.ask_reminder_real(None, reminder) is True and len(shown) == 1
    assert not pd.wanted("run") and pd.wanted("database") and pd.wanted("plausibility")      # only that task type
    assert QSettings("TackleBox", "Fillet").value("launchWizard/remind/run") in (False, "false")
    assert pd.ask_reminder_real(None, reminder) is True and len(shown) == 1                 # not shown again
    pd.set_wanted("run", True)
    assert pd.wanted("run")


def test_cancel_in_the_reminder_means_do_not_start_and_leaves_the_choice_alone(monkeypatch):
    reminder = prelaunch.reminder_for("database", "foreground")
    monkeypatch.setattr(pd.ReminderDialog, "exec", lambda self: (self.dont_show.setChecked(True), QDialog.DialogCode.Rejected)[1])
    assert pd.ask_reminder_real(None, reminder) is False and pd.wanted("database")


def test_the_reminder_dialog_scrolls_its_text_and_lists_every_command_with_a_copy_button():
    reminder = prelaunch.reminder_for("run", "screen", command="bash /x/launch_a.sh --screen", session="fillet_a", log="/x/a.log")
    reminder.commands = [("Reattach", "screen -r fillet_a"), ("Follow the log", "tail -f /x/a.log")]
    dialog = pd.ReminderDialog(reminder)
    assert dialog.text_area.widget() is dialog.text_label and dialog.text_area.widgetResizable()
    assert [r["command"] for r in dialog.command_rows] == ["screen -r fillet_a", "tail -f /x/a.log"]
    dialog.command_rows[1]["copy"].click()
    assert QApplication.clipboard().text() == "tail -f /x/a.log"
    assert pd.ReminderDialog(prelaunch.reminder_for("run", "foreground")).command_rows == []


def test_the_in_window_reminder_dialog_has_no_command_box():
    dialog = pd.ReminderDialog(prelaunch.reminder_for("plausibility", "window"))
    assert dialog.command_edit is None and "few minutes to an hour or more" in dialog.text_label.text()


def test_the_launch_model_dialog_chooses_and_remembers_the_way_to_build(monkeypatch):
    dialog = pd.LaunchModelDialog()
    assert dialog.window_radio.isChecked() and not dialog.offer_box.isEnabled()
    assert dialog.choice() == pd.LaunchChoice("window", False)
    dialog.terminal_radio.setChecked(True)
    assert dialog.offer_box.isEnabled()
    dialog.offer_box.setChecked(True)
    assert dialog.choice() == pd.LaunchChoice("terminal", True)
    dialog.window_radio.setChecked(True)
    assert dialog.choice().offer_reopen is False          # an offer only counts for a hand-off

    def fake_exec(self):
        self.terminal_radio.setChecked(True)
        self.offer_box.setChecked(True)
        return QDialog.DialogCode.Accepted

    monkeypatch.setattr(pd.LaunchModelDialog, "exec", fake_exec)
    assert pd.ask_launch_model_real(None) == pd.LaunchChoice("terminal", True)
    again = pd.LaunchModelDialog(model="terminal", offer=True)
    assert again.terminal_radio.isChecked() and again.offer_box.isChecked()
    monkeypatch.setattr(pd.LaunchModelDialog, "exec", lambda self: QDialog.DialogCode.Rejected)
    assert pd.ask_launch_model_real(None) is None


# ------------------------------------------------------------------------------------------------ Save and launch

def test_a_readiness_blocker_stops_save_and_run_before_anything_is_saved(make_window, tmp_path, procs, monkeypatch):
    blocker = readiness.Check("blastdbcmd", readiness.BLOCKER, "blastdbcmd not found on PATH", "needed to extract", "install BLAST+")
    monkeypatch.setattr(readiness, "run_checks", lambda *a, **k: [blocker])
    asked = []
    monkeypatch.setattr(pd, "ask_reminder", lambda parent, r: asked.append(r) or True)
    win, page = _launch_window(make_window, tmp_path)
    messages = []
    page.notify = lambda title, text: messages.append((title, text))
    assert page.save_and_run() is False
    assert messages[0][0] == "Not ready to start" and "blastdbcmd not found on PATH" in messages[0][1] and "install BLAST+" in messages[0][1]
    assert asked == [] and procs.run_calls == [["screen", "-ls"]] and not (tmp_path / "saved").exists()


def test_save_and_run_readiness_runs_off_the_gui_thread_and_a_timeout_is_only_a_warning(make_window, tmp_path, procs, monkeypatch):
    import threading
    import time
    seen = []

    def slow(*a, **k):
        seen.append(threading.current_thread() is threading.main_thread())
        time.sleep(1.0)
        return []

    monkeypatch.setattr(readiness, "run_checks", slow)           # the real readiness_checks seam runs, the probes are the fake
    asked = []
    monkeypatch.setattr(pd, "ask_reminder", lambda parent, r: asked.append(r) or False)
    win, page = _launch_window(make_window, tmp_path)
    page.READINESS_LIMIT_S = 0.2
    messages = []
    page.notify = lambda title, text: messages.append((title, text))
    started = time.monotonic()
    assert page.save_and_run() is False                          # the reminder (answered No) was reached: not a blocker
    assert time.monotonic() - started < 0.9
    assert seen and not any(seen) and messages == [] and len(asked) == 1
    assert "took too long" in asked[0].text() and page.run_button.isEnabled()
    assert page.status_label.text() != "Checking ..."

    def boom(*a, **k):
        raise OSError("stale file handle")

    monkeypatch.setattr(readiness, "run_checks", boom)
    asked.clear()
    assert page.save_and_run() is False and len(asked) == 1 and "stale file handle" in asked[0].text() and messages == []


def test_the_reminder_is_shown_before_saving_with_the_exact_command_and_cancel_starts_nothing(make_window, tmp_path, procs, monkeypatch):
    warn = readiness.Check("disk", readiness.WARN, "Little free disk space", "5 GB free", "free some space")
    monkeypatch.setattr(readiness, "run_checks", lambda *a, **k: [warn])
    asked = []
    monkeypatch.setattr(pd, "ask_reminder", lambda parent, r: asked.append(r) or False)
    win, page = _launch_window(make_window, tmp_path)
    assert page.save_and_run() is False
    assert len(asked) == 1 and procs.run_calls == [["screen", "-ls"]] and not (tmp_path / "saved").exists()
    reminder = asked[0]
    script = str(tmp_path / "saved" / "launch_demo.sh")
    assert reminder.task == "run" and reminder.detached and reminder.command == "bash %s --screen" % script
    assert "screen -r fillet_demo" in reminder.text() and "fillet wizard --monitor" in reminder.text()
    assert "Little free disk space" in reminder.text()


def test_continuing_from_the_reminder_starts_the_run_as_before(make_window, tmp_path, procs, monkeypatch):
    asked = []
    monkeypatch.setattr(pd, "ask_reminder", lambda parent, r: asked.append(r) or True)
    win, page = _launch_window(make_window, tmp_path)
    assert page.save_and_run() is True and len(asked) == 1
    assert procs.run_calls[-1] == ["bash", str(tmp_path / "saved" / "launch_demo.sh"), "--screen"]
    page.console.shutdown()


def test_the_reminder_task_follows_the_workflow(make_window, tmp_path, procs, monkeypatch):
    asked = []
    monkeypatch.setattr(pd, "ask_reminder", lambda parent, r: asked.append(r) or False)
    win = make_window(gold.prepare_databases())
    win.restart()
    win.save_folder = str(tmp_path / "saved")
    assert win.jump_to(KEY_TO_ID["launch"])
    settle()
    page = win.pages[KEY_TO_ID["launch"]]
    page.save_and_run()
    assert asked and asked[0].task == "database" and "a day or more" in asked[0].text()
    page.set_method("foreground")
    asked.clear()
    page.save_and_run()
    assert asked and not asked[0].detached and asked[0].command == "" and "runs inside this window" in asked[0].text()


# ------------------------------------------------------------------------------------------------ Review page

def test_the_review_page_lists_the_readiness_checks_with_fix_hints(make_window, tmp_path, monkeypatch):
    checks = [readiness.Check("blastdbcmd", readiness.BLOCKER, "blastdbcmd not found on PATH", "needed", "install BLAST+"),
              readiness.Check("disk", readiness.WARN, "Little free disk space", "5 GB free"),
              readiness.Check("method", readiness.OK, "screen found", "ok")]
    monkeypatch.setattr(readiness, "run_checks", lambda *a, **k: checks)
    win = make_window(_run_state())
    win.restart()
    assert win.jump_to(KEY_TO_ID["review"])
    settle()
    page = win.pages[KEY_TO_ID["review"]]
    assert "1 blocker and 1 warning" in page.readiness_summary.text()
    texts = [l.text() for l in page.readiness_labels]
    assert len(texts) == 3 and texts[0].startswith("BLOCKER") and "Fix: install BLAST+" in texts[0] and texts[1].startswith("Warning")
    assert texts[2].startswith("OK")


# ------------------------------------------------------------------------------------------------ plausibility launch model

class FakePage:
    def __init__(self):
        self.opened = []

    def open_build_screen(self, build):
        self.opened.append(build)
        return True

    def wizard(self):
        return None


def _spec(tmp_path):
    folder = tmp_path / "sites"
    folder.mkdir()
    return BuildSpec(kind="regional", site_name="lake", argv=(sys.executable, "-c", "print(1)"),
                     log_path=str(folder / "b.log"), state_dir=str(folder / "lake.build_state"), folder=str(folder),
                     table=str(folder / "lake.plausibility.tsv"), registry_id="lake")


def test_in_window_is_the_default_and_a_cancelled_question_builds_nothing(tmp_path, procs, monkeypatch):
    page, spec, status = FakePage(), _spec(tmp_path), []
    assert build_launch.start_build(page, spec, what="lake", status=status.append) is True
    assert page.opened == [spec] and procs.run_calls == []
    monkeypatch.setattr(pd, "ask_launch_model", lambda parent, what="": None)
    assert build_launch.start_build(page, spec) is False and len(page.opened) == 1
    monkeypatch.setattr(pd, "ask_launch_model", lambda parent, what="": pd.LaunchChoice())
    monkeypatch.setattr(pd, "ask_reminder", lambda parent, r: False)
    assert build_launch.start_build(page, spec) is False and len(page.opened) == 1


def test_handing_off_writes_the_script_runs_it_in_screen_and_records_the_launch(tmp_path, procs, monkeypatch):
    seen = []
    monkeypatch.setattr(pd, "ask_launch_model", lambda parent, what="": pd.LaunchChoice("terminal", True))
    monkeypatch.setattr(pd, "ask_reminder", lambda parent, r: seen.append(r) or True)
    page, spec, status = FakePage(), _spec(tmp_path), []
    monkeypatch.setattr(sys, "stdout", io.StringIO())
    assert build_launch.start_build(page, spec, what="lake", status=status.append) is True
    script = plaushandoff.script_path(spec)
    assert page.opened == [] and os.path.isfile(script) and "--offer-reopen" in Path(script).read_text()
    assert procs.run_calls == [["screen", "-ls"], ["bash", script, "--screen"]]
    assert seen[0].task == "plausibility" and seen[0].detached and seen[0].command == "bash %s --screen" % script
    assert "screen -r fillet_plaus_lake" in seen[0].text() and "fillet wizard --monitor" in seen[0].text()
    assert "Handed to the terminal" in status[0] and "fillet wizard --resume" in status[0]
    runs = monitor.list_runs(10)
    assert any(r.get("state_dir") == spec.state_dir and r.get("script") == script for r in runs)


def test_a_screen_session_with_the_same_name_is_refused_and_a_start_failure_is_reported(tmp_path, monkeypatch):
    monkeypatch.setattr(pd, "ask_launch_model", lambda parent, what="": pd.LaunchChoice("terminal", False))
    page, spec, status = FakePage(), _spec(tmp_path), []
    monkeypatch.setattr(runctl, "session_in_use", lambda name, timeout=5.0: True)
    assert build_launch.start_build(page, spec, status=status.append) is False and "already exists" in status[-1]
    monkeypatch.setattr(runctl, "session_in_use", lambda name, timeout=5.0: False)
    monkeypatch.setattr(runctl, "run", lambda argv, **kw: subprocess.CompletedProcess(argv, 3, stdout="", stderr="boom"))
    assert build_launch.start_build(page, spec, status=status.append) is False and "did not start" in status[-1]


def test_the_hand_off_saves_a_restore_point_the_resume_can_read(make_window, tmp_path, procs, monkeypatch):
    monkeypatch.setattr(pd, "ask_launch_model", lambda parent, what="": pd.LaunchChoice("terminal", False))
    monkeypatch.setattr(sys, "stdout", io.StringIO())
    win = make_window(_run_state())
    win.restart()
    page = SimpleNamespace(wizard=lambda: win, open_build_screen=lambda b: True)
    spec = _spec(tmp_path)
    assert build_launch.start_build(page, spec, what="lake") is True
    draft = os.path.join(spec.state_dir, "resume", "wizard")
    assert os.path.isfile(os.path.join(draft, "manifest.json"))
    text = Path(plaushandoff.script_path(spec)).read_text()
    assert "--resume-draft %s" % draft in text and "--resume-page plausibility" in text


# ------------------------------------------------------------------------------------------------ --resume in the window

def _marker_for(tmp_path, profile="", draft="", table="", status="ok"):
    sdir = tmp_path / "marker_state"
    completion.write_marker(str(sdir), kind="plausibility", status=status, name="lake", remember=False, extra={
        "output": table, "build_kind": "regional", "registered": "lake", "resume": {"profile": profile, "draft": draft, "page": "plausibility"}})
    return rs.parse(str(sdir))


def test_resume_restores_the_profile_jumps_to_plausibility_and_selects_the_table_without_running(make_window, tmp_path, procs):
    state = _run_state()
    paths = launch.write_artifacts(state, str(tmp_path / "files"))
    table = tmp_path / "lake.plausibility.tsv"
    table.write_text("taxon\tscore\nA\t1\n")
    win = make_window()
    win.restart()
    target = _marker_for(tmp_path, profile=str(paths[0]), table=str(table))
    assert win.resume_from(target) is True
    settle()
    page = win.pages[KEY_TO_ID["plausibility"]]
    assert win.state.name == "demo" and win.state.options.get("regional-taxa") == str(table)
    assert page.banner.text() == "Your plausibility table was built: %s" % table and not page.banner.isHidden()
    assert win.currentId() == KEY_TO_ID["plausibility"]
    assert procs.run_calls == [] and procs.popen_calls == []
    assert win.pages[KEY_TO_ID["launch"]].console.mode() == "idle"


def test_resume_prefers_the_draft_and_falls_back_to_the_profile(make_window, tmp_path, procs, monkeypatch):
    monkeypatch.setattr(sys, "stdout", io.StringIO())
    monkeypatch.setattr(pd, "ask_launch_model", lambda parent, what="": pd.LaunchChoice("terminal", False))
    first = make_window(_run_state())
    first.restart()
    first.state.name = "from_draft"
    spec = _spec(tmp_path)
    build_launch.start_build(SimpleNamespace(wizard=lambda: first, open_build_screen=lambda b: True), spec)
    draft = os.path.join(spec.state_dir, "resume", "wizard")
    win = make_window()
    win.restart()
    assert win.resume_from(_marker_for(tmp_path, draft=draft, profile="/does/not/exist.toml")) is True
    assert win.state.name == "from_draft"


def test_resume_without_anything_to_restore_says_so_and_changes_nothing(make_window, tmp_path, procs):
    win = make_window()
    win.restart()
    before = win.state
    assert win.resume_from(_marker_for(tmp_path, profile="/nope.toml")) is False
    assert win.state is before and procs.run_calls == []


def test_resume_does_not_select_a_missing_or_empty_table_and_says_so(make_window, tmp_path, procs):
    state = _run_state()
    paths = launch.write_artifacts(state, str(tmp_path / "files"))
    empty = tmp_path / "empty.plausibility.tsv"
    empty.write_text("taxon\tscore\n")
    for table, word in ((tmp_path / "gone.tsv", "missing"), (empty, "empty")):
        win = make_window()
        win.restart()
        assert win.resume_from(_marker_for(tmp_path, profile=str(paths[0]), table=str(table))) is True
        settle()
        page = win.pages[KEY_TO_ID["plausibility"]]
        assert not win.state.options.get("regional-taxa")
        assert word in page.banner.text() and "was not selected" in page.banner.text()
        assert plausmodel.mode_of(win.state) != plausmodel.MODE_REGIONAL


def test_a_failed_build_resumes_with_a_banner_but_selects_no_table(make_window, tmp_path, procs):
    state = _run_state()
    paths = launch.write_artifacts(state, str(tmp_path / "files"))
    win = make_window()
    win.restart()
    assert win.resume_from(_marker_for(tmp_path, profile=str(paths[0]), status="failed", table="/t/none.tsv")) is True
    assert not win.state.options.get("regional-taxa")
    assert "did not finish" in win.pages[KEY_TO_ID["plausibility"]].banner.text()
