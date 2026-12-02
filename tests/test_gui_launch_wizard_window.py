"""Tests of the real launch-wizard QWizard: page order, hook sync, page cache, jumping, Enter, escaping,
background validation (newest wins), Save, the close prompt and the recent list."""
from __future__ import annotations

import os
import sys
import threading
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QSettings, Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QLineEdit, QMessageBox, QWizard  # noqa: E402

import wizard_golden_support as gold  # noqa: E402
from fillet.gui.launch_wizard import window as window_module  # noqa: E402
from fillet.gui.launch_wizard.widgets.scroll_page import WizardPageBase  # noqa: E402
from fillet.gui.launch_wizard.window import (FilletLaunchWizard, KEY_TO_ID, PAGE_ORDER, add_recent,  # noqa: E402
                                              recent_profiles)
from fillet.gui.launch_wizard.workers import ValidationRunner, busy, last_duration, run_count, state_fingerprint  # noqa: E402
from fillet.wizard.issues import issue, make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

ID = KEY_TO_ID


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _no_validation(state, tiers=(), **kwargs):
    return make_report([], tiers)


@pytest.fixture
def make_window(tmp_path):
    made = []

    def build(state=None, pages=None, validate_fn=_no_validation, **kw):
        win = FilletLaunchWizard(state or WizardState(workflow="batch", name="demo"), pages=pages,
                                 validate_fn=validate_fn, **kw)
        win.resize(1280, 800)
        made.append(win)
        return win

    yield build
    for win in made:
        win.close_forced()


def _walk(win):
    """Ids visited by pressing Next until the last page."""
    win.restart()
    seen = [win.currentId()]
    for _ in range(20):
        if win.nextId() == -1:
            break
        win.next()
        seen.append(win.currentId())
    return seen


# ------------------------------------------------------------------------------------------ page order

def test_page_ids_cover_every_design_page():
    assert list(ID) == ["tutorial", "welcome", "mode", "prepare_dbs", "site", "databases", "samples", "map", "fossil", "plausibility",
                        "key-decisions", "advanced", "compute", "review", "launch"]
    assert sorted(PAGE_ORDER) == list(range(15))
    assert ID["tutorial"] == 0 and ID["welcome"] == 1


def test_run_steps_are_databases_then_samples_then_plausibility():
    order = [k for k in ID if k in ("databases", "samples", "plausibility", "mode", "key-decisions")]
    assert order == ["mode", "databases", "samples", "plausibility", "key-decisions"]
    specs = {spec[1]: spec for spec in window_module.PAGE_SPECS}
    assert specs["tutorial"][2] == "Pre-setup"
    assert "Tutorial" not in {spec[2] for spec in window_module.PAGE_SPECS}
    assert "nothing to build" in specs["plausibility"][3]
    assert "three databases" in specs["tutorial"][3]


@pytest.mark.parametrize("workflow,expected", [
    ("batch", ["tutorial", "welcome", "mode", "databases", "samples", "map", "fossil", "plausibility", "key-decisions", "advanced",
               "compute", "review", "launch"]),
    ("metagenome", ["tutorial", "welcome", "mode", "databases", "samples", "fossil", "plausibility", "key-decisions", "advanced",
                    "compute", "review", "launch"]),
    ("classify", ["tutorial", "welcome", "mode", "databases", "samples", "fossil", "plausibility", "key-decisions", "advanced",
                  "compute", "review", "launch"]),
    ("prepare-databases", ["tutorial", "welcome", "mode", "prepare_dbs", "review", "launch"]),
    ("prepare-site", ["tutorial", "welcome", "mode", "site", "review", "launch"]),
])
def test_next_follows_the_workflow(make_window, workflow, expected):
    win = make_window(WizardState(workflow=workflow, name="demo"))
    keys = {v: k for k, v in ID.items()}
    assert [keys[i] for i in _walk(win)] == expected
    assert [keys[i] for i in win.page_order()] == expected


def test_prepare_databases_skips_the_classification_pages_and_hides_them_in_the_stepper(make_window):
    win = make_window(WizardState(workflow="prepare-databases", name="demo"))
    win.restart()
    assert win.stepper.step_ids() == [ID["tutorial"], ID["welcome"], ID["mode"], ID["prepare_dbs"], ID["review"],
                                      ID["launch"]]
    win.state.workflow = "batch"
    win._on_state_changed("mode")
    assert ID["samples"] in win.stepper.step_ids() and ID["prepare_dbs"] not in win.stepper.step_ids()


def test_back_never_shows_on_the_first_page(make_window):
    win = make_window()
    win.show()
    QApplication.processEvents()
    assert not win.button(QWizard.WizardButton.BackButton).isVisible()
    assert win.minimumWidth() <= 960 and win.minimumHeight() <= 640        # fits a 1366x768 laptop


def test_stepper_shows_the_version_line_under_the_logo(make_window):
    import fillet
    from qtpy.QtWidgets import QLabel
    win = make_window()
    label = win.stepper.findChild(QLabel, "stepperVersion")
    assert label is not None and label.text() == "Fillet %s - Launch wizard" % fillet.__version__
    assert win.stepper.version_label is label


def test_splash_carries_the_version_line():
    import fillet
    from fillet.gui.launch_wizard.app import make_splash
    splash = make_splash(environ={})
    if splash is not None:                              # a splash may be disabled/unavailable in some environments
        assert "Fillet %s - Launch wizard" % fillet.__version__ in splash.message()


def test_restored_geometry_fits_a_small_screen(make_window, monkeypatch):
    monkeypatch.setattr(window_module.FilletLaunchWizard, "_available_size", lambda self: (1366, 728))
    win = window_module.FilletLaunchWizard(WizardState(workflow="batch", name="demo"), validate_fn=_no_validation)
    try:
        assert win.width() <= 1366 and win.height() <= 728
    finally:
        win.close_forced()


@pytest.mark.parametrize("size", [(1280, 800), (960, 640)])
def test_stepper_never_squashes_the_steps_and_the_findings_list_scrolls(make_window, size):
    from fillet.wizard.issues import issue
    win = make_window()
    win.resize(*size)
    win.show()
    items = [issue("PROFILE_ERROR", "problem number %d with some longer words to wrap around" % i, page="samples", row=i)
             for i in range(71)]
    vb = win.stepper.validation
    vb.set_report(make_report(items, ()))
    vb.set_list_visible(True)
    QApplication.processEvents()
    assert vb._scroll.verticalScrollBar().maximum() > 0
    assert vb._scroll.viewport().height() >= (250 if size[1] >= 800 else 120)
    for pid in win.stepper.step_ids():
        b = win.stepper.button(pid)
        assert b.height() >= b.sizeHint().height() - 2
    assert vb._scroll.verticalScrollBarPolicy() == Qt.ScrollBarPolicy.ScrollBarAsNeeded
    assert vb._scroll.maximumHeight() > 10000          # no fixed cap any more
    assert win.stepper._steps_scroll.verticalScrollBarPolicy() == Qt.ScrollBarPolicy.ScrollBarAsNeeded


# ---------------------------------------------------------------------------------------- hook sync

class _FakePage(WizardPageBase):
    PAGE_KEY = "mode"
    TITLE = "Fake mode"
    SUBTITLE = "A page that edits state."

    def __init__(self):
        super().__init__()
        self.set_calls = 0
        self.get_calls = 0
        self.edit = QLineEdit()
        self.content_layout().addWidget(self.edit)
        self.register_field("name", self.edit)
        self.seen_name = None

    def set_state(self, state):
        self.set_calls += 1
        self.seen_name = state.name
        self.edit.setText(state.name)

    def get_state(self, state):
        self.get_calls += 1
        state.name = self.edit.text()


def test_hook_sync_set_on_enter_and_get_on_leave_and_back(make_window):
    fake = _FakePage()
    win = make_window(pages={"mode": fake})
    win.restart()
    win.next()
    win.next()
    assert win.currentId() == ID["mode"]
    assert fake.set_calls == 1 and fake.seen_name == "demo"
    fake.edit.setText("edited")
    win.next()                                       # validateCurrentPage -> get_state
    assert win.state.name == "edited" and fake.get_calls == 1
    assert win.currentId() == ID["databases"]
    win.back()
    assert win.currentId() == ID["mode"] and fake.edit.text() == "edited"
    fake.edit.setText("edited again")
    win.back()                                       # cleanupPage -> get_state keeps the edit
    assert win.currentId() == ID["welcome"]
    assert win.state.name == "edited again"
    assert win.state is win.pages[ID["mode"]].wizard().state


def test_page_cache_hits_when_nothing_changed_and_misses_after_a_change(make_window):
    fake = _FakePage()
    win = make_window(pages={"mode": fake})
    win.restart()
    win.next()
    win.next()
    assert fake.set_calls == 1
    win.next()
    win.back()
    assert fake.set_calls == 1                       # unchanged: the page was not refilled
    assert win.cache_hits >= 1
    win.next()
    win.state.name = "changed elsewhere"
    hits = win.cache_hits
    win.back()
    assert fake.set_calls == 2                       # changed since the last sync: refilled
    assert fake.seen_name == "changed elsewhere"
    assert win.cache_hits == hits
    win.next()
    win.invalidate_page_cache()
    win.back()
    assert fake.set_calls == 3


def test_fingerprint_changes_with_state_and_sheet():
    from fillet.wizard.emit import Sheet
    state = WizardState(workflow="batch", name="a")
    base = state_fingerprint(state)
    assert state_fingerprint(state) == base
    state.name = "b"
    assert state_fingerprint(state) != base
    sheet = Sheet(columns=["library_id"], rows=[["x"]], edited=True)
    with_sheet = state_fingerprint(state, sheet)
    sheet.rows[0][0] = "y"
    assert state_fingerprint(state, sheet) != with_sheet


# ------------------------------------------------------------------------------------------- jumping

def test_jump_to_goes_forward_and_backward(make_window):
    win = make_window()
    win.restart()
    assert win.jump_to(ID["review"]) is True and win.currentId() == ID["review"]
    assert win.jump_to(ID["mode"]) is True and win.currentId() == ID["mode"]
    assert win.jump_to(ID["mode"]) is True
    assert win.jump_to(ID["prepare_dbs"]) is False          # not part of the batch workflow
    assert win.jump_to(99) is False
    assert win.currentId() == ID["mode"]


def test_jump_to_after_the_workflow_changed_still_reaches_the_page(make_window):
    win = make_window()
    win.restart()
    win.jump_to(ID["launch"])
    win.state.workflow = "prepare-databases"
    win._refresh_steps()
    assert win.jump_to(ID["prepare_dbs"]) is True
    assert win.currentId() == ID["prepare_dbs"]


def test_stepper_click_jumps_and_marks_the_page_visited(make_window):
    win = make_window()
    win.restart()
    win.stepper.button(ID["samples"]).click()
    assert win.currentId() == ID["samples"]
    assert win.stepper.state_of(ID["databases"]) == "ok"
    assert win.stepper.state_of(ID["compute"]) == "unvisited"
    assert win.stepper.button(ID["samples"]).property("current") is True


def test_keyboard_shortcuts_are_registered_and_navigate(make_window):
    win = make_window()
    keys = win.shortcut_keys()
    for needed in ("Ctrl+PgDown", "Ctrl+PgUp", "Ctrl+S", "F1", "Alt+1", "Alt+9"):
        assert needed in keys
    assert len(set(keys)) == len(keys)
    win.restart()
    assert win.currentId() == ID["tutorial"]
    win.go_next_step()
    win.go_next_step()
    assert win.currentId() == ID["mode"]
    win.go_previous_step()
    assert win.currentId() == ID["welcome"]
    assert win.jump_to_step_number(4) is True and win.currentId() == ID["databases"]
    assert win.jump_to_step_number(5) is True and win.currentId() == ID["samples"]
    assert win.jump_to_step_number(6) is True and win.currentId() == ID["map"]
    assert win.jump_to_step_number(7) is True and win.currentId() == ID["fossil"]
    assert win.jump_to_step_number(8) is True and win.currentId() == ID["plausibility"]
    assert win.jump_to_step_number(99) is False


# ------------------------------------------------------------------------------------ Enter / escaping

def test_enter_in_a_line_edit_does_not_advance(make_window):
    fake = _FakePage()
    win = make_window(pages={"mode": fake})
    win.show()
    win.restart()
    win.next()
    win.next()
    assert win.currentId() == ID["mode"]
    for role in (QWizard.WizardButton.NextButton, QWizard.WizardButton.BackButton, QWizard.WizardButton.CancelButton):
        assert not win.button(role).isDefault() and not win.button(role).autoDefault()
    fake.edit.setFocus()
    QTest.keyClick(fake.edit, Qt.Key.Key_Return)
    QTest.keyClick(fake.edit, Qt.Key.Key_Enter)
    QApplication.processEvents()
    assert win.currentId() == ID["mode"]
    win.next()
    win.next()
    QApplication.processEvents()
    for role in (QWizard.WizardButton.NextButton, QWizard.WizardButton.BackButton):
        assert not win.button(role).isDefault()
    assert win.currentId() == ID["samples"]


def test_ampersands_are_escaped_in_buttons_menus_and_stepper(make_window):
    QSettings("TackleBox", "Fillet").remove(window_module.RECENT_KEY)
    add_recent("/tmp/a&b/run.fillet_run.toml")
    win = make_window()
    win._fill_recent_menu()
    texts = [a.text() for a in win._recent_menu.actions() if a.text()]
    assert texts == ["/tmp/a&&b/run.fillet_run.toml", "Recover a draft...", "Draft history..."]
    assert "Save && launch" in win.stepper.button(ID["launch"]).text() or "Save and launch" in win.stepper.button(
        ID["launch"]).text()
    for action in win._help_menu.actions():
        assert "&" not in action.text().replace("&&", "")
    assert win.windowTitle().startswith("Fillet - New analysis: demo")


def test_window_title_follows_name_and_saved_state(make_window, tmp_path):
    win = make_window(WizardState(workflow="batch", name="A&B"))
    assert win.windowTitle() == "Fillet - New analysis: A&B (unsaved)"
    win.state.profile_path = str(tmp_path / "x.toml")
    win._clear_dirty()
    assert win.windowTitle() == "Fillet - Run: A&B"


# --------------------------------------------------------------------------------- async validation

class _Rep:
    """Minimal stand-in for a Report."""

    def __init__(self, tag):
        self.tag = tag
        self.issues = []

    def counts(self):
        return {"error": 0, "warning": 0, "info": 0}


def _runner(parent, fn, state):
    return ValidationRunner(parent, lambda: (state, {}), fn, debounce_ms=20)


def test_newest_validation_wins_over_a_slower_older_one(make_window):
    win = make_window()
    state = WizardState(workflow="batch", name="first")
    calls = []

    def slow_then_fast(st, tiers=(), **kw):
        calls.append(st.name)
        if st.name == "first":
            time.sleep(0.4)
        return _Rep(st.name)

    runner = _runner(win, slow_then_fast, state)
    results = []
    runner.finished.connect(results.append)
    runner.run_now()
    state.name = "second"
    runner.run_now()
    assert runner.wait_idle(10)
    assert calls == ["first", "second"]
    assert [r.tag for r in results] == ["second"]
    assert runner.dropped == 1
    assert runner.last_report.tag == "second"


def test_validation_is_debounced_and_memoised(make_window):
    win = make_window()
    state = WizardState(workflow="batch", name="m")
    calls = []

    def fn(st, tiers=(), **kw):
        calls.append(st.name)
        return _Rep(st.name)

    runner = _runner(win, fn, state)
    results = []
    runner.finished.connect(results.append)
    for _ in range(5):
        runner.request()                              # a burst becomes one run
    assert runner.wait_idle(10)
    assert calls == ["m"] and len(results) == 1
    runner.run_now()                                  # unchanged state: answered from the memo
    assert runner.memo_hits == 1 and calls == ["m"] and len(results) == 2
    state.name = "n"
    runner.run_now()
    assert runner.wait_idle(10)
    assert calls == ["m", "n"]


def test_memo_notices_a_changed_input_file(make_window, tmp_path):
    win = make_window()
    sheet = tmp_path / "sheet.tsv"
    sheet.write_text("library_id\nA\n")
    state = WizardState(workflow="batch", name="f")
    state.options["metadata"] = str(sheet)
    calls = []

    def fn(st, tiers=(), **kw):
        calls.append(1)
        return _Rep("x")

    runner = _runner(win, fn, state)
    runner.run_now()
    assert runner.wait_idle(10)
    sheet.write_text("library_id\nA\nB\n")
    runner.run_now()
    assert runner.wait_idle(10)
    assert len(calls) == 2


def test_validator_exception_is_reported_not_swallowed(make_window):
    win = make_window()

    def boom(st, tiers=(), **kw):
        raise RuntimeError("kaput")

    runner = _runner(win, boom, WizardState())
    failures, reports = [], []
    runner.failed.connect(failures.append)
    runner.finished.connect(reports.append)
    runner.run_now()
    assert runner.wait_idle(10)
    assert reports == [] and len(failures) == 1 and "kaput" in failures[0]


def test_results_after_close_are_dropped(make_window):
    win = make_window()
    gate = threading.Event()

    def waits(st, tiers=(), **kw):
        gate.wait(5)
        return _Rep("late")

    runner = _runner(win, waits, WizardState())
    results = []
    runner.finished.connect(results.append)
    runner.run_now()
    runner.shutdown()
    gate.set()
    deadline = time.monotonic() + 5
    while runner._inflight and time.monotonic() < deadline:
        QApplication.processEvents()
        time.sleep(0.01)
    assert results == [] and runner.dropped == 1


def test_window_shows_validation_results_and_failures(make_window):
    def validator(state, tiers=(), **kw):
        return make_report([
            issue("INPUT_REQUIRED", "Give a sheet.", page="samples", field="metadata"),
            issue("SHEET_NO_CONTROLS", "No controls.", page="samples"),
            issue("DB_KRAKEN_MISSING", "No Kraken.", page="databases", field="kraken-db"),
        ], tiers)

    win = make_window(validate_fn=validator)
    win.restart()
    win.jump_to(ID["samples"])
    win.runner.run_now()
    assert win.runner.wait_idle(10)
    assert win.stepper.validation.summary() == "✕ 2 errors  ! 1 warning"
    assert win.stepper.state_of(ID["samples"]) == "error"
    assert win.stepper.state_of(ID["databases"]) == "error"
    assert win.stepper.state_of(ID["mode"]) == "ok"
    assert win.stepper.state_of(ID["advanced"]) == "unvisited"
    # click-to-jump from the validation list, with the field focused
    win.jump_to(ID["welcome"])
    win.stepper.validation.activate(0)
    assert win.currentId() == ID["samples"]


def test_click_to_jump_focuses_the_field(make_window):
    class _SamplesPage(WizardPageBase):
        PAGE_KEY = "samples"
        TITLE = "Samples"
        SUBTITLE = "s"

        def __init__(self):
            super().__init__()
            self.edit = QLineEdit()
            self.content_layout().addWidget(self.edit)
            self.register_field("metadata", self.edit)
            self.focused = []

        def focus_field(self, field_id):
            self.focused.append(field_id)
            return super().focus_field(field_id)

    page = _SamplesPage()
    win = make_window(pages={"samples": page}, validate_fn=lambda s, tiers=(), **k: make_report(
        [issue("INPUT_REQUIRED", "Give a sheet.", page="samples", field="metadata")], tiers))
    win.restart()
    win.runner.run_now()
    assert win.runner.wait_idle(10)
    win.stepper.validation.activate(0)
    assert win.currentId() == ID["samples"] and page.focused == ["metadata"]


def test_worker_crash_shows_unavailable_never_valid(make_window):
    def boom(st, tiers=(), **kw):
        raise RuntimeError("worker died")

    win = make_window(validate_fn=boom)
    win.restart()
    win.runner.run_now()
    assert win.runner.wait_idle(10)
    summary = win.stepper.validation.summary()
    assert "unavailable" in summary and "no problems" not in summary
    assert win.stepper.state_of(ID["welcome"]) == "ok" or win.report is None


def test_page_state_change_marks_dirty_and_requests_validation(make_window):
    fake = _FakePage()
    win = make_window(pages={"mode": fake})
    assert not win.is_dirty()
    fake.emit_changed("mode")
    assert win.is_dirty() and "(unsaved)" in win.windowTitle()
    assert win.runner._timer.isActive()


def test_busy_overlay_calibrates_and_restores_cursor(make_window):
    win = make_window()
    before = run_count("t_busy")
    with busy("slow thing", win, key="t_busy"):
        time.sleep(0.01)
    assert run_count("t_busy") == before + 1 and last_duration("t_busy") >= 0.01
    assert QApplication.overrideCursor() is None
    with pytest.raises(ValueError):
        with busy("boom", win, key="t_busy2", heavy=True):
            overlay = win._loading_overlay
            assert not overlay.isHidden()
            raise ValueError("x")
    assert win._loading_overlay.isHidden() and QApplication.overrideCursor() is None
    assert sys.getswitchinterval() <= 0.001


# ---------------------------------------------------------------------------------- save, close, recent

def test_save_writes_the_expected_files_into_the_chosen_folder(make_window, tmp_path, monkeypatch):
    state = gold.batch_minimal()
    win = make_window(state)
    target = tmp_path / "files"
    monkeypatch.setattr(window_module.QFileDialog, "getExistingDirectory", staticmethod(lambda *a, **k: str(target)))
    win.restart()
    win.state.description = "edited before saving"
    win._mark_dirty()
    paths = win.save()
    names = sorted(os.path.basename(p) for p in paths)
    assert names == sorted(["minimal.fillet_run.toml", "launch_minimal.sh", "minimal.README.md", "minimal.fillet_run.manifest.json"])
    for p in paths:
        assert os.path.isfile(p) and p.startswith(str(target))
    assert not win.is_dirty()
    assert win.state.profile_path == str(target / "minimal.fillet_run.toml")
    assert recent_profiles()[0] == str(target / "minimal.fillet_run.toml")
    assert "(unsaved)" not in win.windowTitle()


def test_save_cancelled_writes_nothing(make_window, tmp_path, monkeypatch):
    win = make_window(gold.batch_minimal())
    monkeypatch.setattr(window_module.QFileDialog, "getExistingDirectory", staticmethod(lambda *a, **k: ""))
    assert win.save() is None
    assert win.is_dirty() is False
    assert list(tmp_path.iterdir()) == []


def test_save_into_the_output_folder_is_refused_with_a_message(make_window, tmp_path, monkeypatch):
    state = gold.batch_minimal()
    state.options["outdir"] = str(tmp_path / "out")
    win = make_window(state)
    shown = []
    monkeypatch.setattr(window_module.QMessageBox, "critical", staticmethod(lambda *a, **k: shown.append(a[2])))
    assert win.save_to(str(tmp_path / "out" / "inner")) is None
    assert shown and "output folder" in shown[0]


def test_save_button_is_not_finish_and_is_wired(make_window, tmp_path, monkeypatch):
    win = make_window(gold.batch_minimal())
    save_button = win.button(QWizard.WizardButton.CustomButton3)
    assert save_button.text() == "Save"
    assert save_button is not win.button(QWizard.WizardButton.FinishButton)
    folder = tmp_path / "viabutton"
    monkeypatch.setattr(window_module.QFileDialog, "getExistingDirectory", staticmethod(lambda *a, **k: str(folder)))
    win.restart()
    save_button.click()
    assert (folder / "minimal.fillet_run.toml").is_file()


def _answer(monkeypatch, button_name):
    asked = []

    def fake(parent, title, text, buttons, default):
        asked.append(title)
        return getattr(QMessageBox.StandardButton, button_name)

    monkeypatch.setattr(window_module.QMessageBox, "question", staticmethod(fake))
    return asked


def test_close_when_clean_does_not_ask(make_window, monkeypatch):
    asked = _answer(monkeypatch, "Cancel")
    win = make_window()
    win.show()
    win.reject()
    assert asked == [] and not win.isVisible()


def test_close_when_dirty_asks_and_cancel_keeps_the_window(make_window, monkeypatch):
    asked = _answer(monkeypatch, "Cancel")
    win = make_window()
    win.show()
    win._mark_dirty()
    win.reject()
    assert asked == ["Save changes?"] and win.isVisible()


def test_close_when_dirty_discard_closes(make_window, monkeypatch):
    asked = _answer(monkeypatch, "Discard")
    win = make_window()
    win.show()
    win._mark_dirty()
    win.reject()
    assert asked and not win.isVisible()


def test_close_when_dirty_save_writes_then_closes(make_window, monkeypatch, tmp_path):
    asked = _answer(monkeypatch, "Save")
    win = make_window(gold.batch_minimal())
    win.show()
    monkeypatch.setattr(window_module.QFileDialog, "getExistingDirectory", staticmethod(lambda *a, **k: str(tmp_path)))
    win._mark_dirty()
    win.reject()
    assert asked and not win.isVisible()
    assert (tmp_path / "minimal.fillet_run.toml").is_file()


def test_window_close_event_also_prompts(make_window, monkeypatch):
    asked = _answer(monkeypatch, "Cancel")
    win = make_window()
    win.show()
    win._mark_dirty()
    win.close()
    assert asked and win.isVisible()


def test_recent_list_is_capped_deduplicated_and_updated_on_open(make_window, tmp_path):
    QSettings("TackleBox", "Fillet").remove(window_module.RECENT_KEY)
    for i in range(12):
        add_recent(str(tmp_path / ("p%d.toml" % i)))
    items = recent_profiles()
    assert len(items) == 10 and items[0].endswith("p11.toml") and not any(p.endswith("p0.toml") for p in items)
    add_recent(str(tmp_path / "p5.toml"))
    items = recent_profiles()
    assert items[0].endswith("p5.toml") and len([p for p in items if p.endswith("p5.toml")]) == 1
    # opening a profile also updates the list
    gold_state = gold.batch_minimal()
    from fillet.wizard.launch import write_artifacts
    written = write_artifacts(gold_state, str(tmp_path / "saved"), now=gold.FIXED_NOW)
    win = make_window()
    assert win.open_profile(str(written[0])) is True
    assert recent_profiles()[0] == str(written[0])
    assert win.state.name == "minimal" and not win.is_dirty() and win.currentId() == ID["welcome"]


def test_open_profile_with_a_bad_file_tells_the_user(make_window, tmp_path, monkeypatch):
    bad = tmp_path / "bad.toml"
    bad.write_text("this is [not toml")
    win = make_window()
    shown = []
    monkeypatch.setattr(window_module.QMessageBox, "critical", staticmethod(lambda *a, **k: shown.append(a[1])))
    assert win.open_profile(str(bad)) is False
    assert shown == ["Cannot open profile"] and win.state.name == "demo"


def test_constructor_opens_a_profile_argument(make_window, tmp_path):
    from fillet.wizard.launch import write_artifacts
    written = write_artifacts(gold.batch_minimal(), str(tmp_path / "saved"), now=gold.FIXED_NOW)
    win = FilletLaunchWizard(profile_path=str(written[0]), validate_fn=_no_validation)
    try:
        assert win.state.name == "minimal" and win.state.profile_path == str(written[0])
    finally:
        win.close_forced()


def test_geometry_is_saved_on_close(make_window):
    QSettings("TackleBox", "Fillet").remove(window_module.SETTINGS_GROUP + "/geometry")
    win = make_window()
    win.show()
    win.close_forced()
    assert QSettings("TackleBox", "Fillet").value(window_module.SETTINGS_GROUP + "/geometry") is not None


def test_help_menu_entries_and_f1_and_diagnostics(make_window):
    win = make_window()
    win.restart()
    labels = [a.text() for a in win._help_menu.actions() if a.text()]
    assert labels == ["Manual overview", "Glossary", "Keyboard shortcuts", "Full screen (F11)", "Copy diagnostics", "Open log folder"]
    win.show_shortcuts()
    assert "Ctrl+PgDown" in win.current_page().help_panel.plain_text()
    win.show_help_for_focus()
    assert win.current_page().help_panel.current == "topic:presetup"      # the Tutorial page is the first page
    win.copy_diagnostics()
    text = QApplication.clipboard().text()
    assert "Fillet" in text and "workflow: batch" in text
    assert os.path.expanduser("~") not in text or "~" in text


def test_fillet_wizard_main_is_exposed():
    import fillet.gui.launch_wizard as pkg
    assert callable(pkg.main)
