"""Wizard lag fixes (phase A): a step-list jump costs only the target page; polish_content uses a dirty flag; the help
toggle is styled by the wizard style sheet; the launch page lists its files without rendering them."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QLabel  # noqa: E402

from fillet.gui.launch_wizard import style  # noqa: E402
from fillet.gui.launch_wizard.window import KEY_TO_ID, FilletLaunchWizard  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def settle(ms: int = 100):
    QTest.qWait(ms)
    assert wait_for_tasks(10)
    QTest.qWait(10)


@pytest.fixture
def win():
    window = FilletLaunchWizard(WizardState(workflow="batch", name="demo"),
                                validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
    window.show()
    settle()
    yield window
    window.close_forced()


def _count_calls(win, method):
    counts = {}
    for pid, page in win.pages.items():
        original = getattr(page, method)

        def wrapper(*a, _pid=pid, _original=original, **k):
            counts[_pid] = counts.get(_pid, 0) + 1
            return _original(*a, **k)

        setattr(page, method, wrapper)
    return counts


def test_a_long_jump_fills_and_polishes_only_the_target_page(win):
    assert win.jump_to(KEY_TO_ID["welcome"])
    settle()
    win.invalidate_page_cache()                              # every page is out of date: the worst case for a walk
    set_state_counts = _count_calls(win, "set_state")
    polish_counts = _count_calls(win, "polish_content")
    target = KEY_TO_ID["launch"]
    assert win.jump_to(target)
    assert win.currentId() == target
    assert set_state_counts == {target: 1}, set_state_counts
    assert polish_counts == {target: 1}, polish_counts
    assert win._jump_target is None and win.updatesEnabled()


def test_a_passed_page_is_filled_when_it_becomes_current_and_edits_are_kept(win):
    assert win.jump_to(KEY_TO_ID["welcome"])
    settle()
    win.state.name = "renamed_by_test"
    win.invalidate_page_cache()
    assert win.jump_to(KEY_TO_ID["launch"])
    assert win._stale_pages                                  # the pages passed on the way are waiting to be filled
    # going back one step at a time reaches the passed pages: they sync then (no longer stale) and the state survives
    for _ in range(3):
        win.back()
        settle(30)
        assert win.currentId() not in win._stale_pages
    assert win.state.name == "renamed_by_test"
    assert win.jump_to(KEY_TO_ID["launch"])
    assert win.state.name == "renamed_by_test"


def test_a_stale_page_never_writes_its_blank_widgets_back_into_the_state(win):
    assert win.jump_to(KEY_TO_ID["welcome"])
    settle()
    win.state.name = "kept_name"
    win.invalidate_page_cache()
    assert win.jump_to(KEY_TO_ID["review"])                   # walks past Mode, Databases, Samples ... without filling them
    assert win.state.name == "kept_name"


def test_skipping_pages_does_not_run_their_show_side_work(win, monkeypatch):
    shown = []
    real = type(win.pages[KEY_TO_ID["plausibility"]]).showEvent

    def spy(self, event):
        shown.append(self.PAGE_KEY)
        return real(self, event)

    monkeypatch.setattr(type(win.pages[KEY_TO_ID["plausibility"]]), "showEvent", spy)
    polishes = _count_calls(win, "polish_content")
    assert win.jump_to(KEY_TO_ID["welcome"])
    settle()
    polishes.clear()
    assert win.jump_to(KEY_TO_ID["launch"])
    assert KEY_TO_ID["plausibility"] not in polishes
    # the plausibility page polishes when it is really shown
    assert win.jump_to(KEY_TO_ID["plausibility"])
    settle()
    assert polishes.get(KEY_TO_ID["plausibility"], 0) >= 1


# ------------------------------------------------------------------------------------------ polish dirty flag

def _page():
    from fillet.gui.launch_wizard.widgets.scroll_page import PlaceholderPage
    page = PlaceholderPage("demo", "Demo", "sub")
    page.resize(900, 600)
    page.show()
    QApplication.processEvents()
    return page


def test_polish_content_skips_without_walking_the_widget_tree(monkeypatch):
    page = _page()
    page.polish_content()
    walks = []
    real = type(page._content).findChildren

    def spy(self, *a, **k):
        walks.append(1)
        return real(self, *a, **k)

    monkeypatch.setattr(type(page._content), "findChildren", spy)
    assert page.polish_content() is False and walks == []
    page.close()


def test_polish_content_runs_after_a_widget_is_added_to_the_content_or_footer():
    page = _page()
    page.polish_content()
    assert page.polish_content() is False
    page.content_layout().addWidget(QLabel("a new label that is long enough to wrap"))
    assert page.polish_content() is True and page.polish_content() is False
    page.footer_layout().addWidget(QLabel("a footer label that is long enough to wrap"))
    assert page.polish_content() is True and page.polish_content() is False
    page.mark_polish_dirty()
    assert page.polish_content() is True
    page.register_field("x", QLabel("field"))
    assert page.polish_content() is True
    page.close()


# ------------------------------------------------------------------------------------------ small per-show costs

def test_help_toggle_style_comes_from_the_wizard_style_sheet_not_a_per_widget_sheet(win):
    page = win.pages[KEY_TO_ID["mode"]]
    assert page._toggle.styleSheet() == ""
    qss = style.build_qss()
    assert "QToolButton#helpToggle" in qss and 'QToolButton#helpToggle[overlay="true"]' in qss


def test_help_settings_are_read_from_qsettings_once_per_window(win, monkeypatch):
    page = win.pages[KEY_TO_ID["mode"]]
    page._load_help_settings()                                # fills the window's copy
    reads = []
    monkeypatch.setattr(type(page), "_settings", lambda self: reads.append(1) or pytest.fail("QSettings read again"))
    for pid in (KEY_TO_ID["databases"], KEY_TO_ID["samples"], KEY_TO_ID["mode"]):
        win.pages[pid]._load_help_settings()
    assert reads == []
    assert set(win.help_settings_cache) >= {"collapsed", "width"}


def test_toggling_help_updates_the_window_copy_and_other_pages(win):
    mode, dbs = win.pages[KEY_TO_ID["mode"]], win.pages[KEY_TO_ID["databases"]]
    was = mode.help_collapsed()
    mode.set_help_collapsed(not was)
    dbs._load_help_settings()
    assert dbs.help_collapsed() is (not was)
    mode.set_help_collapsed(was)


def test_launch_page_lists_files_without_rendering_them(win, tmp_path, monkeypatch):
    from fillet.wizard import launch
    page = win.pages[KEY_TO_ID["launch"]]
    assert win.jump_to(KEY_TO_ID["launch"])
    settle()
    page.folder.set_path(str(tmp_path / "saved"))
    names = page.expected_files()
    assert names and names[-1].endswith(".fillet_run.manifest.json") and "launch_demo.sh" in names
    calls = []
    monkeypatch.setattr(launch, "render_artifacts", lambda *a, **k: calls.append(1) or {})
    page._refresh()
    assert calls == []
