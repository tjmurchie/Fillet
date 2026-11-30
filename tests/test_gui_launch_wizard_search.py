"""The wizard's settings search box (sidebar field, Ctrl+K, jump to the setting). Offscreen."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.window import KEY_TO_ID as ID, FilletLaunchWizard  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture
def win():
    w = FilletLaunchWizard(WizardState(workflow="batch", name="search"),
                           validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
    w.resize(1280, 800)
    w.restart()
    yield w
    w.close_forced()


def _type(win, text):
    win.stepper.search_edit.setText(text)
    win.stepper._search_timer.stop()
    win._on_search_changed(text)


def test_ctrl_k_is_registered_once_and_focuses_the_box(win):
    keys = win.shortcut_keys()
    assert keys.count("Ctrl+K") == 1 and len(set(keys)) == len(keys)
    win.show()
    win.focus_search()
    assert win.stepper.search_edit.placeholderText().endswith("(Ctrl+K)")
    assert win.stepper.search_edit.toolTip() and win.stepper.search_results.toolTip()


def test_typing_lists_ranked_results_and_empty_hides_them(win):
    _type(win, "--min-length")
    assert win.stepper.hit_count() >= 1 and win.stepper.search_results.isVisibleTo(win.stepper)
    assert win.stepper.search_results.item(0).data(0x0100)[1] == "min-length"
    _type(win, "")
    assert not win.stepper.search_results.isVisibleTo(win.stepper)
    _type(win, "xyzzyplugh")
    assert win.stepper.hit_count() == 0 and "No setting matches" in win.stepper.search_results.item(0).text()
    assert win.stepper.activate_hit(0) is False


def test_choosing_an_advanced_setting_opens_the_page_and_reveals_the_row(win):
    page = win.pages[ID["advanced"]]
    win.jump_to(ID["advanced"])
    page.set_level("common")
    page.filter_edit.setText("zzzzzz")
    # an Expert-level setting hidden by the level and by the filter text
    from fillet.wizard.catalogue import load_catalogue
    expert = [r for r in load_catalogue().records if r.page == "advanced" and r.level == "expert" and r.cli
              and r.applies_to("batch") and r.group != "experimental"][0]
    win.jump_to(ID["samples"])
    _type(win, expert.cli["flags"][0])
    assert win.stepper.activate_hit(0)
    assert win.currentId() == ID["advanced"]
    assert page.filter_edit.text() == "" and page.shown_level() == "expert"
    assert expert.id in page._row_map                      # the lazy section was opened and the row built
    section = [s for s in page.sections().values() if any(r.id == expert.id for r in s.records)][0]
    assert section.is_expanded()


def test_choosing_a_setting_of_another_page_jumps_there(win):
    win.jump_to(ID["advanced"])
    _type(win, "--kraken-db")
    assert win.stepper.activate_hit(0)
    assert win.currentId() == ID["databases"]
    assert win.stepper.search_edit.text() == "" and not win.stepper.search_results.isVisibleTo(win.stepper)


def test_results_only_include_pages_the_workflow_shows(win):
    hits = win.search_settings("bounding box")
    assert all(h.page != "site" for h in hits)
    assert win.go_to_setting("site", "site.bbox") is False


def test_escape_and_arrow_keys(win):
    from qtpy.QtCore import QEvent, Qt
    from qtpy.QtGui import QKeyEvent
    _type(win, "kraken")
    before = win.stepper.search_results.currentRow()
    QApplication.sendEvent(win.stepper.search_edit, QKeyEvent(QEvent.Type.KeyPress, Qt.Key.Key_Down, Qt.KeyboardModifier.NoModifier))
    assert win.stepper.search_results.currentRow() == before + 1
    QApplication.sendEvent(win.stepper.search_edit, QKeyEvent(QEvent.Type.KeyPress, Qt.Key.Key_Escape, Qt.KeyboardModifier.NoModifier))
    assert win.stepper.search_edit.text() == "" and not win.stepper.search_results.isVisibleTo(win.stepper)
