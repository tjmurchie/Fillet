"""The Tutorial page: it is the first page, Next goes to Welcome, the skip box is remembered, the set-up buttons wait for
the set-up flows."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QSettings  # noqa: E402
from qtpy.QtWidgets import QApplication, QWizard  # noqa: E402

from fillet.gui.launch_wizard import window as window_module  # noqa: E402
from fillet.gui.launch_wizard.page_tutorial import SETUP_UNAVAILABLE_TIP, TutorialPage  # noqa: E402
from fillet.gui.launch_wizard.window import FilletLaunchWizard, KEY_TO_ID  # noqa: E402
from fillet.wizard import helpcore  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _no_validation(state, tiers=(), **kwargs):
    return make_report([], tiers)


@pytest.fixture
def make_window():
    made = []

    def build():
        win = FilletLaunchWizard(WizardState(workflow="batch", name="demo"), validate_fn=_no_validation)
        win.resize(1280, 800)
        made.append(win)
        return win

    yield build
    for win in made:
        win.close_forced()


def _tutorial(win) -> TutorialPage:
    return win.pages[KEY_TO_ID["tutorial"]]


def test_the_tutorial_is_the_first_page_and_welcome_the_second(make_window):
    win = make_window()
    win.show()
    QApplication.processEvents()
    assert KEY_TO_ID["tutorial"] == 0 and KEY_TO_ID["welcome"] == 1
    assert win.currentId() == KEY_TO_ID["tutorial"]
    assert isinstance(_tutorial(win), TutorialPage)
    assert win.stepper.step_ids()[:2] == [KEY_TO_ID["tutorial"], KEY_TO_ID["welcome"]]
    assert not win.button(QWizard.WizardButton.BackButton).isVisible()


def test_next_goes_to_welcome_and_back_returns(make_window):
    win = make_window()
    win.show()
    win.next()
    assert win.currentId() == KEY_TO_ID["welcome"]
    win.back()
    assert win.currentId() == KEY_TO_ID["tutorial"]


def test_alt_one_is_the_tutorial_and_alt_two_welcome(make_window):
    win = make_window()
    win.show()
    assert win.jump_to_step_number(2) and win.currentId() == KEY_TO_ID["welcome"]
    assert win.jump_to_step_number(1) and win.currentId() == KEY_TO_ID["tutorial"]


def test_the_page_shows_the_tutorial_text(make_window):
    page = _tutorial(make_window())
    assert page.text.text() == helpcore.page_markdown("tutorial")
    assert "Fillet needs three databases" in page.text.text() and "## 2. The plausibility table" in page.text.text()
    assert page.TITLE == "Pre-setup" and "Tutorial" not in page.TITLE + page.SUBTITLE
    assert page.skip_box.accessibleName() == "Do not show Pre-setup first next time"


def test_the_skip_box_is_stored_and_the_next_window_starts_on_welcome(make_window):
    win = make_window()
    page = _tutorial(win)
    assert page.skip_box.isChecked() is False and window_module.skip_tutorial() is False
    page.skip_box.setChecked(True)
    assert QSettings("TackleBox", "Fillet").value("launchWizard/skipTutorial") in (True, "true")
    assert window_module.skip_tutorial() is True

    second = make_window()
    second.show()
    QApplication.processEvents()
    assert second.currentId() == KEY_TO_ID["welcome"]
    assert _tutorial(second).skip_box.isChecked() is True
    # the tutorial stays reachable from the step list and from the Welcome page
    second.stepper.button(KEY_TO_ID["tutorial"]).click()
    assert second.currentId() == KEY_TO_ID["tutorial"]
    second.next()
    welcome = second.pages[KEY_TO_ID["welcome"]]
    welcome.tutorial_button.click()
    assert second.currentId() == KEY_TO_ID["tutorial"]

    page.skip_box.setChecked(False)
    third = make_window()
    third.show()
    assert third.currentId() == KEY_TO_ID["tutorial"]


def test_opening_a_profile_starts_on_welcome(make_window):
    win = make_window()
    win.show()
    win.set_wizard_state(WizardState(workflow="batch", name="other"))
    assert win.currentId() == KEY_TO_ID["welcome"]


def test_set_up_buttons_follow_the_flows_the_window_offers(make_window):
    win = make_window()
    page = _tutorial(win)
    assert page.setup_databases_button.isEnabled() is ("prepare-databases" in win.SETUP_FLOWS)
    assert page.setup_site_button.isEnabled() is ("prepare-site" in win.SETUP_FLOWS)
    page.set_setup_flows_available(False, False)
    for button in (page.setup_databases_button, page.setup_site_button):
        assert button.isEnabled() is False and button.toolTip() == SETUP_UNAVAILABLE_TIP
    assert page.setup_databases_button.text() == "Set up databases..."
    assert page.setup_site_button.text() == "Set up a site..."
    seen = []
    page.setupDatabasesRequested.disconnect()
    page.setupSiteRequested.disconnect()
    page.setupDatabasesRequested.connect(lambda: seen.append("db"))
    page.setupSiteRequested.connect(lambda: seen.append("site"))
    page.set_setup_flows_available(databases=True, site=False)
    assert page.setup_databases_button.isEnabled() and not page.setup_site_button.isEnabled()
    page.setup_databases_button.click()
    page.set_setup_flows_available(True, True)
    page.setup_site_button.click()
    assert seen == ["db", "site"]


def test_the_tutorial_help_panel_offers_the_databases_manual_section(make_window):
    page = _tutorial(make_window())
    assert page.help_topic() == "presetup"
    page.help_panel.show_topic(page.help_topic())
    assert "Set up databases" in page.help_panel.plain_text()          # its own help, not the Databases page text
    assert "choose the reference data" not in page.help_panel.plain_text()
    page.help_panel.show_topic("tutorial")
    assert page.help_panel.excerpt_topic() == "databases"
