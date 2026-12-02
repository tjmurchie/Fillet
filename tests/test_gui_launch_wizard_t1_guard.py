"""The T1 guard toggle on the launch wizard's Advanced page: visible at the default level, default on, a '?' help button,
unchecking it records the override and the run config carries it."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QSettings  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.page_advanced import AdvancedPage  # noqa: E402
from fillet.gui.launch_wizard.widgets.section import SETTINGS_PREFIX  # noqa: E402
from fillet.wizard.emit import build_config_toml  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

RID = "config.authenticity.c6_t1_guard"


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _clean_sections():
    def wipe():
        s = QSettings("TackleBox", "Fillet")
        s.remove(SETTINGS_PREFIX.rstrip("/"))
        s.sync()
    wipe()
    yield
    wipe()


def _row():
    page = AdvancedPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    section = page.sections()["authenticity"]
    section.set_expanded(True)
    return page, state, section.row_for(RID)


def test_the_toggle_is_a_visible_checked_checkbox_with_help_at_the_default_level():
    page, state, row = _row()
    assert row is not None and not row.isHidden() and page.shown_level() == "common"
    assert row.record.label == "Tier 1 guard"
    assert row.editor().isChecked() is True
    assert row.help_button is not None
    assert "caps" in row.record.summary.lower() and "tier 2" in row.record.summary.lower()


def test_unchecking_the_toggle_records_the_override_and_the_run_config():
    page, state, row = _row()
    row.editor().setChecked(False)
    assert state.get_config("authenticity", "c6_t1_guard") is False
    assert "c6_t1_guard = false" in build_config_toml(state)
    row.reset_button.click()
    assert state.get_config("authenticity", "c6_t1_guard") is True and build_config_toml(state) is None
