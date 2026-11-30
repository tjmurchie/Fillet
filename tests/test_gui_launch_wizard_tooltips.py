"""Lint: every user control of every wizard page has a tooltip, and every option row explains itself in full.

A control counts as explained when it, or the nearest ancestor that carries one, has a non-empty tooltip (Qt shows an
ancestor's tooltip for a child without its own). Pages give every control its tooltip when they are shown; the lint calls
the same hook. Purely navigational buttons are listed in ``NAVIGATION`` below; read-only text displays are not controls.
"""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtWidgets import QApplication, QCheckBox, QComboBox, QRadioButton  # noqa: E402

from fillet.gui.launch_wizard.page_databases import DatabasesPage  # noqa: E402
from fillet.gui.launch_wizard.widgets import control_tips  # noqa: E402
from fillet.gui.launch_wizard.widgets.setting_row import SettingRow  # noqa: E402
from fillet.gui.launch_wizard.window import FilletLaunchWizard  # noqa: E402
from fillet.wizard import controltips, tooltips  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

# Navigational buttons: they move between pages or close a dialog and have nothing to explain beyond their caption.
NAVIGATION = frozenset(("Next", "Back", "Cancel", "Finish", "Help", "Close", "OK"))
WORKFLOWS = ("batch", "metagenome", "classify", "prepare-databases", "prepare-site")


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(scope="module", params=WORKFLOWS)
def wizard(request):
    state = WizardState(workflow=request.param, name="lint")
    win = FilletLaunchWizard(state, validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
    win.resize(1280, 800)
    for page in win.pages.values():
        try:
            page.set_state(state)
        except Exception:                                                   # a page that needs a run to show
            pass
        page.apply_control_tips()
    yield win
    win.close_forced()


def test_every_control_has_a_tooltip(wizard):
    missing = []
    for page in wizard.pages.values():
        missing.extend(control_tips.uncovered(page, NAVIGATION))
    assert not missing, "controls without a tooltip:\n" + "\n".join(sorted(set(missing)))


def test_every_option_row_has_the_what_part(wizard):
    bad = []
    for page in wizard.pages.values():
        for row in page.findChildren(SettingRow):
            for widget in (row, row.editor()):
                if not tooltips.has_what(widget.toolTip()):
                    bad.append("%s: %s" % (page.PAGE_KEY, row.option_id))
    assert not bad, "rows whose tooltip lacks 'What it does':\n" + "\n".join(sorted(set(bad)))


def test_option_controls_carry_the_full_catalogue_tooltip(wizard):
    """A control tied to a catalogue option shows the four-part text, not a one-line caption."""
    bad = []
    for page in wizard.pages.values():
        for widget in control_tips.controls(page):
            if widget.property("option_id") and not tooltips.has_what(control_tips.effective_tip(widget)):
                bad.append("%s: %s" % (page.PAGE_KEY, control_tips.caption_of(widget)))
    assert not bad, "\n".join(sorted(set(bad)))


def test_showing_a_page_applies_the_tooltips():
    page = DatabasesPage()
    page.set_state(WizardState(workflow="batch", name="x"))
    page.show()
    assert not control_tips.uncovered(page, NAVIGATION)
    page.close()


def test_registered_control_texts_are_complete():
    """Every registered text has a 'What it does' part and builds without error."""
    for key in controltips.TIPS:
        page, _, caption = key.partition("/")
        html_text = controltips.tooltip_for("" if page == "*" else page, caption.replace("*", "x"))
        assert tooltips.has_what(html_text), key


def test_a_property_free_control_without_registered_text_is_reported():
    page = DatabasesPage()
    stray = QCheckBox("A control nobody wrote text for", page)
    assert any("A control nobody wrote text for" in line for line in control_tips.uncovered(page, NAVIGATION))
    stray.setToolTip("explained")
    assert not any("A control nobody wrote text for" in line for line in control_tips.uncovered(page, NAVIGATION))
    page.close()
