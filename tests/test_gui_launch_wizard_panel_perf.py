"""Offscreen tests of the help panel layout (docked beside the page, floating over a dimmed page when narrow) and of
the lazy build of the Key decisions page."""
from __future__ import annotations

import os
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QSettings, Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QLabel  # noqa: E402

from fillet.gui.launch_wizard.page_key_decisions import KeyDecisionsPage, page_decisions  # noqa: E402
from fillet.gui.launch_wizard.widgets import scroll_page as sp  # noqa: E402
from fillet.gui.launch_wizard.widgets.scroll_page import PlaceholderPage  # noqa: E402
from fillet.wizard import keydecisions as kd  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _clean_settings():
    s = QSettings("TackleBox", "Fillet")
    s.setValue(sp.SETTINGS_GROUP + "/helpCollapsed", False)
    s.setValue(sp.SETTINGS_GROUP + "/helpWidth", sp.DEFAULT_HELP_WIDTH)
    yield
    s.setValue(sp.SETTINGS_GROUP + "/helpCollapsed", False)
    s.setValue(sp.SETTINGS_GROUP + "/helpWidth", sp.DEFAULT_HELP_WIDTH)


def _page(width: int, height: int = 600) -> PlaceholderPage:
    page = PlaceholderPage("welcome", "Title", "Subtitle")
    page.resize(width, height)
    page.show()
    QApplication.processEvents()
    return page


# ------------------------------------------------------------------ help panel layout

def test_panel_docks_and_the_central_area_contracts():
    page = _page(1100)
    assert not page.help_overlay()
    sizes = page._splitter.sizes()
    assert sizes[1] >= sp.MIN_HELP_WIDTH and sizes[0] >= sp.MIN_CENTRAL_WIDTH
    assert page._scroll.width() < page.width() - sp.MIN_HELP_WIDTH + 1
    assert not page._help_scrim.isVisible()
    page.set_help_collapsed(True)
    assert page._scroll.width() > 1000
    page.set_help_collapsed(False)
    assert page._scroll.width() < 1000
    page.close()


def test_central_area_keeps_a_minimum_width_when_the_panel_is_dragged_wide():
    page = _page(1100)
    page._help_width = 900
    page._apply_splitter_sizes()
    assert page._splitter.sizes()[0] >= sp.MIN_CENTRAL_WIDTH
    page.close()


def test_narrow_window_falls_back_to_a_dimmed_overlay_with_a_hint_and_a_highlighted_button():
    page = _page(560)
    assert page.help_overlay()
    assert page._help_scrim.isVisible()
    hint = page._help_scrim.findChild(QLabel, "helpScrimHint")
    assert hint is not None and hint.text() == sp.OVERLAY_HINT
    assert page.help_panel.parent() is page
    assert page.help_panel.geometry().right() <= page.width()
    assert page._toggle.property("overlay") is True            # the wizard style sheet draws the strong border for this property
    assert page._toggle.styleSheet() == ""                      # no per-widget style sheet (it forced a restyle on every show)
    assert page._toggle.toolTip()
    # widening the window docks the panel again
    page.resize(1100, 600)
    QApplication.processEvents()
    assert page._toggle.property("overlay") is False
    assert not page.help_overlay() and not page._help_scrim.isVisible()
    assert page.help_panel.parent() is not page
    page.close()


def test_clicking_the_dimmed_page_closes_the_panel():
    page = _page(560)
    QTest.mouseClick(page._help_scrim, Qt.MouseButton.LeftButton)
    assert page.help_collapsed() and not page._help_scrim.isVisible() and not page.help_panel.isVisible()
    page.close()


def test_panel_open_state_and_width_are_remembered():
    page = _page(1100)
    page._splitter.setSizes([700, 380])
    page._splitter.splitterMoved.emit(700, 1)
    page.set_help_collapsed(True)
    s = QSettings("TackleBox", "Fillet")
    assert str(s.value(sp.SETTINGS_GROUP + "/helpCollapsed")).lower() == "true"
    assert int(s.value(sp.SETTINGS_GROUP + "/helpWidth")) == 380
    other = _page(1100)
    assert other.help_collapsed()
    page.close()
    other.close()


def test_wide_content_scrolls_sideways_inside_the_shrunken_area():
    page = _page(1100)
    wide = QLabel("x")
    wide.setMinimumWidth(1500)
    page.content_layout().addWidget(wide)
    QTest.qWait(30)
    QApplication.processEvents()
    assert page._scroll.horizontalScrollBar().maximum() > 0
    page.close()


# ------------------------------------------------------------------ key decisions

def test_key_decisions_builds_within_a_generous_budget():
    page = KeyDecisionsPage()
    t0 = time.perf_counter()
    page.set_state(WizardState(workflow="batch"))
    page.show()
    QApplication.processEvents()
    page.finish_building()
    elapsed = time.perf_counter() - t0
    assert len(page.cards()) == len(page_decisions())
    assert elapsed < 1.5, elapsed
    page.close()


def test_key_decisions_builds_lazily_with_a_loading_label():
    page = KeyDecisionsPage()
    page.show()
    page.set_state(WizardState(workflow="batch"))
    assert page.is_building()
    assert page.loading.isVisible()
    assert 0 < len(page._cards) < len(page_decisions())
    for _ in range(100):
        QApplication.processEvents()
        if not page.is_building():
            break
    assert not page.is_building() and not page.loading.isVisible()
    assert len(page._cards) == len(page_decisions())
    page.close()


def test_key_decisions_accessors_finish_the_build_and_rebuilds_cancel_the_old_one():
    page = KeyDecisionsPage()
    page.set_state(WizardState(workflow="batch"))
    page.set_state(WizardState(workflow="metagenome"))
    assert [c.decision.id for c in page.cards()] == [d.id for d in page_decisions()]
    assert not page.is_building()
    QApplication.processEvents()
    assert len(page._cards) == len(page_decisions())       # the cancelled timer did not add duplicates
    page.close()


def test_tips_are_not_reapplied_when_no_widget_was_added():
    page = _page(1100)
    assert page.polish_content() is False
    page.content_layout().addWidget(QLabel("a new label"))
    assert page.polish_content() is True
    page.close()
