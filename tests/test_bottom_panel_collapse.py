"""W33: the bottom inspector dock (Alignment / Coverage / Damage / Authentication tabs) must really collapse and
expand. Bugs reproduced before the fix: the up arrow enlarged the dock while the tabs stayed hidden (a tall blank
area under the header), the down arrow stalled at the panels' minimum height and never minimised, and collapsing left
the dock at whatever height the layout felt like."""
from __future__ import annotations

import os
import time

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from qtpy.QtCore import QSettings, Qt  # noqa: E402
from qtpy.QtWidgets import QApplication, QPushButton  # noqa: E402


def _pump(secs: float = 0.25) -> None:
    app = QApplication.instance()
    t = time.time()
    while time.time() - t < secs:
        app.processEvents()
        time.sleep(0.01)


@pytest.fixture(scope="module")
def win(tmp_path_factory):
    app = QApplication.instance() or QApplication([])
    QSettings.setPath(QSettings.NativeFormat, QSettings.UserScope, str(tmp_path_factory.mktemp("cfg")))
    from fillet.gui.main_window import FilletMainWindow
    w = FilletMainWindow()
    w.resize(1400, 900)
    w.show()
    _pump(0.5)
    w._inspect_dock.setVisible(True)
    _pump(0.3)
    yield w
    w.close()
    # destroy through the event loop (an implicit Python-side delete of a QMainWindow with live docks crashed
    # when other test modules had run first in the same process)
    from qtpy.QtCore import QEvent
    w.deleteLater()
    QApplication.sendPostedEvents(None, QEvent.DeferredDelete)
    QApplication.processEvents()


class _Act:
    def __init__(self, act):
        self._a = act

    def click(self):
        self._a.trigger()


def _arrows(bar):
    """W60: the up/down arrows became ONE toggle; the +/-120 px steps live in the '...' menu."""
    singles = [b for b in bar.findChildren(QPushButton) if b.text() in ("▲", "▼")]
    assert singles == [bar._toggle_btn], "exactly one collapse/expand arrow"
    return _Act(bar._act_taller), _Act(bar._act_shorter)


@pytest.fixture()
def bar(win):
    b = win._bottom_bar
    if b.is_expanded():
        b._toggle_btn.click()
    else:
        win._on_inspector_collapse()
    _pump()
    return b


def _state(win):
    _pump()
    return win._inspect_dock.height(), win._bottom_bar._tabs.isVisible(), win._bottom_bar.is_expanded()


def test_starts_collapsed_to_header_only(win, bar):
    h, tabs_vis, expanded = _state(win)
    assert not expanded and not tabs_vis
    assert h <= bar.collapsed_height() + 2, f"collapsed dock must be header-only, got {h}"


def test_toggle_expand_shows_content_and_collapse_restores_header_only(win, bar):
    bar._toggle_btn.click()
    h, tabs_vis, expanded = _state(win)
    assert expanded and tabs_vis and h >= 200
    bar._toggle_btn.click()
    h, tabs_vis, expanded = _state(win)
    assert not expanded and not tabs_vis
    assert h <= bar.collapsed_height() + 2


def test_up_arrow_from_collapsed_shows_the_content_not_a_blank_area(win, bar):
    grow, _ = _arrows(bar)
    grow.click()
    h, tabs_vis, expanded = _state(win)
    assert expanded and tabs_vis, "the up arrow must reveal the tabs, never enlarge an empty dock"
    assert h > bar.collapsed_height() + 100


def test_up_arrow_grows_in_steps(win, bar):
    grow, _ = _arrows(bar)
    grow.click()
    h1, _, _ = _state(win)
    grow.click()
    h2, tabs_vis, _ = _state(win)
    assert tabs_vis and h2 > h1


def test_down_arrow_always_reaches_a_full_minimise(win, bar):
    grow, shrink = _arrows(bar)
    grow.click()
    grow.click()
    for _ in range(8):
        h, tabs_vis, expanded = _state(win)
        if not expanded:
            break
        shrink.click()
    h, tabs_vis, expanded = _state(win)
    assert not expanded and not tabs_vis
    assert h <= bar.collapsed_height() + 2, f"the down arrow must be able to fully minimise (stuck at {h})"


def test_expand_restores_the_previous_height_with_content(win, bar):
    grow, _ = _arrows(bar)
    grow.click()
    grow.click()
    h_open, _, _ = _state(win)
    bar._toggle_btn.click()   # collapse
    h_closed, tabs_closed, _ = _state(win)
    assert h_closed <= bar.collapsed_height() + 2 and not tabs_closed
    bar._toggle_btn.click()   # expand
    h_back, tabs_vis, expanded = _state(win)
    assert expanded and tabs_vis
    assert abs(h_back - h_open) <= 12, f"expand should restore the previous height ({h_open}), got {h_back}"


def test_repeated_expand_requests_do_not_keep_growing(win, bar):
    bar._toggle_btn.click()
    h1, _, _ = _state(win)
    for _ in range(3):
        bar.expand_requested.emit()
    h2, tabs_vis, _ = _state(win)
    assert tabs_vis and h2 == h1


def test_collapsed_height_is_remembered_in_settings(win, bar):
    grow, _ = _arrows(bar)
    grow.click()
    grow.click()
    bar._toggle_btn.click()
    _pump()
    assert int(win._settings.value("inspector/height", 0)) >= 200


def test_load_buttons_expand_with_content_visible(win, bar):
    bar._on_load_dmg()
    h, tabs_vis, expanded = _state(win)
    assert expanded and tabs_vis and h >= 200
