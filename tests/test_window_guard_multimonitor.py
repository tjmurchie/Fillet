"""The window guard must not pull a window the user moved to another monitor back to the main window's monitor."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("qtpy")

from qtpy.QtCore import QRect  # noqa: E402
from qtpy.QtWidgets import QApplication, QDialog  # noqa: E402

from fillet.gui import placement  # noqa: E402

LEFT = QRect(0, 0, 1920, 1040)
RIGHT = QRect(1920, 0, 2560, 1400)


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _screens(monkeypatch):
    monkeypatch.setattr(placement, "_screen_rects", lambda: [LEFT, RIGHT])
    monkeypatch.setattr(placement, "available_geometry", lambda ref=None: QRect(LEFT))      # the main window's screen
    # A guard that an earlier test installed on the shared QApplication would already have moved each dialog at show()
    # (so correct_if_needed would find nothing left to do): run each test without it, put it back afterwards.
    app = QApplication.instance()
    old = getattr(app, placement._GUARD_ATTR, None) if app is not None else None
    if old is not None:
        app.removeEventFilter(old)
        setattr(app, placement._GUARD_ATTR, None)
    yield
    if app is not None:
        cur = getattr(app, placement._GUARD_ATTR, None)
        if cur is not None and cur is not old:
            app.removeEventFilter(cur)
        if old is not None:
            app.installEventFilter(old)
        setattr(app, placement._GUARD_ATTR, old)


def _dialog(rect):
    d = QDialog()
    d.setGeometry(rect)
    return d


def test_a_window_fully_on_the_second_monitor_is_left_alone(app):
    d = _dialog(QRect(2200, 200, 600, 400))
    d.show()
    app.processEvents()
    before = d.frameGeometry()
    assert placement.correct_if_needed(d) is False
    assert d.frameGeometry() == before and RIGHT.contains(d.frameGeometry())
    d.close()


def test_a_window_partly_off_the_second_monitor_is_clamped_to_that_monitor(app):
    d = _dialog(QRect(4300, 1300, 600, 400))                       # hangs off the bottom right of RIGHT
    d.show()
    app.processEvents()
    assert placement.correct_if_needed(d) is True
    assert RIGHT.contains(d.frameGeometry())
    d.close()


def test_a_window_entirely_off_every_screen_goes_to_the_main_window_screen(app):
    d = _dialog(QRect(9000, 9000, 600, 400))
    d.show()
    app.processEvents()
    assert placement.correct_if_needed(d) is True
    assert LEFT.contains(d.frameGeometry())
    d.close()


def test_the_installed_guard_keeps_a_reshown_window_on_its_monitor(app):
    placement.install_window_guard(app)
    d = _dialog(QRect(2300, 300, 600, 400))
    d.show()
    app.processEvents()
    app.processEvents()
    d.hide()
    d.show()
    app.processEvents()
    app.processEvents()
    assert RIGHT.contains(d.frameGeometry()), d.frameGeometry()
    d.close()
