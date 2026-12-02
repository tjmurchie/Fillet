"""The Fillet Manual opens centred on the screen of the main window (multi-monitor aware), fully inside that screen.
Screens are simulated by patching ``placement._screen_rects``."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("qtpy")

from qtpy.QtCore import QRect, QSize  # noqa: E402
from qtpy.QtWidgets import QApplication, QMainWindow  # noqa: E402

from fillet.gui import placement  # noqa: E402

LEFT = QRect(0, 0, 1920, 1040)
RIGHT = QRect(1920, 0, 2560, 1400)
SCREENS = [LEFT, RIGHT]


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _screens(monkeypatch):
    monkeypatch.setattr(placement, "_screen_rects", lambda: list(SCREENS))


def test_pick_screen_prefers_largest_overlap():
    assert placement.pick_screen_rect(QRect(100, 100, 800, 600), SCREENS) == LEFT
    assert placement.pick_screen_rect(QRect(2100, 100, 800, 600), SCREENS) == RIGHT
    assert placement.pick_screen_rect(QRect(1500, 100, 800, 600), SCREENS) == LEFT       # 420 px left, 380 px right
    assert placement.pick_screen_rect(QRect(1300, 100, 800, 600), SCREENS) == LEFT
    assert placement.pick_screen_rect(QRect(1800, 100, 800, 600), SCREENS) == RIGHT       # 120 px left, 680 px right


def test_pick_screen_offscreen_window_uses_nearest():
    assert placement.pick_screen_rect(QRect(6000, 100, 800, 600), SCREENS) == RIGHT
    assert placement.pick_screen_rect(QRect(-3000, 100, 800, 600), SCREENS) == LEFT
    assert placement.pick_screen_rect(QRect(0, 0, 10, 10), []) is None


def test_default_size_is_about_70_percent_clamped():
    s = placement.default_help_size(QRect(0, 0, 1000, 800), 0.7)
    assert s == QSize(700, 560)
    s = placement.default_help_size(QRect(0, 0, 3840, 2160), 0.7, preferred=QSize(1040, 720))
    assert s == QSize(1040, 720)
    tiny = placement.default_help_size(QRect(0, 0, 500, 300), 0.7)
    assert tiny.width() <= 500 - 2 * placement.MARGIN and tiny.height() <= 300 - 2 * placement.MARGIN


def _main_at(app, rect):
    m = QMainWindow()
    m.setGeometry(rect)
    m.show()
    app.processEvents()
    return m


@pytest.mark.parametrize("main_rect,screen", [
    (QRect(50, 50, 1200, 800), LEFT),
    (QRect(2000, 100, 1600, 1000), RIGHT),            # main window on the second monitor to the right
    (QRect(1200, 100, 1200, 800), LEFT),              # spanning, mostly on the left
    (QRect(1800, 100, 1200, 800), RIGHT),             # spanning, mostly on the right
])
def test_manual_is_centred_on_main_window_screen(app, main_rect, screen):
    from fillet.gui.manual_window import ManualWindow
    main = _main_at(app, main_rect)
    # the offscreen platform has no second monitor: pin the reference geometry used for the screen lookup
    main_frame = QRect(main_rect)
    main.frameGeometry = lambda: QRect(main_frame)          # type: ignore[assignment]
    try:
        win = ManualWindow(main)
        win.show_manual("start.welcome")
        r = win.frameGeometry()
        assert screen.contains(r.topLeft()) and screen.contains(r.bottomRight()), (r, screen)
        assert abs(r.center().x() - screen.center().x()) <= 40
        assert abs(r.center().y() - screen.center().y()) <= 40
        win.close()
    finally:
        main.close()


def test_never_beside_main_window_on_another_monitor(app):
    """Regression: a main window on the left monitor used to push the manual onto the monitor to its right."""
    from fillet.gui.manual_window import ManualWindow
    main_rect = QRect(100, 60, 1400, 900)
    main = _main_at(app, main_rect)
    main.frameGeometry = lambda: QRect(main_rect)           # type: ignore[assignment]
    try:
        win = ManualWindow(main)
        win.show_manual("start.welcome")
        assert not win.frameGeometry().intersects(RIGHT)
        win.close()
    finally:
        main.close()


def test_center_on_screen_of_without_reference_uses_primary(app):
    from qtpy.QtWidgets import QWidget
    w = QWidget()
    w.resize(300, 200)
    r = placement.center_on_screen_of(w, ref=None, preferred=QSize(300, 200))
    assert LEFT.contains(r)
    w.deleteLater()
