"""The terminal-log window is placed deliberately: lower-left corner of the primary monitor, fully inside it and away from
the splash (dead-centre), on Tyler's layout (one 5760x1080 Qt screen, real monitors 0,0 and 3840,0 with a gap)."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from qtpy.QtCore import QPoint, QRect, QSize
from qtpy.QtWidgets import QApplication, QLabel

from fillet.gui import monitors as mon
from fillet.gui import placement as pl

LEFT = QRect(0, 0, 1920, 1080)
RIGHT = QRect(3840, 0, 1920, 1080)
GAP = QRect(1920, 0, 1920, 1080)


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def tyler(monkeypatch):
    ms = [mon.Monitor(QRect(LEFT), True, "xinerama0", "xinerama", QRect(0, 0, 1920, 1040)),
          mon.Monitor(QRect(RIGHT), False, "xinerama1", "xinerama", QRect(3840, 0, 1920, 1040))]
    monkeypatch.setattr(mon, "monitors", lambda: [mon.Monitor(m.rect, m.primary, m.name, m.source, m.avail) for m in ms])
    monkeypatch.setattr(pl, "_cursor_pos", lambda: QPoint(4000, 100))        # cursor on the right monitor: log still goes primary
    monkeypatch.delenv("FILLET_SPLASH_SCREEN", raising=False)
    return ms


def test_lower_left_rect_is_inside_and_shrinks():
    r = pl.lower_left_rect(QSize(900, 440), QRect(0, 0, 1920, 1040))
    assert QRect(0, 0, 1920, 1040).contains(r) and r.left() == pl.MARGIN and r.bottom() == 1040 - 1 - pl.MARGIN
    big = pl.lower_left_rect(QSize(5000, 5000), QRect(0, 0, 800, 600))
    assert QRect(0, 0, 800, 600).contains(big)


def test_log_window_goes_lower_left_of_primary_and_clears_the_splash(qapp, tyler):
    from fillet.gui.main_window import _TerminalLogWindow
    win = _TerminalLogWindow()
    r = pl.place_log_window(win)                                            # no splash up: the full-size corner rectangle
    assert tyler[0].availableGeometry().contains(r)
    assert r.intersected(GAP).isEmpty() and r.intersected(RIGHT).isEmpty()
    assert r.left() < 100 and r.bottom() > 1040 - 100                       # lower-left corner
    splash = QLabel()
    splash.setFixedSize(729, 410)
    sr = pl.place_splash(splash)                                            # dead-centre on the primary monitor
    splash.show()
    qapp.processEvents()
    win2 = _TerminalLogWindow()
    r2 = pl.place_log_window(win2)                                          # splash visible: log window keeps clear of it
    assert tyler[0].availableGeometry().contains(r2)
    assert not sr.intersects(r2)
    assert r2.left() < 100 and r2.bottom() > 1040 - 100
    splash.close()
    win.deleteLater()
    win2.deleteLater()


def test_log_window_is_placed_on_first_show_only(qapp, tyler):
    from fillet.gui.main_window import _TerminalLogWindow
    win = _TerminalLogWindow()
    win.show()
    qapp.processEvents()
    assert tyler[0].availableGeometry().contains(win.frameGeometry()) or tyler[0].availableGeometry().contains(win.geometry())
    win.hide()
    win.move(300, 200)
    win.show()
    qapp.processEvents()
    assert win.pos() == QPoint(300, 200)                                    # a later show keeps where the user put it
    win.force_close()
