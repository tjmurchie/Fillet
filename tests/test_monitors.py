"""Real-monitor detection (fillet.gui.monitors) and the placement code built on it, with mocked X / Qt results.

The headline case is the remote-desktop layout where Qt sees ONE screen 5760x1080 while the X server has two real monitors
(0,0 1920x1080) and (3840,0 1920x1080) with an unused strip between them."""
from __future__ import annotations

import ctypes
import os
from ctypes import byref
from unittest import mock

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from qtpy.QtCore import QPoint, QRect, QSize
from qtpy.QtWidgets import QApplication, QDialog, QLabel, QMainWindow

from fillet.gui import monitors as mon
from fillet.gui import placement as pl
from fillet.gui.launch_wizard import assets

GAP = QRect(1920, 0, 1920, 1080)
LEFT = QRect(0, 0, 1920, 1080)
RIGHT = QRect(3840, 0, 1920, 1080)


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _fresh_cache():
    mon.invalidate()
    yield
    mon.invalidate()


def qt_info(w, h, dpr=1.0, name="default", avail=None, primary=True, x=0, y=0):
    g = QRect(x, y, w, h)
    return mon.QtScreenInfo(name, g, QRect(avail) if avail is not None else QRect(g), dpr, primary)


def xq(randr=(), xinerama=()):
    q = mon._XQuery()
    q.randr = list(randr)
    q.xinerama = list(xinerama)
    return q


def setup(monkeypatch, qt, x=None, cursor=None, platform="xcb"):
    monkeypatch.setattr(mon, "_qt_screen_infos", lambda: list(qt))
    monkeypatch.setattr(mon, "_query_x", lambda: x)
    monkeypatch.setattr(mon, "_cursor_pos", lambda: cursor)
    monkeypatch.setattr(mon, "_platform_name", lambda: platform)
    mon.invalidate()


def rects(ms):
    return [QRect(m.rect) for m in ms]


# ── Tyler's exact layout ─────────────────────────────────────────────────────────────────────────────────────────────

TYLER_X = dict(randr=[("default", True, 0, 0, 5760, 1080)],
               xinerama=[(0, 0, 0, 1920, 1080), (1, 3840, 0, 1920, 1080)])


def test_tyler_layout_primary_is_left_and_gap_is_never_returned(monkeypatch):
    setup(monkeypatch, [qt_info(5760, 1080, avail=QRect(0, 0, 5760, 1040))], xq(**TYLER_X))
    ms = mon.monitors()
    assert rects(ms) == [LEFT, RIGHT]
    p = mon.primary_monitor()
    assert p.primary and p.rect == LEFT and p.source == "xinerama"
    assert abs(p.rect.center().x() - 960) <= 1 and abs(p.rect.center().y() - 540) <= 1
    assert p.availableGeometry() == QRect(0, 0, 1920, 1040)           # task bar honoured, still inside the monitor
    for m in ms:
        assert m.rect.intersected(GAP).isEmpty()
        assert m.availableGeometry().intersected(GAP).isEmpty()
    assert mon.monitor_at(QPoint(2879, 500)) is None                  # where the old code centred
    assert mon.monitor_at(QPoint(100, 100)).rect == LEFT
    assert mon.monitor_at(QPoint(4000, 100)).rect == RIGHT
    assert mon.monitor_for_rect(QRect(2500, 100, 200, 200)).rect in (LEFT, RIGHT)     # nearest, never None


def test_randr_single_monitor_does_not_hide_xinerama(monkeypatch):
    setup(monkeypatch, [qt_info(5760, 1080)], xq(**TYLER_X))
    assert len(mon.monitors()) == 2


def test_scaled_single_qt_screen_converts_x_pixels(monkeypatch):
    # 5760x1080 physical at dpr 2.0 -> Qt logical 2880x540
    setup(monkeypatch, [qt_info(2880, 540, dpr=2.0)], xq(**TYLER_X))
    assert rects(mon.monitors()) == [QRect(0, 0, 960, 540), QRect(1920, 0, 960, 540)]


# ── other layouts ────────────────────────────────────────────────────────────────────────────────────────────────────

def test_real_multi_screen_qt_wins_over_x(monkeypatch):
    qt = [qt_info(2560, 1440, name="DP-2", primary=False, x=1920),
          qt_info(1920, 1080, name="DP-1", primary=True)]
    setup(monkeypatch, qt, xq(**TYLER_X))
    ms = mon.monitors()
    assert [m.name for m in ms] == ["DP-1", "DP-2"] and ms[0].primary and not ms[1].primary
    assert ms[0].source == "qt"


def test_randr_multi_monitor_uses_the_primary_flag(monkeypatch):
    x = xq(randr=[("HDMI-1", False, 0, 0, 1920, 1080), ("DP-1", True, 1920, 0, 2560, 1440)])
    setup(monkeypatch, [qt_info(4480, 1440)], x)
    ms = mon.monitors()
    assert ms[0].name == "DP-1" and ms[0].primary and ms[0].source == "randr"
    assert ms[1].name == "HDMI-1" and not ms[1].primary
    assert mon.primary_monitor().rect == QRect(1920, 0, 2560, 1440)


def test_randr_without_primary_flag_picks_monitor_holding_origin(monkeypatch):
    x = xq(randr=[("B", False, 1920, 0, 1920, 1080), ("A", False, 0, 0, 1920, 1080)])
    setup(monkeypatch, [qt_info(3840, 1080)], x)
    assert mon.primary_monitor().name == "A"


def test_xinerama_screen_zero_is_primary_even_when_listed_last(monkeypatch):
    x = xq(xinerama=[(1, 1920, 0, 1920, 1080), (0, 0, 0, 1280, 1024)])
    setup(monkeypatch, [qt_info(3200, 1080)], x)
    assert mon.primary_monitor().rect == QRect(0, 0, 1280, 1024)


@pytest.mark.parametrize("w,h,dpr", [(1920, 1080, 1.0), (3840, 2160, 1.0), (2560, 1440, 1.5), (1920, 1080, 2.0)])
def test_single_normal_screen(monkeypatch, w, h, dpr):
    setup(monkeypatch, [qt_info(w, h, dpr=dpr, avail=QRect(0, 0, w, h - 40))],
          xq(randr=[("e", True, 0, 0, int(w * dpr), int(h * dpr))]))
    ms = mon.monitors()
    assert len(ms) == 1 and ms[0].primary and ms[0].rect == QRect(0, 0, w, h) and ms[0].source == "qt"
    assert ms[0].availableGeometry() == QRect(0, 0, w, h - 40)


def test_aspect_heuristic_splits_wide_screen_and_picks_cursor_panel(monkeypatch):
    setup(monkeypatch, [qt_info(5760, 1080)], None, cursor=QPoint(2500, 300))
    ms = mon.monitors()
    assert len(ms) == 3 and all(m.source == "heuristic" for m in ms)
    assert ms[0].primary and ms[0].rect == QRect(1920, 0, 1920, 1080)
    assert sorted(m.rect.x() for m in ms) == [0, 1920, 3840]


def test_aspect_heuristic_without_cursor_takes_leftmost(monkeypatch):
    setup(monkeypatch, [qt_info(5760, 1080)], None, cursor=None)
    assert mon.primary_monitor().rect == LEFT


def test_normal_ultrawide_is_not_split(monkeypatch):
    setup(monkeypatch, [qt_info(2560, 1080)], None)         # 2.37 : 1
    assert len(mon.monitors()) == 1


def test_offscreen_platform_never_queries_x(monkeypatch):
    monkeypatch.setattr(mon, "_platform_name", lambda: "offscreen")
    with mock.patch.object(mon, "_load_lib", side_effect=AssertionError("X queried")):
        assert mon._query_x() is None


def test_no_x_library(monkeypatch):
    monkeypatch.setattr(mon, "_platform_name", lambda: "xcb")
    monkeypatch.setattr(mon, "_load_lib", lambda name: None)
    assert mon._query_x() is None


def test_x_open_failure_falls_back_to_qt(monkeypatch):
    x11 = mock.MagicMock()
    x11.XOpenDisplay.return_value = 0
    monkeypatch.setattr(mon, "_platform_name", lambda: "xcb")
    monkeypatch.setattr(mon, "_load_lib", lambda name: x11 if name == "X11" else None)
    assert mon._query_x() is None
    monkeypatch.setattr(mon, "_qt_screen_infos", lambda: [qt_info(1920, 1080)])
    mon.invalidate()
    ms = mon.monitors()
    assert len(ms) == 1 and ms[0].rect == LEFT


def test_everything_raising_yields_empty_list_not_an_exception(monkeypatch):
    monkeypatch.setattr(mon, "_qt_screen_infos", mock.Mock(side_effect=RuntimeError("boom")))
    mon.invalidate()
    assert mon.monitors() == [] and mon.primary_monitor() is None and mon.monitor_at(QPoint(0, 0)) is None


# ── ctypes layer with fake libraries: structs decoded, display closed, arrays freed ────────────────────────────────────

def _fake_libs():
    x11 = mock.MagicMock()
    x11.XOpenDisplay.return_value = 1234
    x11.XDefaultRootWindow.return_value = 99
    x11.XGetAtomName.return_value = None
    xr = mock.MagicMock()
    mons = (mon.XRRMonitorInfo * 1)()
    mons[0].primary = 1
    mons[0].width, mons[0].height = 5760, 1080

    def get_monitors(dpy, root, active, pn):
        pn._obj.value = 1
        return mons

    xr.XRRGetMonitors.side_effect = get_monitors
    xi = mock.MagicMock()
    xi.XineramaIsActive.return_value = 1
    scr = (mon.XineramaScreenInfo * 2)()
    scr[0].screen_number, scr[0].x_org, scr[0].y_org, scr[0].width, scr[0].height = 0, 0, 0, 1920, 1080
    scr[1].screen_number, scr[1].x_org, scr[1].y_org, scr[1].width, scr[1].height = 1, 3840, 0, 1920, 1080

    def query(dpy, pn):
        pn._obj.value = 2
        return scr

    xi.XineramaQueryScreens.side_effect = query
    return {"X11": x11, "Xrandr": xr, "Xinerama": xi}


def test_query_x_decodes_structs_and_cleans_up(monkeypatch):
    libs = _fake_libs()
    monkeypatch.setattr(mon, "_platform_name", lambda: "xcb")
    monkeypatch.setattr(mon, "_load_lib", lambda name: libs.get(name))
    q = mon._query_x()
    assert q.randr == [("", True, 0, 0, 5760, 1080)]
    assert q.xinerama == [(0, 0, 0, 1920, 1080), (1, 3840, 0, 1920, 1080)]
    libs["X11"].XCloseDisplay.assert_called_once_with(1234)
    libs["Xrandr"].XRRFreeMonitors.assert_called_once()
    libs["X11"].XFree.assert_called_once()                      # the Xinerama array


def test_query_x_randr_error_still_closes_display_and_keeps_xinerama(monkeypatch):
    libs = _fake_libs()
    libs["Xrandr"].XRRGetMonitors.side_effect = OSError("bad")
    monkeypatch.setattr(mon, "_platform_name", lambda: "xcb")
    monkeypatch.setattr(mon, "_load_lib", lambda name: libs.get(name))
    q = mon._query_x()
    assert q.randr == [] and len(q.xinerama) == 2
    libs["X11"].XCloseDisplay.assert_called_once()


# ── cache ────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_cache_two_seconds_and_invalidate(monkeypatch):
    calls = []
    monkeypatch.setattr(mon, "_detect", lambda: calls.append(1) or [mon.Monitor(QRect(LEFT), True, "a", "t")])
    t = [100.0]
    monkeypatch.setattr(mon, "_clock", lambda: t[0])
    mon.invalidate()
    mon.monitors()
    t[0] = 101.0
    mon.monitors()
    assert len(calls) == 1
    t[0] = 102.5
    mon.monitors()
    assert len(calls) == 2
    mon.invalidate()
    mon.monitors()
    assert len(calls) == 3


# ── placement on Tyler's layout ──────────────────────────────────────────────────────────────────────────────────────

@pytest.fixture
def tyler(monkeypatch):
    ms = [mon.Monitor(QRect(LEFT), True, "xinerama0", "xinerama", QRect(0, 0, 1920, 1040)),
          mon.Monitor(QRect(RIGHT), False, "xinerama1", "xinerama", QRect(3840, 0, 1920, 1040))]
    monkeypatch.setattr(mon, "monitors", lambda: [mon.Monitor(m.rect, m.primary, m.name, m.source, m.avail) for m in ms])
    monkeypatch.setattr(pl, "_cursor_pos", lambda: None)
    monkeypatch.delenv("FILLET_SPLASH_SCREEN", raising=False)
    return ms


def test_splash_centre_is_primary_monitor_centre_and_size_is_stable(qapp, tyler):
    box = pl.splash_box()
    assert box == QSize(int(1920 * 0.38), int(1080 * 0.38))              # original first-run size, from the monitor
    from qtpy.QtCore import Qt
    sp = QLabel(None, Qt.FramelessWindowHint | Qt.WindowStaysOnTopHint | Qt.Tool | Qt.X11BypassWindowManagerHint)
    sp.setFixedSize(box)
    r = pl.place_splash(sp)
    sp.show()
    pl.keep_splash_centred(sp, delays=(0, 20))
    size0 = sp.size()
    from qtpy.QtTest import QTest
    QTest.qWait(80)
    c = sp.frameGeometry().center()
    pc = LEFT.center()
    assert abs(c.x() - pc.x()) <= 1 and abs(c.y() - pc.y()) <= 1
    assert abs(r.center().x() - pc.x()) <= 1 and abs(r.center().y() - pc.y()) <= 1
    assert sp.size() == size0 == box
    assert sp.frameGeometry().intersected(GAP).isEmpty()
    sp.close()


def test_splash_ignores_cursor_by_default_but_honours_cursor_policy(qapp, tyler, monkeypatch):
    monkeypatch.setattr(pl, "_cursor_pos", lambda: QPoint(4000, 100))
    sp = QLabel(None)
    sp.setFixedSize(400, 300)
    assert pl.place_splash(sp).center().x() < 1920
    assert pl.place_splash(sp, policy="cursor").center().x() > 3840


def test_first_windows_use_cursor_monitor_else_primary(qapp, tyler, monkeypatch):
    w = QMainWindow()
    w.resize(800, 600)
    monkeypatch.setattr(pl, "_cursor_pos", lambda: QPoint(4000, 100))
    r = pl.place_on_first_show(w, restored=False)
    assert tyler[1].availableGeometry().contains(r)
    monkeypatch.setattr(pl, "_cursor_pos", lambda: QPoint(2879, 100))       # cursor in the gap -> primary
    r = pl.place_on_first_show(w, restored=False)
    assert tyler[0].availableGeometry().contains(r)


def test_display_duration_constant_single_place_and_longer(qapp):
    assert assets.SPLASH_MS >= 4500 and pl.SPLASH_DISPLAY_MS == assets.SPLASH_MS
    from pathlib import Path
    import fillet.gui.app as gapp
    import fillet.gui.launch_wizard.app as wapp
    assert "SPLASH_DISPLAY_MS" in Path(gapp.__file__).read_text()
    assert "assets.SPLASH_MS" in Path(wapp.__file__).read_text()


def test_help_and_manual_windows_centre_inside_a_real_monitor_never_in_gap(qapp, tyler):
    main = QMainWindow()
    main.setGeometry(100, 100, 1000, 700)
    main.show()
    qapp.processEvents()
    for ref in (main, None):
        w = QDialog()
        r = pl.center_on_screen_of(w, ref=ref, preferred=QSize(1040, 720))
        assert tyler[0].availableGeometry().contains(r)
        assert r.intersected(GAP).isEmpty()
        c = r.center()
        assert abs(c.x() - tyler[0].availableGeometry().center().x()) <= 1
    h = QDialog()
    h.resize(600, 400)
    r = pl.place_help_window(h, ref=main)
    assert r.intersected(GAP).isEmpty()
    assert any(m.availableGeometry().contains(r) for m in tyler)
    main.close()


def test_available_geometry_for_point_in_gap_is_a_real_monitor(qapp, tyler):
    a = pl.available_geometry(QPoint(2879, 500))
    assert a in (tyler[0].availableGeometry(), tyler[1].availableGeometry())
    assert pl.available_geometry() == tyler[0].availableGeometry()


def test_window_guard_leaves_window_inside_a_monitor_alone_and_rescues_gap_window(qapp, tyler):
    pl.install_window_guard(qapp)
    d = QDialog()
    d.setGeometry(300, 200, 700, 500)
    d.show()
    qapp.processEvents()
    assert d.geometry() == QRect(300, 200, 700, 500)
    assert pl.ensure_on_screen(d) is False
    d.close()
    g = QDialog()
    g.setGeometry(2300, 100, 700, 500)                     # entirely inside the unused strip
    g.show()
    qapp.processEvents()
    assert pl.ensure_on_screen(g) is True or g.frameGeometry().intersected(GAP).isEmpty()
    assert g.frameGeometry().intersected(GAP).isEmpty()
    g.close()
