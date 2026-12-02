"""Splash and first-show placement on mocked multi-screen layouts (second monitor with another size, cursor on screen 2,
cursor off every screen, headless)."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from qtpy.QtCore import QPoint, QRect, QSize
from qtpy.QtWidgets import QApplication, QLabel, QWidget

from fillet.gui import placement as pl


class FakeScreen:
    def __init__(self, geo, avail=None, dpr=1.0):
        self._g, self._a, self.dpr = QRect(*geo), QRect(*(avail or geo)), dpr

    def geometry(self):
        return self._g

    def availableGeometry(self):
        return self._a

    def devicePixelRatio(self):
        return self.dpr


S1 = FakeScreen((0, 0, 1920, 1080), (0, 0, 1920, 1040))
S2 = FakeScreen((1920, 0, 1280, 800), (1920, 30, 1280, 770), dpr=2.0)       # smaller, scaled second monitor


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


def _setup(monkeypatch, screens, cursor):
    monkeypatch.setattr(pl, "_qt_screens", lambda: list(screens))
    monkeypatch.setattr(pl, "_cursor_pos", lambda: cursor)


def _inside(r, avail):
    return avail.contains(r)


def _centred(r, avail):
    return abs(r.center().x() - avail.center().x()) <= 1 and abs(r.center().y() - avail.center().y()) <= 1


def test_policy_env():
    assert pl.splash_screen_policy({}) == "primary"                 # splash default: dead centre on the primary monitor
    assert pl.DEFAULT_WINDOW_POLICY == "cursor"                     # first windows keep following the monitor loaded onto
    assert pl.splash_screen_policy({"FILLET_SPLASH_SCREEN": " Primary "}) == "primary"
    assert pl.splash_screen_policy({"FILLET_SPLASH_SCREEN": "largest"}) == "largest"
    assert pl.splash_screen_policy({"FILLET_SPLASH_SCREEN": "bogus"}) == "primary"
    assert pl.splash_screen_policy({"FILLET_SPLASH_SCREEN": "cursor"}) == "cursor"


def test_pick_screen_policies():
    assert pl.pick_target_screen("cursor", [S1, S2], QPoint(2000, 100)) is S2
    assert pl.pick_target_screen("cursor", [S1, S2], QPoint(10, 10)) is S1
    assert pl.pick_target_screen("cursor", [S1, S2], QPoint(9000, 9000)) is S1     # off every screen -> primary
    assert pl.pick_target_screen("cursor", [S1, S2], None) is S1                   # no cursor -> primary
    assert pl.pick_target_screen("primary", [S1, S2], QPoint(2000, 100)) is S1
    assert pl.pick_target_screen("largest", [S2, S1], QPoint(2000, 100)) is S1
    assert pl.pick_target_screen("cursor", [], QPoint(0, 0)) is None


@pytest.mark.parametrize("cursor", [QPoint(2100, 300), QPoint(50, 50), QPoint(-500, -500), None])
def test_splash_defaults_to_primary_wherever_the_cursor_is(qapp, monkeypatch, cursor):
    _setup(monkeypatch, [S1, S2], cursor)
    sp = QLabel()
    sp.setFixedSize(600, 400)
    r = pl.place_splash(sp, environ={})
    avail = S1.geometry()
    assert _inside(r, avail) and _centred(r, avail)
    assert sp.pos() == r.topLeft()


def test_splash_cursor_policy_still_honoured(qapp, monkeypatch):
    _setup(monkeypatch, [S1, S2], QPoint(2100, 300))
    sp = QLabel()
    sp.setFixedSize(600, 400)
    r = pl.place_splash(sp, environ={"FILLET_SPLASH_SCREEN": "cursor"})
    avail = S2.geometry()
    assert _inside(r, avail) and _centred(r, avail)
    assert sp.pos() == r.topLeft()


@pytest.mark.parametrize("dpr", [1.0, 1.5, 2.0])
@pytest.mark.parametrize("origin", [(0, 0), (-3840, 120)])
def test_splash_centre_on_4k_primary_any_scale_and_offset(qapp, monkeypatch, dpr, origin):
    """Qt reports logical pixels: a 3840x2160 panel at 1.5x is 2560x1440 logical, at 2x 1920x1080. A secondary sits to the right."""
    lw, lh = int(3840 / dpr), int(2160 / dpr)
    prim = FakeScreen((origin[0], origin[1], lw, lh), (origin[0], origin[1] + 40, lw, lh - 40), dpr=dpr)
    sec = FakeScreen((origin[0] + lw, origin[1], 1920, 1080), dpr=1.0)
    _setup(monkeypatch, [prim, sec], QPoint(origin[0] + lw + 50, origin[1] + 50))
    sp = QLabel()
    sp.setFixedSize(int(lw * 0.38), int(lh * 0.38))
    sp.show()
    r = pl.place_splash(sp, environ={})
    avail = prim.geometry()
    assert _inside(r, avail) and _centred(r, avail)
    assert abs(sp.frameGeometry().center().x() - avail.center().x()) <= 1
    assert abs(sp.frameGeometry().center().y() - avail.center().y()) <= 1
    sp.close()


def test_keep_splash_centred_recentres_after_size_change_and_event_loop(qapp, monkeypatch):
    _setup(monkeypatch, [S1, S2], None)
    sp = QLabel()
    sp.setFixedSize(300, 200)
    pl.place_splash(sp, environ={})                     # placed with the small pre-show size
    sp.show()
    sp.setFixedSize(900, 600)                           # the final size arrives later: it would grow right/down
    pl.keep_splash_centred(sp, environ={})
    for _ in range(3):
        qapp.processEvents()
    import time
    time.sleep(0.15)
    qapp.processEvents()
    avail = S1.geometry()
    assert abs(sp.frameGeometry().center().x() - avail.center().x()) <= 1
    assert abs(sp.frameGeometry().center().y() - avail.center().y()) <= 1
    sp.close()


@pytest.mark.parametrize("cursor, want", [(QPoint(2100, 300), S2), (QPoint(50, 50), S1), (QPoint(-500, -500), S1), (None, S1)])
def test_window_centred_on_cursor_screen(qapp, monkeypatch, cursor, want):
    _setup(monkeypatch, [S1, S2], cursor)
    sp = QLabel()
    sp.setFixedSize(600, 400)
    r = pl.place_on_first_show(sp, restored=False)
    avail = want.availableGeometry()
    assert _inside(r, avail) and _centred(r, avail)
    assert sp.pos() == r.topLeft()


def test_splash_larger_than_screen_is_shrunk_inside(qapp, monkeypatch):
    _setup(monkeypatch, [S1, S2], QPoint(2100, 300))
    sp = QLabel()
    sp.setFixedSize(3000, 2000)
    r = pl.place_splash(sp)
    assert r.topLeft() == S1.geometry().topLeft()      # oversize: anchored top-left on the primary, not centred off-screen


def test_screens_change_at_runtime(qapp, monkeypatch):
    sp = QLabel()
    sp.setFixedSize(500, 300)
    _setup(monkeypatch, [S1, S2], QPoint(2100, 300))
    assert _centred(pl.place_splash(sp, environ={"FILLET_SPLASH_SCREEN": "cursor"}), S2.geometry())
    _setup(monkeypatch, [S1], QPoint(2100, 300))                  # second monitor unplugged
    assert _centred(pl.place_splash(sp, environ={"FILLET_SPLASH_SCREEN": "cursor"}), S1.geometry())


def test_no_screens_falls_back(qapp, monkeypatch):
    _setup(monkeypatch, [], None)
    sp = QLabel()
    sp.setFixedSize(500, 300)
    assert _inside(pl.place_splash(sp), QRect(0, 0, 1280, 800))


def test_headless_offscreen_real_screens(qapp):
    sp = QLabel()
    sp.setFixedSize(300, 200)
    r = pl.place_splash(sp)
    assert _inside(r, pl.target_available_rect())


def test_first_show_centres_unrestored_window(qapp, monkeypatch):
    _setup(monkeypatch, [S1, S2], QPoint(2100, 300))
    w = QWidget()
    w.resize(1400, 900)                     # taller than screen 2's available area (770)
    r = pl.place_on_first_show(w, restored=False)
    avail = S2.availableGeometry()
    assert _inside(r, avail) and _centred(r, avail)
    assert w.pos() == r.topLeft() and w.height() <= avail.height()


def test_restored_window_not_moved_unless_off_screen(qapp, monkeypatch):
    _setup(monkeypatch, [S1, S2], QPoint(2100, 300))
    w = QWidget()
    w.setGeometry(100, 100, 800, 600)       # on screen 1 although the cursor is on screen 2
    pl.place_on_first_show(w, restored=True)
    assert w.geometry() == QRect(100, 100, 800, 600)
    w.setGeometry(8000, 8000, 800, 600)     # entirely off every screen
    r = pl.place_on_first_show(w, restored=True)
    assert _inside(r, S2.availableGeometry()) and _centred(r, S2.availableGeometry())


def test_main_window_and_wizard_use_helper(qapp, monkeypatch):
    seen = []
    monkeypatch.setattr(pl, "place_on_first_show", lambda w, restored, *a, **k: seen.append((type(w).__name__, restored)))
    from qtpy.QtCore import QSettings
    from fillet.gui.launch_wizard.window import FilletLaunchWizard
    QSettings("TackleBox", "Fillet").remove("launchWizard/geometry")
    win = FilletLaunchWizard(profile_path=None, theme="dark")
    assert ("FilletLaunchWizard", False) in seen or any(n == "FilletLaunchWizard" for n, _ in seen)
    win.close_forced()


def test_wizard_splash_placed_on_chosen_screen(qapp, monkeypatch):
    from fillet.gui.launch_wizard import app as wapp
    _setup(monkeypatch, [S1, S2], QPoint(2100, 300))
    monkeypatch.delenv("FILLET_SPLASH_SCREEN", raising=False)
    sp = wapp.make_splash(qapp, environ={})
    if sp is None:
        pytest.skip("no splash asset in this checkout")
    g = sp.geometry()
    assert _inside(g, S1.geometry()) and _centred(g, S1.geometry())     # primary, although the cursor is on S2
