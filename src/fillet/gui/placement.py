"""Keep every secondary window (help, explainer, glossary, dialogs) fully on a visible screen.

Two layers:

* pure rectangle helpers (``clamp_rect``, ``center_over``, ``beside_or_center``) that work on ``QRect`` only, so they are
  easy to test with any screen size;
* widget helpers (``place_help_window``, ``ensure_on_screen``) and an application-wide guard (``install_window_guard``)
  that re-checks every dialog / tool window when it is shown and pulls it back inside the visible area of the screen that
  holds its parent window (multi-monitor aware).  A window larger than the screen is shrunk to fit.

All screen lookups go through :func:`available_geometry`, which is the one function tests patch to simulate a small screen.
The screens themselves are the REAL monitors from :mod:`fillet.gui.monitors` (not Qt's screen list, which on remote /
Xinerama displays can be one wide screen with an unused gap between the panels).
"""
from __future__ import annotations

import os as _os
import weakref as _weakref
from typing import Optional

from qtpy.QtCore import QEvent, QObject, QPoint, QRect, QSize, Qt, QTimer
from qtpy.QtGui import QGuiApplication
from qtpy.QtWidgets import QApplication, QMainWindow, QWidget

from . import monitors as _monitors
from .launch_wizard import assets as _wizard_assets

MARGIN = 8            # keep this many pixels between a window and the screen edge when it had to be shrunk
GAP = 10              # gap between a help window and the main window when placed beside it


# ── screen lookup ──────────────────────────────────────────────────────────────────────────────────────────────────

def _screen_rects() -> list:
    """Available geometry of every real monitor, primary first (the one function tests patch to simulate monitors)."""
    return [m.availableGeometry() for m in _qt_screens()]


def pick_screen_rect(frame: QRect, rects: list) -> Optional[QRect]:
    """The screen rectangle holding most of ``frame`` (a window spanning two monitors or partly off-screen still maps to
    one screen); when it overlaps none, the nearest one by centre distance.  ``rects[0]`` wins ties."""
    if not rects:
        return None
    best, best_area = None, 0
    for r in rects:
        i = r.intersected(frame)
        area = max(0, i.width()) * max(0, i.height()) if not i.isEmpty() else 0
        if area > best_area:
            best, best_area = r, area
    if best is not None:
        return best
    c = frame.center()
    return min(rects, key=lambda r: (r.center().x() - c.x()) ** 2 + (r.center().y() - c.y()) ** 2)


def available_geometry(ref=None) -> QRect:
    """Usable area (task bars excluded) of the monitor holding ``ref`` (a widget, a QPoint or a QRect; None = primary).
    Never the unused gap between monitors."""
    try:
        rects = _screen_rects()
        if not rects:
            return QRect(0, 0, 1280, 800)
        if isinstance(ref, QWidget):
            win = ref.window()
            frame = win.frameGeometry() if win.isVisible() else QRect(win.geometry())
            return pick_screen_rect(frame, rects) or rects[0]
        if isinstance(ref, QRect):
            return pick_screen_rect(ref, rects) or rects[0]
        if isinstance(ref, QPoint):
            return pick_screen_rect(QRect(ref, QSize(1, 1)), rects) or rects[0]
        return rects[0]
    except Exception:       # pragma: no cover - never let placement break a window
        return QRect(0, 0, 1280, 800)


# ── pure rectangle helpers ─────────────────────────────────────────────────────────────────────────────────────────

def clamp_rect(rect: QRect, avail: QRect, margin: int = 0) -> QRect:
    """``rect`` moved (and, when larger than ``avail``, shrunk) so that it lies completely inside ``avail``."""
    w = min(rect.width(), max(1, avail.width() - 2 * margin))
    h = min(rect.height(), max(1, avail.height() - 2 * margin))
    x = max(avail.left() + margin, min(rect.x(), avail.right() - margin - w + 1))
    y = max(avail.top() + margin, min(rect.y(), avail.bottom() - margin - h + 1))
    return QRect(x, y, w, h)


def center_over(size: QSize, over: QRect) -> QRect:
    """A rectangle of ``size`` centred on ``over``."""
    return QRect(over.center().x() - size.width() // 2, over.center().y() - size.height() // 2, size.width(), size.height())


def beside_or_center(size: QSize, main: QRect, avail: QRect, gap: int = GAP) -> QRect:
    """Next to ``main`` (right side first, then left) when the whole window fits there; otherwise centred over ``main``.
    The result is always clamped into ``avail``."""
    w, h = size.width(), size.height()
    if main.right() + gap + w <= avail.right() + 1:
        r = QRect(main.right() + gap, main.top(), w, h)
    elif main.left() - gap - w >= avail.left():
        r = QRect(main.left() - gap - w, main.top(), w, h)
    else:
        r = center_over(size, main)
    return clamp_rect(r, avail, 0)


# ── widget helpers ─────────────────────────────────────────────────────────────────────────────────────────────────

def _frame_extra(w: QWidget) -> QSize:
    fg, g = w.frameGeometry(), w.geometry()
    return QSize(max(0, fg.width() - g.width()), max(0, fg.height() - g.height()))


def _frame_rect(w: QWidget) -> QRect:
    """Outer rectangle of ``w`` (frame included once the window is mapped; client rect otherwise)."""
    fg = w.frameGeometry()
    return fg if fg.isValid() and fg.width() >= w.width() else QRect(w.pos(), w.size())


def _apply(w: QWidget, target: QRect) -> None:
    """Resize/move ``w`` so that its OUTER frame equals ``target``."""
    extra = _frame_extra(w)
    new_w, new_h = max(1, target.width() - extra.width()), max(1, target.height() - extra.height())
    if (new_w, new_h) != (w.width(), w.height()):
        w.resize(new_w, new_h)
    w.move(target.x(), target.y())


def reference_window(w: QWidget) -> Optional[QWidget]:
    """The main application window that ``w`` belongs to (its parent chain, else the active/first visible main window)."""
    p = w.parentWidget()
    while p is not None:
        top = p.window()
        if top is not w:
            return top
        p = p.parentWidget()
    app = QApplication.instance()
    if app is None:
        return None
    act = app.activeWindow()
    if act is not None and act is not w:
        return act
    for cand in app.topLevelWidgets():
        if isinstance(cand, QMainWindow) and cand.isVisible() and cand is not w:
            return cand
    return None


def ensure_on_screen(w: QWidget, ref: Optional[QWidget] = None) -> bool:
    """Pull ``w`` fully onto the visible screen. Returns True when it had to move or shrink.

    The screen is the one holding the reference (main) window, so a help window never ends on another monitor than the
    window it belongs to; with no reference window, the screen holding ``w`` itself."""
    ref = ref if ref is not None else reference_window(w)
    avail = available_geometry(ref if ref is not None and ref.isVisible() else w)
    cur = _frame_rect(w)
    want = clamp_rect(cur, avail, 0)
    if want == cur:
        return False
    _apply(w, want)
    return True


def place_help_window(w: QWidget, ref: Optional[QWidget] = None, beside: bool = True) -> QRect:
    """Place a help window: beside the reference window when it fits entirely, otherwise centred over it, always inside
    the visible screen (shrinking the window when it is larger than the screen).  Returns the final outer rectangle."""
    ref = ref if ref is not None else reference_window(w)
    avail = available_geometry(ref if ref is not None else w)
    extra = _frame_extra(w)
    size = QSize(min(w.width() + extra.width(), avail.width() - 2 * MARGIN),
                 min(w.height() + extra.height(), avail.height() - 2 * MARGIN))
    if ref is not None and ref.isVisible():
        main = ref.frameGeometry()
        r = beside_or_center(size, main, avail) if beside else center_over(size, main)
    else:
        r = center_over(size, avail)
    r = clamp_rect(r, avail, 0)
    _apply(w, r)
    return r


def default_help_size(avail: QRect, fraction: float = 0.70, preferred: Optional[QSize] = None,
                      minimum: QSize = QSize(560, 360)) -> QSize:
    """~``fraction`` of the screen, capped at ``preferred`` (when given), at least ``minimum``, never above the screen."""
    w, h = int(avail.width() * fraction), int(avail.height() * fraction)
    if preferred is not None:
        w, h = min(w, preferred.width()), min(h, preferred.height())
    w, h = max(w, minimum.width()), max(h, minimum.height())
    return QSize(min(w, max(1, avail.width() - 2 * MARGIN)), min(h, max(1, avail.height() - 2 * MARGIN)))


def center_on_screen_of(w: QWidget, ref: Optional[QWidget] = None, fraction: float = 0.70,
                        preferred: Optional[QSize] = None) -> QRect:
    """Size ``w`` sensibly and centre it on the screen holding ``ref`` (the main window; the primary screen when there is
    no visible reference), fully inside that screen's available geometry.  Returns the final outer rectangle."""
    ref = ref if ref is not None else reference_window(w)
    avail = available_geometry(ref if ref is not None and ref.isVisible() else None)
    size = default_help_size(avail, fraction, preferred)
    r = clamp_rect(center_over(size, avail), avail, 0)
    _apply(w, r)
    return r


# ── application-wide guard ─────────────────────────────────────────────────────────────────────────────────────────

_SKIP_TYPES = (Qt.ToolTip, Qt.Popup, Qt.SplashScreen, Qt.Sheet)
_GUARD_ATTR = "_fillet_window_guard"


def _guardable(w: QWidget) -> bool:
    if not w.isWindow():
        return False
    t = w.windowType()
    if any(t == s for s in _SKIP_TYPES):
        return False
    if t in (Qt.Dialog, Qt.Tool):
        return True
    return t == Qt.Window and w.parentWidget() is not None and not isinstance(w, QMainWindow)


def correct_if_needed(w: QWidget) -> bool:
    """The guard's correction. A window the user put on another monitor stays there:

    * entirely inside some screen's available area: left alone;
    * partly outside, but touching a screen: clamped onto THAT screen (the one it overlaps most), not the main window's;
    * entirely off every screen: pulled onto the reference window's screen (:func:`ensure_on_screen`).

    Returns True when the window was moved or shrunk."""
    screens = _screen_rects()
    if not screens:
        return ensure_on_screen(w)
    cur = _frame_rect(w)
    best, best_area = None, 0
    for avail in screens:
        if avail.contains(cur):
            return False
        inter = avail.intersected(cur)
        area = max(0, inter.width()) * max(0, inter.height()) if inter.isValid() else 0
        if area > best_area:
            best, best_area = avail, area
    if best is None:                                  # entirely off every screen
        return ensure_on_screen(w)
    want = clamp_rect(cur, best, 0)
    if want == cur:
        return False
    _apply(w, want)
    return True


class WindowGuard(QObject):
    """Application event filter: a dialog / tool window that is off the visible screens is pulled back right after it is shown
    (a window the user moved to another monitor is never pulled to the main window's monitor; see :func:`correct_if_needed`)."""

    def eventFilter(self, obj, ev):       # noqa: N802
        try:
            if ev.type() == QEvent.Show and isinstance(obj, QWidget) and not ev.spontaneous() and _guardable(obj):
                correct_if_needed(obj)
                QTimer.singleShot(0, lambda o=obj: self._later(o))      # show_near() style code moves it after show()
        except Exception:     # pragma: no cover - a placement problem must never break the GUI
            pass
        return False

    @staticmethod
    def _later(w) -> None:
        try:
            if w.isVisible():
                correct_if_needed(w)
        except RuntimeError:      # widget already deleted
            pass


def install_window_guard(app: Optional[QApplication] = None) -> Optional[WindowGuard]:
    """Install the guard once per QApplication (idempotent)."""
    app = app or QApplication.instance()
    if app is None:
        return None
    g = getattr(app, _GUARD_ATTR, None)
    if g is None:
        g = WindowGuard(app)
        app.installEventFilter(g)
        setattr(app, _GUARD_ATTR, g)
    return g


# ── start-up placement (splash, first show of the main window and of the wizard) ───────────────────────────────────────
#
# Qt reports logical (device-independent) pixels for every screen geometry and for widget sizes, so a screen with a
# different devicePixelRatio / scale factor needs no extra arithmetic here: the rectangles below are already comparable.
# ``_qt_screens`` and ``_cursor_pos`` are the only two functions that touch the live display; tests patch them.

ENV_SPLASH_SCREEN = "FILLET_SPLASH_SCREEN"
SPLASH_POLICIES = ("cursor", "primary", "largest")
DEFAULT_SPLASH_POLICY = "primary"       # the splash: dead centre on the primary monitor
DEFAULT_WINDOW_POLICY = "cursor"        # the first window: the monitor being loaded onto (the one under the mouse)
SPLASH_DISPLAY_MS = _wizard_assets.SPLASH_MS                     # how long the splash stays up (single definition: assets)
SPLASH_SCREEN_FRACTION = _wizard_assets.SPLASH_SCREEN_FRACTION   # splash box = this fraction of the monitor
SPLASH_MIN_BOX = (320, 200)


def splash_screen_policy(environ=None, default: str = DEFAULT_SPLASH_POLICY) -> str:
    """``FILLET_SPLASH_SCREEN`` = primary (default for the splash), cursor (the monitor under the mouse at launch) or
    largest (biggest available area).  Anything else falls back to ``default``."""
    env = environ if environ is not None else _os.environ
    val = str(env.get(ENV_SPLASH_SCREEN, "")).strip().lower()
    return val if val in SPLASH_POLICIES else default


def window_screen_policy(environ=None) -> str:
    """Policy for the first main / wizard / log windows: ``FILLET_SPLASH_SCREEN`` when set, else the cursor's monitor."""
    return splash_screen_policy(environ, DEFAULT_WINDOW_POLICY)


def _qt_screens() -> list:
    """Live monitors (objects with ``geometry()`` / ``availableGeometry()``), primary first; re-read (2 s cache) so a
    monitor added or removed at runtime is honoured.  Real monitors, not Qt's screen list."""
    try:
        return list(_monitors.monitors())
    except Exception:       # pragma: no cover - no display
        return []


def _cursor_pos() -> Optional[QPoint]:
    """Global cursor position, or None when there is none (headless / offscreen / remote display without a pointer)."""
    try:
        from qtpy.QtGui import QCursor
        return QCursor.pos()
    except Exception:       # pragma: no cover
        return None


def pick_target_screen(policy: str, screens: list, cursor: Optional[QPoint]):
    """Choose the monitor (an object with ``geometry()`` / ``availableGeometry()``, primary first) for ``policy``.
    A ``cursor`` that is None or lies on no monitor (including the unused gap) falls back to the primary monitor.
    None when there are no monitors."""
    if not screens:
        return None
    if policy == "largest":
        return max(screens, key=lambda s: s.availableGeometry().width() * s.availableGeometry().height())
    if policy == "primary":
        return screens[0]
    if cursor is not None:
        for s in screens:
            if s.geometry().contains(cursor):
                return s
    return screens[0]


def target_screen(policy: Optional[str] = None, environ=None):
    """The live monitor for ``policy`` (default for windows: the monitor under the cursor, unless FILLET_SPLASH_SCREEN is
    set); None without any monitor."""
    return pick_target_screen(policy or window_screen_policy(environ), _qt_screens(), _cursor_pos())


def target_available_rect(policy: Optional[str] = None, environ=None) -> QRect:
    s = target_screen(policy, environ)
    return s.availableGeometry() if s is not None else QRect(0, 0, 1280, 800)


def centered_rect(size: QSize, avail: QRect) -> QRect:
    """``size`` centred on ``avail`` and completely inside it (shrunk when larger)."""
    w, h = min(size.width(), avail.width()), min(size.height(), avail.height())
    return QRect(avail.x() + (avail.width() - w) // 2, avail.y() + (avail.height() - h) // 2, w, h)


def splash_target_screen(environ=None):
    """The monitor the splash is centred on: the primary monitor unless FILLET_SPLASH_SCREEN says cursor or largest."""
    return target_screen(splash_screen_policy(environ), environ)


_active_splash: list = []       # weak reference to the most recently placed splash (the log window keeps clear of it)


def splash_box(policy: Optional[str] = None, environ=None) -> QSize:
    """Size of the splash picture box: ``SPLASH_SCREEN_FRACTION`` of the target MONITOR (full rectangle, not the virtual
    desktop and not the task-bar-reduced area).  Computed once, before the splash is created."""
    s = target_screen(policy or splash_screen_policy(environ), environ)
    if s is None:
        return QSize(540, 340)
    g = s.geometry()
    return QSize(max(SPLASH_MIN_BOX[0], int(g.width() * SPLASH_SCREEN_FRACTION)),
                 max(SPLASH_MIN_BOX[1], int(g.height() * SPLASH_SCREEN_FRACTION)))


def _centre_frame_on(w: QWidget, avail: QRect) -> QRect:
    """Move ``w`` so the centre of its *final* outer frame equals the centre of ``avail`` (size is read from the live
    frame, so it is right after show() and after any size change, in logical pixels)."""
    fr = w.frameGeometry() if w.isVisible() else QRect(w.pos(), w.size())
    fw, fh = fr.width(), fr.height()
    if fw <= 0 or fh <= 0:
        sz = w.size() if w.size().isValid() else w.sizeHint()
        fw, fh = sz.width(), sz.height()
    x = max(avail.x(), avail.x() + (avail.width() - fw) // 2)     # never start left/above the monitor
    y = max(avail.y(), avail.y() + (avail.height() - fh) // 2)
    w.move(x, y)
    return QRect(x, y, fw, fh)


def place_splash(splash: QWidget, policy: Optional[str] = None, environ=None) -> QRect:
    """Centre a splash dead-centre on the target monitor's FULL rectangle (the splash is a picture: the task bar does not
    matter; primary monitor by default).  Call before ``show()`` and :func:`keep_splash_centred` right after it; the
    size is never changed here."""
    screen = target_screen(policy or splash_screen_policy(environ), environ)
    area = screen.geometry() if screen is not None else QRect(0, 0, 1280, 800)
    try:        # make the native window belong to the Qt screen under the monitor, so its size is scaled by that ratio
        handle = splash.windowHandle()
        if handle is None and screen is not None:
            splash.winId()
            handle = splash.windowHandle()
        qs = QGuiApplication.screenAt(area.center()) if screen is not None else None
        if handle is not None and qs is not None and handle.screen() is not qs:
            handle.setScreen(qs)
    except Exception:       # noqa: BLE001 - mocked monitors / no native window
        pass
    try:
        _active_splash[:] = [_weakref.ref(splash)]
    except TypeError:       # pragma: no cover
        pass
    return _centre_frame_on(splash, area)


def keep_splash_centred(splash: QWidget, policy: Optional[str] = None, environ=None,
                        delays=(0, 60, 200, 500, 1200)) -> None:
    """Re-centre the splash now (call after ``show()``) and again at a few later moments, so a size change, a
    window-manager adjustment or a screen-scale change during the first paint cannot leave it off-centre.  Only ``move``
    is used (never a resize), so the splash cannot change size or jump to another monitor."""
    def _again() -> None:
        try:
            if splash is not None and splash.isVisible():
                place_splash(splash, policy, environ)
        except RuntimeError:        # the splash was already deleted
            pass
    _again()
    for ms in delays:
        QTimer.singleShot(int(ms), _again)


# ── the terminal-log window ────────────────────────────────────────────────────────────────────────────────────────────

def _visible_splash_rect() -> Optional[QRect]:
    """Outer rectangle of the splash while it is still on screen, else None."""
    try:
        sp = _active_splash[0]() if _active_splash else None
        if sp is not None and sp.isVisible():
            return QRect(sp.frameGeometry())
    except Exception:       # noqa: BLE001 - deleted widget
        pass
    return None


def lower_left_rect(size: QSize, mon_rect: QRect, margin: int = MARGIN) -> QRect:
    """``size`` in the lower-left corner of ``mon_rect`` (shrunk when larger), fully inside it."""
    w = min(size.width(), max(1, mon_rect.width() - 2 * margin))
    h = min(size.height(), max(1, mon_rect.height() - 2 * margin))
    return QRect(mon_rect.left() + margin, mon_rect.bottom() + 1 - margin - h, w, h)


def place_log_window(w: QWidget, policy: Optional[str] = None, environ=None) -> QRect:
    """Place the terminal-log window deliberately: lower-left corner of the PRIMARY monitor's usable area, fully inside
    it, so it does not sit over the splash (dead-centre) or over a main window centred on that monitor's middle."""
    screen = target_screen(policy or splash_screen_policy(environ), environ)
    avail = screen.availableGeometry() if screen is not None else QRect(0, 0, 1280, 800)
    extra = _frame_extra(w)
    size = QSize(w.width() + extra.width(), w.height() + extra.height())
    r = lower_left_rect(size, avail)
    sp = _visible_splash_rect()
    if sp is not None and r.intersects(sp):         # splash still up: narrow (or shorten) the log window to clear it
        narrow = sp.left() - MARGIN - r.left()
        short = r.bottom() - (sp.bottom() + MARGIN)
        if narrow >= max(1, w.minimumWidth()):
            r.setWidth(narrow)
        elif short >= max(1, w.minimumHeight()):
            r.setTop(sp.bottom() + MARGIN + 1)
    _apply(w, r)
    return r


def place_on_first_show(w: QWidget, restored: bool, policy: Optional[str] = None, environ=None) -> QRect:
    """First-show placement of a top-level window.

    * not restored from saved geometry: shrink to fit and centre on the target monitor's available area (default: the
      monitor under the cursor, else the primary one);
    * restored: leave it alone unless it lies entirely off every monitor, then centre it on the target monitor.
    Returns the outer rectangle the window ends up with."""
    avail = target_available_rect(policy, environ)
    cur = _frame_rect(w)
    if restored:
        rects = _screen_rects()
        if not rects or any(not r.intersected(cur).isEmpty() for r in rects):
            return cur
    r = centered_rect(QSize(cur.width(), cur.height()), avail)
    _apply(w, r)
    return r
