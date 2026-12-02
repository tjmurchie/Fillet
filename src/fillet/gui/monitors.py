"""Real monitor layout, independent of how Qt groups the screens.

Remote-desktop and Xinerama set-ups often present several physical monitors to Qt as ONE big screen (for example
5760x1080 with an unused strip between two 1920x1080 panels).  Every "centre on the screen" calculation based on Qt's screen
list then lands in the gap.  This module asks the X server directly and returns one :class:`Monitor` per real panel.

Detection order (X is queried only on the ``xcb`` platform; everything is wrapped so a failure falls through):

a. RandR monitors (libXrandr ``XRRGetMonitors``) when the server reports more than one -- only consulted when Qt itself
   shows a single screen (when Qt already shows several screens Qt's list is the truth it places windows in);
b. Xinerama screens (libXinerama) when more than one, same condition;
c. Qt's own screen list when it has more than one screen;
d. LAST RESORT: a single very wide Qt screen (width > 2.5 x height) with no X information is split into
   ``round(width / (height * 16/9))`` equal panels and the panel under the cursor is taken as primary;
e. the single Qt screen.

The primary monitor is the one the server flags primary (RandR), else Xinerama screen 0, else the monitor holding (0, 0),
else the left-top-most one.  The list is returned primary first.  Coordinates are Qt logical pixels.
"""
from __future__ import annotations

import ctypes
import ctypes.util
import time
from ctypes import POINTER, Structure, byref, c_char_p, c_int, c_short, c_ulong, c_void_p
from dataclasses import dataclass
from typing import Callable, List, Optional, Sequence, Tuple

from qtpy.QtCore import QPoint, QRect
from qtpy.QtGui import QGuiApplication

CACHE_SECONDS = 2.0
WIDE_RATIO = 2.5
FALLBACK_RECT = QRect(0, 0, 1280, 800)


@dataclass
class Monitor:
    rect: QRect
    primary: bool = False
    name: str = ""
    source: str = ""
    avail: Optional[QRect] = None       # usable area (panels / task bars excluded); None = the whole rect

    def geometry(self) -> QRect:
        return QRect(self.rect)

    def availableGeometry(self) -> QRect:     # noqa: N802 - mirrors QScreen so callers can treat both alike
        return QRect(self.avail if self.avail is not None else self.rect)

    def __repr__(self) -> str:
        r = self.rect
        return "Monitor(%r, (%d,%d %dx%d), primary=%s, source=%s)" % (self.name, r.x(), r.y(), r.width(), r.height(),
                                                                   self.primary, self.source)


# ── X11 structures (as in the working fillet_x11_monitors.py probe) ────────────────────────────────────────────────

class XRRMonitorInfo(Structure):
    _fields_ = [("name", c_ulong), ("primary", c_int), ("automatic", c_int), ("noutput", c_int),
                ("x", c_int), ("y", c_int), ("width", c_int), ("height", c_int),
                ("mwidth", c_int), ("mheight", c_int), ("outputs", c_void_p)]


class XineramaScreenInfo(Structure):
    _fields_ = [("screen_number", c_int), ("x_org", c_short), ("y_org", c_short),
                ("width", c_short), ("height", c_short)]


def _load_lib(name: str):
    try:
        path = ctypes.util.find_library(name)
        return ctypes.CDLL(path) if path else None
    except Exception:       # noqa: BLE001
        return None


def _platform_name() -> str:
    try:
        app = QGuiApplication.instance()
        return str(QGuiApplication.platformName()) if app is not None else ""
    except Exception:       # noqa: BLE001
        return ""


class _XQuery:
    """Open the display once, run the RandR / Xinerama queries, always close it.  Returns raw tuples (physical pixels):
    ``randr`` = [(name, primary, x, y, w, h)], ``xinerama`` = [(number, x, y, w, h)]."""

    def __init__(self) -> None:
        self.randr: List[Tuple[str, bool, int, int, int, int]] = []
        self.xinerama: List[Tuple[int, int, int, int, int]] = []


def _query_x() -> Optional[_XQuery]:
    """Raw X server monitor data, or None (not xcb, no libX11, display cannot be opened, any error)."""
    try:
        if _platform_name() != "xcb":
            return None
        x11 = _load_lib("X11")
        if x11 is None:
            return None
        x11.XOpenDisplay.restype = c_void_p
        x11.XOpenDisplay.argtypes = [c_char_p]
        x11.XCloseDisplay.argtypes = [c_void_p]
        x11.XDefaultRootWindow.restype = c_ulong
        x11.XDefaultRootWindow.argtypes = [c_void_p]
        x11.XGetAtomName.restype = c_void_p
        x11.XGetAtomName.argtypes = [c_void_p, c_ulong]
        x11.XFree.argtypes = [c_void_p]
        dpy = x11.XOpenDisplay(None)
        if not dpy:
            return None
        out = _XQuery()
        try:
            try:
                _read_randr(x11, dpy, out)
            except Exception:       # noqa: BLE001
                out.randr = []
            try:
                _read_xinerama(x11, dpy, out)
            except Exception:       # noqa: BLE001
                out.xinerama = []
        finally:
            try:
                x11.XCloseDisplay(dpy)
            except Exception:       # noqa: BLE001  # pragma: no cover
                pass
        return out
    except Exception:       # noqa: BLE001
        return None


def _read_randr(x11, dpy, out: _XQuery) -> None:
    xr = _load_lib("Xrandr")
    if xr is None or not hasattr(xr, "XRRGetMonitors"):
        return
    xr.XRRGetMonitors.restype = POINTER(XRRMonitorInfo)
    xr.XRRGetMonitors.argtypes = [c_void_p, c_ulong, c_int, POINTER(c_int)]
    xr.XRRFreeMonitors.argtypes = [POINTER(XRRMonitorInfo)]
    root = x11.XDefaultRootWindow(dpy)
    n = c_int(0)
    arr = xr.XRRGetMonitors(dpy, root, 1, byref(n))
    if not arr:
        return
    try:
        for i in range(max(0, n.value)):
            m = arr[i]
            label = ""
            nm = x11.XGetAtomName(dpy, m.name)
            if nm:
                try:
                    label = ctypes.string_at(nm).decode(errors="replace")
                finally:
                    x11.XFree(nm)
            out.randr.append((label, bool(m.primary), int(m.x), int(m.y), int(m.width), int(m.height)))
    finally:
        xr.XRRFreeMonitors(arr)


def _read_xinerama(x11, dpy, out: _XQuery) -> None:
    xi = _load_lib("Xinerama")
    if xi is None:
        return
    xi.XineramaIsActive.argtypes = [c_void_p]
    xi.XineramaQueryScreens.restype = POINTER(XineramaScreenInfo)
    xi.XineramaQueryScreens.argtypes = [c_void_p, POINTER(c_int)]
    if not xi.XineramaIsActive(dpy):
        return
    n = c_int(0)
    arr = xi.XineramaQueryScreens(dpy, byref(n))
    if not arr:
        return
    try:
        for i in range(max(0, n.value)):
            s = arr[i]
            out.xinerama.append((int(s.screen_number), int(s.x_org), int(s.y_org), int(s.width), int(s.height)))
    finally:
        x11.XFree(ctypes.cast(arr, c_void_p))


# ── Qt side (the only other live-display seams; tests patch these) ─────────────────────────────────────────────────

@dataclass
class QtScreenInfo:
    name: str
    geometry: QRect
    available: QRect
    dpr: float
    primary: bool


def _qt_screen_infos() -> List[QtScreenInfo]:
    out: List[QtScreenInfo] = []
    try:
        if QGuiApplication.instance() is None:
            return out
        prim = QGuiApplication.primaryScreen()
        screens = list(QGuiApplication.screens())
        if prim is not None and prim in screens:
            screens.remove(prim)
            screens.insert(0, prim)
        for s in screens:
            out.append(QtScreenInfo(str(s.name()), QRect(s.geometry()), QRect(s.availableGeometry()),
                                    float(s.devicePixelRatio() or 1.0), s is prim))
    except Exception:       # noqa: BLE001
        return []
    return out


def _cursor_pos() -> Optional[QPoint]:
    try:
        from qtpy.QtGui import QCursor
        return QCursor.pos()
    except Exception:       # noqa: BLE001  # pragma: no cover
        return None


# ── assembling the monitor list ────────────────────────────────────────────────────────────────────────────────────

def _scaled(x: int, y: int, w: int, h: int, scale: float) -> QRect:
    if abs(scale - 1.0) < 1e-6:
        return QRect(x, y, w, h)
    return QRect(int(round(x / scale)), int(round(y / scale)), int(round(w / scale)), int(round(h / scale)))


def _choose_primary(rects: Sequence[QRect], flagged: Optional[int] = None, zero: Optional[int] = None) -> int:
    """Index of the primary monitor: the server-flagged one, else the Xinerama screen 0, else the one holding (0, 0),
    else the left-top-most."""
    n = len(rects)
    if flagged is not None and 0 <= flagged < n:
        return flagged
    if zero is not None and 0 <= zero < n:
        return zero
    for i, r in enumerate(rects):
        if r.contains(QPoint(0, 0)):
            return i
    return min(range(n), key=lambda i: (rects[i].x(), rects[i].y()))


def _make_list(rects: Sequence[QRect], names: Sequence[str], primary: int, source: str,
               virtual_avail: Optional[QRect]) -> List[Monitor]:
    """Monitors primary first; the usable area is the monitor rect intersected with Qt's available area of the virtual
    screen (so task bars are honoured) but never larger than the monitor itself (so the gap is never included)."""
    out = []
    for i, r in enumerate(rects):
        avail = QRect(r)
        if virtual_avail is not None:
            inter = r.intersected(virtual_avail)
            if not inter.isEmpty():
                avail = inter
        out.append(Monitor(QRect(r), i == primary, names[i], source, avail))
    out.sort(key=lambda m: (not m.primary, m.rect.x(), m.rect.y()))
    return out


def _virtual_avail(qt: Sequence[QtScreenInfo]) -> Optional[QRect]:
    """Available area of the screens Qt knows, united (None without Qt screens)."""
    if not qt:
        return None
    u = QRect(qt[0].available)
    for s in qt[1:]:
        u = u.united(s.available)
    return u


def _valid(w: int, h: int) -> bool:
    return w > 0 and h > 0


def _from_x(x: _XQuery, qt: Sequence[QtScreenInfo]) -> List[Monitor]:
    scale = qt[0].dpr if len(qt) == 1 and qt[0].dpr > 0 else 1.0
    vavail = _virtual_avail(qt)
    rr = [m for m in x.randr if _valid(m[4], m[5])]
    if len(rr) > 1:
        rects = [_scaled(m[2], m[3], m[4], m[5], scale) for m in rr]
        flagged = next((i for i, m in enumerate(rr) if m[1]), None)
        names = [m[0] or "monitor%d" % i for i, m in enumerate(rr)]
        return _make_list(rects, names, _choose_primary(rects, flagged), "randr", vavail)
    xi = [s for s in x.xinerama if _valid(s[3], s[4])]
    if len(xi) > 1:
        rects = [_scaled(s[1], s[2], s[3], s[4], scale) for s in xi]
        zero = next((i for i, s in enumerate(xi) if s[0] == 0), None)
        names = ["xinerama%d" % s[0] for s in xi]
        return _make_list(rects, names, _choose_primary(rects, None, zero), "xinerama", vavail)
    return []


def _from_qt_multi(qt: Sequence[QtScreenInfo]) -> List[Monitor]:
    out = []
    for s in qt:
        out.append(Monitor(QRect(s.geometry), s.primary, s.name, "qt", QRect(s.available)))
    out.sort(key=lambda m: not m.primary)        # stable: Qt order otherwise
    if out and not any(m.primary for m in out):
        out[0].primary = True
    return out


def _from_wide_heuristic(s: QtScreenInfo, cursor: Optional[QPoint]) -> List[Monitor]:
    """LAST RESORT: one very wide screen and no X information -> equal 16:9-ish panels; the one under the cursor is
    primary (left-most when the cursor is unknown or off every panel)."""
    g = s.geometry
    n = int(round(g.width() / (g.height() * 16.0 / 9.0)))
    if n < 2:
        return []
    panel_w = g.width() // n
    rects = [QRect(g.x() + i * panel_w, g.y(), panel_w if i < n - 1 else g.width() - panel_w * (n - 1), g.height())
             for i in range(n)]
    primary = 0
    if cursor is not None:
        for i, r in enumerate(rects):
            if r.contains(cursor):
                primary = i
                break
    return _make_list(rects, ["panel%d" % i for i in range(n)], primary, "heuristic", s.available)


def _detect() -> List[Monitor]:
    qt = _qt_screen_infos()
    if not qt:
        return []
    if len(qt) == 1:
        x = _query_x()
        if x is not None:
            found = _from_x(x, qt)
            if found:
                return found
    if len(qt) > 1:
        return _from_qt_multi(qt)
    s = qt[0]
    if s.geometry.width() > s.geometry.height() * WIDE_RATIO:
        found = _from_wide_heuristic(s, _cursor_pos())
        if found:
            return found
    return [Monitor(QRect(s.geometry), True, s.name, "qt", QRect(s.available))]


_cache: Optional[Tuple[float, List[Monitor]]] = None
_clock: Callable[[], float] = time.monotonic


def invalidate() -> None:
    """Forget the cached layout (tests; also after a screen-change signal)."""
    global _cache
    _cache = None


def monitors() -> List[Monitor]:
    """The real monitors, primary first (cached ~2 s).  Never raises; an empty list means no display at all."""
    global _cache
    now = _clock()
    if _cache is not None and now - _cache[0] < CACHE_SECONDS:
        return [Monitor(m.rect, m.primary, m.name, m.source, m.avail) for m in _cache[1]]
    try:
        found = _detect()
    except Exception:       # noqa: BLE001
        found = []
    _cache = (now, found)
    return [Monitor(m.rect, m.primary, m.name, m.source, m.avail) for m in found]


def primary_monitor() -> Optional[Monitor]:
    ms = monitors()
    for m in ms:
        if m.primary:
            return m
    return ms[0] if ms else None


def monitor_at(point: QPoint) -> Optional[Monitor]:
    """The monitor whose rectangle contains ``point``, or None (outside every monitor, including the unused gap)."""
    for m in monitors():
        if m.rect.contains(point):
            return m
    return None


def monitor_for_rect(rect: QRect) -> Optional[Monitor]:
    """The monitor holding most of ``rect``; with no overlap the nearest by centre distance; ``monitors()`` order wins
    ties (primary first).  None without monitors."""
    ms = monitors()
    if not ms:
        return None
    best, best_area = None, 0
    for m in ms:
        i = m.rect.intersected(rect)
        area = 0 if i.isEmpty() else i.width() * i.height()
        if area > best_area:
            best, best_area = m, area
    if best is not None:
        return best
    c = rect.center()
    return min(ms, key=lambda m: (m.rect.center().x() - c.x()) ** 2 + (m.rect.center().y() - c.y()) ** 2)
