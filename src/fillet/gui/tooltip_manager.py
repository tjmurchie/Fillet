"""Application-wide tooltip handling that is aware of the GUI window and the screen.

Qt's own tooltip is a single unwrapped line unless the text is rich, has no maximum width we control, and can run off the
monitor.  This module installs one event filter on the ``QApplication``.  For a ``QEvent.ToolTip`` whose text is rich,
multi-line or long it shows a custom popup instead:

* word-wrapped at a maximum width of about 420-520 px (never more than ~60 % of the window the pointer is in);
* placed near the pointer, kept inside the window when it fits there, and always inside the visible screen;
* height-capped (with a scroll bar you can reach by moving into it) when taller than the screen;
* hidden on mouse leave, mouse press, key press, wheel, window deactivation or after a long timeout;
* coloured from the active application palette (``QPalette.ToolTipBase`` / ``ToolTipText``), so every theme works.

Short plain tooltips are left to Qt unchanged.  Every window of the process benefits (main window, launch wizard, the
manual), because the filter sits on the application, not on one window.  The text of a tooltip is never changed.
"""
from __future__ import annotations

import math
from typing import Optional, Tuple

from qtpy.QtCore import QEvent, QObject, QPoint, QRect, QSize, Qt, QTimer
from qtpy.QtGui import QColor, QPalette, QTextDocument
from qtpy.QtWidgets import (
    QAbstractItemView, QApplication, QFrame, QGraphicsView, QMenu, QTabBar, QTextBrowser, QVBoxLayout, QWidget,
)

from . import placement

MAX_WIDTH = 520               # absolute upper bound of the popup width
MIN_WIDTH = 240               # never narrower than this (unless the screen is)
WINDOW_FRACTION = 0.60        # never wider than this share of the window the pointer is in
LONG_PLAIN = 90               # plain text longer than this goes to the custom popup (Qt would not wrap it)
HIDE_AFTER_MS = 30000         # long timeout
MOVE_AWAY_PX = 60             # hide when the pointer moves this far from where the tip appeared
CURSOR_DX, CURSOR_DY = 12, 22  # offset of the popup from the pointer
EDGE = 6                      # keep this far from window / screen edges
_ATTR = "_fillet_tooltip_manager"


# ── pure helpers (no widgets) ──────────────────────────────────────────────────────────────────────────────────────

def max_popup_width(window_width: int, screen_width: int) -> int:
    """Maximum popup width for a window of ``window_width`` on a screen of ``screen_width`` (all in pixels)."""
    w = min(MAX_WIDTH, max(MIN_WIDTH, int(window_width * WINDOW_FRACTION)))
    return max(120, min(w, screen_width - 2 * EDGE))


def needs_custom_popup(text: str) -> bool:
    """True for rich text, multi-line text and long plain text; short one-line plain tips stay with Qt."""
    if not text:
        return False
    t = text.strip()
    return Qt.mightBeRichText(t) or "\n" in t or len(t) > LONG_PLAIN


def place_tooltip(size: QSize, cursor: QPoint, avail: QRect, window: Optional[QRect] = None) -> QRect:
    """Where a popup of ``size`` goes: just below-right of ``cursor``, flipped above it when there is no room below, shifted
    left when it would pass the right edge, inside ``window`` when it fits there, else inside ``avail`` (the screen)."""
    area = avail
    if window is not None:
        inter = window.intersected(avail)
        if inter.width() >= size.width() + 2 * EDGE and inter.height() >= size.height() + 2 * EDGE and inter.contains(cursor):
            area = inter
    w, h = size.width(), size.height()
    x = cursor.x() + CURSOR_DX
    if x + w > area.right() - EDGE:
        x = area.right() - EDGE - w + 1
    y = cursor.y() + CURSOR_DY
    if y + h > area.bottom() - EDGE:
        above = cursor.y() - 8 - h
        y = above if above >= area.top() + EDGE else area.bottom() - EDGE - h + 1
    return _clamp_all(QRect(x, y, w, h), area, avail)


def monitor_rect_for_point(point: QPoint, rects) -> Optional[QRect]:
    """The monitor rectangle holding ``point`` (the nearest one by centre distance when the point is in the unused gap
    or outside every monitor).  ``rects`` is a sequence of QRect, one per physical monitor.  None without monitors."""
    rects = list(rects or [])
    if not rects:
        return None
    for r in rects:
        if r.contains(point):
            return QRect(r)
    return QRect(min(rects, key=lambda r: (r.center().x() - point.x()) ** 2 + (r.center().y() - point.y()) ** 2))


def place_tooltip_on_monitors(size: QSize, cursor: QPoint, rects, window: Optional[QRect] = None) -> QRect:
    """Monitor-aware placement for a display whose single Qt screen spans several physical monitors: the popup sits next
    to the pointer as in :func:`place_tooltip`, but is clamped COMPLETELY inside the rectangle of the monitor that holds
    the pointer (with the EDGE margin), so it never straddles or hops to a neighbouring monitor.  A popup larger than
    the monitor is shrunk to it."""
    mon = monitor_rect_for_point(cursor, rects)
    if mon is None:
        return place_tooltip(size, cursor, QRect(cursor.x(), cursor.y(), size.width() + 2 * EDGE, size.height() + 2 * EDGE), window)
    r = place_tooltip(size, cursor, mon, window)
    return placement.clamp_rect(r, mon, EDGE)


def _clamp_all(r: QRect, area: QRect, avail: QRect) -> QRect:
    r = placement.clamp_rect(r, area, 0)
    return placement.clamp_rect(r, avail, 0)


# ── the popup widget ───────────────────────────────────────────────────────────────────────────────────────────────

class TipPopup(QFrame):
    """Frameless, word-wrapped, optionally scrollable tooltip window."""

    def __init__(self) -> None:
        super().__init__(None, Qt.ToolTip | Qt.FramelessWindowHint)
        self.setObjectName("FilletToolTip")
        self.setAttribute(Qt.WA_ShowWithoutActivating, True)
        self.setAttribute(Qt.WA_DeleteOnClose, False)
        self._view = QTextBrowser(self)
        self._view.setFrameShape(QFrame.NoFrame)
        self._view.setOpenLinks(False)
        self._view.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self._view.document().setDocumentMargin(6)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(1, 1, 1, 1)
        lay.addWidget(self._view)
        self.scrollable = False

    def apply_palette(self) -> None:
        pal = QApplication.palette()
        base, text = pal.color(QPalette.ToolTipBase), pal.color(QPalette.ToolTipText)
        border = QColor(text)
        border.setAlpha(120)
        self.setStyleSheet(
            f"QFrame#FilletToolTip {{ background:{base.name()}; border:1px solid {border.name(QColor.HexArgb)}; }}"
            f"QTextBrowser {{ background:{base.name()}; color:{text.name()}; }}")
        p = self._view.palette()
        p.setColor(QPalette.Base, base)
        p.setColor(QPalette.Text, text)
        self._view.setPalette(p)

    def measure(self, text: str, max_w: int, max_h: int) -> QSize:
        """Lay the text out at ``max_w`` and return the popup size (height capped at ``max_h``; sets scrollability)."""
        rich = Qt.mightBeRichText(text)
        doc = QTextDocument()
        doc.setDefaultFont(QApplication.font())
        doc.setDocumentMargin(6)
        (doc.setHtml if rich else doc.setPlainText)(text)
        inner = max_w - 2
        doc.setTextWidth(inner)
        width = min(inner, int(math.ceil(doc.idealWidth())) + 2)
        doc.setTextWidth(width)
        height = int(math.ceil(doc.size().height())) + 2
        self.scrollable = height + 2 > max_h
        if self.scrollable:
            height = max_h - 2
            width = min(inner, width + 16)
        (self._view.setHtml if rich else self._view.setPlainText)(text)
        self._view.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded if self.scrollable else Qt.ScrollBarAlwaysOff)
        self._view.document().setTextWidth(width)
        self.setAttribute(Qt.WA_TransparentForMouseEvents, not self.scrollable)
        size = QSize(width + 2, height + 2)
        self.setFixedSize(size)
        return size

    def leaveEvent(self, ev) -> None:      # noqa: N802
        if self.scrollable:
            self.hide()
        super().leaveEvent(ev)


# ── the manager ────────────────────────────────────────────────────────────────────────────────────────────────────

class TooltipManager(QObject):
    """Installed once on the QApplication (see :func:`install_tooltip_manager`)."""

    def __init__(self, parent: Optional[QObject] = None) -> None:
        super().__init__(parent)
        self._tip: Optional[TipPopup] = None
        self._source: Optional[QWidget] = None
        self._origin = QPoint()
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.timeout.connect(self.hide)
        self.last_rect: Optional[QRect] = None     # outer rectangle of the last popup shown (tests, screenshots)

    # -- text lookup -------------------------------------------------------------------------------------------------
    @staticmethod
    def text_for(obj: QObject, ev) -> str:
        at = getattr(obj, "fillet_tooltip_at", None)       # position-dependent text (e.g. one spider spoke)
        if callable(at):
            try:
                return str(at(ev.pos()) or "")
            except Exception:
                return ""
        fn = getattr(obj, "fillet_tooltip_text", None)
        if callable(fn):
            try:
                return str(fn() or "")
            except Exception:
                return ""
        try:
            if isinstance(obj, QMenu):
                act = obj.actionAt(ev.pos())
                return act.toolTip() if act is not None else ""
            if isinstance(obj, QTabBar):
                i = obj.tabAt(ev.pos())
                return obj.tabToolTip(i) if i >= 0 else ""
            view = obj.parent() if isinstance(obj.parent(), QAbstractItemView) else None
            if view is not None and view.viewport() is obj:
                idx = view.indexAt(ev.pos())
                if idx.isValid():
                    return str(idx.data(Qt.ToolTipRole) or "")
                return ""
            txt = obj.toolTip() if hasattr(obj, "toolTip") else ""
            if txt:
                return txt
            gv = obj.parent() if isinstance(obj.parent(), QGraphicsView) else None
            if gv is not None and gv.viewport() is obj:
                it = gv.itemAt(ev.pos())
                while it is not None:
                    tip = it.toolTip()
                    if tip:
                        return tip
                    it = it.parentItem()
        except Exception:
            return ""
        return ""

    # -- show / hide -------------------------------------------------------------------------------------------------
    def show_tip(self, text: str, global_pos: QPoint, source: Optional[QWidget] = None) -> QRect:
        """Show the popup now (used by the event filter and by tests). Returns its outer rectangle."""
        try:
            from .theme_sync import remap_stylesheet
            text = remap_stylesheet(text) if "#" in text else text
        except Exception:
            pass
        win = source.window() if source is not None else QApplication.activeWindow()
        wrect = win.frameGeometry() if win is not None and win.isVisible() else None
        mon_rects = _monitor_rects()
        avail = (monitor_rect_for_point(global_pos, mon_rects) if mon_rects else None) or placement.available_geometry(global_pos)
        if self._tip is None:
            self._tip = TipPopup()
        tip = self._tip
        tip.apply_palette()
        max_w = max_popup_width(wrect.width() if wrect is not None else avail.width(), avail.width())
        size = tip.measure(text, max_w, avail.height() - 2 * EDGE)
        rect = place_tooltip_on_monitors(size, global_pos, mon_rects, wrect) if mon_rects \
            else place_tooltip(size, global_pos, avail, wrect)
        tip.setGeometry(rect)
        tip.show()
        tip.raise_()
        self._source, self._origin, self.last_rect = source, QPoint(global_pos), QRect(rect)
        self._timer.start(HIDE_AFTER_MS)
        return rect

    def hide(self) -> None:
        self._timer.stop()
        self._source = None
        if self._tip is not None and self._tip.isVisible():
            self._tip.hide()

    def is_showing(self) -> bool:
        return self._tip is not None and self._tip.isVisible()

    # -- event filter ------------------------------------------------------------------------------------------------
    def eventFilter(self, obj, ev) -> bool:      # noqa: N802
        try:
            t = ev.type()
            if t == QEvent.ToolTip and isinstance(obj, QWidget):
                text = self.text_for(obj, ev)
                # With several physical monitors (one wide Qt screen on Xinerama / remote displays) Qt's own tooltip can
                # straddle or hop to the neighbouring monitor, so EVERY tip goes through the monitor-aware popup there.
                if needs_custom_popup(text) or (text and text.strip() and len(_monitor_rects()) > 1):
                    self.show_tip(text, ev.globalPos(), obj)
                    ev.accept()
                    return True
                self.hide()
                return False
            if self._tip is not None and self._tip.isVisible():
                if t in (QEvent.MouseButtonPress, QEvent.MouseButtonDblClick, QEvent.KeyPress, QEvent.Wheel,
                         QEvent.WindowDeactivate, QEvent.FocusOut, QEvent.Hide, QEvent.Close):
                    if obj is not self._tip and not self._inside_tip(obj):
                        self.hide()
                elif t == QEvent.Leave and obj is self._source:
                    if not self._tip.geometry().contains(_cursor_pos()):
                        self.hide()
                elif t == QEvent.MouseMove and obj is not self._tip:
                    gp = getattr(ev, "globalPos", None)
                    if gp is not None and (gp() - self._origin).manhattanLength() > MOVE_AWAY_PX \
                            and not self._tip.geometry().contains(gp()):
                        self.hide()
        except Exception:     # pragma: no cover - a tooltip problem must never break the GUI
            pass
        return False

    def _inside_tip(self, obj) -> bool:
        w = obj if isinstance(obj, QWidget) else None
        while w is not None:
            if w is self._tip:
                return True
            w = w.parentWidget()
        return False


def _monitor_rects() -> list:
    """Full rectangles of the real monitors (fillet.gui.monitors); empty when unknown.  Tests patch this."""
    try:
        from . import monitors as _m
        return [m.availableGeometry() for m in _m.monitors()]
    except Exception:
        return []


def _cursor_pos() -> QPoint:
    from qtpy.QtGui import QCursor
    return QCursor.pos()


def install_tooltip_manager(app: Optional[QApplication] = None) -> Optional[TooltipManager]:
    """Install the application-wide tooltip manager once per QApplication (idempotent). Returns it."""
    app = app or QApplication.instance()
    if app is None:
        return None
    m = getattr(app, _ATTR, None)
    if m is None:
        m = TooltipManager(app)
        app.installEventFilter(m)
        setattr(app, _ATTR, m)
    return m


def show_text(pos: QPoint, text: str, widget: Optional[QWidget] = None) -> None:
    """Drop-in for ``QToolTip.showText`` that shows long / rich text through the bounded-width, monitor-aware popup
    (when the manager is installed); otherwise falls back to Qt's own tooltip.  Qt's own tooltip never wraps rich text
    that has ``white-space:nowrap`` or a long line, so it can span monitors."""
    m = tooltip_manager()
    if m is not None and text and text.strip():
        try:
            m.show_tip(text, QPoint(pos), widget)
            return
        except Exception:      # pragma: no cover
            pass
    from qtpy.QtWidgets import QToolTip
    QToolTip.showText(pos, text, widget)


def hide_text() -> None:
    m = tooltip_manager()
    if m is not None:
        m.hide()
    from qtpy.QtWidgets import QToolTip
    QToolTip.hideText()


def tooltip_manager() -> Optional[TooltipManager]:
    app = QApplication.instance()
    return getattr(app, _ATTR, None) if app is not None else None
