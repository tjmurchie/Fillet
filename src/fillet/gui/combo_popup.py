"""App-wide: every combo box popup grows horizontally to fit its widest item.

A closed combo box in a tight toolbar or side panel can be narrow, and Qt then makes the popup list exactly as wide, so
long items are cut off.  One application-level event filter widens the popup (never the closed combo) to
``widest item + scroll bar + margin``, capped at the width of the monitor the combo is on, and slides it left when it
would run past that monitor's right edge.  Install once with :func:`install_combo_popup_fit`.
"""
from __future__ import annotations

from typing import Optional

from qtpy.QtCore import QEvent, QObject, QRect, QTimer
from qtpy.QtWidgets import QAbstractItemView, QApplication, QComboBox, QWidget

MARGIN_PX = 14          # breathing room right of the longest item text
_ATTR = "_fillet_combo_popup_fit"


def popup_width(widest_px: int, scrollbar_px: int, combo_width: int, cap_px: int, margin: int = MARGIN_PX) -> int:
    """Width of the popup: the combo's own width, or ``widest item + scroll bar + margin`` when that is larger, never
    more than ``cap_px`` (the monitor width)."""
    need = int(widest_px) + int(scrollbar_px) + int(margin)
    return max(1, min(int(cap_px), max(int(combo_width), need)))


def slide_into(x: int, width: int, area_left: int, area_right: int) -> int:
    """Left edge for a popup of ``width`` that starts at ``x`` so it lies inside ``[area_left, area_right]``."""
    if x + width - 1 > area_right:
        x = area_right - width + 1
    return max(area_left, x)


def _monitor_rect_for(widget: QWidget) -> Optional[QRect]:
    try:
        from . import monitors
        c = widget.mapToGlobal(widget.rect().center())
        m = monitors.monitor_at(c) or monitors.monitor_for_rect(QRect(c.x(), c.y(), 1, 1))
        return m.availableGeometry() if m is not None else None
    except Exception:
        return None


def fit_popup(container: QWidget, combo: QComboBox) -> bool:
    """Widen the (already shown) popup ``container`` of ``combo``; True when its width changed."""
    view = container.findChild(QAbstractItemView)
    if view is None or combo.count() == 0:
        return False
    widest = view.sizeHintForColumn(0)
    fm = combo.fontMetrics()
    for i in range(combo.count()):          # sizeHintForColumn can miss rows the view has not laid out yet
        widest = max(widest, fm.horizontalAdvance(combo.itemText(i)) + (28 if not combo.itemIcon(i).isNull() else 12))
    sb = view.verticalScrollBar().sizeHint().width() if view.verticalScrollBar() is not None else 0
    frame = 2 * max(1, container.frameWidth() if hasattr(container, "frameWidth") else 1) + 2 * view.frameWidth()
    mon = _monitor_rect_for(combo)
    cap = mon.width() if mon is not None else (combo.screen().availableGeometry().width() if combo.screen() else 4000)
    w = popup_width(widest + frame, sb, combo.width(), cap)
    if w <= container.width():
        return False
    left, right = (mon.left(), mon.right()) if mon is not None else (0, 10 ** 6)
    x = slide_into(container.x(), w, left, right)
    container.setGeometry(x, container.y(), w, container.height())
    return True


def _refit(container: QWidget, combo: QComboBox) -> None:
    """The deferred (0 ms) second fit; the combo or its popup may have been deleted by then."""
    try:
        if container.isVisible():
            fit_popup(container, combo)
    except RuntimeError:     # wrapped C/C++ object already deleted
        pass


class ComboPopupFit(QObject):
    def eventFilter(self, obj, ev) -> bool:      # noqa: N802
        try:
            if ev.type() == QEvent.Show and isinstance(obj, QWidget) and obj.metaObject().className() == "QComboBoxPrivateContainer":
                combo = obj.parentWidget()
                if isinstance(combo, QComboBox):
                    fit_popup(obj, combo)
                    QTimer.singleShot(0, lambda o=obj, c=combo: _refit(o, c))
        except Exception:     # pragma: no cover - a cosmetic helper must never break the GUI
            pass
        return False


def install_combo_popup_fit(app: Optional[QApplication] = None) -> Optional[ComboPopupFit]:
    """Install the application-wide combo popup widener once per QApplication (idempotent)."""
    app = app or QApplication.instance()
    if app is None:
        return None
    f = getattr(app, _ATTR, None)
    if f is None:
        f = ComboPopupFit(app)
        app.installEventFilter(f)
        setattr(app, _ATTR, f)
    return f
