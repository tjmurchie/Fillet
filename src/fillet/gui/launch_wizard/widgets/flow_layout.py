"""``FlowLayout``: a layout that puts its widgets in a row and wraps to the next line when the width runs out.

A row of buttons or check boxes in a QHBoxLayout has a minimum width equal to the sum of its parts, which can be wider than
a page with the help panel open (the right end is then cut off). In a FlowLayout the minimum width is only the widest single
item; the height grows instead. ``addStretch`` is accepted and ignored so it can replace a QHBoxLayout without other edits.
"""
from __future__ import annotations

from typing import Any, List, Optional

from qtpy.QtCore import QPoint, QRect, QSize, Qt
from qtpy.QtWidgets import QLayout, QLayoutItem, QSizePolicy, QWidget


class FlowLayout(QLayout):
    def __init__(self, parent: Optional[QWidget] = None, *, margin: int = 0, h_spacing: int = 8, v_spacing: int = 4) -> None:
        super().__init__(parent)
        self._items: List[QLayoutItem] = []
        self._h = h_spacing
        self._v = v_spacing
        self.setContentsMargins(margin, margin, margin, margin)

    def setSpacing(self, spacing: int) -> None:  # noqa: N802
        self._h = spacing
        self.invalidate()

    # ---- QLayout interface

    def addItem(self, item: QLayoutItem) -> None:  # noqa: N802
        self._items.append(item)
        self.invalidate()

    def addWidget(self, widget: QWidget, stretch: int = 0, alignment: Any = None) -> None:  # noqa: N802
        """Box-layout style signature; stretch and alignment have no meaning in a wrapping row and are ignored."""
        super().addWidget(widget)

    def addStretch(self, _stretch: int = 0) -> None:  # noqa: N802
        """Accepted for drop-in use in place of a box layout; a wrapping row has nothing to stretch."""

    def count(self) -> int:
        return len(self._items)

    def itemAt(self, index: int) -> Optional[QLayoutItem]:  # noqa: N802
        return self._items[index] if 0 <= index < len(self._items) else None

    def takeAt(self, index: int) -> Optional[QLayoutItem]:  # noqa: N802
        if 0 <= index < len(self._items):
            item = self._items.pop(index)
            self.invalidate()
            return item
        return None

    def expandingDirections(self) -> Any:  # noqa: N802
        return Qt.Orientation(0)

    def hasHeightForWidth(self) -> bool:  # noqa: N802
        return True

    def heightForWidth(self, width: int) -> int:  # noqa: N802
        return self._do_layout(QRect(0, 0, width, 0), apply=False)

    def setGeometry(self, rect: QRect) -> None:  # noqa: N802
        super().setGeometry(rect)
        self._do_layout(rect, apply=True)

    def sizeHint(self) -> QSize:  # noqa: N802
        return self.minimumSize()

    def minimumSize(self) -> QSize:  # noqa: N802
        size = QSize()
        for item in self._items:
            size = size.expandedTo(item.minimumSize())
        m = self.contentsMargins()
        return size + QSize(m.left() + m.right(), m.top() + m.bottom())

    # ---- placing

    def _do_layout(self, rect: QRect, apply: bool) -> int:
        m = self.contentsMargins()
        area = rect.adjusted(m.left(), m.top(), -m.right(), -m.bottom())
        x, y, line_height = area.x(), area.y(), 0
        visible = [it for it in self._items if not (it.widget() is not None and it.widget().isHidden())]
        last_was_sep = False
        for idx, item in enumerate(visible):
            widget = item.widget()
            hint = item.sizeHint()
            is_sep = widget is not None and bool(widget.property("flowSeparator"))
            if is_sep:
                nxt = next((v for v in visible[idx + 1:] if not (v.widget() is not None and v.widget().property("flowSeparator"))), None)
                park = x == area.x() or last_was_sep or nxt is None or x + hint.width() > area.right() + 1
                if not park:                    # the divider must be followed, on the SAME row, by the item it divides
                    park = x + hint.width() + self._h + nxt.sizeHint().width() > area.right() + 1
                if park:
                    if apply:                   # a divider that would start or end a row (or follow another) is parked hidden
                        item.setGeometry(QRect(QPoint(area.right() + 4000, y), hint))   # right of the parent: clipped, never painted
                    continue
            last_was_sep = is_sep
            next_x = x + hint.width() + self._h
            if next_x - self._h > area.right() + 1 and line_height > 0:
                x = area.x()
                y += line_height + self._v
                next_x = x + hint.width() + self._h
                line_height = 0
            if apply:
                item.setGeometry(QRect(QPoint(x, y), hint))
            x = next_x
            line_height = max(line_height, hint.height())
        return y + line_height - rect.y() + m.bottom()
