"""A table header with a small ``?`` help button in every section and an essential/feature colour cue.

A ``QHeaderView`` cannot hold widgets, so the button is painted at the right end of each section and hit-tested in
``mouseReleaseEvent``. The text comes from the model through two custom header roles, so any model can opt in:

* ``ROLE_HELP``  - Markdown of the column's help (empty: no button for that section);
* ``ROLE_CUE``   - one of ``essential``, ``feature``, ``ghost`` or ``""`` (a coloured band under the label).

``style_table(view, help_header=True)`` installs it; ``install_help_header(view)`` does the same by hand.
"""
from __future__ import annotations

from typing import Any, Dict, Optional

from qtpy.QtCore import QPoint, QRect, QSize, Qt
from qtpy.QtGui import QColor, QFont, QPainter, QPen
from qtpy.QtWidgets import QFrame, QHeaderView, QTextBrowser, QVBoxLayout, QWidget

ROLE_HELP = int(Qt.ItemDataRole.UserRole) + 77
ROLE_CUE = int(Qt.ItemDataRole.UserRole) + 78

BUTTON_SIZE = 16
BUTTON_MARGIN = 6
CUE_HEIGHT = 4

CUE_COLOURS: Dict[str, str] = {
    "essential": "#3b82f6",    # blue: needed for the run
    "feature": "#2fa36b",      # green: filling it switches on a feature
    "ghost": "#8a8f98",        # grey: not in your sheet yet; added on first use
}
CUE_NAMES: Dict[str, str] = {
    "essential": "Essential (needed for the run)",
    "feature": "Enables a feature (hover a header to see which)",
    "ghost": "Not in your sheet yet (added when you type in it)",
}


class HelpPopup(QFrame):
    """Small frameless popup with the Markdown help of one column; a click outside or Esc closes it."""

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent, Qt.WindowType.Popup)
        self.setObjectName("columnHelpPopup")
        self.setFrameShape(QFrame.Shape.StyledPanel)
        self.setAccessibleName("Column help")
        lay = QVBoxLayout(self)
        lay.setContentsMargins(10, 8, 10, 8)
        self.body = QTextBrowser()
        self.body.setFrameShape(QFrame.Shape.NoFrame)
        self.body.setOpenExternalLinks(False)
        self.body.setAccessibleName("Column help text")
        lay.addWidget(self.body)
        self.setFixedWidth(380)

    def show_markdown(self, markdown: str, global_pos: QPoint) -> None:
        self.body.setMarkdown(markdown)
        self.body.document().setTextWidth(self.width() - 40)
        height = int(self.body.document().size().height()) + 24
        self.setFixedHeight(max(110, min(360, height + 16)))
        self.move(global_pos)
        self.show()

    def plain_text(self) -> str:
        return self.body.toPlainText()


class HelpHeaderView(QHeaderView):
    """See the module docstring."""

    def __init__(self, orientation: Any = Qt.Orientation.Horizontal, parent: Optional[QWidget] = None) -> None:
        super().__init__(orientation, parent)
        self.setSectionsClickable(True)
        self.setHighlightSections(False)
        self._popup: Optional[HelpPopup] = None
        self._pressed_help: Optional[int] = None
        self.last_help_section: Optional[int] = None

    # ------------------------------------------------------------------ data

    def _role(self, section: int, role: int) -> Any:
        model = self.model()
        return model.headerData(section, self.orientation(), role) if model is not None else None

    def help_text(self, section: int) -> str:
        v = self._role(section, ROLE_HELP)
        return str(v) if v else ""

    def cue(self, section: int) -> str:
        v = self._role(section, ROLE_CUE)
        return str(v) if v else ""

    def has_help(self, section: int) -> bool:
        return bool(self.help_text(section))

    def button_rect(self, section: int) -> QRect:
        """Rectangle of the ``?`` button of *section* in header (viewport) coordinates."""
        x = self.sectionViewportPosition(section)
        w = self.sectionSize(section)
        h = self.height()
        return QRect(x + w - BUTTON_SIZE - BUTTON_MARGIN, (h - BUTTON_SIZE - CUE_HEIGHT) // 2, BUTTON_SIZE, BUTTON_SIZE)

    # ------------------------------------------------------------------ geometry and painting

    def sectionSizeFromContents(self, logicalIndex: int) -> QSize:  # noqa: N802
        size = super().sectionSizeFromContents(logicalIndex)
        if self.orientation() == Qt.Orientation.Horizontal and self.has_help(logicalIndex):
            size.setWidth(size.width() + BUTTON_SIZE + BUTTON_MARGIN)
        return size

    def paintSection(self, painter: QPainter, rect: QRect, logicalIndex: int) -> None:  # noqa: N802
        if not rect.isValid():
            return
        painter.save()
        painter.setClipRect(rect.adjusted(0, 0, -(BUTTON_SIZE + BUTTON_MARGIN) if self.has_help(logicalIndex) else 0, 0))
        super().paintSection(painter, rect, logicalIndex)
        painter.restore()
        cue = self.cue(logicalIndex)
        painter.save()
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        if cue in CUE_COLOURS:
            colour = QColor(CUE_COLOURS[cue])
            band = QRect(rect.left(), rect.bottom() - CUE_HEIGHT + 1, rect.width(), CUE_HEIGHT)
            if cue == "ghost":
                pen = QPen(colour, CUE_HEIGHT - 1, Qt.PenStyle.DashLine)
                painter.setPen(pen)
                painter.drawLine(band.left() + 2, band.center().y(), band.right() - 2, band.center().y())
            else:
                painter.fillRect(band, colour)
        if self.has_help(logicalIndex):
            r = QRect(rect.right() - BUTTON_SIZE - BUTTON_MARGIN + 1, rect.top() + (rect.height() - BUTTON_SIZE - CUE_HEIGHT) // 2,
                      BUTTON_SIZE, BUTTON_SIZE)
            colour = QColor(CUE_COLOURS.get(cue, "#6b7684"))
            painter.setPen(QPen(colour, 1.4))
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawEllipse(r)
            font = QFont(painter.font())
            font.setBold(True)
            font.setPixelSize(max(9, BUTTON_SIZE - 6))
            painter.setFont(font)
            painter.drawText(r, int(Qt.AlignmentFlag.AlignCenter), "?")
        painter.restore()

    # ------------------------------------------------------------------ interaction

    def _help_hit(self, pos: QPoint) -> Optional[int]:
        if self.orientation() != Qt.Orientation.Horizontal:
            return None
        section = self.logicalIndexAt(pos)
        if section >= 0 and self.has_help(section) and self.button_rect(section).adjusted(-3, -3, 3, 3).contains(pos):
            return section
        return None

    def mousePressEvent(self, event: Any) -> None:  # noqa: N802
        pos = event.position().toPoint() if hasattr(event, "position") else event.pos()
        self._pressed_help = self._help_hit(pos)
        if self._pressed_help is not None:
            event.accept()                          # a click on the ? must not sort, select or start a resize
            return
        super().mousePressEvent(event)

    def mouseReleaseEvent(self, event: Any) -> None:  # noqa: N802
        pos = event.position().toPoint() if hasattr(event, "position") else event.pos()
        hit = self._help_hit(pos)
        if self._pressed_help is not None:
            pressed, self._pressed_help = self._pressed_help, None
            if hit == pressed:
                self.show_help(pressed)
            event.accept()
            return
        super().mouseReleaseEvent(event)

    def show_help(self, section: int) -> Optional[HelpPopup]:
        text = self.help_text(section)
        if not text:
            return None
        self.last_help_section = section
        if self._popup is None:
            self._popup = HelpPopup(self.window())
        r = self.button_rect(section)
        self._popup.show_markdown(text, self.mapToGlobal(QPoint(max(0, r.left() - 340), self.height() + 2)))
        return self._popup

    def help_popup(self) -> Optional[HelpPopup]:
        return self._popup


def install_help_header(view: Any) -> HelpHeaderView:
    """Replace the horizontal header of *view* with a :class:`HelpHeaderView` (keeping its look settings)."""
    old = view.horizontalHeader()
    if isinstance(old, HelpHeaderView):
        return old
    header = HelpHeaderView(Qt.Orientation.Horizontal, view)
    header.setMinimumSectionSize(old.minimumSectionSize())
    header.setDefaultAlignment(old.defaultAlignment())
    header.setStretchLastSection(old.stretchLastSection())
    header.setDefaultSectionSize(old.defaultSectionSize())
    view.setHorizontalHeader(header)
    header.setFixedHeight(36)           # style_table sets the real height right after
    return header
