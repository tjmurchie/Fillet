"""``OptionPopover``: the card of one setting in a small frameless window next to its ``?`` button.

The card is the same Markdown as the help panel shows (label, flag, summary, default and its source, status, recommendation,
why, when to change it, risk, link to the manual). Esc or a click outside closes it; "Pin to help panel" emits
``pin_requested(record)`` and closes it so the page can show the card in the help panel.
"""
from __future__ import annotations

from typing import Any, Optional

from qtpy.QtCore import QEvent, QPoint, QRect, Qt, Signal
from qtpy.QtGui import QGuiApplication
from qtpy.QtWidgets import (QApplication, QFrame, QHBoxLayout, QPushButton, QTextBrowser, QVBoxLayout, QWidget)

from .. import style
from ..style import SPACE_M, SPACE_S, SPACE_XS, make_pill
from .help_panel import finish_document

POPOVER_WIDTH = 440
POPOVER_MAX_HEIGHT = 460
POPOVER_MIN_HEIGHT = 140
ANCHOR_GAP = 4


class OptionPopover(QFrame):
    """See the module docstring."""

    pin_requested = Signal(object)
    dismissed = Signal()
    link_activated = Signal(str)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent, Qt.WindowType.Tool | Qt.WindowType.FramelessWindowHint)
        self.setObjectName("optionPopover")
        self.setAttribute(Qt.WidgetAttribute.WA_ShowWithoutActivating, False)
        self.setAccessibleName("Setting help")
        self.record: Any = None
        self._anchor: Optional[QWidget] = None
        self._filter_installed = False
        self._pill: Optional[QWidget] = None

        outer = QVBoxLayout(self)
        outer.setContentsMargins(SPACE_M, SPACE_S, SPACE_M, SPACE_S)
        outer.setSpacing(SPACE_S)
        self._head = QHBoxLayout()
        self._head.setContentsMargins(0, 0, 0, 0)
        self._head.addStretch(1)
        outer.addLayout(self._head)
        self._body = QTextBrowser()
        self._body.setObjectName("popoverBody")
        self._body.setOpenLinks(False)
        self._body.setFrameShape(QFrame.Shape.NoFrame)
        self._body.setAccessibleName("Setting help text")
        self._body.anchorClicked.connect(lambda url: self.link_activated.emit(url.toString()))
        outer.addWidget(self._body, 1)
        foot = QHBoxLayout()
        foot.setContentsMargins(0, 0, 0, 0)
        self.pin_button = QPushButton("Pin to help panel")
        self.pin_button.setToolTip("Keep this card in the help panel at the right")
        self.pin_button.setAutoDefault(False)
        self.pin_button.clicked.connect(self._on_pin)
        self.close_button = QPushButton("Close")
        self.close_button.setToolTip("Close (Esc)")
        self.close_button.setAutoDefault(False)
        self.close_button.clicked.connect(self.close)
        foot.addWidget(self.pin_button)
        foot.addStretch(1)
        foot.addWidget(self.close_button)
        outer.addLayout(foot)

    # ------------------------------------------------------------------ content

    def plain_text(self) -> str:
        return self._body.toPlainText()

    def markdown(self) -> str:
        return self._body.toMarkdown()

    def _apply_style(self) -> None:
        theme = getattr(self.window(), "theme", None) or style.current_theme_name()
        if self._anchor is not None:
            theme = getattr(self._anchor.window(), "theme", None) or theme
        tk = style.tokens(theme)
        self.setStyleSheet(
            "QFrame#optionPopover { background: %s; border: 2px solid %s; border-radius: %dpx; }"
            "QTextBrowser#popoverBody { background: %s; color: %s; border: none; }"
            % (tk["panel"], tk["accent"], tk["radius"], tk["panel"], tk["text"]))
        finish_document(self._body, tk)

    def set_card(self, record: Any, markdown: str) -> None:
        self.record = record
        if self._pill is not None:
            self._pill.setParent(None)
            self._pill.deleteLater()
        self._pill = make_pill(getattr(record, "status", "") or "unwired")
        self._head.insertWidget(0, self._pill)
        self._body.setMarkdown(markdown)

    def show_card(self, record: Any, markdown: str, anchor: Optional[QWidget] = None) -> None:
        """Fill the card and show it next to *anchor* (centred on the screen when there is none)."""
        self._anchor = anchor
        self.set_card(record, markdown)
        self._apply_style()
        self._resize_to_content()
        self.move(self._position_for(anchor))
        self.show()
        self.raise_()
        self._install_filter()

    def _resize_to_content(self) -> None:
        width = POPOVER_WIDTH
        doc = self._body.document()
        doc.setTextWidth(width - 2 * SPACE_M - 4)
        chrome = 2 * SPACE_S + 2 * SPACE_XS + 70
        height = int(doc.size().height()) + chrome
        self.setFixedSize(width, max(POPOVER_MIN_HEIGHT, min(POPOVER_MAX_HEIGHT, height)))

    def _screen_rect(self, anchor: Optional[QWidget]) -> QRect:
        screen = None
        if anchor is not None and hasattr(anchor, "screen"):
            try:
                screen = anchor.screen()
            except Exception:       # noqa: BLE001
                screen = None
        if screen is None:
            screen = QGuiApplication.primaryScreen()
        return screen.availableGeometry() if screen is not None else QRect(0, 0, 1280, 800)

    def _position_for(self, anchor: Optional[QWidget]) -> QPoint:
        area = self._screen_rect(anchor)
        w, h = self.width(), self.height()
        if anchor is None:
            return QPoint(area.center().x() - w // 2, area.center().y() - h // 2)
        below = anchor.mapToGlobal(QPoint(0, anchor.height() + ANCHOR_GAP))
        x, y = below.x(), below.y()
        if y + h > area.bottom():                       # not enough room below: open above the button
            y = anchor.mapToGlobal(QPoint(0, 0)).y() - h - ANCHOR_GAP
        if x + w > area.right():                        # keep the right edge on screen
            x = area.right() - w
        x = max(area.left(), x)
        y = max(area.top(), min(y, area.bottom() - h))
        return QPoint(x, y)

    def anchor(self) -> Optional[QWidget]:
        return self._anchor

    # ------------------------------------------------------------------ closing

    def _install_filter(self) -> None:
        app = QApplication.instance()
        if app is not None and not self._filter_installed:
            app.installEventFilter(self)
            self._filter_installed = True

    def _remove_filter(self) -> None:
        app = QApplication.instance()
        if app is not None and self._filter_installed:
            app.removeEventFilter(self)
        self._filter_installed = False

    def eventFilter(self, obj: Any, ev: Any) -> bool:  # noqa: N802
        if not self.isVisible():
            return False
        kind = ev.type()
        if kind == QEvent.Type.KeyPress and ev.key() == Qt.Key.Key_Escape:
            self.close()
            return True
        if kind == QEvent.Type.MouseButtonPress:
            pos = ev.globalPosition().toPoint() if hasattr(ev, "globalPosition") else ev.globalPos()
            if not self.geometry().contains(pos):
                self.close()
        return False

    def keyPressEvent(self, event: Any) -> None:  # noqa: N802
        if event.key() == Qt.Key.Key_Escape:
            self.close()
            return
        super().keyPressEvent(event)

    def hideEvent(self, event: Any) -> None:  # noqa: N802
        self._remove_filter()
        super().hideEvent(event)
        self.dismissed.emit()

    def _on_pin(self) -> None:
        record = self.record
        self.close()
        if record is not None:
            self.pin_requested.emit(record)
