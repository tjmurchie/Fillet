"""``PreviewBox``: a collapsible, read-only, monospace text preview with a Copy button (command, profile, scripts)."""
from __future__ import annotations

from typing import Optional

from qtpy.QtCore import Qt
from qtpy.QtGui import QFontDatabase
from qtpy.QtWidgets import (QApplication, QHBoxLayout, QPlainTextEdit, QPushButton, QSizePolicy, QToolButton,
                            QVBoxLayout, QWidget)

from ..style import SPACE_S

ARROW_CLOSED = "▸"
ARROW_OPEN = "▾"


class PreviewBox(QWidget):
    """A header line (arrow, title, Copy) over a text area that opens and closes."""

    def __init__(self, title: str, parent: Optional[QWidget] = None, *, max_height: int = 520) -> None:
        super().__init__(parent)
        self.title = title
        self._text = ""
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)
        head = QHBoxLayout()
        head.setContentsMargins(0, 0, 0, 0)
        head.setSpacing(SPACE_S)
        self.header = QToolButton()
        self.header.setObjectName("sectionHeader")
        self.header.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        self.header.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.header.setCursor(Qt.CursorShape.PointingHandCursor)
        self.header.clicked.connect(lambda _checked=False: self.toggle())
        self.copy_button = QPushButton("Copy")
        self.copy_button.setAutoDefault(False)
        self.copy_button.setToolTip("Copy this text to the clipboard")
        self.copy_button.clicked.connect(lambda _checked=False: self.copy())
        head.addWidget(self.header, 1)
        head.addWidget(self.copy_button)
        outer.addLayout(head)
        self.edit = QPlainTextEdit()
        self.edit.setReadOnly(True)
        self.edit.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.edit.setFont(QFontDatabase.systemFont(QFontDatabase.SystemFont.FixedFont))
        self.edit.setMaximumHeight(max_height)
        self.edit.setMinimumHeight(min(260, max_height))
        self.edit.setAccessibleName(title)
        self.edit.setVisible(False)
        outer.addWidget(self.edit)
        self._update_header()

    def is_expanded(self) -> bool:
        return not self.edit.isHidden()

    def set_expanded(self, expanded: bool) -> None:
        self.edit.setVisible(bool(expanded))
        self._update_header()

    def toggle(self) -> None:
        self.set_expanded(not self.is_expanded())

    def _update_header(self) -> None:
        self.header.setText("%s %s" % (ARROW_OPEN if self.is_expanded() else ARROW_CLOSED, self.title.replace("&", "&&")))
        self.header.setAccessibleName("%s, %s" % (self.title, "open" if self.is_expanded() else "closed"))

    def set_text(self, text: str) -> None:
        self._text = text
        if self.edit.toPlainText() != text:
            self.edit.setPlainText(text)

    def text(self) -> str:
        return self._text

    def copy(self) -> None:
        QApplication.clipboard().setText(self._text)
