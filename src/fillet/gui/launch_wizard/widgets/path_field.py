"""Path editors: ``PathField`` (one path) and ``PathListField`` (several files).

``PathField`` is a line edit, a Browse button, a status glyph (exists, missing, wrong type) and an optional provenance
badge. It emits ``changed(path)`` whenever the *user* changes the text (typing, Browse, drag and drop); setting the text
from code (``set_path``) is silent unless asked. The text is kept exactly as typed (``~`` is expanded only for the status
check, ``resolved()`` returns the expanded form); the status check runs on a worker thread (never a stat on the GUI thread).

Drag and drop: a dropped file or folder fills the field (the first one when several are dropped).
"""
from __future__ import annotations

import os
from typing import Any, Callable, List, Optional, Sequence

from qtpy.QtCore import Qt, QTimer, Signal
from qtpy.QtWidgets import (QFileDialog, QHBoxLayout, QLabel, QLineEdit, QListWidget, QListWidgetItem, QPushButton,
                            QVBoxLayout, QWidget)

from fillet.wizard.pagecore import path_status

from ..style import GLYPH_ERROR, GLYPH_OK, GLYPH_WARNING, SPACE_S, SPACE_XS, set_property
from ..workers import TaskRunner

STATUS_GLYPHS = {"ok": GLYPH_OK, "missing": GLYPH_ERROR, "wrong_type": GLYPH_WARNING, "new": "+", "empty": "", "unknown": ""}
STATUS_WORDS = {
    "ok": "exists", "missing": "not found", "wrong_type": "wrong kind of path", "new": "will be created",
    "empty": "", "unknown": "checking",
}
CHECK_DELAY_MS = 150


def local_paths(mime: Any) -> List[str]:
    """Local file paths carried by a drag-and-drop payload (empty when it carries none)."""
    out: List[str] = []
    if mime is not None and mime.hasUrls():
        for url in mime.urls():
            if url.isLocalFile():
                out.append(url.toLocalFile())
    return out


class _DropLineEdit(QLineEdit):
    """A line edit that takes dropped paths itself (the stock one would insert the URL as text)."""

    paths_dropped = Signal(list)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setAcceptDrops(True)
        from ...path_edit_guard import guard_path_edit   # no select-all / copy on focus, click, right-click; Ctrl+V = clipboard
        guard_path_edit(self)

    def dragEnterEvent(self, event: Any) -> None:  # noqa: N802
        if local_paths(event.mimeData()):
            event.acceptProposedAction()
        else:
            super().dragEnterEvent(event)

    def dragMoveEvent(self, event: Any) -> None:  # noqa: N802
        if local_paths(event.mimeData()):
            event.acceptProposedAction()
        else:
            super().dragMoveEvent(event)

    def dropEvent(self, event: Any) -> None:  # noqa: N802
        paths = local_paths(event.mimeData())
        if paths:
            self.paths_dropped.emit(paths)
            event.acceptProposedAction()
        else:
            super().dropEvent(event)


class PathField(QWidget):
    """Line edit + Browse + status glyph + provenance badge. ``mode`` is ``file``, ``dir`` or ``any``."""

    changed = Signal(str)
    dropped = Signal(list)

    def __init__(self, mode: str = "file", filters: str = "", *, placeholder: str = "", must_exist: bool = True,
                 caption: str = "", save: bool = False, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.mode = mode
        self.filters = filters
        self.must_exist = must_exist
        self.caption = caption
        self.save = save
        self._status = "empty"
        self._tasks = TaskRunner(self)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(CHECK_DELAY_MS)
        self._timer.timeout.connect(self._start_check)
        self.checks_started = 0

        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(SPACE_S)
        self.edit = _DropLineEdit()
        self.edit.setPlaceholderText(placeholder)
        self.edit.setClearButtonEnabled(True)
        self.edit.textEdited.connect(self._on_text_edited)
        self._explanation = ""
        self.edit.textChanged.connect(self._sync_edit_tip)          # the tooltip always carries the full path
        self.edit.paths_dropped.connect(self._on_drop)
        self.browse_button = QPushButton("Browse...")
        self.browse_button.setAutoDefault(False)
        self.browse_button.setToolTip("Choose a %s" % ("folder" if mode == "dir" else "file"))
        self.browse_button.setAccessibleName("Browse")
        self.browse_button.clicked.connect(self.browse)
        self.glyph = QLabel("")
        self.glyph.setFixedWidth(18)
        self.glyph.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.glyph.setAccessibleName("Path status")
        self.badge = QLabel("")
        self.badge.setProperty("role", "dim")
        self.badge.setVisible(False)
        self.badge.setTextFormat(Qt.TextFormat.PlainText)
        lay.addWidget(self.edit, 1)
        lay.addWidget(self.browse_button)
        lay.addWidget(self.glyph)
        lay.addWidget(self.badge)
        self.setAcceptDrops(True)
        self.setFocusProxy(self.edit)

    # ------------------------------------------------------------------ value

    def text(self) -> str:
        return self.edit.text().strip()

    def path(self) -> str:
        return self.text()

    def resolved(self) -> str:
        """The text with ``~`` expanded ('' when empty)."""
        text = self.text()
        return os.path.expanduser(text) if text else ""

    def set_path(self, text: str, *, emit: bool = False) -> None:
        text = text or ""
        if self.edit.text() == text:
            if emit:
                self.changed.emit(text)
            return
        self.edit.setText(text)
        self.edit.setCursorPosition(0)          # a long path shows its beginning, not its tail
        self._schedule_check()
        if emit:
            self.changed.emit(text)

    def set_placeholder(self, text: str) -> None:
        self.edit.setPlaceholderText(text)

    def _sync_edit_tip(self, path: str = "") -> None:
        """The edit box shows the explanation (when one is set) followed by the full path."""
        path = path if isinstance(path, str) else self.edit.text()
        if self._explanation and path:
            from fillet.wizard.tooltips import with_note
            self.edit.setToolTip(with_note(self._explanation, "Current value", path))
        else:
            self.edit.setToolTip(path or self._explanation)

    def set_explanation(self, html_text: str) -> None:
        """Set the tooltip text that explains the field (shown on the field, its edit box and its buttons)."""
        self._explanation = html_text or ""
        self.setToolTip(self._explanation)
        self._sync_edit_tip(self.edit.text())

    def set_option_id(self, option_id: str) -> None:
        """Mark the editor so F1 shows the help card of that catalogue option."""
        self.setProperty("option_id", option_id)
        self.edit.setProperty("option_id", option_id)

    def set_provenance(self, text: str) -> None:
        self.badge.setText(text or "")
        self.badge.setVisible(bool(text))
        self.badge.setToolTip(text or "")

    def provenance(self) -> str:
        return self.badge.text()

    # ------------------------------------------------------------------ status

    def status(self) -> str:
        return self._status

    def _set_status(self, status: str) -> None:
        self._status = status
        self.glyph.setText(STATUS_GLYPHS.get(status, ""))
        word = STATUS_WORDS.get(status, "")
        self.glyph.setToolTip(word)
        self.glyph.setAccessibleDescription(word)
        set_property(self.glyph, "role", "error" if status in ("missing", "wrong_type") else "")

    def _schedule_check(self) -> None:
        if not self.text():
            self._timer.stop()
            self._set_status("empty")
            return
        self._set_status("unknown")
        self._timer.start()

    def _start_check(self) -> None:
        text, mode, must = self.text(), self.mode, self.must_exist
        self.checks_started += 1
        self._tasks.submit("status", lambda: path_status(text, mode, must), self._on_checked)

    def _on_checked(self, result: Any, error: Optional[str]) -> None:
        if error is not None:
            self._set_status("unknown")
        else:
            self._set_status(result or "missing")

    def refresh(self) -> None:
        """Check the path again (after something outside the wizard changed it)."""
        self._schedule_check()

    # ------------------------------------------------------------------ user actions

    def _on_text_edited(self, text: str) -> None:
        self._schedule_check()
        self.changed.emit(text.strip())

    def _on_drop(self, paths: List[str]) -> None:
        self.dropped.emit(paths)
        self.edit.setText(paths[0])
        self.edit.setCursorPosition(0)
        self._schedule_check()
        self.changed.emit(paths[0])

    def dragEnterEvent(self, event: Any) -> None:  # noqa: N802
        if local_paths(event.mimeData()):
            event.acceptProposedAction()

    def dropEvent(self, event: Any) -> None:  # noqa: N802
        paths = local_paths(event.mimeData())
        if paths:
            self._on_drop(paths)
            event.acceptProposedAction()

    def browse(self) -> None:
        start = self.resolved() or os.getcwd()
        if os.path.isfile(start):
            start = os.path.dirname(start)
        caption = self.caption or ("Choose a folder" if self.mode == "dir" else "Choose a file")
        if self.mode == "dir":
            chosen = QFileDialog.getExistingDirectory(self, caption, start)
        elif self.save:
            chosen, _ = QFileDialog.getSaveFileName(self, caption, start, self.filters)
        else:
            chosen, _ = QFileDialog.getOpenFileName(self, caption, start, self.filters)
        if chosen:
            self.edit.setText(chosen)
            self.edit.setCursorPosition(0)
            self._schedule_check()
            self.changed.emit(chosen)


class PathListField(QWidget):
    """A list of files with Add and Remove buttons; ``changed(list)`` carries the whole list."""

    changed = Signal(list)

    def __init__(self, filters: str = "", *, caption: str = "Add files", parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.filters = filters
        self.caption = caption
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(SPACE_S)
        self.list = QListWidget()
        self.list.setSelectionMode(QListWidget.SelectionMode.ExtendedSelection)
        self.list.setMinimumHeight(70)
        self.list.setMaximumHeight(120)
        self.list.setAcceptDrops(True)
        self.list.setAccessibleName("File list")
        side = QVBoxLayout()
        side.setSpacing(SPACE_XS)
        self.add_button = QPushButton("Add...")
        self.add_button.setAutoDefault(False)
        self.add_button.setToolTip("Add one or more files to the list.")
        self.add_button.clicked.connect(self.browse)
        self.remove_button = QPushButton("Remove")
        self.remove_button.setToolTip("Remove the selected files from the list. The files themselves are not deleted.")
        self.remove_button.setAutoDefault(False)
        self.remove_button.clicked.connect(self.remove_selected)
        side.addWidget(self.add_button)
        side.addWidget(self.remove_button)
        side.addStretch(1)
        lay.addWidget(self.list, 1)
        lay.addLayout(side)
        self.setAcceptDrops(True)

    def paths(self) -> List[str]:
        return [self.list.item(i).text() for i in range(self.list.count())]

    def set_paths(self, paths: Sequence[str], *, emit: bool = False) -> None:
        self.list.clear()
        for p in paths:
            self.list.addItem(QListWidgetItem(str(p)))
        if emit:
            self.changed.emit(self.paths())

    def add_paths(self, paths: Sequence[str]) -> None:
        have = set(self.paths())
        for p in paths:
            if p and p not in have:
                self.list.addItem(QListWidgetItem(str(p)))
                have.add(p)
        self.changed.emit(self.paths())

    def remove_selected(self) -> None:
        for item in self.list.selectedItems():
            self.list.takeItem(self.list.row(item))
        self.changed.emit(self.paths())

    def browse(self) -> None:
        start = os.path.dirname(self.paths()[-1]) if self.paths() else os.getcwd()
        chosen, _ = QFileDialog.getOpenFileNames(self, self.caption, start, self.filters)
        if chosen:
            self.add_paths(chosen)

    def set_explanation(self, html_text: str) -> None:
        """Set the tooltip text that explains the list (shown on the list and its box)."""
        self.setToolTip(html_text or "")
        self.list.setToolTip(html_text or "")

    def set_option_id(self, option_id: str) -> None:
        self.setProperty("option_id", option_id)
        self.list.setProperty("option_id", option_id)

    def dragEnterEvent(self, event: Any) -> None:  # noqa: N802
        if local_paths(event.mimeData()):
            event.acceptProposedAction()

    def dropEvent(self, event: Any) -> None:  # noqa: N802
        paths = local_paths(event.mimeData())
        if paths:
            self.add_paths(paths)
            event.acceptProposedAction()
