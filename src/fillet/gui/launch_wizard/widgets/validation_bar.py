"""Validation summary with an expandable list of findings that jump to the page and field.

The bar shows counts (errors, warnings), a "checking" state and a "validation unavailable" state. Clicking a
finding (or pressing Enter/Space on it) emits ``issue_activated(page, field, row)``; the window selects the page
and focuses the field. Colour is never the only signal: every state has a glyph and a word.
"""
from __future__ import annotations

from typing import Any, Callable, Dict, List, Optional, Tuple

from qtpy.QtCore import Qt, Signal
from qtpy.QtWidgets import QFrame, QLabel, QPushButton, QScrollArea, QSizePolicy, QVBoxLayout, QWidget

from ..style import GLYPH_ERROR, GLYPH_OK, GLYPH_WARNING, SPACE_S, SPACE_XS, set_property

MIN_LIST_HEIGHT = 120


def summary_text(counts: Dict[str, int]) -> str:
    """One line such as ``✕ 1 error  ! 2 warnings`` (or ``✓ no problems found``)."""
    parts = []
    errors = counts.get("error", 0)
    warnings = counts.get("warning", 0)
    if errors:
        parts.append("%s %d error%s" % (GLYPH_ERROR, errors, "" if errors == 1 else "s"))
    if warnings:
        parts.append("%s %d warning%s" % (GLYPH_WARNING, warnings, "" if warnings == 1 else "s"))
    if not parts:
        parts.append("%s no problems found" % GLYPH_OK)
    return "  ".join(parts)


class _FindingRow(QFrame):
    """One clickable, word-wrapped finding."""

    activated = Signal()

    def __init__(self, text: str, tooltip: str, severity: str, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setToolTip(tooltip)
        self.setAccessibleName(text)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(SPACE_S, 2, SPACE_XS, 2)
        self.label = QLabel(text)
        self.label.setWordWrap(True)
        self.label.setTextFormat(Qt.TextFormat.PlainText)
        self.label.setProperty("role", "error" if severity == "error" else "")
        lay.addWidget(self.label)

    def mousePressEvent(self, event: Any) -> None:  # noqa: N802
        self.setFocus(Qt.FocusReason.MouseFocusReason)
        self.activated.emit()
        event.accept()

    def keyPressEvent(self, event: Any) -> None:  # noqa: N802
        if event.key() in (Qt.Key.Key_Return, Qt.Key.Key_Enter, Qt.Key.Key_Space):
            self.activated.emit()
            event.accept()
        else:
            super().keyPressEvent(event)


class ValidationBar(QFrame):
    """Counts plus a collapsible list grouped by page. Feed it with :meth:`set_report`."""

    issue_activated = Signal(str, str, int)      # page key, field id (may be ""), row (-1 when none)

    def __init__(self, page_titles: Optional[Callable[[str], str]] = None, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setObjectName("validationBar")
        self._page_title = page_titles or (lambda key: key)
        self._report: Any = None
        self._state = "pending"
        self._rows: List[Tuple[str, str, int, str, _FindingRow]] = []
        lay = QVBoxLayout(self)
        lay.setContentsMargins(SPACE_S, SPACE_S, SPACE_S, SPACE_S)
        lay.setSpacing(SPACE_XS)
        head = QLabel("VALIDATION")
        head.setProperty("role", "dim")
        lay.addWidget(head)
        self._summary = QLabel("")
        self._summary.setWordWrap(True)
        self._summary.setAccessibleName("Validation summary")
        lay.addWidget(self._summary)
        self._toggle = QPushButton("Show list")
        self._toggle.setCheckable(True)
        self._toggle.setToolTip("List every finding; click one to go to the field")
        self._toggle.setAccessibleName("Show or hide the list of findings")
        self._toggle.toggled.connect(self._on_toggled)
        lay.addWidget(self._toggle)
        self._scroll = QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._scroll.setFrameShape(QFrame.Shape.NoFrame)
        self._scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self._scroll.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        self._scroll.setMinimumHeight(MIN_LIST_HEIGHT)      # no maximum: the list takes the free height, then scrolls
        self._scroll.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self._scroll.setAccessibleName("Findings")
        self._body = QWidget()
        self._body_layout = QVBoxLayout(self._body)
        self._body_layout.setContentsMargins(0, 0, 0, 0)
        self._body_layout.setSpacing(0)
        self._scroll.setWidget(self._body)
        self._scroll.setVisible(False)
        lay.addWidget(self._scroll, 1)
        self.set_pending()

    # ------------------------------------------------------------------ states

    def set_pending(self) -> None:
        self._state = "pending"
        self._summary.setText("checking ...")
        self._summary.setToolTip("")
        set_property(self._summary, "role", "dim")

    def set_unavailable(self, message: str = "") -> None:
        """The validation worker failed: never show 'valid'."""
        self._state = "unavailable"
        self._report = None
        self._summary.setText("%s validation unavailable: see log" % GLYPH_ERROR)
        self._summary.setToolTip(message)
        set_property(self._summary, "role", "error")
        self._clear_rows()

    def set_report(self, report: Any) -> None:
        self._state = "report"
        self._report = report
        counts = report.counts()
        self._summary.setText(summary_text(counts))
        self._summary.setToolTip("")
        set_property(self._summary, "role", "error" if counts.get("error") else "")
        self._fill()

    @property
    def state(self) -> str:
        """``pending``, ``unavailable`` or ``report``."""
        return self._state

    def summary(self) -> str:
        return self._summary.text()

    # ------------------------------------------------------------------ list

    def _clear_rows(self) -> None:
        while self._body_layout.count():
            item = self._body_layout.takeAt(0)
            widget = item.widget()
            if widget is not None:
                widget.setParent(None)
                widget.deleteLater()
        self._rows = []

    def _fill(self) -> None:
        self._clear_rows()
        report = self._report
        if report is None:
            return
        groups: Dict[str, List[Any]] = {}
        for item in report.issues:
            if item.severity == "info":
                continue
            groups.setdefault(item.page or "", []).append(item)
        for page, items in groups.items():
            heading = QLabel(self._page_title(page) if page else "General")
            heading.setProperty("role", "dim")
            self._body_layout.addWidget(heading)
            for it in items:
                glyph = GLYPH_ERROR if it.severity == "error" else GLYPH_WARNING
                text = "%s %s" % (glyph, it.message)
                row = _FindingRow(text, it.line(), it.severity)
                data = (it.page or "", it.field or "", -1 if it.row is None else int(it.row))
                row.activated.connect(lambda d=data: self.issue_activated.emit(d[0], d[1], d[2]))
                self._body_layout.addWidget(row)
                self._rows.append((data[0], data[1], data[2], text, row))
        self._body_layout.addStretch(1)

    def items(self) -> List[Tuple[str, str, int, str]]:
        """Findings as ``(page, field, row, text)`` in display order (tests and accessibility)."""
        return [(p, f, r, t) for p, f, r, t, _ in self._rows]

    def list_visible(self) -> bool:
        return self._toggle.isChecked()

    def set_list_visible(self, visible: bool) -> None:
        self._toggle.setChecked(bool(visible))

    def _on_toggled(self, checked: bool) -> None:
        self._scroll.setVisible(checked)
        self._toggle.setText("Hide list" if checked else "Show list")

    def activate(self, index: int) -> None:
        """Click the finding at *index* of :meth:`items` (tests and keyboard use)."""
        if 0 <= index < len(self._rows):
            self._rows[index][4].activated.emit()
