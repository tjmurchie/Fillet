"""``IssueList``: the findings of a validation report as rows with a "Go to <page>" button each.

Used by the Review page's validation card and by the Save-and-launch page's check result. A row shows the severity glyph,
the message (and the suggested fix) and a button that asks the window to jump to the page and field the issue belongs to
(``go_to(page_key, field_id, row)``).
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional

from qtpy.QtCore import Qt, Signal
from qtpy.QtWidgets import (QAbstractScrollArea, QFrame, QHBoxLayout, QLabel, QPushButton, QScrollArea, QVBoxLayout,
                            QWidget)

from ..style import GLYPH_ERROR, GLYPH_WARNING, SPACE_S, set_property

MAX_ROWS = 200
GLYPH_INFO = "i"
PAGE_TITLES = {
    "welcome": "Welcome", "mode": "Mode", "samples": "Samples", "databases": "Databases", "prepare_dbs": "Set up databases",
    "plausibility": "Plausibility", "key-decisions": "Key decisions", "advanced": "Advanced", "compute": "Compute",
    "review": "Review", "launch": "Save and launch", "fossil": "Fossil table", "site": "Site", "tutorial": "Pre-setup",
    "simulation": "Simulation",
}
_ROLE = {"error": "error", "warning": "warn", "info": "dim"}
_GLYPH = {"error": GLYPH_ERROR, "warning": GLYPH_WARNING, "info": GLYPH_INFO}


def scrolled(issue_list: "IssueList", max_height: int = 260) -> QScrollArea:
    """Put *issue_list* in a frameless area with a vertical scroll bar (it grows with its rows up to *max_height*)."""
    area = QScrollArea()
    area.setWidgetResizable(True)
    area.setFrameShape(QFrame.Shape.NoFrame)
    area.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
    area.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
    area.setSizeAdjustPolicy(QAbstractScrollArea.SizeAdjustPolicy.AdjustToContents)
    area.setMaximumHeight(max_height)
    area.setWidget(issue_list)
    area.setAccessibleName("Findings list")
    issue_list.scroll_area = area
    return area


class IssueList(QWidget):
    """See the module docstring."""

    go_to = Signal(str, str, int)         # page key, field id, row (-1: none)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._layout = QVBoxLayout(self)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.setSpacing(SPACE_S // 2)
        self._rows: List[Dict[str, Any]] = []
        self.button_text: Optional[str] = None       # e.g. "Go to cell" on the Samples page (default: "Go to <page>")
        self._empty = QLabel("")
        self._empty.setProperty("role", "dim")
        self._empty.setWordWrap(True)
        self._layout.addWidget(self._empty)

    def set_empty_text(self, text: str) -> None:
        self._empty.setText(text)
        self._empty.setVisible(not self._rows and bool(text))

    def clear(self) -> None:
        while self._layout.count() > 1:
            item = self._layout.takeAt(1)
            widget = item.widget()
            if widget is not None:
                widget.setParent(None)
                widget.deleteLater()
        self._rows = []
        self._empty.setVisible(bool(self._empty.text()))

    def set_issues(self, issues: List[Any]) -> None:
        """Show *issues* (errors first as the report sorts them); more than 200 are summarised in one line."""
        self.clear()
        for issue in issues[:MAX_ROWS]:
            self._add(issue)
        if len(issues) > MAX_ROWS:
            more = QLabel("... and %d more findings (use fillet run --profile <file> --check for the full list)" % (len(issues) - MAX_ROWS))
            more.setProperty("role", "dim")
            more.setWordWrap(True)
            self._layout.addWidget(more)
        self._empty.setVisible(not issues and bool(self._empty.text()))

    def _add(self, issue: Any) -> None:
        holder = QWidget()
        line = QHBoxLayout(holder)
        line.setContentsMargins(0, 0, 0, 0)
        line.setSpacing(SPACE_S)
        glyph = QLabel(_GLYPH.get(issue.severity, "i"))
        glyph.setFixedWidth(16)
        set_property(glyph, "role", _ROLE.get(issue.severity, "dim"))
        glyph.setAccessibleName(issue.severity)
        text = issue.message + ((" (%s)" % issue.fix) if getattr(issue, "fix", None) else "")
        where = PAGE_TITLES.get(issue.page, issue.page)
        label = QLabel(text)
        label.setWordWrap(True)
        label.setTextFormat(Qt.TextFormat.PlainText)
        label.setToolTip("%s [%s]" % (issue.code, where))
        label.setAccessibleName("%s: %s" % (issue.severity, issue.code))
        line.addWidget(glyph, 0, Qt.AlignmentFlag.AlignTop)
        line.addWidget(label, 1)
        button: Optional[QPushButton] = None
        if issue.page and issue.page not in ("review", "launch"):
            button = QPushButton(self.button_text or "Go to %s" % where)
            button.setAutoDefault(False)
            set_property(button, "linkButton", True)
            button.setCursor(Qt.CursorShape.PointingHandCursor)
            row = issue.row if isinstance(getattr(issue, "row", None), int) else -1
            button.clicked.connect(lambda _checked=False, p=issue.page, f=issue.field or "", r=row: self.go_to.emit(p, f, r))
            line.addWidget(button, 0, Qt.AlignmentFlag.AlignTop)
        self._layout.addWidget(holder)
        self._rows.append({"issue": issue, "label": label, "button": button, "glyph": glyph})

    def rows(self) -> List[Dict[str, Any]]:
        return list(self._rows)

    def go_buttons(self) -> List[QPushButton]:
        return [r["button"] for r in self._rows if r["button"] is not None]
