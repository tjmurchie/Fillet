"""``CollapsibleSection``: a titled group of setting rows that opens and closes.

The header shows an arrow, the title and "(N changed)". The rows are created the first time the section is opened
(the Advanced page has hundreds of rows, so building them all up front would be slow). The open/closed state is kept
in the application settings under ``launchWizard/sections/<id>``. A filter can open a section temporarily (not
remembered) and hide the rows that do not match.
"""
from __future__ import annotations

from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Set

from qtpy.QtCore import QSettings, Qt, Signal
from qtpy.QtWidgets import QFrame, QHBoxLayout, QLabel, QSizePolicy, QToolButton, QVBoxLayout, QWidget

from ..style import SPACE_M, SPACE_S, set_property
from .setting_grid import SettingGrid

SETTINGS_PREFIX = "launchWizard/sections/"
ARROW_CLOSED = "▸"
ARROW_OPEN = "▾"


def _settings() -> QSettings:
    return QSettings("TackleBox", "Fillet")


class CollapsibleSection(QWidget):
    """See the module docstring. ``factory(record)`` builds the row of a record (called once per record, lazily)."""

    toggled = Signal(bool)
    rows_created = Signal(list)

    def __init__(self, section_id: str, title: str, records: Sequence[Any], factory: Callable[[Any], QWidget], *,
                 accent: Optional[str] = None, expanded: Optional[bool] = None, persist: bool = True,
                 show_total: bool = False, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.section_id = section_id
        self.title = title
        self.records: List[Any] = list(records)
        self._factory = factory
        self._persist = persist
        self._show_total = bool(show_total)             # the count reads "N settings - M changed" instead of "(M changed)"
        self._rows: Dict[str, QWidget] = {}
        self._changed = 0
        self._allowed: Optional[Set[str]] = None        # None: every record may show
        self._open = False
        self._forced_open = False
        self.setObjectName("section_%s" % section_id)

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
        self.header.setCheckable(False)
        self.header.setMinimumWidth(60)         # a long title is cut instead of widening the whole page
        self.header.clicked.connect(lambda _checked=False: self.toggle())
        head.addWidget(self.header, 1)
        self.count_label = QLabel("")
        self.count_label.setProperty("role", "dim")
        self.count_label.setAccessibleName("Changed count")
        head.addWidget(self.count_label)
        outer.addLayout(head)

        self.body = QFrame()
        self.body.setObjectName("sectionBody")
        if accent:
            self.body.setStyleSheet("QFrame#sectionBody { border-left: 2px solid %s; }" % accent)
        body_lay = QVBoxLayout(self.body)
        body_lay.setContentsMargins(SPACE_M, 0, 0, SPACE_S)
        body_lay.setSpacing(0)
        self._body_layout = body_lay
        self.grid = SettingGrid()               # one grid per section: the rows line up and carry the zebra
        body_lay.addWidget(self.grid)
        outer.addWidget(self.body)
        self.body.setVisible(False)

        if expanded is None and persist:
            expanded = str(_settings().value(SETTINGS_PREFIX + section_id, False)).lower() in ("true", "1")
        self._update_header()
        if expanded:
            self.set_expanded(True, persist=False)

    # ------------------------------------------------------------------ state

    def is_expanded(self) -> bool:
        return self._open or self._forced_open

    def rows_built(self) -> bool:
        return bool(self._rows) or not self.records

    def toggle(self) -> None:
        self.set_expanded(not self._open)

    def set_expanded(self, expanded: bool, *, persist: bool = True) -> None:
        """Open or close the section. The first opening creates the rows. A user choice is remembered."""
        self._open = bool(expanded)
        if persist and self._persist:
            _settings().setValue(SETTINGS_PREFIX + self.section_id, self._open)
        self._apply_open()
        self.toggled.emit(self._open)

    def force_open(self, forced: bool) -> None:
        """Open the section while a filter is active, without changing the remembered state."""
        if self._forced_open == bool(forced):
            return
        self._forced_open = bool(forced)
        self._apply_open()

    def _apply_open(self) -> None:
        showing = self._open or self._forced_open
        if showing:
            self._ensure_rows()
        self.body.setVisible(showing)
        self._update_header()

    def _update_header(self) -> None:
        showing = self._open or self._forced_open
        self.header.setText("%s %s" % (ARROW_OPEN if showing else ARROW_CLOSED, self.title.replace("&", "&&")))
        self.header.setAccessibleName("%s section, %s" % (self.title, "open" if showing else "closed"))
        self.header.setToolTip("Click to %s this section" % ("close" if self._open else "open"))

    # ------------------------------------------------------------------ rows

    def _ensure_rows(self) -> None:
        if self._rows or not self.records:
            return
        created: List[QWidget] = []
        for rec in self.records:
            row = self._factory(rec)
            self._rows[rec.id] = row
            self.grid.add_row(row)
            if self._allowed is not None and rec.id not in self._allowed:
                row.setVisible(False)
            created.append(row)
        self.rows_created.emit(created)

    def rows(self) -> List[QWidget]:
        """The rows built so far (none until the section was opened)."""
        return list(self._rows.values())

    def row_for(self, option_id: str) -> Optional[QWidget]:
        return self._rows.get(option_id)

    def set_allowed(self, ids: Optional[Iterable[str]]) -> int:
        """Show only the rows whose id is in *ids* (None shows all). Only rows whose visibility changes are touched.
        Returns the number of records that are allowed; the section hides itself when there are none."""
        self._allowed = None if ids is None else set(ids)
        count = len(self.records) if self._allowed is None else sum(1 for r in self.records if r.id in self._allowed)
        for rid, row in self._rows.items():
            want = self._allowed is None or rid in self._allowed
            if row.isHidden() == want:             # isHidden: explicitly hidden by us
                row.setVisible(want)
        if self.isHidden() == (count > 0):
            self.setVisible(count > 0)
        return count

    def allowed_count(self) -> int:
        if self._allowed is None:
            return len(self.records)
        return sum(1 for r in self.records if r.id in self._allowed)

    # ------------------------------------------------------------------ count

    def set_changed_count(self, count: int) -> None:
        self._changed = int(count)
        if self._show_total:
            total = self.allowed_count()
            self.count_label.setText("%d setting%s%s" % (total, "" if total == 1 else "s", " · %d changed" % count if count else ""))
        else:
            self.count_label.setText("(%d changed)" % count if count else "")
        set_property(self.count_label, "role", "changed" if count else "dim")

    def changed_count(self) -> int:
        return self._changed
