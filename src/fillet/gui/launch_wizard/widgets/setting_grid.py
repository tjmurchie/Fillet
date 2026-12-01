"""``SettingGrid``: the container of a block of setting rows (a section body, a key card, a settings group).

Every :class:`~.setting_row.SettingRow` lays out its cells on the same fixed column widths (dot, label with its ``?``,
control, hint), so rows stacked in a grid line up column by column. The grid itself only stacks the rows (no spacing)
and paints the alternating band behind every second *visible* row, so a filtered list keeps a clean zebra. The band
colour comes from the style sheet (``qproperty-zebraColor``); without a style sheet it is derived from the palette.
"""
from __future__ import annotations

from typing import List, Optional

from qtpy.QtCore import Property, Qt
from qtpy.QtGui import QColor, QPainter
from qtpy.QtWidgets import QVBoxLayout, QWidget

# Column widths shared by every row (pixels). The control column takes the rest.
DOT_WIDTH = 14
LABEL_WIDTH = 208
HINT_WIDTH = 150
COLUMN_SPACING = 8


class SettingGrid(QWidget):
    """A vertical stack of setting rows with a painted zebra; see the module docstring."""

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setObjectName("settingGrid")
        self._zebra = QColor()
        self._rows: List[QWidget] = []
        self._layout = QVBoxLayout(self)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.setSpacing(0)

    # ------------------------------------------------------------------ rows

    def add_row(self, row: QWidget) -> QWidget:
        """Append *row* (a SettingRow or any row-like widget) to the grid and return it."""
        self._rows.append(row)
        self._layout.addWidget(row)
        return row

    def rows(self) -> List[QWidget]:
        return list(self._rows)

    def count(self) -> int:
        return len(self._rows)

    def layout_(self) -> QVBoxLayout:
        """The vertical layout holding the rows (for callers that must insert a non-row widget between rows)."""
        return self._layout

    # ------------------------------------------------------------------ zebra

    def _get_zebra(self) -> QColor:
        return QColor(self._zebra)

    def _set_zebra(self, colour: QColor) -> None:
        self._zebra = QColor(colour)
        self.update()

    zebraColor = Property(QColor, _get_zebra, _set_zebra)      # set from the style sheet (``qproperty-zebraColor``)

    def zebra_colour(self) -> QColor:
        """The band colour in use: the style sheet's, else the window colour a little lighter (dark) or darker (light)."""
        if self._zebra.isValid():
            return QColor(self._zebra)
        base = self.palette().color(self.backgroundRole())
        return base.lighter(112) if base.lightnessF() < 0.5 else base.darker(104)

    def visible_rows(self) -> List[QWidget]:
        return [r for r in self._rows if not r.isHidden()]

    def paintEvent(self, event: object) -> None:  # noqa: N802
        visible = self.visible_rows()
        if len(visible) < 2:
            return
        painter = QPainter(self)
        try:
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(self.zebra_colour())
            for index, row in enumerate(visible):
                if index % 2 == 1:
                    painter.drawRect(0, row.y(), self.width(), row.height())
        finally:
            painter.end()
