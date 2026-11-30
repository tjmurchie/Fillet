"""W60: 'Style...' dialog of the Damage tab: live-edits a :class:`DamageStyle` (presets, colours, widths, fill, grid,
fonts, legend position, interior line, per-node palette).  Every change is emitted at once (``styleChanged``)."""
from __future__ import annotations

from dataclasses import replace
from typing import Dict

from qtpy.QtCore import Qt, Signal
from qtpy.QtGui import QColor
from qtpy.QtWidgets import (QCheckBox, QColorDialog, QComboBox, QDialog, QDoubleSpinBox, QFormLayout, QHBoxLayout,
                            QLabel, QPushButton, QVBoxLayout, QWidget)

from .damage_style import LEGEND_POSITIONS, PALETTES, DamageStyle, make_preset, preset_names


class _ColorButton(QPushButton):
    colorChanged = Signal(str)

    def __init__(self, color: str, parent=None):
        super().__init__(parent)
        self.setFixedSize(46, 22)
        self._c = color
        self._paint()
        self.clicked.connect(self._pick)

    def color(self) -> str:
        return self._c

    def set_color(self, c: str) -> None:
        self._c = c
        self._paint()

    def _paint(self) -> None:
        self.setStyleSheet(f"QPushButton {{ background: {self._c}; border: 1px solid #7890a0; border-radius: 3px; }}")
        self.setToolTip(self._c)

    def _pick(self) -> None:
        col = QColorDialog.getColor(QColor(self._c), self, "Pick a colour")
        if col.isValid():
            self.set_color(col.name())
            self.colorChanged.emit(col.name())


class DamageStyleDialog(QDialog):
    styleChanged = Signal(object)

    def __init__(self, style: DamageStyle, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Damage plot style")
        self._style = replace(style, palette=list(style.palette))
        self._building = True
        lay = QVBoxLayout(self)
        form = QFormLayout()
        lay.addLayout(form)

        self.preset = QComboBox()
        self.preset.addItems(preset_names())
        self.preset.addItem("Custom")
        self.preset.setToolTip("GUI dark follows the app theme; PDF style and Publication white copy the look of the "
                               "exported damage PDF pages.")
        form.addRow("Preset", self.preset)

        self.btn: Dict[str, _ColorButton] = {}
        for key, label in (("ct_color", "C to T curve"), ("ga_color", "G to A curve"), ("fld_color", "Fragment length bars"),
                           ("bg", "Background"), ("axis", "Axis and text"), ("grid", "Grid lines")):
            b = _ColorButton(getattr(self._style, key))
            b.colorChanged.connect(lambda c, k=key: self._set(k, c))
            self.btn[key] = b
            form.addRow(label, b)

        self.use_theme = QCheckBox("Follow the app theme (background, axes, grid)")
        self.use_theme.toggled.connect(lambda v: self._set("use_app_theme", bool(v)))
        form.addRow(self.use_theme)
        self.grid_on = QCheckBox("Show grid")
        self.grid_on.toggled.connect(lambda v: self._set("grid_on", bool(v)))
        self.grid_dashed = QCheckBox("Dashed grid")
        self.grid_dashed.toggled.connect(lambda v: self._set("grid_dashed", bool(v)))
        row = QHBoxLayout()
        row.addWidget(self.grid_on)
        row.addWidget(self.grid_dashed)
        form.addRow(row)
        self.fill_on = QCheckBox("Fill under the curves")
        self.fill_on.toggled.connect(lambda v: self._set("fill_on", bool(v)))
        self.fill_alpha = QDoubleSpinBox()
        self.fill_alpha.setRange(0.0, 1.0)
        self.fill_alpha.setSingleStep(0.05)
        self.fill_alpha.valueChanged.connect(lambda v: self._set("fill_alpha", float(v)))
        row = QHBoxLayout()
        row.addWidget(self.fill_on)
        row.addWidget(QLabel("opacity"))
        row.addWidget(self.fill_alpha)
        form.addRow(row)
        self.line_width = QDoubleSpinBox()
        self.line_width.setRange(0.3, 8.0)
        self.line_width.setSingleStep(0.25)
        self.line_width.valueChanged.connect(lambda v: self._set("line_width", float(v)))
        form.addRow("Line width", self.line_width)
        self.font_scale = QDoubleSpinBox()
        self.font_scale.setRange(0.5, 3.0)
        self.font_scale.setSingleStep(0.1)
        self.font_scale.valueChanged.connect(lambda v: self._set("font_scale", float(v)))
        form.addRow("Font size (x)", self.font_scale)
        self.points = QCheckBox("Show a dot at each position")
        self.points.toggled.connect(lambda v: self._set("show_points", bool(v)))
        form.addRow(self.points)
        self.interior = QCheckBox("Show interior level (dashed: mean of positions 11-25, the undamaged part of the read)")
        self.interior.toggled.connect(lambda v: self._set("show_interior", bool(v)))
        form.addRow(self.interior)
        self.legend = QComboBox()
        self.legend.addItems(list(LEGEND_POSITIONS))
        self.legend.currentTextChanged.connect(lambda v: self._set("legend_pos", v))
        form.addRow("Legend", self.legend)

        self.palette = QComboBox()
        self.palette.addItems(list(PALETTES))
        self.palette.currentTextChanged.connect(self._palette_changed)
        form.addRow("Node palette", self.palette)
        prow = QHBoxLayout()
        self.pal_btns = []
        for i in range(8):
            b = _ColorButton("#888888")
            b.setFixedSize(28, 22)
            b.colorChanged.connect(lambda c, i=i: self._palette_color(i, c))
            self.pal_btns.append(b)
            prow.addWidget(b)
        form.addRow(prow)
        self.pal_override = QCheckBox("Colour nodes from this palette (instead of the node chips)")
        self.pal_override.toggled.connect(lambda v: self._set("palette_override", bool(v)))
        form.addRow(self.pal_override)

        bottom = QHBoxLayout()
        bottom.addStretch()
        close = QPushButton("Close")
        close.clicked.connect(self.accept)
        bottom.addWidget(close)
        lay.addLayout(bottom)

        self.preset.currentTextChanged.connect(self._preset_changed)
        self._sync_widgets()
        self._building = False

    # ------------------------------------------------------------------
    def style(self) -> DamageStyle:
        return self._style

    def _emit(self) -> None:
        self.styleChanged.emit(self._style)

    def _set(self, key: str, value) -> None:
        if self._building:
            return
        setattr(self._style, key, value)
        if self._style.preset != "Custom":
            self._style.preset = "Custom"
            self._building = True
            self.preset.setCurrentText("Custom")
            self._building = False
        self._emit()

    def _preset_changed(self, name: str) -> None:
        if self._building or name == "Custom":
            return
        self._style = make_preset(name)
        self._building = True
        self._sync_widgets()
        self._building = False
        self._emit()

    def _palette_changed(self, name: str) -> None:
        if self._building:
            return
        self._style.palette_name = name
        self._style.palette = list(PALETTES.get(name, self._style.palette))
        self._building = True
        self._sync_palette()
        self._building = False
        self._emit()

    def _palette_color(self, i: int, c: str) -> None:
        if self._building:
            return
        pal = list(self._style.palette)
        while len(pal) < 8:
            pal.append("#888888")
        pal[i] = c
        self._style.palette = pal
        self._emit()

    def _sync_palette(self) -> None:
        pal = list(self._style.palette) + ["#888888"] * 8
        for b, c in zip(self.pal_btns, pal):
            b.set_color(c)

    def _sync_widgets(self) -> None:
        s = self._style
        self.preset.setCurrentText(s.preset if s.preset in preset_names() else "Custom")
        for k, b in self.btn.items():
            b.set_color(getattr(s, k))
        self.use_theme.setChecked(s.use_app_theme)
        self.grid_on.setChecked(s.grid_on)
        self.grid_dashed.setChecked(s.grid_dashed)
        self.fill_on.setChecked(s.fill_on)
        self.fill_alpha.setValue(s.fill_alpha)
        self.line_width.setValue(s.line_width)
        self.font_scale.setValue(s.font_scale)
        self.points.setChecked(s.show_points)
        self.interior.setChecked(s.show_interior)
        self.legend.setCurrentText(s.legend_pos)
        self.palette.setCurrentText(s.palette_name if s.palette_name in PALETTES else "Fillet default")
        self.pal_override.setChecked(s.palette_override)
        self._sync_palette()
