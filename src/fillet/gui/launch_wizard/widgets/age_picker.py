"""Single-value age picker: era presets, a number with a yr / ka / Ma switch, and a compact era strip.

Inspired by the timeline widget of PalaeoSCOPE (TackleBox, AGPL-3.0-or-later, the same licence as this project), reduced
to one age. The eras are the ones the plausibility table builder distinguishes (``plausibility._AGE_TABLE``, read through
``fillet.wizard.sitegeo.age_bands``), so the labels match what the tool does with the age. The stored value is always
whole years before present; the unit switch only changes how it is shown.

The strip uses a piecewise scale: linear from 0 to 11.7 ka (the Holocene), then logarithmic out to 600 Ma.

Signal: ``age_changed(int)`` with the age in years, emitted only when the user changes the value.
"""
from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Tuple

from qtpy.QtCore import QPointF, QRectF, Qt, Signal
from qtpy.QtGui import QColor, QFont, QPainter, QPen
from qtpy.QtWidgets import QComboBox, QDoubleSpinBox, QHBoxLayout, QLabel, QVBoxLayout, QWidget

from fillet.gui.launch_wizard import style
from fillet.wizard import sitegeo

UNITS: Tuple[Tuple[str, float], ...] = (("yr", 1.0), ("ka", 1_000.0), ("Ma", 1_000_000.0))
MAX_YEARS = 600_000_000
LINEAR_END = 11_700.0          # end of the linear part of the strip
LINEAR_FRACTION = 0.30         # share of the strip width used by the linear part
LOG_START = LINEAR_END

# One representative age per era band, by band label (what the era presets jump to).
_PRESET_YEARS: Dict[str, int] = {
    "Holocene": 6_000, "late Pleistocene": 50_000, "Pleistocene": 1_000_000, "Pliocene": 4_000_000,
    "Neogene": 15_000_000, "Cenozoic": 45_000_000, "Mesozoic": 150_000_000,
}
CUSTOM_LABEL = "Custom value"


def _unit_factor(unit: str) -> float:
    for name, factor in UNITS:
        if name == unit:
            return factor
    raise ValueError("unknown age unit %r" % (unit,))


def age_to_fraction(years: float) -> float:
    """Position of *years* along the strip, 0 to 1 (linear to 11.7 ka, logarithmic beyond)."""
    years = max(0.0, min(float(years), MAX_YEARS))
    if years <= LINEAR_END:
        return LINEAR_FRACTION * years / LINEAR_END
    span = math.log10(MAX_YEARS) - math.log10(LOG_START)
    return LINEAR_FRACTION + (1.0 - LINEAR_FRACTION) * (math.log10(years) - math.log10(LOG_START)) / span


def fraction_to_age(fraction: float) -> float:
    """Inverse of :func:`age_to_fraction`."""
    fraction = max(0.0, min(1.0, float(fraction)))
    if fraction <= LINEAR_FRACTION:
        return LINEAR_END * fraction / LINEAR_FRACTION
    span = math.log10(MAX_YEARS) - math.log10(LOG_START)
    return 10 ** (math.log10(LOG_START) + span * (fraction - LINEAR_FRACTION) / (1.0 - LINEAR_FRACTION))


def round_age(years: float) -> int:
    """Round a dragged age to three significant figures so a drag gives a tidy number."""
    years = max(0.0, float(years))
    if years < 100:
        return int(round(years))
    digits = int(math.floor(math.log10(years))) - 2
    return int(round(years, -digits))


def format_years(years: int) -> str:
    """Short readable age: ``850 yr``, ``14 ka``, ``2.6 Ma``."""
    years = int(years)
    if years < 1_000:
        return "%d yr" % years
    if years < 1_000_000:
        return "%s ka" % ("%.4g" % (years / 1_000.0))
    return "%s Ma" % ("%.4g" % (years / 1_000_000.0))


class EraStrip(QWidget):
    """Era bands along a piecewise scale with a draggable marker."""

    valueChanged = Signal(int)

    def __init__(self, parent: Optional[QWidget] = None, theme: Optional[str] = None):
        super().__init__(parent)
        self.setObjectName("eraStrip")
        self.setMinimumHeight(40)
        self.setMouseTracking(False)
        self._theme = theme
        self._years = 0
        self._bands = self._band_edges()
        self.setAccessibleName("Era strip")

    @staticmethod
    def _band_edges() -> List[Dict[str, Any]]:
        out, lo = [], 0.0
        for band in sitegeo.age_bands():
            hi = min(float(band["max_years"]), float(MAX_YEARS))
            out.append({"lo": lo, "hi": hi, "label": band["label"], "scale": band["scale"]})
            lo = hi
        return out

    def set_theme(self, theme: Optional[str]) -> None:
        self._theme = theme
        self.update()

    def set_years(self, years: int) -> None:
        self._years = int(years)
        self.update()

    def _track(self) -> QRectF:
        return QRectF(6, 4, max(10, self.width() - 12), max(14, self.height() - 22))

    def _x_of(self, years: float) -> float:
        t = self._track()
        return t.left() + t.width() * age_to_fraction(years)

    def _years_at(self, x: float) -> int:
        t = self._track()
        return round_age(fraction_to_age((x - t.left()) / t.width()))

    def band_at(self, years: float) -> Optional[Dict[str, Any]]:
        for band in self._bands:
            if years <= band["hi"]:
                return band
        return self._bands[-1] if self._bands else None

    def _event_x(self, event) -> float:
        return (event.position() if hasattr(event, "position") else QPointF(event.pos())).x()

    def mousePressEvent(self, event) -> None:                                      # noqa: N802
        if event.button() == Qt.MouseButton.LeftButton:
            self._move_to(self._event_x(event))
            event.accept()

    def mouseMoveEvent(self, event) -> None:                                       # noqa: N802
        if event.buttons() & Qt.MouseButton.LeftButton:
            self._move_to(self._event_x(event))

    def _move_to(self, x: float) -> None:
        years = self._years_at(x)
        if years != self._years:
            self._years = years
            self.update()
            self.valueChanged.emit(years)

    def paintEvent(self, event) -> None:                                           # noqa: N802
        theme = self._theme or getattr(self.window(), "theme", None) or style.current_theme_name()
        tk = style.tokens(theme)
        base, text, accent = QColor(tk["base"]), QColor(tk["text"]), QColor(tk["key"])
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.fillRect(self.rect(), QColor(tk["window"]))
        t = self._track()
        font = QFont(self.font())
        font.setPixelSize(style.FONT_SMALL - 1)
        p.setFont(font)
        fm = p.fontMetrics()
        for i, band in enumerate(self._bands):
            x0, x1 = self._x_of(band["lo"]), self._x_of(band["hi"])
            tint = QColor(text)
            tint.setAlpha(34 if i % 2 == 0 else 72)
            rect = QRectF(x0, t.top(), max(1.0, x1 - x0), t.height())
            p.setPen(QPen(QColor(tk["border"]), 1))
            p.setBrush(base)
            p.drawRect(rect)
            p.setBrush(tint)
            p.drawRect(rect)
            label = fm.elidedText(band["label"], Qt.TextElideMode.ElideRight, int(rect.width()) - 4)
            if label and rect.width() > 26:
                p.setPen(text)
                p.drawText(rect, int(Qt.AlignmentFlag.AlignCenter), label)
        mark = self._x_of(self._years)
        p.setPen(QPen(accent, 2.5))
        p.drawLine(QPointF(mark, t.top() - 3), QPointF(mark, t.bottom() + 3))
        p.setBrush(accent)
        p.setPen(Qt.PenStyle.NoPen)
        p.drawEllipse(QPointF(mark, t.bottom() + 5), 4.0, 4.0)
        p.setPen(QColor(tk["dim"]))
        for years, name in ((0, "0"), (11_700, "11.7 ka"), (126_000, "126 ka"), (2_600_000, "2.6 Ma"),
                            (66_000_000, "66 Ma")):
            x = self._x_of(years)
            w = fm.horizontalAdvance(name)
            p.drawText(QPointF(min(max(x - w / 2, 2), self.width() - w - 2), self.height() - 2), name)
        p.end()


class AgePicker(QWidget):
    """Age of the site: era preset, number with unit, and era strip. The stored value is integer years."""

    age_changed = Signal(int)

    def __init__(self, parent: Optional[QWidget] = None, theme: Optional[str] = None, show_strip: bool = True):
        super().__init__(parent)
        self.setObjectName("agePicker")
        self._years = 0
        self._unit = "yr"
        self._updating = False
        self._bands = sitegeo.age_bands()

        self.preset = QComboBox(self)
        self.preset.setAccessibleName("Era preset")
        self.preset.addItem(CUSTOM_LABEL, None)
        self.preset.addItem("Present day", 0)
        for band in self._bands:
            years = _PRESET_YEARS.get(band["label"])
            if years is not None:
                self.preset.addItem("%s (about %s)" % (band["label"], format_years(years)), years)
        self.preset.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.preset.setMinimumContentsLength(10)          # a long era name is cut instead of widening the whole page
        self.preset.activated.connect(self._on_preset)

        self.spin = QDoubleSpinBox(self)
        self.spin.setAccessibleName("Age")
        self.spin.setKeyboardTracking(False)
        self.spin.setAlignment(Qt.AlignmentFlag.AlignRight)
        self.spin.valueChanged.connect(self._on_spin)       # with keyboard tracking off: on commit and on steps

        self.unit = QComboBox(self)
        self.unit.setAccessibleName("Age unit")
        for name, _ in UNITS:
            self.unit.addItem(name, name)
        self.unit.activated.connect(self._on_unit)

        self.era_label = QLabel(self)
        self.era_label.setProperty("role", "dim")
        self.era_label.setWordWrap(True)

        self.strip: Optional[EraStrip] = EraStrip(self, theme) if show_strip else None
        if self.strip is not None:
            self.strip.valueChanged.connect(self._on_strip)

        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(self.spin, 1)
        row.addWidget(self.unit)
        row.addWidget(self.preset, 2)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(style.SPACE_S)
        lay.addLayout(row)
        if self.strip is not None:
            lay.addWidget(self.strip)
        lay.addWidget(self.era_label)
        self._refresh()

    # ------------------------------------------------------------------------------------------ API
    def age_years(self) -> int:
        return self._years

    def set_age_years(self, years: float) -> None:
        """Set the age without emitting ``age_changed``."""
        self._years = int(max(0, min(MAX_YEARS, round(float(years)))))
        self._refresh()

    def unit_name(self) -> str:
        return self._unit

    def set_unit(self, unit: str) -> None:
        """Show the age in *unit*; the stored years do not change."""
        _unit_factor(unit)
        self._unit = unit
        self.unit.setCurrentIndex(self.unit.findData(unit))
        self._refresh()

    def set_theme(self, theme: Optional[str]) -> None:
        if self.strip is not None:
            self.strip.set_theme(theme)

    def era_name(self) -> str:
        return sitegeo.age_label(self._years)

    # ------------------------------------------------------------------------------------------ internals
    def _decimals(self) -> int:
        return {"yr": 0, "ka": 3, "Ma": 4}[self._unit]

    def _refresh(self) -> None:
        factor = _unit_factor(self._unit)
        self._updating = True
        try:
            self.spin.setDecimals(self._decimals())
            self.spin.setRange(0, MAX_YEARS / factor)
            self.spin.setSingleStep(100.0 if self._unit == "yr" else 0.1)
            self.spin.setSuffix(" " + self._unit + " BP")
            self.spin.setValue(self._years / factor)
            idx = self.preset.findData(self._years)
            self.preset.setCurrentIndex(idx if idx >= 0 else 0)
            if self.strip is not None:
                self.strip.set_years(self._years)
        finally:
            self._updating = False
        scale = sitegeo.age_scale(self._years)
        text = "%s: search area grows by a factor of %s." % (self.era_name(), ("%g" % scale))
        self.era_label.setText(text)
        tip = "Age in years before present (%s). %s" % (format_years(self._years), text)
        for w in (self.spin, self.unit, self.preset, self.strip):
            if w is not None:
                w.setToolTip(tip)

    def _set_from_user(self, years: int) -> None:
        years = int(max(0, min(MAX_YEARS, years)))
        if years == self._years:
            self._refresh()
            return
        self._years = years
        self._refresh()
        self.age_changed.emit(years)

    def _on_spin(self, _value: float = 0.0) -> None:
        if self._updating:
            return
        self._set_from_user(int(round(self.spin.value() * _unit_factor(self._unit))))

    def _on_unit(self, index: int) -> None:
        self._unit = str(self.unit.itemData(index))
        self._refresh()

    def _on_preset(self, index: int) -> None:
        years = self.preset.itemData(index)
        if years is not None:
            self._set_from_user(int(years))

    def _on_strip(self, years: int) -> None:
        self._set_from_user(years)
