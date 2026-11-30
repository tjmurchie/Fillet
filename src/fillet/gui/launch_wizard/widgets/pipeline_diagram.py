"""``PipelineDiagram``: the Fillet pipeline drawn with QPainter.

Eight boxes (Reads, Stage 0 to Stage 5, Reports) joined by arrows. Stage colours come from the logo palette in the style
tokens. Stages that the chosen workflow skips are dimmed, the stage the current page configures is outlined, a tooltip gives
one sentence per stage, and a click (or Enter on the keyboard-focused box) emits ``stage_activated(topic)`` so the help
panel can show that stage's manual excerpt. The compact variant is a 26 px strip of the six numbered stages.

Keyboard: Tab focuses the diagram; Left/Right (and Up/Down, Home/End) move between boxes; Enter or Space opens the topic.

Everything that decides what is drawn (stages, sentences, dimming) comes from :mod:`fillet.wizard.helpcore`.
"""
from __future__ import annotations

from typing import Any, Dict, List, Mapping, Optional, Sequence

from qtpy.QtCore import QEvent, QPointF, QRectF, QSize, Qt, Signal
from qtpy.QtGui import QBrush, QColor, QFont, QPainter, QPainterPath, QPen, QPolygonF
from qtpy.QtWidgets import QSizePolicy, QToolTip, QWidget

from fillet.wizard import helpcore

from .. import style

# Colours of the stage boxes, in the order of the logo palette (stage 0 .. stage 5).
STAGE_COLOUR_KEYS = ("blue", "teal", "green", "yellow", "orange", "red")
FULL_BOX_HEIGHT = 62
FULL_ROW_GAP = 26
ARROW_GAP = 16
COMPACT_HEIGHT = 26
ONE_ROW_MIN_WIDTH = 900
DIM_ALPHA = 0.28


def _flags(*flags: Any) -> int:
    """Combine Qt flag members into the plain int that ``QPainter.drawText`` takes (PyQt5 and PyQt6)."""
    total = 0
    for flag in flags:
        total |= int(getattr(flag, "value", flag))
    return total


class PipelineDiagram(QWidget):
    """See the module docstring."""

    stage_activated = Signal(str)       # help topic of the clicked stage ("overview", "stage3", ...)
    stage_hovered = Signal(str)         # key of the box under the pointer ("" when none)

    def __init__(self, compact: bool = False, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._compact = bool(compact)
        self._stages: List[helpcore.Stage] = [s for s in helpcore.STAGES if (not compact or s.number is not None)]
        self._active: set = set(helpcore.active_stage_keys("batch"))
        self._current: Optional[str] = None
        self._focus_index = 0
        self._hover: Optional[str] = None
        self._press: Optional[str] = None
        self._rects: Dict[str, QRectF] = {}
        self._rows = 1
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.setAccessibleName("Pipeline diagram" if not compact else "Pipeline strip")
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Minimum)
        self.setObjectName("pipelineStrip" if compact else "pipelineDiagram")
        if compact:
            self.setFixedHeight(COMPACT_HEIGHT)
        self._update_description()

    # ------------------------------------------------------------------ model

    @property
    def compact(self) -> bool:
        return self._compact

    def stage_keys(self) -> List[str]:
        return [s.key for s in self._stages]

    def set_workflow(self, workflow: str, options: Optional[Mapping[str, Any]] = None) -> None:
        """Dim the stages that a run of *workflow* (and a ``from-stage`` option) skips."""
        self.set_active_keys(helpcore.active_stage_keys(workflow, options))

    def set_active_keys(self, keys: Sequence[str]) -> None:
        keys_set = set(keys)
        if keys_set != self._active:
            self._active = keys_set
            self._update_description()
            self.update()

    def active_keys(self) -> List[str]:
        return [k for k in self.stage_keys() if k in self._active]

    def is_active(self, key: str) -> bool:
        return key in self._active

    def set_current_stage(self, number: Optional[int]) -> None:
        """Outline the box of pipeline stage *number* (None: nothing outlined)."""
        stage = helpcore.stage_by_number(number)
        key = stage.key if stage is not None else None
        if key != self._current:
            self._current = key
            self._update_description()
            self.update()

    def current_key(self) -> Optional[str]:
        return self._current

    def tooltip_for(self, key: str) -> str:
        stage = helpcore.stage_by_key(key)
        if stage is None:
            return ""
        text = stage.sentence
        if key not in self._active:
            text += " This run does not use it."
        return text

    def _update_description(self) -> None:
        parts = []
        for stage in self._stages:
            name = ("Stage %d, %s" % (stage.number, stage.title)) if stage.number is not None else stage.title
            flags = []
            if stage.key not in self._active:
                flags.append("skipped")
            if stage.key == self._current:
                flags.append("this page")
            parts.append(name + ((" (%s)" % ", ".join(flags)) if flags else ""))
        self.setAccessibleDescription("; ".join(parts))

    # ------------------------------------------------------------------ geometry

    def hasHeightForWidth(self) -> bool:  # noqa: N802
        return not self._compact

    def _rows_for(self, width: int) -> int:
        return 1 if (self._compact or width >= ONE_ROW_MIN_WIDTH) else 2

    def heightForWidth(self, width: int) -> int:  # noqa: N802
        if self._compact:
            return COMPACT_HEIGHT
        rows = self._rows_for(width)
        return rows * FULL_BOX_HEIGHT + (rows - 1) * FULL_ROW_GAP + 6

    def sizeHint(self) -> QSize:  # noqa: N802
        if self._compact:
            return QSize(260, COMPACT_HEIGHT)
        return QSize(640, self.heightForWidth(640))

    def minimumSizeHint(self) -> QSize:  # noqa: N802
        if self._compact:
            return QSize(180, COMPACT_HEIGHT)
        return QSize(360, self.heightForWidth(360))

    def _layout_boxes(self) -> None:
        w, h = float(self.width()), float(self.height())
        n = len(self._stages)
        self._rows = self._rows_for(int(w))
        per_row = n if self._rows == 1 else (n + 1) // 2
        gap = 6.0 if self._compact else float(ARROW_GAP)
        box_w = (w - 2.0 - gap * (per_row - 1)) / per_row
        box_h = float(h - 2) if self._compact else float(FULL_BOX_HEIGHT)
        rects: Dict[str, QRectF] = {}
        for i, stage in enumerate(self._stages):
            row, col = divmod(i, per_row)
            x = 1.0 + col * (box_w + gap)
            y = 1.0 + row * (box_h + FULL_ROW_GAP) + (2.0 if not self._compact else 0.0)
            rects[stage.key] = QRectF(x, y, box_w, box_h)
        self._rects = rects

    def resizeEvent(self, event: Any) -> None:  # noqa: N802
        super().resizeEvent(event)
        previous = self._rows
        self._layout_boxes()
        if previous != self._rows and not self._compact:
            self.updateGeometry()

    def stage_rect(self, key: str) -> QRectF:
        """Rectangle of a box in widget coordinates (valid after the widget has a size)."""
        if not self._rects:
            self._layout_boxes()
        return QRectF(self._rects.get(key, QRectF()))

    def stage_at(self, pos: Any) -> Optional[str]:
        """Key of the box under *pos* (a QPoint or QPointF), or None."""
        if not self._rects:
            self._layout_boxes()
        point = QPointF(pos)
        for key, rect in self._rects.items():
            if rect.contains(point):
                return key
        return None

    # ------------------------------------------------------------------ colours

    def _tokens(self) -> Dict[str, Any]:
        theme = getattr(self.window(), "theme", None) or style.current_theme_name()
        return style.tokens(theme)

    def _stage_colour(self, stage: helpcore.Stage, tk: Mapping[str, Any]) -> QColor:
        if stage.number is None:
            return QColor(tk["panel"] if stage.key == "reads" else tk["alt"])
        return QColor(tk[STAGE_COLOUR_KEYS[stage.number]])

    @staticmethod
    def _text_on(fill: QColor) -> QColor:
        lum = 0.2126 * fill.redF() + 0.7152 * fill.greenF() + 0.0722 * fill.blueF()
        return QColor("#10161c") if lum > 0.55 else QColor("#ffffff")

    # ------------------------------------------------------------------ painting

    def paintEvent(self, event: Any) -> None:  # noqa: N802
        if not self._rects:
            self._layout_boxes()
        tk = self._tokens()
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)
        self._paint_arrows(p, tk)
        base = self.font()
        for index, stage in enumerate(self._stages):
            self._paint_box(p, stage, index, tk, base)
        p.end()

    def _paint_arrows(self, p: QPainter, tk: Mapping[str, Any]) -> None:
        pen = QPen(QColor(tk["dim"]))
        pen.setWidthF(1.6)
        p.setPen(pen)
        p.setBrush(QBrush(QColor(tk["dim"])))
        keys = [s.key for s in self._stages]
        per_row = len(keys) if self._rows == 1 else (len(keys) + 1) // 2
        for i in range(len(keys) - 1):
            a, b = self._rects[keys[i]], self._rects[keys[i + 1]]
            if (i + 1) % per_row == 0 and self._rows == 2:
                # wrap: down from the end of row one, left, then down into the first box of row two
                mid_y = a.bottom() + FULL_ROW_GAP / 2.0
                path = QPainterPath(QPointF(a.center().x(), a.bottom()))
                path.lineTo(a.center().x(), mid_y)
                path.lineTo(b.center().x(), mid_y)
                path.lineTo(b.center().x(), b.top() - 1)
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.drawPath(path)
                p.setBrush(QBrush(QColor(tk["dim"])))
                self._arrow_head(p, QPointF(b.center().x(), b.top() - 1), 90.0)
            else:
                y = a.center().y()
                x0, x1 = a.right() + 1, b.left() - 1
                p.drawLine(QPointF(x0, y), QPointF(x1 - 3, y))
                self._arrow_head(p, QPointF(x1, y), 0.0)

    @staticmethod
    def _arrow_head(p: QPainter, tip: QPointF, angle: float) -> None:
        """Small triangle with its tip at *tip*; *angle* 0 points right, 90 points down."""
        size = 5.0
        pts = [QPointF(0, 0), QPointF(-size * 1.4, -size * 0.8), QPointF(-size * 1.4, size * 0.8)]
        p.save()
        p.translate(tip)
        p.rotate(angle)
        p.drawPolygon(QPolygonF(pts))
        p.restore()

    def _paint_box(self, p: QPainter, stage: helpcore.Stage, index: int, tk: Mapping[str, Any], base: QFont) -> None:
        rect = self._rects[stage.key]
        active = stage.key in self._active
        fill = self._stage_colour(stage, tk)
        text_colour = self._text_on(fill) if stage.number is not None else QColor(tk["text"])
        hovered = stage.key == self._hover
        if not active:
            fill = QColor(fill)
            fill.setAlphaF(DIM_ALPHA)
            text_colour = QColor(tk["dim"])
        elif hovered:
            fill = fill.lighter(112)
        radius = float(tk["radius"] + 2)
        border = QColor(tk["border"])
        pen = QPen(border)
        pen.setWidthF(1.0)
        if stage.key == self._current:
            pen = QPen(QColor(tk["text"]))
            pen.setWidthF(3.0)
        p.setPen(pen)
        p.setBrush(QBrush(fill))
        p.drawRoundedRect(rect, radius, radius)
        if self.hasFocus() and index == self._focus_index:
            focus_pen = QPen(QColor(tk["accent"]))
            focus_pen.setWidthF(2.0)
            focus_pen.setStyle(Qt.PenStyle.DashLine)
            p.setPen(focus_pen)
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.drawRoundedRect(rect.adjusted(-2, -2, 2, 2), radius + 2, radius + 2)
        p.setPen(QPen(text_colour))
        if self._compact:
            font = QFont(base)
            font.setBold(True)
            font.setPixelSize(style.FONT_SMALL + 1)
            p.setFont(font)
            p.drawText(rect, _flags(Qt.AlignmentFlag.AlignCenter), str(stage.number))
            return
        pad = 4.0
        inner = rect.adjusted(pad, pad, -pad, -pad)
        title_font = QFont(base)
        title_font.setBold(True)
        title_font.setPixelSize(style.FONT_BODY)
        p.setFont(title_font)
        head = ("%d  %s" % (stage.number, stage.title)) if stage.number is not None else stage.title
        flags = _flags(Qt.AlignmentFlag.AlignHCenter, Qt.AlignmentFlag.AlignTop, Qt.TextFlag.TextWordWrap)
        title_rect = QRectF(inner.left(), inner.top(), inner.width(), inner.height() * 0.58)
        p.drawText(title_rect, flags, head)
        sub_font = QFont(base)
        sub_font.setPixelSize(style.FONT_SMALL)
        p.setFont(sub_font)
        sub_rect = QRectF(inner.left(), inner.top() + inner.height() * 0.52, inner.width(), inner.height() * 0.48)
        p.drawText(sub_rect, _flags(Qt.AlignmentFlag.AlignHCenter, Qt.AlignmentFlag.AlignBottom, Qt.TextFlag.TextWordWrap),
                   stage.subtitle)

    # ------------------------------------------------------------------ interaction

    def mouseMoveEvent(self, event: Any) -> None:  # noqa: N802
        key = self.stage_at(event.position() if hasattr(event, "position") else event.pos())
        if key != self._hover:
            self._hover = key
            self.stage_hovered.emit(key or "")
            self.setCursor(Qt.CursorShape.PointingHandCursor if key else Qt.CursorShape.ArrowCursor)
            self.update()
        super().mouseMoveEvent(event)

    def leaveEvent(self, event: Any) -> None:  # noqa: N802
        if self._hover is not None:
            self._hover = None
            self.stage_hovered.emit("")
            self.update()
        super().leaveEvent(event)

    def mousePressEvent(self, event: Any) -> None:  # noqa: N802
        if event.button() == Qt.MouseButton.LeftButton:
            self._press = self.stage_at(event.position() if hasattr(event, "position") else event.pos())
            if self._press is not None:
                self._focus_index = self.stage_keys().index(self._press)
        super().mousePressEvent(event)

    def mouseReleaseEvent(self, event: Any) -> None:  # noqa: N802
        if event.button() == Qt.MouseButton.LeftButton and self._press is not None:
            key = self.stage_at(event.position() if hasattr(event, "position") else event.pos())
            pressed, self._press = self._press, None
            if key == pressed:
                self.activate(key)
        super().mouseReleaseEvent(event)

    def activate(self, key: str) -> None:
        """Open the help topic of the box *key* (what a click or Enter does)."""
        stage = helpcore.stage_by_key(key)
        if stage is not None:
            self.stage_activated.emit(stage.topic)

    def event(self, ev: Any) -> bool:
        if ev.type() == QEvent.Type.ToolTip:
            pos = ev.pos()
            key = self.stage_at(pos)
            if key:
                QToolTip.showText(ev.globalPos(), self.tooltip_for(key), self)
            else:
                QToolTip.hideText()
                ev.ignore()
            return True
        return super().event(ev)

    def focused_key(self) -> str:
        keys = self.stage_keys()
        return keys[max(0, min(self._focus_index, len(keys) - 1))]

    def set_focused_key(self, key: str) -> None:
        keys = self.stage_keys()
        if key in keys:
            self._focus_index = keys.index(key)
            self.update()

    def keyPressEvent(self, event: Any) -> None:  # noqa: N802
        K = Qt.Key
        key = event.key()
        n = len(self._stages)
        if key in (K.Key_Right, K.Key_Down):
            self._focus_index = min(n - 1, self._focus_index + 1)
        elif key in (K.Key_Left, K.Key_Up):
            self._focus_index = max(0, self._focus_index - 1)
        elif key == K.Key_Home:
            self._focus_index = 0
        elif key == K.Key_End:
            self._focus_index = n - 1
        elif key in (K.Key_Return, K.Key_Enter, K.Key_Space):
            self.activate(self.focused_key())
        else:
            super().keyPressEvent(event)
            return
        self.update()

    def focusInEvent(self, event: Any) -> None:  # noqa: N802
        super().focusInEvent(event)
        self.update()

    def focusOutEvent(self, event: Any) -> None:  # noqa: N802
        super().focusOutEvent(event)
        self.update()
