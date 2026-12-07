"""Widgets of the Legend tab: the rich-text key with per-entry tool-tips and section help buttons, and the node-size key
(sample circles drawn at the real on-screen radius, scale slider, linear / square-root / log selector).

Kept apart from main_window.py so the Legend can be developed and tested on its own. Wording comes from the existing
sources (badges.TIPS, authenticity_spokes.TIER_SHORT, the explainers); nothing here classifies anything.
"""
from __future__ import annotations

import html as _html
import textwrap
from typing import Dict, List, Optional, Sequence, Tuple

from qtpy.QtCore import QEvent, QPointF, QRectF, QSize, Qt, QTimer, Signal
from qtpy.QtGui import QColor, QFont, QFontMetrics, QImage, QPainter, QPen, QTextCursor
from qtpy.QtWidgets import (
    QComboBox, QFrame, QHBoxLayout, QLabel, QScrollArea, QSizePolicy, QSlider, QTextEdit, QToolTip, QVBoxLayout, QWidget,
)

from .explainer_widgets import ExplainerButton
from .tree_graphics import (
    DEFAULT_NODE_SIZE_MODE, DEFAULT_NODE_SIZE_SCALE, NODE_OUTLINE_DARKER, NODE_OUTLINE_WIDTH, NODE_SIZE_MODES, NODE_SIZE_SCALE_MAX, NODE_SIZE_SCALE_MIN,
    clamp_node_size_scale, clean_node_size_mode,
)

#: Tool-tips wrap at about this many characters per line.
TIP_WIDTH = 60


def wrap_tip(text: str, width: int = TIP_WIDTH) -> str:
    """Plain-text tool-tip wrapped at ``width`` characters (existing line breaks kept)."""
    out = []
    for para in str(text).split("\n"):
        out.append(textwrap.fill(para, width=width, break_long_words=False) if para.strip() else "")
    return "\n".join(out)


def title_attr(tip: str) -> str:
    """`` title="..."`` attribute for a rich-text element (Qt turns it into the char-format tool-tip)."""
    return f' title="{_html.escape(tip, quote=True)}"' if tip else ""


def with_tip(row_html: str, tip: str) -> str:
    """Give every cell and image of a table row the tool-tip, so hovering anywhere on the row shows it."""
    if not tip:
        return row_html
    attr = title_attr(tip)
    return row_html.replace("<td", "<td" + attr).replace("<img ", "<img" + attr + " ")


def circle_swatch_image(colour: str, size_px: int = 12, dpr: float = 2.0) -> QImage:
    """Transparent image of a filled circle in ``colour`` (the shape of a tree node) with the same darker rim the tree nodes use (tree_graphics.NODE_OUTLINE_*)."""
    pad = 1
    side = int(round((size_px + 2 * pad) * dpr))
    img = QImage(side, side, QImage.Format_ARGB32_Premultiplied)
    img.setDevicePixelRatio(dpr)
    img.fill(Qt.transparent)
    p = QPainter(img)
    p.setRenderHint(QPainter.Antialiasing, True)
    c = QColor(colour)
    p.setPen(QPen(c.darker(NODE_OUTLINE_DARKER), NODE_OUTLINE_WIDTH))
    p.setBrush(c)
    r = size_px / 2.0 - 0.5
    p.drawEllipse(QPointF((size_px + 2 * pad) / 2.0, (size_px + 2 * pad) / 2.0), r, r)
    p.end()
    return img


# ────────────────────────────────────────────────────────────────────────────────────────────────────────────────
class LegendText(QTextEdit):
    """Read-only rich-text legend. Every table row carries a ``title`` (char-format tool-tip) that is shown wrapped at
    ~60 characters, and each section heading gets a '?' help button placed right after its text."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setReadOnly(True)
        self._sections: List[Tuple[str, str]] = []          # (heading text, explainer id), in document order
        self._help_buttons: List[ExplainerButton] = []
        self._place_timer = QTimer(self)
        self._place_timer.setSingleShot(True)
        self._place_timer.setInterval(0)
        self._place_timer.timeout.connect(self.place_help_buttons)
        self.verticalScrollBar().valueChanged.connect(lambda _v: self.place_help_buttons())

    # -- help buttons -------------------------------------------------------------------------------------------
    def set_sections(self, sections: Sequence[Tuple[str, str]]) -> None:
        """(re)create one help button per section heading; call after ``setHtml``."""
        self._sections = list(sections)
        for b in self._help_buttons:
            b.hide()
            b.deleteLater()
        self._help_buttons = []
        for heading, eid in self._sections:
            btn = ExplainerButton(eid, self.viewport())
            btn.setToolTip(wrap_tip(f"Help: {heading}. Opens the explanation of this section."))
            btn.setProperty("legend_section", heading)
            self._help_buttons.append(btn)
        self._place_timer.start()

    def help_buttons(self) -> List[ExplainerButton]:
        return list(self._help_buttons)

    def _heading_block(self, heading: str):
        b = self.document().begin()
        while b.isValid():
            if b.text().strip() == heading:
                return b
            b = b.next()
        return None

    def place_help_buttons(self) -> None:
        doc = self.document()
        lay = doc.documentLayout()
        dy = self.verticalScrollBar().value()
        dx = self.horizontalScrollBar().value()
        for (heading, _eid), btn in zip(self._sections, self._help_buttons):
            blk = self._heading_block(heading)
            if blk is None:
                btn.hide()
                continue
            rect = lay.blockBoundingRect(blk)
            tl = blk.layout()
            text_w = (tl.lineAt(0).naturalTextWidth() if tl is not None and tl.lineCount()
                      else QFontMetrics(self.font()).horizontalAdvance(heading))
            x = rect.left() + text_w + 8 - dx
            y = rect.top() + max(0.0, (rect.height() - btn.height()) / 2.0) - dy
            btn.move(int(x), int(y))
            btn.show()
            btn.raise_()

    def resizeEvent(self, e) -> None:
        super().resizeEvent(e)
        self._place_timer.start()

    def showEvent(self, e) -> None:
        super().showEvent(e)
        self._place_timer.start()

    # -- per-entry tool-tips ------------------------------------------------------------------------------------
    def tip_at(self, view_pos) -> str:
        """The tool-tip of the legend entry under a viewport position ('' when none)."""
        doc = self.document()
        pt = QPointF(view_pos.x() + self.horizontalScrollBar().value(), view_pos.y() + self.verticalScrollBar().value())
        idx = doc.documentLayout().hitTest(pt, Qt.ExactHit)
        if idx < 0:
            return ""
        blk = doc.findBlock(idx)
        if not blk.isValid():
            return ""
        it = blk.begin()
        while not it.atEnd():
            frag = it.fragment()
            if frag.isValid() and frag.position() <= idx < frag.position() + max(1, frag.length()):
                return frag.charFormat().toolTip()
            it += 1
        return ""

    def all_entry_tips(self) -> List[str]:
        """Every tool-tip carried by the document (for tests / audits)."""
        out = []
        b = self.document().begin()
        while b.isValid():
            it = b.begin()
            while not it.atEnd():
                t = it.fragment().charFormat().toolTip()
                if t:
                    out.append(t)
                it += 1
            b = b.next()
        return out

    def viewportEvent(self, ev) -> bool:
        if ev.type() == QEvent.ToolTip:
            tip = self.tip_at(ev.pos())
            if tip:
                mgr = None
                try:
                    from .tooltip_manager import tooltip_manager
                    mgr = tooltip_manager()
                except Exception:     # pragma: no cover
                    mgr = None
                if mgr is not None:    # one tip style, always kept on screen near the edges
                    mgr.show_tip(wrap_tip(tip), ev.globalPos(), self.viewport())
                else:
                    QToolTip.showText(ev.globalPos(), wrap_tip(tip), self.viewport())
            else:
                QToolTip.hideText()
            ev.accept()
            return True
        return super().viewportEvent(ev)


# ────────────────────────────────────────────────────────────────────────────────────────────────────────────────
class _SizeCanvas(QWidget):
    """Draws the sample circles (reads label beside each) at their real on-screen radius."""

    MAX_DRAW_R = 64.0     # px; a huge node on screen is shrunk (uniformly) to fit the narrow Legend dock
    ROW_PAD = 4

    def __init__(self, parent=None):
        super().__init__(parent)
        self._rows: List[Tuple[int, float]] = []       # (reads, on-screen radius px)
        self._k = 1.0
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)

    def set_rows(self, rows: Sequence[Tuple[int, float]]) -> None:
        self._rows = [(int(c), float(r)) for c, r in rows]
        mx = max((r for _c, r in self._rows), default=0.0)
        self._k = min(1.0, self.MAX_DRAW_R / mx) if mx > 0 else 1.0
        self.setFixedHeight(self._needed_height())
        self.updateGeometry()
        self.update()

    def rows(self) -> List[Tuple[int, float]]:
        return list(self._rows)

    def shrink_factor(self) -> float:
        return self._k

    def _row_h(self, r: float) -> float:
        return max(16.0, 2.0 * r * self._k + 2 * self.ROW_PAD)

    def _needed_height(self) -> int:
        return int(sum(self._row_h(r) for _c, r in self._rows)) + 4 if self._rows else 20

    def sizeHint(self) -> QSize:
        return QSize(160, self._needed_height())

    def paintEvent(self, _e) -> None:
        from .theme_sync import map_colour
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing, True)
        fill = QColor(map_colour("#56b4e9"))
        fill.setAlpha(190)
        mx = max((r for _c, r in self._rows), default=0.0) * self._k
        cx = max(12.0, mx + 4.0)
        y = 2.0
        f = QFont(self.font())
        f.setPointSizeF(max(7.5, f.pointSizeF() - 1))
        p.setFont(f)
        for reads, r in self._rows:
            h = self._row_h(r)
            cy = y + h / 2.0
            rr = r * self._k
            p.setPen(QPen(fill.darker(150), 1.2))
            p.setBrush(fill)
            p.drawEllipse(QPointF(cx, cy), rr, rr)
            p.setPen(self.palette().color(self.foregroundRole()))
            p.drawText(QRectF(cx + mx + 10, y, max(10.0, self.width() - cx - mx - 12), h),
                       Qt.AlignVCenter | Qt.AlignLeft, f"{reads:,} reads")
            y += h
        p.end()


class FitScrollArea(QScrollArea):
    """A scroll area that asks for its content's full height (so the default layout is unchanged) but can be shrunk by
    a splitter, showing its own vertical scroll bar when the content no longer fits."""

    def __init__(self, content: QWidget, parent=None):
        super().__init__(parent)
        self.setWidget(content)
        self.setWidgetResizable(True)
        self.setFrameShape(QFrame.NoFrame)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self.setMinimumHeight(48)
        self.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Preferred)

    def sizeHint(self) -> QSize:
        w = self.widget()
        h = w.sizeHint().height() if w is not None else 0
        return QSize(super().sizeHint().width(), h + 2 * self.frameWidth())

    def minimumSizeHint(self) -> QSize:
        return QSize(60, 48)


class NodeSizeLegend(QWidget):
    """Node-size key + scaling controls. The owner feeds it the tree's own radii (``set_samples``); changing the slider or
    the mode emits ``scale_changed`` / ``mode_changed`` and the owner applies them to the tree."""

    scale_changed = Signal(float)
    mode_changed = Signal(str)

    def __init__(self, parent=None):
        super().__init__(parent)
        v = QVBoxLayout(self)
        v.setContentsMargins(0, 6, 0, 0)
        v.setSpacing(3)
        head = QHBoxLayout()
        head.setContentsMargins(0, 0, 0, 0)
        title = QLabel("Node size")
        title.setObjectName("LegendNodeSizeTitle")
        title.setFont(QFont("Segoe UI", 9, QFont.Bold))
        head.addWidget(title)
        self._help = ExplainerButton("display.count_norm")
        self._help.setToolTip(wrap_tip("Help: Node size. How read counts map to node size, and the Norm and "
                                       "Node scale choices."))
        head.addWidget(self._help)
        head.addStretch()
        v.addLayout(head)
        self._note = QLabel("")
        self._note.setWordWrap(True)
        self._note.setFont(QFont("Segoe UI", 7))
        self._note.setObjectName("LegendNodeSizeNote")
        v.addWidget(self._note)
        self.canvas = _SizeCanvas()
        self.canvas.setToolTip(wrap_tip("Example nodes for this file, drawn at the size the tree uses for that many "
                                        "reads at the current zoom."))
        v.addWidget(self.canvas)
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(QLabel("Size"))
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setRange(int(round(NODE_SIZE_SCALE_MIN * 100)), int(round(NODE_SIZE_SCALE_MAX * 100)))
        self.slider.setSingleStep(5)
        self.slider.setPageStep(25)
        self.slider.setValue(100)
        self.slider.setToolTip(wrap_tip("Scale every node on the tree, 25% to 300%. 100% is the standard size."))
        row.addWidget(self.slider, 1)
        self.scale_label = QLabel("100%")
        self.scale_label.setMinimumWidth(38)
        row.addWidget(self.scale_label)
        v.addLayout(row)
        row2 = QHBoxLayout()
        row2.setContentsMargins(0, 0, 0, 0)
        row2.addWidget(QLabel("Scaling"))
        self.mode_combo = QComboBox()
        for key, label in NODE_SIZE_MODES:
            self.mode_combo.addItem(label, key)
        self.mode_combo.setToolTip(wrap_tip(
            "How read count sets node radius. Linear: proportional, big nodes dominate. Square root (default): "
            "balanced for typical data. Log: compresses very large differences."))
        row2.addWidget(self.mode_combo, 1)
        v.addLayout(row2)
        self.slider.valueChanged.connect(self._on_slider)
        self.mode_combo.currentIndexChanged.connect(self._on_mode)
        self.set_mode(DEFAULT_NODE_SIZE_MODE, emit=False)

    # -- state ---------------------------------------------------------------------------------------------------
    def scale(self) -> float:
        return self.slider.value() / 100.0

    def mode(self) -> str:
        return str(self.mode_combo.currentData())

    def set_scale(self, factor, emit: bool = False) -> None:
        f = clamp_node_size_scale(factor)
        self.slider.blockSignals(True)
        self.slider.setValue(int(round(max(NODE_SIZE_SCALE_MIN, min(NODE_SIZE_SCALE_MAX, f)) * 100)))
        self.slider.blockSignals(False)
        self.scale_label.setText(f"{int(round(f * 100))}%")
        if emit:
            self.scale_changed.emit(f)

    def set_mode(self, mode, emit: bool = False) -> None:
        m = clean_node_size_mode(mode)
        self.mode_combo.blockSignals(True)
        self.mode_combo.setCurrentIndex(max(0, self.mode_combo.findData(m)))
        self.mode_combo.blockSignals(False)
        if emit:
            self.mode_changed.emit(m)

    def set_samples(self, samples: Sequence[Tuple[int, float]], zoom: float) -> None:
        """``samples`` = [(reads, scene_radius)] from the tree; drawn at scene_radius * zoom screen pixels."""
        z = max(0.01, float(zoom))
        rows = [(c, r * z) for c, r in samples]
        self.canvas.set_rows(rows)
        if not rows:
            self._note.setText("No file loaded.")
        elif self.canvas.shrink_factor() < 0.999:
            self._note.setText(f"Drawn at {self.canvas.shrink_factor() * 100:.0f}% of the on-screen size to fit; "
                               f"the tree keeps the true proportions.")
        else:
            self._note.setText("Circles are the size the tree draws for these read counts at the current zoom.")

    def sample_radii_px(self) -> List[Tuple[int, float]]:
        """[(reads, on-screen radius px)] as laid out (before any shrink-to-fit)."""
        return self.canvas.rows()

    # -- user input ----------------------------------------------------------------------------------------------
    def _on_slider(self, v: int) -> None:
        self.scale_label.setText(f"{v}%")
        self.scale_changed.emit(v / 100.0)

    def _on_mode(self, _i: int) -> None:
        self.mode_changed.emit(self.mode())
