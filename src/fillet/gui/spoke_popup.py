"""SpokePopup -- the explanation window opened by clicking the spider chart (W13: plain-language redesign).

Pure presentation: every string and number comes from authenticity_spokes.spoke_popup_content() (the same shared
implementation the PDF and the hover tooltips use), so this module never computes a score. Reader-friendly sections
first (In short / What is this? / How is it measured here? / What does a high-medium-low value mean for you? / Common
reasons for a low score / Why might this show N/A or ~), then the expert material under a collapsed "Technical details"
toggle. Glossary terms in the text are clickable (a definition strip appears; the Glossary button opens the full
window). Closes on Esc; resizable; the body scrolls.
"""
from __future__ import annotations

import html
import math
from typing import List, Optional

from qtpy.QtCore import Qt, QPointF, QRectF, QSize
from qtpy.QtGui import QColor, QFont, QFontMetrics, QPainter, QPen, QBrush, QPolygonF
from qtpy.QtWidgets import (
    QDialog, QFrame, QHBoxLayout, QLabel, QPushButton, QScrollArea, QVBoxLayout, QWidget, QSizePolicy,
)

from ..authenticity_spokes import PopupContent, TECH_PREFIX
from ..glossary import GLOSSARY, definition, display_term, linkify_html

_BG = "#131a28"
_FG = "#e6edf3"
_DIM = "#9bb0c2"
_TITLE = "#7fb4e0"
_ZONES = [  # (lo, colour) ascending: the 5-zone system of authenticity_spokes.zone_for()
    (0.0, QColor(224, 56, 56)), (0.2, QColor(230, 126, 34)), (0.4, QColor(241, 196, 15)),
    (0.6, QColor(139, 195, 74)), (0.8, QColor(46, 204, 113)),
]
_NA = QColor(124, 138, 152)

POPUP_WIDTH = 580
POPUP_MIN_WIDTH = 460
POPUP_MAX_WIDTH = 860
POPUP_MAX_HEIGHT = 820
POPUP_MIN_HEIGHT = 360
POPUP_DEFAULT_HEIGHT = 700


def zone_colour(v: float) -> QColor:
    if isinstance(v, float) and math.isnan(v):
        return _NA
    col = _ZONES[0][1]
    for lo, c in _ZONES:
        if v >= lo:
            col = c
    return col


class BandBar(QWidget):
    """Five coloured zone segments (0-1) with a marker at ``value``; grey 'N/A' bar when the value is missing."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._value = float("nan")
        self._banded = True
        self.setFixedHeight(38)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)

    def set_value(self, value: float, banded: bool = True) -> None:
        self._value = float(value)
        self._banded = banded
        self.setVisible(banded)
        self.update()

    def value(self) -> float:
        return self._value

    def marker_fraction(self) -> Optional[float]:
        return None if math.isnan(self._value) else max(0.0, min(1.0, self._value))

    def paintEvent(self, _e) -> None:
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        W = self.width()
        x0, x1 = 8.0, W - 8.0
        y0, h = 14.0, 10.0
        span = x1 - x0
        f = QFont("Segoe UI", 8)
        p.setFont(f)
        fm = QFontMetrics(f)
        na = math.isnan(self._value)
        for k, (lo, col) in enumerate(_ZONES):
            hi = _ZONES[k + 1][0] if k + 1 < len(_ZONES) else 1.0
            c = QColor(_NA if na else col)
            c.setAlpha(110 if na else 235)
            p.setPen(Qt.NoPen)
            p.setBrush(QBrush(c, Qt.BDiagPattern if na else Qt.SolidPattern))
            p.drawRect(QRectF(x0 + lo * span, y0, (hi - lo) * span, h))
        from .theme_sync import map_colour as _tc   # W33: theme-aware ink (identity under Dark Navy)
        ink = QColor(_tc(_FG))
        p.setPen(QColor(_tc(_DIM)))
        for t in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0):
            s = f"{t:g}"
            tx = x0 + t * span - fm.horizontalAdvance(s) / 2
            p.drawText(QPointF(max(0.0, min(tx, W - fm.horizontalAdvance(s))), y0 + h + 12), s)
        if na:
            p.setPen(ink)
            p.drawText(QPointF(x0, y0 - 3), "N/A: no value to place on the bar")
        else:
            xm = x0 + max(0.0, min(1.0, self._value)) * span
            p.setPen(QPen(ink, 1.6))
            p.drawLine(QPointF(xm, y0 - 3), QPointF(xm, y0 + h + 2))
            p.setBrush(QBrush(ink))
            tri = QPolygonF([QPointF(xm - 4, y0 - 9), QPointF(xm + 4, y0 - 9), QPointF(xm, y0 - 2)])
            p.drawPolygon(tri)
            p.setPen(ink)
            lab = f"{self._value:.2f}"
            lw = fm.horizontalAdvance(lab)
            lx = xm + 6 if xm + 6 + lw <= W - 2 else xm - 6 - lw      # flip to the left near the right edge
            p.drawText(QPointF(max(0.0, lx), y0 - 4), lab)
        p.end()


# ── rich-text rendering ───────────────────────────────────────────────────────────────────────────────────────────

def _line_html(ln: str, linkify: bool, seen: set, size_pt: float) -> str:
    active = ln.startswith("> ")
    txt = ln[2:] if active else ln
    indent = txt.startswith("   ")
    esc = html.escape(txt.strip() if indent else txt)
    # bold the "Step N." / "Your value" / "Result ..." lead-ins
    for lead in ("Step 1.", "Step 2.", "Step 3.", "Step 4.", "Step 5.", "Result for this taxon:", "Result:", "Your value is",
                 "Applies to this taxon:", "Part 1,", "Part 2,"):
        if esc.startswith(lead):
            esc = f"<b>{lead}</b>" + esc[len(lead):]
            break
    if linkify:
        esc = linkify_html(esc, seen)
    pad = "margin-left:18px;" if indent else ""
    if active:
        return (f'<div style="margin:4px 0; padding:4px 6px; background:#1d3550; color:#ffffff; font-size:{size_pt}pt; line-height:130%;">'
                f'&#9654; {esc}</div>')
    return f'<div style="margin:4px 0; {pad} color:{_FG}; font-size:{size_pt}pt; line-height:130%;">{esc}</div>'


def _sections_html(sections, linkify: bool, size_pt: float, heading_pt: float, strip_prefix: str = "") -> str:
    out: List[str] = []
    seen: set = set()
    for title, lines in sections:
        if not lines:
            continue
        t = title[len(strip_prefix):] if strip_prefix and title.startswith(strip_prefix) else title
        out.append(f'<div style="color:{_TITLE}; font-weight:bold; font-size:{heading_pt}pt; margin-top:14px; margin-bottom:3px;">'
                   f'{html.escape(t)}</div>')
        if t == "In short":
            for ln in lines:
                if ln:
                    out.append(f'<div style="margin:4px 0; padding:7px 9px; background:#183049; color:#ffffff; font-size:{size_pt + 1}pt; '
                               f'font-weight:bold; line-height:135%;">{html.escape(ln)}</div>')
            continue
        for ln in lines:
            if ln:
                out.append(_line_html(ln, linkify, seen, size_pt))
    return "".join(out)


def plain_sections_of(c: PopupContent):
    return [(t, ls) for t, ls in c.sections if not t.startswith(TECH_PREFIX)]


def technical_sections_of(c: PopupContent):
    return [(t, ls) for t, ls in c.sections if t.startswith(TECH_PREFIX)]


def content_html(c: PopupContent, include_technical: bool = True, linkify: bool = True) -> str:
    """Rich-text body (testable without painting): plain sections, then (optionally) the technical ones."""
    out = _sections_html(plain_sections_of(c), linkify, 10.0, 11.5)
    if include_technical:
        tech = technical_sections_of(c)
        if tech:
            out += (f'<div style="color:{_DIM}; font-weight:bold; font-size:11pt; margin-top:18px;">Technical details (for experts)</div>'
                    + _sections_html(tech, False, 9.0, 10.0, strip_prefix=TECH_PREFIX))
    return out


def technical_html(c: PopupContent) -> str:
    return _sections_html(technical_sections_of(c), False, 9.0, 10.0, strip_prefix=TECH_PREFIX)


_TOGGLE_CLOSED = "▶  Show technical details (formulas, thresholds, weights)"
_TOGGLE_OPEN = "▼  Hide technical details"


class SpokePopup(QDialog):
    """Non-modal, resizable tool window; Esc closes it."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowFlags(Qt.Tool | Qt.WindowCloseButtonHint)
        self.setModal(False)
        self.setAttribute(Qt.WA_ShowWithoutActivating, False)
        self.setObjectName("SpokePopup")
        self.setStyleSheet(f"QDialog#SpokePopup {{ background:{_BG}; border:1px solid #3d5570; }}")
        self.setMinimumSize(POPUP_MIN_WIDTH, POPUP_MIN_HEIGHT)
        self.setMaximumSize(POPUP_MAX_WIDTH, POPUP_MAX_HEIGHT)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(12, 10, 12, 8)
        lay.setSpacing(4)
        self._title = QLabel("")
        self._title.setStyleSheet(f"color:{_FG}; font-size:13pt; font-weight:bold;")
        self._title.setWordWrap(True)
        self._headline = QLabel("")
        self._headline.setStyleSheet(f"color:{_FG}; font-size:10pt; font-weight:bold;")
        self._headline.setWordWrap(True)
        self._band = BandBar(self)
        self._body = QLabel("")
        self._body.setTextFormat(Qt.RichText)
        self._body.setWordWrap(True)
        self._body.setAlignment(Qt.AlignTop | Qt.AlignLeft)
        self._body.setTextInteractionFlags(Qt.TextBrowserInteraction)
        self._body.setOpenExternalLinks(False)
        self._body.setStyleSheet("background:transparent;")
        self._body.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Minimum)
        self._body.linkActivated.connect(self._on_link)
        self._toggle = QPushButton(_TOGGLE_CLOSED)
        self._toggle.setFlat(True)
        self._toggle.setCursor(Qt.PointingHandCursor)
        self._toggle.setStyleSheet(f"QPushButton {{ color:{_TITLE}; font-size:10pt; text-align:left; padding:6px 0; border:none; }}"
                                   "QPushButton:hover { color:#ffffff; }")
        self._toggle.clicked.connect(self._toggle_technical)
        self._tech = QLabel("")
        self._tech.setTextFormat(Qt.RichText)
        self._tech.setWordWrap(True)
        self._tech.setAlignment(Qt.AlignTop | Qt.AlignLeft)
        self._tech.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self._tech.setStyleSheet("background:transparent;")
        self._tech.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Minimum)
        self._tech.setVisible(False)
        inner = QWidget()
        il = QVBoxLayout(inner)
        il.setContentsMargins(0, 0, 6, 0)
        il.setSpacing(0)
        il.addWidget(self._body)
        il.addWidget(self._toggle)
        il.addWidget(self._tech)
        il.addStretch(1)
        self._scroll = QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._scroll.setFrameShape(QFrame.NoFrame)
        self._scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self._scroll.setStyleSheet(
            "QScrollArea { background:transparent; } QScrollArea > QWidget > QWidget { background:transparent; }"
            "QScrollBar:vertical { background:#1c2638; width:12px; margin:0; border-radius:5px; }"
            "QScrollBar::handle:vertical { background:#5a7a9a; min-height:28px; border-radius:5px; }"
            "QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical { height:0; }"
            "QScrollBar::add-page:vertical, QScrollBar::sub-page:vertical { background:transparent; }")
        self._scroll.setWidget(inner)
        # inline glossary definition strip (hidden until a term is clicked)
        self._defn = QLabel("")
        self._defn.setTextFormat(Qt.RichText)
        self._defn.setWordWrap(True)
        self._defn.setStyleSheet("background:#10283d; color:#e6edf3; border:1px solid #3d6a95; padding:6px 8px; font-size:10pt;")
        self._defn.setVisible(False)
        self._gloss_btn = QPushButton("Glossary")
        self._gloss_btn.setToolTip("Open the searchable glossary of plain-language definitions")
        self._gloss_btn.setStyleSheet("QPushButton { background:#1d3550; color:#e6edf3; border:1px solid #3d6a95; padding:4px 12px; }"
                                      "QPushButton:hover { background:#27496d; }")
        self._gloss_btn.clicked.connect(lambda: self.open_glossary(self.last_term))
        self._foot = QLabel("Underlined words are explained in the Glossary. Scroll for more. Esc closes this window. "
                            "The numbers are those of the chart and the PDF panel.")
        self._foot.setStyleSheet(f"color:{_DIM}; font-size:8pt;")
        self._foot.setWordWrap(True)
        foot_row = QHBoxLayout()
        foot_row.addWidget(self._foot, 1)
        foot_row.addWidget(self._gloss_btn)
        for w in (self._title, self._headline, self._band):
            lay.addWidget(w)
        lay.addWidget(self._scroll, 1)
        lay.addWidget(self._defn)
        lay.addLayout(foot_row)
        self.content: Optional[PopupContent] = None
        self.last_term: Optional[str] = None
        self._glossary = None
        self.resize(POPUP_WIDTH, POPUP_DEFAULT_HEIGHT)

    # -- public ---------------------------------------------------------------
    def set_content(self, c: PopupContent) -> None:
        self.content = c
        self.setWindowTitle(c.title)
        self._title.setText(c.title)
        from .theme_sync import map_colour as _tc
        col = zone_colour(c.value).name() if c.banded else _tc(_FG)
        if c.banded:   # zone colours stay hue-faithful but are pushed to legible contrast on a light page
            col = _tc(col, text=True)
        self._headline.setText(c.headline + ("   ~ approximate (older file)" if c.approximate else ""))
        self._headline.setStyleSheet(f"color:{col}; font-size:10pt; font-weight:bold;")
        self._band.set_value(c.value, c.banded)
        from .theme_sync import remap_stylesheet as _rm   # W33: rich text follows the active theme
        self._body.setText(_rm(content_html(c, include_technical=False, linkify=True)))
        self._tech.setText(_rm(technical_html(c)))
        self._toggle.setVisible(bool(technical_sections_of(c)))
        self._set_technical(False)
        self._defn.setVisible(False)
        self._scroll.verticalScrollBar().setValue(0)

    def refresh_theme(self) -> None:
        """Theme changed: re-render the rich text (style sheets are re-mapped by gui.theme_sync)."""
        if self.content is not None:
            was_tech = self.technical_visible()
            self.set_content(self.content)
            self._set_technical(was_tech)

    def technical_visible(self) -> bool:
        return not self._tech.isHidden()

    def _set_technical(self, on: bool) -> None:
        self._tech.setVisible(on)
        self._toggle.setText(_TOGGLE_OPEN if on else _TOGGLE_CLOSED)

    def _toggle_technical(self) -> None:
        self._set_technical(self._tech.isHidden())

    def show_term(self, term_id: str) -> bool:
        """Show a glossary definition in the inline strip (False if the id is unknown)."""
        if term_id not in GLOSSARY:
            return False
        self.last_term = term_id
        from .theme_sync import remap_stylesheet as _rm
        self._defn.setText(_rm(f'<b style="color:#8cc4f0;">{html.escape(display_term(term_id))}</b>: {html.escape(definition(term_id))}'))
        self._defn.setVisible(True)
        return True

    def _on_link(self, href: str) -> None:
        if href.startswith("gloss:"):
            self.show_term(href[len("gloss:"):])

    def open_glossary(self, term_id: Optional[str] = None):
        from .glossary_dialog import GlossaryDialog
        if self._glossary is None:
            self._glossary = GlossaryDialog(self.parent() or self)
        if term_id:
            self._glossary.select(term_id)
        self._glossary.show()
        self._glossary.raise_()
        return self._glossary

    def show_near(self, widget: QWidget, global_pos=None) -> None:
        """Place beside ``widget`` (left of it when there is room, else right), clamped to its screen."""
        self.show()
        self.raise_()
        try:
            from .placement import available_geometry as _avail_geo
            scr = _avail_geo(widget)          # real monitor holding the widget (never the unused gap)
        except Exception:
            scr = None
        if scr is not None:
            self.resize(self.width(), min(self.height(), max(POPUP_MIN_HEIGHT, scr.height() - 60)))
        tl = widget.mapToGlobal(widget.rect().topLeft())
        w, h = self.width(), self.height()
        x = tl.x() - w - 8
        if scr is not None and x < scr.left():
            x = tl.x() + widget.width() + 8
        y = tl.y()
        if global_pos is not None:
            y = int(global_pos.y()) - 40
        if scr is not None:
            x = max(scr.left(), min(x, scr.right() - w))
            y = max(scr.top(), min(y, scr.bottom() - h))
        self.move(int(x), int(y))

    def keyPressEvent(self, e) -> None:
        if e.key() == Qt.Key_Escape:
            self.close()
            e.accept()
            return
        super().keyPressEvent(e)

    def sizeHint(self) -> QSize:
        return QSize(POPUP_WIDTH, POPUP_DEFAULT_HEIGHT)
