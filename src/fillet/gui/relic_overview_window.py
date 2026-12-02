"""RelicOverviewWindow -- the plain-language "what is RELIC / how does it work" window (W14, 2026-11-25).

Opened by clicking the word RELIC in the spider-chart header. Pure presentation: every string comes from
``fillet.relic_overview`` (Qt-free, so it is testable without painting). The body is a read-only QTextBrowser:
glossary words are links (a definition strip appears under the text; the Glossary button opens the full window),
spoke / element names are links that emit ``spokeRequested(key)`` (the spider widget opens that popup), and the
"Jump to" line scrolls to a section. Resizable, scrollable, Esc closes.
"""
from __future__ import annotations

import html
from typing import List, Optional
from urllib.parse import unquote

from qtpy.QtCore import Qt, QSize, QUrl, Signal
from qtpy.QtWidgets import (
    QDialog, QHBoxLayout, QLabel, QPushButton, QTextBrowser, QVBoxLayout, QWidget,
)

from ..glossary import GLOSSARY, definition, display_term
from ..relic_overview import RELIC_ACRONYM, overview_html, overview_sections, POPUP_KEYS

_BG = "#131a28"
_FG = "#e6edf3"
_DIM = "#9bb0c2"

OVERVIEW_WIDTH = 700
OVERVIEW_MIN_WIDTH = 520
OVERVIEW_MAX_WIDTH = 980
OVERVIEW_MIN_HEIGHT = 380
OVERVIEW_DEFAULT_HEIGHT = 780


class RelicOverviewWindow(QDialog):
    """Non-modal, resizable tool window; Esc closes it."""

    spokeRequested = Signal(str)

    def __init__(self, parent=None, tier_scheme: Optional[str] = None):
        super().__init__(parent)
        self.setWindowFlags(Qt.Tool | Qt.WindowCloseButtonHint)
        self.setModal(False)
        self.setObjectName("RelicOverviewWindow")
        self.setWindowTitle("RELIC overview")
        self.setStyleSheet(f"QDialog#RelicOverviewWindow {{ background:{_BG}; border:1px solid #3d5570; }}")
        self.setMinimumSize(OVERVIEW_MIN_WIDTH, OVERVIEW_MIN_HEIGHT)
        self._tier_scheme = tier_scheme
        lay = QVBoxLayout(self)
        lay.setContentsMargins(12, 10, 12, 8)
        lay.setSpacing(4)
        self._title = QLabel("RELIC overview: what the spider chart shows and how RELIC-LCA works")
        self._title.setStyleSheet(f"color:{_FG}; font-size:13pt; font-weight:bold;")
        self._title.setWordWrap(True)
        self._subtitle = QLabel(f"RELIC = {RELIC_ACRONYM}; LCA = lowest common ancestor")
        self._subtitle.setStyleSheet(f"color:{_DIM}; font-size:9pt;")
        self._subtitle.setWordWrap(True)
        self._view = QTextBrowser()
        self._view.setOpenLinks(False)
        self._view.setOpenExternalLinks(False)
        self._view.setFrameShape(QTextBrowser.NoFrame)
        self._view.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self._view.setStyleSheet(
            f"QTextBrowser {{ background:{_BG}; color:{_FG}; border:none; }}"
            "QScrollBar:vertical { background:#1c2638; width:12px; margin:0; border-radius:5px; }"
            "QScrollBar::handle:vertical { background:#5a7a9a; min-height:28px; border-radius:5px; }"
            "QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical { height:0; }"
            "QScrollBar::add-page:vertical, QScrollBar::sub-page:vertical { background:transparent; }")
        self._view.anchorClicked.connect(self._on_anchor)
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
        self._foot = QLabel("Underlined blue words are explained in the Glossary; spoke names open that spoke's explanation. "
                            "Esc closes this window.")
        self._foot.setStyleSheet(f"color:{_DIM}; font-size:8pt;")
        self._foot.setWordWrap(True)
        foot_row = QHBoxLayout()
        foot_row.addWidget(self._foot, 1)
        foot_row.addWidget(self._gloss_btn)
        lay.addWidget(self._title)
        lay.addWidget(self._subtitle)
        lay.addWidget(self._view, 1)
        lay.addWidget(self._defn)
        lay.addLayout(foot_row)
        self.last_term: Optional[str] = None
        self.last_spoke: Optional[str] = None
        self._glossary = None
        self.resize(OVERVIEW_WIDTH, OVERVIEW_DEFAULT_HEIGHT)
        self._reload()

    # -- content --------------------------------------------------------------
    def _reload(self) -> None:
        from .theme_sync import remap_stylesheet as _rm   # W33: the page follows the active theme
        self._view.setHtml(_rm(overview_html(self._tier_scheme)))
        self._view.verticalScrollBar().setValue(0)

    def refresh_theme(self) -> None:
        """Theme changed: re-render (keeping the scroll position); style sheets are re-mapped by gui.theme_sync."""
        pos = self._view.verticalScrollBar().value()
        self._reload()
        self._view.verticalScrollBar().setValue(pos)

    def tier_scheme(self) -> Optional[str]:
        return self._tier_scheme

    def set_tier_scheme(self, scheme: Optional[str]) -> None:
        self._tier_scheme = scheme
        self._reload()

    def section_titles(self) -> List[str]:
        return [t for _a, t, _b in overview_sections(self._tier_scheme)]

    def plain_text(self) -> str:
        return self._view.toPlainText()

    def html(self) -> str:
        return self._view.toHtml()

    def scroll_to(self, anchor: str) -> None:
        self._view.scrollToAnchor(anchor)

    # -- interaction ----------------------------------------------------------
    def show_term(self, term_id: str) -> bool:
        """Show a glossary definition in the inline strip (False if the id is unknown)."""
        if term_id not in GLOSSARY:
            return False
        self.last_term = term_id
        from .theme_sync import remap_stylesheet as _rm
        self._defn.setText(_rm(f'<b style="color:#8cc4f0;">{html.escape(display_term(term_id))}</b>: {html.escape(definition(term_id))}'))
        self._defn.setVisible(True)
        return True

    def _on_anchor(self, url: QUrl) -> None:
        self.handle_link(unquote(url.toString()))

    def handle_link(self, href: str) -> None:
        """Handle a link target: ``gloss:ID`` shows the definition, ``spoke:KEY`` asks for that popup, ``#anchor`` scrolls."""
        if href.startswith("gloss:"):
            self.show_term(href[len("gloss:"):])
        elif href.startswith("spoke:"):
            key = href[len("spoke:"):]
            if key in POPUP_KEYS:
                self.last_spoke = key
                self.spokeRequested.emit(key)
        elif href.startswith("#"):
            self.scroll_to(href[1:])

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
            self.resize(self.width(), min(self.height(), max(OVERVIEW_MIN_HEIGHT, scr.height() - 60)))
        tl = widget.mapToGlobal(widget.rect().topLeft())
        w, h = self.width(), self.height()
        x = tl.x() - w - 8
        if scr is not None and x < scr.left():
            x = tl.x() + widget.width() + 8
        y = tl.y()
        if scr is not None:
            x = max(scr.left(), min(x, scr.right() - w))
            y = max(scr.top(), min(y, scr.bottom() - h))
        self.move(int(x), int(y))

    # -- rendering helpers (tests / documentation images) ---------------------
    def document_height(self) -> int:
        doc = self._view.document()
        doc.setTextWidth(max(1, self._view.viewport().width()))
        return int(doc.size().height())

    def grab_full(self):
        """A pixmap of the whole text (tall render): the window is temporarily enlarged to show it without scrolling."""
        old_size = self.size()
        old_max = self.maximumSize()
        self.setMaximumSize(QSize(OVERVIEW_MAX_WIDTH, 100000))
        self.resize(self.width(), 400)
        self.grab()                                   # lay out at the target width first
        extra = self.height() - self._view.viewport().height()
        self.resize(self.width(), self.document_height() + extra + 8)
        pm = self.grab()
        self.setMaximumSize(old_max)
        self.resize(old_size)
        return pm

    def keyPressEvent(self, e) -> None:
        if e.key() == Qt.Key_Escape:
            self.close()
            e.accept()
            return
        super().keyPressEvent(e)

    def sizeHint(self) -> QSize:
        return QSize(OVERVIEW_WIDTH, OVERVIEW_DEFAULT_HEIGHT)
