"""Reusable Qt pieces for the explainer framework (W37 B2).

* ``ExplainerButton(id)``  -- a small round ``?`` button (palette/theme aware, keyboard accessible, accessible name);
  hover shows the one-line tooltip plus "Click ? for more"; click opens the explainer popup.
* ``explainer_label(text, id)`` -- a rich-text label ``Text ?`` for table row labels / headers where a button does not fit.
* ``LearnMoreLink(target)`` -- a "Learn more" link that opens an explainer (``"details.table"``) or a glossary entry
  (``"gloss:posterior"``).
* ``ExplainerPopup`` / ``ExplainerHub`` -- one reusable, non-modal window (same look as ``SpokePopup``: dark "In short" band,
  scrolling body, definition strip, Glossary button, Esc closes) with a Back button for explainer-to-explainer navigation.
* ``help_tooltip`` / ``set_help_tooltip`` / ``show_help_tooltip`` / ``append_more_hint`` -- QToolTip helpers that append
  "Click ? for more".
* ``attach_explainer(widget, id)`` -- gives an existing widget the tooltip, an F1 shortcut and What's This text without a
  visible button (for combos, spin boxes, headers).

All colours follow the active theme through ``gui.theme_sync`` (the same mechanism SpokePopup uses): the popup re-renders on
``refresh_theme()``; the ``?`` button reads its colours at paint time, so it is correct after any live theme switch.  Text
comes only from ``fillet.explainers`` (Qt-free); nothing here computes a score.
"""
from __future__ import annotations

import html
from typing import List, Optional

from qtpy.QtCore import QObject, QRectF, QSize, Qt, Signal
from qtpy.QtGui import QColor, QFont, QKeySequence, QPainter, QPen
from qtpy.QtWidgets import (
    QDialog, QFrame, QHBoxLayout, QLabel, QPushButton, QScrollArea, QShortcut, QSizePolicy, QToolButton, QToolTip,
    QVBoxLayout, QWidget,
)

from .. import explainers as _ex
from ..explainers import glossary_entry, markup_to_html, paragraph_html

HELP_HINT = "Click ? for more"
SHORTCUT_HINT = "Press F1 for more"

_BG = "#131a28"
_FG = "#e6edf3"
_DIM = "#9bb0c2"
_TITLE = "#7fb4e0"
_ACCENT = "#8cc4f0"            # the glossary-link blue
_BORDER = "#3d5570"

POPUP_WIDTH = 580
POPUP_MIN_WIDTH = 460
POPUP_MIN_HEIGHT = 320
POPUP_DEFAULT_HEIGHT = 640
BUTTON_SIZE = 18


# ── theme helpers ───────────────────────────────────────────────────────────────────────────────────────────────────

def themed(hex_colour: str, text: bool = False) -> str:
    """``hex_colour`` mapped onto the active theme (identity under Dark Navy; plain value if theme_sync is unavailable)."""
    try:
        from .theme_sync import map_colour
        return map_colour(hex_colour, text=text)
    except Exception:   # pragma: no cover - theme_sync needs main_window; never let help break a panel
        return hex_colour


def _remap(ss: str) -> str:
    try:
        from .theme_sync import remap_stylesheet
        return remap_stylesheet(ss)
    except Exception:   # pragma: no cover
        return ss


# ── tooltip helpers ─────────────────────────────────────────────────────────────────────────────────────────────────

def append_more_hint(text: str, hint: str = HELP_HINT) -> str:
    """Rich-text tooltip: ``text`` followed by an italic ``hint`` line (HTML-escaped plain text in, rich text out)."""
    return (f"<div style='white-space:normal;'>{html.escape(text)}</div>"
            f"<div style='margin-top:4px;'><i>{html.escape(hint)}</i></div>")


def help_tooltip(explainer_id: str, hint: str = HELP_HINT) -> str:
    """The hover text of an explainer: its one-line tooltip plus the hint ("Click ? for more")."""
    return append_more_hint(_ex.get(explainer_id).tooltip_text(), hint)


def help_tooltip_plain(explainer_id: str, hint: str = HELP_HINT) -> str:
    """Same as :func:`help_tooltip` as plain text (for places that cannot take rich text)."""
    return f"{_ex.get(explainer_id).tooltip_text()} ({hint})"


def set_help_tooltip(widget: QWidget, explainer_id: str, base_text: Optional[str] = None, hint: str = HELP_HINT) -> None:
    """Set ``widget``'s tooltip to ``base_text`` (or the explainer's one-liner) plus the hint."""
    text = base_text if base_text is not None else _ex.get(explainer_id).tooltip_text()
    widget.setToolTip(append_more_hint(text, hint))


def show_help_tooltip(widget: QWidget, explainer_id: str, global_pos=None, hint: str = HELP_HINT) -> None:
    """Show the hover text immediately (for example from a context menu or a key press)."""
    pos = global_pos if global_pos is not None else widget.mapToGlobal(widget.rect().bottomLeft())
    QToolTip.showText(pos, help_tooltip(explainer_id, hint), widget)


# ── the ? button ────────────────────────────────────────────────────────────────────────────────────────────────────

class ExplainerButton(QToolButton):
    """Small round ``?`` help button bound to one explainer id.

    Keyboard accessible (Tab focus, Space/Enter activate, visible focus ring); accessible name "Explain: <title>".
    Colours are read at paint time from the active theme, so it needs no refresh after a theme switch.
    """

    def __init__(self, explainer_id: str, parent: Optional[QWidget] = None, hub: Optional["ExplainerHub"] = None):
        super().__init__(parent)
        ex = _ex.get(explainer_id)          # KeyError for an unknown id: a typo must fail loudly in tests, not silently
        self._id = explainer_id
        self._hub = hub
        self.setObjectName("ExplainerButton")
        self.setAutoRaise(True)
        self.setCursor(Qt.PointingHandCursor)
        self.setFocusPolicy(Qt.StrongFocus)
        self.setFixedSize(BUTTON_SIZE, BUTTON_SIZE)
        self.setText("?")
        self.setToolTip(help_tooltip(explainer_id))
        self.setAccessibleName(f"Explain: {ex.title}")
        self.setAccessibleDescription(ex.tooltip_text())
        self.setWhatsThis(ex.short_text())
        self.clicked.connect(self._open)

    def explainer_id(self) -> str:
        return self._id

    def _open(self) -> None:
        (self._hub or ExplainerHub.instance()).show(self._id, near=self)

    # theme-aware colours (queried by paintEvent and by the tests)
    def ring_colour(self) -> QColor:
        return QColor(themed(_ACCENT, text=True))

    def ink_colour(self) -> QColor:
        return QColor(themed(_ACCENT, text=True))

    def paintEvent(self, _e) -> None:
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        hot = self.underMouse() or self.hasFocus()
        ring = self.ring_colour()
        r = QRectF(self.rect()).adjusted(1.5, 1.5, -1.5, -1.5)
        if hot:
            fill = QColor(ring)
            fill.setAlpha(46)
            p.setBrush(fill)
        else:
            p.setBrush(Qt.NoBrush)
        pen = QPen(ring, 2.0 if self.hasFocus() else 1.3)
        p.setPen(pen)
        p.drawEllipse(r)
        f = QFont(self.font())
        f.setBold(True)
        f.setPixelSize(max(9, int(self.height() * 0.62)))
        p.setFont(f)
        p.setPen(QPen(self.ink_colour()))
        p.drawText(r, Qt.AlignCenter, "?")
        p.end()

    def sizeHint(self) -> QSize:
        return QSize(BUTTON_SIZE, BUTTON_SIZE)


def explainer_label(text: str, explainer_id: str, parent: Optional[QWidget] = None,
                    hub: Optional["ExplainerHub"] = None) -> QLabel:
    """A label ``<text> ?`` whose ``?`` is a link that opens the explainer (for row labels and section headers)."""
    ex = _ex.get(explainer_id)
    lab = QLabel(parent)
    lab.setTextFormat(Qt.RichText)
    lab.setTextInteractionFlags(Qt.TextBrowserInteraction)
    lab.setOpenExternalLinks(False)
    lab.setFocusPolicy(Qt.TabFocus)
    lab.setAccessibleName(f"{text}. Explain: {ex.title}")
    lab.setToolTip(help_tooltip(explainer_id))
    lab._explainer_text = text
    lab._explainer_id = explainer_id

    def _render() -> None:
        col = themed(_ACCENT, text=True)
        lab.setText(f"{html.escape(text)} <a href=\"expl:{explainer_id}\" style=\"color:{col}; text-decoration:none; "
                    f"font-weight:bold;\">?</a>")
    lab.render_help_link = _render           # call again after a theme switch
    _render()
    lab.linkActivated.connect(lambda href: (hub or ExplainerHub.instance()).open_link(href, near=lab))
    return lab


class LearnMoreLink(QLabel):
    """A "Learn more" link. ``target`` is an explainer id (``"details.table"``) or ``"gloss:<term>"``."""

    def __init__(self, target: str, text: str = "Learn more", parent: Optional[QWidget] = None,
                 hub: Optional["ExplainerHub"] = None):
        super().__init__(parent)
        self._target = target
        self._text = text
        self._hub = hub
        href = target if target.startswith(("gloss:", "expl:")) else f"expl:{target}"
        self._href = href
        if href.startswith("expl:"):
            _ex.get(href[5:])                # validate
        elif glossary_entry(href[6:]) is None:
            raise KeyError(f"unknown glossary id: {href[6:]!r}")
        self.setTextFormat(Qt.RichText)
        self.setTextInteractionFlags(Qt.TextBrowserInteraction)
        self.setOpenExternalLinks(False)
        self.setFocusPolicy(Qt.TabFocus)
        self.setAccessibleName(f"{text}: {self.title_text()}")
        self.linkActivated.connect(lambda h: (self._hub or ExplainerHub.instance()).open_link(h, near=self))
        self.render_link()

    def title_text(self) -> str:
        if self._href.startswith("expl:"):
            return _ex.get(self._href[5:]).title
        return glossary_entry(self._href[6:])[0]

    def render_link(self) -> None:
        col = themed(_ACCENT, text=True)
        self.setText(f'<a href="{html.escape(self._href)}" style="color:{col};">{html.escape(self._text)}</a>')

    def href(self) -> str:
        return self._href


# ── the popup ───────────────────────────────────────────────────────────────────────────────────────────────────────

class ExplainerPopup(QDialog):
    """Non-modal explainer window (look of SpokePopup). Title, "In short" band, body, related links, definition strip."""

    glossaryRequested = Signal(str)
    spokeRequested = Signal(str)
    explainerShown = Signal(str)

    def __init__(self, parent: Optional[QWidget] = None):
        super().__init__(parent)
        self.setWindowFlags(Qt.Tool | Qt.WindowCloseButtonHint)
        self.setModal(False)
        self.setObjectName("ExplainerPopup")
        self.setStyleSheet(f"QDialog#ExplainerPopup {{ background:{_BG}; border:1px solid {_BORDER}; }}")
        self.setMinimumSize(POPUP_MIN_WIDTH, POPUP_MIN_HEIGHT)
        self.resize(POPUP_WIDTH, POPUP_DEFAULT_HEIGHT)
        self._history: List[str] = []
        self._current: Optional[str] = None
        self.last_term: Optional[str] = None
        self._glossary = None

        lay = QVBoxLayout(self)
        lay.setContentsMargins(12, 10, 12, 8)
        lay.setSpacing(4)
        top = QHBoxLayout()
        self._back = QPushButton("< Back")
        self._back.setFlat(True)
        self._back.setCursor(Qt.PointingHandCursor)
        self._back.setStyleSheet(f"QPushButton {{ color:{_ACCENT}; font-size:10pt; border:none; padding:2px 6px; }}"
                                 "QPushButton:hover { color:#ffffff; }")
        self._back.setAccessibleName("Back to the previous explainer")
        self._back.clicked.connect(self.go_back)
        self._back.setVisible(False)
        self._title = QLabel("")
        self._title.setWordWrap(True)
        self._title.setStyleSheet(f"color:{_FG}; font-size:13pt; font-weight:bold;")
        top.addWidget(self._back)
        top.addWidget(self._title, 1)
        self._short = QLabel("")
        self._short.setTextFormat(Qt.RichText)
        self._short.setWordWrap(True)
        self._short.setOpenExternalLinks(False)
        self._short.setTextInteractionFlags(Qt.TextBrowserInteraction)
        self._short.linkActivated.connect(self._on_link)
        self._body = QLabel("")
        self._body.setTextFormat(Qt.RichText)
        self._body.setWordWrap(True)
        self._body.setAlignment(Qt.AlignTop | Qt.AlignLeft)
        self._body.setOpenExternalLinks(False)
        self._body.setTextInteractionFlags(Qt.TextBrowserInteraction)
        self._body.setStyleSheet("background:transparent;")
        self._body.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Minimum)
        self._body.linkActivated.connect(self._on_link)
        inner = QWidget()
        il = QVBoxLayout(inner)
        il.setContentsMargins(0, 0, 6, 0)
        il.addWidget(self._body)
        il.addStretch(1)
        self._scroll = QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._scroll.setFrameShape(QFrame.NoFrame)
        self._scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self._scroll.setStyleSheet("QScrollArea { background:transparent; } QScrollArea > QWidget > QWidget { background:transparent; }")
        self._scroll.setWidget(inner)
        self._defn = QLabel("")
        self._defn.setTextFormat(Qt.RichText)
        self._defn.setWordWrap(True)
        self._defn.setStyleSheet(f"background:#10283d; color:{_FG}; border:1px solid #3d6a95; padding:6px 8px; font-size:10pt;")
        self._defn.setVisible(False)
        self._gloss_btn = QPushButton("Glossary")
        self._gloss_btn.setToolTip("Open the searchable glossary of plain-language definitions")
        self._gloss_btn.setStyleSheet("QPushButton { background:#1d3550; color:#e6edf3; border:1px solid #3d6a95; padding:4px 12px; }"
                                      "QPushButton:hover { background:#27496d; }")
        self._gloss_btn.clicked.connect(lambda: self.open_glossary(self.last_term))
        self._foot = QLabel("Underlined words are explained in the Glossary. Esc closes this window.")
        self._foot.setStyleSheet(f"color:{_DIM}; font-size:8pt;")
        self._foot.setWordWrap(True)
        foot = QHBoxLayout()
        foot.addWidget(self._foot, 1)
        foot.addWidget(self._gloss_btn)
        lay.addLayout(top)
        lay.addWidget(self._short)
        lay.addWidget(self._scroll, 1)
        lay.addWidget(self._defn)
        lay.addLayout(foot)

    # -- content ------------------------------------------------------------------------------------------------
    def current_id(self) -> Optional[str]:
        return self._current

    def history(self) -> List[str]:
        return list(self._history)

    def show_explainer(self, explainer_id: str, push: bool = True) -> None:
        ex = _ex.get(explainer_id)
        if push and self._current and self._current != explainer_id:
            self._history.append(self._current)
        self._current = explainer_id
        self.setWindowTitle(ex.title)
        self._title.setText(ex.title)
        self.setAccessibleName(f"Explainer: {ex.title}")
        self._render(ex)
        self._back.setVisible(bool(self._history))
        self._defn.setVisible(False)
        self._scroll.verticalScrollBar().setValue(0)
        self.explainerShown.emit(explainer_id)

    def _render(self, ex) -> None:
        link = themed(_ACCENT, text=True)
        fg, head, dim = themed(_FG), themed(_TITLE, text=True), themed(_DIM)
        self._short.setText(_remap(
            f'<div style="padding:7px 9px; background:#183049; color:#ffffff; font-size:11pt; font-weight:bold; '
            f'line-height:135%;">{markup_to_html(ex.short_text(), "#cfe8ff")}</div>'))
        parts = [paragraph_html(p, link, fg, head) for p in ex.paragraphs()]
        lim = ex.limits_text()
        if lim:
            parts.append(f'<div style="margin-top:10px; color:{head}; font-weight:bold; font-size:11.5pt;">Limits</div>')
            parts.append(paragraph_html(lim, link, fg, head))
        rel = [r for r in ex.related if _ex.has(r)]
        if rel:
            links = " &middot; ".join(f'<a href="expl:{r}" style="color:{link};">{html.escape(_ex.get(r).title)}</a>' for r in rel)
            parts.append(f'<div style="margin-top:12px; color:{dim}; font-size:9.5pt;">See also: {links}</div>')
        self._body.setText(_remap("".join(parts)))

    def _sync_style_sheets(self) -> None:
        """Re-map this window's own style sheets onto the active theme (the app-wide filter does this on first show;
        doing it here too keeps the popup correct when no filter is installed, e.g. in tests and scripts)."""
        try:
            from .theme_sync import sync_widget
            for w in [self, *self.findChildren(QWidget)]:
                sync_widget(w)
        except Exception:   # pragma: no cover
            pass

    def showEvent(self, e) -> None:
        self._sync_style_sheets()
        if self._current:
            self._render(_ex.get(self._current))
        super().showEvent(e)

    def refresh_theme(self) -> None:
        """Theme changed: re-map style sheets and re-render the rich text."""
        self._sync_style_sheets()
        if self._current:
            self._render(_ex.get(self._current))

    # -- interaction ---------------------------------------------------------------------------------------------
    def go_back(self) -> None:
        if self._history:
            self.show_explainer(self._history.pop(), push=False)
            self._back.setVisible(bool(self._history))

    def handle_link(self, href: str) -> None:
        if href.startswith("expl:"):
            if _ex.has(href[5:]):
                self.show_explainer(href[5:])
        elif href.startswith("gloss:"):
            self.show_term(href[6:])
        elif href.startswith("spoke:"):
            self.show_spoke(href[6:])

    _on_link = handle_link

    def show_term(self, term_id: str) -> bool:
        """Definition strip for a glossary id (``fillet.glossary`` or the proposed additions); False if unknown."""
        entry = glossary_entry(term_id)
        if entry is None:
            return False
        self.last_term = term_id
        self._defn.setText(_remap(f'<b style="color:{_ACCENT};">{html.escape(entry[0])}</b>: {html.escape(entry[2])}'))
        self._defn.setVisible(True)
        return True

    def show_spoke(self, key: str) -> bool:
        """Spoke links: show the spoke's one-line summary in the strip and ask the owner (hub signal) to open its full popup."""
        from ..authenticity_spokes import SPOKE_IN_SHORT
        line = SPOKE_IN_SHORT.get(key)
        if line is None:
            return False
        self._defn.setText(_remap(f'<b style="color:{_ACCENT};">{html.escape(key)}</b>: {html.escape(line)}'))
        self._defn.setVisible(True)
        self.spokeRequested.emit(key)
        return True

    def open_glossary(self, term_id: Optional[str] = None):
        self.glossaryRequested.emit(term_id or "")
        from .glossary_dialog import GlossaryDialog
        if self._glossary is None:
            self._glossary = GlossaryDialog(self.parent() or self)
        if term_id and term_id in _gloss_ids():
            self._glossary.select(term_id)
        self._glossary.show()
        self._glossary.raise_()
        return self._glossary

    def show_near(self, widget: Optional[QWidget]) -> None:
        """Show (and raise) beside ``widget`` when given: left of it if there is room, else right; clamped to its screen."""
        self.show()
        self.raise_()
        self.activateWindow()
        from . import placement
        # W191: beside the main window when it fits entirely, else centred over it; always fully on the visible screen
        placement.place_help_window(self, ref=widget.window() if widget is not None else None)

    def keyPressEvent(self, e) -> None:
        if e.key() == Qt.Key_Escape:
            self.close()
            e.accept()
            return
        if e.key() == Qt.Key_Backspace and self._history:
            self.go_back()
            e.accept()
            return
        super().keyPressEvent(e)

    def sizeHint(self) -> QSize:
        return QSize(POPUP_WIDTH, POPUP_DEFAULT_HEIGHT)


def _gloss_ids() -> set:
    from ..glossary import GLOSSARY
    return set(GLOSSARY)


# ── the hub ─────────────────────────────────────────────────────────────────────────────────────────────────────────

class ExplainerHub(QObject):
    """One reusable popup (and glossary window) for a whole main window; ``ExplainerHub.instance()`` is the default hub."""

    spokeRequested = Signal(str)
    _instance: Optional["ExplainerHub"] = None

    def __init__(self, parent: Optional[QObject] = None):
        super().__init__(parent)
        self._popup: Optional[ExplainerPopup] = None

    @classmethod
    def instance(cls) -> "ExplainerHub":
        if cls._instance is not None:
            try:
                cls._instance.objectName()
            except RuntimeError:          # its C++ object died with an earlier QApplication (tests): start afresh
                cls._instance = None
        if cls._instance is None:
            cls._instance = cls()
        return cls._instance

    @classmethod
    def reset_instance(cls) -> None:
        """Drop the default hub (tests; or when the main window is destroyed)."""
        if cls._instance is not None and cls._instance._popup is not None:
            try:
                cls._instance._popup.close()
                cls._instance._popup.deleteLater()
            except RuntimeError:      # already deleted with an earlier QApplication
                pass
        try:
            from .manual_window import reset_manual_window
            reset_manual_window()
        except Exception:     # pragma: no cover
            pass
        cls._instance = None

    def popup(self, parent: Optional[QWidget] = None) -> ExplainerPopup:
        """The small explainer popup. Kept as the graceful fallback when the manual window cannot be opened."""
        if self._popup is not None:
            try:
                self._popup.objectName()
            except RuntimeError:      # C++ object died with an earlier QApplication: start afresh
                self._popup = None
        if self._popup is None:
            self._popup = ExplainerPopup(parent)
            self._popup.spokeRequested.connect(self.spokeRequested)
        return self._popup

    def manual(self, parent: Optional[QWidget] = None):
        """The one Fillet Manual window (created on first use)."""
        from .manual_window import manual_window
        return manual_window(parent)

    def show(self, explainer_id: str, near: Optional[QWidget] = None):
        """Open the Fillet Manual at the page of ``explainer_id`` (W191). Falls back to the small popup if the manual
        cannot be shown. Returns the window that was opened."""
        try:
            from .. import manual as _man
            from .manual_window import open_manual
            if _man.resolve(explainer_id) is not None:
                return open_manual(explainer_id, near=near)
        except Exception:     # pragma: no cover - help must never break the program
            pass
        return self.show_popup(explainer_id, near=near)

    def show_popup(self, explainer_id: str, near: Optional[QWidget] = None) -> ExplainerPopup:
        pop = self.popup(near.window() if near is not None else None)
        pop.show_explainer(explainer_id)
        pop.show_near(near)
        return pop

    def open_link(self, href: str, near: Optional[QWidget] = None) -> None:
        """``expl:ID`` opens the explainer page; ``gloss:ID`` opens the glossary entry; ``spoke:KEY`` forwards to the owner."""
        if href.startswith("expl:"):
            self.show(href[5:], near=near)
        elif href.startswith("gloss:"):
            try:
                from .. import manual as _man
                from .manual_window import open_manual
                if _man.resolve(href) is not None:
                    open_manual(href, near=near)
                    return
            except Exception:     # pragma: no cover
                pass
            pop = self.popup(near.window() if near is not None else None)
            pop.open_glossary(href[6:])
        elif href.startswith("spoke:"):
            self.spokeRequested.emit(href[6:])
        else:
            self.show(href, near=near)


# ── attach to an existing widget (no visible button) ────────────────────────────────────────────────────────────────

def set_short_tip(widget: QWidget, key: str, hub: Optional[ExplainerHub] = None) -> QShortcut:
    """Give ``widget`` the SHORT hover text of ``fillet.tip_details`` entry ``key`` (plus an F1 hint). The long text lives in
    the Fillet Manual page "Controls in detail": F1 on the widget (or anywhere inside it) opens it at the right entry."""
    from .. import tip_details as _td
    widget.setToolTip(append_more_hint(_td.short(key), "Press F1 for details"))
    widget.setProperty("manual_target", _td.anchor(key))
    sc = QShortcut(QKeySequence(Qt.Key_F1), widget)
    sc.setContext(Qt.WidgetShortcut)
    sc.activated.connect(lambda: (hub or ExplainerHub.instance()).show(_td.anchor(key), near=widget))
    return sc


def attach_explainer(widget: QWidget, explainer_id: str, hub: Optional[ExplainerHub] = None,
                     base_tooltip: Optional[str] = None) -> QShortcut:
    """Give ``widget`` the explainer's tooltip (with an "F1" hint), What's This text and an F1 shortcut. Returns the shortcut.

    Use this for combo boxes, spin boxes and table headers where a visible ``?`` would clutter the layout.
    """
    ex = _ex.get(explainer_id)
    set_help_tooltip(widget, explainer_id, base_text=base_tooltip, hint=SHORTCUT_HINT)
    widget.setWhatsThis(ex.short_text())
    widget.setProperty("explainer_id", explainer_id)
    sc = QShortcut(QKeySequence(Qt.Key_F1), widget)
    sc.setContext(Qt.WidgetShortcut)
    sc.activated.connect(lambda: (hub or ExplainerHub.instance()).show(explainer_id, near=widget))
    return sc
