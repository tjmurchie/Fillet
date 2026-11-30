"""Right-hand help panel: page intros, manual excerpts, glossary entries and option cards rendered as Markdown.

* ``show_topic(id)``    page intro (``data/help/pages/<id>.md``) or, for ids without one (``stage3``), the manual excerpt
* ``show_excerpt(id)``  generated manual excerpt (``data/help/manual/<id>.md``): "Read the full manual section"
* ``show_option(rec)``  card of one catalogue option (``show_option(rec, state)`` adds the effective default)
* ``show_term(key)``    glossary definition

Links inside the text use three schemes, routed by :meth:`HelpPanel.route_link`: ``fillet-help:<topic>``,
``fillet-option:<option id>`` and ``fillet-glossary:<term key>``. The first occurrence of each glossary term in a page or
excerpt is linked automatically. Back and Forward move through what was shown; the compact pipeline strip at the top
highlights the page's stage and opens a stage's excerpt when clicked; "Follow focus" shows the card of the setting that has
the keyboard focus (debounced). "Open the full manual" opens the repository's manual when it exists, else the repository
address from the package metadata.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Callable, List, Optional, Tuple

from qtpy.QtCore import QSettings, Qt, QTimer, QUrl, Signal
from qtpy.QtGui import (QBrush, QColor, QDesktopServices, QFont, QPalette, QTextCharFormat, QTextCursor, QTextFormat,
                        QTextTable)
from qtpy.QtWidgets import (QApplication, QCheckBox, QHBoxLayout, QLabel, QPushButton, QTextBrowser, QVBoxLayout,
                            QWidget, QWizardPage)

from fillet.wizard import helpcore

from .. import style
from ..style import SPACE_S, SPACE_XS
from .pipeline_diagram import PipelineDiagram

PAGES_DIR = helpcore.PAGES_DIR
FOLLOW_FOCUS_KEY = "launchWizard/followFocus"
FOCUS_DEBOUNCE_MS = 250
HISTORY_LIMIT = 40

_EMPTY = "There is no help text for this step yet."


def _property_id(name: str, fallback: int) -> int:
    prop = getattr(getattr(QTextFormat, "Property", QTextFormat), name, None) or getattr(QTextFormat, name, None)
    return int(getattr(prop, "value", prop)) if prop is not None else fallback


# Block-format properties that Qt's Markdown reader sets on fenced and indented code blocks.
CODE_BLOCK_PROPERTIES = (_property_id("BlockCodeLanguage", 4240), _property_id("BlockCodeFence", 4241))

# Page intro topics whose manual excerpt has another name.
EXCERPT_ALIAS = {"welcome": "overview", "tutorial": "databases"}

Entry = Tuple[str, str, str, Optional[str]]       # key, markdown, heading, excerpt topic


def topic_file(topic: str) -> Path:
    """Path of the page intro for *topic* (hyphens and underscores are interchangeable)."""
    return helpcore.page_file(topic)


def topic_markdown(topic: str) -> Optional[str]:
    """Markdown of a page intro, or None when the topic has no file."""
    return helpcore.page_markdown(topic)


def option_markdown(rec: Any, **kwargs: Any) -> str:
    """Markdown card for a catalogue record (see :func:`fillet.wizard.helpcore.option_card_markdown`)."""
    return helpcore.option_card_markdown(rec, **kwargs)


def link_colour(tokens: Any) -> str:
    """Link colour that stays readable on the panel background of the theme."""
    return "#0b5cad" if tokens.get("light") else "#4fc3f7"


def finish_document(browser: QTextBrowser, tk: Any) -> None:
    """Theme-aware finish of a rendered Markdown document: palette, link colour, table borders, code-block look.

    Qt's Markdown reader takes the link colour from the application palette and draws tables without borders and code blocks
    in the body font, so the result is adjusted here once per rendering.
    """
    link = QColor(link_colour(tk))
    pal = browser.palette()
    pal.setColor(QPalette.ColorRole.Link, link)
    pal.setColor(QPalette.ColorRole.Text, QColor(tk["text"]))
    pal.setColor(QPalette.ColorRole.Base, QColor(tk["panel"]))
    browser.setPalette(pal)
    doc = browser.document()
    for frame in doc.rootFrame().childFrames():
        if isinstance(frame, QTextTable):
            fmt = frame.format()
            fmt.setBorder(1)
            fmt.setBorderBrush(QBrush(QColor(tk["border"])))
            fmt.setCellPadding(4)
            fmt.setCellSpacing(0)
            frame.setFormat(fmt)
    mono = QTextCharFormat()
    mono.setFontFamily("monospace")
    mono.setFontFixedPitch(True)
    mono.setFontStyleHint(QFont.StyleHint.Monospace)
    anchors = []
    block = doc.begin()
    while block.isValid():
        fmt = block.blockFormat()
        if any(fmt.hasProperty(p) for p in CODE_BLOCK_PROPERTIES):
            fmt.setBackground(QBrush(QColor(tk["alt"])))
            cursor = QTextCursor(doc)
            cursor.setPosition(block.position())
            cursor.setBlockFormat(fmt)
            cursor.movePosition(QTextCursor.MoveOperation.EndOfBlock, QTextCursor.MoveMode.KeepAnchor)
            cursor.mergeCharFormat(mono)
        it = block.begin()
        while not it.atEnd():
            frag = it.fragment()
            if frag.isValid() and frag.charFormat().isAnchor():
                anchors.append((frag.position(), frag.length()))
            it += 1
        block = block.next()
    paint = QTextCharFormat()
    paint.setForeground(QBrush(link))
    for position, length in anchors:                  # applied afterwards: formatting can split fragments
        cursor = QTextCursor(doc)
        cursor.setPosition(position)
        cursor.setPosition(position + length, QTextCursor.MoveMode.KeepAnchor)
        cursor.mergeCharFormat(paint)


def option_id_of(widget: Optional[QWidget]) -> str:
    """Catalogue id carried by *widget* or one of its parents (the ``option_id`` property), else ``""``."""
    while widget is not None:
        value = widget.property("option_id")
        if value:
            return str(value)
        widget = widget.parentWidget()
    return ""


class HelpPanel(QWidget):
    """See the module docstring. ``topic_changed`` fires with the key of what is shown."""

    topic_changed = Signal(str)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setObjectName("helpPanel")
        self._entries: List[Entry] = []
        self._index = -1
        self._state_fn: Optional[Callable[[], Any]] = None
        self._styled_theme = ""
        self.last_opened_url = ""
        lay = QVBoxLayout(self)
        lay.setContentsMargins(SPACE_S, 0, 0, 0)
        lay.setSpacing(SPACE_XS)

        head = QHBoxLayout()
        self._heading = QLabel("How this step works")
        self._heading.setProperty("role", "dim")
        self._heading.setAccessibleName("Help panel heading")
        head.addWidget(self._heading, 1)
        self._back = QPushButton("Previous help")
        self._back.setToolTip("Show the previous help text")
        self._back.setAccessibleName("Help back")
        self._back.setEnabled(False)
        self._back.setAutoDefault(False)
        self._back.clicked.connect(self.go_back)
        self._forward = QPushButton("Next help")
        self._forward.setToolTip("Show the next help text")
        self._forward.setAccessibleName("Help forward")
        self._forward.setEnabled(False)
        self._forward.setAutoDefault(False)
        self._forward.clicked.connect(self.go_forward)
        head.addWidget(self._back)
        head.addWidget(self._forward)
        lay.addLayout(head)

        self.strip = PipelineDiagram(compact=True)
        self.strip.stage_activated.connect(self.show_topic)
        lay.addWidget(self.strip)

        self._follow = QCheckBox("Follow focus")
        self._follow.setToolTip("Show the help card of the setting you are editing")
        self._follow.setAccessibleName("Follow focus")
        self._follow.setChecked(self._load_follow())
        self._follow.toggled.connect(self._on_follow_toggled)
        lay.addWidget(self._follow)

        self._body = QTextBrowser()
        self._body.setObjectName("helpBody")
        self._body.setOpenLinks(False)
        self._body.setOpenExternalLinks(False)
        self._body.setAccessibleName("Help text")
        self._body.anchorClicked.connect(self._on_anchor)
        lay.addWidget(self._body, 1)

        self._excerpt_button = QPushButton("Read the full manual section")
        self._excerpt_button.setProperty("linkButton", True)
        self._excerpt_button.setCursor(Qt.CursorShape.PointingHandCursor)
        self._excerpt_button.setToolTip("Show the part of the manual that this help comes from")
        self._excerpt_button.setAccessibleName("Read the full manual section")
        self._excerpt_button.setAutoDefault(False)
        self._excerpt_button.clicked.connect(self._on_excerpt_clicked)
        self._manual_button = QPushButton("Open the full manual")
        self._manual_button.setProperty("linkButton", True)
        self._manual_button.setCursor(Qt.CursorShape.PointingHandCursor)
        self._manual_button.setToolTip("Open the whole manual (the file in the Fillet folder, or the project page)")
        self._manual_button.setAccessibleName("Open the full manual")
        self._manual_button.setAutoDefault(False)
        self._manual_button.clicked.connect(self.open_full_manual)
        foot = QVBoxLayout()            # stacked: side by side they overlap in a narrow panel
        foot.setContentsMargins(0, 0, 0, 0)
        foot.setSpacing(0)
        foot.addWidget(self._excerpt_button, 0, Qt.AlignmentFlag.AlignLeft)
        foot.addWidget(self._manual_button, 0, Qt.AlignmentFlag.AlignLeft)
        lay.addLayout(foot)

        self._focus_timer = QTimer(self)
        self._focus_timer.setSingleShot(True)
        self._focus_timer.setInterval(FOCUS_DEBOUNCE_MS)
        self._focus_timer.timeout.connect(self._apply_focus)
        self._pending_focus: Optional[QWidget] = None
        app = QApplication.instance()
        if app is not None:
            app.focusChanged.connect(self._on_focus_changed)

    # ------------------------------------------------------------------ context

    def set_state_provider(self, fn: Optional[Callable[[], Any]]) -> None:
        """Function returning the wizard state (so option cards can show the effective default)."""
        self._state_fn = fn

    def set_stage(self, number: Optional[int]) -> None:
        """Highlight the pipeline stage the page configures in the strip."""
        self.strip.set_current_stage(number)

    def set_workflow(self, workflow: str, options: Optional[Any] = None) -> None:
        self.strip.set_workflow(workflow, options)

    # ------------------------------------------------------------------ content

    @property
    def current(self) -> str:
        """Key of what is shown: ``topic:<id>``, ``excerpt:<id>``, ``option:<id>`` or ``glossary:<key>``."""
        return self._entries[self._index][0] if 0 <= self._index < len(self._entries) else ""

    def markdown(self) -> str:
        return self._body.toMarkdown()

    def plain_text(self) -> str:
        return self._body.toPlainText()

    def source_markdown(self) -> str:
        """The Markdown that was handed to the viewer (with the glossary links added)."""
        return self._entries[self._index][1] if 0 <= self._index < len(self._entries) else ""

    def heading_text(self) -> str:
        return self._heading.text()

    def history_keys(self) -> List[str]:
        return [e[0] for e in self._entries]

    def can_go_back(self) -> bool:
        return self._index > 0

    def can_go_forward(self) -> bool:
        return 0 <= self._index < len(self._entries) - 1

    def excerpt_topic(self) -> Optional[str]:
        """Topic whose manual excerpt "Read the full manual section" opens, or None."""
        return self._entries[self._index][3] if 0 <= self._index < len(self._entries) else None

    def _show(self, key: str, markdown: str, heading: str, *, remember: bool = True, excerpt: Optional[str] = None,
              autolink: bool = False) -> None:
        """Show *markdown* under *key*. With ``remember`` the entry is added to the history (Back/Forward)."""
        if autolink:
            markdown = helpcore.link_glossary(markdown)
        entry: Entry = (key, markdown, heading, excerpt)
        if remember and self._entries and self.current == key:
            self._entries[self._index] = entry
        elif remember or not self._entries:
            del self._entries[self._index + 1:]
            self._entries.append(entry)
            del self._entries[:-HISTORY_LIMIT]
            self._index = len(self._entries) - 1
        else:
            self._entries[self._index] = entry
        self._render(entry)
        self.topic_changed.emit(key)

    def _render(self, entry: Entry) -> None:
        key, markdown, heading, excerpt = entry
        self._heading.setText(heading)
        self._body.setMarkdown(markdown)
        self._style_document()
        self._body.verticalScrollBar().setValue(0)
        self._back.setEnabled(self.can_go_back())
        self._forward.setEnabled(self.can_go_forward())
        self._excerpt_button.setVisible(bool(excerpt))

    def showEvent(self, event: Any) -> None:  # noqa: N802
        """The panel is built before it belongs to a themed window: apply the window's colours once it is shown."""
        super().showEvent(event)
        if self._theme_name() != self._styled_theme:
            self._style_document()

    def _theme_name(self) -> str:
        return str(getattr(self.window(), "theme", None) or style.current_theme_name())

    def _tokens(self) -> Any:
        return style.tokens(self._theme_name())

    def _style_document(self) -> None:
        """Theme-aware finish of the rendered document: link colour, table borders, code-block background."""
        tk = self._tokens()
        self._styled_theme = tk["theme"]
        finish_document(self._body, tk)

    def show_topic(self, topic: str) -> bool:
        """Show the page intro for *topic*, else its manual excerpt. Returns False (and shows a note) when there is none."""
        key = helpcore.normalise_topic(topic)
        if key == "glossary":
            self._show("topic:glossary", helpcore.glossary_markdown(), "Glossary")
            return True
        text = helpcore.page_markdown(key)
        if text is not None:
            ex = EXCERPT_ALIAS.get(key, key)
            self._show("topic:%s" % key, text, "How this step works",
                       excerpt=ex if helpcore.excerpt_markdown(ex) is not None else None, autolink=True)
            return True
        text = helpcore.excerpt_markdown(key)
        if text is not None:
            self._show("topic:%s" % key, text, "From the manual", autolink=True)
            return True
        self._show("topic:%s" % key, _EMPTY + "\n", "How this step works")
        return False

    def show_excerpt(self, topic: str) -> bool:
        """Show the generated manual excerpt of *topic* (what "Read the full manual section" does)."""
        key = helpcore.normalise_topic(EXCERPT_ALIAS.get(helpcore.normalise_topic(topic), topic))
        text = helpcore.excerpt_markdown(key)
        if text is None:
            return False
        self._show("excerpt:%s" % key, text, "From the manual", autolink=True)
        return True

    def _defaults_text(self, record: Any) -> Tuple[str, str]:
        state = self._state_fn() if self._state_fn is not None else None
        if state is None:
            return "", ""
        try:
            from fillet.wizard import optionrows as rows
            default = rows.default_of(state, record)
            return rows.default_info(record, default).text, rows.recommended_text(record, default)
        except Exception:       # noqa: BLE001 - a card without a default is still useful
            return "", ""

    def card_markdown(self, record: Any) -> str:
        """Card of *record* with the effective default when the state is known."""
        default_text, recommended = self._defaults_text(record)
        return helpcore.option_card_markdown(record, default_text=default_text, recommended=recommended)

    def show_option(self, record: Any, *, remember: bool = True) -> None:
        """Show the card for one catalogue option."""
        topic = helpcore.excerpt_topic_of(record)
        self._show("option:%s" % getattr(record, "id", "?"), self.card_markdown(record), "About this setting",
                   remember=remember, excerpt=topic if topic and helpcore.excerpt_markdown(topic) is not None else None,
                   autolink=True)

    def show_term(self, key: str) -> bool:
        term = helpcore.find_term(key)
        if term is None:
            return False
        self._show("glossary:%s" % term.key, helpcore.term_markdown(term), "Glossary")
        return True

    # ------------------------------------------------------------------ history

    def go_back(self) -> None:
        if self.can_go_back():
            self._index -= 1
            self._render(self._entries[self._index])
            self.topic_changed.emit(self.current)

    def go_forward(self) -> None:
        if self.can_go_forward():
            self._index += 1
            self._render(self._entries[self._index])
            self.topic_changed.emit(self.current)

    # ------------------------------------------------------------------ links

    def route_link(self, text: str) -> bool:
        """Act on a help link (``fillet-help:``, ``fillet-option:``, ``fillet-glossary:`` or an http address)."""
        scheme, target = helpcore.parse_link(text)
        if scheme == helpcore.SCHEME_HELP:
            if target == "glossary" or helpcore.has_topic(target):
                return self.show_topic(target)
            return False
        if scheme == helpcore.SCHEME_OPTION:
            try:
                from fillet.wizard.catalogue import load_catalogue
                rec = load_catalogue().find(target)
            except Exception:       # noqa: BLE001
                rec = None
            if rec is None:
                return False
            self.show_option(rec)
            return True
        if scheme == helpcore.SCHEME_GLOSSARY:
            return self.show_term(target)
        if text.startswith(("http://", "https://")):
            self._open_url(QUrl(text))
            return True
        return False

    def _on_anchor(self, url: Any) -> None:
        self.route_link(url.toString())

    def _on_excerpt_clicked(self) -> None:
        topic = self.excerpt_topic()
        if topic:
            self.show_excerpt(topic)

    def _open_url(self, url: QUrl) -> None:
        self.last_opened_url = url.toString()
        QDesktopServices.openUrl(url)

    def full_manual_url(self) -> QUrl:
        target = helpcore.full_manual_target()
        return QUrl.fromLocalFile(target) if helpcore.manual_path() is not None else QUrl(target)

    def open_full_manual(self) -> None:
        """Open the repository's manual file when it exists, else the repository page."""
        self._open_url(self.full_manual_url())

    # ------------------------------------------------------------------ follow focus

    def _load_follow(self) -> bool:
        value = QSettings("TackleBox", "Fillet").value(FOLLOW_FOCUS_KEY, True)
        return str(value).lower() in ("true", "1")

    def _on_follow_toggled(self, checked: bool) -> None:
        s = QSettings("TackleBox", "Fillet")
        s.setValue(FOLLOW_FOCUS_KEY, bool(checked))
        s.sync()
        if not checked:
            self._focus_timer.stop()

    def follow_focus(self) -> bool:
        return self._follow.isChecked()

    def set_follow_focus(self, on: bool) -> None:
        self._follow.setChecked(bool(on))

    def _owner_page(self) -> Optional[QWidget]:
        widget = self.parentWidget()
        while widget is not None and not isinstance(widget, QWizardPage):
            widget = widget.parentWidget()
        return widget

    def _on_focus_changed(self, _old: Any, new: Any) -> None:
        try:
            if new is None or not self._follow.isChecked() or not self.isVisible():
                return
            if self.isAncestorOf(new):
                return
            owner = self._owner_page()
            if owner is not None and not owner.isAncestorOf(new):
                return
            if not option_id_of(new):
                return
            self._pending_focus = new
            self._focus_timer.start()
        except RuntimeError:        # this panel was deleted while the application still signalled
            return

    def _apply_focus(self) -> None:
        widget, self._pending_focus = self._pending_focus, None
        if widget is None or not self._follow.isChecked():
            return
        try:
            option_id = option_id_of(widget)
        except RuntimeError:        # the widget was deleted while the timer ran
            return
        if not option_id or self.current == "option:%s" % option_id:
            return
        try:
            from fillet.wizard.catalogue import load_catalogue
            rec = load_catalogue().find(option_id)
        except Exception:           # noqa: BLE001
            rec = None
        if rec is not None:
            self.show_option(rec, remember=False)
