"""Base class of every wizard page: header, scrolling content area and a collapsible help panel.

Page contract (state flows through the shared ``WizardState``; the window calls these hooks):

* ``set_state(state)``        fill the widgets from the state (the window skips the call when nothing changed).
* ``get_state(state)``        write the widgets back into the state (never replace the object).
* ``page_issues(report)``     the issues of a validation report that belong to this page.
* ``help_topic()``            id of the page intro in ``data/help/pages``.
* ``stage()``                 pipeline stage to highlight in the diagram (None for none).
* ``is_applicable(state)``    False when the chosen workflow skips this page.
* ``focus_field(field_id)``   put the keyboard focus on a field (catalogue id or ``sheet.<column>``).

To tell the window that something changed, call ``self.emit_changed("<slice>")``; the window debounces
it and re-validates. Register editors with ``self.register_field(id, widget)`` so ``focus_field`` and
click-to-jump from the validation list can find them.
"""
from __future__ import annotations

from typing import Any, Dict, Iterable, List, Optional, Sequence

from qtpy.QtCore import QEvent, QSettings, Qt, Signal
from qtpy.QtGui import QPainter, QPalette
from qtpy.QtWidgets import (QFrame, QLabel, QScrollArea, QSizePolicy, QSplitter, QSplitterHandle, QToolButton,
                            QVBoxLayout, QWidget, QWizardPage)

from ..style import SPACE_L, SPACE_M, SPACE_S, escape_amp, set_property
from .help_panel import HelpPanel

SETTINGS_GROUP = "launchWizard"
DEFAULT_HELP_WIDTH = 340
MIN_HELP_WIDTH = 220
MIN_CENTRAL_WIDTH = 460         # the page keeps at least this much room while the help panel is docked beside it
OVERLAY_MARGIN = 80             # in overlay mode this much of the page stays visible (dimmed) next to the panel
OVERLAY_HINT = "Close panel to see the full page"


def widget_in_transit(widget: QWidget) -> bool:
    """True while a step-list jump walks past the wizard page that contains *widget* (show-time side work is skipped)."""
    parent: Optional[QWidget] = widget
    while parent is not None and not isinstance(parent, WizardPageBase):
        parent = parent.parentWidget()
    return bool(parent is not None and parent.in_transit())


class _GripHandle(QSplitterHandle):
    """A splitter handle that draws a visible grip so the user can see it can be dragged."""

    def paintEvent(self, event: Any) -> None:  # noqa: N802
        painter = QPainter(self)
        colour = self.palette().color(QPalette.ColorRole.Mid)
        painter.fillRect(self.width() // 2 - 1, 4, 2, max(0, self.height() - 8), colour)
        painter.end()


class _GripSplitter(QSplitter):
    def createHandle(self) -> QSplitterHandle:  # noqa: N802
        return _GripHandle(self.orientation(), self)


class _Scrim(QWidget):
    """Semi-opaque cover drawn over the page while the help panel overlaps it; a click closes the panel."""

    clicked = Signal()

    def __init__(self, parent: QWidget) -> None:
        super().__init__(parent)
        self.setObjectName("helpScrim")
        self.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, True)
        self.setStyleSheet("#helpScrim { background: rgba(0, 0, 0, 120); }")
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.hint = QLabel(OVERLAY_HINT, self)
        self.hint.setObjectName("helpScrimHint")
        self.hint.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents, True)
        self.hint.setStyleSheet("color: #ffffff; font-weight: 600; background: transparent; padding: 6px;")
        self.hint.setWordWrap(True)
        self.hint.move(SPACE_S, SPACE_L * 2)

    def set_free_width(self, width: int) -> None:
        """Keep the hint inside the part of the page the panel does not cover."""
        self.hint.setFixedWidth(max(60, width - 2 * SPACE_S))
        self.hint.adjustSize()

    def mousePressEvent(self, event: Any) -> None:  # noqa: N802
        self.clicked.emit()


class WizardPageBase(QWizardPage):
    """See the module docstring. Subclasses set the class attributes and override the hooks they need."""

    PAGE_KEY = ""                 # issue/catalogue page id, e.g. "samples" or "key-decisions"
    TITLE = ""
    SUBTITLE = ""
    STAGE: Optional[int] = None
    WORKFLOWS: Optional[Sequence[str]] = None   # None: every workflow

    state_changed = Signal(str)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._polish_dirty = True
        self._fields: Dict[str, QWidget] = {}
        self._help_collapsed = False
        self._help_width = DEFAULT_HELP_WIDTH
        self.setObjectName("page_%s" % (self.PAGE_KEY or "base"))
        self.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, True)   # the wizard style sheet paints the page background

        outer = QVBoxLayout(self)
        outer.setContentsMargins(SPACE_L, SPACE_M, SPACE_S, SPACE_S)
        outer.setSpacing(SPACE_S)

        self._title_label = QLabel(self.TITLE)
        self._title_label.setObjectName("pageTitle")
        self._title_label.setTextFormat(Qt.TextFormat.PlainText)
        self._title_label.setAccessibleName("Page title")
        self._subtitle_label = QLabel(self.SUBTITLE)
        self._subtitle_label.setObjectName("pageSubtitle")
        self._subtitle_label.setTextFormat(Qt.TextFormat.PlainText)
        self._subtitle_label.setWordWrap(True)
        outer.addWidget(self._title_label)
        outer.addWidget(self._subtitle_label)

        self._splitter = _GripSplitter(Qt.Orientation.Horizontal)
        self._splitter.setChildrenCollapsible(True)
        self._splitter.setHandleWidth(SPACE_S + 2)
        self._help_overlay = False
        self._help_scrim =_Scrim(self)
        self._help_scrim.hide()
        self._help_scrim.clicked.connect(lambda: self.set_help_collapsed(True))

        self._scroll = QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._scroll.setFrameShape(QFrame.Shape.NoFrame)
        # Wide content (a table, a toolbar) scrolls sideways inside the page when the help panel narrows it.
        self._scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        self._scroll.setMinimumWidth(MIN_CENTRAL_WIDTH // 2)    # the docked layout enforces MIN_CENTRAL_WIDTH itself
        self._content = QWidget()
        self._content.setObjectName("pageContent")
        self._content_layout = QVBoxLayout(self._content)
        self._content_layout.setContentsMargins(0, SPACE_S, SPACE_M, SPACE_S)
        self._content_layout.setSpacing(SPACE_M)
        self._scroll.setWidget(self._content)
        # Left pane: the scrolling content with an optional fixed footer under it (hidden until a page uses it).
        self._left = QWidget()
        left_lay = QVBoxLayout(self._left)
        left_lay.setContentsMargins(0, 0, 0, 0)
        left_lay.setSpacing(SPACE_S)
        left_lay.addWidget(self._scroll, 1)
        self._footer = QWidget()
        self._footer.setObjectName("pageFooter")
        self._footer_layout = QVBoxLayout(self._footer)
        self._footer_layout.setContentsMargins(0, 0, SPACE_M, 0)
        self._footer_layout.setSpacing(SPACE_S)
        self._footer.setVisible(False)
        left_lay.addWidget(self._footer)
        self._splitter.addWidget(self._left)
        self._content.installEventFilter(self)
        self._footer.installEventFilter(self)

        self.help_panel = HelpPanel()
        self.help_panel.setMinimumWidth(MIN_HELP_WIDTH)     # lets the page (and the window) get narrow enough for the overlay
        self._splitter.addWidget(self.help_panel)
        self._splitter.setStretchFactor(0, 1)
        self._splitter.setStretchFactor(1, 0)
        self._splitter.setCollapsible(0, False)
        self._splitter.splitterMoved.connect(self._on_splitter_moved)
        outer.addWidget(self._splitter, 1)

        self._toggle = QToolButton(self)
        self._toggle.setObjectName("helpToggle")
        self._toggle.setText("Hide help >")
        self._toggle.setToolTip("Hide the help panel to give the page the full width")
        self._toggle.setAccessibleName("Toggle help panel")
        self._toggle.setAutoRaise(False)
        self._toggle.setCursor(Qt.CursorShape.PointingHandCursor)
        self._toggle.clicked.connect(self.toggle_help)
        self._toggle.raise_()

        self._popover: Any = None
        self.help_panel.set_state_provider(self._wizard_state)
        self.help_panel.set_stage(self.stage())
        self._load_help_settings()
        self.help_panel.show_topic(self.help_topic())

    # ------------------------------------------------------------------ layout helpers

    def content_layout(self) -> QVBoxLayout:
        """Layout inside the scrolling area; add the page's cards and rows here."""
        return self._content_layout

    def footer_layout(self) -> QVBoxLayout:
        """Layout of a fixed strip under the scrolling area (always visible; shown once a page asks for it)."""
        self._footer.setVisible(True)
        return self._footer_layout

    def add_stretch(self) -> None:
        self._content_layout.addStretch(1)

    def title_text(self) -> str:
        return self.TITLE

    def stepper_text(self) -> str:
        """Title as shown in stepper buttons (with ``&`` escaped)."""
        return escape_amp(self.TITLE)

    # ------------------------------------------------------------------ the page contract

    def set_state(self, state: Any) -> None:
        """Fill the widgets from *state*. The default does nothing (placeholder pages)."""

    def get_state(self, state: Any) -> None:
        """Write the widgets into *state*. The default does nothing (placeholder pages)."""

    def page_issues(self, report: Any) -> List[Any]:
        return [i for i in getattr(report, "issues", []) if getattr(i, "page", None) == self.PAGE_KEY]

    def help_topic(self) -> str:
        return (self.PAGE_KEY or "welcome").replace("-", "_")

    def stage(self) -> Optional[int]:
        return self.STAGE

    def is_applicable(self, state: Any) -> bool:
        if self.WORKFLOWS is None:
            return True
        return getattr(state, "workflow", "batch") in self.WORKFLOWS

    # ------------------------------------------------------------------ fields and change signalling

    def register_field(self, field_id: str, widget: QWidget) -> None:
        self._fields[field_id] = widget
        self._polish_dirty = True

    def field_ids(self) -> List[str]:
        return list(self._fields)

    def focus_field(self, field_id: str) -> bool:
        """Focus the editor registered for *field_id* (a ``sheet.<column>`` id falls back to ``sheet``)."""
        widget = self._fields.get(field_id)
        if widget is None and field_id.startswith("sheet."):
            widget = self._fields.get("sheet")
        if widget is None:
            return False
        self._scroll.ensureWidgetVisible(widget)
        widget.setFocus(Qt.FocusReason.OtherFocusReason)
        return True

    def focus_issue(self, field_id: str, row: Optional[int] = None) -> bool:
        """Jump to an issue: the field, and for a table page the row as well (default: just the field)."""
        return self.focus_field(field_id) if field_id else False

    def on_report(self, report: Any) -> None:
        """Called by the window with every new validation report (``None`` when validation failed). Default: nothing."""

    def emit_changed(self, slice_name: str = "") -> None:
        """Tell the window the state this page edits changed (it debounces and re-validates)."""
        self.state_changed.emit(slice_name or self.PAGE_KEY)

    # ------------------------------------------------------------------ help panel

    def _settings(self) -> QSettings:
        return QSettings("TackleBox", "Fillet")

    def _help_cache(self) -> Optional[Dict[str, Any]]:
        """The window's in-memory copy of the help settings (None for a page that is not in a wizard window)."""
        cache = getattr(self.wizard(), "help_settings_cache", None)
        return cache if isinstance(cache, dict) else None

    def _load_help_settings(self) -> None:
        cache = self._help_cache()
        if cache is not None and "collapsed" in cache:          # read the settings once per window, not on every page show
            self._help_collapsed, self._help_width = bool(cache["collapsed"]), int(cache["width"])
        else:
            s = self._settings()
            collapsed = s.value(SETTINGS_GROUP + "/helpCollapsed", False)
            self._help_collapsed = str(collapsed).lower() in ("true", "1")
            try:
                self._help_width = max(MIN_HELP_WIDTH, int(s.value(SETTINGS_GROUP + "/helpWidth", DEFAULT_HELP_WIDTH)))
            except (TypeError, ValueError):
                self._help_width = DEFAULT_HELP_WIDTH
            if cache is not None:
                cache.update(collapsed=self._help_collapsed, width=self._help_width)
        self.help_panel.setVisible(not self._help_collapsed)
        self._sync_toggle()

    def _save_help_settings(self) -> None:
        s = self._settings()
        s.setValue(SETTINGS_GROUP + "/helpCollapsed", self._help_collapsed)
        s.setValue(SETTINGS_GROUP + "/helpWidth", self._help_width)
        cache = self._help_cache()
        if cache is not None:
            cache.update(collapsed=self._help_collapsed, width=self._help_width)

    def help_collapsed(self) -> bool:
        return self._help_collapsed

    def set_help_collapsed(self, collapsed: bool) -> None:
        self._help_collapsed = bool(collapsed)
        self._update_help_mode()
        self._apply_splitter_sizes()
        self._place_toggle()
        self._save_help_settings()

    def toggle_help(self) -> None:
        self.set_help_collapsed(not self._help_collapsed)

    def _wizard_state(self) -> Any:
        wizard = self.wizard()
        return getattr(wizard, "state", None) if wizard is not None else None

    def show_option_in_panel(self, record: Any) -> None:
        """Show the card of a catalogue option in the help panel (opening the panel when it is collapsed)."""
        if self._help_collapsed:
            self.set_help_collapsed(False)
        self.help_panel.show_option(record)

    def _anchor_for(self, record: Any) -> Optional[QWidget]:
        """The ``?`` button of the visible row that shows *record* (None when no row is visible)."""
        from .setting_row import SettingRow
        for row in self.findChildren(SettingRow):
            if row.option_id == getattr(record, "id", None) and row.isVisible():
                return row.help_button
        return None

    def popover(self) -> Any:
        """The page's pop-up card window (created on first use)."""
        if self._popover is None:
            from .popover import OptionPopover
            pop = OptionPopover(self.window())
            pop.pin_requested.connect(self.show_option_in_panel)
            pop.link_activated.connect(self._on_popover_link)
            self._popover = pop
        return self._popover

    def _on_popover_link(self, url: str) -> None:
        if self._popover is not None:
            self._popover.close()
        if self._help_collapsed:
            self.set_help_collapsed(False)
        self.help_panel.route_link(url)

    def show_option_help(self, record: Any, anchor: Optional[QWidget] = None) -> None:
        """What a row's ``?`` button calls: the card of the option in a pop-up next to the button.

        With no visible ``?`` button to anchor to, the card goes to the help panel instead.
        """
        anchor = anchor or self._anchor_for(record)
        if anchor is None:
            self.show_option_in_panel(record)
            return
        pop = self.popover()
        pop.show_card(record, self.help_panel.card_markdown(record), anchor)

    def jump_to_page(self, page_key: str) -> bool:
        """Go to another wizard page by its key (``samples``, ``databases``, ``plausibility``, ``compute`` ...)."""
        wizard = self.wizard()
        if wizard is None or not hasattr(wizard, "jump_to"):
            return False
        from ..window import KEY_TO_ID
        pid = KEY_TO_ID.get(page_key)
        return bool(pid is not None and wizard.jump_to(pid))

    def help_overlay(self) -> bool:
        """True while the panel floats over a dimmed page (the window is too narrow to dock it beside the page)."""
        return self._help_overlay

    def _fits_docked(self) -> bool:
        need = MIN_CENTRAL_WIDTH + MIN_HELP_WIDTH + self._splitter.handleWidth() + SPACE_L + SPACE_S
        return self.width() >= need

    def _update_help_mode(self) -> None:
        """Dock the panel in the splitter when there is room, otherwise float it over a dimmed page."""
        want_overlay = not self._fits_docked()
        if want_overlay and not self._help_overlay:
            self.help_panel.setParent(self)
            self._help_overlay = True
            self._help_collapsed = True        # a floating panel covers half the page: start closed (the ? toggle opens it)
            cache = self._help_cache()         # in this window only; the saved preference for a wide window is untouched
            if cache is not None:
                cache.update(collapsed=True, width=self._help_width)
        elif not want_overlay and self._help_overlay:
            self._splitter.addWidget(self.help_panel)
            self._help_overlay = False
        self.help_panel.setVisible(not self._help_collapsed)
        show_scrim = self._help_overlay and not self._help_collapsed
        self._help_scrim.setVisible(show_scrim)
        if self._help_overlay:
            area = self._splitter.geometry()
            self._help_scrim.setGeometry(area)
            panel_w = max(MIN_HELP_WIDTH, min(self._help_width, max(MIN_HELP_WIDTH, self.width() - OVERLAY_MARGIN)))
            panel_w = min(panel_w, self.width())
            self.help_panel.setGeometry(max(0, self.width() - panel_w - 2), area.y(), panel_w, area.height())
            self._help_scrim.set_free_width(self.help_panel.x() - area.x())
            if show_scrim:
                self._help_scrim.raise_()
                self.help_panel.raise_()
        self._sync_toggle()

    def _sync_toggle(self) -> None:
        collapsed = self._help_collapsed
        self._toggle.setText("< Help" if collapsed else "Hide help >")
        self._toggle.setToolTip("Show the help panel" if collapsed
                                else "Hide the help panel to give the page the full width")
        # The look comes from the wizard style sheet (``QToolButton#helpToggle`` and its ``[overlay="true"]`` variant);
        # only the dynamic property is set here, and only when it changed (no style-sheet parse per page show).
        strong = bool(self._help_overlay and not collapsed)
        set_property(self._toggle, "overlay", strong)
        self._place_toggle()

    def _place_toggle(self) -> None:
        self._toggle.adjustSize()
        if self._help_collapsed or not self.help_panel.isVisible():
            x = self.width() - self._toggle.width() - 2
        else:
            # on the panel's left edge, just inside the panel in overlay mode and just beside it when docked
            edge = self.help_panel.mapTo(self, self.help_panel.rect().topLeft()).x()
            x = edge + 2 if self._help_overlay else edge - self._toggle.width() - 2
        self._toggle.move(max(0, x), 2)
        self._toggle.raise_()

    def _on_splitter_moved(self, _pos: int, _index: int) -> None:
        sizes = self._splitter.sizes()
        if len(sizes) == 2 and sizes[1] >= MIN_HELP_WIDTH // 2:
            self._help_width = sizes[1]
            self._save_help_settings()
            if sizes[0] < MIN_CENTRAL_WIDTH:                     # the page keeps its minimum width
                self._apply_splitter_sizes()
        self._place_toggle()

    def _apply_splitter_sizes(self) -> None:
        if self._help_overlay:
            return
        total = self._splitter.width() if self._splitter.width() > 100 else max(self.width() or 1, 1)
        if self._help_collapsed:
            self._splitter.setSizes([total, 0])
        else:
            total -= self._splitter.handleWidth()
            help_w = max(MIN_HELP_WIDTH, min(self._help_width, total - MIN_CENTRAL_WIDTH))
            self._splitter.setSizes([max(1, total - help_w), help_w])

    def _sync_help_strip(self) -> None:
        """Dim, in the help panel's pipeline strip, the stages the chosen workflow skips; outline this page's stage."""
        state = self._wizard_state()
        if state is not None:
            self.help_panel.set_workflow(getattr(state, "workflow", "batch"), getattr(state, "options", None))
        self.help_panel.set_stage(self.stage())

    def wrap_long_labels(self, min_chars: int = 20) -> int:
        """Let every long single-line label of the content wrap. A label that cannot wrap makes the whole page
        wider than its scroll area (the right edge is then cut off, because horizontal scrolling is off).
        Returns the number of labels changed."""
        changed = 0
        for label in self._content.findChildren(QLabel):
            if label.property("noWrap"):
                continue                        # badges and counters that must stay on one line
            if not label.wordWrap() and len(label.text()) >= min_chars and label.pixmap() is None:
                label.setWordWrap(True)
                changed += 1
        return changed

    def apply_control_tips(self) -> int:
        """Give every control of the page that has no tooltip its explanation (see ``control_tips``)."""
        from .control_tips import apply_control_tips
        return apply_control_tips(self)

    def mark_polish_dirty(self) -> None:
        """Say that widgets were added (or changed) since the last :meth:`polish_content`, so the next call does its work."""
        self._polish_dirty = True

    def eventFilter(self, obj: Any, event: Any) -> bool:  # noqa: N802
        # A widget added straight to the content or footer area marks the page dirty (no tree walk to find out).
        if event.type() == QEvent.Type.ChildAdded and (obj is self._content or obj is self._footer):
            self._polish_dirty = True
        return super().eventFilter(obj, event)

    def polish_content(self) -> bool:
        """Apply the control tooltips and label wrapping; skipped when nothing was added since the last call
        (a dirty flag set by ``make_row``, ``register_field``, ``set_state`` and child-added events: no widget-tree walk).
        Returns True when it did the work."""
        if not self._polish_dirty:
            return False
        self.apply_control_tips()
        self.wrap_long_labels()
        self._polish_dirty = False
        return True

    def in_transit(self) -> bool:
        """True while a step-list jump merely walks past this page (it is not where the jump ends): skip show work."""
        fn = getattr(self.wizard(), "is_transit_page", None)
        return bool(fn(self)) if fn is not None else False

    def showEvent(self, event: Any) -> None:  # noqa: N802
        super().showEvent(event)
        if self.in_transit():
            return
        if self._polish_dirty:                  # (a page is shown twice per step; the second show has nothing to polish)
            self.polish_content()
        self._load_help_settings()         # the open state and width are shared by every page
        self._update_help_mode()
        self._apply_splitter_sizes()
        self._place_toggle()
        self._sync_help_strip()

    def resizeEvent(self, event: Any) -> None:  # noqa: N802
        super().resizeEvent(event)
        self._update_help_mode()
        self._apply_splitter_sizes()
        self._place_toggle()

    def help_sizes(self) -> Iterable[int]:
        return self._splitter.sizes()


class PlaceholderPage(WizardPageBase):
    """A page whose real content is built in a later phase: title, subtitle and an informational note."""

    def __init__(self, key: str, title: str, subtitle: str, stage: Optional[int] = None,
                 workflows: Optional[Sequence[str]] = None, parent: Optional[QWidget] = None) -> None:
        self.PAGE_KEY = key
        self.TITLE = title
        self.SUBTITLE = subtitle
        self.STAGE = stage
        self.WORKFLOWS = workflows
        super().__init__(parent)
        note = QLabel("The settings for this step are added in a later build step.")
        note.setProperty("role", "dim")
        note.setWordWrap(True)
        self.content_layout().addWidget(note)
        self.add_stretch()
