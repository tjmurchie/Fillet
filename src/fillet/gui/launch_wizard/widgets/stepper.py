"""Left-hand side widget: the list of steps (with state glyphs), the validation bar and the session log path.

The stepper knows nothing about the wizard. The window feeds it the steps, the current step and the
per-step state; a click emits ``jump_requested(page_id)``.
"""
from __future__ import annotations

from typing import Callable, Dict, List, Optional, Sequence, Tuple

from qtpy.QtCore import QEvent, QObject, Qt, QTimer, Signal
from qtpy.QtWidgets import (QFrame, QLabel, QLineEdit, QListWidget, QListWidgetItem, QPushButton, QScrollArea, QSizePolicy,
                            QVBoxLayout, QWidget)

from fillet.wizard import controltips

from ..assets import logo_pixmap
from ..style import GLYPH_ERROR, GLYPH_NONE, GLYPH_OK, GLYPH_WARNING, SPACE_M, SPACE_S, escape_amp, set_property
from .validation_bar import ValidationBar

STATE_GLYPHS = {"ok": GLYPH_OK, "warning": GLYPH_WARNING, "error": GLYPH_ERROR, "unvisited": GLYPH_NONE}
STATE_WORDS = {"ok": "no problems", "warning": "has warnings", "error": "has errors", "unvisited": "not visited yet"}
SIDE_WIDTH = 260
LOGO_HEIGHT = 56
SEARCH_DELAY_MS = 150
SEARCH_LIST_HEIGHT = 260
STEPS_MIN_HEIGHT = 120


def version_text() -> str:
    """``Fillet 1.1.0 - Launch wizard``."""
    from fillet import __version__
    return "Fillet %s - Launch wizard" % __version__


class Stepper(QWidget):
    """Steps with glyphs, the validation bar and the log path line."""

    jump_requested = Signal(int)
    return_requested = Signal()
    search_changed = Signal(str)             # the search text (after a short pause); the window answers with set_search_hits
    search_activated = Signal(str, str)      # (catalogue page, option id) of the chosen result

    def __init__(self, page_titles: Optional[Callable[[str], str]] = None, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setObjectName("stepper")
        self.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, True)   # the wizard style sheet paints its background
        self.setMinimumWidth(SIDE_WIDTH - 20)
        self.setMaximumWidth(SIDE_WIDTH + 20)
        self._buttons: Dict[int, QPushButton] = {}
        self._titles: Dict[int, str] = {}
        self._states: Dict[int, str] = {}
        self._order: List[int] = []
        self._current: Optional[int] = None
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, SPACE_S, 0)
        lay.setSpacing(SPACE_S)
        self.logo = QLabel()
        self.logo.setObjectName("stepperLogo")
        self.logo.setAccessibleName("Fillet logo")
        pixmap = logo_pixmap(LOGO_HEIGHT)
        if pixmap is not None:
            self.logo.setPixmap(pixmap)
            self.logo.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
            lay.addWidget(self.logo)
        else:
            self.logo.setVisible(False)
        # "Fillet <version> - Launch wizard", the same identification line the main GUI splash shows
        self.version_label = QLabel(version_text())
        self.version_label.setObjectName("stepperVersion")
        self.version_label.setProperty("role", "dim")
        self.version_label.setAccessibleName("Fillet version")
        self.version_label.setWordWrap(False)
        lay.addWidget(self.version_label)
        self._build_search(lay)
        self.heading = QLabel("STEPS")
        self.heading.setProperty("role", "dim")
        self.heading.setWordWrap(True)
        lay.addWidget(self.heading)
        self.return_button = QPushButton()
        self.return_button.setObjectName("stepperReturn")
        self.return_button.setAutoDefault(False)
        self.return_button.setVisible(False)
        self.return_button.clicked.connect(lambda _checked=False: self.return_requested.emit())
        lay.addWidget(self.return_button)
        # The step buttons live in a vertical-only scroll area so a short window scrolls them instead of squashing them.
        self._steps_scroll = QScrollArea()
        self._steps_scroll.setObjectName("stepperSteps")
        self._steps_scroll.setWidgetResizable(True)
        self._steps_scroll.setFrameShape(QFrame.Shape.NoFrame)
        self._steps_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self._steps_scroll.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        self._steps_scroll.setMinimumHeight(STEPS_MIN_HEIGHT)
        self._steps_scroll.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Preferred)
        self._steps_scroll.setAccessibleName("Steps")
        self._steps_body = QWidget()
        self._steps_body.setObjectName("stepperStepsBody")
        self._steps_layout = QVBoxLayout(self._steps_body)
        self._steps_layout.setContentsMargins(0, 0, 0, 0)
        self._steps_layout.setSpacing(2)
        self._steps_layout.addStretch(1)
        self._steps_scroll.setWidget(self._steps_body)
        self._steps_scroll.viewport().setAutoFillBackground(False)      # the sidebar colour shows through (not white)
        self._steps_body.setAutoFillBackground(False)
        lay.addWidget(self._steps_scroll)
        lay.addSpacing(SPACE_M)
        self.validation = ValidationBar(page_titles)
        lay.addWidget(self.validation)
        self._outer = lay
        self._idx_steps = lay.indexOf(self._steps_scroll)
        self._idx_validation = lay.indexOf(self.validation)
        lay.addStretch(1)
        self._idx_tail = lay.count() - 1
        self._apply_list_stretch(False)
        self.validation._toggle.toggled.connect(self._apply_list_stretch)
        self.draft_label = QLabel("")
        self.draft_label.setObjectName("sideDraft")
        self.draft_label.setProperty("role", "dim")
        self.draft_label.setAccessibleName("Draft saved")
        self.draft_label.setToolTip(controltips.tooltip_for("drafts", "draft saved"))
        self.draft_label.setVisible(False)
        lay.addWidget(self.draft_label)
        self._log = QLabel("")
        self._log.setObjectName("sideLog")
        self._log.setWordWrap(True)
        self._log.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self._log.setAccessibleName("Session log path")
        lay.addWidget(self._log)
        self.set_log_path(None)

    def _apply_list_stretch(self, list_open: bool) -> None:
        """With the findings list open it gets twice the share of the step list (both scroll); closed, spare height is
        left empty below the validation summary."""
        lay = self._outer
        lay.setStretch(self._idx_steps, 1)
        lay.setStretch(self._idx_validation, 2 if list_open else 0)
        lay.setStretch(self._idx_tail, 0)
        self.logo.setVisible(bool(self.logo.pixmap() and not self.logo.pixmap().isNull()) and not list_open)

    # ------------------------------------------------------------------ settings search

    def _build_search(self, lay: QVBoxLayout) -> None:
        """The settings search box and its result list (hidden while there is nothing to show)."""
        from fillet.wizard.tooltips import tooltip_from_parts
        self.search_edit = QLineEdit()
        self.search_edit.setObjectName("settingsSearch")
        self.search_edit.setPlaceholderText("Search settings (Ctrl+K)")
        self.search_edit.setClearButtonEnabled(True)
        self.search_edit.setAccessibleName("Search settings")
        self.search_edit.setToolTip(tooltip_from_parts(
            "Search settings",
            "Finds a setting by its name, command-line flag, configuration key or words from its description, in any page.",
            "Choosing a result opens its page and puts the cursor in that setting. Nothing is changed.",
            "When you know what you want to change but not where it is. Press Ctrl+K from anywhere."))
        self.search_edit.installEventFilter(self)
        lay.addWidget(self.search_edit)
        self.search_results = QListWidget()
        self.search_results.setObjectName("settingsSearchResults")
        self.search_results.setAccessibleName("Search results")
        self.search_results.setToolTip(tooltip_from_parts(
            "Search results",
            "Settings that match the search words, best match first. Each line shows the setting, its page and group.",
            "Press Enter or double-click to open the setting's page.", ""))
        self.search_results.setWordWrap(True)
        self.search_results.setTextElideMode(Qt.TextElideMode.ElideRight)
        self.search_results.setMaximumHeight(SEARCH_LIST_HEIGHT)
        self.search_results.setVisible(False)
        lay.addWidget(self.search_results)
        self._hits: List[object] = []
        self._search_timer = QTimer(self)
        self._search_timer.setSingleShot(True)
        self._search_timer.setInterval(SEARCH_DELAY_MS)
        self._search_timer.timeout.connect(lambda: self.search_changed.emit(self.search_edit.text()))
        self.search_edit.textChanged.connect(self._on_search_text)
        self.search_results.itemActivated.connect(self._on_hit_activated)
        self.search_results.itemClicked.connect(self._on_hit_activated)

    def _on_search_text(self, text: str) -> None:
        if not text.strip():
            self.set_search_hits([], "")
            return
        self._search_timer.start()

    def focus_search(self) -> None:
        self.search_edit.setFocus(Qt.FocusReason.ShortcutFocusReason)
        self.search_edit.selectAll()

    def set_search_hits(self, hits: Sequence[object], page_title_of: Callable[[str], str] | str = "") -> None:
        """Show *hits* (``settingsearch.Hit`` objects); an empty query hides the list, a query without hits says so."""
        self.search_results.clear()
        self._hits = list(hits)
        query = self.search_edit.text().strip()
        if not query:
            self.search_results.setVisible(False)
            return
        titles = page_title_of if callable(page_title_of) else (lambda key: key)
        if not self._hits:
            item = QListWidgetItem("No setting matches \"%s\"." % query)
            item.setFlags(Qt.ItemFlag.NoItemFlags)
            self.search_results.addItem(item)
        for hit in self._hits:
            where = titles(hit.page)
            item = QListWidgetItem("%s\n%s%s" % (hit.label, where, ("  /  " + hit.group.title()) if hit.group else ""))
            item.setData(Qt.ItemDataRole.UserRole, (hit.page, hit.id))
            tip = hit.snippet or hit.label
            if hit.flag:
                tip = "%s\n%s" % (hit.flag, tip)
            item.setToolTip(tip)
            self.search_results.addItem(item)
        self.search_results.setVisible(True)
        if self._hits:
            self.search_results.setCurrentRow(0)

    def hit_count(self) -> int:
        return len(self._hits)

    def activate_hit(self, row: int = 0) -> bool:
        item = self.search_results.item(row)
        if item is None or item.data(Qt.ItemDataRole.UserRole) is None:
            return False
        self._on_hit_activated(item)
        return True

    def _on_hit_activated(self, item: QListWidgetItem) -> None:
        data = item.data(Qt.ItemDataRole.UserRole)
        if not data:
            return
        page, option_id = data
        self.search_edit.blockSignals(True)
        self.search_edit.clear()
        self.search_edit.blockSignals(False)
        self.set_search_hits([], "")
        self.search_activated.emit(page, option_id)

    def eventFilter(self, obj: QObject, event: QEvent) -> bool:  # noqa: N802
        if obj is self.search_edit and event.type() == QEvent.Type.KeyPress:
            key = event.key()
            if key in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
                self._search_timer.stop()
                self.search_changed.emit(self.search_edit.text())       # make sure the list is current
                row = max(0, self.search_results.currentRow())
                self.activate_hit(row)
                return True
            if key in (Qt.Key.Key_Down, Qt.Key.Key_Up) and self.search_results.isVisibleTo(self) and self.search_results.count():
                step = 1 if key == Qt.Key.Key_Down else -1
                row = min(self.search_results.count() - 1, max(0, self.search_results.currentRow() + step))
                self.search_results.setCurrentRow(row)
                return True
            if key == Qt.Key.Key_Escape and (self.search_edit.text() or self.search_results.isVisibleTo(self)):
                self.search_edit.clear()
                return True
        return super().eventFilter(obj, event)

    def set_draft_text(self, text: str) -> None:
        """The small 'Draft saved HH:MM' line above the log path (hidden while empty)."""
        self.draft_label.setText(text)
        self.draft_label.setVisible(bool(text))

    # ------------------------------------------------------------------ steps

    def set_steps(self, steps: Sequence[Tuple[int, str]]) -> None:
        """Replace the step list with ``(page_id, title)`` pairs (titles are escaped for Qt mnemonics)."""
        for button in self._buttons.values():
            self._steps_layout.removeWidget(button)
            button.setParent(None)
            button.deleteLater()
        self._buttons.clear()
        self._titles = {pid: title for pid, title in steps}
        self._order = [pid for pid, _ in steps]
        for pid, title in steps:
            button = QPushButton()
            button.setProperty("stepItem", True)
            button.setFlat(True)
            button.setFocusPolicy(Qt.FocusPolicy.TabFocus)
            button.clicked.connect(lambda _checked=False, p=pid: self.jump_requested.emit(p))
            self._buttons[pid] = button
            self._steps_layout.insertWidget(self._steps_layout.count() - 1, button)
            self._states.setdefault(pid, "unvisited")
            self._refresh_button(pid)

    def set_heading(self, text: str) -> None:
        """The small caption above the list (``STEPS`` for a run, the flow's name for a set-up flow)."""
        self.heading.setText(text)

    def set_return(self, text: Optional[str]) -> None:
        """Show (or, with None, hide) the button that leaves a set-up sub-flow and goes back to the run setup."""
        self.return_button.setVisible(bool(text))
        if text:
            self.return_button.setText(escape_amp(text))
            self.return_button.setToolTip("Leave this set-up and go back to where you were. Your run settings are kept.")
            self.return_button.setAccessibleName(text)

    def step_ids(self) -> List[int]:
        return list(self._order)

    def button(self, page_id: int) -> Optional[QPushButton]:
        return self._buttons.get(page_id)

    def set_current(self, page_id: Optional[int]) -> None:
        self._current = page_id
        for pid in self._buttons:
            self._refresh_button(pid)

    def set_state(self, page_id: int, state: str) -> None:
        """State of one step: ``ok``, ``warning``, ``error`` or ``unvisited``."""
        if state not in STATE_GLYPHS:
            raise ValueError("unknown step state %r" % state)
        self._states[page_id] = state
        if page_id in self._buttons:
            self._refresh_button(page_id)

    def state_of(self, page_id: int) -> str:
        return self._states.get(page_id, "unvisited")

    def glyph_of(self, page_id: int) -> str:
        return STATE_GLYPHS[self.state_of(page_id)]

    def reset_states(self) -> None:
        for pid in list(self._states):
            self._states[pid] = "unvisited"
        for pid in self._buttons:
            self._refresh_button(pid)

    def _refresh_button(self, page_id: int) -> None:
        button = self._buttons[page_id]
        state = self._states.get(page_id, "unvisited")
        title = self._titles.get(page_id, "")
        button.setText("%s  %s" % (STATE_GLYPHS[state], escape_amp(title)))
        button.setToolTip("%s: %s" % (title, STATE_WORDS[state]))
        button.setAccessibleName("%s, %s" % (title, STATE_WORDS[state]))
        set_property(button, "stepState", state)
        set_property(button, "current", page_id == self._current)

    # ------------------------------------------------------------------ log line

    def set_log_path(self, path: Optional[str]) -> None:
        self._log.setText("Session log: %s" % path if path else "No session log is being written.")
        self._log.setToolTip(path or "")

    def log_text(self) -> str:
        return self._log.text()
