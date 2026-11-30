"""Key decisions page (design 6.7): the ten choices that change the science or the cost of the run.

Each decision is a :class:`~.widgets.key_card.KeyDecisionCard` inside one accent-bordered block. Cards edit their options
in place or link to the page that sets them. "Keep all recommended" puts the key options back to their recommended values
after listing what will change. Which options belong to which card is decided in :mod:`fillet.wizard.keydecisions`.
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional

from qtpy.QtCore import QTimer, Qt
from qtpy.QtWidgets import QGroupBox, QHBoxLayout, QLabel, QPushButton, QVBoxLayout, QWidget

from fillet.wizard import keydecisions as kd
from fillet.wizard import sheetfacts

from .style import SPACE_M, SPACE_S
from .widgets.help_panel import topic_markdown
from .widgets.key_card import KeyDecisionCard
from .widgets.row_page import RowPageBase
from .workers import TaskRunner

FIRST_SLICE = 3         # cards built before the page is shown
NEXT_SLICE = 2          # cards built per idle step afterwards

DEFAULT_INTRO = ("These choices change the science or the cost of the run. For the damage, filtering and community-profile "
                 "choices the recommended answer is the validated configuration, tested on simulated data. "
                 "The other recommendations are Fillet's defaults and were not part of that validation.")


def intro_text() -> str:
    """The header text: the first two paragraphs of the page's help file (plain text)."""
    text = topic_markdown("key_decisions") or ""
    paragraphs = [" ".join(p.split()) for p in text.split("\n\n") if p.strip() and not p.lstrip().startswith("#")]
    return "\n\n".join(paragraphs[:2]) if paragraphs else DEFAULT_INTRO


class KeyDecisionsPage(RowPageBase):
    PAGE_KEY = "key-decisions"
    TITLE = "Key decisions"
    SUBTITLE = "The few choices that change results the most."
    STAGE = 4
    WORKFLOWS = ("batch", "metagenome", "classify")

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._cards: List[KeyDecisionCard] = []
        self._workflow: Optional[str] = None
        self._facts: Optional[Dict[str, int]] = None
        self._tasks = TaskRunner(self)
        self._pending: List[Any] = []
        self._generation = 0

        self.block = QGroupBox("Key decisions")
        self.block.setObjectName("keyBlock")
        block = QVBoxLayout(self.block)
        block.setSpacing(SPACE_S)
        self.intro = QLabel(intro_text())
        self.intro.setWordWrap(True)
        self.intro.setTextFormat(Qt.TextFormat.PlainText)
        self.intro.setAccessibleName("About the key decisions")
        block.addWidget(self.intro)

        bar = QHBoxLayout()
        bar.setSpacing(SPACE_M)
        self.keep_button = QPushButton("Keep all recommended")
        self.keep_button.setAutoDefault(False)
        self.keep_button.setToolTip("Put the key settings on this page back to their recommended values")
        self.keep_button.clicked.connect(lambda _checked=False: self.keep_all_recommended())
        self.keep_note = QLabel("")
        self.keep_note.setProperty("role", "dim")
        self.keep_note.setTextFormat(Qt.TextFormat.PlainText)
        self.keep_note.setWordWrap(True)
        bar.addWidget(self.keep_button)
        bar.addWidget(self.keep_note, 1)
        block.addLayout(bar)

        self.cards_layout = QVBoxLayout()
        self.cards_layout.setSpacing(0)
        block.addLayout(self.cards_layout)
        self.loading = QLabel("Loading the key decisions ...")
        self.loading.setProperty("role", "dim")
        self.loading.setAccessibleName("Loading")
        self.loading.setVisible(False)
        block.addWidget(self.loading)
        self.content_layout().addWidget(self.block)
        self.add_stretch()

    # ------------------------------------------------------------------ cards

    def cards(self) -> List[KeyDecisionCard]:
        self.finish_building()
        return list(self._cards)

    def card(self, decision_id: str) -> Optional[KeyDecisionCard]:
        self.finish_building()
        for card in self._cards:
            if card.decision.id == decision_id:
                return card
        return None

    def is_building(self) -> bool:
        """True while some cards are still waiting to be built (the page shows "Loading ...")."""
        return bool(self._pending)

    def focus_field(self, field_id: str) -> bool:
        self.finish_building()
        return super().focus_field(field_id)

    def _rebuild(self, state: Any) -> None:
        """Replace the cards: the first few at once, the rest in small slices so the page appears straight away."""
        self._generation += 1
        for card in self._cards:
            self.cards_layout.removeWidget(card)
            card.setParent(None)
            card.deleteLater()
        self._cards = []
        self._fields.clear()
        self._row_map.clear()
        self._workflow = state.workflow
        self._pending = list(kd.DECISIONS)
        self.loading.setVisible(True)
        self._build_slice(FIRST_SLICE)
        if self._pending:
            QTimer.singleShot(0, lambda gen=self._generation: self._build_next(gen))

    def _build_next(self, generation: int) -> None:
        if generation != self._generation or not self._pending:
            return
        try:
            self._build_slice(NEXT_SLICE)
        except RuntimeError:                    # the page was destroyed while a slice was waiting
            self._pending = []
            return
        if self._pending:
            QTimer.singleShot(0, lambda: self._build_next(generation))

    def finish_building(self) -> None:
        """Build every card that is still pending (used before anything needs all of them)."""
        if self._pending:
            self._build_slice(len(self._pending))

    def _build_slice(self, count: int) -> None:
        state = self._state
        for _ in range(min(count, len(self._pending))):
            decision = self._pending.pop(0)
            card = KeyDecisionCard(decision, state)
            card.state_changed.connect(self._on_card_changed)
            card.help_requested.connect(self.show_option_help)
            card.jump_requested.connect(self.jump_to_page)
            if self._report is not None:
                card.set_report(self._report)
            if self._facts is not None:
                card.set_facts(self._facts)
            for row in card.rows():
                self._row_map[row.option_id] = row
                self.register_field(row.option_id, row.editor())
            self._cards.append(card)
            self.cards_layout.addWidget(card)
        if not self._pending:
            self.loading.setVisible(False)
            self.polish_content()
            self._update_keep_button()

    # ------------------------------------------------------------------ page contract

    def set_state(self, state: Any) -> None:
        self._state = state
        if self._workflow != state.workflow or not self._cards:
            self._rebuild(state)
        else:
            for card in self._cards:
                card.set_state(state)
        self._update_keep_button()
        self._request_facts()

    def get_state(self, state: Any) -> None:
        """Values are written as they are edited."""
        self._state = state

    def report_received(self, report: Any) -> None:
        for card in self._cards:
            card.set_report(report)

    # ------------------------------------------------------------------ editing

    def _on_card_changed(self, option_id: str) -> None:
        defaults = self._state.defaults()
        for card in self._cards:
            card.refresh(defaults)
        self._update_keep_button()
        self.emit_changed()

    def _update_keep_button(self) -> None:
        plan = kd.recommended_plan(self._state) if self._state is not None else []
        self.keep_button.setEnabled(bool(plan))
        self.keep_note.setText("%d key setting%s changed from the recommended value." % (len(plan), "" if len(plan) == 1 else "s")
                               if plan else "Every key setting is on its recommended value.")

    def keep_all_recommended(self) -> bool:
        """Reset the key options to their recommended values after listing what will change. True when something was reset."""
        state = self._state
        if state is None:
            return False
        plan = kd.recommended_plan(state)
        if not plan:
            self.inform("Keep all recommended", "Every key setting is already on its recommended value.")
            return False
        if not self.confirm("Keep all recommended",
                            "These key settings will go back to their recommended values:\n\n%s" % kd.plan_text(plan)):
            return False
        kd.apply_plan(state, plan)
        defaults = state.defaults()
        for card in self._cards:
            card.refresh(defaults)
        self._update_keep_button()
        self.emit_changed()
        return True

    # ------------------------------------------------------------------ sheet facts (worker)

    def _request_facts(self) -> None:
        state = self._state
        wizard = self.wizard()
        edited = sheetfacts.snapshot(getattr(wizard, "sheet", None)) if wizard is not None else None
        path = state.options.get("metadata") if state.workflow == "batch" else None
        if edited is None and not path:
            self._on_facts(None, None)
            return
        self._tasks.submit("facts", lambda: sheetfacts.facts_for(sheetfacts.table_for(path, edited)), self._on_facts)

    def _on_facts(self, facts: Any, error: Optional[str]) -> None:
        self._facts = facts if error is None else None
        for card in self._cards:
            card.set_facts(self._facts)
