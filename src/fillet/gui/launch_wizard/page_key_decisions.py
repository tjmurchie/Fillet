"""Key decisions page: a few choices that change the science or the cost of the run, shown slim.

The page has a header (one line of intro, a legend, "Reset all to recommended"), the primary cards (each one question with
its setting visible and ``?`` next to the label), a checklist of the decisions that are set on other pages (with their
current state and a link) and a collapsed group "More key decisions" that opens by itself when something inside it is
changed or has an error. Which option belongs to which card is decided in :mod:`fillet.wizard.keydecisions`.
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional

from qtpy.QtCore import QTimer, Qt
from qtpy.QtWidgets import QFrame, QHBoxLayout, QLabel, QPushButton, QToolButton, QVBoxLayout, QWidget

from fillet.wizard import keydecisions as kd
from fillet.wizard import sheetfacts

from .style import SPACE_M, SPACE_S, SPACE_XS, set_property
from .widgets.help_panel import topic_markdown
from .widgets.key_card import KeyDecisionCard
from .widgets.row_page import RowPageBase
from .workers import TaskRunner

FIRST_SLICE = 3         # cards built before the page is shown
NEXT_SLICE = 2          # cards built per idle step afterwards

DEFAULT_INTRO = "Three choices are worth a conscious decision for this run (two for a single sample). Everything else is on a safe, tested default."
LEGEND = "default = recommended      ● changed by you      ! needs attention"
ARROW_CLOSED = "▸"
ARROW_OPEN = "▾"
STATUS_GLYPH = {"ok": "✓", "attention": "!"}


def intro_text() -> str:
    """The header text: the first paragraph of the page's help file (plain text)."""
    text = topic_markdown("key_decisions") or ""
    paragraphs = [" ".join(p.split()) for p in text.split("\n\n") if p.strip() and not p.lstrip().startswith("#")]
    return paragraphs[0] if paragraphs else DEFAULT_INTRO


def page_decisions() -> List[kd.Decision]:
    """The decisions that get a card on the page: primary ones first, then the collapsed group."""
    return kd.by_tier("primary") + kd.by_tier("more")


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
        self._more_open = False
        self._more_forced = False

        lay = self.content_layout()
        head = QHBoxLayout()
        head.setSpacing(SPACE_M)
        top = QVBoxLayout()
        top.setSpacing(SPACE_XS)
        self.intro = QLabel(intro_text())
        self.intro.setWordWrap(True)
        self.intro.setTextFormat(Qt.TextFormat.PlainText)
        self.intro.setAccessibleName("About the key decisions")
        self.legend = QLabel(LEGEND)
        self.legend.setProperty("role", "dim")
        self.legend.setTextFormat(Qt.TextFormat.PlainText)
        self.keep_note = QLabel("")
        self.keep_note.setProperty("role", "dim")
        self.keep_note.setTextFormat(Qt.TextFormat.PlainText)
        self.keep_note.setWordWrap(True)
        top.addWidget(self.intro)
        top.addWidget(self.legend)
        top.addWidget(self.keep_note)
        head.addLayout(top, 1)
        self.keep_button = QPushButton("Reset all to recommended")
        self.keep_button.setAutoDefault(False)
        self.keep_button.setToolTip("Put the key settings on this page, and the fine-tuning options related to them on "
                                    "Advanced, back to their recommended values")
        self.keep_button.clicked.connect(lambda _checked=False: self.keep_all_recommended())
        head.addWidget(self.keep_button, 0, Qt.AlignmentFlag.AlignTop)
        lay.addLayout(head)

        self.cards_layout = QVBoxLayout()
        self.cards_layout.setSpacing(SPACE_S)
        lay.addLayout(self.cards_layout)
        self.loading = QLabel("Loading the key decisions ...")
        self.loading.setProperty("role", "dim")
        self.loading.setAccessibleName("Loading")
        self.loading.setVisible(False)
        lay.addWidget(self.loading)

        # Decided on other pages: one line per decision with its live state and a link.
        self.checklist = QFrame()
        self.checklist.setObjectName("keyCard")
        cl = QVBoxLayout(self.checklist)
        cl.setContentsMargins(SPACE_M, SPACE_S, SPACE_M, SPACE_S)
        cl.setSpacing(SPACE_XS)
        title = QLabel("Decided on other pages")
        title.setProperty("role", "cardTitle")
        cl.addWidget(title)
        self._check_layout = QVBoxLayout()
        self._check_layout.setSpacing(SPACE_XS)
        cl.addLayout(self._check_layout)
        self._check_rows: Dict[str, Dict[str, Any]] = {}
        lay.addWidget(self.checklist)

        # More key decisions (collapsed).
        self.more_header = QToolButton()
        self.more_header.setObjectName("sectionHeader")
        self.more_header.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        self.more_header.setMinimumWidth(60)
        self.more_header.setCursor(Qt.CursorShape.PointingHandCursor)
        self.more_header.clicked.connect(lambda _checked=False: self.set_more_open(not self._more_open))
        lay.addWidget(self.more_header, 0, Qt.AlignmentFlag.AlignLeft)
        self.more_body = QWidget()
        self.more_layout = QVBoxLayout(self.more_body)
        self.more_layout.setContentsMargins(SPACE_M, 0, 0, 0)
        self.more_layout.setSpacing(SPACE_S)
        self.more_body.setVisible(False)
        lay.addWidget(self.more_body)
        self._sync_more()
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
        for card in self._cards:                    # a row inside the closed group must be visible before it gets focus
            if card.decision.tier == "more" and card.row_for(field_id) is not None:
                self.set_more_open(True)
        return super().focus_field(field_id)

    def _rebuild(self, state: Any) -> None:
        """Replace the cards: the first few at once, the rest in small slices so the page appears straight away."""
        self._generation += 1
        for card in self._cards:
            card.setParent(None)
            card.deleteLater()
        self._cards = []
        self._fields.clear()
        self._row_map.clear()
        self._workflow = state.workflow
        self._pending = list(page_decisions())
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
            for row in card.rows():
                self._row_map[row.option_id] = row
                self.register_field(row.option_id, row.editor())
            self._cards.append(card)
            (self.more_layout if decision.tier == "more" else self.cards_layout).addWidget(card)
            self.mark_polish_dirty()
        if not self._pending:
            self.loading.setVisible(False)
            self.polish_content()
            self._update_keep_button()
            self._sync_more()

    # ------------------------------------------------------------------ checklist

    def checklist_ids(self) -> List[str]:
        return [d.id for d in kd.by_tier("elsewhere")]

    def checklist_row(self, decision_id: str) -> Optional[Dict[str, Any]]:
        """The widgets of one checklist line: ``status``, ``title``, ``current``, ``link`` (None for an unknown id)."""
        return self._check_rows.get(decision_id)

    def _update_checklist(self) -> None:
        state = self._state
        if state is None:
            return
        lines = kd.checklist(state, self._facts)
        ids = self.checklist_ids()
        for did, (status, title, current, page) in zip(ids, lines):
            widgets = self._check_rows.get(did)
            if widgets is None:
                row = QWidget()
                rl = QHBoxLayout(row)
                rl.setContentsMargins(0, 0, 0, 0)
                rl.setSpacing(SPACE_M)
                glyph = QLabel("")
                glyph.setFixedWidth(14)
                glyph.setAccessibleName("Status")
                name = QLabel("")
                name.setMinimumWidth(190)
                name.setProperty("role", "rowLabel")
                now = QLabel("")
                now.setProperty("role", "dim")
                now.setWordWrap(True)
                now.setTextFormat(Qt.TextFormat.PlainText)
                link = QPushButton("")
                link.setProperty("linkButton", True)
                link.setFlat(True)
                link.setAutoDefault(False)
                link.setCursor(Qt.CursorShape.PointingHandCursor)
                link.clicked.connect(lambda _checked=False, d=did: self._go(d))
                for w, stretch in ((glyph, 0), (name, 0), (now, 1), (link, 0)):
                    rl.addWidget(w, stretch)
                self._check_layout.addWidget(row)
                widgets = {"row": row, "status": glyph, "title": name, "current": now, "link": link, "page": page}
                self._check_rows[did] = widgets
            widgets["page"] = page
            widgets["status"].setText(STATUS_GLYPH.get(status, ""))
            set_property(widgets["status"], "role", "warn" if status == "attention" else "ok")
            widgets["title"].setText(title)
            widgets["current"].setText(current)
            widgets["link"].setText("Go to %s ->" % kd.PAGE_TITLES.get(page, page))
            widgets["link"].setAccessibleName("Go to the %s page" % kd.PAGE_TITLES.get(page, page))

    def _go(self, decision_id: str) -> None:
        widgets = self._check_rows.get(decision_id)
        if widgets is not None:
            self.jump_to_page(widgets["page"])

    # ------------------------------------------------------------------ the collapsed group

    def more_cards(self) -> List[KeyDecisionCard]:
        return [c for c in self.cards() if c.decision.tier == "more"]

    def more_open(self) -> bool:
        return self._more_open or self._more_forced

    def set_more_open(self, opened: bool) -> None:
        self._more_open = bool(opened)
        self._sync_more()

    def _sync_more(self) -> None:
        cards = [c for c in self._cards if c.decision.tier == "more"]
        changed = sum(1 for c in cards if c.is_changed())
        problem = any(c.has_problem() for c in cards)
        self._more_forced = bool(changed or problem)       # changed or wrong values are never hidden
        showing = self._more_open or self._more_forced
        self.more_body.setVisible(showing)
        note = "  (%d changed)" % changed if changed else ""
        self.more_header.setText("%s More key decisions (advanced): screening strictness and authenticity gates%s" % (
            ARROW_OPEN if showing else ARROW_CLOSED, note))
        self.more_header.setAccessibleName("More key decisions, %s" % ("open" if showing else "closed"))
        self.more_header.setToolTip("These stay on validated defaults unless you have a reason to change them")

    # ------------------------------------------------------------------ page contract

    def set_state(self, state: Any) -> None:
        self._state = state
        if self._workflow != state.workflow or not self._cards:
            self._rebuild(state)
        else:
            for card in self._cards:
                card.set_state(state)
        self._update_keep_button()
        self._update_checklist()
        self._sync_more()
        self._request_facts()

    def get_state(self, state: Any) -> None:
        """Values are written as they are edited."""
        self._state = state

    def report_received(self, report: Any) -> None:
        for card in self._cards:
            card.set_report(report)
        self._sync_more()

    # ------------------------------------------------------------------ editing

    def _on_card_changed(self, option_id: str) -> None:
        defaults = self._state.defaults()
        for card in self._cards:
            card.refresh(defaults)
        self._update_keep_button()
        self._update_checklist()
        self._sync_more()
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
            self.inform("Reset all to recommended", "Every key setting is already on its recommended value.")
            return False
        if not self.confirm("Reset all to recommended",
                            "These key settings will go back to their recommended values:\n\n%s" % kd.plan_text(plan)):
            return False
        kd.apply_plan(state, plan)
        defaults = state.defaults()
        for card in self._cards:
            card.refresh(defaults)
        self._update_keep_button()
        self._sync_more()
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
        self._update_checklist()
