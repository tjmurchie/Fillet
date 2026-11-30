"""``KeyDecisionCard``: one of the ten key decisions.

A card shows the question, the recommended answer, the current answer, an italic "Why it matters" line, either editors
for its options (setting rows) or a link to the page that sets them, and a collapsible block "What changes if I pick
something else" with the measured effect and the risk. Which options belong to a card is decided in
:mod:`fillet.wizard.keydecisions`; the card only draws it.
"""
from __future__ import annotations

from html import escape
from typing import Any, Callable, Dict, List, Mapping, Optional

from qtpy.QtCore import Qt, Signal
from qtpy.QtWidgets import QFrame, QHBoxLayout, QLabel, QPushButton, QToolButton, QVBoxLayout, QWidget

from fillet.wizard import keydecisions as kd
from fillet.wizard import optionrows as rows

from ..style import SPACE_M, SPACE_S, SPACE_XS, make_pill
from .setting_row import SettingRow

ARROW_CLOSED = "▸"
ARROW_OPEN = "▾"


class KeyDecisionCard(QFrame):
    """See the module docstring. Signals: ``state_changed(option_id)``, ``help_requested(record)``, ``jump_requested(page_key)``."""

    state_changed = Signal(str)
    help_requested = Signal(object)
    jump_requested = Signal(str)

    def __init__(self, decision: kd.Decision, state: Any, *, host_fn: Optional[Callable[[], Any]] = None,
                 parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.decision = decision
        self._state = state
        self._facts: Optional[Dict[str, int]] = None
        self._rows: List[SettingRow] = []
        self.setObjectName("keyCard")
        self.setProperty("decision", decision.id)
        cat = state.catalogue
        self.lead = kd.lead_record(cat, decision.id)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, SPACE_S, 0, SPACE_S)
        lay.setSpacing(SPACE_XS)

        head = QHBoxLayout()
        head.setContentsMargins(0, 0, 0, 0)
        head.setSpacing(SPACE_S)
        self.dot = QLabel("")
        self.dot.setFixedWidth(14)
        self.dot.setProperty("role", "changed")
        self.id_label = QLabel(decision.id)
        self.id_label.setProperty("role", "dim")
        self.question = QLabel(kd.question_of(cat, decision.id))
        self.question.setProperty("role", "cardTitle")
        self.question.setWordWrap(True)
        self.question.setTextFormat(Qt.TextFormat.PlainText)
        self.question.setAccessibleName("Question")
        head.addWidget(self.dot)
        head.addWidget(self.id_label)
        head.addWidget(self.question, 1)
        lay.addLayout(head)

        answers = QHBoxLayout()
        answers.setContentsMargins(14 + SPACE_S, 0, 0, 0)
        answers.setSpacing(SPACE_M)
        lead_status = getattr(self.lead, "status", "") if self.lead is not None else ""
        if lead_status == "provisional":
            # Fillet's default is the recommended answer, but no validation run has calibrated it: say both in one pill.
            self.recommended_pill = make_pill("provisional", text="Recommended default (provisional)")
            self.recommended_pill.setToolTip("The recommended answer is Fillet's default. It is provisional: a validation "
                                             "run has not calibrated it yet, so it is the best current choice, not a "
                                             "measured optimum.")
        else:
            self.recommended_pill = make_pill("validated-default", text="Recommended")
            self.recommended_pill.setToolTip("The recommended answer (Fillet's default)")
        self.recommended_label = QLabel("")
        self.recommended_label.setTextFormat(Qt.TextFormat.PlainText)
        self.recommended_label.setWordWrap(True)
        self.recommended_label.setAccessibleName("Recommended answer")
        self.current_label = QLabel("")
        self.current_label.setProperty("role", "dim")
        self.current_label.setTextFormat(Qt.TextFormat.PlainText)
        self.current_label.setWordWrap(True)
        self.current_label.setAccessibleName("Current answer")
        answers.addWidget(self.recommended_pill, 0, Qt.AlignmentFlag.AlignTop)
        answers.addWidget(self.recommended_label, 1)
        answers.addWidget(self.current_label, 1)
        lay.addLayout(answers)

        why = rows.first_sentence(self.lead.why_default or "") if self.lead is not None else ""
        self.why_label = QLabel("Why it matters: %s" % why if why else "")
        self.why_label.setProperty("role", "why")
        self.why_label.setWordWrap(True)
        self.why_label.setTextFormat(Qt.TextFormat.PlainText)
        self.why_label.setContentsMargins(14 + SPACE_S, 0, 0, 0)
        self.why_label.setVisible(bool(why))
        lay.addWidget(self.why_label)

        self.editors = QVBoxLayout()
        self.editors.setContentsMargins(14 + SPACE_S, 0, 0, 0)
        self.editors.setSpacing(0)
        defaults = state.defaults()
        for rec in kd.editable_records(cat, decision, state.workflow):
            row = SettingRow(rec, state, defaults=defaults, host_fn=host_fn)
            row.state_changed.connect(self._on_row_changed)
            row.help_requested.connect(self.help_requested)
            self._rows.append(row)
            self.editors.addWidget(row)
        lay.addLayout(self.editors)

        self.link_line = QHBoxLayout()
        self.link_line.setContentsMargins(14 + SPACE_S, 0, 0, 0)
        self.link_line.setSpacing(SPACE_M)
        self.link_button = QPushButton("")
        self.link_button.setFlat(True)
        self.link_button.setAutoDefault(False)
        self.link_button.setCursor(Qt.CursorShape.PointingHandCursor)
        self.link_button.setMinimumWidth(60)        # a long link text is cut instead of widening the page
        self.link_summary = QLabel("")
        self.link_summary.setProperty("role", "dim")
        self.link_summary.setWordWrap(True)
        self.link_summary.setTextFormat(Qt.TextFormat.PlainText)
        self.link_summary.setAccessibleName("Current value on the other page")
        if decision.link_page:
            title = kd.PAGE_TITLES.get(decision.link_page, decision.link_page)
            self.link_button.setText("%s ->" % (decision.link_text or "Set on %s" % title))
            self.link_button.setAccessibleName("Go to the %s page" % title)
            page = decision.link_page
            self.link_button.clicked.connect(lambda _checked=False: self.jump_requested.emit(page))
            self.link_line.addWidget(self.link_button)
            self.link_line.addWidget(self.link_summary, 1)
        else:
            self.link_button.setVisible(False)
        lay.addLayout(self.link_line)

        self.details_button = QToolButton()
        self.details_button.setObjectName("sectionHeader")
        self.details_button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        self.details_button.setMinimumWidth(60)
        self.details_button.clicked.connect(lambda _checked=False: self.toggle_details())
        self.details_body = QLabel("")
        self.details_body.setWordWrap(True)
        self.details_body.setTextFormat(Qt.TextFormat.RichText)
        self.details_body.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.details_body.setContentsMargins(14 + SPACE_M, 0, 0, SPACE_S)
        self.details_body.setVisible(False)
        self.details_body.setAccessibleName("What changes if you pick something else")
        details = kd.card_details(self.lead)
        self.details_body.setText("<br><br>".join("<b>%s.</b> %s" % (escape(h), escape(t)) for h, t in details))
        self._has_details = bool(details)
        self.details_button.setVisible(self._has_details)
        lay.addWidget(self.details_button, 0, Qt.AlignmentFlag.AlignLeft)
        lay.addWidget(self.details_body)
        self._details_open = False
        self._sync_details()
        self.refresh()

    # ------------------------------------------------------------------ details block

    def toggle_details(self) -> None:
        self.set_details_open(not self._details_open)

    def set_details_open(self, opened: bool) -> None:
        self._details_open = bool(opened) and self._has_details
        self._sync_details()

    def details_open(self) -> bool:
        return self._details_open

    def _sync_details(self) -> None:
        self.details_button.setText("%s What changes if I pick something else" % (ARROW_OPEN if self._details_open else ARROW_CLOSED))
        self.details_body.setVisible(self._details_open)

    # ------------------------------------------------------------------ state

    def rows(self) -> List[SettingRow]:
        return list(self._rows)

    def row_for(self, option_id: str) -> Optional[SettingRow]:
        for row in self._rows:
            if row.option_id == option_id:
                return row
        return None

    def set_state(self, state: Any) -> None:
        self._state = state
        for row in self._rows:
            row.set_state(state)
        self.refresh()

    def set_facts(self, facts: Optional[Dict[str, int]]) -> None:
        """Counts from the sheet for the cards that are set on the Samples page."""
        self._facts = facts
        self._update_link()

    def refresh(self, defaults: Optional[Mapping[str, Any]] = None) -> None:
        """Redraw the answers and every row from the state."""
        defaults = defaults if defaults is not None else self._state.defaults()
        for row in self._rows:
            row.refresh(defaults)
        self._update_answers()
        self._update_link()

    def _update_answers(self) -> None:
        state, decision = self._state, self.decision
        self.recommended_label.setText(kd.recommended_answer(state, decision))
        if decision.editable:
            current = kd.current_answer(state, decision)
            self.current_label.setText("Current: %s" % current)
            changed = kd.decision_changed(state, decision)
        else:
            self.current_label.setText("")
            changed = False
        self.dot.setText("●" if changed else "")
        self.dot.setToolTip("Changed from the recommended answer" if changed else "")

    def _update_link(self) -> None:
        if self.decision.link_page:
            self.link_summary.setText(kd.link_summary(self.decision.id, self._state, self._facts))

    def _on_row_changed(self, option_id: str) -> None:
        defaults = self._state.defaults()
        for row in self._rows:
            if row.option_id != option_id:
                row.refresh(defaults)
        self._update_answers()
        self.state_changed.emit(option_id)

    def set_report(self, report: Any) -> None:
        """Show the validation issues of the report on the matching rows."""
        for row in self._rows:
            row.set_issues(report.for_field(row.option_id) if report is not None else [])
