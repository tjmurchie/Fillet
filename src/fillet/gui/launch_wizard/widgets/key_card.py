"""``KeyDecisionCard``: one key decision, drawn slim.

A card shows the question as its title, one short badge (``Recommended: X`` or ``Changed (recommended: X)``), one line
of "why it matters", the editors of its options (setting rows in one grid: label with ``?`` right after it, control, all
visible) and a collapsible block "More detail" with the measured effect and the risk. A card that has options which moved
to Advanced says how many and how many of them were changed. Which options belong to a card is decided in
:mod:`fillet.wizard.keydecisions`; the card only draws it.
"""
from __future__ import annotations

from html import escape
from typing import Any, Callable, Dict, List, Mapping, Optional

from qtpy.QtCore import Qt, Signal
from qtpy.QtWidgets import QFrame, QHBoxLayout, QLabel, QPushButton, QToolButton, QVBoxLayout, QWidget

from fillet.wizard import keydecisions as kd
from fillet.wizard import optionrows as rows

from ..style import SPACE_M, SPACE_S, SPACE_XS, set_property
from .setting_grid import SettingGrid
from .setting_row import SettingRow

ARROW_CLOSED = "▸"
ARROW_OPEN = "▾"


class KeyDecisionCard(QFrame):
    """See the module docstring. Signals: ``state_changed(option_id)``, ``help_requested(record)``,
    ``jump_requested(page_key)`` (the "fine-tuning is on Advanced" link and the optional page link)."""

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
        lay.setContentsMargins(SPACE_M, SPACE_S, SPACE_M, SPACE_S)
        lay.setSpacing(SPACE_XS)

        head = QHBoxLayout()
        head.setContentsMargins(0, 0, 0, 0)
        head.setSpacing(SPACE_S)
        self.dot = QLabel("")
        self.dot.setFixedWidth(14)
        self.dot.setProperty("role", "changed")
        self.question = QLabel(kd.question_of(cat, decision.id))
        self.question.setProperty("role", "cardTitle")
        self.question.setWordWrap(True)
        self.question.setTextFormat(Qt.TextFormat.PlainText)
        self.question.setAccessibleName("Question")
        self.recommended_pill = QLabel("")           # the one badge of the card (the name is kept for older callers)
        self.recommended_pill.setProperty("badge", "card")
        self.recommended_pill.setProperty("noWrap", True)       # the badge stays on one line
        self.recommended_pill.setTextFormat(Qt.TextFormat.PlainText)
        self.recommended_pill.setAccessibleName("Recommended answer")
        head.addWidget(self.dot)
        head.addWidget(self.question, 1)
        head.addWidget(self.recommended_pill, 0, Qt.AlignmentFlag.AlignTop)
        lay.addLayout(head)
        self._provisional = (getattr(self.lead, "status", "") if self.lead is not None else "") == "provisional"

        why = rows.first_sentence(self.lead.why_default or "") if self.lead is not None else ""
        self.why_label = QLabel(why)
        self.why_label.setProperty("role", "dim")
        self.why_label.setWordWrap(True)
        self.why_label.setTextFormat(Qt.TextFormat.PlainText)
        self.why_label.setContentsMargins(14 + SPACE_S, 0, 0, 0)
        self.why_label.setVisible(bool(why))
        lay.addWidget(self.why_label)

        self.editors = SettingGrid()                # the rows share fixed columns; the grid paints the zebra
        defaults = state.defaults()
        for rec in kd.editable_records(cat, decision, state.workflow):
            row = SettingRow(rec, state, defaults=defaults, host_fn=host_fn, show_status=False)
            row.state_changed.connect(self._on_row_changed)
            row.help_requested.connect(self.help_requested)
            self._rows.append(row)
            self.editors.add_row(row)
        lay.addWidget(self.editors)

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
        if decision.link_page and not decision.editable:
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

        # "Related fine-tuning (N settings, M changed) is on Advanced ->": the options that moved off this card.
        self.related_button = QPushButton("")
        self.related_button.setProperty("linkButton", True)
        self.related_button.setFlat(True)
        self.related_button.setAutoDefault(False)
        self.related_button.setCursor(Qt.CursorShape.PointingHandCursor)
        self.related_button.setMinimumWidth(60)
        self.related_button.setAccessibleName("Open the related fine-tuning on Advanced")
        self.related_button.setToolTip("Go to the Advanced page, where the related fine-tuning options are listed")
        self.related_button.clicked.connect(lambda _checked=False: self.jump_requested.emit("advanced"))
        self.related_button.setVisible(False)
        lay.addWidget(self.related_button, 0, Qt.AlignmentFlag.AlignLeft)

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
        self.details_body.setAccessibleName("More detail")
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
        self.details_button.setText("%s More detail: when to change it, risk, measured effect" %
                                    (ARROW_OPEN if self._details_open else ARROW_CLOSED))
        self.details_body.setVisible(self._details_open)

    # ------------------------------------------------------------------ state

    def rows(self) -> List[SettingRow]:
        return list(self._rows)

    def row_for(self, option_id: str) -> Optional[SettingRow]:
        for row in self._rows:
            if row.option_id == option_id:
                return row
        return None

    def is_changed(self) -> bool:
        return kd.decision_changed(self._state, self.decision)

    def has_problem(self) -> bool:
        """True when a row shows a validation message (the "more" group opens itself for this)."""
        return any(row.issues() or row.local_error() for row in self._rows)

    def set_state(self, state: Any) -> None:
        self._state = state
        for row in self._rows:
            row.set_state(state)
        self.refresh()

    def set_facts(self, facts: Optional[Dict[str, int]]) -> None:
        """Counts from the sheet (kept for callers; the checklist shows them now)."""
        self._facts = facts
        self._update_link()

    def refresh(self, defaults: Optional[Mapping[str, Any]] = None) -> None:
        """Redraw the badge and every row from the state."""
        defaults = defaults if defaults is not None else self._state.defaults()
        for row in self._rows:
            row.refresh(defaults)
        self._update_answers()
        self._update_link()

    def _update_answers(self) -> None:
        state, decision = self._state, self.decision
        full = kd.recommended_answer(state, decision)
        recommended = full.split(" (")[0] if len(full) > 30 and " (" in full else full     # a long note keeps its first words
        changed = kd.decision_changed(state, decision) if decision.editable else False
        if changed:
            text = "Changed (recommended: %s)" % recommended if recommended else "Changed"
            tip = "Changed from the recommended answer (%s). Current: %s" % (full, kd.current_answer(state, decision))
        elif self._provisional:
            text = "Recommended (provisional): %s" % recommended if recommended else "Recommended (provisional)"
            tip = ("The recommended answer is Fillet's default. It is provisional: a validation run has not calibrated "
                   "it yet, so it is the best current choice, not a measured optimum.")
        else:
            text = "Recommended: %s" % recommended if recommended else "Recommended"
            tip = "The recommended answer (Fillet's default)"
        self.recommended_pill.setText(text)
        self.recommended_pill.setToolTip(tip)
        set_property(self.recommended_pill, "changed", "true" if changed else "false")
        self.dot.setText("●" if changed else "")
        self.dot.setToolTip("Changed from the recommended answer" if changed else "")

    def _update_link(self) -> None:
        if self.decision.link_page and not self.decision.editable:
            self.link_summary.setText(kd.link_summary(self.decision.id, self._state, self._facts))
        count, changed = kd.related_summary(self._state, self.decision)
        if count:
            self.related_button.setText("Related fine-tuning (%d setting%s%s) is on Advanced ->" % (
                count, "" if count == 1 else "s", ", %d changed" % changed if changed else ""))
        self.related_button.setVisible(bool(count))

    def _on_row_changed(self, option_id: str) -> None:
        defaults = self._state.defaults()
        for row in self._rows:
            if row.option_id != option_id:
                row.refresh(defaults)
        self._update_answers()
        self._update_link()
        self.state_changed.emit(option_id)

    def set_report(self, report: Any) -> None:
        """Show the validation issues of the report on the matching rows."""
        for row in self._rows:
            row.set_issues(report.for_field(row.option_id) if report is not None else [])
