"""Advanced page (design 6.8): every other setting, grouped by pipeline stage.

A toolbar (filter text, level, "changed only", preset and Reset all) sits above collapsible sections in pipeline
order. Rows are created the first time a section opens, and a filter only touches rows whose visibility changes, so
the page stays fast with several hundred settings. A changed value is always shown, whatever the level or the filter
text would say, so a hidden change cannot go unnoticed. Settings that have no effect in this version are listed at the
bottom as disabled rows with the reason. The row model, filter rules, presets and counts are in
:mod:`fillet.wizard.optionrows`.
"""
from __future__ import annotations

from typing import Any, Dict, Optional

from qtpy.QtCore import Qt, QTimer
from qtpy.QtWidgets import (QCheckBox, QComboBox, QHBoxLayout, QLabel, QLineEdit, QPushButton, QVBoxLayout, QWidget)

from fillet.wizard import optionrows as rows

from .style import SPACE_S
from .widgets.row_page import RowPageBase
from .widgets.section import CollapsibleSection
from .widgets.setting_row import SettingRow

FILTER_DELAY_MS = 250
NOT_WIRED_ID = "not-wired"
INTRO = ("We recommend the validated defaults. Hover a setting name, or press ? , to see what it does, why its default is "
         "what it is, and when to change it. A dot marks a value you changed.")


class AdvancedPage(RowPageBase):
    PAGE_KEY = "advanced"
    TITLE = "Advanced"
    SUBTITLE = "Every other setting, with its default and what it does."
    STAGE = None
    WORKFLOWS = ("batch", "metagenome", "classify")

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._workflow: Optional[str] = None
        self._sections: Dict[str, CollapsibleSection] = {}
        self._not_wired: Optional[CollapsibleSection] = None
        self.rebuilds = 0
        lay = self.content_layout()

        self.intro = QLabel("<b>Advanced settings.</b> " + INTRO)
        self.intro.setWordWrap(True)
        self.intro.setTextFormat(Qt.TextFormat.RichText)
        lay.addWidget(self.intro)

        bar = QHBoxLayout()
        bar.setSpacing(SPACE_S)
        self.filter_edit = QLineEdit()
        self.filter_edit.setPlaceholderText("Filter by name or text")
        self.filter_edit.setClearButtonEnabled(True)
        self.filter_edit.setAccessibleName("Filter settings")
        self.filter_edit.setToolTip("Search the name, summary, command-line flag and key (Ctrl+F)")
        self.level_combo = QComboBox()
        for level in rows.SHOWN_LEVELS:
            self.level_combo.addItem("Level: %s" % rows.LEVEL_TITLES[level], level)
        self.level_combo.setAccessibleName("Level shown")
        self.level_combo.setToolTip("Common shows the most used settings; Advanced adds the rest; Expert adds internals")
        self.changed_only = QCheckBox("Changed only")
        self.preset_combo = QComboBox()
        self.preset_combo.setAccessibleName("Preset")
        self.apply_button = QPushButton("Apply")
        self.apply_button.setAutoDefault(False)
        self.apply_button.setToolTip("Apply the chosen preset after listing what it changes")
        self.reset_button = QPushButton("Reset all")
        self.reset_button.setAutoDefault(False)
        self.reset_button.setToolTip("Put every changed setting back to its default (paths and the Samples and Databases pages are kept)")
        for combo in (self.level_combo, self.preset_combo):
            combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
            combo.setMinimumContentsLength(14)
        for w, stretch in ((self.filter_edit, 1), (self.level_combo, 0), (self.changed_only, 0)):
            bar.addWidget(w, stretch)
        lay.addLayout(bar)
        bar2 = QHBoxLayout()
        bar2.setSpacing(SPACE_S)
        for w, stretch in ((self.preset_combo, 1), (self.apply_button, 0), (self.reset_button, 0)):
            bar2.addWidget(w, stretch)
        lay.addLayout(bar2)

        self.count_label = QLabel("")
        self.count_label.setAccessibleName("Changed settings count")
        self.count_label.setWordWrap(True)
        self.shown_label = QLabel("")
        self.shown_label.setWordWrap(True)
        self.shown_label.setProperty("role", "dim")
        self.shown_label.setAccessibleName("Settings shown")
        lay.addWidget(self.count_label)
        lay.addWidget(self.shown_label)

        self.sections_layout = QVBoxLayout()
        self.sections_layout.setSpacing(SPACE_S)
        lay.addLayout(self.sections_layout)
        self.add_stretch()

        self._filter_timer = QTimer(self)
        self._filter_timer.setSingleShot(True)
        self._filter_timer.setInterval(FILTER_DELAY_MS)
        self._filter_timer.timeout.connect(self.apply_filter)
        self.filter_edit.textChanged.connect(lambda _text: self._filter_timer.start())
        self.level_combo.currentIndexChanged.connect(lambda _index: self._on_level())
        self.changed_only.toggled.connect(lambda _checked: self.apply_filter())
        self.apply_button.clicked.connect(lambda _checked=False: self.apply_selected_preset())
        self.reset_button.clicked.connect(lambda _checked=False: self.reset_all())
        self.register_field("advanced-filter", self.filter_edit)
        self._fill_presets()

    # ================================================================== build

    def sections(self) -> Dict[str, CollapsibleSection]:
        return dict(self._sections)

    def shown_level(self) -> str:
        return str(self.level_combo.currentData() or "common")

    def set_level(self, level: str) -> None:
        idx = self.level_combo.findData(level)
        if idx >= 0:
            self.level_combo.setCurrentIndex(idx)

    def _clear_sections(self) -> None:
        for section in list(self._sections.values()) + ([self._not_wired] if self._not_wired else []):
            self.sections_layout.removeWidget(section)
            section.setParent(None)
            section.deleteLater()
        self._sections = {}
        self._not_wired = None
        self._row_map.clear()
        self._fields = {k: v for k, v in self._fields.items() if k == "advanced-filter"}

    def _rebuild(self, state: Any) -> None:
        """Create the (empty) sections for the workflow; rows appear when a section is first opened."""
        self._clear_sections()
        self._workflow = state.workflow
        self.rebuilds += 1
        for plan in rows.section_plan(state.workflow):
            section = CollapsibleSection(plan.group_id, plan.title, plan.records, self._row_factory)
            self._sections[plan.group_id] = section
            self.sections_layout.addWidget(section)
        unwired = rows.unwired_records(state.workflow)
        if unwired:
            self._not_wired = CollapsibleSection(NOT_WIRED_ID, "Not wired (shown for completeness)", unwired,
                                                 self._row_factory, persist=False)
            self.sections_layout.addWidget(self._not_wired)

    def _row_factory(self, record: Any) -> SettingRow:
        return self.make_row(record)

    # ================================================================== page contract

    def set_state(self, state: Any) -> None:
        self._state = state
        self._defaults = state.defaults()
        if self._workflow != state.workflow or not self._sections:
            self._rebuild(state)
        else:
            self.refresh_rows()
        self.update_counts()
        self.apply_filter()

    def get_state(self, state: Any) -> None:
        self._state = state

    def row_changed(self, option_id: str) -> None:
        self.update_counts()

    def focus_field(self, field_id: str) -> bool:
        """Open the section of *field_id* (building its row) and focus the editor."""
        if field_id not in self._row_map and self._state is not None:
            for section in list(self._sections.values()) + ([self._not_wired] if self._not_wired else []):
                if any(r.id == field_id for r in section.records):
                    section.set_expanded(True)
                    break
        return super().focus_field(field_id)

    def reveal(self, field_id: str) -> bool:
        """Show a setting that the level, the filter text or "changed only" may be hiding, open its section and focus it."""
        state = self._state
        rec = state.catalogue.find(field_id) if state is not None else None
        if rec is None:
            return False
        if self.changed_only.isChecked():
            self.changed_only.setChecked(False)
        if self.filter_edit.text():
            self.filter_edit.clear()
        cat = state.catalogue
        need = "expert" if rows.group_hidden_below_expert(rec) else rec.level
        if cat.level_rank(need) > cat.level_rank(self.shown_level()):
            self.set_level(need if need in rows.SHOWN_LEVELS else "expert")
        self._filter_timer.stop()
        self.apply_filter()
        return self.focus_field(rec.id)

    # ================================================================== counts and filter

    def update_counts(self) -> None:
        state = self._state
        if state is None:
            return
        self.count_label.setText(rows.changed_line(state))
        for section in self._sections.values():
            section.set_changed_count(rows.count_changed(state, section.records))

    def _filter_args(self) -> tuple:
        return rows.parse_filter(self.filter_edit.text()), self.changed_only.isChecked()

    def apply_filter(self) -> None:
        """Show the rows that match the filter, the level and "changed only"; touch only rows whose visibility changes."""
        state = self._state
        if state is None:
            return
        tokens, changed_only = self._filter_args()
        level = self.shown_level()
        active = bool(tokens) or changed_only
        total_shown = total_hidden = 0
        for section in self._sections.values():
            ids = [r.id for r in section.records if rows.visible_in_advanced(state, r, level, tokens, changed_only)]
            shown = set(ids)
            section.set_allowed(ids)
            section.force_open(active and bool(ids))
            total_shown += len(ids)
            total_hidden += sum(1 for r in section.records if r.id not in shown
                                and rows.visible_in_advanced(state, r, "expert", tokens, changed_only))
        text = "Showing %d setting%s at this level." % (total_shown, "" if total_shown == 1 else "s")
        if total_hidden:
            text += " %d more match%s at a higher level." % (total_hidden, "es" if total_hidden == 1 else "")
        self.shown_label.setText(text)

    def _on_level(self) -> None:
        self._fill_presets()
        self.apply_filter()

    def focus_filter(self) -> None:
        self.filter_edit.setFocus(Qt.FocusReason.ShortcutFocusReason)
        self.filter_edit.selectAll()

    # ================================================================== presets and reset

    def _fill_presets(self) -> None:
        current = self.preset_combo.currentData()
        self.preset_combo.blockSignals(True)
        self.preset_combo.clear()
        self.preset_combo.addItem("Preset...", None)
        for preset in rows.presets_for_level(self.shown_level()):
            self.preset_combo.addItem(preset.label, preset.id)
            self.preset_combo.setItemData(self.preset_combo.count() - 1, preset.summary, Qt.ItemDataRole.ToolTipRole)
        idx = self.preset_combo.findData(current) if current is not None else 0
        self.preset_combo.setCurrentIndex(max(0, idx))
        self.preset_combo.blockSignals(False)

    def selected_preset(self) -> Optional[rows.Preset]:
        pid = self.preset_combo.currentData()
        for preset in rows.load_presets():
            if preset.id == pid:
                return preset
        return None

    def apply_selected_preset(self) -> bool:
        """Apply the chosen preset after listing what it changes. True when something changed."""
        preset = self.selected_preset()
        state = self._state
        if preset is None or state is None:
            return False
        changes = rows.preset_changes(state, preset)
        if not changes:
            self.inform("Apply preset", "Nothing to change: the settings already match this preset.")
            return False
        if not self.confirm("Apply preset", "%s\n\n%s\n\n%s" % (preset.summary, rows.changes_text(changes),
                                                               "Apply this preset?")):
            return False
        rows.apply_preset(state, preset)
        self._after_bulk_change()
        return True

    def reset_all(self) -> bool:
        """Put every changed setting back to its default after listing what will change. True when something was reset."""
        state = self._state
        if state is None:
            return False
        changes = rows.reset_all_changes(state)
        if not changes:
            self.inform("Reset all", "Every setting is already at its default.")
            return False
        if not self.confirm("Reset all", "These settings will go back to their defaults:\n\n%s" % rows.changes_text(changes)):
            return False
        rows.reset_settings(state)
        self._after_bulk_change()
        return True

    def _after_bulk_change(self) -> None:
        self.refresh_rows()
        self.update_counts()
        self.apply_filter()
        self.emit_changed()
