"""Advanced page (design 6.8): every other setting, grouped by pipeline stage.

A one-line toolbar (filter text, the "Show" buttons Commonly changed / All / Changed only, preset and Reset all) sits above collapsible sections in pipeline
order. Rows are created the first time a section opens, and a filter only touches rows whose visibility changes, so
the page stays fast with several hundred settings. A changed value is always shown, whatever the level or the filter
text would say, so a hidden change cannot go unnoticed. Settings that have no effect in this version are listed at the
bottom as disabled rows with the reason. The row model, filter rules, presets and counts are in
:mod:`fillet.wizard.optionrows`.
"""
from __future__ import annotations

from typing import Any, Dict, Optional

from qtpy.QtCore import Qt, QTimer
from qtpy.QtWidgets import (QButtonGroup, QComboBox, QHBoxLayout, QLabel, QLineEdit, QPushButton, QVBoxLayout, QWidget)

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
        self.filter_edit.setPlaceholderText("Filter by name, flag or text")
        self.filter_edit.setClearButtonEnabled(True)
        self.filter_edit.setAccessibleName("Filter settings")
        self.filter_edit.setToolTip("Search the name, summary, command-line flag and key (Ctrl+F)")
        show_label = QLabel("Show:")
        show_label.setProperty("role", "dim")
        # Segmented buttons replace the level combo and the "changed only" check box. "Commonly changed" is the common
        # level, "All" is every level (the Expert internals stay at the end), "Changed only" lists just what you changed.
        self.show_common = QPushButton("Commonly changed")
        self.show_all = QPushButton("All")
        self.changed_only = QPushButton("Changed only")
        self._show_group = QButtonGroup(self)
        self._show_group.setExclusive(True)
        for b, tip in ((self.show_common, "The most used settings"),
                       (self.show_all, "Every setting, including the expert internals at the end"),
                       (self.changed_only, "Only the settings you changed")):
            b.setCheckable(True)
            b.setAutoDefault(False)
            b.setToolTip(tip)
            self._show_group.addButton(b)
        self.show_common.setChecked(True)
        self.preset_combo = QComboBox()
        self.preset_combo.setAccessibleName("Preset")
        self.apply_button = QPushButton("Apply")
        self.apply_button.setAutoDefault(False)
        self.apply_button.setToolTip("Apply the chosen preset after listing what it changes")
        self.reset_button = QPushButton("Reset all")
        self.reset_button.setAutoDefault(False)
        self.reset_button.setToolTip("Put every changed setting back to its default (paths and the Samples and Databases pages are kept)")
        self.preset_combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.preset_combo.setMinimumContentsLength(7)
        self.preset_combo.setMaximumWidth(150)
        self.filter_edit.setMinimumWidth(110)
        # Two short lines (filter and Show buttons; preset and Reset all) so nothing is cut off beside the help panel.
        bar.addWidget(self.filter_edit, 1)
        bar.addWidget(show_label)
        for b in (self.show_common, self.show_all, self.changed_only):
            bar.addWidget(b)
        lay.addLayout(bar)
        bar2 = QHBoxLayout()
        bar2.setSpacing(SPACE_S)
        preset_label = QLabel("Preset:")
        preset_label.setProperty("role", "dim")
        bar2.addWidget(preset_label)
        for w in (self.preset_combo, self.apply_button):
            bar2.addWidget(w)
        bar2.addStretch(1)
        bar2.addWidget(self.reset_button)
        lay.addLayout(bar2)

        counts = QVBoxLayout()                  # the two counter lines wrap instead of widening the page
        counts.setSpacing(0)
        self.count_label = QLabel("")
        self.count_label.setAccessibleName("Changed settings count")
        self.count_label.setWordWrap(True)
        self.shown_label = QLabel("")
        self.shown_label.setProperty("role", "dim")
        self.shown_label.setAccessibleName("Settings shown")
        self.shown_label.setWordWrap(True)
        counts.addWidget(self.count_label)
        counts.addWidget(self.shown_label)
        lay.addLayout(counts)

        self.sections_layout = QVBoxLayout()
        self.sections_layout.setSpacing(SPACE_S)
        lay.addLayout(self.sections_layout)
        self.add_stretch()

        self._filter_timer = QTimer(self)
        self._filter_timer.setSingleShot(True)
        self._filter_timer.setInterval(FILTER_DELAY_MS)
        self._filter_timer.timeout.connect(self.apply_filter)
        self.filter_edit.textChanged.connect(lambda _text: self._filter_timer.start())
        self.show_common.toggled.connect(lambda checked: checked and self._on_level())
        self.show_all.toggled.connect(lambda checked: checked and self._on_level())
        self.changed_only.toggled.connect(lambda _checked: self.apply_filter())
        self.apply_button.clicked.connect(lambda _checked=False: self.apply_selected_preset())
        self.reset_button.clicked.connect(lambda _checked=False: self.reset_all())
        self.register_field("advanced-filter", self.filter_edit)
        self._fill_presets()

    # ================================================================== build

    def sections(self) -> Dict[str, CollapsibleSection]:
        return dict(self._sections)

    def shown_level(self) -> str:
        """``common`` for "Commonly changed"; ``expert`` (every level) for "All" and "Changed only"."""
        return "common" if self.show_common.isChecked() else "expert"

    def set_level(self, level: str) -> None:
        """``common`` selects "Commonly changed"; ``advanced`` and ``expert`` select "All"."""
        (self.show_common if level == "common" else self.show_all).setChecked(True)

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
            section = CollapsibleSection(plan.group_id, plan.title, plan.records, self._row_factory, show_total=True)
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
            self.show_common.setChecked(True)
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
        what = "changed" if changed_only else ("commonly changed" if level == "common" else "")
        text = "Showing %d %ssetting%s" % (total_shown, what + " " if what else "", "" if total_shown == 1 else "s")
        if total_hidden:
            text += " (%d more in All)" % total_hidden
        self.shown_label.setText("- " + text + ".")
        for section in self._sections.values():
            section.set_changed_count(section.changed_count())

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
