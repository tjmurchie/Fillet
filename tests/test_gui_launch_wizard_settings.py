"""Offscreen tests of the setting widgets: SettingRow (per editor type), CollapsibleSection, KeyDecisionCard and the
thread editor. The model behind them is tested without Qt in test_wizard_optionrows.py and friends.

Run under both bindings (QT_API=pyqt5 and QT_API=pyqt6). Section open/closed state is kept in the application settings,
so the tests clear that group before and after.
"""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QSettings, Qt  # noqa: E402
from qtpy.QtWidgets import QApplication, QCheckBox, QComboBox, QLineEdit  # noqa: E402

from fillet.gui.launch_wizard.widgets.key_card import KeyDecisionCard  # noqa: E402
from fillet.gui.launch_wizard.widgets.path_field import PathField  # noqa: E402
from fillet.gui.launch_wizard.widgets.section import SETTINGS_PREFIX, CollapsibleSection  # noqa: E402
from fillet.gui.launch_wizard.widgets.setting_row import SettingRow  # noqa: E402
from fillet.gui.launch_wizard.widgets.threads_editor import ThreadsEditor  # noqa: E402
from fillet.wizard import computemodel as cm  # noqa: E402
from fillet.wizard import keydecisions as kd  # noqa: E402
from fillet.wizard import optionrows as rows  # noqa: E402
from fillet.wizard.catalogue import load_catalogue  # noqa: E402
from fillet.wizard.issues import issue  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

HOST = cm.HostInfo(128, 37.0, 72.0)


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _clean_sections():
    def wipe():
        s = QSettings("TackleBox", "Fillet")
        s.remove(SETTINGS_PREFIX.rstrip("/"))
        s.sync()
    wipe()
    yield
    wipe()


def make(rid, workflow="batch", **kw):
    state = WizardState(workflow=workflow)
    rec = load_catalogue().get(rid)
    row = SettingRow(rec, state, host_fn=lambda: HOST, **kw)
    return row, state


def commit(row, text):
    """Type text into a row's line edit and leave the box (the way a user finishes an entry)."""
    edit = row.editor()
    edit.setText(text)
    edit.editingFinished.emit()


# ------------------------------------------------------------------------------------------ bool

def test_bool_row_writes_and_drops_default_equal():
    row, state = make("shared-db")
    assert isinstance(row.editor(), QCheckBox) and row.editor().isChecked()
    seen = []
    row.state_changed.connect(seen.append)
    row.editor().setChecked(False)
    assert state.options["shared-db"] is False
    assert row.dot.text() == "●" and not row.reset_button.isHidden()
    row.editor().setChecked(True)
    assert "shared-db" not in state.options                       # equal to the default: the override is dropped
    assert row.dot.text() == "" and row.reset_button.isHidden()
    assert seen == ["shared-db", "shared-db"]


def test_inverted_switch_shows_the_opposite_of_the_stored_value():
    row, state = make("no-captive-prone")
    assert not row.editor().isChecked()                           # stored True (list applied) is shown as "do not apply" off
    row.editor().setChecked(True)
    assert state.options["no-captive-prone"] is False
    assert row.info().changed


def test_reset_link_puts_the_default_back():
    row, state = make("shared-db")
    row.editor().setChecked(False)
    row.reset_button.click()
    assert "shared-db" not in state.options and row.editor().isChecked()
    assert row.dot.text() == ""


# ----------------------------------------------------------------------------------------- choice

def test_choice_row_has_item_notes_and_writes():
    row, state = make("ref-mode")
    combo = row.editor()
    assert isinstance(combo, QComboBox)
    notes = load_catalogue().get("ref-mode").choice_notes
    assert notes
    for i in range(combo.count()):
        value = combo.itemData(i)
        if value in notes:
            assert combo.itemData(i, Qt.ItemDataRole.ToolTipRole) == notes[value]
    assert combo.currentData() == "organelles-prokaryotes"
    assert combo.findData("full") < 0                      # inert choices are not offered (W92)
    combo.setCurrentIndex(combo.findData("organelles-prokaryotes-no-plant-mito"))
    assert state.options["ref-mode"] == "organelles-prokaryotes-no-plant-mito"
    combo.setCurrentIndex(combo.findData("organelles-prokaryotes"))
    assert "ref-mode" not in state.options


def test_changed_choice_shows_its_note_under_the_row():
    row, state = make("ref-mode")
    assert row.message_label.isHidden()                              # the default needs no note
    row.editor().setCurrentIndex(row.editor().findData("organelles-prokaryotes-no-plant-mito"))
    assert not row.message_label.isHidden() and row.message_label.text().startswith("Not recommended.")
    row.editor().setCurrentIndex(row.editor().findData("organelles-prokaryotes"))
    assert row.message_label.isHidden()


def test_choice_with_unknown_stored_value_keeps_it_visible():
    state = WizardState(workflow="batch")
    state.options["ref-mode"] = "legacy-mode"
    row = SettingRow(load_catalogue().get("ref-mode"), state)
    assert row.editor().currentData() == "legacy-mode"


def test_damage_mode_choices_come_from_the_notes():
    row, state = make("damage-mode")
    values = [row.editor().itemData(i) for i in range(row.editor().count())]
    assert set(values) == {"auto", "ancient", "modern"}


# ---------------------------------------------------------------------------------- number editors

def test_int_row_validates_range_and_unit():
    row, state = make("min-kraken-unique-kmers")
    edit = row.editor()
    assert isinstance(edit, QLineEdit) and edit.text() == "50"
    assert row.unit_label.text() == "k-mers" and not row.unit_label.isHidden()
    commit(row, "100")
    assert state.options["min-kraken-unique-kmers"] == 100 and row.local_error() == ""
    commit(row, "abc")
    assert state.options["min-kraken-unique-kmers"] == 100          # the bad entry is not written
    assert row.local_error() == "enter a whole number" and not row.message_label.isHidden()
    assert "enter a whole number" in row.message_label.text()
    commit(row, "-1")
    assert row.local_error() == "must be at least 0"
    commit(row, "100")
    assert row.local_error() == "" and row.message_label.isHidden()


def test_emptied_number_box_returns_to_the_default():
    row, state = make("min-kraken-unique-kmers")
    commit(row, "100")
    commit(row, "")
    assert "min-kraken-unique-kmers" not in state.options
    assert row.editor().text() == "50"


def test_float_row_range():
    row, state = make("min-composite-authenticity")
    commit(row, "0.35")
    assert state.options["min-composite-authenticity"] == 0.35
    commit(row, "1.5")
    assert "must be at most" in row.local_error()
    assert state.options["min-composite-authenticity"] == 0.35


def test_config_only_row_writes_to_config_overrides():
    row, state = make("config.damage.ancient_damage_threshold")
    commit(row, "0.005")
    assert state.config_overrides["damage"]["ancient_damage_threshold"] == 0.005
    assert "config.damage.ancient_damage_threshold" not in state.options
    row.reset_button.click()
    assert not state.config_overrides


def test_automatic_default_shows_a_placeholder():
    row, state = make("max-seqs-per-taxon")
    assert row.editor().text() == "" and row.editor().placeholderText() == "automatic"
    assert row.default_label.text() == "default: automatic"
    commit(row, "5000")
    assert state.options["max-seqs-per-taxon"] == 5000


def test_text_debounce_commits_without_leaving_the_box():
    row, state = make("min-kraken-unique-kmers")
    row.editor().setText("77")
    row.editor().textEdited.emit("77")
    assert "min-kraken-unique-kmers" not in state.options           # not yet: the debounce timer is running
    row._commit_timer.timeout.emit()
    assert state.options["min-kraken-unique-kmers"] == 77


# ------------------------------------------------------------------------------------ path / list

def test_path_row_writes_and_clears():
    row, state = make("outdir")
    assert isinstance(row.editor(), PathField)
    row.editor().set_path("/data/out", emit=True)
    assert state.options["outdir"] == "/data/out"
    row.editor().set_path("", emit=True)
    assert "outdir" not in state.options


def test_list_row_splits_on_commas():
    row, state = make("plausible-taxon")
    commit(row, "Zea mays:1.5, Bos taurus")
    assert state.options["plausible-taxon"] == ["Zea mays:1.5", "Bos taurus"]
    assert row.editor().text() == "Zea mays:1.5, Bos taurus"
    commit(row, "")
    assert "plausible-taxon" not in state.options


# ------------------------------------------------------------------------------------------ threads

def test_threads_row_uses_the_shared_editor():
    row, state = make("threads")
    editor = row.editor()
    assert isinstance(editor, ThreadsEditor)
    assert "128 CPUs" in editor.host_label.text() and "automatic = 102 threads" in editor.host_label.text()
    editor.radio_percent.setChecked(True)
    editor.percent.setValue(60)
    assert state.options["threads"] == "60%"
    editor.radio_exact.setChecked(True)
    editor.exact.setValue(48)
    assert state.options["threads"] == 48
    editor.radio_auto.setChecked(True)
    assert "threads" not in state.options


def test_threads_editor_shows_state_without_writing():
    row, state = make("threads")
    state.options["threads"] = "75%"
    row.refresh()
    assert row.editor().radio_percent.isChecked() and row.editor().percent.value() == 75
    assert state.options["threads"] == "75%"


def test_threads_editor_warns_about_a_crowded_host():
    editor = ThreadsEditor(host_fn=lambda: cm.HostInfo(100, 90.0, 50.0))
    editor.radio_exact.setChecked(True)
    editor.exact.setValue(95)
    assert not editor.advice_label.isHidden()
    assert "80%" in editor.advice_label.text()
    editor.radio_auto.setChecked(True)
    assert editor.advice_label.isHidden()


def test_threads_editor_intents_and_signal():
    editor = ThreadsEditor(host_fn=lambda: HOST)
    seen = []
    editor.intent_changed.connect(seen.append)
    editor.set_intent("40%")                                          # silent
    assert editor.intent() == "40%" and seen == []
    editor.percent.setValue(55)
    assert seen[-1] == "55%"
    editor.set_intent(12, emit=True)
    assert seen[-1] == 12 and editor.radio_exact.isChecked()


# --------------------------------------------------------------------------------- blocked / issues

def test_unwired_row_is_disabled_with_the_reason():
    row, state = make("threads-per-sample")
    assert not row.is_editable()
    assert not row._editor_holder.isEnabled()
    assert "no effect" in row._editor_holder.toolTip().lower()
    assert row.message_label.text().startswith("Not available:") and not row.message_label.isHidden()
    assert row.status_label is not None and "not wired" in row.status_label.text()     # the status is a muted word, not a pill
    assert not hasattr(row, "pill") and not hasattr(row, "level_tag")


def test_dependency_enables_the_row_after_refresh():
    row, state = make("custom-ref-taxid-map")
    assert not row.is_editable() and "Not available" in row.message_label.text()
    state.set_option("custom-ref-fasta", ["/x/a.fa"])
    row.refresh()
    assert row.is_editable() and row.message_label.isHidden()


def test_issues_show_error_then_warning_then_clear():
    row, state = make("plausible-taxa")
    row.set_issues([issue("PLAUSIBILITY_INPUT_INVALID", "the file does not parse", page="plausibility", field="plausible-taxa")])
    assert not row.message_label.isHidden()
    assert "the file does not parse" in row.message_label.text() and row.message_label.text().startswith("✕")
    assert row.message_label.property("role") == "error"
    row.set_issues([issue("GUARD_WARNING", "a caution", severity="warning")])
    assert row.message_label.property("role") == "warn" and row.message_label.text().startswith("!")
    row.set_issues([])
    assert row.message_label.isHidden()


def test_help_button_emits_the_record():
    row, state = make("ref-mode")
    seen = []
    row.help_requested.connect(seen.append)
    row.help_button.click()
    assert [r.id for r in seen] == ["ref-mode"]


def test_label_styles_and_why_line():
    key_row, _ = make("min-kraken-unique-kmers", show_why=True)
    assert key_row.label.property("role") == "rowLabelKey"
    assert key_row.why_label.text().startswith("Why it matters:") and not key_row.why_label.isHidden()
    common_row, _ = make("min-length")
    assert common_row.label.property("role") == "rowLabel" and common_row.why_label.isHidden()
    # the label's hover text is the first sentence of the summary (the four-part text is on the editor and behind "?")
    assert key_row.label.toolTip() and "<" not in key_row.label.toolTip()
    assert "Screening strictness" in key_row.editor().toolTip()


def test_option_id_property_is_set_for_f1_help():
    row, _ = make("ref-mode")
    assert row.property("option_id") == "ref-mode" and row.editor().property("option_id") == "ref-mode"


def test_every_run_record_builds_a_row():
    cat = load_catalogue()
    state = WizardState(workflow="batch")
    defaults = state.defaults()
    for rec in cat.records_for("batch", "expert", scope="run"):
        row = SettingRow(rec, state, defaults=defaults, host_fn=lambda: HOST)
        assert row.editor() is not None and row.default_label.text().startswith("default")
        assert row.info().default.text.startswith("default:")          # the model text (with the source) is unchanged
        row.deleteLater()


# ---------------------------------------------------------------------------------------- section

def _records(n=3):
    return rows.advanced_records("batch")[:n]


def test_section_builds_rows_lazily_and_remembers_state():
    built = []
    state = WizardState(workflow="batch")

    def factory(rec):
        built.append(rec.id)
        return SettingRow(rec, state)

    section = CollapsibleSection("testsec", "Test section", _records(), factory)
    assert built == [] and not section.rows_built() and section.header.text().startswith("▸")
    opened = []
    section.rows_created.connect(opened.append)
    section.set_expanded(True)
    assert built == [r.id for r in _records()] and len(opened) == 1 and len(opened[0]) == 3
    assert section.header.text().startswith("▾") and not section.body.isHidden()
    section.set_expanded(False)
    section.set_expanded(True)
    assert len(built) == 3                                             # not built twice
    assert QSettings("TackleBox", "Fillet").value(SETTINGS_PREFIX + "testsec") in (True, "true")
    again = CollapsibleSection("testsec", "Test section", _records(), factory)
    assert again.is_expanded() and again.rows_built()


def test_section_count_and_filtering():
    state = WizardState(workflow="batch")
    section = CollapsibleSection("filtersec", "Filter section", _records(), lambda rec: SettingRow(rec, state))
    section.set_changed_count(2)
    assert section.count_label.text() == "(2 changed)" and section.changed_count() == 2
    section.set_changed_count(0)
    assert section.count_label.text() == ""
    section.set_expanded(True)
    first = _records()[0].id
    assert section.set_allowed([first]) == 1
    hidden = [r for r in section.rows() if r.isHidden()]
    assert len(hidden) == 2 and section.row_for(first).isHidden() is False
    assert section.set_allowed([]) == 0 and section.isHidden()
    assert section.set_allowed(None) == 3 and not section.isHidden()
    assert all(not r.isHidden() for r in section.rows())


def test_forced_open_is_not_remembered():
    state = WizardState(workflow="batch")
    section = CollapsibleSection("forcedsec", "Forced", _records(), lambda rec: SettingRow(rec, state))
    section.force_open(True)
    assert section.rows_built() and section.is_expanded() and not section.body.isHidden()
    assert QSettings("TackleBox", "Fillet").value(SETTINGS_PREFIX + "forcedsec") is None
    section.force_open(False)
    assert section.body.isHidden() and not section.is_expanded()


def test_rows_created_after_a_filter_respect_it():
    state = WizardState(workflow="batch")
    section = CollapsibleSection("latesec", "Late", _records(), lambda rec: SettingRow(rec, state))
    section.set_allowed([_records()[1].id])
    section.set_expanded(True)
    visible = [r.option_id for r in section.rows() if not r.isHidden()]
    assert visible == [_records()[1].id]


# ----------------------------------------------------------------------------------------- key card

def test_card_edits_options_and_updates_the_answer():
    state = WizardState(workflow="batch")
    card = KeyDecisionCard(kd.BY_ID["K2"], state, host_fn=lambda: HOST)
    assert [r.option_id for r in card.rows()] == ["min-kraken-unique-kmers", "min-kraken-reads"]
    assert card.question.text().endswith("?") and card.recommended_pill.text() == "Recommended (provisional): 50"
    assert card.dot.text() == ""
    seen = []
    card.state_changed.connect(seen.append)
    commit(card.row_for("min-kraken-unique-kmers"), "100")
    assert seen == ["min-kraken-unique-kmers"] and state.options["min-kraken-unique-kmers"] == 100
    assert card.recommended_pill.text() == "Changed (recommended: 50)" and card.dot.text() == "●"
    assert "Screening strictness 100" in card.recommended_pill.toolTip()
    assert not card.why_label.text().startswith("Why it matters")      # the one-line reason has no prefix any more
    card.row_for("min-kraken-unique-kmers").reset_button.click()
    assert card.recommended_pill.text() == "Recommended (provisional): 50"


def test_card_with_a_link_jumps_and_shows_the_current_value():
    state = WizardState(workflow="batch")
    card = KeyDecisionCard(kd.BY_ID["K5"], state)
    assert card.rows() == [] and not card.link_button.isHidden()
    jumps = []
    card.jump_requested.connect(jumps.append)
    card.link_button.click()
    assert jumps == ["plausibility"]
    assert card.link_summary.text().startswith("Current: per-sample")
    state.options["per-sample-plausibility"] = False
    card.refresh()
    assert "none" in card.link_summary.text()
    sheet_card = KeyDecisionCard(kd.BY_ID["K6"], state)
    sheet_card.set_facts({"libraries": 4, "controls": 1, "no_udg": 2})
    assert sheet_card.link_summary.text() == "Current: 1 of 4 libraries is marked as controls"
    sheet_card.set_facts(None)
    assert "Open Samples" in sheet_card.link_summary.text()


def test_card_details_block_toggles():
    state = WizardState(workflow="batch")
    card = KeyDecisionCard(kd.BY_ID["K3"], state)
    assert not card.details_button.isHidden() and not card.details_open() and card.details_body.isHidden()
    card.details_button.click()
    assert card.details_open() and not card.details_body.isHidden()
    assert "Risk" in card.details_body.text() and "Choice: auto" in card.details_body.text()
    assert card.details_button.text().startswith("▾")
    card.details_button.click()
    assert not card.details_open() and card.details_body.isHidden()


def test_card_report_reaches_the_row():
    from fillet.wizard.issues import make_report
    state = WizardState(workflow="batch")
    card = KeyDecisionCard(kd.BY_ID["K1"], state)
    report = make_report([issue("GUARD_WARNING", "no plant mitochondria", page="key-decisions", field="ref-mode",
                                severity="warning")], ("cheap",))
    card.set_report(report)
    assert "no plant mitochondria" in card.row_for("ref-mode").message_label.text()
    card.set_report(None)
    assert card.row_for("ref-mode").message_label.isHidden()


def test_every_decision_builds_a_card():
    state = WizardState(workflow="batch")
    for decision in kd.DECISIONS:
        card = KeyDecisionCard(decision, state, host_fn=lambda: HOST)
        assert card.question.text() and card.recommended_pill.text().startswith(("Recommended", "Changed"))
        assert card.decision.tier in kd.TIERS
