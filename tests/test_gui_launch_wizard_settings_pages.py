"""Offscreen tests of the Key decisions, Advanced, Plausibility and Compute pages.

Run under both bindings (QT_API=pyqt5 and QT_API=pyqt6). Worker results (sheet coverage, file checks, folder facts) are
awaited with ``settle()``. Dialogs are replaced: ``page.confirm`` and ``page.inform`` are set to plain functions.
"""
from __future__ import annotations

import os
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QSettings  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.page_advanced import AdvancedPage  # noqa: E402
from fillet.gui.launch_wizard.page_compute import ComputePage  # noqa: E402
from fillet.gui.launch_wizard.page_key_decisions import KeyDecisionsPage, intro_text  # noqa: E402
from fillet.gui.launch_wizard.page_plausibility import PlausibilityPage  # noqa: E402
from fillet.gui.launch_wizard.widgets.section import SETTINGS_PREFIX  # noqa: E402
from fillet.gui.launch_wizard.window import FilletLaunchWizard, KEY_TO_ID  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import optionrows as rows  # noqa: E402
from fillet.wizard import plausmodel as pm  # noqa: E402
from fillet.wizard.emit import THREADS_PLACEHOLDER, build_invocation  # noqa: E402
from fillet.wizard.issues import issue, make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

ADVANCED_BUILD_LIMIT_S = 1.5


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


def settle(ms: int = 120):
    QTest.qWait(ms)
    assert wait_for_tasks(10)
    QTest.qWait(10)


def _no_validation(state, tiers=(), **kwargs):
    return make_report([], tiers)


def answer(page, yes=True):
    """Replace the page's dialogs; returns the list of confirmation texts that were shown."""
    shown = []

    def confirm(title, text):
        shown.append(text)
        return yes

    page.confirm = confirm
    page.inform = lambda title, text: shown.append("INFO: " + text)
    return shown


def commit(row, text):
    row.editor().setText(text)
    row.editor().editingFinished.emit()


def argv_of(state):
    inv = build_invocation(state, folder="/tmp/settings_pages_out")
    return [tok for group in inv.groups for tok in group]


def sheet_file(tmp_path, text=None):
    text = text or (
        "library_id\tlatitude\tlongitude\tage_BP\tis_control\tudg_treatment\n"
        "a\t50.1\t-120.2\t13000\tFALSE\tnone\n"
        "b\t\t\t\tTRUE\t\n"
        "c\t10\t20\t5\tFALSE\tfull\n")
    path = tmp_path / "sheet.tsv"
    path.write_text(text, encoding="utf-8")
    return str(path)


# ============================================================================================== key decisions

def test_key_page_builds_the_slim_page_and_the_header():
    page = KeyDecisionsPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    settle()
    assert [c.decision.id for c in page.cards()] == ["K1", "K3", "K8", "K2", "K4", "K9"]
    assert page.intro.text() == intro_text() and "Three choices" in page.intro.text()
    assert page.keep_button.text() == "Reset all to recommended"
    assert not page.keep_button.isEnabled()
    assert page.PAGE_KEY == "key-decisions" and page.help_topic() == "key_decisions"


def test_key_page_edits_write_the_state_and_tell_the_window():
    page = KeyDecisionsPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    settle()
    seen = []
    page.state_changed.connect(seen.append)
    # K1: reference scope
    combo = page.card("K1").row_for("ref-mode").editor()
    combo.setCurrentIndex(combo.findData("organelles-prokaryotes-no-plant-mito"))      # "full" is hidden as inert (W92)
    assert state.options["ref-mode"] == "organelles-prokaryotes-no-plant-mito"
    # K2: screening strictness
    commit(page.card("K2").row_for("min-kraken-unique-kmers"), "100")
    assert state.options["min-kraken-unique-kmers"] == 100
    # K4: authenticity gate
    commit(page.card("K4").row_for("min-composite-authenticity"), "0.3")
    assert state.options["min-composite-authenticity"] == 0.3
    # K8: shared database
    page.card("K8").row_for("shared-db").editor().setChecked(False)
    assert state.options["shared-db"] is False
    # K9: community profile
    mode = page.card("K9").row_for("mode").editor()
    mode.setCurrentIndex(mode.findData("animal-mito"))
    assert state.options["mode"] == "animal-mito"
    assert seen and set(seen) == {"key-decisions"}
    assert page.keep_button.isEnabled()
    assert page.card("K1").dot.text() == "●"
    assert page.card("K1").recommended_pill.text().startswith("Changed (recommended: ")


def test_key_page_arrival_shows_four_editors_and_the_more_group_is_closed():
    page = KeyDecisionsPage()
    page.resize(900, 900)
    page.show()
    page.set_state(WizardState(workflow="batch"))
    settle()
    primary = [c for c in page.cards() if c.decision.tier == "primary"]
    assert [len(c.rows()) for c in primary] == [1, 1, 1]               # three editors, all visible, no hidden fields
    assert all(c.isVisibleTo(page) for c in primary)
    assert not page.more_open() and page.more_body.isHidden()
    assert page.more_header.text().startswith("▸ More key decisions")
    assert not any(c.recommended_pill.property("changed") == "true" for c in page.cards())
    # no level words or status pills inside the cards
    from qtpy.QtWidgets import QLabel
    assert not [w for c in primary for w in c.findChildren(QLabel) if w.property("pill")]
    page.close()


def test_key_page_more_group_opens_by_itself_when_something_inside_changes():
    page = KeyDecisionsPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    settle()
    assert not page.more_open()
    commit(page.card("K4").row_for("min-direct-reads"), "3")
    assert page.more_open() and "(1 changed)" in page.more_header.text()
    page.card("K4").row_for("min-direct-reads").reset_button.click()
    assert not page.more_open()
    page.set_more_open(True)
    assert page.more_open() and page.more_header.text().startswith("▾")


def test_key_page_checklist_lines_and_related_fine_tuning_link(tmp_path):
    page = KeyDecisionsPage()
    state = WizardState(workflow="batch")
    state.options["metadata"] = sheet_file(tmp_path)
    page.set_state(state)
    settle()
    assert page.checklist_ids() == ["K5", "K6", "K7", "K10"]
    k6, k7 = page.checklist_row("K6"), page.checklist_row("K7")
    assert k6["current"].text() == "1 of 3 libraries is marked as controls" and k6["status"].text() == "✓"
    assert k7["current"].text() == "1 of 3 libraries has no UDG treatment" and k7["status"].text() == "!"
    assert page.checklist_row("K5")["link"].text() == "Go to Plausibility ->"
    # the options that moved to Advanced are counted on the card, and changes show in the count
    k4 = page.card("K4")
    assert k4.related_button.text() == "Related fine-tuning (4 settings) is on Advanced ->"
    state.set_config("assignment", "outside_best_hit_floor", False)
    k4.refresh()
    assert "4 settings, 1 changed" in k4.related_button.text()
    jumps = []
    k4.jump_requested.connect(jumps.append)
    k4.related_button.click()
    assert jumps == ["advanced"]


def test_key_page_config_option_k3_and_k4_floor():
    page = KeyDecisionsPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    # these two moved to Advanced; the key page no longer edits them but Reset all still puts them back
    assert page.card("K3").row_for("config.damage.ancient_damage_threshold") is None
    assert page.card("K4").row_for("config.assignment.outside_best_hit_floor") is None
    state.set_config("damage", "ancient_damage_threshold", 0.005)
    state.set_config("assignment", "outside_best_hit_floor", False)
    page.set_state(state)
    answer(page, yes=True)
    assert page.keep_all_recommended() is True
    assert not state.config_overrides


def test_key_page_changing_the_mode_redraws_the_other_cards():
    page = KeyDecisionsPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    before = page.card("K2").row_for("min-kraken-unique-kmers").default_label.text()
    mode = page.card("K9").row_for("mode").editor()
    mode.setCurrentIndex(mode.findData("fungi-its"))
    assert page.card("K2").row_for("min-kraken-unique-kmers").default_label.text() == before   # not mode dependent
    assert page.card("K9").recommended_pill.text() == "Changed (recommended: auto)"


def test_key_page_keep_all_recommended_lists_then_resets():
    page = KeyDecisionsPage()
    state = WizardState(workflow="batch")
    state.options.update({"ref-mode": "full", "min-kraken-unique-kmers": 100, "min-length": 40})
    state.config_overrides = {"damage": {"ancient_damage_threshold": 0.005}}
    page.set_state(state)
    settle()
    assert page.keep_button.isEnabled() and "3 key settings" in page.keep_note.text()
    shown = answer(page, yes=False)
    assert page.keep_all_recommended() is False and state.options["ref-mode"] == "full"
    assert "Reference scope: full -> organelles-prokaryotes" in shown[0] and "Screening strictness: 100 -> 50" in shown[0]
    answer(page, yes=True)
    page.keep_button.click()
    assert state.options == {"min-length": 40} and not state.config_overrides   # only key options were reset
    assert not page.keep_button.isEnabled()
    assert page.card("K1").row_for("ref-mode").editor().currentData() == "organelles-prokaryotes"
    shown = answer(page)
    assert page.keep_all_recommended() is False and shown[0].startswith("INFO:")


def test_key_page_links_jump_to_the_other_pages(tmp_path):
    state = WizardState(workflow="batch", name="demo")
    win = FilletLaunchWizard(state, validate_fn=_no_validation)
    win.resize(1280, 800)
    win.restart()
    try:
        assert win.jump_to(KEY_TO_ID["key-decisions"])
        page = win.pages[KEY_TO_ID["key-decisions"]]
        assert win.currentId() == KEY_TO_ID["key-decisions"]
        for decision, target in (("K5", "plausibility"), ("K6", "samples"), ("K7", "samples"), ("K10", "compute")):
            assert win.jump_to(KEY_TO_ID["key-decisions"])
            page.checklist_row(decision)["link"].click()
            assert win.currentId() == KEY_TO_ID[target], decision
    finally:
        win.close_forced()


def test_key_page_sheet_facts_reach_the_cards(tmp_path):
    page = KeyDecisionsPage()
    state = WizardState(workflow="batch")
    state.options["metadata"] = sheet_file(tmp_path)
    page.set_state(state)
    settle()
    assert page.checklist_row("K6")["current"].text() == "1 of 3 libraries is marked as controls"
    assert page.checklist_row("K7")["current"].text() == "1 of 3 libraries has no UDG treatment"


def test_key_page_rebuilds_for_another_workflow_and_shows_the_report():
    page = KeyDecisionsPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    report = make_report([issue("GUARD_WARNING", "careful", page="key-decisions", field="ref-mode", severity="warning")], ("cheap",))
    page.on_report(report)
    assert "careful" in page.card("K1").row_for("ref-mode").message_label.text()
    state.workflow = "classify"
    page.set_state(state)
    assert [c.decision.id for c in page.cards()] == ["K1", "K3", "K8", "K2", "K4", "K9"]
    assert page.card("K8").row_for("shared-db") is None                 # not an option of classify
    assert page.focus_field("ref-mode") in (True, False)


# ===================================================================================================== advanced

def test_advanced_page_builds_fast_and_lazily(capsys):
    state = WizardState(workflow="batch")
    state.defaults()                                   # the one-time resolver cost is shared by the whole wizard: not timed
    start = time.perf_counter()
    page = AdvancedPage()
    page.set_state(state)
    built = time.perf_counter() - start
    with capsys.disabled():
        print("\nAdvanced page build (all records, lazy sections): %.3f s" % built)
    assert built < ADVANCED_BUILD_LIMIT_S
    assert page.sections() and all(not s.rows_built() for s in page.sections().values())
    total = len(rows.advanced_records("batch"))
    assert sum(len(s.records) for s in page.sections().values()) == total
    assert page.count_label.text() == rows.changed_line(state)
    start = time.perf_counter()
    for section in page.sections().values():
        section.set_expanded(True)
    expand = time.perf_counter() - start
    with capsys.disabled():
        print("Advanced page, every section expanded (%d rows): %.3f s" % (len(page.row_ids()), expand))
    assert len(page.row_ids()) == total


def test_advanced_sections_follow_group_order_and_the_unwired_list():
    page = AdvancedPage()
    page.set_state(WizardState(workflow="batch"))
    ids = list(page.sections())
    cat_order = [g["id"] for g in WizardState().catalogue.groups]
    assert ids == sorted(ids, key=cat_order.index)
    assert page._not_wired is not None and not page._not_wired.is_expanded()
    page._not_wired.set_expanded(True)
    unwired = [page._not_wired.row_for(r.id) for r in rows.unwired_records("batch")]
    assert unwired and all(r is not None and not r.is_editable() for r in unwired)


def test_advanced_level_filter_and_changed_rows_stay_visible():
    page = AdvancedPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    expert = next(r for r in rows.advanced_records("batch") if r.level == "expert" and rows.editor_kind(r) in ("int", "float"))
    section = page.sections()[expert.group]
    section.set_expanded(True)
    assert page.shown_level() == "common"
    assert section.row_for(expert.id).isHidden()
    page.set_level("expert")
    assert not section.row_for(expert.id).isHidden()
    assert "Showing" in page.shown_label.text()
    page.set_level("common")
    assert section.row_for(expert.id).isHidden()
    rows.set_value(state, expert, (rows.get_value(state, expert) or 0) + 3)
    page.set_state(state)
    assert not section.row_for(expert.id).isHidden()                    # changed values are always shown
    assert section.changed_count() == 1 and page.count_label.text().startswith("1 of ")


def test_advanced_text_filter_opens_sections_and_touches_only_matching_rows():
    page = AdvancedPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    page.set_level("expert")
    page.filter_edit.setText("kraken")
    page.apply_filter()
    opened = [s for s in page.sections().values() if s.rows_built()]
    assert opened and len(opened) < len(page.sections())
    tokens = rows.parse_filter("kraken")
    for section in page.sections().values():
        for row in section.rows():
            assert (not row.isHidden()) == rows.matches_filter(row.record, tokens)
    assert all(s.isHidden() for s in page.sections().values() if s.allowed_count() == 0)
    page.filter_edit.setText("")
    page.apply_filter()
    assert not any(s.isHidden() for s in page.sections().values())
    assert not page.sections()[opened[0].section_id].is_expanded()      # the forced opening is not remembered


def test_advanced_toolbar_is_segmented_show_buttons_on_one_line():
    page = AdvancedPage()
    page.resize(1000, 700)
    page.show()
    page.set_state(WizardState(workflow="batch"))
    assert [b.text() for b in (page.show_common, page.show_all, page.changed_only)] == ["Commonly changed", "All", "Changed only"]
    assert page.show_common.isChecked() and page.shown_level() == "common"
    page.show_all.setChecked(True)
    assert page.shown_level() == "expert" and not page.show_common.isChecked()
    page.show_common.setChecked(True)
    page.set_level("advanced")                          # the old three levels map onto the two buttons
    assert page.show_all.isChecked()
    assert not hasattr(page, "level_combo")
    # W141: filter + the three buttons share the first line; preset, Apply and Reset all the second (nothing is cut off)
    first = {w.mapTo(page, w.rect().center()).y() // 10 for w in (page.filter_edit, page.show_common, page.show_all, page.changed_only)}
    second = {w.mapTo(page, w.rect().center()).y() // 10 for w in (page.preset_combo, page.apply_button, page.reset_button)}
    assert len(first) == 1 and len(second) == 1 and first != second
    # the section header carries the number of settings and the changed count
    section = next(iter(page.sections().values()))
    assert section.count_label.text().startswith("%d setting" % section.allowed_count())
    page.close()


def test_advanced_changed_only_shows_just_the_changed_rows():
    page = AdvancedPage()
    state = WizardState(workflow="batch")
    rec = next(r for r in rows.advanced_records("batch") if r.level == "common" and rows.editor_kind(r) == "int")
    rows.set_value(state, rec, (rows.get_value(state, rec) or 0) + 5)
    page.set_state(state)
    page.changed_only.setChecked(True)
    visible = [row.option_id for s in page.sections().values() for row in s.rows() if not row.isHidden()]
    assert visible == [rec.id]
    assert page.count_label.text() == rows.changed_line(state)
    assert page.sections()[rec.group].count_label.text().endswith("· 1 changed")
    assert "changed setting" in page.shown_label.text()
    page.show_common.setChecked(True)
    assert not page.changed_only.isChecked()


def test_advanced_row_edit_updates_counts_state_and_window():
    page = AdvancedPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    seen = []
    page.state_changed.connect(seen.append)
    rec = next(r for r in rows.advanced_records("batch") if r.level == "common" and rows.editor_kind(r) == "int")
    section = page.sections()[rec.group]
    section.set_expanded(True)
    row = section.row_for(rec.id)
    commit(row, str((rows.get_value(state, rec) or 0) + 9))
    assert state.options[rec.id] == (rows.get_value(WizardState(workflow="batch"), rec) or 0) + 9
    assert seen == ["advanced"] and page.count_label.text().startswith("1 of ")
    assert section.count_label.text().endswith("· 1 changed")
    row.reset_button.click()
    assert rec.id not in state.options and page.count_label.text().startswith("0 of ")


def test_advanced_preset_apply_lists_the_diff_first():
    page = AdvancedPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    assert page.preset_combo.findData("benchmark-run-simulation") == -1        # expert level only
    page.set_level("expert")
    idx = page.preset_combo.findData("benchmark-run-simulation")
    assert idx > 0
    page.preset_combo.setCurrentIndex(idx)
    shown = answer(page, yes=False)
    assert page.apply_selected_preset() is False and "benchmark" not in state.options
    assert "Resource benchmark: off -> on" in shown[0]
    answer(page, yes=True)
    seen = []
    page.state_changed.connect(seen.append)
    page.apply_button.click()
    assert state.options["benchmark"] is True and state.options["per-sample-plausibility"] is False
    assert seen == ["advanced"]
    shown = answer(page)
    assert page.apply_selected_preset() is False and shown[0].startswith("INFO:")


def test_advanced_reset_all_keeps_paths():
    page = AdvancedPage()
    state = WizardState(workflow="batch")
    rec = next(r for r in rows.advanced_records("batch") if r.level == "common" and rows.editor_kind(r) == "int")
    rows.set_value(state, rec, (rows.get_value(state, rec) or 0) + 5)
    state.set_option("outdir", "/data/out")
    state.set_option("ref-mode", "full")
    page.set_state(state)
    shown = answer(page, yes=False)
    assert page.reset_all() is False and rec.id in state.options
    assert "default" in shown[0]
    answer(page, yes=True)
    page.reset_button.click()
    assert state.options == {"outdir": "/data/out"}
    assert page.count_label.text().startswith("0 of ")
    shown = answer(page)
    assert page.reset_all() is False and shown[0].startswith("INFO:")


def test_advanced_report_issues_reach_rows_built_before_and_after():
    page = AdvancedPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    rec = next(r for r in rows.advanced_records("batch") if r.level == "common")
    section = page.sections()[rec.group]
    section.set_expanded(True)
    report = make_report([issue("GUARD_WARNING", "check this", page="advanced", field=rec.id, severity="warning")], ("cheap",))
    page.on_report(report)
    assert "check this" in section.row_for(rec.id).message_label.text()
    other = next(s for s in page.sections().values() if s is not section and s.records)
    other.set_expanded(True)                                           # built after the report arrived
    assert other.rows_built()


def test_advanced_other_workflows_build():
    for workflow in ("metagenome", "classify"):
        page = AdvancedPage()
        page.set_state(WizardState(workflow=workflow))
        assert sum(len(s.records) for s in page.sections().values()) == len(rows.advanced_records(workflow))


def test_advanced_focus_field_opens_the_section():
    page = AdvancedPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    rec = rows.advanced_records("batch")[0]
    assert page.focus_field(rec.id) is True
    assert page.sections()[rec.group].is_expanded()


def test_ctrl_f_focuses_the_filter_box_of_the_advanced_page():
    state = WizardState(workflow="batch", name="demo")
    win = FilletLaunchWizard(state, validate_fn=_no_validation)
    win.resize(1280, 800)
    win.restart()
    try:
        assert "Ctrl+F" in win.shortcut_keys()
        assert win.jump_to(KEY_TO_ID["advanced"])
        win.show()
        QTest.qWait(50)
        win.focus_page_filter()
        assert callable(getattr(win.current_page(), "focus_filter", None))
        win.jump_to(KEY_TO_ID["key-decisions"])
        win.focus_page_filter()                                         # no filter box there: nothing happens
    finally:
        win.close_forced()


# ================================================================================================== plausibility

def test_plausibility_default_mode_and_blocks():
    page = PlausibilityPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    settle()
    assert page.radio_per.isChecked() and not page.radio_regional.isChecked()
    assert page.regional_box.isHidden() and page.none_warning.isHidden()
    assert not page.coverage_label.isHidden()
    assert page.row("fossil-table") is not None and page.row("plausible-taxa") is not None
    assert page.row("never-implausible") is not None and page.row("captive-prone") is not None
    assert page.row("no-never-implausible") is not None and page.row("no-captive-prone") is not None
    assert page.fine_section is not None and not page.fine_section.rows_built()
    assert pm.mode_flags(state) == []


def test_plausibility_regional_mode_emits_the_flags():
    page = PlausibilityPage()
    state = WizardState(workflow="batch", name="t")
    page.set_state(state)
    seen = []
    page.state_changed.connect(seen.append)
    page.radio_regional.setChecked(True)
    assert state.options["per-sample-plausibility"] is False
    assert not page.regional_box.isHidden() and page.coverage_label.isHidden()
    page.row("regional-taxa").editor().set_path("/data/regional.tsv", emit=True)
    assert state.options["regional-taxa"] == "/data/regional.tsv"
    assert pm.mode_flags(state) == ["--no-per-sample-plausibility", "--regional-taxa"]
    argv = argv_of(state)
    assert "--no-per-sample-plausibility" in argv and argv[argv.index("--regional-taxa") + 1] == "/data/regional.tsv"
    assert seen and set(seen) == {"plausibility"}
    page.radio_per.setChecked(True)
    assert "per-sample-plausibility" not in state.options and "--no-per-sample-plausibility" not in argv_of(state)


def test_plausibility_regional_without_a_table_is_remembered_across_reloads():
    page = PlausibilityPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    page.radio_regional.setChecked(True)
    page.set_state(state)
    assert page.radio_regional.isChecked()


def test_plausibility_none_mode_warns_and_confirms_before_clearing_the_table():
    page = PlausibilityPage()
    state = WizardState(workflow="batch")
    state.options.update({"per-sample-plausibility": False, "regional-taxa": "/data/regional.tsv"})
    page.set_state(state)
    assert page.radio_regional.isChecked()
    shown = answer(page, yes=False)
    page.radio_none.setChecked(True)
    assert "clears the regional table" in shown[0]
    assert page.radio_regional.isChecked() and state.options["regional-taxa"] == "/data/regional.tsv"
    answer(page, yes=True)
    page.radio_none.setChecked(True)
    assert "regional-taxa" not in state.options and not page.none_warning.isHidden()
    assert pm.mode_flags(state) == ["--no-per-sample-plausibility"]


def test_plausibility_coverage_line_comes_from_the_sheet(tmp_path):
    page = PlausibilityPage()
    state = WizardState(workflow="batch")
    state.options["metadata"] = sheet_file(tmp_path)
    page.set_state(state)
    settle()
    assert page.coverage_label.text() == "2 of 3 libraries have coordinates; 2 have ages."
    assert "without coordinates" in page.advice_label.text() and not page.advice_label.isHidden()
    page2 = PlausibilityPage()
    page2.set_state(WizardState(workflow="batch"))
    settle()
    assert "No sheet" in page2.coverage_label.text()


def test_plausibility_bundled_list_switches_use_positive_semantics():
    page = PlausibilityPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    row = page.row("no-never-implausible")
    assert not row.editor().isChecked()
    row.editor().setChecked(True)
    assert state.options["no-never-implausible"] is False
    assert "--no-never-implausible" in argv_of(state)


def test_plausibility_input_checks_show_on_the_rows(tmp_path):
    page = PlausibilityPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    bad = tmp_path / "plausible.csv"
    bad.write_text("name,age\nZea mays,1\n", encoding="utf-8")
    page.row("plausible-taxa").editor().set_path(str(bad), emit=True)
    page.row("fossil-table").editor().set_path(str(tmp_path / "missing.tsv"), emit=True)
    page.run_checks()
    settle()
    assert "tab" in page.row("plausible-taxa").message_label.text()
    assert "does not exist" in page.row("fossil-table").message_label.text()
    good = tmp_path / "good.tsv"
    good.write_text("name\tplausible_from_ka_BP\nZea mays\t1.5\n", encoding="utf-8")
    page.row("plausible-taxa").editor().set_path(str(good), emit=True)
    page.run_checks()
    settle()
    assert page.row("plausible-taxa").message_label.isHidden()


def test_plausibility_report_issues_reach_rows_and_the_general_list():
    page = PlausibilityPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    report = make_report([
        issue("PLAUSIBILITY_INPUT_INVALID", "bad table", page="plausibility", field="fossil-table"),
        issue("SHEET_PER_SAMPLE_PLAUSIBILITY_IDLE", "nothing to do", page="plausibility", field="per-sample-plausibility"),
    ], ("cheap",))
    page.on_report(report)
    assert "bad table" in page.row("fossil-table").message_label.text()
    assert not page.notes_label.isHidden() and "nothing to do" in page.notes_label.text()
    page.on_report(None)
    assert page.notes_label.isHidden() and page.row("fossil-table").message_label.isHidden()


def test_plausibility_fine_tuning_opens_for_focus():
    page = PlausibilityPage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    assert page.focus_field("pollen-max-tier") is True
    assert page.fine_section.rows_built() and page.row("pollen-max-tier") is not None
    assert page.focus_field("regional-taxa") is True


def test_plausibility_page_issue_filter_uses_its_key():
    page = PlausibilityPage()
    report = make_report([issue("PLAUSIBILITY_INPUT_INVALID", "x", page="plausibility", field="fossil-table"),
                          issue("GUARD_WARNING", "y", page="advanced")], ("cheap",))
    assert [i.message for i in page.page_issues(report)] == ["x"]


# ======================================================================================================= compute

def test_compute_page_builds_every_block_and_row():
    page = ComputePage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    settle()
    for rid in ("outdir", "log-file", "viewer", "sqlite-viewer", "supplementary-report", "damage-plots", "merge",
                "comparison-name", "read-ledger", "benchmark", "threads", "parallel-chunks", "em-iterations",
                "max-seqs-per-taxon", "resume", "stop-on-error", "yes"):
        assert page.row(rid) is not None, rid
    assert page.simulation_section is not None and not page.simulation_section.is_expanded()
    assert "1000" in page.lastm_label.text() and not page.lastm_holder.isHidden()


def test_compute_thread_intents_produce_the_documented_argv():
    page = ComputePage()
    state = WizardState(workflow="batch", name="t")
    page.set_state(state)
    editor = page.row("threads").editor()
    assert "--threads" not in argv_of(state)
    editor.radio_percent.setChecked(True)
    editor.percent.setValue(60)
    argv = argv_of(state)
    assert state.options["threads"] == "60%" and argv[argv.index("--threads") + 1] == THREADS_PLACEHOLDER
    editor.radio_exact.setChecked(True)
    editor.exact.setValue(48)
    argv = argv_of(state)
    assert state.options["threads"] == 48 and argv[argv.index("--threads") + 1] == "48"
    editor.radio_auto.setChecked(True)
    assert "threads" not in state.options and "--threads" not in argv_of(state)
    assert "CPUs" in editor.host_label.text()


def test_compute_outdir_facts_and_resume_note(tmp_path):
    page = ComputePage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    used = tmp_path / "used"
    used.mkdir()
    (used / "a.txt").write_text("x")
    page.row("outdir").editor().set_path(str(used), emit=True)
    settle()
    assert state.options["outdir"] == str(used)
    assert not page.outdir_note.isHidden() and "resume where it stopped" in page.outdir_note.text()
    page.row("resume").editor().setChecked(False)
    settle()
    assert "switched off" in page.outdir_note.text() and page.outdir_note.property("role") == "warn"
    page.row("outdir").editor().set_path(str(tmp_path / "fresh"), emit=True)
    settle()
    assert "create" in page.outdir_note.text()
    page.row("outdir").editor().set_path("", emit=True)
    settle()
    assert page.outdir_note.isHidden()


def test_compute_log_suggestion_uses_the_output_folder_token():
    page = ComputePage()
    state = WizardState(workflow="batch", name="t")
    state.options["outdir"] = "/data/out"
    page.set_state(state)
    page.log_button.click()
    assert state.options["log-file"] == "{outdir}/fillet_batch.log"
    argv = argv_of(state)
    assert argv[argv.index("--log-file") + 1] == "/data/out/fillet_batch.log"
    assert page.row("log-file").editor().text() == "{outdir}/fillet_batch.log"


def test_compute_yes_note_follows_the_launch_method():
    page = ComputePage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    assert not page.yes_note.isHidden() and "background session" in page.yes_note.text()
    state.launch["method"] = "foreground"
    page.set_state(state)
    assert page.yes_note.isHidden()


def test_compute_rows_follow_the_workflow():
    page = ComputePage()
    state = WizardState(workflow="classify")
    page.set_state(state)
    rec = state.catalogue.get("parallel-chunks")
    assert rec.applies_to("classify") is False
    assert page.row("parallel-chunks").isHidden()
    assert page.lastm_holder.isHidden()
    state.workflow = "batch"
    page.set_state(state)
    assert not page.row("parallel-chunks").isHidden()


def test_compute_em_and_chunk_edits_and_last_m_jump():
    page = ComputePage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    seen = []
    page.state_changed.connect(seen.append)
    commit(page.row("em-iterations"), "2")
    commit(page.row("parallel-chunks"), "3")
    assert state.options["em-iterations"] == 2 and state.options["parallel-chunks"] == 3
    assert seen == ["compute", "compute"]
    assert page.jump_to_page("advanced") is False                       # no window around this page


def test_compute_dependent_row_follows_its_trigger():
    page = ComputePage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    page.simulation_section.set_expanded(True)
    fraction = page.row("simulation-min-resolution-fraction")
    assert not fraction.is_editable() and "Not available" in fraction.message_label.text()
    page.row("simulation").editor().setChecked(True)
    assert state.options["simulation"] is True
    assert fraction.is_editable() and fraction.message_label.isHidden()
    page.row("simulation").editor().setChecked(False)
    assert not fraction.is_editable()


def test_compute_report_issues_reach_rows():
    page = ComputePage()
    state = WizardState(workflow="batch")
    page.set_state(state)
    report = make_report([issue("THREADS_ABOVE_80PCT", "too many threads", page="compute", field="threads")], ("cheap",))
    page.on_report(report)
    assert "too many threads" in page.row("threads").message_label.text()


def test_all_four_pages_are_registered_in_the_window():
    state = WizardState(workflow="batch", name="demo")
    win = FilletLaunchWizard(state, validate_fn=_no_validation)
    win.restart()
    try:
        kinds = {key: type(win.pages[KEY_TO_ID[key]]).__name__ for key in ("plausibility", "key-decisions", "advanced", "compute")}
        assert kinds == {"plausibility": "PlausibilityPage", "key-decisions": "KeyDecisionsPage",
                         "advanced": "AdvancedPage", "compute": "ComputePage"}
        for key in ("plausibility", "key-decisions", "advanced", "compute"):
            assert win.jump_to(KEY_TO_ID[key])
            settle(60)
    finally:
        win.close_forced()
