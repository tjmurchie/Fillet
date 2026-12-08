"""Stage 1b, offscreen Qt: the Simulation page's grading block (now / blind, the NT index status, the moved rows), the checker block
(worker thread, resolved fraction, read-name preview), the wizard-wide Validation panel and Save/launch blocking, and write on Next."""
from __future__ import annotations

import gzip
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QMessageBox  # noqa: E402

from fillet.gui.launch_wizard.page_simulation import MANIFEST_OPTION, SimulationPage  # noqa: E402
from fillet.gui.launch_wizard.window import KEY_TO_ID, FilletLaunchWizard  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import drafts  # noqa: E402
from fillet.wizard import emit  # noqa: E402
from fillet.wizard import simgrade as sg  # noqa: E402
from fillet.wizard import simtable as st  # noqa: E402
from fillet.wizard.profile import load_profile, save_profile  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

SCREENS = os.environ.get("WIZSIM_SCREEN_DIR", "")
PASTE = ("scientific_name\ttaxid\tgroup\taccessions\tread_pairs\tpct_of_library\tdamage\n"
         "Bison bison\t5\ttissue\tNC_012346.1; NC_012347.1\t600000\t60\ton\n"
         "Bison priscus\t6\ttissue\tNC_012348.1\t400000\t40\ton\n")


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def settle(ms: int = 100):
    QTest.qWait(ms)
    assert wait_for_tasks(20)
    QTest.qWait(10)


def fake_files(tmp_path):
    nodes = ("1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\torder\t|\n3\t|\t2\t|\tfamily\t|\n4\t|\t3\t|\tgenus\t|\n5\t|\t4\t|\tspecies\t|\n"
             "6\t|\t4\t|\tspecies\t|\n7\t|\t3\t|\tgenus\t|\n8\t|\t1\t|\tclass\t|\n")
    names = ("1\t|\troot\t|\t\t|\tscientific name\t|\n2\t|\tArtiodactyla\t|\t\t|\tscientific name\t|\n"
             "3\t|\tBovidae\t|\t\t|\tscientific name\t|\n4\t|\tBison\t|\tBison <Bison>\t|\tscientific name\t|\n"
             "5\t|\tBison bison\t|\t\t|\tscientific name\t|\n6\t|\tBison priscus\t|\t\t|\tscientific name\t|\n"
             "7\t|\tBos\t|\t\t|\tscientific name\t|\n8\t|\tMammalia\t|\t\t|\tscientific name\t|\n")
    (tmp_path / "nodes.dmp").write_text(nodes)
    (tmp_path / "names.dmp").write_text(names)
    return str(tmp_path / "nodes.dmp"), str(tmp_path / "names.dmp")


def make_page(tmp_path, *, name="simrun", **options):
    state = WizardState(workflow="batch", name=name)
    state.options["simulation"] = True
    state.options["nodes"], state.options["names"] = fake_files(tmp_path)
    for k, v in options.items():
        state.options[k.replace("_", "-")] = v
    page = SimulationPage()
    page.set_state(state)
    page.ensure_index()
    settle()
    return page, state


def shot(widget, name):
    if SCREENS:
        QTest.qWait(250)
        os.makedirs(SCREENS, exist_ok=True)
        widget.grab().save(os.path.join(SCREENS, name))


def write_index(tmp_path, mapping):
    path = tmp_path / "nt_accession_index.tsv.gz"
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        for acc, taxid in mapping.items():
            fh.write("%s\t%s\t1000\ttitle\n" % (acc, taxid))
    return str(path)


def write_fastq(path, names):
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        for n in names:
            fh.write("@%s\nACGT\n+\nIIII\n" % n)
    return str(path)


# ------------------------------------------------------------------------------------------ block 3: grading

def test_grading_defaults_to_now_and_the_blind_choice_persists_in_the_profile(tmp_path):
    page, state = make_page(tmp_path)
    assert page.grading() == sg.GRADING_NOW and page.grade_now_radio.isChecked() and page.blind_box.isHidden()
    assert "grading" not in state.simulation
    page.paste_rows(PASTE)
    page.grade_blind_radio.setChecked(True)
    assert page.grading() == sg.GRADING_BLIND and state.simulation["grading"] == "blind" and not page.blind_box.isHidden()
    path = str(tmp_path / "simrun.fillet_run.toml")
    save_profile(state, path)
    loaded = load_profile(path)
    page2 = SimulationPage()
    page2.set_state(loaded)
    assert page2.grading() == sg.GRADING_BLIND and page2.grade_blind_radio.isChecked()
    page2.grade_now_radio.setChecked(True)
    assert "grading" not in loaded.simulation
    page2.close()
    page.close()


def test_blind_choice_survives_a_draft_round_trip(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.grade_blind_radio.setChecked(True)
    payload = drafts.prepare_state(state)
    restored, _sheet, _fossil = drafts.restore_state(drafts.DraftData(payload["profile_text"], None, None, {}))
    page2 = SimulationPage()
    page2.set_state(restored)
    assert page2.grading() == sg.GRADING_BLIND
    page2.close()
    page.close()


def test_blind_shows_the_exact_command_and_writes_it_next_to_the_manifest(tmp_path):
    index = write_index(tmp_path, {"NC_012346.1": "5"})
    page, state = make_page(tmp_path, simulation_nt_index=index, simulation_min_resolution_fraction=0.8, simulation_strict=True)
    page.paste_rows(PASTE)
    page.grade_blind_radio.setChecked(True)
    page.folder_field.set_path(str(tmp_path), emit=True)
    assert page.write_files()
    expected = sg.score_command(state)
    assert page.blind_command_edit.text() == expected
    for token in ("fillet score-simulation LIBRARY.fillet", "--manifest", "--nt-index", "--min-resolution-fraction 0.8", "--strict", "--nodes"):
        assert token in expected
    cmd_file = tmp_path / "simrun_grade_later.txt"
    assert page.command_file == str(cmd_file) and expected in cmd_file.read_text(encoding="utf-8")
    assert "Simulation Explorer" in cmd_file.read_text(encoding="utf-8") and str(cmd_file) in page.blind_file_label.text()
    assert str(cmd_file) in page.write_message
    # the run itself is made without any grading option; the manifest is still written
    assert not [t for t in emit.build_invocation(state, folder=str(tmp_path)).argv if t.startswith("--simulation")]
    assert os.path.isfile(state.options[MANIFEST_OPTION])
    page.copy_blind_command()
    assert QApplication.clipboard().text() == expected
    page.close()


def test_switching_back_to_now_restores_the_grading_options_in_the_command(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.folder_field.set_path(str(tmp_path), emit=True)
    page.write_files()
    page.grade_blind_radio.setChecked(True)
    assert "--simulation" not in emit.build_invocation(state, folder=str(tmp_path)).argv
    page.grade_now_radio.setChecked(True)
    assert "--simulation" in emit.build_invocation(state, folder=str(tmp_path)).argv
    page.close()


def test_changing_a_grading_setting_rewrites_the_blind_command_file(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.folder_field.set_path(str(tmp_path), emit=True)
    page.grade_blind_radio.setChecked(True)
    page.write_files()
    state.set_option("simulation-min-resolution-fraction", 0.7)
    page._grading_inputs_changed()
    page.flush()
    assert "--min-resolution-fraction 0.7" in (tmp_path / "simrun_grade_later.txt").read_text(encoding="utf-8")
    page.close()


# ------------------------------------------------------------------------------------------ the moved rows

def test_grading_rows_are_the_catalogue_rows_with_the_same_option_ids(tmp_path):
    page, state = make_page(tmp_path)
    assert set(page.row_ids()) == {"simulation-nt-index", "simulation-min-resolution-fraction", "simulation-strict"}
    for oid in page.row_ids():
        assert page.row(oid).record.id == oid and oid in page.field_ids()
    # editing a row writes the state under the same id (the command order is the catalogue's, not the page's)
    page.row("simulation-strict").set_state(state, state.defaults())
    state.set_option("simulation-strict", True)
    page.refresh_rows()
    argv = emit.build_invocation(state, folder=str(tmp_path)).argv
    assert "--simulation-strict" in argv
    page.close()


def test_samples_page_keeps_only_the_checkbox_manifest_and_metadata():
    from fillet.gui.launch_wizard.page_samples import SamplesPage
    page = SamplesPage()
    assert set(page._sim_fields) == {"simulation-ground-truth-manifest", "simulation-metadata"}
    assert not hasattr(page, "sim_fraction") and "simulation" in page.field_ids()
    assert "Simulation step" in page.sim_more_note.text()
    page.close()


def test_moving_the_controls_leaves_the_emitted_command_unchanged(tmp_path):
    """Same option values, same argv, whichever page set them (golden order is the catalogue's)."""
    a = WizardState(workflow="batch", name="g")
    b = WizardState(workflow="batch", name="g")
    for state in (a, b):
        state.set_option("simulation", True)
    a.set_option("simulation-nt-index", "/i.tsv.gz")
    a.set_option("simulation-min-resolution-fraction", 0.8)
    b.set_option("simulation-min-resolution-fraction", 0.8)
    b.set_option("simulation-nt-index", "/i.tsv.gz")
    argv = emit.build_invocation(a, folder=str(tmp_path)).argv
    assert argv == emit.build_invocation(b, folder=str(tmp_path)).argv           # the order is the catalogue's, not the setting order
    assert "--simulation-nt-index" in argv and "--simulation-min-resolution-fraction" in argv


# ------------------------------------------------------------------------------------------ NT index status and jump

def test_nt_index_status_line_and_the_use_found_index_button(tmp_path):
    nt = tmp_path / "nt"
    nt.mkdir()
    page, state = make_page(tmp_path, blast_db_dir=str(nt))
    assert page.nt_status.kind == "not-built" and "Not built" in page.nt_status_label.text() and page.use_index_button.isHidden()
    (nt / sg.NT_INDEX_NAME).write_bytes(b"x" * 4096)
    page.set_state(state)
    assert page.nt_status.kind == "found-unset" and not page.use_index_button.isHidden() and "4.0 KB" in page.nt_status_label.text()
    assert page.use_found_index() is True
    assert state.options["simulation-nt-index"] == str(nt / sg.NT_INDEX_NAME)
    assert page.nt_status.kind == "set-found" and page.nt_status_label.text().startswith("NT accession index. Found: ")
    state.options["simulation-nt-index"] = str(tmp_path / "gone.tsv.gz")
    page.set_state(state)
    assert page.nt_status.kind == "set-missing" and "Not found" in page.nt_status_label.text()
    page.close()


def test_the_databases_button_jumps_to_the_databases_step(tmp_path):
    win = FilletLaunchWizard(WizardState(workflow="batch", name="x"), validate_fn=lambda s, tiers=(), **k: __import__("fillet.wizard.issues", fromlist=["x"]).make_report([], tiers))
    try:
        win.state.options["simulation"] = True
        win._on_state_changed("simulation")
        win.show()
        settle()
        assert win.jump_to(KEY_TO_ID["simulation"])
        page = win.pages[KEY_TO_ID["simulation"]]
        assert page.go_to_databases() is True and win.currentId() == KEY_TO_ID["databases"]
    finally:
        win.close_forced()


# ------------------------------------------------------------------------------------------ block 4: the checker

def run_check(page):
    assert page.check() is True
    assert page.check_running() and not page.check_button.isEnabled()
    settle(200)
    assert not page.check_running() and page.check_button.isEnabled()


def test_check_runs_in_a_worker_and_reports_the_resolved_fraction_per_library(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows("library_id\tname\ttaxid\taccessions\nlibA\tBison bison\t5\tNC_1.1\nlibB\tBison priscus\t6\tNC_2.1; NC_3.1\n"
                    "libB\tGhost taxon\t999\tNC_4.1\n")
    assert page.check_label.text() == ""
    assert page.check() is True
    assert page.check_progress.isVisibleTo(page) and page.check() is False                     # one check at a time
    settle(200)
    assert page.check_result is not None and not page.check_progress.isVisibleTo(page)
    by = {l.library: l for l in page.check_result.libraries}
    assert (by["libA"].resolved, by["libA"].accessions) == (1, 1) and (by["libB"].resolved, by["libB"].accessions) == (2, 3)
    assert "libB: 2 of 3 accessions resolve" in page.check_text and "Unresolved: NC_4.1" in page.check_label.text()
    assert page.check_label.property("role") == "warn"          # 2 of 3 resolve: above the minimum fraction, so the run still grades
    roles = {l.text().split(":")[0]: l.property("role") for l in page.check_line_labels}
    assert roles["OK libA"] == "ok" and roles["! libB"] == "warn"
    page.close()


def test_check_lines_are_coloured_by_severity_ok_is_never_red(tmp_path):
    index = write_index(tmp_path, {"NC_012346.1": "5", "NC_012347.1": "5", "NC_012348.1": "6"})
    page, state = make_page(tmp_path, simulation_nt_index=index)
    page.paste_rows(PASTE)
    run_check(page)
    labels = {l.text(): l.property("role") for l in page.check_line_labels}
    ok_line = [t for t in labels if t.startswith("OK all libraries")]
    assert ok_line and labels[ok_line[0]] == "ok" and "3 of 3 accessions resolve" in ok_line[0]
    assert "error" not in labels.values() and "warn" not in labels.values()
    assert page.check_label.property("role") == "ok"
    page.close()


def test_strict_makes_an_unresolved_accession_red_and_a_missing_one_below_the_fraction_is_red_anyway(tmp_path):
    page, state = make_page(tmp_path, simulation_strict=True)
    page.paste_rows("library_id\tname\ttaxid\taccessions\nlibA\tBison bison\t5\tNC_1.1\nlibB\tBison priscus\t6\tNC_2.1; NC_3.1\n"
                    "libB\tGhost taxon\t999\tNC_4.1\n")
    run_check(page)
    assert page.check_label.property("role") == "error"
    roles = {l.text().split(":")[0]: l.property("role") for l in page.check_line_labels}
    assert roles["x libB"] == "error" and roles["OK libA"] == "ok"                 # F11: strict turns "!" into "x", not only the colour
    page.close()


def test_check_uses_the_nt_index_and_says_it_did(tmp_path):
    index = write_index(tmp_path, {"NC_012346.1": "5", "NC_012347.1": "5", "NC_012348.1": "6"})
    page, state = make_page(tmp_path, simulation_nt_index=index)
    page.paste_rows(PASTE)
    run_check(page)
    r = page.check_result
    assert r.used_index and r.index_known == 3 and r.fraction == 1.0 and r.ok
    assert "NT accession index used: %s. It knows 3 of 3 accessions" % index in page.check_text
    assert page.check_label.property("role") != "error"
    page.close()


def test_check_previews_read_names_per_library_in_the_same_worker(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    good = write_fastq(tmp_path / "good.fq.gz", ["NC_012346.1:-:%d:%d:5e-1/1" % (i, i + 40) for i in range(30)])
    assert page.set_reads_file("", good)
    run_check(page)
    assert len(page.previews) == 1 and page.previews[0].n_reads == 30 and page.previews[0].fraction_in_table == 1.0
    assert "100% of the first 30 read names" in page.check_text
    bad = write_fastq(tmp_path / "bad.fq.gz", ["NC_555555.1:-:1:2:3/1"] * 4 + ["NC_012346.1:-:1:2:3/1"])
    page.set_reads_file("", bad)
    run_check(page)
    assert page.previews[0].fraction_in_table == 0.2 and "Not in the table: NC_555555.1" in page.check_text
    assert page.check_label.property("role") == "error"
    page.close()


def test_reads_rows_follow_the_libraries_of_the_sample_sheet(tmp_path):
    page, state = make_page(tmp_path)
    assert list(page._reads_fields) == [""]
    page._model.libraries = ["a", "b"]
    page._rebuild_reads_rows()
    assert list(page._reads_fields) == ["a", "b"]
    page.set_reads_file("b", "/x/b.fq.gz")
    page._model.libraries = ["a", "b", "c"]
    page._rebuild_reads_rows()
    assert list(page._reads_fields) == ["a", "b", "c"] and page.reads_files() == {"b": "/x/b.fq.gz"}
    page.close()


def test_check_with_an_empty_table_does_not_start(tmp_path):
    page, _state = make_page(tmp_path)
    assert page.check() is False and "empty" in page.check_label.text()
    page.close()


def test_check_failure_is_shown_not_raised(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    broken = tmp_path / "broken.gz"
    broken.write_bytes(b"not gzip")
    state.options["simulation-nt-index"] = str(broken)
    page.set_state(state)
    run_check(page)
    assert "Could not check" in page.check_text
    page.close()


# ------------------------------------------------------------------------------------------ the wizard-wide validation panel

def real_window(tmp_path, **options):
    state = WizardState(workflow="batch", name="simrun")
    state.options["simulation"] = True
    state.options["nodes"], state.options["names"] = fake_files(tmp_path)
    state.options.update({k.replace("_", "-"): v for k, v in options.items()})
    win = FilletLaunchWizard(state)
    win.resize(1280, 800)
    win.show()
    settle()
    return win


def validated(win):
    win.runner.run_now()
    assert win.runner.wait_idle(30)
    settle()


def test_table_errors_show_in_the_validation_panel_and_block_launch(tmp_path):
    win = real_window(tmp_path)
    try:
        assert win.jump_to(KEY_TO_ID["simulation"])
        page = win.pages[KEY_TO_ID["simulation"]]
        page.paste_rows("name\ttaxid\taccessions\nBison bison\tabc\tNC_1.1\nBison priscus\t6\tNC_2.1\n")
        validated(win)
        items = win.stepper.validation.items()
        sim_items = [i for i in items if i[0] == "simulation"]
        assert sim_items and sim_items[0][1] == "sheet" and sim_items[0][2] == 0
        assert "error" in win.stepper.validation.summary() and "no problems" not in win.stepper.validation.summary()
        assert win.stepper.state_of(KEY_TO_ID["simulation"]) == "error"
        assert not win.report.ok and any(i.code == "SIM_TABLE_ERROR" for i in win.report.issues)
        launch = win.pages[KEY_TO_ID["launch"]]
        launch.set_state(win.state)
        assert "Fix the" in launch.run_block_reason()
        # clicking the entry opens the Simulation step and puts the focus on the table
        win.jump_to(KEY_TO_ID["welcome"])
        idx = [n for n, i in enumerate(win.stepper.validation.items()) if i[0] == "simulation"][0]
        win.stepper.validation.activate(idx)
        assert win.currentId() == KEY_TO_ID["simulation"]
        shot(win, "simulation_1b_validation_error.png")
        # fixing the table clears the error
        page.clear_table(confirm=False)
        page.paste_rows("name\ttaxid\taccessions\nBison bison\t5\tNC_1.1\n")
        validated(win)
        assert not any(i.severity == "error" and i.page == "simulation" for i in win.report.issues)
    finally:
        win.close_forced()


def test_table_warnings_show_in_the_panel(tmp_path):
    win = real_window(tmp_path)
    try:
        assert win.jump_to(KEY_TO_ID["simulation"])
        page = win.pages[KEY_TO_ID["simulation"]]
        page.paste_rows("name\ttaxid\taccessions\nBison bison\t5\t\n")                 # no accession: a warning
        validated(win)
        sim = [i for i in win.report.issues if i.page == "simulation"]
        assert sim and all(i.severity == "warning" for i in sim if i.code == "SIM_TABLE_WARNING")
        assert any(i[0] == "simulation" for i in win.stepper.validation.items())
        assert "warning" in win.stepper.validation.summary()
    finally:
        win.close_forced()


def test_review_page_lists_the_blind_command(tmp_path):
    win = real_window(tmp_path)
    try:
        assert win.jump_to(KEY_TO_ID["simulation"])
        page = win.pages[KEY_TO_ID["simulation"]]
        page.paste_rows(PASTE)
        page.folder_field.set_path(str(tmp_path), emit=True)           # a folder: leaving the page writes silently, no dialog
        page.grade_blind_radio.setChecked(True)
        assert win.jump_to(KEY_TO_ID["review"])
        review = win.pages[KEY_TO_ID["review"]]
        assert "BLIND" in review.summary_text and "fillet score-simulation LIBRARY.fillet" in review.summary_text
        assert "Simulation Explorer" in review.summary_text
        shot(review, "simulation_1b_review_blind.png")
    finally:
        win.close_forced()


# ------------------------------------------------------------------------------------------ write on Next and on Save

def test_next_writes_silently_when_a_folder_is_set_and_there_are_no_errors(tmp_path, monkeypatch):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.folder_field.set_path(str(tmp_path), emit=True)
    assert MANIFEST_OPTION not in state.options
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: (_ for _ in ()).throw(AssertionError("asked"))))
    assert page.validatePage() is True
    assert os.path.isfile(state.options[MANIFEST_OPTION]) and os.path.isfile(state.simulation["design_table"])
    page.close()


def test_next_still_asks_without_a_folder_and_still_stops_on_errors(tmp_path, monkeypatch):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.folder_field.set_path("", emit=True)
    asked = []
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: asked.append(1) or QMessageBox.StandardButton.Cancel))
    assert page.validatePage() is False and asked
    page.folder_field.set_path(str(tmp_path), emit=True)
    page.paste_rows("name\ttaxid\taccessions\nBison bison\tabc\tNC_9.1\n")
    asked.clear()
    assert page.validatePage() is False and not asked and "Fix the errors" in page.write_message
    assert MANIFEST_OPTION not in state.options
    page.close()


def test_save_writes_the_files_first_without_asking(tmp_path, monkeypatch):
    win = real_window(tmp_path)
    try:
        assert win.jump_to(KEY_TO_ID["simulation"])
        page = win.pages[KEY_TO_ID["simulation"]]
        page.paste_rows(PASTE)
        page.folder_field.set_path(str(tmp_path), emit=True)
        assert MANIFEST_OPTION not in win.state.options
        monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: (_ for _ in ()).throw(AssertionError("asked"))))
        out = tmp_path / "saved"
        out.mkdir()
        assert win.save_to(str(out))
        assert os.path.isfile(win.state.options[MANIFEST_OPTION])
        text = [p for p in os.listdir(out) if p.endswith(".fillet_run.toml")]
        assert text and MANIFEST_OPTION in (out / text[0]).read_text(encoding="utf-8")
    finally:
        win.close_forced()


def test_flush_for_save_does_nothing_with_errors_or_no_folder(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.folder_field.set_path("", emit=True)
    assert page.flush_for_save() is False
    page.folder_field.set_path(str(tmp_path), emit=True)
    page.paste_rows("name\ttaxid\taccessions\nX\tabc\tNC_9.1\n")
    assert page.flush_for_save() is False and MANIFEST_OPTION not in state.options
    page.close()


# ------------------------------------------------------------------------------------------ routing from the search

def test_search_hit_for_the_nt_index_opens_the_simulation_page(tmp_path):
    win = real_window(tmp_path)
    try:
        hits = {h.id: h.page for h in win.search_hits("simulation NT index")} if hasattr(win, "search_hits") else {}
        if not hits:
            from fillet.wizard import settingsearch
            hits = {h.id: h.page for h in settingsearch.search("simulation NT index", "batch", pages=list(win._searchable_pages()), limit=30)}
        assert hits["simulation-nt-index"] == "simulation"
        assert win.go_to_setting("simulation", "simulation-nt-index") is True and win.currentId() == KEY_TO_ID["simulation"]
        resolution = {h.id: h.page for h in __import__("fillet.wizard.settingsearch", fromlist=["x"]).search(
            "resolution", "batch", pages=list(win._searchable_pages()), limit=30)}
        assert resolution["simulation-min-resolution-fraction"] == "simulation"
    finally:
        win.close_forced()


# ------------------------------------------------------------------------------------------ fix review (2026-12-02)

def test_f3_a_blind_page_saves_no_simulation_option_in_the_option_tables_and_reopens_the_same(tmp_path):
    import tomllib
    page, state = make_page(tmp_path, simulation_min_resolution_fraction=0.8, simulation_strict=True)
    page.paste_rows(PASTE)
    page.folder_field.set_path(str(tmp_path), emit=True)
    page.write_files()
    page.grade_blind_radio.setChecked(True)
    path = str(tmp_path / "simrun.fillet_run.toml")
    text = save_profile(state, path)
    raw = tomllib.loads(text)
    for table in ("inputs", "options", "outputs", "compute", "databases"):
        assert not [k for k in raw.get(table, {}) if k.startswith("simulation")], table
    assert raw["simulation"]["blind_options"]["simulation-strict"] is True
    loaded = load_profile(path)
    page2 = SimulationPage()
    page2.set_state(loaded)
    assert page2.grading() == sg.GRADING_BLIND
    assert loaded.options["simulation-strict"] is True and loaded.options["simulation-min-resolution-fraction"] == 0.8
    assert sg.score_command(loaded) == sg.score_command(state)
    page2.close()
    page.close()


def test_f1_reads_files_chosen_in_the_checker_block_put_query_fasta_in_the_recorded_command(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.grade_blind_radio.setChecked(True)
    assert "--query-fasta" not in page.blind_command_edit.text()
    good = write_fastq(tmp_path / "good.fq.gz", ["NC_012346.1:-:1:41:5e-1/1"])
    assert page.set_reads_file("", good)
    assert state.simulation["reads"]["001"]["path"] == good
    assert "--query-fasta QUERY_FASTA" in page.blind_command_edit.text() and good not in page.blind_command_edit.text()
    page.set_reads_file("", "")
    assert "reads" not in state.simulation and "--query-fasta" not in page.blind_command_edit.text()
    page.close()


def test_f1_f2_the_page_text_says_what_blind_does_and_does_not_protect(tmp_path):
    page, state = make_page(tmp_path)
    page.grade_blind_radio.setChecked(True)
    note = page.grading_note.text()
    assert "does not read or apply the truth" in note and "read names carry the accession" in note
    assert "approximate" in note and "not comparable" in note and "into the library's .fillet file" in note
    assert "nothing in its output gives it away" not in note
    assert "does not receive --simulation-strict" in page.strict_note.text()
    page.grade_now_radio.setChecked(True)
    assert "resolved fraction is below" in page.strict_note.text()                        # F9: strict also fails a low resolution fraction
    page.close()


def test_f10_the_checker_does_not_use_an_index_the_run_will_not_use(tmp_path):
    nt = tmp_path / "nt"
    nt.mkdir()
    index = tmp_path / "nt" / sg.NT_INDEX_NAME
    with gzip.open(index, "wt", encoding="utf-8") as fh:
        fh.write("NC_012346.1\t5\t1000\ttitle\n")
    page, state = make_page(tmp_path, blast_db_dir=str(nt))
    page.paste_rows(PASTE)
    run_check(page)
    assert not page.check_result.used_index and page.check_result.unused_index == str(index)
    assert "not set for grading" in page.check_text
    page.close()


def test_f10_the_engine_taxonomy_is_loaded_once_and_reused_by_later_checks(tmp_path):
    import fillet.gui.launch_wizard.page_simulation as ps
    from unittest.mock import patch
    from fillet.taxonomy import Taxonomy
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    ps._ENGINE_TAXONOMY.clear()
    page.index = None                                                         # the page's own index is not the real class
    real = Taxonomy.from_ncbi
    calls = []

    def counting(*a, **k):
        calls.append(1)
        return real(*a, **k)

    with patch.object(Taxonomy, "from_ncbi", staticmethod(counting)):
        run_check(page)
        run_check(page)
    assert len(calls) <= 1
    page.close()


def test_f11_the_jump_buttons_scroll_to_a_block_and_block_five_starts_closed(tmp_path):
    page, state = make_page(tmp_path)
    assert sorted(page.jump_buttons) == [1, 2, 3, 4, 5] and not page.meta_expanded()
    for n in range(1, 6):
        assert page.block_box(n) is not None and page.jump_to_block(n)
    assert page.meta_expanded() and page.jump_to_block(9) is False
    page.close()


def test_the_compute_page_has_no_simulation_section_for_a_simulated_run():
    from fillet.gui.launch_wizard.page_compute import ComputePage
    from fillet.gui.launch_wizard.widgets.section import CollapsibleSection
    page = ComputePage()
    state = WizardState(workflow="batch", name="c")
    state.options["simulation"] = True
    page.set_state(state)
    assert not [oid for oid in page._row_map if oid.startswith("simulation")]
    assert not [w for w in page.findChildren(CollapsibleSection) if "imulation" in str(w.property("section_id") or w.objectName() or "")]
    page.close()
