"""The Simulation page: registration and stepper skip logic, the truth table (add, paste, load, remove, clear, look up),
inline checks, the files it writes (read back with the engine's own manifest reader), and the profile and draft round trip."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QMessageBox  # noqa: E402

from fillet import simulation  # noqa: E402
from fillet.gui.launch_wizard.page_simulation import MANIFEST_OPTION, SimulationPage  # noqa: E402
from fillet.gui.launch_wizard.window import KEY_TO_ID, PAGE_ORDER, PAGE_SPECS, FilletLaunchWizard  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import drafts  # noqa: E402
from fillet.wizard import fossiltable as ft  # noqa: E402
from fillet.wizard import simtable as st  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.profile import load_profile, render_profile, save_profile  # noqa: E402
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
    assert wait_for_tasks(10)
    QTest.qWait(10)


def fake_files(tmp_path):
    nodes = ("1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\torder\t|\n3\t|\t2\t|\tfamily\t|\n4\t|\t3\t|\tgenus\t|\n5\t|\t4\t|\tspecies\t|\n"
             "6\t|\t4\t|\tspecies\t|\n7\t|\t3\t|\tgenus\t|\n8\t|\t1\t|\tclass\t|\n")
    names = ("1\t|\troot\t|\t\t|\tscientific name\t|\n2\t|\tArtiodactyla\t|\t\t|\tscientific name\t|\n"
             "3\t|\tBovidae\t|\t\t|\tscientific name\t|\n4\t|\tBison\t|\tBison <Bison>\t|\tscientific name\t|\n"
             "5\t|\tBison bison\t|\t\t|\tscientific name\t|\n5\t|\tAmerican bison\t|\t\t|\tcommon name\t|\n"
             "6\t|\tBison priscus\t|\t\t|\tscientific name\t|\n7\t|\tBos\t|\t\t|\tscientific name\t|\n"
             "8\t|\tMammalia\t|\t\t|\tscientific name\t|\n")
    (tmp_path / "nodes.dmp").write_text(nodes)
    (tmp_path / "names.dmp").write_text(names)
    return str(tmp_path / "nodes.dmp"), str(tmp_path / "names.dmp")


def make_page(tmp_path, *, taxonomy=True, simulation=True, name="simrun"):
    state = WizardState(workflow="batch", name=name)
    if simulation:
        state.options["simulation"] = True
    if taxonomy:
        state.options["nodes"], state.options["names"] = fake_files(tmp_path)
    page = SimulationPage()
    page.set_state(state)
    if taxonomy:
        page.ensure_index()
        settle()
    return page, state


def rows_of(page):
    sheet = page.sheet()
    return [dict(zip(sheet.columns, r)) for r in sheet.rows]


def shot(widget, name):
    if SCREENS:
        QTest.qWait(250)
        os.makedirs(SCREENS, exist_ok=True)
        widget.grab().save(os.path.join(SCREENS, name))


# ------------------------------------------------------------------------------------------ registration and stepper

def test_page_is_registered_as_id_15_with_a_string_key_right_after_samples():
    spec = next(s for s in PAGE_SPECS if s[1] == "simulation")
    assert spec[0] == 15 and spec[2] == "Simulation" and spec[5] == ("batch", "metagenome", "classify")
    keys = [s[1] for s in PAGE_SPECS]
    assert keys.index("simulation") == keys.index("samples") + 1
    assert KEY_TO_ID["simulation"] == 15 and sorted(PAGE_ORDER) == list(range(16)) and len(set(PAGE_ORDER)) == 16


def window(state):
    win = FilletLaunchWizard(state, validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
    win.resize(1280, 800)
    return win


@pytest.mark.parametrize("workflow", ["batch", "metagenome", "classify"])
def test_page_is_skipped_until_the_samples_page_says_simulated(workflow):
    win = window(WizardState(workflow=workflow, name="x"))
    try:
        sim = KEY_TO_ID["simulation"]
        assert sim not in win.page_order() and sim not in win.stepper.step_ids()
        win.state.options["simulation"] = True
        win._on_state_changed("simulation")
        assert sim in win.page_order() and sim in win.stepper.step_ids()
        order = win.page_order()
        assert order[order.index(KEY_TO_ID["samples"]) + 1] == sim                       # right after Samples
        assert win.next_id_after(KEY_TO_ID["samples"]) == sim
        win.state.options.pop("simulation")
        win._on_state_changed("simulation")
        assert sim not in win.stepper.step_ids() and win.next_id_after(KEY_TO_ID["samples"]) != sim
    finally:
        win.close_forced()


@pytest.mark.parametrize("workflow", ["prepare-databases", "prepare-site"])
def test_page_never_shows_in_the_set_up_workflows(workflow):
    state = WizardState(workflow=workflow, name="x")
    state.options["simulation"] = True
    win = window(state)
    try:
        assert KEY_TO_ID["simulation"] not in win.page_order()
    finally:
        win.close_forced()


def test_ticking_the_samples_checkbox_shows_the_page_in_the_stepper(tmp_path):
    win = window(WizardState(workflow="batch", name="x"))
    try:
        samples = win.pages[KEY_TO_ID["samples"]]
        win.show()
        settle()
        assert win.jump_to(KEY_TO_ID["samples"])
        samples.sim_check.setChecked(True)
        settle()
        assert KEY_TO_ID["simulation"] in win.stepper.step_ids()
        win.next()
        assert win.currentId() == KEY_TO_ID["simulation"]
        win.back()
        samples.sim_check.setChecked(False)
        settle()
        assert KEY_TO_ID["simulation"] not in win.stepper.step_ids()
    finally:
        win.close_forced()


def test_the_page_has_help_text_a_manual_page_and_control_tips():
    from fillet.wizard import helpcore
    assert "simulation" in helpcore.page_topics() and "ground-truth manifest" in helpcore.page_markdown("simulation")
    from fillet import manual
    assert manual.has_page("wizard.simulation")


# ------------------------------------------------------------------------------------------ the table

def test_page_starts_empty_with_the_standard_columns(tmp_path):
    page, _state = make_page(tmp_path)
    assert page.sheet().columns == list(st.COLUMNS) and page.sheet().rows == []
    assert "No taxa yet" in page.status.text()
    assert not page.write_button.isEnabled()
    shot(page, "simulation_page_empty.png")
    page.close()


def test_add_a_taxon_with_the_lookup_fills_name_and_taxid(tmp_path):
    page, _state = make_page(tmp_path)
    hits = page.lookup("bison b")
    assert [h.name for h in hits][:1] == ["Bison bison"]
    page.choose_hit(hits[0])
    assert page.add_current() == [0]
    assert rows_of(page)[0]["scientific_name"] == "Bison bison" and rows_of(page)[0]["taxid"] == "5"
    assert page.taxon_edit.text() == ""
    page.close()


def test_add_by_typed_taxid_and_unknown_name(tmp_path):
    page, _state = make_page(tmp_path)
    page.taxon_edit.setText("6")
    page.add_current()
    page.taxon_edit.setText("Mystery species")
    page.add_current()
    rows = rows_of(page)
    assert rows[0]["taxid"] == "6" and rows[1]["scientific_name"] == "Mystery species"
    assert "not found in the taxonomy" in page.note
    page.close()


def test_paste_rows_appends_and_replaces_the_empty_placeholder_rows(tmp_path):
    page, _state = make_page(tmp_path)
    page.add_row()
    assert page.paste_rows(PASTE) == 2
    assert [r["scientific_name"] for r in rows_of(page)] == ["Bison bison", "Bison priscus"]
    assert page.paste_rows(PASTE) == 2 and len(page.sheet().rows) == 4
    assert page.paste_rows("   ") == 0 and "nothing to read" in page.note.lower()
    page.close()


def test_paste_from_the_clipboard(tmp_path):
    page, _state = make_page(tmp_path)
    QApplication.clipboard().setText(PASTE)
    assert page.paste_rows() == 2
    page.close()


def test_load_a_final_v1_style_manifest_and_a_design_table(tmp_path):
    page, _state = make_page(tmp_path)
    manifest = tmp_path / "ground_truth_manifest.csv"
    manifest.write_text("accession,spp,sim_tax_path,taxid\nNC_1.1,Bison bison,x;,5\nNC_2.1,Bison bison,x;,5\nNC_3.1,Bison priscus,x;,6\n")
    assert page.load_file(str(manifest), replace=True)
    assert [(r["scientific_name"], r["taxid"], r["accessions"]) for r in rows_of(page)] == [
        ("Bison bison", "5", "NC_1.1; NC_2.1"), ("Bison priscus", "6", "NC_3.1")]
    assert "merged" in page.note
    result = st.write_files(page.sheet(), str(tmp_path), "x")
    assert page.load_file(result["design"], replace=True) and len(rows_of(page)) == 2
    bad = tmp_path / "bad.tsv"
    bad.write_text("foo\tbar\n1\t2\n")
    assert page.load_file(str(bad), replace=True) is False and "no header line" in page.note
    page.close()


def test_load_asks_before_replacing_a_table_with_taxa(tmp_path, monkeypatch):
    page, _state = make_page(tmp_path)
    page.paste_rows(PASTE)
    path = tmp_path / "m.csv"
    path.write_text("accession,spp,taxid\nNC_9.1,Bos taurus,9913\n")
    asked = []
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: asked.append(a[1]) or QMessageBox.StandardButton.No))
    assert page.load_file(str(path)) is False and asked and len(rows_of(page)) == 2
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.StandardButton.Yes))
    assert page.load_file(str(path)) is True and [r["scientific_name"] for r in rows_of(page)] == ["Bos taurus"]
    page.close()


def test_load_the_manifest_the_samples_page_names(tmp_path):
    page, state = make_page(tmp_path)
    path = tmp_path / "m.csv"
    path.write_text("accession,spp,taxid\nNC_9.1,Bos taurus,9913\n")
    state.options[MANIFEST_OPTION] = str(path)
    page.set_state(state)
    assert not page.samples_manifest_button.isHidden()
    assert page.load_samples_manifest() and rows_of(page)[0]["taxid"] == "9913"
    page.close()


def test_add_remove_clear_and_undo(tmp_path):
    page, _state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.table.select_block(0, 0, 1, 1)
    assert page.delete_rows() == 1 and len(page.sheet().rows) == 1
    assert page.undo() and len(page.sheet().rows) == 2
    assert page.clear_table(confirm=False) and page.sheet().rows == []
    assert page.undo() and len(page.sheet().rows) == 2
    page.add_row()
    assert len(page.sheet().rows) == 3 and st.row_is_blank(page.sheet().rows[2])
    page.close()


def test_editing_a_cell_goes_through_the_model_and_the_state(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.model().setData(page.model().index(0, 3), "environmental")
    assert rows_of(page)[0]["group"] == "environmental"
    assert state.simulation["taxa"]["001"]["group"] == "environmental"
    from fillet.gui.launch_wizard.widgets.sample_table import ROLE_CHOICES, ROLE_COLUMN_KIND
    assert page.model().data(page.model().index(0, 3), ROLE_COLUMN_KIND) == "choice"
    assert "tissue" in page.model().data(page.model().index(0, 3), ROLE_CHOICES)
    assert page.model().data(page.model().index(0, 7), ROLE_CHOICES) == ["on", "off"]
    page.close()


def test_look_up_taxa_fills_missing_taxids_and_names(tmp_path):
    page, _state = make_page(tmp_path)
    page.paste_rows("scientific_name\ttaxid\taccessions\nAmerican bison\t\tNC_1.1\n\t6\tNC_2.1\nNo such name\t\tNC_3.1\n")
    filled, unresolved = page.lookup_taxa()
    rows = rows_of(page)
    assert filled == 3 and unresolved == 1
    assert (rows[0]["scientific_name"], rows[0]["taxid"]) == ("Bison bison", "5")          # a common name becomes the scientific name
    assert (rows[1]["scientific_name"], rows[1]["taxid"]) == ("Bison priscus", "6")
    assert rows[2]["taxid"] == ""
    assert page.undo() and rows_of(page)[0]["taxid"] == ""                                  # one undo step
    page.close()


def test_look_up_runs_when_the_taxonomy_arrives(tmp_path):
    state = WizardState(workflow="batch", name="x")
    state.options["simulation"] = True
    state.options["nodes"], state.options["names"] = fake_files(tmp_path)
    page = SimulationPage()
    page.set_state(state)
    page.paste_rows("name\taccession\nBison bison\tNC_1.1\n")
    assert page.lookup_taxa() == (0, 0) and "not loaded yet" in page.note
    settle(200)
    assert rows_of(page)[0]["taxid"] == "5"
    page.close()


# ------------------------------------------------------------------------------------------ validation shown inline

def test_inline_checks_totals_and_errors(tmp_path):
    page, _state = make_page(tmp_path)
    page.paste_rows(PASTE)
    assert "2 taxa, 3 reference accessions" in page.status.text() and "1,000,000 read pairs" in page.totals_label.text()
    assert "proportions add up to 100%" in page.totals_label.text()
    assert "to check" not in page.status.text() and page.issues_label.text() == ""
    shot(page, "simulation_page_filled.png")

    page.paste_rows("name\ttaxid\taccessions\tpct_of_library\nNot a taxon\t\tNC_777.1\t\nBison priscus\t6\tNC_012346.1\t30\n"
                    "Bison bison\t5\tNC_9.1:bad\t\n\t\tNC_5.1\t\n")
    text = page.issues_label.text()
    assert "not in the loaded NCBI taxonomy" in text                       # unknown name: error
    assert "already used for 5" in text                                    # accession listed for two taxa: error
    assert "is not an accession" in text and "has no taxon" in text
    assert "add up to 130%" in text                                        # proportions: warning with the total
    assert "repeats row 1" in text
    assert "error" in page.status.text() and page.status.property("role") == "error"
    shot(page, "simulation_page_errors.png")
    page.close()


def test_cells_with_problems_are_marked_and_explained(tmp_path):
    page, _state = make_page(tmp_path)
    page.paste_rows("name\ttaxid\taccessions\nNot a taxon\t\tNC_1.1\n")
    model = page.model()
    from fillet.gui.launch_wizard.widgets.sample_table import R_TOOLTIP
    assert "not in the loaded NCBI taxonomy" in model.data(model.index(0, 1), R_TOOLTIP)
    assert model.data(model.index(0, 4), R_TOOLTIP) == "NC_1.1"
    page.close()


def test_without_a_taxonomy_the_page_says_so_and_still_works(tmp_path):
    page, _state = make_page(tmp_path, taxonomy=False)
    page.paste_rows(PASTE)
    assert "No NCBI taxonomy" in page.taxonomy_label.text()
    assert "not checked against the NCBI taxonomy" in page.issues_label.text()
    assert page.problems() and not st.error_count(page.problems())
    page.close()


def test_libraries_of_the_sample_sheet_are_offered_to_the_check(tmp_path):
    from fillet.wizard.emit import Sheet
    win = window(WizardState(workflow="batch", name="x"))
    try:
        win.state.options["simulation"] = True
        win.sheet = Sheet(columns=["library_id", "r1_path"], rows=[["L1", "a"], ["L2", "b"]], edited=False, source=None)
        page = win.pages[KEY_TO_ID["simulation"]]
        page.set_state(win.state)
        page.paste_rows("library_id\tname\taccession\nL1\tA a\tX1.1\nL7\tB b\tX2.1\n")
        assert "library 'L7' is not in the sample sheet" in page.issues_label.text()
        assert "'L1'" not in page.issues_label.text()
    finally:
        win.close_forced()


# ------------------------------------------------------------------------------------------ writing the files

def test_write_files_writes_both_files_and_fills_the_manifest_option(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    out = tmp_path / "out"
    out.mkdir()
    page.folder_field.set_path(str(out), emit=True)
    assert page.write_files()
    manifest = str(out / ("simrun" + st.MANIFEST_SUFFIX))
    design = str(out / ("simrun" + st.DESIGN_SUFFIX))
    assert os.path.isfile(manifest) and os.path.isfile(design)
    assert state.options[MANIFEST_OPTION] == manifest
    assert state.simulation["manifest"] == manifest and state.simulation["design_table"] == design
    # the engine reads it back
    man = simulation.load_ground_truth_manifest(manifest)
    assert man.accessions == ["NC_012346.1", "NC_012347.1", "NC_012348.1"]
    assert man.entries["NC_012347.1"] == ("5", "Bison bison") and man.entries["NC_012348.1"] == ("6", "Bison priscus")
    # and the manifest resolves through the real taxonomy lookup
    from fillet.taxonomy import Taxonomy
    tax = Taxonomy.from_ncbi(state.options["nodes"], state.options["names"], load_synonyms=True)
    assert simulation.resolve_accessions_via_manifest(["NC_012346.1", "NC_012348.1"], man, tax) == {
        "NC_012346.1": "5", "NC_012348.1": "6"}
    # the design table is the full record
    assert open(design).read().splitlines()[0] == "\t".join(st.COLUMNS)
    assert "Written" not in page.write_message and manifest in page.write_message
    shot(page, "simulation_page_written.png")
    page.close()


def test_edits_after_the_first_write_rewrite_the_files(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.folder_field.set_path(str(tmp_path), emit=True)
    page.write_files()
    page.paste_rows("name\ttaxid\taccessions\nBos taurus\t7\tNC_777.1\n")
    page._autosave_timer.stop()
    assert page.flush()
    man = simulation.load_ground_truth_manifest(state.options[MANIFEST_OPTION])
    assert "NC_777.1" in man.accessions
    page.close()


def test_write_is_refused_with_errors_or_without_a_folder_and_names_why(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows("name\taccessions\nNot a taxon\tNC_1.1\n")
    assert page.write_files() is False and "Choose a folder" in page.write_message
    page.folder_field.set_path(str(tmp_path), emit=True)
    assert page.write_files() is False and "Fix the errors" in page.write_message
    assert MANIFEST_OPTION not in state.options
    page.close()


def test_table_without_accessions_writes_only_the_design_and_sets_no_option(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows("name\ttaxid\nBison bison\t5\n")
    page.folder_field.set_path(str(tmp_path), emit=True)
    assert page.write_files()
    assert MANIFEST_OPTION not in state.options and "no manifest" in page.write_message
    assert os.path.isfile(state.simulation["design_table"])
    page.close()


def test_next_stops_on_errors_and_asks_only_when_no_folder_is_set(tmp_path, monkeypatch):
    page, state = make_page(tmp_path)
    assert page.validatePage() is True                                     # an empty table never blocks
    page.paste_rows("name\taccessions\nNot a taxon\tNC_1.1\n")
    assert page.validatePage() is False and "Fix the errors" in page.write_message
    page.clear_table(confirm=False)
    page.paste_rows(PASTE)
    page.folder_field.set_path("", emit=True)                              # no folder: the Save/Discard/Cancel question stays
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.StandardButton.Cancel))
    assert page.validatePage() is False and MANIFEST_OPTION not in state.options
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.StandardButton.Discard))
    assert page.validatePage() is True and MANIFEST_OPTION not in state.options
    page.folder_field.set_path(str(tmp_path), emit=True)                   # folder set and no errors: written silently on Next
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: (_ for _ in ()).throw(AssertionError("asked"))))
    assert page.validatePage() is True and os.path.isfile(state.options[MANIFEST_OPTION])
    assert page.validatePage() is True                                     # written and unchanged: nothing more to do
    page.close()


def test_changing_the_folder_means_the_files_must_be_written_again(tmp_path):
    page, _state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.folder_field.set_path(str(tmp_path), emit=True)
    page.write_files()
    assert page._owned
    other = tmp_path / "other"
    other.mkdir()
    page.folder_field.set_path(str(other), emit=True)
    assert not page._owned and "not written to files yet" in page.status.text()
    page.close()


def test_folder_defaults_to_the_folder_of_the_profile_or_the_named_manifest(tmp_path):
    state = WizardState(workflow="batch", name="x")
    state.options["simulation"] = True
    (tmp_path / "sub").mkdir()
    state.options[MANIFEST_OPTION] = str(tmp_path / "sub" / "m.csv")
    page = SimulationPage()
    page.set_state(state)
    assert page.folder_field.text() == str(tmp_path / "sub")
    page.close()


def test_a_chosen_folder_is_remembered_even_while_the_table_is_empty(tmp_path):
    page, state = make_page(tmp_path)
    other = tmp_path / "chosen"
    other.mkdir()
    page.folder_field.set_path(str(other), emit=True)
    page.set_state(state)
    assert page.folder_field.text() == str(other) and state.simulation == {"folder": str(other)}
    page.close()


# ------------------------------------------------------------------------------------------ persistence

def test_profile_round_trip_through_the_page(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.folder_field.set_path(str(tmp_path), emit=True)
    page.write_files()
    path = str(tmp_path / "simrun.fillet_run.toml")
    text = save_profile(state, path)
    assert "[simulation.taxa.001]" in text and MANIFEST_OPTION in text
    loaded = load_profile(path)
    page2 = SimulationPage()
    page2.set_state(loaded)
    assert rows_of(page2) == rows_of(page) and page2._owned and page2.folder_field.text() == str(tmp_path)
    assert not page2.sheet().edited
    page2.close()
    page.close()


def test_draft_round_trip_carries_the_unwritten_table(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)                                                  # never written to any file
    payload = drafts.prepare_state(state)
    data = drafts.DraftData(payload["profile_text"], None, None, {})
    restored, _sheet, _fossil = drafts.restore_state(data)
    page2 = SimulationPage()
    page2.set_state(restored)
    assert rows_of(page2) == rows_of(page) and not page2._owned
    page2.close()
    page.close()


def test_new_state_replaces_the_table_shown(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    fresh = WizardState(workflow="batch", name="other")
    fresh.options["simulation"] = True
    page.set_state(fresh)
    assert page.sheet().rows == []
    page.set_state(state)
    assert len(page.sheet().rows) == 2
    page.close()


def test_state_fingerprint_changes_with_the_table(tmp_path):
    from fillet.gui.launch_wizard.workers import state_fingerprint
    page, state = make_page(tmp_path)
    before = state_fingerprint(state)
    page.paste_rows(PASTE)
    assert state_fingerprint(state) != before
    page.close()


def test_window_round_trip_with_the_real_samples_page(tmp_path):
    win = window(WizardState(workflow="batch", name="simrun"))
    try:
        win.state.options["nodes"], win.state.options["names"] = fake_files(tmp_path)
        win.show()
        settle()
        assert win.jump_to(KEY_TO_ID["samples"])
        win.pages[KEY_TO_ID["samples"]].sim_check.setChecked(True)
        assert win.jump_to(KEY_TO_ID["simulation"])
        page = win.pages[KEY_TO_ID["simulation"]]
        assert win.currentId() == KEY_TO_ID["simulation"]
        page.paste_rows(PASTE)
        page.folder_field.set_path(str(tmp_path), emit=True)
        assert page.write_files()
        settle()
        win.jump_to(KEY_TO_ID["samples"])
        assert win.pages[KEY_TO_ID["samples"]]._sim_fields[MANIFEST_OPTION].text() == win.state.options[MANIFEST_OPTION]
        text = render_profile(win.state)
        assert "[simulation.taxa.002]" in text and "simulation-ground-truth-manifest" in text
    finally:
        win.close_forced()
