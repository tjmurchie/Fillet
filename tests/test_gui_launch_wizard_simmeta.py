"""Stage 1c, offscreen Qt: block 5 of the Simulation page (the metadata form, the pasted-command reader, the file it writes and the
option it feeds), the blind grade-later command with the metadata file, the Validation panel notes and the strict row shared with the
Advanced page."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QComboBox  # noqa: E402

from fillet import simulation as sim  # noqa: E402
from fillet.gui.launch_wizard.page_advanced import AdvancedPage  # noqa: E402
from fillet.gui.launch_wizard.page_samples import SamplesPage  # noqa: E402
from fillet.gui.launch_wizard.page_simulation import METADATA_OPTION, SimulationPage  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import drafts  # noqa: E402
from fillet.wizard import simgrade as sg  # noqa: E402
from fillet.wizard import simmeta as sm  # noqa: E402
from fillet.wizard import simtable as st  # noqa: E402
from fillet.wizard.profile import load_profile, save_profile  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402
from fillet.wizard.validate import validate  # noqa: E402

SCREENS = os.environ.get("WIZSIM_SCREEN_DIR", "")
PASTE = ("scientific_name\ttaxid\tgroup\taccessions\tread_pairs\tpct_of_library\tdamage\n"
         "Bison bison\t5\ttissue\tNC_012346.1; NC_012347.1\t600000\t60\ton\n"
         "Bison priscus\t6\ttissue\tNC_012348.1\t400000\t40\ton\n")
GARGAMMEL = ("gargammel -c 3 -n 1000000 --comp 0.2,0,0.8 --loc 4.1 --scale 0.35 --minsize 30 --maxsize 150 -rl 75 -ss HS25 "
             "-damage 0.03,0.4,0.01,0.3 -o sim/nz_lib1 data/")


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def settle(ms: int = 100):
    QTest.qWait(ms)
    assert wait_for_tasks(20)
    QTest.qWait(10)


def fake_files(tmp_path):
    nodes = ("1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\torder\t|\n3\t|\t2\t|\tfamily\t|\n4\t|\t3\t|\tgenus\t|\n5\t|\t4\t|\tspecies\t|\n"
             "6\t|\t4\t|\tspecies\t|\n")
    names = ("1\t|\troot\t|\t\t|\tscientific name\t|\n2\t|\tArtiodactyla\t|\t\t|\tscientific name\t|\n"
             "3\t|\tBovidae\t|\t\t|\tscientific name\t|\n4\t|\tBison\t|\t\t|\tscientific name\t|\n"
             "5\t|\tBison bison\t|\t\t|\tscientific name\t|\n6\t|\tBison priscus\t|\t\t|\tscientific name\t|\n")
    (tmp_path / "nodes.dmp").write_text(nodes)
    (tmp_path / "names.dmp").write_text(names)
    return str(tmp_path / "nodes.dmp"), str(tmp_path / "names.dmp")


def make_page(tmp_path, *, name="simrun", folder=True, **options):
    state = WizardState(workflow="batch", name=name)
    state.options["simulation"] = True
    state.options["nodes"], state.options["names"] = fake_files(tmp_path)
    for k, v in options.items():
        state.options[k.replace("_", "-")] = v
    if folder:
        state.simulation = {"folder": str(tmp_path)}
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


# ------------------------------------------------------------------------------------------ the block

def test_block_five_has_every_field_and_starts_empty(tmp_path):
    page, state = make_page(tmp_path)
    assert set(page.meta_fields) == set(sm.FIELD_KEYS)
    assert page.meta_form() == {} and page.command_text() == ""
    assert isinstance(page.meta_fields["sim_tool"], QComboBox) and isinstance(page.meta_fields["read_layout"], QComboBox)
    assert "no metadata file is written" in page.meta_summary.text()
    assert not page.write_meta_button.isEnabled() and not page.meta_expanded()      # F11: closed by default (the page is long)
    assert page.meta_toggle.text().startswith("▸")
    assert page.jump_to_block(5) and page.meta_expanded()                           # the jump button opens it
    page.set_meta_expanded(False)
    page.set_meta_expanded(True)
    assert "design" not in state.simulation and sm.METADATA_FILE_KEY not in state.simulation
    page.close()


def test_pasting_a_gargammel_command_fills_the_form_and_lists_what_was_not_used(tmp_path):
    page, state = make_page(tmp_path)
    page.meta_fields["notes"].setText("kept")
    res = page.apply_command(GARGAMMEL)
    assert res.tool == "gargammel"
    form = page.meta_form()
    assert form["sim_tool"] == "gargammel" and form["read_length"] == "75" and form["damage_nick"] == "0.03"
    assert form["frag_length_dist"] == "lognormal" and form["notes"] == "kept" and form["damage_model"] == "Briggs-Johnson"
    assert not page.parse_label.isHidden()
    assert "Filled:" in page.parse_text and "Not used:" in page.parse_text and "-o sim/nz_lib1" in page.parse_text
    assert state.simulation["design"] == form and state.simulation["command"] == GARGAMMEL
    assert page.meta_summary.text().startswith("%d of" % len(form))
    page.close()


def test_a_command_that_is_not_gargammel_or_art_fills_nothing(tmp_path):
    page, state = make_page(tmp_path)
    res = page.apply_command("wgsim -N 100 ref.fa a.fq b.fq")
    assert res.filled == {} and page.meta_form() == {} and "nothing was filled" in page.parse_text
    assert page.parse_label.property("role") == "warn"
    page.close()


def test_filling_the_form_by_hand_warns_softly_about_odd_values(tmp_path):
    page, state = make_page(tmp_path)
    page.set_meta("read_length", "abc")
    page.set_meta("damage_nick", "1.5")
    text = page.meta_problems.text()
    assert "Read length" in text and "Nick rate" in text and not page.meta_problems.isHidden()
    page.set_meta("read_length", "75")
    page.set_meta("damage_nick", "0.03")
    assert page.meta_problems.isHidden()
    page.close()


# ------------------------------------------------------------------------------------------ the file and the option

def test_write_files_writes_the_metadata_and_points_the_option_at_it(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.apply_command(GARGAMMEL)
    assert METADATA_OPTION not in state.options and "Not written yet" in page.meta_status.text()
    assert page.write_files() is True
    path = state.options[METADATA_OPTION]
    assert os.path.basename(path) == "simrun_simulation_metadata.tsv" and os.path.isfile(path)
    back = sim.parse_simulation_metadata_file(path)
    assert back["read_length"] == "75" and back["damage_ssdeam"] == "0.3" and back["sim_tool"] == "gargammel"
    assert os.path.isfile(os.path.join(str(tmp_path), "simrun_simulation_record.json"))
    assert state.simulation["metadata_file"] == path and "Written to" in page.meta_status.text()
    assert "the metadata is in" in page.write_message
    page.close()


def test_later_edits_of_the_form_rewrite_the_file(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.set_meta("read_length", "75")
    assert page.write_metadata() is True
    path = state.options[METADATA_OPTION]
    page.set_meta("read_length", "100")
    assert page._autosave_timer.isActive()
    page._autosave_timer.stop()
    assert page.flush() is True
    assert sim.parse_simulation_metadata_file(path)["read_length"] == "100"
    page.close()


def test_an_emptied_form_drops_the_file_from_the_run_and_keeps_the_file(tmp_path):
    page, state = make_page(tmp_path)
    page.set_meta("sim_tool", "ART")
    assert page.write_metadata() and os.path.isfile(state.options[METADATA_OPTION])
    path = state.options[METADATA_OPTION]
    page.clear_meta()
    assert page.write_metadata() is True
    assert METADATA_OPTION not in state.options and os.path.isfile(path)
    assert "metadata_file" not in state.simulation and "design" not in state.simulation
    page.close()


def test_the_samples_page_sees_the_generated_file_and_its_own_choice_is_replaced_with_a_note(tmp_path):
    theirs = tmp_path / "theirs.tsv"
    theirs.write_text("sim_tool\tother\n")
    page, state = make_page(tmp_path, simulation_metadata=str(theirs))
    page.set_meta("sim_tool", "gargammel")
    assert "names another metadata file" in page.meta_status.text()
    assert page.write_metadata() is True
    assert state.options[METADATA_OPTION].endswith("simrun_simulation_metadata.tsv")
    samples = SamplesPage()
    samples.set_state(state)
    assert samples._sim_fields[METADATA_OPTION].text() == state.options[METADATA_OPTION]
    samples.close()
    page.close()


def test_with_a_folder_and_no_table_rows_next_writes_only_the_metadata(tmp_path):
    page, state = make_page(tmp_path)
    page.set_meta("sim_tool", "ART")
    assert page.validatePage() is True
    assert os.path.isfile(state.options[METADATA_OPTION])
    page2, state2 = make_page(tmp_path / "x" if (tmp_path / "x").mkdir() is None else tmp_path, name="other")
    page2.set_meta("sim_tool", "ART")
    assert page2.flush_for_save() is True and os.path.isfile(state2.options[METADATA_OPTION])
    page2.close()
    page.close()


def test_no_folder_means_nothing_is_written_and_the_page_says_so(tmp_path):
    page, state = make_page(tmp_path, folder=False)
    page.folder_field.set_path("")
    page.set_meta("sim_tool", "ART")
    assert page.write_metadata(quiet=True) is False and "Choose a folder" in page.meta_status.text()
    assert METADATA_OPTION not in state.options
    page.close()


# ------------------------------------------------------------------------------------------ persistence

def test_the_form_and_the_command_persist_in_the_profile_and_in_a_draft(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.apply_command(GARGAMMEL)
    assert page.write_files()
    path = str(tmp_path / "simrun.fillet_run.toml")
    save_profile(state, path)
    text = open(path, encoding="utf-8").read()
    assert "[simulation.design]" in text and 'read_length = "75"' in text
    loaded = load_profile(path)
    assert loaded.simulation["design"]["damage_lambda"] == "0.4" and loaded.simulation["command"] == GARGAMMEL
    assert loaded.options[METADATA_OPTION] == state.options[METADATA_OPTION]
    page2 = SimulationPage()
    page2.set_state(loaded)
    assert page2.meta_form() == page.meta_form() and page2.command_text() == GARGAMMEL
    assert "Written to" in page2.meta_status.text()
    payload = drafts.prepare_state(state)
    restored, _sheet, _fossil = drafts.restore_state(drafts.DraftData(payload["profile_text"], None, None, {}))
    page3 = SimulationPage()
    page3.set_state(restored)
    assert page3.meta_form() == page.meta_form()
    for p in (page, page2, page3):
        p.close()


# ------------------------------------------------------------------------------------------ blind

def test_blind_grade_later_command_and_file_carry_the_metadata_file(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.grade_blind_radio.setChecked(True)
    assert "--simulation-metadata" not in page.blind_command_edit.text()
    page.set_meta("sim_tool", "gargammel")
    assert page.write_files()
    meta = state.options[METADATA_OPTION]
    assert "--simulation-metadata %s" % meta in page.blind_command_edit.text()
    cmd_file = open(page.command_file, encoding="utf-8").read()
    assert "--simulation-metadata %s" % meta in cmd_file
    from fillet.wizard.emit import build_invocation
    argv = build_invocation(state, folder=str(tmp_path)).argv
    assert not [t for t in argv if t.startswith("--simulation")]                      # the blind run itself carries no grading option
    assert state.options[METADATA_OPTION] == meta                                     # the state keeps it for the later command
    page.set_meta("read_length", "60")
    page._autosave_timer.stop()
    page.flush()
    page.set_meta("sim_tool", "")
    page.clear_meta()
    page.write_metadata()
    assert "--simulation-metadata" not in open(page.command_file, encoding="utf-8").read()
    page.close()


# ------------------------------------------------------------------------------------------ the Validation panel

def codes(state, tiers=("cheap", "medium")):
    return [i.code for i in validate(state, tiers).issues if i.page == "simulation"]


def test_a_blind_run_with_nothing_to_grade_with_is_warned_about():
    state = WizardState(workflow="batch", name="b")
    state.options["simulation"] = True
    state.sim_taxa_checked = True
    state.simulation = {"grading": "blind"}
    assert "SIM_BLIND_NO_TRUTH" in codes(state)
    state.options["simulation-nt-index"] = "/x/nt_accession_index.tsv.gz"
    assert "SIM_BLIND_NO_TRUTH" not in codes(state)
    del state.options["simulation-nt-index"]
    state.options["simulation-ground-truth-manifest"] = "/x/m.csv"
    assert "SIM_BLIND_NO_TRUTH" not in codes(state)
    state.options.pop("simulation-ground-truth-manifest")
    state.simulation = {"grading": "blind", "taxa": {"001": {"scientific_name": "Bison bison", "taxid": "5", "accessions": "NC_1.1"}}}
    assert "SIM_BLIND_NO_TRUTH" not in codes(state)
    now = WizardState(workflow="batch", name="n")
    now.options["simulation"] = True
    assert "SIM_BLIND_NO_TRUTH" not in codes(now)


def test_the_panel_says_taxon_names_are_not_checked_until_the_page_loads_the_taxonomy(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    assert state.sim_taxa_checked is True
    state.sim_taxa_checked = False
    report = validate(state, ("cheap",))
    note = [i for i in report.issues if i.code == "SIM_TAXA_UNCHECKED"]
    assert note and note[0].severity == "info" and "taxon names not checked yet; open the Simulation step" in note[0].message
    state.sim_taxa_checked = True
    assert "SIM_TAXA_UNCHECKED" not in codes(state)
    bare = WizardState(workflow="batch", name="b")
    bare.options["simulation"] = True
    bare.simulation = st.table_to_state(page.sheet())
    text = [i.message for i in validate(bare, ("cheap",)).issues if i.code == "SIM_TAXA_UNCHECKED"][0]
    assert "no NCBI taxonomy is set" in text
    page.close()


def test_unwritten_table_and_metadata_warnings_clear_once_the_files_are_written(tmp_path):
    page, state = make_page(tmp_path)
    page.paste_rows(PASTE)
    page.set_meta("read_length", "75")
    assert {"SIM_NOT_WRITTEN", "SIM_META_NOT_WRITTEN"} <= set(codes(state))
    assert "SIM_META_NOT_WRITTEN" not in codes(state, ("cheap",))
    assert page.write_files()
    assert not {"SIM_NOT_WRITTEN", "SIM_META_NOT_WRITTEN"} & set(codes(state))
    page.set_meta("read_length", "abc")
    assert "SIM_META_WARNING" in codes(state)
    page.close()


# ------------------------------------------------------------------------------------------ strict: one state, two pages

def test_the_strict_row_on_the_advanced_page_and_the_simulation_page_share_one_state(tmp_path):
    page, state = make_page(tmp_path)
    advanced = AdvancedPage()
    advanced.set_state(state)
    section = advanced.sections()["simulation-benchmark"]
    section.set_expanded(True, persist=False)
    adv_row = advanced.row("simulation-strict")
    assert adv_row is not None
    sim_row = page.row("simulation-strict")
    assert not sim_row.editor().isChecked() and not adv_row.editor().isChecked()
    sim_row.editor().setChecked(True)
    assert state.options["simulation-strict"] is True
    advanced.set_state(state)
    assert advanced.row("simulation-strict").editor().isChecked()
    advanced.row("simulation-strict").editor().setChecked(False)
    assert not state.options.get("simulation-strict")
    page.set_state(state)
    assert not page.row("simulation-strict").editor().isChecked()
    advanced.close()
    page.close()


# ------------------------------------------------------------------------------------------ screenshots (WIZSIM_SCREEN_DIR)

def test_screenshots(tmp_path):
    if not SCREENS:
        pytest.skip("set WIZSIM_SCREEN_DIR to take the Stage 1c pictures")
    page, state = make_page(tmp_path)
    from fillet.gui.launch_wizard import style
    style.apply_to(page, "Light Classic")                # the wizard's own theme, so the label roles show their colours
    page.resize(1000, 1900)
    page.show()
    shot(page.meta_body.parentWidget(), "simulation_1c_metadata_empty.png")
    page.apply_command(GARGAMMEL)
    shot(page.meta_body.parentWidget(), "simulation_1c_metadata_gargammel.png")
    index = tmp_path / "nt_accession_index.tsv.gz"
    import gzip
    with gzip.open(index, "wt", encoding="utf-8") as fh:
        for acc, taxid in (("NC_012346.1", "5"), ("NC_012347.1", "5"), ("NC_012348.1", "6")):
            fh.write("%s\t%s\t1000\ttitle\n" % (acc, taxid))
    state.set_option("simulation-nt-index", str(index))
    page.paste_rows(PASTE)
    page.check()
    settle(300)
    shot(page.check_lines_box.parentWidget(), "simulation_1c_checker_ok.png")
    page.paste_rows("scientific_name\ttaxid\taccessions\nGhost taxon\t999\tNC_4.1\n")
    page.check()
    settle(300)
    shot(page.check_lines_box.parentWidget(), "simulation_1c_checker_warn.png")
    page.close()
