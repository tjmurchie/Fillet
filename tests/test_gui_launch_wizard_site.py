"""The Site page: fields, map and age picker kept in sync, validation messages, the Mode card, page order, and the
Plausibility page's site-table and per-sample pre-build controls.

Safety: nothing is downloaded and no process is started. ``sitegeo.flyguide_dir`` and
``plausibility.build_sample_plausibility`` are replaced by fakes, the registry lives in a temporary file
(``FILLET_DB_REGISTRY``) and the window's modal boxes are stubbed.
"""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QMessageBox  # noqa: E402

from fillet import dbregistry, plausibility  # noqa: E402
from fillet.gui.launch_wizard.page_mode import ModePage  # noqa: E402
from fillet.gui.launch_wizard.page_plausibility import PlausibilityPage  # noqa: E402
from fillet.gui.launch_wizard.page_site import SitePage  # noqa: E402
from fillet.gui.launch_wizard.window import FilletLaunchWizard, KEY_TO_ID, PAGE_ORDER, PAGE_SPECS  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import plausmodel as pm  # noqa: E402
from fillet.wizard import sitegeo  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _isolation(tmp_path, monkeypatch):
    monkeypatch.setenv(dbregistry.ENV_VAR, str(tmp_path / "cfg" / "databases.json"))
    monkeypatch.setattr(sitegeo, "flyguide_dir", lambda: None)
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: QMessageBox.StandardButton.Ok)
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: QMessageBox.StandardButton.Ok)


def settle(ms=60):
    QTest.qWait(ms)
    assert wait_for_tasks(10)
    QTest.qWait(10)


def _no_validation(state, tiers=(), **kwargs):
    return make_report([], tiers)


def site_state(**site):
    state = WizardState(workflow="prepare-site", name="yk_site")
    state.site.update(site)
    return state


def make_page(state=None):
    page = SitePage()
    page.resize(1000, 800)
    page.set_state(state or site_state())
    settle()
    return page


@pytest.fixture
def make_window():
    made = []

    def build(state=None):
        win = FilletLaunchWizard(state or WizardState(workflow="batch", name="demo"), validate_fn=_no_validation)
        win.resize(1280, 800)
        made.append(win)
        return win

    yield build
    for win in made:
        win.close_forced()


# ------------------------------------------------------------------------------------------ page order

def test_site_page_is_in_the_page_list_after_prepare_dbs():
    keys = [spec[1] for spec in PAGE_SPECS]
    assert keys.index("site") == keys.index("prepare_dbs") + 1
    assert sorted(PAGE_ORDER) == list(range(16)) and KEY_TO_ID["site"] == 6
    assert dict((spec[1], spec[5]) for spec in PAGE_SPECS)["site"] == ("prepare-site",)


@pytest.mark.parametrize("workflow, expected", [
    ("prepare-site", ["tutorial", "welcome", "mode", "site", "review", "launch"]),
    ("prepare-databases", ["tutorial", "welcome", "mode", "prepare_dbs", "review", "launch"]),
    ("batch", ["tutorial", "welcome", "mode", "databases", "samples", "map", "fossil", "plausibility", "key-decisions", "advanced",
               "compute", "review", "launch"]),
])
def test_page_order_per_workflow(make_window, workflow, expected):
    win = make_window(WizardState(workflow=workflow, name="x"))
    assert [win.pages[p].PAGE_KEY for p in win.page_order()] == expected


def test_mode_page_has_a_site_card_that_sets_the_workflow(make_window):
    win = make_window()
    mode = win.pages[KEY_TO_ID["mode"]]
    assert isinstance(mode, ModePage)
    radio = mode._radios["site"]
    assert radio.text() == "Set up a site (plausibility table)"
    win.restart()
    win.jump_to(KEY_TO_ID["mode"])
    radio.setChecked(True)
    assert win.state.workflow == "prepare-site"
    assert [win.pages[p].PAGE_KEY for p in win.page_order()][3] == "site"
    win.pages[KEY_TO_ID["mode"]]._radios["batch"].setChecked(True)
    assert win.state.workflow == "batch"


def test_tutorial_and_welcome_site_buttons_open_the_site_page(make_window):
    win = make_window()
    page = win.pages[KEY_TO_ID["tutorial"]]
    assert page.setup_site_button.isEnabled()
    page.setup_site_button.click()
    settle()
    assert win.currentId() == KEY_TO_ID["site"] and win.state.workflow == "prepare-site"


# ------------------------------------------------------------------------------------- field round trip

def test_every_field_round_trips_through_the_state():
    page = make_page()
    page.name_edit.setText("yukon_site")
    page.name_edit.textEdited.emit("yukon_site")
    page.lat_edit.setText("64.06")
    page.lat_edit.textEdited.emit("64.06")
    page.lon_edit.setText("-139.43")
    page.lon_edit.textEdited.emit("-139.43")
    page.precision.setCurrentIndex(page.precision.findData("local"))
    page.age._set_from_user(14000)
    page.group_boxes["fungi"].setChecked(True)
    page.group_boxes["plants"].setChecked(False)
    page.chk_gbif.setChecked(False)
    state = page._state
    assert state.name == "yukon_site"
    assert state.site == {"name": "yukon_site", "mode": "point", "lat": 64.06, "lon": -139.43, "precision": "local",
                          "age_years": 14000.0, "taxa": ["animals", "fungi"], "use_gbif": False, "use_palaeo": True}

    other = make_page(state)
    assert other.name_edit.text() == "yukon_site" and other.lat_edit.text() == "64.06" and other.lon_edit.text() == "-139.43"
    assert other.precision.currentData() == "local" and other.age.age_years() == 14000
    assert other.selected_groups() == ["animals", "fungi"]
    assert not other.chk_gbif.isChecked() and other.chk_palaeo.isChecked() and not other.radio_bbox.isChecked()


def test_radius_overrides_precision_and_bbox_mode_round_trips():
    page = make_page(site_state(mode="bbox", bbox=[-141.0, 62.0, -137.0, 66.0], age_years=9000.0))
    assert page.radio_bbox.isChecked() and page.bbox_box.isVisibleTo(page) and not page.point_box.isVisibleTo(page)
    assert [e.text() for e in (page.west_edit, page.south_edit, page.east_edit, page.north_edit)] == ["-141", "62", "-137", "66"]
    page.north_edit.setText("67.5")
    page.north_edit.textEdited.emit("67.5")
    assert page._state.site["bbox"] == [-141.0, 62.0, -137.0, 67.5] and page._state.site["mode"] == "bbox"
    page.radio_point.setChecked(True)
    page.lat_edit.setText("1")
    page.lat_edit.textEdited.emit("1")
    page.lon_edit.setText("2")
    page.lon_edit.textEdited.emit("2")
    page.radius_edit.setText("12.5")
    page.radius_edit.textEdited.emit("12.5")
    assert page._state.site["radius_km"] == 12.5 and "precision" not in page._state.site and "bbox" not in page._state.site


# ------------------------------------------------------------------------------------- map and fields

def test_a_drawn_box_fills_the_fields_and_the_state():
    page = make_page(site_state(mode="bbox"))
    page.map.bboxChanged.emit(-141.0, 62.0, -137.0, 66.0)
    assert [e.text() for e in (page.west_edit, page.south_edit, page.east_edit, page.north_edit)] == ["-141", "62", "-137", "66"]
    assert page._state.site["bbox"] == [-141.0, 62.0, -137.0, 66.0]
    assert not page.dateline_box.isVisibleTo(page)


def test_a_clicked_point_fills_the_fields_and_the_state():
    page = make_page()
    page.map.pointChanged.emit(64.0612, -139.4311)
    assert page.lat_edit.text() == "64.0612" and page.lon_edit.text() == "-139.4311"
    assert page._state.site["lat"] == 64.0612 and page._state.site["lon"] == -139.4311


def test_typed_coordinates_move_the_map_marker():
    page = make_page()
    assert page.map.point() is None
    page.lat_edit.setText("64.06")
    page.lat_edit.textEdited.emit("64.06")
    assert page.map.point() is None                              # the longitude is still missing
    page.lon_edit.setText("-139.43")
    page.lon_edit.textEdited.emit("-139.43")
    assert page.map.point() == (64.06, -139.43)
    page.lat_edit.setText("abc")
    page.lat_edit.textEdited.emit("abc")
    assert page.map.point() is None
    assert any(i.code == "SITE_LAT_RANGE" for i in page.issues)
    assert not page.build_button.isEnabled() and "latitude" in page.reason_label.text()


def test_typed_box_edges_move_the_map_box():
    page = make_page(site_state(mode="bbox", bbox=[-141.0, 62.0, -137.0, 66.0]))
    assert page.map.bbox() == (-141.0, 62.0, -137.0, 66.0)
    page.east_edit.setText("-130")
    page.east_edit.textEdited.emit("-130")
    assert page.map.bbox()[2] == -130.0


def test_the_map_mode_follows_the_point_or_box_choice():
    page = make_page()
    assert page.map.mode() == "point"
    page.radio_bbox.setChecked(True)
    assert page.map.mode() == "bbox"
    page.radio_point.setChecked(True)
    assert page.map.mode() == "point"


# ------------------------------------------------------------------------------------------- dateline

def test_a_box_across_the_dateline_is_noted_and_can_be_built(tmp_path):
    page = make_page(site_state(name="bering", mode="bbox"))
    page.folder.set_path(str(tmp_path), emit=True)
    page.map.bboxChanged.emit(170.0, 60.0, -170.0, 70.0)
    assert page.dateline_box.isVisibleTo(page) and "180 degree" in page.dateline_box.findChild(type(page.intro)).text()
    assert [i.code for i in page.issues if i.code == "SITE_BBOX_ANTIMERIDIAN"]
    assert page.build_button.isEnabled()
    assert "--bbox=170,60,-170,70" in page.command_view.toPlainText()
    assert page.map.bbox() == (170.0, 60.0, -170.0, 70.0)
    page.map.bboxChanged.emit(-141.0, 62.0, -137.0, 66.0)
    assert not page.dateline_box.isVisibleTo(page)


# --------------------------------------------------------------------------------------------- age

def test_age_picker_units_and_era_label():
    page = make_page()
    page.age.set_unit("ka")
    page.age.spin.setValue(14.0)
    page.age.spin.editingFinished.emit()
    assert page._state.site["age_years"] == 14000.0 and page.age.era_name() == "late Pleistocene"
    assert "late Pleistocene" in page.age.era_label.text()
    page.age.set_unit("yr")
    assert page.age.spin.value() == 14000


def test_a_young_age_shows_the_fossil_layer_rule():
    page = make_page()
    assert page.palaeo_status.isVisibleTo(page) and "500 years" in page.palaeo_status.text()
    page.age._set_from_user(3000)
    assert not page.palaeo_status.isVisibleTo(page)
    page.chk_palaeo.setChecked(False)
    page.chk_gbif.setChecked(False)
    assert any(i.code == "SITE_NO_SOURCES" for i in page.issues)


# ------------------------------------------------------------------------------------------ FlyGuide

def test_flyguide_status_uses_the_detector(monkeypatch):
    monkeypatch.setattr(sitegeo, "flyguide_dir", lambda: None)
    page = make_page()
    assert page.gbif_status.text().startswith("FlyGuide not found") and "fossil" in page.gbif_status.text()
    monkeypatch.setattr(sitegeo, "flyguide_dir", lambda: "/opt/flyguide")
    page2 = make_page()
    assert page2.gbif_status.text() == "FlyGuide found: /opt/flyguide" and page2.flyguide_path == "/opt/flyguide"


# ----------------------------------------------------------------------------------------- fine tuning

def test_fine_tuning_rows_edit_the_site_options():
    page = make_page(site_state(name="yk", lat=64.06, lon=-139.43, age_years=14000.0))
    assert page.fine_section is not None and not page.fine_section.is_expanded()
    page.fine_section.set_expanded(True, persist=False)
    row = page.row("site.pollen-max-tier")
    assert row is not None
    combo = row.editor()
    combo.setCurrentIndex(combo.findData("native"))
    assert page._state.options["site.pollen-max-tier"] == "native"
    assert "--pollen-max-tier" in page.command_view.toPlainText() and "native" in page.command_view.toPlainText()
    assert page.focus_field("site.pollen-max-tier")


def test_taxonomy_rows_are_site_options_and_clear_the_missing_taxonomy_note(tmp_path):
    page = make_page(site_state(name="yk", lat=64.06, lon=-139.43))
    nodes, names = tmp_path / "nodes.dmp", tmp_path / "names.dmp"
    nodes.write_text("1\t|\t1\t|\tno rank\n")
    names.write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n")
    assert page.taxonomy_note.isVisibleTo(page)
    page.row("site.nodes").editor().set_path(str(nodes), emit=True)
    page.row("site.names").editor().set_path(str(names), emit=True)
    assert page._state.options["site.nodes"] == str(nodes) and page._state.options["site.names"] == str(names)
    assert not page.taxonomy_note.isVisibleTo(page)
    assert "--nodes" in page.command_view.toPlainText()


def test_the_registered_taxonomy_is_offered_once(tmp_path):
    folder = tmp_path / "taxdb" / "2026-06-11"
    folder.mkdir(parents=True)
    (folder / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\n")
    (folder / "names.dmp").write_text("1\t|\troot\t|\t\t|\tscientific name\t|\n")
    dbregistry.register(str(folder), "taxonomy")
    page = make_page()
    assert page._state.options["site.nodes"] == str(folder / "nodes.dmp")
    assert page._state.options["site.names"] == str(folder / "names.dmp")
    assert "registered taxonomy" in page.taxonomy_note.text()


# ----------------------------------------------------------------------------------- command and output

def test_the_command_preview_and_output_files_follow_the_site(tmp_path):
    page = make_page(site_state(name="yk", lat=64.06, lon=-139.43, age_years=14000.0))
    page.folder.set_path(str(tmp_path), emit=True)
    text = page.command_view.toPlainText()
    assert text.startswith("fillet plausibility --point=64.06,-139.43 --precision site --age-years 14000 --taxa animals plants --out ")
    assert str(tmp_path / "yk_site.regional_taxa.tsv") not in text and "yk.regional_taxa.tsv" in text
    assert page.table_label.text() == "Table: %s" % (tmp_path / "yk.regional_taxa.tsv")
    assert page.build_button.isEnabled() and page.save_button.isEnabled()


def test_an_incomplete_site_cannot_be_built_and_says_why(tmp_path):
    page = make_page(site_state(name="yk"))
    page.folder.set_path(str(tmp_path), emit=True)
    assert not page.build_button.isEnabled() and page.reason_label.isVisibleTo(page)
    assert page.messages.isVisibleTo(page) and "latitude" in page.messages.text()
    informed = []
    page.inform = lambda title, text: informed.append((title, text))
    assert page.build_table() is False and informed and "latitude" in informed[0][1]


def test_report_issues_of_the_page_are_listed():
    page = make_page(site_state(name="yk", lat=1.0, lon=2.0))
    from fillet.wizard.issues import Issue
    report = make_report([Issue("warning", "SITE_GBIF_UNAVAILABLE", "modern records cannot be fetched here", page="site",
                                field="site.use_gbif", source="site")], ())
    page.on_report(report)
    assert "modern records cannot be fetched here" in page.messages.text()


# ------------------------------------------------------------------------- the window around the page

def test_the_page_edits_the_window_state_and_the_save_folder(make_window, tmp_path):
    win = make_window()
    assert win.start_setup("prepare-site")
    settle()
    page = win.pages[KEY_TO_ID["site"]]
    assert win.currentId() == KEY_TO_ID["site"] and win.state.name == "site"
    assert page.folder.text() == pm.suggest_site_folder() and win.save_folder == pm.suggest_site_folder()
    page.folder.set_path(str(tmp_path / "out"), emit=True)
    assert win.save_folder == str(tmp_path / "out")
    page.map.pointChanged.emit(64.0, -139.0)
    assert win.state.site["lat"] == 64.0 and win.is_dirty()


def test_save_profile_writes_the_files(make_window, tmp_path):
    win = make_window()
    assert win.start_setup("prepare-site")
    settle()
    page = win.pages[KEY_TO_ID["site"]]
    page.map.pointChanged.emit(64.0, -139.0)
    page.name_edit.setText("yk")
    page.name_edit.textEdited.emit("yk")
    page.folder.set_path(str(tmp_path / "out"), emit=True)
    paths = page.save_profile()
    assert paths and any(p.endswith(".fillet_run.toml") for p in paths) and any(p.endswith("prepare_site_yk.sh") for p in paths)
    assert "Saved" in page.status_label.text()


# --------------------------------------------------------------------------- Plausibility page buttons

def run_state(tmp_path, rows):
    sheet = tmp_path / "sheet.tsv"
    header = ["library_id", "latitude", "longitude", "age_BP", "eco_precision", "eco_radius_km", "eco_taxa"]
    sheet.write_text("\n".join("\t".join(r) for r in [header] + rows) + "\n")
    state = WizardState(workflow="batch", name="demo")
    state.options["metadata"] = str(sheet)
    return state


class FakeBuilder:
    def __init__(self, fail_for=()):
        self.calls, self.fail_for = [], tuple(fail_for)

    def __call__(self, lat, lon, **kwargs):
        self.calls.append((lat, lon, kwargs))
        if (lat, lon) in self.fail_for:
            raise RuntimeError("no network")
        return "/cache/plaus_x.tsv"


def test_prefetch_kwargs_golden_dict(tmp_path):
    """The call is made with exactly the keyword arguments ``fillet.batch.sample_regional_taxa_override`` passes."""
    state = run_state(tmp_path, [["L1", "64.06", "-139.43", "14000", "local", "30", "animals,plants,fungi"]])
    state.options["eco-cache-dir"] = str(tmp_path / "cache")
    state.options["nodes"], state.options["names"] = str(tmp_path / "nodes.dmp"), str(tmp_path / "names.dmp")
    state.options["gbif-palaeo-conflict"] = "gbif"
    sheet = (tmp_path / "sheet.tsv").read_text().splitlines()
    columns, rows = sheet[0].split("\t"), [r.split("\t") for r in sheet[1:]]
    jobs = pm.prefetch_jobs(columns, rows, state)
    assert len(jobs) == 1 and (jobs[0].lat, jobs[0].lon) == (64.06, -139.43)
    kwargs = jobs[0].kwargs
    assert tuple(sorted(kwargs)) == tuple(sorted(pm.PREFETCH_KWARGS))
    evidence = kwargs.pop("evidence_settings")
    assert kwargs == {
        "age_years": 14000.0, "precision": "local", "radius_km": 30.0, "taxa_groups": ["animals", "plants", "fungi"],
        "cache_dir": str(tmp_path / "cache"), "verbose": False, "never_implausible": True, "never_implausible_path": None,
        "nodes_path": str(tmp_path / "nodes.dmp"), "names_path": str(tmp_path / "names.dmp"),
    }
    from fillet import cli
    assert set(evidence) == set(cli._evidence_settings_from_args(__import__("argparse").Namespace()))
    assert evidence["gbif_palaeo_conflict"] == "gbif" and evidence["pollen_max_tier"] == "nearby"


def test_prefetch_kwargs_match_the_batch_call_for_a_blank_row():
    """A blank row means the batch's defaults: site precision, no radius, default groups, age 0."""
    from fillet.wizard.state import WizardState as S
    jobs = pm.prefetch_jobs(["library_id", "latitude", "longitude"], [["L1", "10", "20"]], S(workflow="batch"))
    kwargs = jobs[0].kwargs
    assert (kwargs["age_years"], kwargs["precision"], kwargs["radius_km"], kwargs["cache_dir"]) == (0.0, "site", None, None)
    assert kwargs["taxa_groups"] == ["animals", "plants"] and kwargs["nodes_path"] is None


def test_prefetch_asks_for_each_distinct_site_once_and_reports_failures(tmp_path, monkeypatch):
    rows = [["L1", "64.06", "-139.43", "14000", "", "", ""], ["L2", "64.0601", "-139.4299", "14000", "", "", ""],
            ["L3", "50.5", "-120.2", "9000", "", "", ""], ["L4", "40", "-100", "500", "", "", ""],
            ["L5", "", "", "", "", "", ""]]
    state = run_state(tmp_path, rows)
    fake = FakeBuilder(fail_for=[(50.5, -120.2)])
    monkeypatch.setattr(plausibility, "build_sample_plausibility", fake)
    page = PlausibilityPage()
    page.resize(1000, 800)
    page.set_state(state)
    settle()
    seen = []
    page.prefetch_progress.connect(lambda i, n, label: seen.append((i, n, label)))
    page.radio_per.setChecked(True)
    assert page.prefetch_box.isVisibleTo(page) and not page.site_box.isVisibleTo(page)
    assert page.start_prefetch() is True and not page.prefetch_button.isEnabled()
    settle(200)
    assert [(c[0], c[1]) for c in fake.calls] == [(64.06, -139.43), (50.5, -120.2), (40.0, -100.0)]
    assert seen == [(1, 3, "64.06, -139.43 (14,000 yr)"), (2, 3, "50.5, -120.2 (9,000 yr)"), (3, 3, "40, -100 (500 yr)")]
    text = page.prefetch_status.text()
    assert "Built 2 of 3 sites." in text and "50.5, -120.2 (9,000 yr): no network" in text
    assert page.prefetch_button.isEnabled()
    assert "same folder" in page.prefetch_cache.text()


def test_prefetch_without_a_sheet_says_so(tmp_path):
    page = PlausibilityPage()
    state = WizardState(workflow="batch", name="demo")
    page.set_state(state)
    settle()
    assert page.start_prefetch() is False and "no sheet" in page.prefetch_status.text().lower()


def test_prefetch_notes_a_script_that_is_not_started_here(tmp_path):
    page = PlausibilityPage()
    state = run_state(tmp_path, [["L1", "1", "2", "", "", "", ""]])
    state.launch["method"] = "none"
    page.set_state(state)
    settle()
    assert "computer that runs the script" in page.prefetch_cache_text()


def test_regional_mode_lists_registered_site_tables_and_uses_one(tmp_path):
    table = tmp_path / "yk.regional_taxa.tsv"
    table.write_text("taxon\tweight\nA\t1\n")
    dbregistry.register(str(table), "regional_table", entry_id="site_yk", notes="64.06,-139.43 r=5km age=14000")
    state = WizardState(workflow="batch", name="demo")
    page = PlausibilityPage()
    page.set_state(state)
    settle()
    page.radio_regional.setChecked(True)
    assert page.site_box.isVisibleTo(page) and page.site_combo.count() == 1
    assert page.site_combo.itemText(0).startswith("site_yk") and page.use_site_button.isEnabled()
    assert page.use_selected_site_table() is True
    assert state.options["regional-taxa"] == str(table) and pm.mode_of(state) == pm.MODE_REGIONAL
    assert not state.get_option("per-sample-plausibility")


def test_regional_mode_without_site_tables_disables_the_use_button():
    page = PlausibilityPage()
    page.set_state(WizardState(workflow="batch", name="demo"))
    settle()
    assert not page.use_site_button.isEnabled() and "No site table" in page.site_combo.itemText(0)
    assert page.use_selected_site_table() is False


def test_the_plausibility_page_button_opens_the_site_set_up(make_window):
    win = make_window()
    win.restart()
    assert win.jump_to(KEY_TO_ID["plausibility"])
    settle()
    page = win.pages[KEY_TO_ID["plausibility"]]
    assert page.setup_site_button.text() == "Set up a site..."
    page.setup_site_button.click()
    settle()
    assert win.currentId() == KEY_TO_ID["site"] and win.state.workflow == "prepare-site"


def test_the_taxonomy_rows_say_that_nothing_is_searched_for_without_files():
    page = make_page(site_state(name="yk", lat=1.0, lon=2.0))
    row = page.row("site.nodes")
    assert row.placeholder_auto == "none (support only)"
    assert "automatic" not in row.default_label.text() and "support only" in row.default_label.text()
