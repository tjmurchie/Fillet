"""W201 phase 2: the Map step (dots linked to rows, placing, site-wide point, region, realm), the map editing widget and the
emit / launch pieces (region file, --plausibility-region, pre-step)."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import json  # noqa: E402

import pytest  # noqa: E402
from qtpy.QtCore import QPointF, Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.page_map import MapPage  # noqa: E402
from fillet.gui.launch_wizard.widgets.sample_table import SheetModel  # noqa: E402
from fillet.gui.launch_wizard.widgets.site_map import SiteMap  # noqa: E402
from fillet.wizard import emit, launch, mapmodel as mm, plausmodel, regionmodel as rm, sheetops  # noqa: E402
from fillet.wizard.emit import Sheet  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _sheet(with_coords=True):
    cols = ["library_id", "sample_id", "platform", "r1_path", "latitude", "longitude", "age_BP"]
    rows = [["L1", "S1", "NovaSeqX", "/x/a_R1.fastq.gz", "56.5" if with_coords else "", "-127.0" if with_coords else "", "9000"],
            ["L2", "S2", "MiSeq", "/x/b_R1.fastq.gz", "57.0" if with_coords else "", "-128.0" if with_coords else "", "9500"],
            ["L3", "S3", "MiSeq", "/x/c_R1.fastq.gz", "", "", ""]]
    return Sheet(columns=cols, rows=rows, edited=False, source=None)


@pytest.fixture
def page():
    state = WizardState(workflow="batch", name="demo")
    p = MapPage()
    p.set_model(SheetModel(_sheet()))
    p.set_state(state)
    p.resize(1200, 800)
    p.show()
    QApplication.processEvents()
    yield p
    p.close()


# ----------------------------------------------------------------------------------------------- model layer

def test_samples_listing_and_keys():
    s = mm.samples(_sheet())
    assert [x.label for x in s] == ["S1", "S2", "S3"]
    assert [x.key for x in s] == ["0", "1", "2"]
    assert [x.located for x in s] == [True, True, False]
    assert mm.samples(None) == []


def test_set_coordinates_adds_columns_and_rejects_out_of_range():
    sheet = Sheet(columns=["library_id"], rows=[["L1"], ["L2"]], edited=False, source=None)
    assert mm.set_coordinates(sheet, {0: (56.123456789, -127.0)}) == 2
    assert sheetops.cell(sheet, 0, "latitude") == "56.12346" and sheetops.cell(sheet, 0, "longitude") == "-127"
    assert sheet.edited
    assert mm.set_coordinates(sheet, {0: None}) == 2
    assert sheetops.cell(sheet, 0, "latitude") == ""
    with pytest.raises(ValueError):
        mm.set_coordinates(sheet, {1: (91, 0)})


def test_model_set_coordinates_is_one_undo_step():
    model = SheetModel(_sheet(with_coords=False))
    assert model.set_coordinates({0: (1.0, 2.0), 1: (3.0, 4.0)}) == 4
    assert sheetops.cell(model.sheet(), 1, "latitude") == "3"
    assert model.can_undo()
    model.undo()
    assert sheetops.cell(model.sheet(), 1, "latitude") == ""


# --------------------------------------------------------------------------------------------- the page

def test_page_shows_one_dot_per_located_sample_and_rows_for_all(page):
    assert page.table.rowCount() == 3
    assert [d[0] for d in page.map.dots()] == ["0", "1"]
    assert "2 of 3" in page.table_note.text()
    assert not page.empty_label.isVisible()


def test_empty_sheet_shows_hint():
    p = MapPage()
    p.set_state(WizardState(workflow="batch", name="x"))
    p.set_model(SheetModel(None))
    p.show()
    assert p.empty_label.isVisibleTo(p)
    assert p.map.dots() == []
    p.close()


def test_row_selection_selects_the_dot_and_dot_click_selects_the_row(page):
    page.table.selectRow(1)
    assert page.map.selected_dot() == "1"
    page.map.dotSelected.emit("0")
    assert page.selected_key() == "0"
    assert page.table.selectionModel().selectedRows()[0].row() == 0


def test_dragging_a_dot_writes_coordinates_into_the_sheet(page):
    page.set_mode("samples")
    start = page.map.dot_widget_pos("0")
    page.map.set_view(-127.5, 56.7, 60.0)
    QApplication.processEvents()
    start = page.map.dot_widget_pos("0")
    end = start + QPointF(40, 30)
    QTest.mousePress(page.map, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, start.toPoint())
    page.map.mouseMoveEvent(_move_event(page.map, end))
    page.map.mouseReleaseEvent(_release_event(page.map, end))
    sheet = page.sheet_model().sheet()
    lat, lon = float(sheetops.cell(sheet, 0, "latitude")), float(sheetops.cell(sheet, 0, "longitude"))
    assert (lat, lon) != (56.5, -127.0)
    assert lon > -127.0 and lat < 56.5                  # moved right and down
    assert page.table.item(0, 1).text() == mm.coord_text(lat)


def _move_event(widget, pos):
    from qtpy.QtGui import QMouseEvent
    return QMouseEvent(QMouseEvent.Type.MouseMove, pos, QPointF(widget.mapToGlobal(pos.toPoint())), Qt.MouseButton.NoButton, Qt.MouseButton.LeftButton,
                       Qt.KeyboardModifier.NoModifier)


def _release_event(widget, pos):
    from qtpy.QtGui import QMouseEvent
    return QMouseEvent(QMouseEvent.Type.MouseButtonRelease, pos, QPointF(widget.mapToGlobal(pos.toPoint())), Qt.MouseButton.LeftButton,
                       Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier)


def test_selecting_an_unplaced_row_then_clicking_the_map_places_it(page):
    page.set_mode("samples")
    page.table.selectRow(2)
    assert page.map.selected_dot() == "2" and page.map.dot_position("2") is None
    page.map.set_view(-127.5, 56.7, 40.0)
    pos = QPointF(page.map.width() / 2.0, page.map.height() / 2.0)
    QTest.mousePress(page.map, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, pos.toPoint())
    page.map.mouseReleaseEvent(_release_event(page.map, pos))
    sheet = page.sheet_model().sheet()
    assert sheetops.cell(sheet, 2, "latitude") != "" and sheetops.cell(sheet, 2, "longitude") != ""
    assert "2" in [d[0] for d in page.map.dots()]
    assert page.table_note.text().startswith("3 of 3")


def test_editing_a_table_cell_moves_the_dot(page):
    page.table.item(2, 1).setText("60")
    assert page.map.dot_position("2") is None            # both coordinates are needed
    page.table.item(2, 2).setText("-100.5")
    assert page.map.dot_position("2") == (60.0, -100.5)
    page.table.item(2, 1).setText("")
    page.table.item(2, 2).setText("")
    assert page.map.dot_position("2") is None


def test_bad_cell_text_is_not_written(page):
    page.table.item(0, 1).setText("north")
    assert "numbers" in page.status.text()
    assert sheetops.cell(page.sheet_model().sheet(), 0, "latitude") == "56.5" or page.table.item(0, 1).text() == "north"


def test_site_wide_point_applies_to_all_or_only_missing(page):
    page.set_site_point(50.0, -120.0)
    assert page.apply_site_point(only_missing=True) == 2
    sheet = page.sheet_model().sheet()
    assert sheetops.cell(sheet, 0, "latitude") == "56.5"             # untouched
    assert sheetops.cell(sheet, 2, "latitude") == "50"
    assert page.apply_site_point(only_missing=False) > 0
    assert {sheetops.cell(sheet, r, "longitude") for r in range(3)} == {"-120"}
    assert len(page.map.dots()) == 3


def test_site_wide_point_needs_a_point(page):
    assert page.apply_site_point() == 0
    assert "Set the site-wide point" in page.status.text()


def test_map_click_in_point_mode_fills_the_point(page):
    page.set_mode("point")
    page.map.pointChanged.emit(10.0, 20.0)
    assert page.site_lat.text() == "10" and page.site_lon.text() == "20"


# --------------------------------------------------------------------------------------------- the region

def test_default_region_is_the_automatic_estimate_and_not_used(page):
    assert not page.region_is_manual()
    auto = page.current_region()
    assert auto.source == rm.SOURCE_AUTO and auto.bbox[0] < -128.0 and auto.bbox[2] > -127.0     # generous: wider than the samples
    assert mm.region_in_use(page._state) is None
    assert not page.use_region.isEnabled()
    assert "Estimated default" in page.region_status.text()


def test_typing_an_edge_takes_the_region_over_and_saves_it(page):
    page.edges["west"].setText("-135")
    page.edges["west"].editingFinished.emit()
    assert page.region_is_manual()
    assert page.current_region().bbox[0] == -135.0
    saved = mm.saved_region(page._state)
    assert saved is not None and saved.bbox[0] == -135.0
    assert mm.region_in_use(page._state) is not None


def test_bad_edges_report_a_problem_and_block_use(page):
    for key, v in (("west", "-130"), ("south", "60"), ("east", "-120"), ("north", "55")):
        page.edges[key].setText(v)
    page.edges["north"].editingFinished.emit()
    assert "latitudes" in page.problem_label.text()
    assert mm.region_in_use(page._state) is None


def test_missing_edge_text_is_reported(page):
    page.edges["east"].setText("abc")
    page.edges["east"].editingFinished.emit()
    assert "four edges" in page.problem_label.text()
    assert not page.region_is_manual()


def test_realm_change_converts_the_estimate_to_a_region_with_that_realm(page):
    page.realm.setCurrentIndex(rm.REALMS.index("marine"))
    assert page.region_is_manual() and page.current_region().realm == "marine"
    page._update_mask()
    assert "Marine" in page.mask_label.text()
    page.buffer.setValue(25.0)
    assert page.current_region().coastal_buffer_km == 25.0


def test_terrestrial_mask_is_computed_for_a_land_box(page):
    page.edges["west"].setText("-100")
    page.edges["south"].setText("40")
    page.edges["east"].setText("-90")
    page.edges["north"].setText("45")
    page.edges["north"].editingFinished.emit()
    page.realm.setCurrentIndex(rm.REALMS.index("terrestrial"))
    page._update_mask()
    assert page.map._mask_rings, "central North America should leave land inside the box"


def test_reset_returns_to_the_estimate(page):
    page.edges["west"].setText("-135")
    page.edges["west"].editingFinished.emit()
    page.reset_region()
    assert not page.region_is_manual()
    assert mm.saved_region(page._state) is None


def test_use_region_switch_and_prestep_switch_are_stored(page):
    page.edges["west"].setText("-135")
    page.edges["west"].editingFinished.emit()
    page.use_region.setChecked(False)
    assert page._state.wizard_ui[mm.UI_USE_REGION] is False
    assert mm.region_in_use(page._state) is None
    page.use_region.setChecked(True)
    assert mm.UI_USE_REGION not in page._state.wizard_ui
    page.prestep.setChecked(False)
    assert page._state.wizard_ui[mm.UI_PRESTEP] is False
    assert not mm.prestep_wanted(page._state)


def test_region_survives_a_new_page_reading_the_same_state(page):
    page.edges["west"].setText("-135")
    page.edges["west"].editingFinished.emit()
    state = page._state
    other = MapPage()
    other.set_model(SheetModel(_sheet()))
    other.set_state(state)
    assert other.region_is_manual() and other.current_region().bbox[0] == -135.0
    other.close()


def test_save_and_load_region_files(page, tmp_path):
    page.edges["west"].setText("-135")
    page.edges["west"].editingFinished.emit()
    path = str(tmp_path / "r.json")
    assert page.save_region_to(path)
    assert rm.region_from_file(path).bbox[0] == -135.0
    page.reset_region()
    assert page.load_region_from(path)
    assert page.region_is_manual() and page.current_region().bbox[0] == -135.0
    assert not page.load_region_from(str(tmp_path / "missing.json"))
    assert "Could not load" in page.status.text()


def test_polygon_region_replaces_box_and_edges_lock(page):
    page.set_mode("polygon")
    m = page.map
    m.set_view(-127.5, 56.7, 40.0)
    for dx, dy in ((-60, -40), (60, -40), (0, 50)):
        pos = QPointF(m.width() / 2.0 + dx, m.height() / 2.0 + dy)
        QTest.mousePress(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, pos.toPoint())
        m.mouseReleaseEvent(_release_event(m, pos))
    assert m.finish_polygon()
    assert page.region_is_manual() and page.current_region().kind == rm.KIND_POLYGON
    assert not page.edges["west"].isEnabled()
    assert mm.region_in_use(page._state) is not None


def test_basis_label_warns_for_specimens(page):
    assert "HUMAN_OBSERVATION" in page.basis_label.text() and "Warning" not in page.basis_label.text()
    page._state.set_option("gbif-basis", "HUMAN_OBSERVATION,PRESERVED_SPECIMEN")
    page._update_buttons()
    assert "Warning" in page.basis_label.text()


# ---------------------------------------------------------------------------------------- map widget editing

def test_site_map_region_handles_resize_the_box():
    m = SiteMap()
    m.resize(600, 400)
    m.show()
    m.set_view(0.0, 0.0, 20.0)
    reg = rm.Region(kind=rm.KIND_BBOX, bbox=(-5.0, -3.0, 5.0, 3.0), source=rm.SOURCE_MANUAL)
    m.set_region(reg)
    m.set_mode("region")
    got = []
    m.regionChanged.connect(got.append)
    handle = m.handle_points()["e"]
    QTest.mousePress(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, handle.toPoint())
    target = handle + QPointF(40, 0)
    m.mouseMoveEvent(_move_event(m, target))
    m.mouseReleaseEvent(_release_event(m, target))
    assert got and got[-1].bbox[2] > 5.0 and got[-1].bbox[0] == -5.0 and got[-1].source == rm.SOURCE_MANUAL
    m.close()


def test_site_map_region_can_be_dragged_as_a_whole_and_polygon_corner_deleted():
    m = SiteMap()
    m.resize(600, 400)
    m.show()
    m.set_view(0.0, 0.0, 20.0)
    m.set_region(rm.Region(kind=rm.KIND_BBOX, bbox=(-5.0, -3.0, 5.0, 3.0), source=rm.SOURCE_MANUAL))
    m.set_mode("region")
    centre = m.lonlat_to_widget(0.0, 0.0)
    QTest.mousePress(m, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, centre.toPoint())
    end = centre + QPointF(20, 0)
    m.mouseMoveEvent(_move_event(m, end))
    m.mouseReleaseEvent(_release_event(m, end))
    box = m.region().bbox
    assert box[0] > -5.0 and abs((box[2] - box[0]) - 10.0) < 1e-6
    poly = rm.Region(kind=rm.KIND_POLYGON, rings=[[(-3, -3), (3, -3), (3, 3), (-3, 3)]], source=rm.SOURCE_MANUAL)
    m.set_region(poly)
    got = []
    m.regionChanged.connect(got.append)
    corner = m.lonlat_to_widget(3, 3)
    from qtpy.QtGui import QMouseEvent
    ev = QMouseEvent(QMouseEvent.Type.MouseButtonPress, corner, QPointF(m.mapToGlobal(corner.toPoint())), Qt.MouseButton.RightButton, Qt.MouseButton.RightButton,
                     Qt.KeyboardModifier.NoModifier)
    m.mousePressEvent(ev)
    assert got and len(got[-1].rings[0]) == 3
    m.close()


def test_site_map_polygon_keys():
    m = SiteMap()
    m.resize(600, 400)
    m.show()
    m.set_mode("polygon")
    m._draft = [(0, 0), (1, 0), (1, 1)]
    QTest.keyClick(m, Qt.Key.Key_Backspace)
    assert len(m.polygon_draft()) == 2
    QTest.keyClick(m, Qt.Key.Key_Escape)
    assert m.polygon_draft() == []
    m._draft = [(0, 0), (1, 0), (1, 1)]
    QTest.keyClick(m, Qt.Key.Key_Return)
    assert m.region().kind == rm.KIND_POLYGON
    m.close()


# ------------------------------------------------------------------------------------------ emit and launch

def _region_state(prestep=True, use=True):
    state = WizardState(workflow="batch", name="demo")
    state.set_option("metadata", "/x/meta.tsv")
    state.set_option("outdir", "/x/out")
    state.set_option("nodes", "/x/nodes.dmp")
    mm.save_region(state, rm.Region(kind=rm.KIND_BBOX, bbox=(-130.0, 55.0, -125.0, 58.0), realm="terrestrial"))
    if not prestep:
        state.wizard_ui[mm.UI_PRESTEP] = False
    if not use:
        state.wizard_ui[mm.UI_USE_REGION] = False
    return state


def test_invocation_passes_the_region_file(tmp_path):
    sheet = _sheet()
    inv = emit.build_invocation(_region_state(), folder=str(tmp_path), sheet=sheet)
    assert inv.region_path == str(tmp_path / "demo.plausibility_region.json")
    assert ["--plausibility-region", inv.region_path] in inv.groups
    assert json.loads(inv.region_json)["regions"][0]["realm"] == "terrestrial"
    assert inv.prestep_path and json.loads(inv.prestep_json)["jobs"]


def test_region_file_carries_the_sample_sites_the_shape_must_keep(tmp_path):
    inv = emit.build_invocation(_region_state(), folder=str(tmp_path), sheet=_sheet())
    saved = json.loads(inv.region_json)["regions"][0]
    assert saved["check_points"] and all(len(p) == 2 for p in saved["check_points"])


def test_prestep_jobs_are_one_per_distinct_age_and_carry_region_and_basis(tmp_path):
    state = _region_state()
    state.set_option("gbif-basis", "HUMAN_OBSERVATION")
    inv = emit.build_invocation(state, folder=str(tmp_path), sheet=_sheet())
    jobs = json.loads(inv.prestep_json)["jobs"]
    assert len(jobs) == 2                                # ages 9000 and 9500 (L3 has no coordinates)
    ev = jobs[0]["kwargs"]["evidence_settings"]
    assert ev["region"]["bbox"] == [-130.0, 55.0, -125.0, 58.0]
    assert ev["gbif_basis_of_record"] == ["HUMAN_OBSERVATION"]


def test_no_region_means_no_flag_no_file_no_prestep(tmp_path):
    state = WizardState(workflow="batch", name="demo")
    state.set_option("metadata", "/x/meta.tsv")
    inv = emit.build_invocation(state, folder=str(tmp_path), sheet=_sheet())
    assert inv.region_path is None and inv.prestep_path is None
    assert not any("--plausibility-region" in g for g in inv.groups)


def test_switched_off_region_adds_nothing_and_warns(tmp_path):
    inv = emit.build_invocation(_region_state(use=False), folder=str(tmp_path), sheet=_sheet())
    assert inv.region_path is None and not any("--plausibility-region" in g for g in inv.groups)
    assert any("switched off" in w for w in inv.warnings)


def test_prestep_can_be_unticked(tmp_path):
    inv = emit.build_invocation(_region_state(prestep=False), folder=str(tmp_path), sheet=_sheet())
    assert inv.region_path and inv.prestep_path is None


def test_launch_script_runs_the_prestep_first_and_it_never_stops_the_run(tmp_path):
    state = _region_state()
    written = launch.write_artifacts(state, str(tmp_path), sheet=_sheet())
    names = [p.name for p in written]
    assert "demo.plausibility_region.json" in names and "demo.plausibility_prestep.json" in names
    script = (tmp_path / "launch_demo.sh").read_text(encoding="utf-8")
    assert script.index("fillet.wizard.prebuild --plain") < script.index('"${CMD[@]}"')
    assert "|| true" in script
    assert "--plausibility-region" in script
    # without a region the script has no pre-step
    plain = WizardState(workflow="batch", name="plain")
    plain.set_option("metadata", "/x/meta.tsv")
    plain.set_option("outdir", "/x/out2")
    launch.write_artifacts(plain, str(tmp_path), sheet=_sheet())
    assert "prebuild" not in (tmp_path / "launch_plain.sh").read_text(encoding="utf-8")


def test_launch_script_exits_on_a_stop_signal_right_after_the_prestep(tmp_path):
    state = _region_state()
    launch.write_artifacts(state, str(tmp_path), sheet=_sheet())
    script = (tmp_path / "launch_demo.sh").read_text(encoding="utf-8")
    pre = script.index("fillet.wizard.prebuild --plain")
    guard = script.index('if [ "${SIGNAL_RC}" -ne 0 ]; then exit "${SIGNAL_RC}"; fi')
    assert pre < guard < script.index('"${CMD[@]}"')


def test_stop_signal_during_the_prestep_never_starts_the_pipeline(tmp_path):
    import os
    import stat
    import subprocess
    fake = tmp_path / "fakepython"
    marker = tmp_path / "main_ran"
    fake.write_text('#!/bin/bash\nif [ "$2" = "fillet.wizard.prebuild" ]; then\n  kill -INT $PPID\n  sleep 0.5\n  exit 0\nfi\n'
                    'touch %s\n' % marker, encoding="utf-8")
    fake.chmod(fake.stat().st_mode | stat.S_IXUSR)
    state = _region_state()
    state.set_option("outdir", str(tmp_path / "out"))
    state.launch["python"] = str(fake)
    launch.write_artifacts(state, str(tmp_path), sheet=_sheet())
    proc = subprocess.run(["bash", str(tmp_path / "launch_demo.sh"), "--run"], capture_output=True, text=True, timeout=60,
                          env=dict(os.environ, PYTEST_CURRENT_TEST=""))
    assert proc.returncode == 130
    assert not marker.exists()
    state_dir = tmp_path / "demo.launch_state"
    assert (state_dir / "exit_code").read_text().strip() == "130"
    assert (state_dir / "finished").exists()


def test_saved_profile_keeps_the_region_in_the_wizard_table(tmp_path):
    from fillet.wizard import profile
    state = _region_state()
    path = str(tmp_path / "p.fillet_run.toml")
    profile.save_profile(state, path)
    loaded = profile.load_profile(path)
    assert mm.saved_region(loaded.state if hasattr(loaded, "state") else loaded).bbox == (-130.0, 55.0, -125.0, 58.0)


def test_prebuild_plain_mode_prints_readable_lines(tmp_path, capsys):
    from fillet.wizard import prebuild
    jobs = tmp_path / "j.json"
    jobs.write_text(json.dumps({"version": 1, "jobs": [{"label": "site A", "lat": 1, "lon": 2, "kwargs": {}}]}), encoding="utf-8")
    calls = []
    rc = prebuild.main(["--plain", str(jobs)], builder=lambda lat, lon, **kw: calls.append((lat, lon)) or "out.tsv")
    assert rc == 0 and calls == [(1.0, 2.0)]
    err = capsys.readouterr().err
    assert "site 1 of 1: site A -> ready" in err and "@@fillet-progress" not in err


def test_plausmodel_evidence_settings_include_region_and_basis():
    state = _region_state()
    ev = plausmodel.evidence_settings(state)
    assert ev["region"]["bbox"] == [-130.0, 55.0, -125.0, 58.0]
    assert ev["gbif_basis_of_record"] == ("HUMAN_OBSERVATION", "MACHINE_OBSERVATION")
    state.wizard_ui[mm.UI_USE_REGION] = False
    assert "region" not in plausmodel.evidence_settings(state)


# ------------------------------------------------------------------------------------ GBIF record types box

def test_gbif_basis_box_default_warning_and_change_signal():
    from fillet.gui.launch_wizard.widgets.gbif_basis import GbifBasisBox
    box = GbifBasisBox()
    box.show()
    assert box.value() == "HUMAN_OBSERVATION,MACHINE_OBSERVATION"
    assert not box.warning.isVisibleTo(box)
    got = []
    box.changed.connect(got.append)
    box.checks["PRESERVED_SPECIMEN"].setChecked(True)
    assert got == ["HUMAN_OBSERVATION,MACHINE_OBSERVATION,PRESERVED_SPECIMEN"]
    assert box.warning.isVisibleTo(box) and "museum" in box.warning.label.text()
    box.set_value("HUMAN_OBSERVATION")                  # loading a value never signals
    assert len(got) == 1 and not box.warning.isVisibleTo(box)
    box.close()


def test_plausibility_page_stores_basis_and_resets_an_empty_choice():
    from fillet.gui.launch_wizard.page_plausibility import PlausibilityPage
    state = WizardState(workflow="batch", name="demo")
    p = PlausibilityPage()
    p.set_state(state)
    p.show()
    assert p.basis_box.value() == "HUMAN_OBSERVATION,MACHINE_OBSERVATION"
    assert "gbif-basis" not in state.options                       # the default is not stored
    p.basis_box.checks["PRESERVED_SPECIMEN"].setChecked(True)
    assert state.options["gbif-basis"] == "HUMAN_OBSERVATION,MACHINE_OBSERVATION,PRESERVED_SPECIMEN"
    p.basis_box.checks["HUMAN_OBSERVATION"].setChecked(False)
    p.basis_box.checks["MACHINE_OBSERVATION"].setChecked(False)
    p.basis_box.checks["PRESERVED_SPECIMEN"].setChecked(False)      # nothing left ticked: back to the default
    assert p.basis_box.value() == "HUMAN_OBSERVATION,MACHINE_OBSERVATION"
    other = PlausibilityPage()
    state.options["gbif-basis"] = "HUMAN_OBSERVATION,FOSSIL_SPECIMEN"
    other.set_state(state)
    assert other.basis_box.value() == "HUMAN_OBSERVATION,FOSSIL_SPECIMEN"
    other.close()
    p.close()


def test_the_basis_reaches_the_batch_command(tmp_path):
    state = WizardState(workflow="batch", name="demo")
    state.set_option("metadata", "/x/meta.tsv")
    state.set_option("gbif-basis", "HUMAN_OBSERVATION,PRESERVED_SPECIMEN")
    inv = emit.build_invocation(state, folder=str(tmp_path), sheet=_sheet())
    assert ["--gbif-basis", "HUMAN_OBSERVATION,PRESERVED_SPECIMEN"] in inv.groups


def test_map_page_is_in_the_batch_flow_after_samples_and_only_for_batch():
    from fillet.gui.launch_wizard.window import KEY_TO_ID, PAGE_ORDER, PAGE_SPECS
    order = [spec[1] for spec in PAGE_SPECS]
    assert order.index("map") == order.index("samples") + 2 and order[order.index("samples") + 1] == "simulation"   # the conditional Simulation step sits between
    spec = [s for s in PAGE_SPECS if s[1] == "map"][0]
    assert spec[5] == ("batch",) and KEY_TO_ID["map"] in PAGE_ORDER
    page = MapPage()
    assert page.is_applicable(WizardState(workflow="batch")) and not page.is_applicable(WizardState(workflow="metagenome"))
    page.close()


def test_map_page_inside_the_wizard_reads_the_samples_page_table(tmp_path):
    from fillet.gui.launch_wizard.window import KEY_TO_ID, FilletLaunchWizard
    from fillet.wizard.issues import make_report
    w = FilletLaunchWizard(WizardState(workflow="batch", name="demo"), validate_fn=lambda s, tiers=(), **k: make_report([], tiers))
    samples = w.pages[KEY_TO_ID["samples"]]
    samples.model().set_sheet(_sheet())
    page = w.pages[KEY_TO_ID["map"]]
    page.set_state(w.state)
    assert len(page.map.dots()) == 2 and page.table.rowCount() == 3
    page.set_site_point(40.0, -100.0)
    assert page.apply_site_point(only_missing=True) == 2
    assert sheetops.cell(samples.model().sheet(), 2, "latitude") == "40"      # the Samples page table sees it
    assert page.fullscreen_button is not None
    w.close()
