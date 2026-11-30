"""Offscreen tests of the sites-from-metadata block of the Plausibility page and the matching Set up a site button."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QPointF, Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QMessageBox  # noqa: E402

from fillet.gui.launch_wizard.window import KEY_TO_ID, FilletLaunchWizard  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet import dbregistry  # noqa: E402
from fillet.wizard import metasites, sitegeo  # noqa: E402
from fillet.wizard.emit import Sheet  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

COLUMNS = ["library_id", "sample_id", "r1_path", "platform", "latitude", "longitude", "age_BP"]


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


def sheet_of(rows):
    return Sheet(list(COLUMNS), [list(r) for r in rows])


THREE = [["a", "Yukon", "x", "MiSeq", "64.06", "-139.43", "20000"],
         ["b", "Chile", "x", "MiSeq", "-41.5", "-72.9", "12000"],
         ["c", "Kenya", "x", "MiSeq", "0.3", "36.1", "300"]]


@pytest.fixture
def window():
    made = []

    def build(sheet=None):
        win = FilletLaunchWizard(WizardState(workflow="batch", name="demo"), validate_fn=_no_validation)
        win.resize(1280, 900)
        win.sheet = sheet
        made.append(win)
        return win

    yield build
    for win in made:
        win.close_forced()


def open_page(win):
    page = win.pages[KEY_TO_ID["plausibility"]]
    page.set_state(win.state)
    settle()
    return page


def test_three_sites_markers_box_and_age_window(window):
    page = open_page(window(sheet_of(THREE)))
    assert [m[0] for m in page.site_map.markers()] == ["Yukon", "Chile", "Kenya"]
    assert page.sites_body.isVisibleTo(page) is True and not page.no_sites_label.isVisibleTo(page)
    d = page.derived()
    assert d.n_sites == 3 and page.site_map.bbox() == d.bbox
    assert (page.age_young.age_years(), page.age_old.age_years()) == (d.window_min, d.window_max)
    assert page.use_ages.isChecked() and not page.age_old.isEnabled()
    text = page.sites_text()
    assert "3 sites" in text and "fossil layer applies to the 2 samples" in text and "the other sample uses modern records only" in text
    assert page.west_edit.text() == metasites._fmt(d.bbox[0])


def test_editing_a_coordinate_updates_the_map_and_box(window):
    win = window(sheet_of(THREE))
    page = open_page(win)
    before = page.site_map.bbox()
    win.sheet.rows[1][4] = "-60"                                   # Chile moves south
    page.refresh_sites()
    settle()
    assert page.site_map.markers()[1][1] == -60.0
    assert page.site_map.bbox() != before and page.site_map.bbox()[1] < before[1]


def test_poll_notices_a_sheet_edit_while_the_page_is_open(window):
    win = window(sheet_of(THREE))
    page = open_page(win)
    page.show()
    win.sheet.rows[0][6] = "5"
    page._poll_sheet()
    settle()
    assert page.derived().age_min == 5 or page.derived().age_min < 300


def test_sheet_that_is_only_a_file_on_disk_is_read(window, tmp_path):
    path = tmp_path / "meta.tsv"
    path.write_text("\t".join(COLUMNS) + "\n" + "\n".join("\t".join(r) for r in THREE) + "\n")
    win = window(None)
    win.state.options["metadata"] = str(path)
    page = open_page(win)
    assert [m[0] for m in page.site_map.markers()] == ["Yukon", "Chile", "Kenya"]


def test_no_coordinates_shows_a_friendly_pointer(window):
    page = open_page(window(sheet_of([["a", "s", "x", "MiSeq", "", "", ""]])))
    assert page.no_sites_label.isVisibleTo(page) and "Samples page" in page.no_sites_label.text()
    assert not page.sites_body.isVisibleTo(page)
    assert page.site_map.markers() == []


def test_no_sheet_at_all_is_also_friendly(window):
    page = open_page(window(None))
    assert page.no_sites_label.isVisibleTo(page) and not page.sites_body.isVisibleTo(page)


def test_invalid_rows_are_reported_not_fatal(window):
    rows = THREE + [["d", "Bad", "x", "MiSeq", "200", "10", "10"]]
    page = open_page(window(sheet_of(rows)))
    assert len(page.site_map.markers()) == 3
    assert page.sites_problems.isVisibleTo(page) and "Bad" in page.sites_problems.text()


def test_typed_edges_make_a_manual_box_and_reset_returns_to_auto(window):
    page = open_page(window(sheet_of(THREE)))
    auto = page.site_map.bbox()
    for edit, text in zip((page.west_edit, page.south_edit, page.east_edit, page.north_edit), ("-150", "-50", "40", "70")):
        edit.setText(text)
        edit.textEdited.emit(text)
    assert page.box_is_manual() and page.site_map.bbox() == (-150.0, -50.0, 40.0, 70.0)
    assert "west -150" in page.sites_text() and page.reset_box_button.isEnabled()
    page.reset_box_button.click()
    assert not page.box_is_manual() and page.site_map.bbox() == auto


def test_drawing_a_box_on_the_map_replaces_the_auto_box(window):
    page = open_page(window(sheet_of(THREE)))
    page.draw_button.setChecked(True)
    assert page.site_map.mode() == "bbox"
    page.site_map.bboxChanged.emit(-10.0, -10.0, 10.0, 10.0)
    assert page.box_is_manual() and not page.draw_button.isChecked() and page.site_map.mode() == "pan"
    assert page.effective_bbox() == (-10.0, -10.0, 10.0, 10.0)


def test_margin_changes_the_auto_box_only(window):
    page = open_page(window(sheet_of(THREE)))
    core = page.derived().core_bbox
    page.margin_spin.setValue(0.0)
    assert page.effective_bbox() == core
    page.margin_spin.setValue(10.0)
    assert page.effective_bbox()[0] == pytest.approx(core[0] - 10.0)


def test_age_toggle_lets_the_user_choose_a_window_and_updates_the_palaeo_sentence(window):
    page = open_page(window(sheet_of(THREE)))
    page.use_ages.setChecked(False)
    assert page.age_old.isEnabled()
    page.age_old.set_age_years(300)
    page.age_old.age_changed.emit(300)
    assert page.effective_window()[1] == 300
    assert "not used" in page.sites_text()
    page.age_old.age_changed.emit(30000)
    page.age_old.set_age_years(30000)
    page.age_old.age_changed.emit(30000)
    assert "age window" in page.sites_text()
    page.use_ages.setChecked(True)
    assert page.age_old.age_years() == page.derived().window_max


def test_all_modern_samples_say_the_palaeo_layer_is_not_used(window):
    rows = [["a", "s", "x", "MiSeq", "10", "20", "50"], ["b", "t", "x", "MiSeq", "11", "21", "0"]]
    page = open_page(window(sheet_of(rows)))
    assert "fossil layer is not used" in page.sites_text()


def test_dateline_sites_give_a_crossing_box_on_the_map(window):
    rows = [["a", "s", "x", "MiSeq", "60", "170", "9000"], ["b", "t", "x", "MiSeq", "65", "-170", "9000"]]
    page = open_page(window(sheet_of(rows)))
    box = page.site_map.bbox()
    assert box[0] > box[2] and "crosses the 180 degree line" in page.sites_text()


def test_copy_states_palaeo_use_and_that_the_step_is_recommended(window):
    page = open_page(window(None))
    assert "highly recommended" in page.intro.text()
    assert "Neotoma" in page.palaeo_intro.text() and "offline" in page.palaeo_intro.text() and "500 years" in page.palaeo_intro.text()


def test_every_new_control_has_a_tooltip(window):
    page = open_page(window(sheet_of(THREE)))
    for w in (page.west_edit, page.south_edit, page.east_edit, page.north_edit, page.margin_spin, page.draw_button,
              page.reset_box_button, page.fit_button, page.use_ages, page.age_young, page.age_old,
              page.build_sites_button, page.site_map, page.radio_per, page.radio_regional, page.radio_none):
        assert w.toolTip().strip(), w.accessibleName()


def test_build_from_sites_opens_set_up_a_site_prefilled_and_keeps_the_run(window):
    win = window(sheet_of(THREE))
    page = open_page(win)
    prefill = page.site_prefill()
    assert prefill["mode"] == "bbox" and prefill["age_years"] == 20000.0
    assert page.build_from_sites() is True
    settle()
    assert win.in_setup_subflow() and win.currentId() == KEY_TO_ID["site"]
    site = win.pages[KEY_TO_ID["site"]]
    assert site.mode() == "bbox" and site.name_edit.text() == "metadata_sites"
    assert float(site.west_edit.text()) == pytest.approx(prefill["bbox"][0], abs=1e-4)
    assert win.origin_run()["sheet"] is not None


def test_single_site_prefill_is_a_point(window):
    win = window(sheet_of(THREE[:1]))
    page = open_page(win)
    assert page.site_prefill()["mode"] == "point"


def test_set_up_a_site_offers_use_sites_from_my_sample_metadata(window):
    win = window(sheet_of(THREE))
    assert win.start_setup("prepare-site") is True
    settle()
    site = win.pages[KEY_TO_ID["site"]]
    assert site.meta_box.isVisibleTo(site) and "3 sites found" in site.meta_label.text()
    assert site.use_metadata_sites() is True
    assert site.mode() == "bbox" and site.age.age_years() == 20000
    assert site.name_edit.text() == "site"            # a name that is already there is kept
    assert win.state.site["mode"] == "bbox" and win.state.site["age_years"] == 20000.0


def test_set_up_a_site_hides_the_button_without_a_run_or_without_sites(window):
    win = window(None)
    assert win.start_setup("prepare-site") is True
    settle()
    assert not win.pages[KEY_TO_ID["site"]].meta_box.isVisibleTo(win.pages[KEY_TO_ID["site"]])
    win2 = window(sheet_of([["a", "s", "x", "MiSeq", "", "", ""]]))
    assert win2.start_setup("prepare-site") is True
    settle()
    assert not win2.pages[KEY_TO_ID["site"]].meta_box.isVisibleTo(win2.pages[KEY_TO_ID["site"]])


def test_site_map_marker_hover_names_the_sample(window):
    page = open_page(window(sheet_of(THREE)))
    page.site_map.resize(600, 400)
    page.site_map.fit_to_markers()
    pos = page.site_map.lonlat_to_widget(-139.43, 64.06)
    assert page.site_map.marker_near(pos) == "Yukon"
    assert "Site: Yukon" in page.site_map.hover_text(pos)
    assert page.site_map.marker_near(QPointF(0, 0)) is None
