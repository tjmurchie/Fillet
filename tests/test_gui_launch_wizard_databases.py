"""Tests of the registry panel on the Databases page and of the wizard branding (icon, logo, splash).

The registry file is redirected with ``FILLET_DB_REGISTRY`` into a temporary folder, so the real registry is never read
or written. Every registry read, scan, register and forget runs on the worker, so the tests settle with ``wait_for_tasks()``
(twice where one result starts the next job). Nothing here starts a pipeline or touches the network.
"""
from __future__ import annotations

import os
import re
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QFileDialog, QMessageBox, QWizard  # noqa: E402

from dbregistry_support import make_kraken, make_nt, make_taxonomy  # noqa: E402
from fillet import dbregistry as R  # noqa: E402
from fillet.gui.launch_wizard import app as wizard_app  # noqa: E402
from fillet.gui.launch_wizard import assets  # noqa: E402
from fillet.gui.launch_wizard.page_databases import DatabasesPage  # noqa: E402
from fillet.gui.launch_wizard.window import FilletLaunchWizard  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import dbchoice  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture
def registry_file(tmp_path, monkeypatch):
    """Redirect the registry to a temporary file (not created yet)."""
    path = tmp_path / "cfg" / "databases.json"
    monkeypatch.setenv(R.ENV_VAR, str(path))
    return path


def settle(ms: int = 220):
    QTest.qWait(ms)
    assert wait_for_tasks(10)
    QTest.qWait(10)
    assert wait_for_tasks(10)


def _type(field, text: str):
    field.edit.clear()
    QTest.keyClicks(field.edit, text)


def _make_dbs(tmp_path, kraken: bool = True) -> Path:
    root = tmp_path / "dbs"
    tax = make_taxonomy(root, "2026-06-11", dump_date="2026-06-12")
    make_nt(root, "2026-06-11")
    make_nt(root, "2026-07-20", manifest_date="2026-07-20")
    if kraken:
        make_kraken(root, "KrakenUniq-RefKingKeep_NT2026-07-20", "2026-07-20", tax)
    return root


def _register_all(root: Path) -> None:
    R.register_scan(R.scan([str(root)]))


def _page(tmp_path, workflow: str = "batch"):
    state = WizardState(workflow=workflow, name="b")
    state.profile_path = str(tmp_path / "p.toml")             # not a fresh run: no settings prefill
    page = DatabasesPage()
    page.set_state(state)
    settle()
    return page, state


def _kraken_combo_index(box) -> int:
    return next(i for i, c in enumerate(box.combinations()) if c.kraken is not None)


@pytest.fixture
def make_window():
    made = []

    def build(**kw):
        win = FilletLaunchWizard(WizardState(workflow="batch", name="demo"),
                                 validate_fn=lambda state, tiers=(), **k: make_report([], tiers), **kw)
        win.resize(1280, 800)
        made.append(win)
        return win

    yield build
    for win in made:
        win.close_forced()


# ------------------------------------------------------------------------------------------- empty and unreadable

def test_empty_registry_says_so_and_typing_still_works(tmp_path, registry_file):
    page, state = _page(tmp_path)
    box = page.registry_box
    assert box.row_count() == 0 and "No databases are registered yet" in box.status.text()
    assert not box.combo.isEnabled() and not box.use_button.isEnabled()
    assert not box.forget_button.isEnabled() and not box.register_button.isEnabled()
    _type(page.nodes, "/t/2026-06-11/nodes.dmp")
    assert state.options["nodes"] == "/t/2026-06-11/nodes.dmp"
    assert not registry_file.exists()                          # reading never creates the registry


def test_unreadable_registry_is_reported_and_does_not_block(tmp_path, registry_file):
    registry_file.parent.mkdir(parents=True)
    registry_file.write_text("{not json", encoding="utf-8")
    page, state = _page(tmp_path)
    box = page.registry_box
    assert box.row_count() == 0 and "could not be read" in box.status.text()
    assert box.status.property("role") == "warn"
    _type(page.blast, "/nt/2026-07-20")
    assert state.options["blast-db-dir"] == "/nt/2026-07-20"
    assert registry_file.read_text(encoding="utf-8") == "{not json"      # left exactly as it was


def test_a_failing_registry_read_falls_back_to_the_empty_message(tmp_path, registry_file, monkeypatch):
    def boom(path=None):
        raise RuntimeError("disk on fire")
    monkeypatch.setattr(R, "load", boom)
    page, _state = _page(tmp_path)
    assert page.registry_box.row_count() == 0 and "disk on fire" in page.registry_box.status.text()
    assert not page.registry_box.use_button.isEnabled()


# ------------------------------------------------------------------------------------------- list and badges

def test_registered_databases_are_listed_with_snapshot_badges(tmp_path, registry_file):
    root = _make_dbs(tmp_path)
    _register_all(root)
    page, _state = _page(tmp_path)
    box = page.registry_box
    assert box.row_ids() == ["nt-2026-06-11", "nt-2026-07-20", "tax-2026-06-11", "kraken-NT2026-07-20"]
    by_id = {box.row_texts(i)[1]: box.row_texts(i) for i in range(box.row_count())}
    assert by_id["nt-2026-07-20"][2] == "snapshot 2026-07-20 (manifest)"
    assert by_id["nt-2026-06-11"][2] == "snapshot 2026-06-11 (from folder name)"
    assert re.fullmatch(r"(dump|file date) \d{4}-\d\d-\d\d \(folder 2026-06-11\)", by_id["tax-2026-06-11"][2])
    assert by_id["kraken-NT2026-07-20"][2] == "built from NT 2026-07-20, taxonomy 2026-06-12 (manifest); built 2026-09-09"
    assert by_id["nt-2026-07-20"][0] == "NT BLAST database" and by_id["nt-2026-07-20"][4] == "discovered"
    assert "4 registered" in box.status.text()


def test_a_vanished_folder_is_flagged_in_the_list(tmp_path, registry_file):
    root = _make_dbs(tmp_path)
    _register_all(root)
    (root / "taxdb" / "2026-06-11").rename(root / "taxdb" / "moved-away")
    page, _state = _page(tmp_path)
    box = page.registry_box
    flagged = [box.row_texts(i) for i in range(box.row_count()) if "folder missing" in box.row_texts(i)[4]]
    assert [row[1] for row in flagged] == ["tax-2026-06-11"], "a registered path that no longer exists must be marked"


# ------------------------------------------------------------------------------------------- suggestions and skew

def test_suggested_sets_show_the_skew_line_per_set(tmp_path, registry_file):
    root = _make_dbs(tmp_path)
    _register_all(root)
    page, _state = _page(tmp_path)
    box = page.registry_box
    assert box.combo.isEnabled() and box.use_button.isEnabled() and box.combo.count() == len(box.combinations())
    box.combo.setCurrentIndex(0)
    assert box.combinations()[0].skew.level == "none" and box.skew_label.text() == "The dates of this set agree."
    i = _kraken_combo_index(box)
    box.combo.setCurrentIndex(i)
    assert box.combo.itemText(i).endswith("(date skew noted)")
    assert box.skew_label.text().startswith("Note: date skew, recorded in the Kraken build manifest")
    assert box.skew_label.property("role") == "dim"


def test_unrecorded_skew_is_a_warning_never_an_error(tmp_path, registry_file):
    root = _make_dbs(tmp_path, kraken=False)
    _register_all(root)
    page, _state = _page(tmp_path)
    box = page.registry_box
    levels = [c.skew.level for c in box.combinations()]
    assert "warning" in levels and "error" not in levels
    box.combo.setCurrentIndex(levels.index("warning"))
    assert box.skew_label.text().startswith("Check the dates: unrecorded date skew")
    assert box.skew_label.property("role") == "warn"


# ------------------------------------------------------------------------------------------- choosing a set

def test_using_a_set_fills_the_fields_and_records_ids_and_dates(tmp_path, registry_file):
    root = _make_dbs(tmp_path)
    _register_all(root)
    page, state = _page(tmp_path)
    seen = []
    page.state_changed.connect(seen.append)
    box = page.registry_box
    box.combo.setCurrentIndex(_kraken_combo_index(box))
    box.use_button.click()
    settle()
    paths = {e.id: e.path for e in R.load().entries}
    assert state.options["blast-db-dir"] == paths["nt-2026-07-20"]
    assert state.options["nodes"] == paths["tax-2026-06-11"] + "/nodes.dmp" and state.options["names"] == paths["tax-2026-06-11"] + "/names.dmp"
    assert state.options["kraken-db"] == paths["kraken-NT2026-07-20"]
    block = state.provenance["db_choice"]
    assert block["nt_id"] == "nt-2026-07-20" and block["nt_snapshot_date"] == "2026-07-20"
    assert block["taxonomy_id"] == "tax-2026-06-11" and block["taxonomy_date"] == "2026-06-12"
    assert block["kraken_id"] == "kraken-NT2026-07-20" and block["skew_level"] == "info"
    assert page.blast.text() == paths["nt-2026-07-20"] and page.kraken.text() == paths["kraken-NT2026-07-20"]
    assert page.nodes.text().endswith("nodes.dmp") and "databases" in seen
    assert box.choice_label.text().startswith("Chosen from the registry: NT nt-2026-07-20 (snapshot 2026-07-20)")
    assert box.skew_label.text().startswith("Note: date skew")
    assert page.last_skipped == []


def test_typing_a_path_by_hand_clears_the_recorded_choice(tmp_path, registry_file):
    root = _make_dbs(tmp_path)
    _register_all(root)
    page, state = _page(tmp_path)
    box = page.registry_box
    box.combo.setCurrentIndex(_kraken_combo_index(box))
    box.use_button.click()
    settle()
    assert "db_choice" in state.provenance
    _type(page.blast, "/my/own/nt")
    assert "db_choice" not in state.provenance and state.options["blast-db-dir"] == "/my/own/nt"
    assert box.choice_label.text() == ""


def test_editing_an_unrelated_field_keeps_the_recorded_choice(tmp_path, registry_file):
    root = _make_dbs(tmp_path)
    _register_all(root)
    page, state = _page(tmp_path)
    box = page.registry_box
    box.combo.setCurrentIndex(_kraken_combo_index(box))
    box.use_button.click()
    settle()
    page.adv_kraken2.setChecked(True)
    page.kraken2_ack.setChecked(True)
    _type(page.taxonomy_tsv, "/some/tax.tsv")
    assert "db_choice" in state.provenance


def test_set_state_on_a_profile_with_a_choice_shows_it(tmp_path, registry_file):
    root = _make_dbs(tmp_path)
    _register_all(root)
    page, state = _page(tmp_path)
    sel = dbchoice.select(R.load(), nt="nt-2026-07-20", taxonomy="tax-2026-06-11")
    dbchoice.apply_selection(state, sel)
    page.set_state(state)
    settle()
    assert page.registry_box.choice_label.text().startswith("Chosen from the registry")


def test_a_set_whose_folder_vanished_still_applies_and_warns(tmp_path, registry_file):
    root = _make_dbs(tmp_path, kraken=False)
    _register_all(root)
    entry = next(e for e in R.load().entries if e.id == "nt-2026-07-20")
    Path(entry.path).rename(Path(entry.path).with_name("moved"))
    page, state = _page(tmp_path)
    box = page.registry_box
    box.combo.setCurrentIndex(next(i for i, c in enumerate(box.combinations()) if c.nt is not None and c.nt.id == "nt-2026-07-20"))
    box.use_button.click()
    settle()
    assert "no longer exists" in box.skew_label.text() and box.skew_label.property("role") == "warn"
    assert state.options["blast-db-dir"] == entry.path


def test_classify_leaves_out_the_options_it_does_not_use(tmp_path, registry_file):
    root = _make_dbs(tmp_path)
    _register_all(root)
    page, state = _page(tmp_path, workflow="classify")
    box = page.registry_box
    box.combo.setCurrentIndex(_kraken_combo_index(box))
    box.use_button.click()
    settle()
    assert "blast-db-dir" in state.options and "nodes" in state.options
    assert ("kraken-db" in page.last_skipped) == ("kraken-db" not in state.options)


# ------------------------------------------------------------------------------------------- scan, register, forget

def test_scan_only_reads_and_register_is_the_only_write(tmp_path, registry_file):
    root = _make_dbs(tmp_path)
    page, _state = _page(tmp_path)
    box = page.registry_box
    registered = []
    box.registry_changed.connect(lambda: registered.append(True))
    box.scan_folder(str(root))
    settle()
    assert box.row_count() == 4 and all(box.row_texts(i)[4] == "found (not checked)" for i in range(4))
    assert "4 new, 0 already registered" in box.status.text()
    assert not registry_file.exists() and registered == []     # a scan never writes
    assert box.register_button.isEnabled()
    box.register_button.click()
    settle()
    settle()
    assert registry_file.exists() and len(R.load().entries) == 4 and registered == [True]
    assert box.row_count() == 4 and all(box.row_texts(i)[4] == "discovered" for i in range(4))
    assert not box.register_button.isEnabled()


def test_scan_dialog_uses_the_chosen_folder_and_cancel_does_nothing(tmp_path, registry_file, monkeypatch):
    root = _make_dbs(tmp_path)
    page, _state = _page(tmp_path)
    box = page.registry_box
    monkeypatch.setattr(QFileDialog, "getExistingDirectory", staticmethod(lambda *a, **k: ""))
    box.scan_dialog()
    settle()
    assert box.row_count() == 0
    monkeypatch.setattr(QFileDialog, "getExistingDirectory", staticmethod(lambda *a, **k: str(root)))
    box.scan_dialog()
    settle()
    assert box.row_count() == 4 and not registry_file.exists()


def test_register_takes_only_the_selected_found_rows(tmp_path, registry_file):
    root = _make_dbs(tmp_path)
    page, _state = _page(tmp_path)
    box = page.registry_box
    box.scan_folder(str(root))
    settle()
    box.select_row(0)
    box.register_button.click()
    settle()
    settle()
    assert len(R.load().entries) == 1
    assert "3 found by the last scan" in box.status.text() or box.row_count() == 4


def test_scan_of_an_already_registered_tree_reports_no_new_databases(tmp_path, registry_file):
    root = _make_dbs(tmp_path)
    _register_all(root)
    page, _state = _page(tmp_path)
    box = page.registry_box
    box.scan_folder(str(root))
    settle()
    assert "0 new, 4 already registered" in box.status.text() and not box.register_button.isEnabled()
    assert box.row_count() == 4                                # only the registered rows


def test_scan_of_an_unreadable_folder_reports_instead_of_raising(tmp_path, registry_file):
    page, _state = _page(tmp_path)
    page.registry_box.scan_folder(str(tmp_path / "does-not-exist"))
    settle()
    assert "0 new" in page.registry_box.status.text() or "failed" in page.registry_box.status.text()


def test_forget_removes_the_registry_entry_but_not_the_files(tmp_path, registry_file, monkeypatch):
    root = _make_dbs(tmp_path)
    _register_all(root)
    page, _state = _page(tmp_path)
    box = page.registry_box
    assert not box.forget_button.isEnabled()
    target = R.load().find("nt-2026-06-11")
    box.select_row(box.row_ids().index("nt-2026-06-11"))
    assert box.forget_button.isEnabled()
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.StandardButton.No))
    box.forget_button.click()
    settle()
    assert R.load().find("nt-2026-06-11") is not None
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.StandardButton.Yes))
    box.forget_button.click()
    settle()
    settle()
    assert R.load().find("nt-2026-06-11") is None and len(R.load().entries) == 3
    assert Path(target.path).is_dir()                          # the database itself is untouched
    assert "nt-2026-06-11" not in box.row_ids()


def test_forget_is_not_offered_for_a_found_row(tmp_path, registry_file):
    root = _make_dbs(tmp_path)
    page, _state = _page(tmp_path)
    box = page.registry_box
    box.scan_folder(str(root))
    settle()
    box.select_row(0)
    assert not box.forget_button.isEnabled()


def test_refresh_picks_up_changes_made_outside_the_wizard(tmp_path, registry_file):
    root = _make_dbs(tmp_path)
    page, _state = _page(tmp_path)
    assert page.registry_box.row_count() == 0
    _register_all(root)
    page.registry_box.refresh_button.click()
    settle()
    assert page.registry_box.row_count() == 4


# ------------------------------------------------------------------------------------------- branding

def test_window_has_icon_stepper_logo_and_watermark(make_window):
    win = make_window()
    assert not win.windowIcon().isNull()
    pm = win.stepper.logo.pixmap()
    assert pm is not None and not pm.isNull() and win.stepper.logo.isVisibleTo(win.stepper)
    # the side widget carries the logo; a watermark would be painted behind the step list
    assert win.pixmap(QWizard.WizardPixmap.WatermarkPixmap).isNull()


def test_missing_assets_degrade_without_an_exception(make_window, tmp_path, monkeypatch):
    monkeypatch.setattr(assets, "resources_dir", lambda: tmp_path / "nowhere")
    win = make_window()
    assert win.windowIcon().isNull()
    pm = win.stepper.logo.pixmap()
    assert pm is None or pm.isNull()
    assert not win.stepper.logo.isVisibleTo(win.stepper)
    assert win.pixmap(QWizard.WizardPixmap.WatermarkPixmap).isNull()
    assert wizard_app.make_splash(environ={}) is None


def test_splash_is_built_with_a_picture_and_dismissed_by_a_key_or_a_click():
    splash = wizard_app.make_splash(environ={})
    assert splash is not None and not splash.pixmap().isNull()
    splash.show()
    QTest.qWait(30)
    assert splash.isVisible()
    QTest.keyClick(splash, Qt.Key.Key_A)
    assert not splash.isVisible()
    other = wizard_app.make_splash(environ={})
    other.show()
    QTest.qWait(30)
    QTest.mouseClick(other, Qt.MouseButton.LeftButton)
    assert not other.isVisible()


def test_splash_is_off_for_smoke_runs_and_when_disabled():
    assert wizard_app.make_splash(environ={"FILLET_WIZARD_AUTOCLOSE_MS": "1500"}) is None
    assert wizard_app.make_splash(environ={"FILLET_WIZARD_NO_SPLASH": "1"}) is None
    assert wizard_app.make_splash(environ={"FILLET_WIZARD_NO_SPLASH": "0"}) is not None


def test_splash_with_no_picture_is_skipped(monkeypatch, tmp_path):
    monkeypatch.setattr(assets, "resources_dir", lambda: tmp_path)
    assert wizard_app.make_splash(environ={}) is None
