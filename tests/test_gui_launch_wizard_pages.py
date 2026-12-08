"""Tests of the Mode, Samples, Databases and Prepare-databases pages and the widgets they use (PathField, sheet model).

Every file check, sheet parse and database inspection runs on the worker, so the tests settle with
``wait_for_tasks()``. Nothing here starts a real pipeline; the window is built with a stand-in validator unless a test
says otherwise.
"""
from __future__ import annotations

import gzip
import json
import os
import re
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QMimeData, QSettings, Qt, QUrl  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QFileDialog, QMessageBox  # noqa: E402

import wizard_golden_support as gold  # noqa: E402
from fillet.gui.launch_wizard import page_databases as pdb_module  # noqa: E402
from fillet.gui.launch_wizard.page_databases import DatabasesPage  # noqa: E402
from fillet.gui.launch_wizard.page_mode import ModePage  # noqa: E402
from fillet.gui.launch_wizard.page_prepare_dbs import PrepareDbsPage  # noqa: E402
from fillet.gui.launch_wizard.page_samples import SamplesPage  # noqa: E402
from fillet.gui.launch_wizard.widgets.path_field import PathField, PathListField, local_paths  # noqa: E402
from fillet.gui.launch_wizard.widgets.sample_table import R_CHECK, R_DISPLAY, R_EDIT, SheetModel  # noqa: E402
from fillet.gui.launch_wizard.window import FilletLaunchWizard, KEY_TO_ID  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import launch, sheetops  # noqa: E402
from fillet.wizard.emit import Sheet, read_sheet, sheet_to_tsv  # noqa: E402
from fillet.wizard.issues import issue, make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402
from fillet.wizard.validate import validate  # noqa: E402

FIXTURE = (
    "Library ID\tsample_id\tplatform\tr1_path\tr2_path\tAGE_YEARS_BP\tsite_country\tlab_comment\tinclude\tis_control\tudg_treatment\n"
    "libA\tsA\tMiSeq\t/reads/a_R1.fastq.gz\t/reads/a_R2.fastq.gz\t13000\tChile\t\"kept: odd, \"\"quoted\"\"\"\tTRUE\tFALSE\tnone\n"
    "libB\t\tNextSeq1000\t/reads/b_R1.fastq.gz\t\t0013000\tPeru\t\tFALSE\tFALSE\t\n"
    "ctl1\tctl1\tMiSeq\t/reads/c_R1.fastq.gz\t\t\t\t\t\tTRUE\tunknown\n"
)


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _sheet_file(tmp_path, text=FIXTURE, name="sheet.tsv"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8", newline="")
    return str(path)


def settle(ms: int = 220):
    """Let the debounce timers fire and every worker result be delivered."""
    QTest.qWait(ms)
    assert wait_for_tasks(10)
    QTest.qWait(10)


def type_into(field: PathField, text: str):
    field.edit.clear()
    QTest.keyClicks(field.edit, text)


def _no_validation(state, tiers=(), **kwargs):
    return make_report([], tiers)


# ------------------------------------------------------------------------------------------- PathField

def test_path_field_status_glyphs_for_file_dir_missing_and_wrong_type(tmp_path):
    f = tmp_path / "a.txt"
    f.write_text("x")
    file_field = PathField("file")
    dir_field = PathField("dir")
    new_field = PathField("dir", must_exist=False)
    for fld, text, status, glyph in ((file_field, str(f), "ok", "✓"), (file_field, str(tmp_path / "nope"), "missing", "✕"),
                                     (file_field, str(tmp_path), "wrong_type", "!"), (dir_field, str(tmp_path), "ok", "✓"),
                                     (dir_field, str(f), "wrong_type", "!"), (new_field, str(tmp_path / "new"), "new", "+"),
                                     (file_field, "", "empty", "")):
        fld.set_path(text)
        settle()
        assert (fld.status(), fld.glyph.text()) == (status, glyph), text


def test_path_field_expands_tilde_for_the_check_but_keeps_the_text(tmp_path, monkeypatch):
    (tmp_path / "x.txt").write_text("x")
    monkeypatch.setenv("HOME", str(tmp_path))
    fld = PathField("file")
    fld.set_path("~/x.txt")
    settle()
    assert fld.text() == "~/x.txt" and fld.resolved() == str(tmp_path / "x.txt") and fld.status() == "ok"


def test_path_field_emits_only_for_user_edits(tmp_path):
    fld = PathField("file")
    seen = []
    fld.changed.connect(seen.append)
    fld.set_path("/programmatic")
    assert seen == []
    assert fld.edit.cursorPosition() == 0                  # a programmatic path shows its beginning
    fld.edit.end(False)
    QTest.keyClicks(fld.edit, "/u")
    assert seen[-1].endswith("/u")
    fld.set_path("/again", emit=True)
    assert seen[-1] == "/again"


def test_path_field_browse_uses_the_dialog_for_each_mode(monkeypatch, tmp_path):
    seen = []
    monkeypatch.setattr(QFileDialog, "getOpenFileName", staticmethod(lambda *a, **k: (seen.append("file") or str(tmp_path / "f"), "")))
    monkeypatch.setattr(QFileDialog, "getExistingDirectory", staticmethod(lambda *a, **k: seen.append("dir") or str(tmp_path)))
    f, d = PathField("file"), PathField("dir")
    got = []
    f.changed.connect(got.append)
    d.changed.connect(got.append)
    f.browse()
    d.browse()
    assert seen == ["file", "dir"] and got == [str(tmp_path / "f"), str(tmp_path)]
    assert f.text() == str(tmp_path / "f")


def test_path_field_takes_dropped_paths(tmp_path):
    mime = QMimeData()
    mime.setUrls([QUrl.fromLocalFile(str(tmp_path / "one.tsv")), QUrl.fromLocalFile(str(tmp_path / "two.tsv"))])
    assert local_paths(mime) == [str(tmp_path / "one.tsv"), str(tmp_path / "two.tsv")]
    fld = PathField("file")
    got, dropped = [], []
    fld.changed.connect(got.append)
    fld.dropped.connect(dropped.append)
    fld._on_drop(local_paths(mime))
    assert fld.text() == str(tmp_path / "one.tsv") and got == [str(tmp_path / "one.tsv")]
    assert len(dropped[0]) == 2
    lst = PathListField()
    lst.add_paths(local_paths(mime))
    assert lst.paths() == [str(tmp_path / "one.tsv"), str(tmp_path / "two.tsv")]


def test_path_field_provenance_badge_and_option_id():
    fld = PathField("dir")
    assert fld.badge.isHidden()
    fld.set_provenance("from folder name")
    assert fld.provenance() == "from folder name" and not fld.badge.isHidden()
    fld.set_option_id("nodes")
    assert fld.edit.property("option_id") == "nodes"
    fld.set_provenance("")
    assert fld.badge.isHidden()


def test_path_list_field_add_remove_and_dedupe(tmp_path):
    lst = PathListField()
    got = []
    lst.changed.connect(got.append)
    lst.add_paths(["/a", "/b", "/a"])
    assert lst.paths() == ["/a", "/b"]
    lst.list.item(0).setSelected(True)
    lst.remove_selected()
    assert lst.paths() == ["/b"] and got[-1] == ["/b"]


# ------------------------------------------------------------------------------------------- Mode page

def test_mode_page_round_trip_for_every_choice():
    page = ModePage()
    for wf, from_stage, mode in (("batch", None, "batch"), ("metagenome", None, "single"), ("classify", None, "reclassify"),
                                 ("metagenome", "classify", "reclassify"), ("prepare-databases", None, "prepare")):
        state = WizardState(workflow=wf, name="run_1", description="line one\nline two")
        if from_stage:
            state.options["from-stage"] = from_stage
        page.set_state(state)
        assert page.selected_mode() == mode and page.name_edit.text() == "run_1"
        assert page.description_edit.toPlainText() == "line one\nline two"
        out = WizardState(workflow="batch")
        out.options = dict(state.options)
        page.get_state(out)
        assert out.workflow == wf and out.name == "run_1" and out.description == "line one\nline two"
        assert out.options.get("from-stage") == state.options.get("from-stage")


def test_mode_page_choosing_a_card_changes_the_workflow_at_once():
    state = WizardState(workflow="batch", name="x")
    page = ModePage()
    page.set_state(state)
    got = []
    page.state_changed.connect(got.append)
    page._radios["single"].setChecked(True)
    assert state.workflow == "metagenome" and "workflow" in got
    page._radios["reclassify"].setChecked(True)
    assert state.workflow == "classify" and not page._sub_box.isHidden()
    page._sub_radios["metagenome"].setChecked(True)
    assert state.workflow == "metagenome" and state.options["from-stage"] == "classify"
    page._radios["prepare"].setChecked(True)
    assert state.workflow == "prepare-databases" and page._sub_box.isHidden()


def test_mode_page_run_name_validation_message():
    state = WizardState(workflow="batch", name="")
    page = ModePage()
    page.set_state(state)
    assert page.name_error.isHidden()
    QTest.keyClicks(page.name_edit, "bad name")
    assert not page.name_error.isHidden() and "space" in page.name_error.text()
    assert state.name == "bad name"                         # kept; the validator and the file prefix handle it
    page.name_edit.clear()
    QTest.keyClicks(page.name_edit, "good-name_1")
    assert page.name_error.isHidden() and state.name == "good-name_1"


def test_mode_page_lists_values_that_stop_applying_without_deleting_them():
    state = WizardState(workflow="batch", name="x")
    state.set_option("metadata", "/m.tsv")
    state.set_option("shared-db", False)
    page = ModePage()
    page.set_state(state)
    assert page.note_box.isHidden()
    page._radios["single"].setChecked(True)
    assert not page.note_box.isHidden() and "2 settings do not apply" in page.note_box.label.text()
    assert state.options["metadata"] == "/m.tsv" and state.options["shared-db"] is False
    page._radios["batch"].setChecked(True)
    assert page.note_box.isHidden()


# ------------------------------------------------------------------------------------------- sheet model

def test_sheet_model_shows_every_column_in_all_and_a_subset_in_essential(tmp_path):
    sheet = read_sheet(_sheet_file(tmp_path))
    model = SheetModel(sheet)
    assert model.columnCount() == len(sheet.columns) and model.column_name(0) == "Library ID"
    model.set_column_set("Essential")
    shown = [model.column_name(c) for c in range(model.columnCount())]
    assert "lab_comment" not in shown and "AGE_YEARS_BP" not in shown and shown[0] == "Library ID"
    model.set_column_set("Ecology")
    assert [model.column_name(c) for c in range(model.columnCount())][:3] == ["Library ID", "AGE_YEARS_BP", "site_country"]
    assert "read as age_BP" in model.headerData(1, Qt.Orientation.Horizontal, Qt.ItemDataRole.ToolTipRole)
    model.set_column_set("All")
    lab = [model.column_name(c) for c in range(model.columnCount())].index("lab_comment")
    assert "not a Fillet column" in model.headerData(lab, Qt.Orientation.Horizontal, Qt.ItemDataRole.ToolTipRole)


def test_sheet_model_edits_write_back_and_mark_the_sheet_edited(tmp_path):
    sheet = read_sheet(_sheet_file(tmp_path))
    model = SheetModel(sheet)
    edited = []
    model.edited.connect(lambda: edited.append(1))
    col = sheet.columns.index("platform")
    assert model.data(model.index(0, col), R_EDIT) == "MiSeq" and not sheet.edited
    assert model.setData(model.index(0, col), "NovaSeqX", R_EDIT)
    assert sheet.rows[0][col] == "NovaSeqX" and sheet.edited and edited == [1]
    model.setData(model.index(0, col), "NovaSeqX", R_EDIT)       # same text: no new edit
    assert edited == [1]


def test_sheet_model_check_boxes_keep_untouched_text_and_write_true_false(tmp_path):
    sheet = read_sheet(_sheet_file(tmp_path, FIXTURE.replace("TRUE\tFALSE\tnone", "yes\t0\tnone")))
    model = SheetModel(sheet)
    inc, ctl = sheet.columns.index("include"), sheet.columns.index("is_control")
    assert model.data(model.index(0, inc), R_CHECK) == Qt.CheckState.Checked
    assert model.data(model.index(0, ctl), R_CHECK) == Qt.CheckState.Unchecked
    assert model.data(model.index(0, inc), R_DISPLAY) == "" and sheet.rows[0][inc] == "yes"
    model.setData(model.index(0, inc), Qt.CheckState.Unchecked, R_CHECK)
    assert sheet.rows[0][inc] == "FALSE"
    model.setData(model.index(0, inc), Qt.CheckState.Checked, R_CHECK)
    assert sheet.rows[0][inc] == "TRUE"
    blank_include = sheet.rows[2][inc]
    assert blank_include == "" and model.data(model.index(2, inc), R_CHECK) == Qt.CheckState.Checked    # blank include means yes


def test_sheet_model_short_rows_and_path_glyphs(tmp_path):
    sheet = Sheet(columns=["library_id", "r1_path"], rows=[["a"], ["b", "/x/r1.fq"]])
    model = SheetModel(sheet)
    assert model.data(model.index(0, 1), R_EDIT) == ""
    model.set_path_status({"/x/r1.fq": "missing"})
    assert model.data(model.index(1, 1), R_DISPLAY) == "✕ /x/r1.fq"
    model.setData(model.index(0, 1), "/y.fq", R_EDIT)
    assert sheet.rows[0] == ["a", "/y.fq"]


def test_sheet_model_issue_tint_header_glyph_and_tooltip(tmp_path):
    sheet = read_sheet(_sheet_file(tmp_path))
    model = SheetModel(sheet)
    model.set_issues([(0, "platform", "error", "bad platform"), (2, None, "warning", "no controls")])
    assert model.issue_rows() == {0: "error", 2: "warning"}
    assert model.headerData(0, Qt.Orientation.Vertical, Qt.ItemDataRole.DisplayRole).startswith("✕")
    assert model.headerData(2, Qt.Orientation.Vertical, Qt.ItemDataRole.DisplayRole).startswith("!")
    plat = sheet.columns.index("platform")
    assert model.data(model.index(0, plat), Qt.ItemDataRole.ToolTipRole) == "bad platform"
    assert model.data(model.index(0, plat), Qt.ItemDataRole.BackgroundRole) is not None
    assert model.data(model.index(2, 0), Qt.ItemDataRole.ToolTipRole) == "no controls"       # no column: the library cell
    model.set_issues([])
    assert model.issue_rows() == {}


# ------------------------------------------------------------------------------------------- Samples page: batch

def _batch_state(path):
    state = WizardState(workflow="batch", name="demo")
    if path:
        state.options["metadata"] = path
    return state


def test_samples_page_loads_a_sheet_on_the_worker_and_exports_it_identically(tmp_path):
    path = _sheet_file(tmp_path)
    page = SamplesPage()
    page.set_state(_batch_state(path))
    settle()
    assert len(page.model().sheet().columns) == 11 and page.model().rowCount() == 3 and page.edited_sheet() is None
    assert page.column_set.currentText() == "Essential" and page.model().columnCount() < 11
    assert "2 libraries, 1 control" in page.sheet_status.text() and "the file is used as it is" in page.sheet_status.text()
    page.column_set.setCurrentText("All")
    out = tmp_path / "export.tsv"
    page.export_to(str(out))
    settle()
    assert out.read_bytes() == Path(path).read_bytes()
    assert page.export_message.startswith("exported to")


def test_samples_page_export_refuses_the_original_path(tmp_path, monkeypatch):
    path = _sheet_file(tmp_path)
    page = SamplesPage()
    page.set_state(_batch_state(path))
    settle()
    warned = []
    monkeypatch.setattr(QMessageBox, "warning", staticmethod(lambda *a, **k: warned.append(a[2])))
    before = Path(path).read_bytes()
    page.export_to(path)
    settle()
    assert Path(path).read_bytes() == before and warned and "original" in warned[0]


def test_samples_page_reports_an_unreadable_sheet_inline(tmp_path):
    page = SamplesPage()
    page.set_state(_batch_state(str(tmp_path / "missing.tsv")))
    settle()
    assert page.sheet_error and page.sheet_status.text().startswith("✕") and page.model().columnCount() == 0


def test_samples_page_add_fastqs_pairs_infers_ids_and_marks_the_sheet_edited(tmp_path):
    page = SamplesPage()
    page.set_state(_batch_state(""))
    added = page.add_fastqs(["/d/x_R1_001.fastq.gz", "/d/x_R2_001.fastq.gz", "/d/y.fastq.gz"])
    sheet = page.model().sheet()
    assert added == [0, 1] and sheet.edited and page.edited_sheet() is sheet
    lib, r1, r2 = (sheetops.column_index(sheet, c) for c in ("library_id", "r1_path", "r2_path"))
    assert [(r[lib], r[r1], r[r2]) for r in sheet.rows] == [("x", "/d/x_R1_001.fastq.gz", "/d/x_R2_001.fastq.gz"), ("y", "/d/y.fastq.gz", "")]
    assert sheet.columns[:6] == list(sheetops.NEW_SHEET_COLUMNS[:6])
    assert page.add_fastqs([]) == []


def test_samples_page_remove_and_fill_use_the_selection(tmp_path):
    page = SamplesPage()
    page.set_state(_batch_state(_sheet_file(tmp_path)))
    settle()
    page.column_set.setCurrentText("All")
    page.table.selectRow(2)
    assert page.selected_rows() == [2]
    assert page.fill_column("platform", "NovaSeqX") == 1
    sheet = page.model().sheet()
    plat = sheetops.column_index(sheet, "platform")
    assert [r[plat] for r in sheet.rows] == ["MiSeq", "NextSeq1000", "NovaSeqX"]
    page.table.clearSelection()
    assert page.fill_column("udg_treatment", "full") == 3             # nothing selected: every row
    page.table.selectRow(0)
    assert page.remove_selected_rows() == 1 and len(sheet.rows) == 2
    assert page.fill_column("no_such_column", "x") == 0


def test_samples_page_add_column_from_the_template_columns(tmp_path):
    page = SamplesPage()
    page.set_state(_batch_state(_sheet_file(tmp_path)))
    settle()
    sheet = page.model().sheet()
    assert "latitude" in sheetops.missing_template_columns(sheet)
    page.model().add_column("latitude")
    assert sheet.columns[-1] == "latitude" and sheet.edited and all(len(r) == len(sheet.columns) for r in sheet.rows)
    page.column_set.setCurrentText("Ecology")
    assert "latitude" in [page.model().column_name(c) for c in range(page.model().columnCount())]


def test_samples_page_edit_hands_the_sheet_to_the_window_and_unedited_sheets_stay_referenced(tmp_path, make_window):
    path = _sheet_file(tmp_path)
    state = _batch_state(path)
    win = make_window(state)
    page = win.pages[KEY_TO_ID["samples"]]
    page.set_state(state)
    settle()
    assert win.sheet is None                                   # untouched: referenced by its path
    plat = sheetops.column_index(page.model().sheet(), "platform")
    page.column_set.setCurrentText("All")
    page.model().setData(page.model().index(0, plat), "NovaSeqX", R_EDIT)
    assert win.sheet is page.model().sheet() and win.sheet.edited and win.is_dirty()
    from fillet.wizard.emit import build_invocation
    inv = build_invocation(state, folder=str(tmp_path / "files"), sheet=win.sheet)
    assert inv.sheet_path.endswith("demo.batch_metadata.tsv") and "NovaSeqX" in inv.sheet_tsv
    assert Path(path).read_text(encoding="utf-8") == FIXTURE        # the original file is untouched


def test_samples_page_new_from_template_and_import(tmp_path):
    page = SamplesPage()
    state = _batch_state("")
    page.set_state(state)
    template = str(tmp_path / "t.tsv")
    page.new_from_template(template)
    settle()
    sheet = page.model().sheet()
    assert sheet.edited and len(sheet.rows) == 1 and os.path.exists(template)
    assert state.options["metadata"] == template and page.metadata_field.text() == template
    other = _sheet_file(tmp_path, name="other.tsv")
    page.import_rows(other)
    settle()
    assert len(sheet.rows) == 1 + 3 and "lab_comment" in sheet.columns and sheet.columns.count("age_BP") + sheet.columns.count("AGE_YEARS_BP") >= 1
    assert Path(other).read_text(encoding="utf-8") == FIXTURE


def test_samples_page_import_into_an_empty_table_copies_the_sheet(tmp_path):
    page = SamplesPage()
    page.set_state(_batch_state(""))
    page.import_rows(_sheet_file(tmp_path))
    settle()
    assert page.model().rowCount() == 3 and page.edited_sheet() is not None


def test_samples_page_changing_the_path_asks_before_discarding_edits(tmp_path, monkeypatch):
    path = _sheet_file(tmp_path)
    state = _batch_state(path)
    page = SamplesPage()
    page.set_state(state)
    settle()
    page.column_set.setCurrentText("All")
    page.model().setData(page.model().index(0, 2), "EditedPlatform", R_EDIT)
    asked = []
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: asked.append(1) or QMessageBox.StandardButton.No))
    other = _sheet_file(tmp_path, FIXTURE.replace("libA", "libZ"), "other.tsv")
    page.set_metadata_path(other)
    assert asked == [1] and state.options["metadata"] == path and page.model().sheet().rows[0][2] == "EditedPlatform"
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.StandardButton.Yes))
    page.set_metadata_path(other)
    settle()
    assert state.options["metadata"] == other and page.model().sheet().rows[0][0] == "libZ" and page.edited_sheet() is None


def test_samples_page_cell_paths_get_status_glyphs_from_the_worker(tmp_path):
    (tmp_path / "real_R1.fq.gz").write_text("x")
    path = _sheet_file(tmp_path, "library_id\tr1_path\nlibA\t%s\nlibB\t/nowhere/r1.fq.gz\n" % (tmp_path / "real_R1.fq.gz"))
    page = SamplesPage()
    page.set_state(_batch_state(path))
    settle(500)
    r1 = sheetops.column_index(page.model().sheet(), "r1_path")
    vis = page.model().visible_index_of(r1)
    assert page.model().data(page.model().index(0, vis), R_DISPLAY).startswith("✓")
    assert page.model().data(page.model().index(1, vis), R_DISPLAY).startswith("✕")


def test_samples_page_validation_issues_land_on_the_right_sheet_row(tmp_path):
    reads = [tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"]      # present, so the only row-2 finding is the platform warning
    for r in reads:
        r.write_bytes(gzip.compress(b"@r\nACGT\n+\nIIII\n"))
    text = ("library_id\tplatform\tr1_path\tinclude\tlab_extra\n"
            "skipme\tMiSeq\t/x\tFALSE\tq\n"
            "../bad\tMiSeq\t%s\tTRUE\tkeep\n"
            "good\tFooSeq\t%s\tTRUE\t\n") % (reads[0], reads[1])
    path = _sheet_file(tmp_path, text)
    state = WizardState(workflow="batch", name="demo")
    state.set_option("metadata", path)
    state.set_option("outdir", str(tmp_path / "out"))
    report = validate(state, ("cheap", "medium"), cpu_count=8)
    page = SamplesPage()
    page.set_state(state)
    settle()
    page.on_report(report)
    rows = page.model().issue_rows()
    assert rows.get(1) == "error"                              # "../bad" is sheet row 1, validator row 0
    assert rows.get(2) == "warning"                            # "good" is sheet row 2, validator row 1 (unknown platform)
    assert 0 not in rows                                       # the include = FALSE row is not a library
    assert any("folder name" in t for t in page.row_issue_texts(1))
    listed = " ".join(r["label"].text() for r in page.issue_list.rows())
    assert "row 2" in listed and "row 3" in listed
    page.on_report(make_report([], ("cheap",)))
    assert page.model().issue_rows() == {} and page.issue_list.rows() == []


def test_samples_page_click_to_jump_selects_the_cell(tmp_path):
    page = SamplesPage()
    page.set_state(_batch_state(_sheet_file(tmp_path)))
    settle()
    assert page.focus_issue("sheet.platform", 1)                # validator row 1 = the second loaded library (ctl1, sheet row 2)
    idx = page.table.currentIndex()
    assert idx.row() == 2 and page.model().column_name(idx.column()) == "platform"
    page.column_set.setCurrentText("Controls")
    assert page.focus_issue("sheet.platform", 0)                # the column is hidden in this set: switches to All
    assert page.column_set.currentText() == "All"
    assert page.focus_issue("metadata", None) is True


def test_samples_page_state_round_trip_does_not_reload_an_unchanged_sheet(tmp_path):
    state = _batch_state(_sheet_file(tmp_path))
    page = SamplesPage()
    page.set_state(state)
    settle()
    sheet = page.model().sheet()
    page.set_state(state)
    settle()
    assert page.model().sheet() is sheet
    page.get_state(state)
    assert state.options["metadata"].endswith("sheet.tsv")


# ------------------------------------------------------------------------------------------- Samples page: other workflows

def test_samples_page_single_sample_card_round_trip():
    for opts, kind, shown in (({"fastq-r1": "/r/a_R1.fq.gz", "fastq-r2": "/r/a_R2.fq.gz"}, "paired", {"fastq-r1", "fastq-r2"}),
                              ({"fastq-r1": "/r/a.fq.gz"}, "single", {"fastq-r1"}), ({"bam": "/r/a.bam"}, "bam", {"bam"}),
                              ({"query": "/r/a.fa"}, "fasta", {"query"})):
        state = WizardState(workflow="metagenome", name="m")
        for k, v in opts.items():
            state.set_option(k, v)
        state.set_option("sample-id", "sampleA")
        state.set_option("platform", "NextSeq1000")
        state.set_option("poly-g-trim", True)
        page = SamplesPage()
        page.set_state(state)
        assert page.input_type.currentData() == kind and page.sample_id.text() == "sampleA"
        assert page.platform.currentText() == "NextSeq1000" and page.polyg.isChecked()
        assert {o for o, (_l, f) in page._meta_inputs.items() if not f.isHidden()} == shown
        assert not page.batch_card.isVisibleTo(page) and not page.classify_card.isVisibleTo(page)
        out = WizardState(workflow="metagenome", name="m")
        out.options = dict(state.options)
        page.get_state(out)
        assert out.options == state.options


def test_samples_page_switching_input_type_clears_the_inputs_that_no_longer_apply():
    state = WizardState(workflow="metagenome", name="m")
    state.set_option("fastq-r1", "/r/a_R1.fq.gz")
    state.set_option("fastq-r2", "/r/a_R2.fq.gz")
    page = SamplesPage()
    page.set_state(state)
    page.input_type.setCurrentIndex(page.input_type.findData("single"))
    assert "fastq-r2" not in state.options and state.options["fastq-r1"] == "/r/a_R1.fq.gz"
    page.input_type.setCurrentIndex(page.input_type.findData("bam"))
    assert "fastq-r1" not in state.options
    type_into(page._meta_inputs["bam"][1], "/r/x.bam")
    assert state.options["bam"] == "/r/x.bam"


def test_samples_page_typing_into_the_single_sample_card_updates_the_state():
    state = WizardState(workflow="metagenome", name="m")
    page = SamplesPage()
    page.set_state(state)
    QTest.keyClicks(page.sample_id, "s1")
    type_into(page._meta_inputs["fastq-r1"][1], "/r/s1_R1.fq.gz")
    page.polyg.setChecked(True)
    assert state.options["sample-id"] == "s1" and state.options["fastq-r1"] == "/r/s1_R1.fq.gz" and state.options["poly-g-trim"] is True


def test_samples_page_reclassify_from_metagenome_output_shows_only_the_alignment_file():
    state = WizardState(workflow="metagenome", name="m")
    state.options["from-stage"] = "classify"
    state.set_option("maf", "/o/s.maf.gz")
    page = SamplesPage()
    page.set_state(state)
    assert {o for o, (_l, f) in page._meta_inputs.items() if not f.isHidden()} == {"maf"}
    assert page.platform.isHidden() and page.meta_card.title().startswith("Reclassify")
    assert page._meta_inputs["maf"][1].text() == "/o/s.maf.gz"


def test_samples_page_classify_card_round_trip():
    state = WizardState(workflow="classify", name="c")
    state.set_option("input", ["/a/s1.tsv", "/a/s2.tsv"])
    state.set_option("sample-id", "s1")
    state.set_option("columns", "qseqid sseqid")
    page = SamplesPage()
    page.set_state(state)
    assert page.input_list.paths() == ["/a/s1.tsv", "/a/s2.tsv"] and page.columns_edit.text() == "qseqid sseqid"
    assert not page.classify_card.isHidden() and page.batch_card.isHidden()
    page.input_list.add_paths(["/a/s3.tsv"])
    assert state.options["input"] == ["/a/s1.tsv", "/a/s2.tsv", "/a/s3.tsv"]
    QTest.keyClicks(page.classify_sample_id, "x")
    assert state.options["sample-id"] == "s1x"


def test_samples_page_simulation_toggle_reveals_and_clears_the_simulation_options():
    state = WizardState(workflow="batch", name="b")
    page = SamplesPage()
    page.set_state(state)
    assert page.sim_box.isHidden()
    page.sim_check.setChecked(True)
    assert not page.sim_box.isHidden() and state.options["simulation"] is True
    type_into(page._sim_fields["simulation-ground-truth-manifest"], "/s/truth.csv")
    state.set_option("simulation-min-resolution-fraction", 0.8)        # set on the Simulation page since Stage 1b
    state.set_option("simulation-nt-index", "/i.tsv.gz")
    assert state.options["simulation-ground-truth-manifest"] == "/s/truth.csv" and state.options["simulation-min-resolution-fraction"] == 0.8
    page.sim_check.setChecked(False)
    assert page.sim_box.isHidden() and not any(k.startswith("simulation") for k in state.options)
    page.sim_check.setChecked(True)                           # the typed text and the grading settings came back with the box
    assert state.options["simulation-ground-truth-manifest"] == "/s/truth.csv"
    assert state.options["simulation-min-resolution-fraction"] == 0.8 and state.options["simulation-nt-index"] == "/i.tsv.gz"
    page2 = SamplesPage()
    loaded = WizardState(workflow="batch", name="b")
    loaded.set_option("simulation", True)
    page2.set_state(loaded)
    assert page2.sim_check.isChecked() and "simulation-nt-index" not in page2._sim_fields


# ------------------------------------------------------------------------------------------- Databases page

def _db_fixture(tmp_path, **kw):
    from test_wizard_sheetops import _mk
    return _mk(tmp_path, **kw)


def test_databases_page_round_trip_and_badges_from_fixture_manifests(tmp_path):
    nodes, names, nt, kraken = _db_fixture(tmp_path)
    state = WizardState(workflow="batch", name="b")
    state.profile_path = str(tmp_path / "x.fillet_run.toml")             # not a fresh run: no settings prefill
    for k, v in (("nodes", nodes), ("names", names), ("blast-db-dir", nt), ("kraken-db", kraken), ("screener", "krakenuniq")):
        state.set_option(k, v)
    page = DatabasesPage()
    page.set_state(state)
    settle()
    assert page.nodes.text() == nodes and page.kraken.text() == kraken and page.screener.currentText() == "krakenuniq"
    assert re.fullmatch(r"taxonomy (dump|file date) \d{4}-\d\d-\d\d \(folder 2026-06-11\)", page.nodes_note.text())
    assert page.nt_note.text() == "snapshot 2026-07-20 (manifest)"
    assert page.kraken_note.text() == "built from NT 2026-07-20, taxonomy folder 2026-06-11 (manifest; taxonomy date from the recorded folder name)" +"; KrakenUniq database"
    assert page.nt_index_note.text().startswith("!") and "not found" in page.nt_index_note.text()
    assert page.consistency.text().startswith("✓") and "NT snapshot: paired (NT 2026-07-20, screening database built from NT 2026-07-20)" in page.consistency.text()
    out = WizardState(workflow="batch", name="b")
    out.options = dict(state.options)
    page.get_state(out)
    assert out.options == state.options


def test_databases_page_folder_name_badge_is_labelled_and_mismatch_warns(tmp_path):
    nodes, names, nt, kraken = _db_fixture(tmp_path, nt_manifest="", kraken_nt="2026-03-01")
    state = WizardState(workflow="batch", name="b")
    state.profile_path = str(tmp_path / "p.toml")
    for k, v in (("nodes", nodes), ("blast-db-dir", nt), ("kraken-db", kraken)):
        state.set_option(k, v)
    page = DatabasesPage()
    page.set_state(state)
    settle()
    assert page.nt_note.text() == "snapshot 2026-07-20 (from folder name)"
    assert page.consistency.text().startswith("!") and "2026-03-01" in page.consistency.text()
    assert "agree" not in page.consistency.text()


def test_databases_page_typing_updates_state_and_guesses_names(tmp_path):
    state = WizardState(workflow="batch", name="b")
    state.profile_path = "/p.toml"
    page = DatabasesPage()
    page.set_state(state)
    type_into(page.nodes, "/t/2026-06-11/nodes.dmp")
    assert state.options["nodes"] == "/t/2026-06-11/nodes.dmp" and state.options["names"] == "/t/2026-06-11/names.dmp"
    assert page.names.text() == "/t/2026-06-11/names.dmp"
    type_into(page.blast, "/nt/2026-07-20")
    assert state.options["blast-db-dir"] == "/nt/2026-07-20"
    page.screener.setCurrentText("kraken2")                      # not offered: a casual choice cannot select Kraken2
    assert "screener" not in state.options
    page.adv_kraken2.setChecked(True)
    page.kraken2_ack.setChecked(True)
    assert state.options["screener"] == "kraken2"
    page.screener.setCurrentText("auto")
    assert "screener" not in state.options                       # equal to the default: dropped


def test_databases_page_reference_build_choices_map_to_options():
    state = WizardState(workflow="batch", name="b")
    state.profile_path = "/p.toml"
    page = DatabasesPage()
    page.set_state(state)
    assert page.radio_shared.isChecked() and not page.radio_build.isVisibleTo(page)
    page.radio_per.setChecked(True)
    assert state.options["shared-db"] is False
    page.radio_reuse.setChecked(True)
    assert state.options["skip-build-db"] is True and "shared-db" not in state.options and not page.reuse_base.isHidden()
    type_into(page.reuse_base, "/lastdb")
    assert state.options["last-db-prefix-base"] == "/lastdb"
    page.radio_shared.setChecked(True)
    assert "skip-build-db" not in state.options
    meta = WizardState(workflow="metagenome", name="m")
    meta.profile_path = "/p.toml"
    page.set_state(meta)
    assert page.radio_build.isChecked() and not page.radio_per.isVisibleTo(page)
    page.radio_reuse.setChecked(True)
    type_into(page.reuse_prefix, "/db/prefix")
    assert meta.options["skip-build-db"] is True and meta.options["last-db-prefix"] == "/db/prefix"


def test_databases_page_custom_reference_and_uniqueness_index():
    state = WizardState(workflow="batch", name="b")
    state.profile_path = "/p.toml"
    page = DatabasesPage()
    page.set_state(state)
    page.custom_fasta.add_paths(["/r/x.fa"])
    type_into(page.custom_map, "/r/map.tsv")
    type_into(page.uniq, "/u/idx.sqlite")
    assert state.options["custom-ref-fasta"] == ["/r/x.fa"] and state.options["custom-ref-taxid-map"] == "/r/map.tsv"
    assert state.options["uniqueness-index"] == "/u/idx.sqlite"
    page.set_state(state)
    assert page.custom_fasta.paths() == ["/r/x.fa"]


def test_databases_page_uniqueness_index_pointing_at_the_nt_index_is_called_out(tmp_path):
    nodes, names, nt, kraken = _db_fixture(tmp_path)
    state = WizardState(workflow="batch", name="b")
    state.profile_path = "/p.toml"
    state.set_option("blast-db-dir", nt)
    state.set_option("uniqueness-index", nt + "/nt_accession_index.tsv.gz")
    page = DatabasesPage()
    page.set_state(state)
    settle()
    assert "NT accession index" in page.consistency.text()


def test_databases_page_classify_hides_screening_and_reference_build():
    state = WizardState(workflow="classify", name="c")
    state.profile_path = "/p.toml"
    page = DatabasesPage()
    page.set_state(state)
    assert page.ref_block.isHidden() and page.kraken.isHidden() and not page.acc2taxid.isHidden() and not page.nodes.isHidden()
    page.set_state(WizardState(workflow="batch", name="b"))
    assert not page.ref_block.isHidden() and page.acc2taxid.isHidden()


def test_databases_page_prefills_a_fresh_run_from_the_main_window_paths_settings(tmp_path):
    s = QSettings("TackleBox", "Fillet")
    s.setValue("paths/ncbiTaxonomy", "/data/taxdb/2026-06-11")
    s.setValue("paths/blastDb", "/data/blastdb/2026-07-20")
    s.sync()
    state = WizardState(workflow="batch", name="b")
    page = DatabasesPage()
    got = []
    page.state_changed.connect(got.append)
    page.set_state(state)
    assert state.options["nodes"] == "/data/taxdb/2026-06-11/nodes.dmp" and state.options["names"].endswith("names.dmp")
    assert state.options["blast-db-dir"] == "/data/blastdb/2026-07-20" and got
    assert page.nodes.text() == "/data/taxdb/2026-06-11/nodes.dmp"
    typed = WizardState(workflow="batch", name="b")
    typed.options["nodes"] = "/mine/nodes.dmp"
    other = DatabasesPage()
    other.set_state(typed)
    assert typed.options["nodes"] == "/mine/nodes.dmp"          # a value already there is never replaced
    saved = WizardState(workflow="batch", name="b")
    saved.profile_path = "/p.toml"
    DatabasesPage().set_state(saved)
    assert "nodes" not in saved.options                         # a loaded profile is not prefilled


def test_databases_page_read_date_button_runs_the_heavy_check_on_the_worker_and_caches(tmp_path, monkeypatch):
    nodes, names, nt, kraken = _db_fixture(tmp_path)
    calls = []

    def fake(folder):
        calls.append(folder)
        return "2026-07-21"

    monkeypatch.setattr("fillet.manifest.get_nt_snapshot_date", fake)
    pdb_module._HEAVY_CACHE.clear()
    state = WizardState(workflow="batch", name="b")
    state.profile_path = "/p.toml"
    state.set_option("blast-db-dir", nt)
    page = DatabasesPage()
    page.set_state(state)
    settle()
    page.heavy_button.click()
    settle()
    assert calls == [nt] and "snapshot 2026-07-21 (read from the BLAST database)" in page.nt_note.text()
    assert "2026-07-21" in page.consistency.text() and "2026-07-20" in page.consistency.text()      # disagrees with the manifest
    page.heavy_button.click()
    settle()
    assert calls == [nt]                                         # cached per folder and modification time
    monkeypatch.setattr("fillet.manifest.get_nt_snapshot_date", lambda f: (_ for _ in ()).throw(RuntimeError("no blastdbcmd")))
    pdb_module._HEAVY_CACHE.clear()
    page.heavy_button.click()
    settle()
    assert "could not be read" in page.nt_note.text() and page.heavy_button.isEnabled()


# ------------------------------------------------------------------------------------------- Prepare page

def _type_prepare_state(page):
    type_into(page.tax, gold.ROOT + "/db/taxdb")
    type_into(page.nt, gold.ROOT + "/db/blastdb/2026-11-01")
    type_into(page.kraken, gold.ROOT + "/db/kraken")
    page.tier.setCurrentIndex(page.tier.findData("workstation"))
    page.threads.clear()
    QTest.keyClicks(page.threads, "50%")
    page.chk_check.setChecked(False)
    page.autoname.setChecked(True)


def test_prepare_page_set_state_get_state_round_trip():
    page = PrepareDbsPage()
    state = gold.prepare_databases()
    page.set_state(state)
    assert page.tax.text().endswith("/db/taxdb") and page.kraken.text().endswith("/db/kraken") and page.chk_kraken.isChecked()
    assert page.tier.currentData() == "workstation" and page.threads.text() == "50%" and not page.chk_check.isChecked()
    assert page.chk_tax.isChecked() and page.chk_index.isChecked() and page.autoname.isChecked()
    again = WizardState(workflow="prepare-databases", name="dbs")
    again.options = dict(state.options)
    page.get_state(again)
    page.set_state(again)
    assert again.options == state.options == gold.prepare_databases().options
    assert page.tax.text().endswith("/db/taxdb") and page.tier.currentData() == "workstation"


@pytest.fixture
def pinned_commit(monkeypatch):
    """The header's commit comes from a git lookup that can fail under host load: pin it for deterministic output."""
    from fillet.wizard import provenance
    provenance.static_facts.cache_clear()
    monkeypatch.setattr(provenance, "fillet_commit", lambda: "0a1b2c3")
    yield "0a1b2c3"
    provenance.static_facts.cache_clear()


def test_prepare_page_typed_choices_equal_the_golden_state_and_script(tmp_path, pinned_commit):
    state = WizardState(workflow="prepare-databases", name="dbs")
    state.launch = {"python": gold.PYTHON}
    page = PrepareDbsPage()
    page.set_state(state)
    _type_prepare_state(page)
    assert state.options == gold.prepare_databases().options
    folder = str(tmp_path / "files")
    launch.write_artifacts(state, folder, now=gold.FIXED_NOW)
    script = Path(folder, "prepare_databases_dbs.sh").read_text(encoding="utf-8")
    assert "# Fillet commit: %s\n" % pinned_commit in script
    gold.check_golden("prepare_databases", "script.sh", gold.normalise(script, folder))
    expected = gold.prepare_databases()
    state.launch["folder"] = expected.launch["folder"] = folder
    state.modified = expected.modified                        # the header records the profile's save time, which typing sets to the real clock
    assert launch.build_prepare_script(state) == launch.build_prepare_script(expected)


def test_prepare_page_unchecking_steps_writes_the_skip_flags_and_drops_the_kraken_folder():
    state = WizardState(workflow="prepare-databases", name="dbs")
    page = PrepareDbsPage()
    page.set_state(state)
    type_into(page.tax, "/t")
    type_into(page.kraken, "/k")
    assert page.chk_kraken.isChecked() and state.options["prepare.db-dir"] == "/k"
    page.chk_kraken.setChecked(False)
    assert "prepare.db-dir" not in state.options and page.kraken.text() == "/k"
    page.chk_tax.setChecked(False)
    page.chk_index.setChecked(False)
    assert state.options["prepare.skip-taxonomy"] is True and state.options["prepare.skip-index"] is True
    page.chk_tax.setChecked(True)
    assert "prepare.skip-taxonomy" not in state.options
    page.chk_kraken.setChecked(True)
    assert state.options["prepare.db-dir"] == "/k"


def test_prepare_page_threads_are_validated():
    state = WizardState(workflow="prepare-databases", name="dbs")
    page = PrepareDbsPage()
    page.set_state(state)
    QTest.keyClicks(page.threads, "zero")
    assert not page.threads_error.isHidden() and "prepare.threads" not in state.options
    page.threads.clear()
    QTest.keyClicks(page.threads, "12")
    assert page.threads_error.isHidden() and state.options["prepare.threads"] == 12


def test_prepare_page_reports_present_steps_and_disk_per_step(tmp_path):
    nodes, names, nt, kraken = _db_fixture(tmp_path)
    state = WizardState(workflow="prepare-databases", name="dbs")
    state.set_option("prepare.taxonomy-outdir", str(tmp_path / "taxdb"))
    state.set_option("prepare.outdir", nt)
    state.set_option("prepare.db-dir", kraken)
    page = PrepareDbsPage()
    page.set_state(state)
    settle(500)
    assert set(page.presence) == {"taxonomy", "nt", "kraken"}
    status = {k: v["status"].text() for k, v in page._steps.items()}
    assert "skips this step" in status["taxonomy"] and "skips this step" in status["nt"] and "skips this step" in status["kraken"]
    assert "GB free" in status["taxonomy"] and "needs about 700 GB" in status["nt"]
    assert "skips" not in status["index"] and "needs about 20 GB" in status["index"]
    page.tier.setCurrentIndex(page.tier.findData("hpc"))
    settle(500)
    assert "needs about 1500 GB" in page._steps["kraken"]["status"].text()


def test_prepare_page_states_the_network_requirement():
    page = PrepareDbsPage()
    texts = [w.text() for w in page.findChildren(type(page.threads_error)) if "network" in w.text()]
    assert texts


# ------------------------------------------------------------------------------------------- window integration

@pytest.fixture
def make_window():
    made = []

    def build(state=None, validate_fn=_no_validation, **kw):
        win = FilletLaunchWizard(state or WizardState(workflow="batch", name="demo"), validate_fn=validate_fn, **kw)
        win.resize(1280, 800)
        made.append(win)
        return win

    yield build
    for win in made:
        win.close_forced()


def test_window_uses_the_real_pages_for_these_steps(make_window):
    win = make_window()
    assert type(win.pages[KEY_TO_ID["mode"]]) is ModePage and type(win.pages[KEY_TO_ID["samples"]]) is SamplesPage
    assert type(win.pages[KEY_TO_ID["databases"]]) is DatabasesPage and type(win.pages[KEY_TO_ID["prepare_dbs"]]) is PrepareDbsPage
    assert win.pages[KEY_TO_ID["mode"]].stepper_text() == "Mode" and win.pages[KEY_TO_ID["prepare_dbs"]].title_text() == "Set up databases"


def test_window_page_sequence_follows_the_mode_card(make_window):
    win = make_window()
    win.restart()                                               # a window that was never shown has no current page until it is started
    assert win.jump_to(KEY_TO_ID["mode"])
    mode = win.pages[KEY_TO_ID["mode"]]
    mode._radios["prepare"].setChecked(True)
    order = [win.pages[p].PAGE_KEY for p in win.page_order()]
    assert order == ["tutorial", "welcome", "mode", "prepare_dbs", "review", "launch"] and win.state.workflow == "prepare-databases"
    assert win.is_dirty()
    mode._radios["batch"].setChecked(True)
    assert "samples" in [win.pages[p].PAGE_KEY for p in win.page_order()] and win.state.workflow == "batch"


def test_window_walks_through_the_real_pages_and_keeps_edits(make_window, tmp_path):
    win = make_window(WizardState(workflow="batch", name="demo"))
    win.jump_to(KEY_TO_ID["samples"])
    samples = win.pages[KEY_TO_ID["samples"]]
    samples.add_fastqs(["/d/x_R1.fq.gz", "/d/x_R2.fq.gz"])
    assert win.sheet is samples.model().sheet() and win.sheet.edited
    win.jump_to(KEY_TO_ID["databases"])
    win.jump_to(KEY_TO_ID["mode"])
    win.jump_to(KEY_TO_ID["samples"])
    assert win.pages[KEY_TO_ID["samples"]].model().rowCount() == 1 and win.sheet.edited


def test_window_delivers_validation_reports_to_the_samples_page(make_window, tmp_path):
    state = WizardState(workflow="batch", name="demo")
    state.set_option("metadata", _sheet_file(tmp_path))

    def validator(st, tiers=(), **kw):
        return make_report([issue("SHEET_PLATFORM_UNKNOWN", "libB: platform is odd", page="samples", field="sheet.platform", row=1,
                                  source="sheet")], tiers)

    win = make_window(state, validate_fn=validator)
    win.restart()
    assert win.jump_to(KEY_TO_ID["samples"])
    settle()
    win.runner.run_now()
    assert win.runner.wait_idle(10)
    page = win.pages[KEY_TO_ID["samples"]]
    assert page.model().issue_rows() == {2: "warning"}           # validator row 1 = loaded library 2 = ctl1 = sheet row 2
    assert win.stepper.validation.items()[0][:3] == ("samples", "sheet.platform", 1)
    win.stepper.validation.activate(0)
    assert win.currentId() == KEY_TO_ID["samples"] and page.table.currentIndex().row() == 2


def test_window_validation_failure_clears_the_row_marks(make_window, tmp_path):
    state = WizardState(workflow="batch", name="demo")
    state.set_option("metadata", _sheet_file(tmp_path))
    win = make_window(state)
    win.jump_to(KEY_TO_ID["samples"])
    settle()
    page = win.pages[KEY_TO_ID["samples"]]
    page.model().set_issues([(0, None, "error", "x")])
    win._on_validation_failed("boom")
    assert page.model().issue_rows() == {}


# ------------------------------------------------------------------------------------------- real Final-v1 sheets (read only)

REAL = Path(os.path.join(os.environ.get("FILLET_TEST_FINALV1_ROOT") or os.path.join(os.sep, "nonexistent-fillet-test-data", "FinalV1"), "inputs"))


def _real_sheets():
    if not REAL.is_dir():
        return []
    return sorted(p for p in REAL.glob("*/batch_metadata.tsv"))


@pytest.mark.skipif(not _real_sheets(), reason="the Final v1 input sheets are not on this host")
def test_real_final_v1_sheets_load_and_export_without_data_loss(tmp_path):
    sheets = _real_sheets()
    assert len(sheets) >= 1
    from fillet import batchmeta
    for src in sheets:
        before = src.read_bytes()
        page = SamplesPage()
        page.set_state(_batch_state(str(src)))
        settle(300)
        sheet = page.model().sheet()
        original = read_sheet(str(src))
        assert sheetops.sheets_equal(sheet, original) and not sheet.edited
        out = tmp_path / ("%s.tsv" % src.parent.name)
        page.export_to(str(out))
        settle(100)
        again = read_sheet(str(out))
        assert sheetops.sheets_equal(original, again), src
        assert again.columns == original.columns
        loaded = batchmeta.load_batch_metadata(str(src))
        loaded_again = batchmeta.load_batch_metadata(str(out))
        assert loaded == loaded_again
        assert len(sheetops.loaded_row_map(original)) == len(loaded)
        assert src.read_bytes() == before                          # the original is never touched


# ------------------------------------------------------------------------------------------- Review and Save-and-launch pages
#
# Safety: nothing below starts screen, nohup, a terminal or a pipeline. Every process seam of fillet.wizard.runctl
# (popen, run) is replaced by a recorder, and the in-window console start is replaced where a test would reach it.

import subprocess  # noqa: E402

from fillet.gui.launch_wizard.page_launch import CommandDialog, LaunchPage  # noqa: E402
from fillet.gui.launch_wizard.page_review import ReviewPage  # noqa: E402
from fillet.wizard import reviewmodel, runctl, runner  # noqa: E402
from fillet.wizard.issues import ALL_TIERS  # noqa: E402

DB_CHOICE = {"nt_id": "nt-2026-07-20", "nt_snapshot_date": "2026-07-20", "taxonomy_id": "tax-2026-06-11",
             "taxonomy_date": "2026-06-11", "kraken_id": "kraken-NT2026-07-20", "kraken_nt_snapshot_date": "2026-07-20",
             "kraken_taxonomy_date": "2026-06-11"}


class Recorder:
    """Stands in for the process seams: records calls, starts nothing."""

    def __init__(self, screen_names=(), screen_missing=False, start_rc=0):
        self.popen_calls, self.run_calls = [], []
        self.screen_names, self.screen_missing, self.start_rc = list(screen_names), screen_missing, start_rc

    def popen(self, argv, **kw):
        self.popen_calls.append(list(argv))
        return subprocess.CompletedProcess(argv, 0)

    def run(self, argv, **kw):
        self.run_calls.append(list(argv))
        if argv[:2] == ["screen", "-ls"]:
            if self.screen_missing:
                raise FileNotFoundError("screen")
            out = "There are screens on:\n" + "".join("\t123.%s\t(Detached)\n" % n for n in self.screen_names)
            return subprocess.CompletedProcess(argv, 0, stdout=out, stderr="")
        return subprocess.CompletedProcess(argv, self.start_rc, stdout="Started in the screen session.\n", stderr="")


@pytest.fixture(autouse=True)
def _no_modal_warning(monkeypatch):
    """A modal warning box would block an offscreen run forever; tests that care replace page.notify."""
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: QMessageBox.StandardButton.Ok)
    # The close-after-start question is modal too; tests that look at it replace this seam (the window stays open here).
    monkeypatch.setattr(LaunchPage, "ask_close_after_launch", lambda self, hints: False)


@pytest.fixture
def procs(monkeypatch):
    rec = Recorder()
    monkeypatch.setattr(runctl, "popen", rec.popen)
    monkeypatch.setattr(runctl, "run", rec.run)
    return rec


def _run_state(name="demo"):
    state = gold.metagenome_pe_fastq()
    state.name = name
    state.provenance["db_choice"] = dict(DB_CHOICE)
    return state


def _launch_window(make_window, tmp_path, state=None, validate_fn=_no_validation):
    win = make_window(state or _run_state(), validate_fn=validate_fn)
    win.restart()
    win.save_folder = str(tmp_path / "saved")
    assert win.jump_to(KEY_TO_ID["launch"])
    settle()
    return win, win.pages[KEY_TO_ID["launch"]]


def _strip_clock(text):
    return "\n".join(l for l in text.splitlines() if not l.startswith(("modified", "created", "# Profile saved:")))


def test_window_uses_the_real_review_and_launch_pages(make_window):
    win = make_window()
    assert type(win.pages[KEY_TO_ID["review"]]) is ReviewPage and type(win.pages[KEY_TO_ID["launch"]]) is LaunchPage


def test_review_previews_equal_the_files_that_save_writes(make_window, tmp_path, procs):
    win = make_window(_run_state(), validate_fn=_no_validation)
    win.restart()
    win.save_folder = str(tmp_path / "saved")
    assert win.jump_to(KEY_TO_ID["review"])
    settle()
    page = win.pages[KEY_TO_ID["review"]]
    assert win.save_to(win.save_folder)
    folder = Path(win.save_folder)
    profile = (folder / "demo.fillet_run.toml").read_text(encoding="utf-8")
    script = (folder / "launch_demo.sh").read_text(encoding="utf-8")
    config = (folder / "demo.config.toml").read_text(encoding="utf-8")
    assert _strip_clock(page.previews["profile"].text()) == _strip_clock(profile)
    assert _strip_clock(page.previews["script"].text()) == _strip_clock(script)
    assert page.previews["config"].text() == config
    assert page.previews["command"].text() in script          # the exact command is also the script's --print text
    # the run manifest records the save time, file checksums and tool versions, so it has no preview
    assert sorted(page.artifact_texts) == sorted(
        p.name for p in folder.iterdir() if p.is_file() and not p.name.endswith(".fillet_run.manifest.json"))
    assert (folder / "demo.fillet_run.manifest.json").is_file()
    assert procs.popen_calls == [] and procs.run_calls == []


def test_review_and_launch_show_the_database_ids_and_snapshot_dates(make_window, tmp_path, procs):
    win, launch_page = _launch_window(make_window, tmp_path)
    assert "nt-2026-07-20" in launch_page.db_label.text() and "snapshot 2026-07-20" in launch_page.db_label.text()
    assert "Kraken database kraken-NT2026-07-20" in launch_page.db_label.text()
    win.jump_to(KEY_TO_ID["review"])
    settle()
    review = win.pages[KEY_TO_ID["review"]]
    assert "NT database nt-2026-07-20 (snapshot 2026-07-20)" in review.summary_text
    assert "Taxonomy tax-2026-06-11 (dated 2026-06-11)" in review.summary_text
    assert "db_choice" in review.previews["profile"].text() and "nt-2026-07-20" in review.previews["profile"].text()
    assert "# Database choice: NT database nt-2026-07-20 (snapshot 2026-07-20)" in review.previews["script"].text()
    assert launch.render_artifacts(win.state, str(tmp_path / "x"))["demo.README.md"].count("nt-2026-07-20") >= 1


def test_review_lists_changed_settings_with_reasons_and_the_runtime_gap(make_window, tmp_path, procs):
    win = make_window(_run_state(), validate_fn=_no_validation)
    win.restart()
    win.jump_to(KEY_TO_ID["review"])
    settle(300)
    page = win.pages[KEY_TO_ID["review"]]
    assert page.changed_box.title().startswith("Changed from default (")
    assert page.changed_rows and all("reason:" in l.text() for l in page.changed_labels if "settings file" not in l.text())
    assert any("min-kraken-unique-kmers" in l.text() or "unique" in l.text().lower() for l in page.changed_labels)
    assert page.facts_text.endswith("Runtime estimate: not available yet.") and "inputs" in page.facts_text
    assert [b.is_expanded() for b in page.previews.values()] == [False] * 4     # previews start collapsed
    page.previews["command"].set_expanded(True)
    assert page.previews["command"].is_expanded()


def test_review_issue_go_to_buttons_jump_and_focus(make_window, tmp_path, procs):
    state = WizardState(workflow="batch", name="demo")
    state.set_option("metadata", _sheet_file(tmp_path))
    state.set_option("outdir", str(tmp_path / "out"))

    def validator(st, tiers=(), **kw):
        return make_report([issue("SHEET_PLATFORM_UNKNOWN", "libB: platform is odd", page="samples", field="sheet.platform", row=1, source="sheet"),
                            issue("DB_NODES_MISSING", "nodes.dmp is missing", page="databases", field="nodes", source="x"),
                            issue("ARGV_NOTE", "left out", page="review", source="x")], tiers)

    win = make_window(state, validate_fn=validator)
    win.restart()
    win.jump_to(KEY_TO_ID["review"])
    settle()
    win.runner.run_now()
    assert win.runner.wait_idle(10)
    page = win.pages[KEY_TO_ID["review"]]
    assert page.counts_label.text().startswith("1 error") and "2 warnings" in page.counts_label.text()
    buttons = page.issues.go_buttons()
    assert [b.text() for b in buttons] == ["Go to Databases", "Go to Samples"]    # the review-only finding has no button
    seen = []
    samples = win.pages[KEY_TO_ID["samples"]]
    original = samples.focus_issue
    samples.focus_issue = lambda field, row=None: (seen.append((field, row)), original(field, row))[1]
    buttons[1].click()
    assert win.currentId() == KEY_TO_ID["samples"] and seen == [("sheet.platform", 1)]
    win.jump_to(KEY_TO_ID["review"])
    page.issues.go_buttons()[0].click()
    assert win.currentId() == KEY_TO_ID["databases"]


def test_review_full_check_runs_every_tier_on_the_worker(make_window, tmp_path, procs):
    tiers_seen = []

    def validator(st, tiers=(), **kw):
        tiers_seen.append(tuple(tiers))
        extra = [issue("NT_SNAPSHOT_DATE", "NT snapshot 2026-07-20", page="databases", source="heavy")] if "heavy" in tiers else []
        return make_report(extra, tiers)

    win = make_window(_run_state(), validate_fn=validator)
    win.restart()
    win.jump_to(KEY_TO_ID["review"])
    settle()
    page = win.pages[KEY_TO_ID["review"]]
    page.full_button.click()
    assert not page.full_button.isEnabled()
    settle(100)
    assert tuple(ALL_TIERS) in tiers_seen and page.full_button.isEnabled()
    assert page.scope_label.text().startswith("Full check") and "1 note" in page.counts_label.text()


def test_launch_page_round_trips_method_session_and_name(make_window, tmp_path, procs):
    win, page = _launch_window(make_window, tmp_path)
    assert page.method() == "screen" and page.session_edit.text() == "fillet_demo" and page.session_row.isVisibleTo(page)
    page.set_method("nohup")
    assert win.state.launch["method"] == "nohup" and not page.session_row.isVisibleTo(page)
    page.set_method("screen")
    assert "method" not in win.state.launch
    type_into_line(page.session_edit, "my_session")
    assert win.state.launch["session"] == "my_session"
    type_into_line(page.name_edit, "other")
    assert win.state.name == "other"
    from fillet.wizard.profile import to_profile_dict
    assert to_profile_dict(win.state)["launch"]["session"] == "my_session"


def type_into_line(edit, text):
    edit.clear()
    QTest.keyClicks(edit, text)


def test_launch_page_buttons_follow_errors_and_warnings(make_window, tmp_path, procs):
    reports = {}

    def validator(st, tiers=(), **kw):
        return reports["r"]
    reports["r"] = make_report([issue("OPTION_PATH_MISSING", "missing", page="databases", field="nodes")], ("cheap", "medium"))
    win, page = _launch_window(make_window, tmp_path, validate_fn=validator)
    win.runner.run_now()
    assert win.runner.wait_idle(10)
    assert page.save_button.isEnabled() and page.check_button.isEnabled() and page.show_button.isEnabled()
    assert not page.run_button.isEnabled() and "error" in page.run_block_reason()
    assert page.check_button.property("primary") is True                     # the highlighted default
    reports["r"] = make_report([issue("SHEET_NO_CONTROLS", "no controls", page="samples")], ("cheap", "medium"))
    win.state.description = "changes the fingerprint"
    win.runner.run_now()
    assert win.runner.wait_idle(10)
    assert page.run_button.isEnabled() and page.run_block_reason() == ""
    page.set_method("none")
    assert not page.run_button.isEnabled() and "Do not run" in page.run_block_reason()


def test_launch_page_warnings_need_one_acknowledgement(make_window, tmp_path, procs):
    def validator(st, tiers=(), **kw):
        return make_report([issue("SHEET_NO_CONTROLS", "no controls", page="samples")], tiers)
    win, page = _launch_window(make_window, tmp_path, validate_fn=validator)
    win.runner.run_now()
    assert win.runner.wait_idle(10)
    asked = []
    page.confirm_warnings = lambda ws: (asked.append([w.message for w in ws]), False)[1]
    assert page.save_and_run() is False
    assert asked == [["no controls"]] and not (tmp_path / "saved").exists() and procs.popen_calls == []
    page.confirm_warnings = lambda ws: (asked.append(1), True)[1]
    assert page.save_and_run() is True and len(asked) == 2


def test_launch_page_refuses_a_screen_session_that_exists_before_saving(make_window, tmp_path, monkeypatch):
    rec = Recorder(screen_names=["fillet_demo"])
    monkeypatch.setattr(runctl, "popen", rec.popen)
    monkeypatch.setattr(runctl, "run", rec.run)
    win, page = _launch_window(make_window, tmp_path)
    messages = []
    page.notify = lambda title, text: messages.append((title, text))
    assert page.save_and_run() is False
    assert messages and messages[0][0] == "Session name in use" and "fillet_demo" in messages[0][1]
    assert rec.run_calls == [["screen", "-ls"]] and rec.popen_calls == []        # only the read-only listing ran
    assert not (tmp_path / "saved").exists()                                      # and nothing was saved


def test_launch_page_starts_a_screen_run_through_the_generated_script(make_window, tmp_path, procs):
    win, page = _launch_window(make_window, tmp_path)
    page.monitor_delay_ms = 0
    assert page.save_and_run() is True
    script = str(tmp_path / "saved" / "launch_demo.sh")
    assert procs.run_calls == [["screen", "-ls"], ["bash", script, "--screen"]] and procs.popen_calls == []
    assert os.path.isfile(script) and "--yes" in Path(script).read_text()          # a detached run must not prompt
    assert page.console.mode() == "attached" and "Started in the screen session." in page.console.log_text()
    assert "screen -r fillet_demo" in page.monitor_text() and "tail -f" in page.monitor_text()
    page.console.shutdown()


def test_launch_page_falls_back_to_the_script_nohup_when_screen_is_missing(make_window, tmp_path, monkeypatch):
    rec = Recorder(screen_missing=True)
    monkeypatch.setattr(runctl, "popen", rec.popen)
    monkeypatch.setattr(runctl, "run", rec.run)
    win, page = _launch_window(make_window, tmp_path)
    page.monitor_delay_ms = 0
    assert page.save_and_run() is True
    assert "screen is not installed, so nohup is used instead." in page.console.log_text()
    assert "screen -r" not in page.monitor_text() and "tail -f" in page.monitor_text()
    page.console.shutdown()


def test_launch_page_nohup_method_calls_the_script_with_nohup(make_window, tmp_path, procs):
    win, page = _launch_window(make_window, tmp_path)
    page.monitor_delay_ms = 0
    page.set_method("nohup")
    assert page.save_and_run() is True
    assert procs.run_calls == [["bash", str(tmp_path / "saved" / "launch_demo.sh"), "--nohup"]]
    page.console.shutdown()


def test_launch_page_reports_a_script_that_failed_to_start(make_window, tmp_path, monkeypatch):
    rec = Recorder(start_rc=3)
    monkeypatch.setattr(runctl, "popen", rec.popen)
    monkeypatch.setattr(runctl, "run", rec.run)
    win, page = _launch_window(make_window, tmp_path)
    messages = []
    page.notify = lambda title, text: messages.append(title)
    assert page.save_and_run() is False and messages == ["The run did not start"] and page.console.mode() == "idle"


def test_launch_page_terminal_without_an_emulator_is_refused_before_saving(make_window, tmp_path, procs, monkeypatch):
    monkeypatch.setattr(launch, "find_terminal_emulator", lambda *a, **k: None)
    win, page = _launch_window(make_window, tmp_path)
    page.set_method("terminal")
    assert "No terminal program" in page.method_note.text()
    messages = []
    page.notify = lambda title, text: messages.append(title)
    assert page.save_and_run() is False and messages == ["No terminal program"]
    assert not (tmp_path / "saved").exists() and procs.popen_calls == []


def test_launch_page_terminal_argv_uses_the_emulator_and_the_foreground_script(make_window, tmp_path, procs, monkeypatch):
    monkeypatch.setattr(launch, "find_terminal_emulator", lambda *a, **k: "/usr/bin/xterm")
    win, page = _launch_window(make_window, tmp_path)
    page.monitor_delay_ms = 0
    page.set_method("terminal")
    assert page.save_and_run() is True
    script = str(tmp_path / "saved" / "launch_demo.sh")
    assert procs.popen_calls == [launch.terminal_launch_argv(script, "/usr/bin/xterm")]
    argv = procs.popen_calls[0]
    assert argv[:2] == ["/usr/bin/xterm", "-e"] and "--foreground" in argv[4] and argv[-1] == script
    assert "--yes" not in Path(script).read_text()                 # a watched run may still ask
    assert page.console.mode() == "attached"
    page.console.shutdown()


def test_launch_page_in_window_run_starts_the_script_in_the_console(make_window, tmp_path, procs, monkeypatch):
    win, page = _launch_window(make_window, tmp_path)
    page.set_method("foreground")
    started = []
    monkeypatch.setattr(page.console, "start_inwindow", lambda argv, **kw: (started.append((list(argv), kw)), True)[1])
    assert page.save_and_run() is True
    script = str(tmp_path / "saved" / "launch_demo.sh")
    assert started[0][0] == ["bash", script, "--foreground"] and started[0][1]["log_path"].endswith("fillet_launch_console.log")
    assert procs.run_calls == [] and procs.popen_calls == []


def test_launch_page_do_not_run_only_saves(make_window, tmp_path, procs):
    win, page = _launch_window(make_window, tmp_path)
    page.set_method("none")
    page.notify = lambda title, text: None
    assert page.save_and_run() is False                                            # refused: nothing to run
    paths = page.save()
    assert [Path(p).name for p in paths] == ["demo.fillet_run.toml", "demo.config.toml", "launch_demo.sh", "demo.README.md",
                                           "demo.fillet_run.manifest.json"]
    assert win.state.profile_path == paths[0] and not win.is_dirty() and "Saved 5 files" in page.status_label.text()
    assert "--yes" in Path(paths[2]).read_text()                                   # the saved script will run detached
    assert procs.popen_calls == [] and procs.run_calls == []


def test_launch_page_files_card_lists_names_before_and_full_paths_after_saving(make_window, tmp_path, procs):
    win, page = _launch_window(make_window, tmp_path)
    page.set_method("none")
    folder = str(tmp_path / "saved")
    assert page.files_box.title() == "Files that Save writes"
    before = [r["full"] for r in page.files_rows]
    assert before and all(p.startswith(folder) for p in before)
    assert "Nothing is written" in page.files_note.text()
    paths = page.save()
    assert page.files_box.title().startswith("Saved %d files" % len(paths)) and folder in page.files_note.text()
    assert [r["full"] for r in page.files_rows] == paths                  # exactly what write_artifacts returned
    assert [r["kind"].text() for r in page.files_rows][:2] == ["Run profile", "Settings file"]
    assert all(r["path"].text() == r["full"] for r in page.files_rows)
    assert page.copy_all_paths() == "\n".join(paths) and QApplication.clipboard().text() == "\n".join(paths)
    page.files_rows[0]["copy"].click()
    assert QApplication.clipboard().text() == paths[0]
    page.name_edit.setText("other")
    page.name_edit.textEdited.emit("other")
    assert page.files_box.title() == "Files that Save writes"             # stale paths are not shown for another name


def test_launch_page_commands_card_copy_all_and_save_commands_show_the_full_path(make_window, tmp_path, procs):
    win, page = _launch_window(make_window, tmp_path)
    folder = tmp_path / "saved"
    labels = [r["label"].text() for r in page.command_rows]
    assert labels[:2] == ["Start (background screen)", "Show the command only"] and "Reattach" in labels
    assert page.command_rows[0]["command"] == "bash %s --screen" % (folder / "launch_demo.sh")
    page.command_rows[1]["copy"].click()
    assert QApplication.clipboard().text() == "bash %s --print" % (folder / "launch_demo.sh")
    text = page.copy_all_commands()
    assert QApplication.clipboard().text() == text and text.startswith("# Start (background screen)\nbash ")
    assert "Copied" in page.commands_status.text()
    # Save commands writes only on that click, to the file the user picks, and says where it is
    target = tmp_path / "chosen" / "my_commands.txt"
    asked = []
    page.ask_commands_path = lambda default: (asked.append(default), str(target))[1]
    saved = page.save_commands()
    assert saved == str(target) and target.read_text() == text
    assert asked == [str(folder / "demo.commands.txt")]                    # the default sits next to the run files
    assert "saved" in page.commands_status.text().lower() and str(target) in page.commands_status.text()
    assert str(target) in page.status_label.text() and page.saved_commands_path == str(target)
    # Save (the run files) never writes the commands file
    page.ask_commands_path = lambda default: ""
    assert page.save_commands() is None
    paths = page.save()
    assert not (folder / "demo.commands.txt").exists() and all(not p.endswith(".commands.txt") for p in paths)


def test_launch_page_save_commands_reports_a_write_failure(make_window, tmp_path, procs):
    win, page = _launch_window(make_window, tmp_path)
    blocked = tmp_path / "afile"
    blocked.write_text("x")
    assert page.save_commands(str(blocked / "sub" / "c.txt")) is None
    assert "could not be saved" in page.commands_status.text() and str(blocked) in page.commands_status.text()


def test_launch_page_save_and_check_runs_every_tier_and_lists_findings(make_window, tmp_path, procs):
    tiers_seen = []

    def validator(st, tiers=(), **kw):
        tiers_seen.append((tuple(tiers), kw.get("folder")))
        return make_report([issue("SHEET_NO_CONTROLS", "no controls", page="samples")], tiers)
    win, page = _launch_window(make_window, tmp_path, validate_fn=validator)
    assert page.save_and_check() is True
    settle(150)
    assert any(t == tuple(ALL_TIERS) and f == str(tmp_path / "saved") for t, f in tiers_seen)
    assert page.check_box.isVisibleTo(page) and "1 warning" in page.check_counts.text()
    assert (tmp_path / "saved" / "launch_demo.sh").exists()
    page.check_issues.go_buttons()[0].click()
    assert win.currentId() == KEY_TO_ID["samples"]


def test_launch_page_show_command_dialog_has_the_command_and_a_copy_button(make_window, tmp_path, procs):
    win, page = _launch_window(make_window, tmp_path)
    dialog = page.build_command_dialog()
    assert isinstance(dialog, CommandDialog)
    assert dialog.command_edit.toPlainText() == runner.command_text(win.state, folder=str(tmp_path / "saved"))
    assert "fillet run --profile" in dialog.profile_edit.toPlainText() and "after Save" in dialog.profile_edit.toPlainText()
    dialog.copy_command.click()
    assert QApplication.clipboard().text() == dialog.command_edit.toPlainText()
    page.save()
    again = page.build_command_dialog()
    assert str(tmp_path / "saved" / "demo.fillet_run.toml") in again.profile_edit.toPlainText()
    dialog.close()
    again.close()


def test_launch_page_save_refuses_the_output_folder_and_says_why(make_window, tmp_path, procs, monkeypatch):
    win, page = _launch_window(make_window, tmp_path)
    win.state.options["outdir"] = str(tmp_path)               # the save folder is inside the output folder
    monkeypatch.setattr(QMessageBox, "critical", lambda *a, **k: QMessageBox.StandardButton.Ok)
    assert page.save() is None and not (tmp_path / "saved" / "launch_demo.sh").exists()


def test_launch_page_run_is_blocked_while_a_run_is_going(make_window, tmp_path, procs, monkeypatch):
    win, page = _launch_window(make_window, tmp_path)
    monkeypatch.setattr(page.console, "is_running", lambda: True)
    assert "still going" in page.run_block_reason() and not (page._update_buttons() or page.run_button.isEnabled())


def test_window_asks_before_closing_with_an_in_window_run(make_window, tmp_path, procs, monkeypatch):
    win, page = _launch_window(make_window, tmp_path)
    monkeypatch.setattr(page.console, "mode", lambda: "inwindow")
    monkeypatch.setattr(page.console, "is_running", lambda: True)
    stops = []
    monkeypatch.setattr(page.console, "shutdown", lambda stop_inwindow=False: stops.append(stop_inwindow))
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: QMessageBox.StandardButton.No)
    assert win.run_in_progress() and win.confirm_stop_run() is False and stops == []
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: QMessageBox.StandardButton.Yes)
    assert win.confirm_stop_run() is True and stops == [True]
