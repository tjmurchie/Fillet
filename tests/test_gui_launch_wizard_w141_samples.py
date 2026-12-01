"""W141: the Samples page as a spreadsheet-like editor: empty state, paste with and without a header row, per-cell file
picker, drag and drop, Tab leaving the table, the scrollable clickable problem list and an honest status line."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import QMimeData, QPoint, QUrl, Qt  # noqa: E402
from qtpy.QtGui import QDropEvent  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.page_samples import SamplesPage  # noqa: E402
from fillet.gui.launch_wizard.widgets import sample_table  # noqa: E402
from fillet.gui.launch_wizard.widgets.sample_table import PathCellEditor  # noqa: E402
from fillet.wizard import sheetedit, sheetops  # noqa: E402
from fillet.wizard.emit import Sheet  # noqa: E402
from fillet.wizard.issues import issue, make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture
def page():
    p = SamplesPage()
    p.set_state(WizardState(workflow="batch", name="demo"))
    p.resize(900, 700)
    p.show()
    QApplication.processEvents()
    yield p
    p.close()


def _clip(text):
    QApplication.clipboard().setText(text)


# ------------------------------------------------------------------------------------------------ empty state

def test_empty_state_offers_start_load_add_and_paste(page):
    es = page.empty_state
    assert page.table_stack.currentWidget() is es and es.isVisible()
    assert es.start_button.text() == "Start a new sample sheet"
    assert es.load_button.isEnabled() and es.add_button.isEnabled() and es.paste_button.isEnabled()
    es.start_button.click()
    cols = page.model().sheet().columns
    assert cols and sheetops.canonical(cols[0]) == "library_id"
    assert page.model().rowCount() == 1                                   # one empty row, cursor in library_id
    assert page.table_stack.currentWidget() is page.table and not es.isVisible()
    assert page.table.currentIndex().row() == 0 and page.table.currentIndex().column() == 0


def test_disabled_buttons_say_why_and_creating_buttons_stay_enabled(page):
    for b in (page.paste_button, page.insert_row_button, page.insert_col_button, page.addcol_button):
        assert b.isEnabled()
    for b in (page.copy_button, page.delete_col_button, page.rename_col_button, page.find_button):
        assert not b.isEnabled() and "no sheet yet" in b.toolTip()
    page.empty_state.start_button.click()
    assert page.delete_col_button.isEnabled() and "no sheet yet" not in page.delete_col_button.toolTip()


def test_add_column_with_no_sheet_lists_template_columns(page):
    page._fill_addcol_menu()
    names = [a.text() for a in page.addcol_menu.actions()]
    assert names and "Every Fillet column is present" not in names


def test_tab_leaves_the_table_and_toolbar_sits_above_it(page):
    page.empty_state.start_button.click()
    assert page.table.tabKeyNavigation() is False
    assert page.add_button.mapTo(page, QPoint(0, 0)).y() < page.table.mapTo(page, QPoint(0, 0)).y()
    assert page.undo_button.mapTo(page, QPoint(0, 0)).y() < page.table.mapTo(page, QPoint(0, 0)).y()


# ------------------------------------------------------------------------------------------------ paste

def test_paste_with_header_row_maps_columns_by_name(page):
    page.empty_state.start_button.click()
    _clip("library_id\tr1_path\nL1\t/d/a_R1.fq.gz\nL2\t/d/b_R1.fq.gz\n")
    assert page.paste_cells()
    sheet = page.model().sheet()
    lib, r1 = sheetops.column_index(sheet, "library_id"), sheetops.column_index(sheet, "r1_path")
    assert [row[lib] for row in sheet.rows] == ["L1", "L2"]
    assert [row[r1] for row in sheet.rows] == ["/d/a_R1.fq.gz", "/d/b_R1.fq.gz"]
    assert all(row[lib] != "library_id" for row in sheet.rows)
    assert "by column name" in page.edit_message


def test_paste_header_is_case_insensitive_and_adds_unknown_columns(page):
    page.empty_state.start_button.click()
    _clip("LIBRARY_ID\tMy Notes\nL1\thello\n")
    assert page.paste_cells()
    sheet = page.model().sheet()
    assert "My Notes" in sheet.columns and page.column_set.currentText() == "All"
    assert sheet.rows[0][sheetops.column_index(sheet, "library_id")] == "L1"


def test_paste_without_header_stays_positional(page):
    page.empty_state.start_button.click()
    _clip("L1\tS1\nL2\tS2\n")
    assert page.paste_cells()
    sheet = page.model().sheet()
    assert [r[0] for r in sheet.rows] == ["L1", "L2"] and [r[1] for r in sheet.rows] == ["S1", "S2"]


def test_paste_on_an_empty_page_creates_the_sheet(page):
    assert not page.model().sheet().columns
    _clip("L1\tS1\n")
    assert page.paste_cells()
    assert page.model().sheet().columns and page.model().sheet().rows[0][0] == "L1"


def test_paste_on_an_empty_page_with_a_header_builds_the_columns_from_it(page):
    _clip("library_id\tsite_name\nL1\tCave\n")
    assert page.paste_cells()
    sheet = page.model().sheet()
    assert sheet.columns == ["library_id", "site_name"] and sheet.rows == [["L1", "Cave"]]


def test_detect_header_needs_known_names():
    assert sheetedit.detect_header([["library_id", "r1_path"], ["a", "b"]])
    assert not sheetedit.detect_header([["L1", "S1"], ["L2", "S2"]])
    assert sheetedit.detect_header([["custom", "library_id"]], ["custom"])


# ------------------------------------------------------------------------------------------------ file picker and drops

def test_path_cell_editor_has_a_browse_button_that_sets_the_cell(page, monkeypatch):
    page.empty_state.start_button.click()
    model = page.model()
    vcol = next(c for c in range(model.columnCount()) if sheetops.canonical(model.column_name(c)) == "r1_path")
    index = model.index(0, vcol)
    delegate = page.table.itemDelegate()
    editor = delegate.createEditor(page.table.viewport(), None, index)
    assert isinstance(editor, PathCellEditor) and editor.browse is not None
    monkeypatch.setattr(sample_table, "pick_file", lambda parent, current, column: "/data/picked_R1.fq.gz")
    editor.browse.click()
    delegate.setModelData(editor, model, index)
    assert str(model.data(index, Qt.ItemDataRole.EditRole)) == "/data/picked_R1.fq.gz"
    editor.deleteLater()


def _drop(view, pos, paths):
    mime = QMimeData()
    mime.setUrls([QUrl.fromLocalFile(p) for p in paths])
    event = QDropEvent(pos, Qt.DropAction.CopyAction, mime, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier)
    view.dropEvent(event)


def test_dropping_fastqs_on_the_table_adds_one_row_per_pair(page, tmp_path):
    page.empty_state.start_button.click()
    before = page.model().rowCount()
    r1, r2 = tmp_path / "S1_R1.fastq.gz", tmp_path / "S1_R2.fastq.gz"
    for p in (r1, r2):
        p.write_bytes(b"")
    _drop(page.table, QPoint(5, 5), [str(r1), str(r2)])
    assert page.model().rowCount() == before + 1


def test_dropping_one_file_on_a_path_cell_sets_it(page, tmp_path):
    page.empty_state.start_button.click()
    model = page.model()
    vcol = next(c for c in range(model.columnCount()) if sheetops.canonical(model.column_name(c)) == "bam_path"
                or sheetops.canonical(model.column_name(c)) == "r1_path")
    rect = page.table.visualRect(model.index(0, vcol))
    f = tmp_path / "x.bam"
    f.write_bytes(b"")
    _drop(page.table, rect.center(), [str(f)])
    assert str(model.data(model.index(0, vcol), Qt.ItemDataRole.EditRole)) == str(f)


# ------------------------------------------------------------------------------------------------ problems and status

def _bad_sheet(n=30):
    return Sheet(columns=["library_id", "platform", "r1_path"], rows=[["L%d" % i, "MiSeq", "/nope/%d.fq" % i] for i in range(n)],
                 edited=True)


def test_problem_list_is_complete_scrollable_and_jumps_to_the_cell(page):
    page._model.set_sheet(_bad_sheet())
    page._after_sheet_set(notify=False)
    issues = []
    for i in range(30):
        issues.append(issue("PROFILE_ERROR", "r1 file %d is missing" % i, page="samples", field="sheet.r1_path", row=i))
        issues.append(issue("PROFILE_WARNING", "platform note %d" % i, page="samples", field="sheet.platform", row=i))
    page.on_report(make_report(issues, ()))
    QApplication.processEvents()
    QApplication.processEvents()
    assert len(page.issue_list.rows()) == 60 and page.problems_area.isVisible()
    assert page.problems_area.verticalScrollBarPolicy() == Qt.ScrollBarPolicy.ScrollBarAsNeeded
    assert page.problems_area.verticalScrollBar().maximum() > 0
    first_error = next(r for r in page.issue_list.rows() if "r1 file 5 " in r["label"].text())
    first_error["button"].click()
    idx = page.table.currentIndex()
    assert idx.row() == 5 and page._model.column_name(idx.column()) == "r1_path"


def test_status_tick_only_when_really_valid(page):
    assert "✓" not in page.sheet_status.text()
    page._model.set_sheet(_bad_sheet(2))
    page._after_sheet_set(notify=False)
    page.on_report(make_report([], ()))
    assert page.sheet_status.text().startswith("✓") and "<name>" not in page.sheet_status.text()
    assert "demo.batch_metadata.tsv" in page.sheet_status.text()
    page.on_report(make_report([issue("PROFILE_ERROR", "bad", page="samples", field="sheet.r1_path", row=0)], ()))
    assert page.sheet_status.text().startswith("✕")
    page.empty_state  # noqa: B018


def test_empty_new_sheet_shows_no_tick(page):
    page.empty_state.start_button.click()
    assert not page.sheet_status.text().startswith("✓")
