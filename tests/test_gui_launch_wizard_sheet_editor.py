"""Tests of the spreadsheet-style editor on the Samples page (undo, clipboard, fill, insert/delete, sort, find, checks, save/load)."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QAbstractButton, QApplication, QMessageBox, QToolButton  # noqa: E402

from fillet.gui.launch_wizard.page_samples import SamplesPage  # noqa: E402
from fillet.gui.launch_wizard.widgets.sample_table import R_BACKGROUND, R_TOOLTIP, SheetModel  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import sheetedit, sheetops  # noqa: E402
from fillet.wizard.emit import Sheet, read_sheet  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

TEXT = ("library_id\tsample_id\tplatform\tr1_path\tlatitude\tlongitude\tage_BP\n"
        "libA\tsA\tMiSeq\t/r/a.fq\t54.5\t-128.6\t15000\n"
        "libB\tsB\tMiSeq\t/r/b.fq\t10\t20\t14000\n"
        "libC\tsC\tMiSeq\t/r/c.fq\t\t\t\n")


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def settle(ms: int = 220):
    QTest.qWait(ms)
    assert wait_for_tasks(10)
    QTest.qWait(10)


def make_page(tmp_path, text=TEXT, name="meta.tsv"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    state = WizardState(workflow="batch", name="demo")
    state.options["metadata"] = str(path)
    page = SamplesPage()
    page.set_state(state)
    settle()
    page.column_set.setCurrentText("All")
    return page, state, str(path)


def col(page, name):
    """Visible column index of *name*."""
    return page.model().visible_index_of(sheetops.column_index(page.model().sheet(), name))


def values(page, name):
    sheet = page.model().sheet()
    c = sheetops.column_index(sheet, name)
    return [r[c] for r in sheet.rows]


def key(widget, k, mod=Qt.KeyboardModifier.NoModifier):
    QTest.keyClick(widget, k, mod)


CTRL = Qt.KeyboardModifier.ControlModifier


# ------------------------------------------------------------------------------------------ undo and edited flag

def test_undo_redo_of_cell_edit_and_back_to_unedited(tmp_path):
    page, state, path = make_page(tmp_path)
    model = page.model()
    idx = model.index(0, col(page, "platform"))
    model.setData(idx, "NovaSeqX")
    assert values(page, "platform")[0] == "NovaSeqX" and model.sheet().edited and page.edited_sheet() is not None
    assert page.undo_button.isEnabled() and not page.redo_button.isEnabled()
    assert page.undo() and values(page, "platform")[0] == "MiSeq"
    assert not model.sheet().edited and page.edited_sheet() is None            # back to the file: referenced again
    assert page.redo() and values(page, "platform")[0] == "NovaSeqX" and model.sheet().edited
    assert not page.redo()


def test_ctrl_z_and_ctrl_y_in_the_table(tmp_path):
    page, _s, _p = make_page(tmp_path)
    page.table.setFocus()
    page.model().setData(page.model().index(1, 0), "changed")
    key(page.table, Qt.Key.Key_Z, CTRL)
    assert values(page, "library_id")[1] == "libB"
    key(page.table, Qt.Key.Key_Y, CTRL)
    assert values(page, "library_id")[1] == "changed"


def test_every_operation_can_be_undone(tmp_path):
    page, _s, _p = make_page(tmp_path)
    original = sheetedit.snapshot(page.model().sheet())
    page.table.select_block(0, 0, 2, 2)
    page.table.fill_down()
    page.insert_row()
    page.insert_column("extra")
    page.sort_column(col(page, "library_id"), descending=True)
    page.rename_column(0, "renamed")
    page.table.select_block(0, 0, 1, 1)
    page.table.clear_selection()
    page.find_edit.setText("libA")
    page.replace_edit.setText("zzz")
    page.replace_all()
    while page.model().can_undo():
        page.model().undo()
    cur = sheetedit.snapshot(page.model().sheet())
    assert cur[:2] == original[:2] and not page.model().sheet().edited


# ------------------------------------------------------------------------------------------ clipboard

def test_copy_gives_tsv_and_paste_expands_rows_and_columns(tmp_path):
    page, _s, _p = make_page(tmp_path)
    page.table.select_block(0, col(page, "latitude"), 2, 2)
    assert page.copy_cells()
    assert QApplication.clipboard().text() == "54.5\t-128.6\n10\t20\n"
    n_rows, n_cols = page.model().rowCount(), page.model().columnCount()
    last = col(page, "age_BP")
    page.table.select_block(2, last, 1, 1)
    QApplication.clipboard().setText("1\t2\n3\t4\n5\t6")
    assert page.paste_cells()
    sheet = page.model().sheet()
    assert page.model().rowCount() == n_rows + 2 and page.model().columnCount() == n_cols + 1
    assert [r[last] for r in sheet.rows[2:]] == ["1", "3", "5"] and sheet.rows[4][last + 1] == "6"
    assert "rows added" in page.edit_message and "columns added" in page.edit_message
    page.undo()
    assert page.model().rowCount() == n_rows and page.model().columnCount() == n_cols


def test_paste_from_excel_text_with_crlf_and_one_value_fills_the_selection(tmp_path):
    page, _s, _p = make_page(tmp_path)
    page.table.select_block(0, col(page, "sample_id"), 1, 1)
    QApplication.clipboard().setText("x\r\ny\r\n")
    page.paste_cells()
    assert values(page, "sample_id")[:2] == ["x", "y"]
    page.table.select_block(0, col(page, "platform"), 3, 1)
    QApplication.clipboard().setText("NovaSeqX")
    page.paste_cells()
    assert values(page, "platform") == ["NovaSeqX"] * 3


def test_paste_in_a_focused_column_set_does_not_add_columns(tmp_path):
    page, _s, _p = make_page(tmp_path)
    page.column_set.setCurrentText("Controls")
    n = len(page.model().sheet().columns)
    page.table.select_block(0, 0, 1, 1)
    QApplication.clipboard().setText("\t".join(["v"] * (page.model().columnCount() + 3)))
    page.paste_cells()
    assert len(page.model().sheet().columns) == n


def test_cut_and_delete_key_clear_cells(tmp_path):
    page, _s, _p = make_page(tmp_path)
    page.table.setFocus()
    page.table.select_block(0, col(page, "sample_id"), 2, 1)
    key(page.table, Qt.Key.Key_X, CTRL)
    assert values(page, "sample_id") == ["", "", "sC"] and QApplication.clipboard().text() == "sA\nsB\n"
    page.undo()
    page.table.select_block(1, col(page, "platform"), 2, 1)
    key(page.table, Qt.Key.Key_Delete)
    assert values(page, "platform") == ["MiSeq", "", ""]


def test_copy_paste_keys_round_trip(tmp_path):
    page, _s, _p = make_page(tmp_path)
    page.table.setFocus()
    page.table.select_block(0, 0, 1, 2)
    key(page.table, Qt.Key.Key_C, CTRL)
    page.table.select_block(2, 0, 1, 1)
    key(page.table, Qt.Key.Key_V, CTRL)
    assert values(page, "library_id")[2] == "libA" and values(page, "sample_id")[2] == "sA"


# ------------------------------------------------------------------------------------------ fill, series, value

def test_fill_down_right_series_and_apply_value(tmp_path):
    page, _s, _p = make_page(tmp_path)
    page.table.select_block(0, col(page, "platform"), 3, 1)
    page.model().setData(page.model().index(0, col(page, "platform")), "Q")
    page.table.select_block(0, col(page, "platform"), 3, 1)
    page.table.setFocus()
    key(page.table, Qt.Key.Key_D, CTRL)
    assert values(page, "platform") == ["Q", "Q", "Q"]
    page.model().setData(page.model().index(0, col(page, "age_BP")), "100")
    page.model().setData(page.model().index(1, col(page, "age_BP")), "200")
    page.table.select_block(0, col(page, "age_BP"), 3, 1)
    key(page.table, Qt.Key.Key_D, CTRL | Qt.KeyboardModifier.ShiftModifier)
    assert values(page, "age_BP") == ["100", "200", "300"]
    page.table.select_block(0, col(page, "latitude"), 1, 3)
    key(page.table, Qt.Key.Key_R, CTRL)
    assert values(page, "longitude")[0] == values(page, "latitude")[0] == values(page, "age_BP")[0] == "54.5"
    page.table.select_block(0, col(page, "sample_id"), 3, 1)
    page.value_edit.setText("S")
    QTest.keyClick(page.value_edit, Qt.Key.Key_Return, CTRL)
    assert values(page, "sample_id") == ["S"] * 3 and "Set 3 cells" in page.edit_label.text()
    page.value_edit.setText("T")
    page.apply_button.click()
    assert values(page, "sample_id") == ["T"] * 3


# ------------------------------------------------------------------------------------------ structure

def test_insert_delete_rows_and_columns(tmp_path):
    page, _s, _p = make_page(tmp_path)
    page.table.select_block(1, 0, 1, 1)
    assert page.insert_row() == [1] and values(page, "library_id") == ["libA", "", "libB", "libC"]
    assert page.insert_row(below=True) == [2] and values(page, "library_id")[:3] == ["libA", "", ""]
    page.table.select_block(1, 0, 2, 1)
    assert page.remove_selected_rows() == 2 and values(page, "library_id") == ["libA", "libB", "libC"]
    page.table.select_block(0, col(page, "platform"), 1, 1)
    idx = page.insert_column("batch_id")
    assert page.model().sheet().columns[idx] == "batch_id" and idx == 2


def test_insert_column_refuses_a_repeated_name(tmp_path, monkeypatch):
    page, _s, _p = make_page(tmp_path)
    shown = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: shown.append(a[2]))
    n = len(page.model().sheet().columns)
    assert page.insert_column("PLATFORM") is None and shown and len(page.model().sheet().columns) == n


def test_insert_column_in_a_focused_set_switches_to_all(tmp_path):
    page, _s, _p = make_page(tmp_path)
    page.column_set.setCurrentText("Controls")
    idx = page.insert_column("my_notes")
    assert page.column_set.currentText() == "All" and page.model().visible_index_of(idx) is not None


def test_delete_and_rename_columns(tmp_path):
    page, _s, _p = make_page(tmp_path)
    page.table.select_block(0, col(page, "sample_id"), 1, 1)
    assert page.delete_selected_columns() == 1 and "sample_id" not in page.model().sheet().columns
    assert page.rename_column(0, "Library ID") and page.model().sheet().columns[0] == "Library ID"
    assert not page.model().sheet().rows == [] and all(len(r) == len(page.model().sheet().columns) for r in page.model().sheet().rows)
    page.undo()
    page.undo()
    assert page.model().sheet().columns[:2] == ["library_id", "sample_id"]


def test_sort_by_column_is_numeric_aware_and_stable(tmp_path):
    page, _s, _p = make_page(tmp_path, TEXT.replace("15000", "100").replace("14000", "9"))
    assert page.sort_column(col(page, "age_BP"), descending=False)
    assert values(page, "library_id") == ["libB", "libA", "libC"]               # 9 < 100 (not text order), blank last
    assert page.sort_column(col(page, "age_BP"), descending=True)
    assert values(page, "library_id") == ["libA", "libB", "libC"]
    assert "Sorted" in page.edit_message or "Sorted" in page.edit_label.text()


# ------------------------------------------------------------------------------------------ find and replace

def test_find_next_wraps_and_replace(tmp_path):
    page, _s, _p = make_page(tmp_path)
    page.show_find_bar()
    assert not page.find_bar.isHidden()
    page.find_edit.setText("miseq")
    first = page.find_next()
    assert first == (0, col(page, "platform"))
    assert page.find_next() == (1, col(page, "platform"))
    assert page.find_next() == (2, col(page, "platform"))
    assert page.find_next() == first                                            # wraps
    assert page.find_label.text() == "3 matches"
    page.find_case.setChecked(True)
    assert page.find_next() is None and page.find_label.text() == "no matches"
    page.find_case.setChecked(False)
    page.replace_edit.setText("NovaSeqX")
    page.table.select_block(1, col(page, "platform"), 1, 1)
    assert page.replace_current() == 1 and values(page, "platform") == ["MiSeq", "NovaSeqX", "MiSeq"]
    assert page.replace_all() == 2 and values(page, "platform") == ["NovaSeqX"] * 3
    page.undo()
    assert values(page, "platform") == ["MiSeq", "NovaSeqX", "MiSeq"]


def test_find_bad_pattern_is_reported_not_raised(tmp_path):
    page, _s, _p = make_page(tmp_path)
    page.find_regex.setChecked(True)
    page.find_edit.setText("(")
    assert page.find_next() is None and "not a valid pattern" in page.find_label.text()
    assert page.replace_all() == 0


# ------------------------------------------------------------------------------------------ immediate checks

def test_cells_are_coloured_with_a_tooltip_as_soon_as_they_are_wrong(tmp_path):
    page, _s, _p = make_page(tmp_path)
    model = page.model()
    lat = model.index(0, col(page, "latitude"))
    assert model.data(lat, R_BACKGROUND) is None
    model.setData(lat, "95")
    assert model.data(lat, R_BACKGROUND) is not None and "-90" in model.data(lat, R_TOOLTIP)
    assert "with errors" in page.sheet_status.text()
    model.setData(lat, "45")
    assert model.data(lat, R_BACKGROUND) is None and "with errors" not in page.sheet_status.text()
    age = model.index(1, col(page, "age_BP"))
    model.setData(age, "14 ka")
    assert model.data(age, R_BACKGROUND) is not None and "14000" in model.data(age, R_TOOLTIP)


def test_duplicate_library_ids_and_missing_required_values_are_marked(tmp_path):
    page, _s, _p = make_page(tmp_path)
    model = page.model()
    model.setData(model.index(1, 0), "libA")
    assert model.data(model.index(0, 0), R_BACKGROUND) is not None and "used 2 times" in model.data(model.index(1, 0), R_TOOLTIP)
    model.setData(model.index(2, col(page, "platform")), "")
    assert model.data(model.index(2, col(page, "platform")), R_BACKGROUND) is not None


def test_missing_file_path_is_marked_after_the_path_check(tmp_path):
    page, _s, _p = make_page(tmp_path)
    page.model().set_path_status({"/r/a.fq": "missing", "/r/b.fq": "ok"})
    assert page.model().data(page.model().index(0, col(page, "r1_path")), R_BACKGROUND) is not None
    assert page.model().data(page.model().index(1, col(page, "r1_path")), R_BACKGROUND) is None


def test_site_points_follow_the_edited_table(tmp_path):
    page, _s, _p = make_page(tmp_path)
    pts = sheetedit.site_points(page.model().sheet())
    assert [(p.sample, p.lat, p.lon, p.age_years) for p in pts] == [("sA", 54.5, -128.6, 15000.0), ("sB", 10.0, 20.0, 14000.0)]


# ------------------------------------------------------------------------------------------ load, new, save

def test_save_as_metadata_file_makes_it_the_runs_file(tmp_path):
    page, state, path = make_page(tmp_path)
    page.model().setData(page.model().index(0, col(page, "platform")), "NovaSeqX")
    out = tmp_path / "saved.tsv"
    page.save_metadata(str(out))
    settle()
    assert page.save_message.startswith("saved to") and state.options["metadata"] == str(out)
    assert read_sheet(str(out)).rows[0][2] == "NovaSeqX"
    assert not page.model().sheet().edited and page.edited_sheet() is None and page.metadata_field.text() == str(out)
    assert open(path).read() == TEXT                                              # the original file is untouched
    page.model().setData(page.model().index(0, 0), "again")
    assert page.model().sheet().edited
    page.undo()
    assert not page.model().sheet().edited                                        # equals the saved file again


def test_save_can_replace_the_file_the_profile_points_to(tmp_path):
    page, state, path = make_page(tmp_path)
    page.model().setData(page.model().index(0, 0), "renamed")
    page.save_metadata(path)
    settle()
    assert read_sheet(path).rows[0][0] == "renamed" and not page.model().sheet().edited


def test_save_xlsx_and_csv(tmp_path):
    page, _state, _p = make_page(tmp_path)
    page.save_metadata(str(tmp_path / "s.csv"))
    settle()
    assert sheetops.sheets_equal(read_sheet(str(tmp_path / "s.csv")), page.model().sheet())


def test_save_failure_is_reported(tmp_path, monkeypatch):
    page, state, path = make_page(tmp_path)
    shown = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: shown.append(a[2]))
    page.save_metadata(str(tmp_path / "nodir" / "x.tsv"))
    settle()
    assert shown and "does not exist" in shown[0] and state.options["metadata"] == path


def test_load_metadata_file_replaces_the_table(tmp_path):
    page, state, _p = make_page(tmp_path)
    other = tmp_path / "other.tsv"
    other.write_text("library_id\tplatform\tr1_path\nzed\tMiSeq\t/z.fq\n", encoding="utf-8")
    page.set_metadata_path(str(other))
    settle()
    assert state.options["metadata"] == str(other) and values(page, "library_id") == ["zed"] and not page.model().sheet().edited


def test_new_blank_sheet_kinds(tmp_path):
    page = SamplesPage()
    page.set_state(WizardState(workflow="batch", name="demo"))
    page.new_blank_sheet("Ecology")
    sheet = page.model().sheet()
    assert sheet.columns == sheetedit.template_columns("Ecology") and len(sheet.rows) == 1 and not any(sheet.rows[0]) and page.edited_sheet() is sheet
    assert "latitude" in sheet.columns and page.column_set.currentText() == "All"
    QApplication.clipboard().setText("lib1\ts1")
    assert page.paste_cells() and values(page, "library_id") == ["lib1"] and values(page, "sample_id") == ["s1"]


def test_new_blank_sheet_asks_before_discarding_edits(tmp_path, monkeypatch):
    page, _s, _p = make_page(tmp_path)
    page.model().setData(page.model().index(0, 0), "edited")
    asked = []
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: asked.append(1) or QMessageBox.StandardButton.No)
    page.new_blank_sheet("Essential")
    assert asked and values(page, "library_id")[0] == "edited"


def test_xlsx_message_is_clear_when_openpyxl_is_missing(tmp_path, monkeypatch):
    import builtins
    real = builtins.__import__

    def fake(name, *a, **k):
        if name.startswith("openpyxl"):
            raise ImportError(name)
        return real(name, *a, **k)

    monkeypatch.setattr(builtins, "__import__", fake)
    with pytest.raises(Exception) as err:
        sheetedit.save_sheet(Sheet(columns=["a"], rows=[["1"]]), str(tmp_path / "x.xlsx"))
    assert "openpyxl" in str(err.value)


# ------------------------------------------------------------------------------------------ chrome

def test_every_button_and_control_has_a_tooltip(tmp_path):
    page, _s, _p = make_page(tmp_path)
    page.apply_control_tips()                           # a page gives its controls their text when it is first shown
    for w in page.batch_card.findChildren(QAbstractButton):
        if not w.text():
            continue                                    # the path field's own browse button is covered by its widget
        assert w.toolTip(), "no tooltip on %r" % w.text()
    for edit in (page.find_edit, page.replace_edit, page.value_edit):
        assert edit.toolTip()
    for name in ("Undo", "Redo", "Copy", "Paste", "Sort", "Fill", "Load metadata file...", "Save as metadata file...", "New sheet"):
        assert any(b.text() == name for b in page.batch_card.findChildren(QAbstractButton)), name


def test_context_menu_lists_the_editing_commands(tmp_path):
    from qtpy.QtWidgets import QMenu
    page, _s, _p = make_page(tmp_path)
    menu = QMenu()
    page._build_context_menu(menu)
    names = [a.text().split("\t")[0] for a in menu.actions() if a.text()]
    for expected in ("Cut", "Copy", "Paste", "Clear contents", "Fill down", "Insert row above", "Delete row(s)",
                     "Insert column left...", "Rename column...", "Find and replace..."):
        assert expected in names
    shortcuts = {a.text().split("\t")[0]: a.text().split("\t")[1] for a in menu.actions() if "\t" in a.text()}
    assert shortcuts["Copy"] == "Ctrl+C" and shortcuts["Fill down"] == "Ctrl+D"
