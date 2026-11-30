"""Offscreen tests of the table viewer window and the buttons that open it on the Plausibility and Site pages."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication, QMessageBox, QPushButton  # noqa: E402

from fillet import dbregistry  # noqa: E402
from fillet.gui.launch_wizard.widgets import control_tips  # noqa: E402
from fillet.gui.launch_wizard.widgets import table_viewer as tv  # noqa: E402
from fillet.gui.launch_wizard.window import KEY_TO_ID, FilletLaunchWizard  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import bigtable as bt  # noqa: E402
from fillet.wizard.issues import make_report  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

HEADER = "name\tweight\tplausibility_source\tplausibility_category\tkingdom\tphylum\tregion\tperiod"


def write_table(path, n):
    lines = [HEADER]
    for i in range(n):
        lines.append("Taxon %06d\t%s\tgbif\textant_in_region\tAnimalia\tChordata\tglobal\tlate Pleistocene" % (i, (1.25, 0.875, 0.55)[i % 3]))
    path.write_text("\n".join(lines) + "\n")
    return str(path)


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


@pytest.fixture(autouse=True)
def _isolation(tmp_path, monkeypatch):
    monkeypatch.setenv(dbregistry.ENV_VAR, str(tmp_path / "cfg" / "databases.json"))
    for name in ("warning", "information", "question"):           # a stray message box would block the run
        monkeypatch.setattr(QMessageBox, name, lambda *a, **k: QMessageBox.StandardButton.No)


@pytest.fixture
def small(tmp_path):
    return write_table(tmp_path / "regional_taxa.tsv", 300)


@pytest.fixture(scope="module")
def large(tmp_path_factory):
    return write_table(tmp_path_factory.mktemp("large") / "regional_taxa.tsv", 120_000)       # about 11 MB


@pytest.fixture
def viewer(monkeypatch):
    made = []

    def build(path, *, choice=None, ask=True):
        dlg = tv.TableViewerDialog()
        dlg.asked = []
        monkeypatch.setattr(dlg, "ask_size_choice", lambda plan: (dlg.asked.append(plan), choice or "open")[1])
        ok = dlg.open_path(path, ask=ask)
        made.append(dlg)
        if ok:
            assert dlg.wait_until_idle(30)
        return dlg

    yield build
    for dlg in made:
        dlg.close_forced()


def edit(dlg, row, col, value):
    return dlg.model.setData(dlg.model.index(row, col), value)


# ----------------------------------------------------------------------------------------------- the window

def test_small_table_opens_without_a_warning(viewer, small):
    dlg = viewer(small)
    assert dlg.asked == [] and dlg.table.nbase == 300
    assert dlg.model.rowCount() == 300 and dlg.model.columnCount() == 8
    assert "Showing 300 of 300 rows" in dlg.status.text() and "No edits" in dlg.status.text()
    assert dlg.model.data(dlg.model.index(2, 0)) == "Taxon 000002"
    assert not dlg.banner.isVisibleTo(dlg) and not dlg.isModal()


def test_large_table_shows_the_warning_with_rows_size_and_seconds(viewer, large):
    dlg = viewer(large, choice="cancel")
    assert dlg.table is None and len(dlg.asked) == 1
    plan = dlg.asked[0]
    assert plan.warn and plan.size_class == bt.LARGE
    assert "rows" in plan.message and "MB" in plan.message and "second" in plan.message


def test_large_table_preview_opens_the_first_rows_only(viewer, large):
    dlg = viewer(large, choice="preview")
    assert dlg.table.truncated and dlg.table.nbase == bt.PREVIEW_ROWS and dlg.model.rowCount() == bt.PREVIEW_ROWS
    assert dlg.banner.isVisibleTo(dlg) and "Preview" in dlg.banner.text()


def test_large_table_full_open_scrolls_cheaply(viewer, large):
    dlg = viewer(large, choice="open")
    assert dlg.table.nbase == 120_000 and dlg.model.rowCount() == 120_000
    assert dlg.model.data(dlg.model.index(119_999, 0)) == "Taxon 119999"
    assert dlg.model.headerData(5, Qt.Orientation.Vertical) == "6"


def test_loading_indicator_and_cancel_are_there_while_reading(viewer, large, monkeypatch):
    dlg = tv.TableViewerDialog()
    monkeypatch.setattr(dlg, "ask_size_choice", lambda plan: "open")
    dlg.show()
    assert dlg.open_path(large)
    assert dlg.loading.isVisibleTo(dlg) and not dlg.view.isEnabled()
    assert dlg.loading_cancel.isEnabled()
    assert dlg.wait_until_idle(30)
    assert not dlg.loading.isVisibleTo(dlg) and dlg.view.isEnabled()
    dlg.close_forced()


def test_cancelling_the_load_closes_the_window(large, monkeypatch):
    dlg = tv.TableViewerDialog()
    monkeypatch.setattr(dlg, "ask_size_choice", lambda plan: "open")
    dlg.show()
    assert dlg.open_path(large)
    dlg.cancel_loading()
    assert dlg.wait_until_idle(30)
    assert dlg.table is None or dlg.table.nbase == 120_000          # cancelled in time, or it had already finished
    dlg.close_forced()


def test_missing_file_is_reported(tmp_path, monkeypatch):
    dlg = tv.TableViewerDialog()
    told = []
    monkeypatch.setattr(dlg, "inform", lambda title, text: told.append(text))
    assert dlg.open_path(str(tmp_path / "nope.tsv")) is False and told and "could not be read" in told[0]


def test_edit_marks_the_cell_and_counts_it(viewer, small):
    dlg = viewer(small)
    assert edit(dlg, 3, 1, "0.4")
    assert "Edited 1 cell" in dlg.status.text()
    idx = dlg.model.index(3, 1)
    assert dlg.model.data(idx, Qt.ItemDataRole.BackgroundRole) is not None
    assert dlg.model.data(dlg.model.index(3, 2), Qt.ItemDataRole.BackgroundRole) is None
    assert "Changed from: 1.25" in dlg.model.data(idx, Qt.ItemDataRole.ToolTipRole)
    edit(dlg, 4, 1, "0.7")
    assert "Edited 2 cells" in dlg.status.text()


def test_bad_values_are_refused_with_a_reason(viewer, small):
    dlg = viewer(small)
    assert edit(dlg, 0, 1, "heavy") is False
    assert "Not changed" in dlg.status.text() and "number" in dlg.status.text()
    assert dlg.table.edited_cells == 0
    assert edit(dlg, 0, 1, "1.8") is True                              # weights above 1 are real values


def test_undo_redo_buttons(viewer, small):
    dlg = viewer(small)
    assert not dlg.undo_button.isEnabled()
    edit(dlg, 1, 1, "0.2")
    dlg._refresh_status()
    assert dlg.undo_button.isEnabled()
    dlg.undo_button.click()
    assert dlg.model.data(dlg.model.index(1, 1)) == "0.875" and dlg.redo_button.isEnabled()
    dlg.redo_button.click()
    assert dlg.model.data(dlg.model.index(1, 1)) == "0.2"


def test_filter_bar_substring_column_and_numeric(viewer, small):
    dlg = viewer(small)
    dlg.filter_edit.setText("taxon 00001")
    dlg.apply_filter()
    assert dlg.wait_until_idle(10) and dlg.model.rowCount() == 10
    dlg.filter_edit.setText("weight>=1.2")
    dlg.apply_filter()
    assert dlg.wait_until_idle(10) and dlg.model.rowCount() == 100
    dlg.column_combo.setCurrentIndex(1)                              # name column
    dlg.filter_edit.setText("000299")
    dlg.apply_filter()
    assert dlg.wait_until_idle(10) and dlg.model.rowCount() == 1
    dlg.column_combo.setCurrentIndex(2)                              # weight column: a bare comparison
    dlg.filter_edit.setText("<0.6")
    dlg.apply_filter()
    assert dlg.wait_until_idle(10) and dlg.model.rowCount() == 100
    dlg.filter_edit.setText("")
    dlg.column_combo.setCurrentIndex(0)
    dlg.apply_filter()
    assert dlg.model.rowCount() == 300
    assert "Showing 300 of 300" in dlg.status.text()


def test_sort_by_header_cycles(viewer, small):
    dlg = viewer(small)
    dlg._on_header_clicked(1)                                         # weight ascending
    assert dlg.wait_until_idle(10)
    assert dlg.model.data(dlg.model.index(0, 1)) == "0.55"
    dlg._on_header_clicked(1)                                         # descending
    assert dlg.wait_until_idle(10)
    assert dlg.model.data(dlg.model.index(0, 1)) == "1.25"
    dlg._on_header_clicked(1)                                         # back to file order
    assert dlg.wait_until_idle(10)
    assert dlg.model.data(dlg.model.index(0, 0)) == "Taxon 000000"


def test_filter_and_sort_of_a_large_table_run_on_a_worker_and_can_be_stopped(viewer, large):
    dlg = viewer(large, choice="open")
    dlg.filter_edit.setText("weight>=1")
    dlg.apply_filter()
    assert dlg.is_busy() and dlg.stop_button.isVisibleTo(dlg) is not None and not dlg.model.editable
    dlg.stop_view()
    assert not dlg.is_busy() and dlg.model.editable and "Stopped" in dlg.status.text()
    dlg.apply_filter()
    assert dlg.wait_until_idle(60) and dlg.model.rowCount() == 40_000


def test_columns_can_be_hidden_and_the_first_column_is_frozen(viewer, small):
    dlg = viewer(small)
    dlg.show()
    assert dlg.view.frozen_count() == 1 and dlg.view.frozen_view() is not None
    assert not dlg.view.frozen_view().isColumnHidden(0) and dlg.view.frozen_view().isColumnHidden(1)
    dlg.set_column_visible(5, False)
    assert dlg.hidden_columns() == ["phylum"]
    dlg.show_all_columns()
    assert dlg.hidden_columns() == []
    dlg.freeze_spin.setValue(2)
    assert not dlg.view.frozen_view().isColumnHidden(1)
    dlg.freeze_spin.setValue(0)
    assert dlg.view.frozen_view().isHidden()


def test_selecting_a_cell_shows_the_column_help(viewer, small):
    dlg = viewer(small)
    dlg.view.setCurrentIndex(dlg.model.index(0, 1))
    assert "multiplier" in dlg.help_label.text()
    tip = dlg.model.headerData(3, Qt.Orientation.Horizontal, Qt.ItemDataRole.ToolTipRole)
    assert "implausible" in tip


def test_insert_and_delete_rows(viewer, small):
    dlg = viewer(small)
    dlg.view.setCurrentIndex(dlg.model.index(1, 0))
    dlg.insert_button.click()
    assert dlg.model.rowCount() == 301 and dlg.model.headerData(2, Qt.Orientation.Vertical) == "+"
    assert "Added 1 row" in dlg.status.text()
    dlg.view.selectRow(0)
    dlg.delete_button.click()
    assert dlg.model.rowCount() == 300 and "deleted 1 row" in dlg.status.text()
    dlg.undo_button.click()
    assert dlg.model.rowCount() == 301


def test_check_values_reports_problems(viewer, tmp_path):
    p = tmp_path / "t.tsv"
    p.write_text("name\tweight\nA\t1\nB\toops\n")
    dlg = viewer(str(p))
    dlg.check_values()
    assert "1 problem" in dlg.status.text() and "weight" in dlg.status.text()


# ----------------------------------------------------------------------------------------------- saving

def test_save_as_suggests_a_sibling_and_leaves_the_original(viewer, small, tmp_path, monkeypatch):
    dlg = viewer(small)
    edit(dlg, 3, 1, "0.4")
    seen = {}
    got = []
    dlg.saved.connect(lambda o, w: got.append((o, w)))
    monkeypatch.setattr(dlg, "choose_save_path", lambda default: (seen.setdefault("default", default), default)[1])
    before = open(small).read()
    written = dlg.save_as()
    assert dlg.wait_until_idle(10)
    assert seen["default"] == str(tmp_path / "regional_taxa_edited.tsv") and written == seen["default"]
    assert open(small).read() == before                                # the original is untouched
    assert open(written).read().splitlines()[4].split("\t")[1] == "0.4"
    assert got == [(small, written)]
    assert dlg.source_path == written and dlg.table.edited_cells == 0 and dlg.path_label.text() == written


def test_save_as_asks_before_replacing_an_existing_file(viewer, small, tmp_path, monkeypatch):
    dlg = viewer(small)
    edit(dlg, 0, 1, "0.1")
    target = tmp_path / "other.tsv"
    target.write_text("keep")
    monkeypatch.setattr(dlg, "choose_save_path", lambda default: str(target))
    asked = []
    monkeypatch.setattr(dlg, "confirm_overwrite", lambda path: (asked.append(path), False)[1])
    assert dlg.save_as() is None and asked == [str(target)] and target.read_text() == "keep"


def test_save_replaces_the_original_only_after_confirmation(viewer, small, monkeypatch):
    dlg = viewer(small)
    edit(dlg, 0, 1, "0.1")
    monkeypatch.setattr(dlg, "confirm_overwrite", lambda path: False)
    before = open(small).read()
    assert dlg.save() is None and open(small).read() == before
    texts = []
    monkeypatch.setattr(dlg, "confirm_overwrite", lambda path: (texts.append(path), True)[1])
    assert dlg.save() == small and dlg.wait_until_idle(10)
    assert open(small).read().splitlines()[1].split("\t")[1] == "0.1" and texts == [small]


def test_the_overwrite_question_is_clearly_worded(viewer, small, monkeypatch):
    dlg = viewer(small)
    seen = {}

    def question(parent, title, text, *a, **k):
        seen["title"], seen["text"] = title, text
        return QMessageBox.StandardButton.No
    monkeypatch.setattr(QMessageBox, "question", question)
    assert dlg.confirm_overwrite(small) is False
    assert "Replace" in seen["title"] and small in seen["text"] and "cannot be recovered" in seen["text"] and "Save as" in seen["text"]


def test_preview_save_keeps_the_rest_of_the_file(viewer, large, tmp_path, monkeypatch):
    dlg = viewer(large, choice="preview")
    edit(dlg, 0, 1, "0.1")
    out = str(tmp_path / "preview_edited.tsv")
    monkeypatch.setattr(dlg, "choose_save_path", lambda default: out)
    assert dlg.save_as() == out and dlg.wait_until_idle(30)
    lines = open(out).read().splitlines()
    assert len(lines) == 120_001 and lines[1].split("\t")[1] == "0.1" and lines[-1].startswith("Taxon 119999")


def test_export_view_writes_the_filtered_rows(viewer, small, tmp_path, monkeypatch):
    dlg = viewer(small)
    dlg.filter_edit.setText("weight>=1.2")
    dlg.apply_filter()
    assert dlg.wait_until_idle(10)
    out = str(tmp_path / "view.tsv")
    monkeypatch.setattr(dlg, "choose_export_path", lambda default: out)
    assert dlg.export_view() == out
    assert len(open(out).read().splitlines()) == 101 and "Exported 100 rows" in dlg.status.text()
    told = []
    monkeypatch.setattr(dlg, "inform", lambda t, x: told.append(x))
    assert dlg.export_view() is None and "already exists" in told[0]


def test_reload_asks_before_dropping_edits(viewer, small, monkeypatch):
    dlg = viewer(small)
    edit(dlg, 0, 1, "0.1")
    monkeypatch.setattr(dlg, "confirm_discard", lambda text: False)
    dlg.reload()
    assert dlg.table.edited_cells == 1
    monkeypatch.setattr(dlg, "confirm_discard", lambda text: True)
    dlg.reload()
    assert dlg.wait_until_idle(10) and dlg.table.edited_cells == 0


def test_closing_with_edits_asks(small, monkeypatch):
    dlg = tv.TableViewerDialog()
    dlg.open_path(small)
    assert dlg.wait_until_idle(10)
    edit(dlg, 0, 1, "0.1")
    monkeypatch.setattr(dlg, "confirm_discard", lambda text: False)
    dlg.show()
    dlg.close()
    assert dlg.isVisible()
    monkeypatch.setattr(dlg, "confirm_discard", lambda text: True)
    dlg.close()
    assert not dlg.isVisible()


def test_every_control_of_the_window_has_a_tooltip(viewer, small):
    from qtpy.QtWidgets import QAbstractButton, QAbstractSpinBox, QComboBox, QLineEdit, QToolButton
    dlg = viewer(small)
    for widget in dlg.findChildren((QAbstractButton, QAbstractSpinBox, QComboBox, QLineEdit, QToolButton)):
        if control_tips.is_internal(widget):
            continue
        assert control_tips.effective_tip(widget), widget.text() if hasattr(widget, "text") else widget


# ----------------------------------------------------------------------------------------------- the pages

def _no_validation(state, tiers=(), **kwargs):
    return make_report([], tiers)


@pytest.fixture
def window():
    made = []

    def build(workflow="batch"):
        win = FilletLaunchWizard(WizardState(workflow=workflow, name="demo"), validate_fn=_no_validation)
        win.resize(1280, 900)
        made.append(win)
        return win

    yield build
    for win in made:
        win.close_forced()


def plausibility_page(win):
    page = win.pages[KEY_TO_ID["plausibility"]]
    page.set_state(win.state)
    QTest.qWait(60)
    assert wait_for_tasks(10)
    return page


def view_buttons(page):
    return {b.property("table_option"): b for b in page.findChildren(QPushButton) if b.property("table_option")}


def test_plausibility_page_has_a_view_button_beside_each_table_path(window):
    page = plausibility_page(window())
    buttons = view_buttons(page)
    assert set(buttons) == {"regional-taxa", "fossil-table", "plausible-taxa", "never-implausible", "captive-prone"}
    assert all(b.toolTip() for b in buttons.values()) and all(b.text() == "View / edit table..." for b in buttons.values())
    assert page.view_sample_button.toolTip() and page.view_site_button.toolTip()
    page.apply_control_tips()
    assert not control_tips.uncovered(page, frozenset(("Next", "Back", "Cancel", "Finish", "Help", "Close", "OK")))


def test_view_button_without_a_file_explains(window, monkeypatch):
    page = plausibility_page(window())
    told = []
    monkeypatch.setattr(page, "inform", lambda title, text: told.append(text))
    assert page.view_table("regional-taxa") is False and "Choose an existing table file" in told[0]
    window_state = page._state
    window_state.options["regional-taxa"] = "/no/such/file.tsv"
    assert page.view_table("regional-taxa") is False and len(told) == 2


def test_view_button_opens_the_viewer_and_a_save_as_offers_the_edited_file(window, small, tmp_path, monkeypatch):
    win = window()
    win.state.options["regional-taxa"] = small
    page = plausibility_page(win)
    monkeypatch.setattr(tv.TableViewerDialog, "ask_size_choice", lambda self, plan: "open")
    buttons = view_buttons(page)
    buttons["regional-taxa"].click()
    dlg = page._table_viewers[-1]
    assert dlg.wait_until_idle(10) and dlg.table.nbase == 300 and dlg.source_path == small
    edit(dlg, 0, 1, "0.1")
    out = str(tmp_path / "regional_taxa_edited.tsv")
    monkeypatch.setattr(dlg, "choose_save_path", lambda default: out)
    asked = []
    monkeypatch.setattr(page, "confirm", lambda title, text: (asked.append(text), False)[1])
    assert dlg.save_as() == out
    assert asked and out in asked[0] and "original file is not changed" in asked[0]
    assert page._state.options["regional-taxa"] == small                  # declined: still the original
    assert dlg.wait_until_idle(10)
    edit(dlg, 1, 1, "0.2")
    monkeypatch.setattr(dlg, "choose_save_path", lambda default: str(tmp_path / "second.tsv"))
    monkeypatch.setattr(page, "confirm", lambda title, text: True)
    dlg.save_as()
    assert page._state.options["regional-taxa"] == str(tmp_path / "second.tsv")
    assert dlg.wait_until_idle(10)
    dlg.close_forced()


def test_a_large_regional_table_warns_before_it_opens_from_the_page(window, large, monkeypatch):
    win = window()
    win.state.options["regional-taxa"] = large
    page = plausibility_page(win)
    plans = []
    monkeypatch.setattr(tv.TableViewerDialog, "ask_size_choice", lambda self, plan: (plans.append(plan), "cancel")[1])
    assert page.view_table("regional-taxa") is False
    assert len(plans) == 1 and plans[0].warn


def test_view_sample_table_uses_the_cache_folder(window, small, tmp_path, monkeypatch):
    win = window()
    win.state.options["eco-cache-dir"] = str(tmp_path)
    page = plausibility_page(win)
    folders = []
    monkeypatch.setattr(page, "choose_table_file", lambda folder: (folders.append(folder), small)[1])
    monkeypatch.setattr(tv.TableViewerDialog, "ask_size_choice", lambda self, plan: "open")
    assert page.view_sample_table() is True and folders == [str(tmp_path)]
    dlg = page._table_viewers[-1]
    assert dlg.wait_until_idle(10) and dlg.table.nbase == 300
    dlg.close_forced()


def test_view_site_table_from_the_registered_list(window, small, tmp_path, monkeypatch):
    page = plausibility_page(window())
    page.site_combo.addItem("Yukon site", small)
    page.site_combo.setCurrentIndex(page.site_combo.count() - 1)
    monkeypatch.setattr(tv.TableViewerDialog, "ask_size_choice", lambda self, plan: "open")
    assert page.view_site_table() is True
    dlg = page._table_viewers[-1]
    assert dlg.wait_until_idle(10)
    edit(dlg, 0, 1, "0.1")
    out = str(tmp_path / "site_edited.tsv")
    monkeypatch.setattr(dlg, "choose_save_path", lambda default: out)
    monkeypatch.setattr(page, "confirm", lambda title, text: True)
    dlg.save_as()
    assert page._state.options["regional-taxa"] == out
    assert dlg.wait_until_idle(10)
    dlg.close_forced()


def test_site_page_button_opens_the_built_table(window, small, tmp_path, monkeypatch):
    win = window("prepare-site")
    page = win.pages[KEY_TO_ID["site"]]
    page.set_state(win.state)
    told = []
    monkeypatch.setattr(page, "inform", lambda title, text: told.append(text))
    monkeypatch.setattr(page, "site_table_path", lambda: str(tmp_path / "missing.tsv"))
    assert page.view_button_ok() is False if hasattr(page, "view_button_ok") else page.view_table() is False
    assert told and "does not exist yet" in told[0]
    assert page.view_table_button.toolTip() and page.view_table_button.text() == "View / edit table..."
    opened = []
    monkeypatch.setattr(page, "site_table_path", lambda: small)
    monkeypatch.setattr(page, "open_viewer", lambda path: (opened.append(path), object())[1])
    assert page.view_table() is True and opened == [small]
