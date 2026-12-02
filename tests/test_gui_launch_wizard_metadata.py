"""Tests of the full metadata workspace on the Samples page: shared sheet, column help, filter, freeze, summary, pop-out, size."""
from __future__ import annotations

import os
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from qtpy.QtCore import Qt  # noqa: E402
from qtpy.QtTest import QTest  # noqa: E402
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.launch_wizard.page_samples import SamplesPage  # noqa: E402
from fillet.gui.launch_wizard.widgets import control_tips  # noqa: E402
from fillet.gui.launch_wizard.widgets.metadata_view import MetadataDialog  # noqa: E402
from fillet.gui.launch_wizard.widgets.sample_table import LARGE_SHEET_ROWS  # noqa: E402
from fillet.gui.launch_wizard.workers import wait_for_tasks  # noqa: E402
from fillet.wizard import sheetops  # noqa: E402
from fillet.wizard.state import WizardState  # noqa: E402

TEXT = ("library_id\tsample_id\tplatform\tr1_path\tsite_name\tlatitude\tlongitude\tage_years_bp\tnotes\tdepth_cm\n"
        "libA\tsA\tMiSeq\t/r/a.fq\tCave\t54.5\t-128.6\t15000\tfirst\t10\n"
        "libB\tsB\tMiSeq\t/r/b.fq\tCave\t10\t20\t14000\tsecond\t20\n"
        "libC\tsC\tMiSeq\t/r/c.fq\tPond\t\t\t\tthird\t30\n")
H, T, TIP = Qt.Orientation.Horizontal, Qt.ItemDataRole.DisplayRole, Qt.ItemDataRole.ToolTipRole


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
    page.resize(1200, 800)
    page.set_state(state)
    settle()
    page.column_set.setCurrentText("All")
    return page


def names(model):
    return [model.column_name(c) for c in range(model.columnCount())]


def test_page_has_two_tabs_sharing_one_sheet(tmp_path):
    page = make_page(tmp_path)
    assert [page.sheet_tabs.tabText(i) for i in range(page.sheet_tabs.count())] == ["Libraries", "Full metadata"]
    assert page.full_metadata.model().sheet() is page.model().sheet()
    page.column_set.setCurrentText("Essential")
    assert "latitude" not in names(page.model())                     # the library table follows its column set
    full = page.full_metadata.model()                                 # the full view always has every column of the sheet
    assert names(full)[:len(page.model().sheet().columns)] == page.model().sheet().columns
    assert set(names(full)[len(page.model().sheet().columns):]) == set(full.ghost_names())   # then the catalogue ghosts


def test_edits_in_either_view_show_in_both(tmp_path):
    page = make_page(tmp_path)
    full = page.full_metadata.model()
    col = sheetops.column_index(page.model().sheet(), "site_name")
    seen = []
    page.model().dataChanged.connect(lambda *a: seen.append("main"))
    full.setData(full.index(0, col), "Big Cave")
    assert page.model().sheet().rows[0][col] == "Big Cave"
    assert page.model().sheet().edited and page.edited_sheet() is not None
    assert seen                                                       # the library table was told
    vis = page.model().visible_index_of(col)
    assert page.model().data(page.model().index(0, vis)) == "Big Cave"
    # one undo history: the page's Undo reverts what the full view did, and the full view's buttons follow
    assert page.undo_button.isEnabled() and page.full_metadata.undo_button.isEnabled()
    assert page.undo() and page.model().sheet().rows[0][col] == "Cave"
    assert full.data(full.index(0, col)) == "Cave" and not page.model().sheet().edited
    page.model().setData(page.model().index(1, vis), "Lake")
    assert full.data(full.index(1, col)) == "Lake"
    assert page.full_metadata.redo() is False and page.full_metadata.undo() and full.data(full.index(1, col)) == "Cave"


def test_structural_edit_in_one_view_resets_the_other(tmp_path):
    page = make_page(tmp_path)
    page.full_metadata.model().sort_by(sheetops.column_index(page.model().sheet(), "library_id"), True)
    assert page.model().data(page.model().index(0, page.model().visible_index_of(0))) == "libC"
    page.full_metadata.model().insert_column(0, "extra")
    assert "extra" in names(page.full_metadata.model())
    page.column_set.setCurrentText("All")
    assert "extra" in names(page.model())
    page.undo()
    assert "extra" not in names(page.full_metadata.model())


def test_header_help_and_plausibility_marker(tmp_path):
    page = make_page(tmp_path)
    full = page.full_metadata.model()
    heads = {n: full.headerData(i, H, T) for i, n in enumerate(names(full))}
    assert heads["latitude"].startswith("◆") and heads["age_years_bp"].startswith("◆") and heads["site_name"].startswith("◆")
    assert not heads["notes"].startswith("◆") and heads["depth_cm"] == "depth_cm"
    lat_tip = full.headerData(names(full).index("latitude"), H, TIP)
    assert "Feeds plausibility" in lat_tip and "-90" in lat_tip
    assert "read as age_BP" in full.headerData(names(full).index("age_years_bp"), H, TIP)
    assert "not a Fillet column" in full.headerData(names(full).index("depth_cm"), H, TIP)
    assert "Not read by the plausibility step" in full.headerData(names(full).index("notes"), H, TIP)
    # the library table keeps plain headers but has the same help in its tooltips
    main = page.model()
    assert not main.headerData(0, H, T).startswith("◆")
    page.column_set.setCurrentText("Ecology")
    lat = names(main).index("latitude")
    assert main.headerData(lat, H, T) == "latitude" and "Feeds plausibility" in main.headerData(lat, H, TIP)


def test_column_help_line_follows_the_current_cell(tmp_path):
    page = make_page(tmp_path)
    fm = page.full_metadata
    c = names(fm.model()).index("latitude")
    fm.table.setCurrentIndex(fm.model().index(0, c))
    assert "latitude" in fm.help_label.text() and "Feeds plausibility" in fm.help_label.text()
    fm.table.setCurrentIndex(fm.model().index(0, names(fm.model()).index("notes")))
    assert "Not read by the plausibility step" in fm.help_label.text()


def test_filter_hide_show_and_plausibility_only(tmp_path):
    page = make_page(tmp_path)
    fm = page.full_metadata
    total = len(names(fm.model()))
    assert len(fm.shown_columns()) == total
    fm.filter_edit.setText("LATIT")
    assert fm.shown_columns() == ["latitude"]
    fm.filter_edit.setText("")
    fm.set_column_hidden("notes", True)
    assert "notes" in fm.hidden_columns() and len(fm.shown_columns()) == total - 1
    assert "notes" in page.model().sheet().columns                    # hiding never removes data
    fm.show_all_columns()
    assert len(fm.shown_columns()) == total
    fm.plaus_only.setChecked(True)
    # the sheet's own plausibility columns plus the not-yet-added (ghost) eco_* catalogue columns
    assert set(fm.shown_columns()) == {"library_id", "site_name", "latitude", "longitude", "age_years_bp",
                                       "eco_precision", "eco_radius_km", "eco_taxa"}
    fm.show_all_columns()
    assert not fm.plaus_only.isChecked() and len(fm.shown_columns()) == total
    fm._fill_columns_menu()
    labels = [a.text() for a in fm.columns_menu.actions() if a.isCheckable()]
    assert len(labels) == total and any(t.startswith("◆ latitude") for t in labels)


def test_hidden_state_survives_a_model_reset(tmp_path):
    page = make_page(tmp_path)
    fm = page.full_metadata
    fm.set_column_hidden("notes", True)
    page.model().sort_by(0, True)                                     # a structural change resets the models
    assert "notes" in fm.hidden_columns()


def test_freeze_first_columns(tmp_path):
    page = make_page(tmp_path)
    page.show()
    fm = page.full_metadata
    page.show_full_metadata()
    settle(50)
    table = fm.table
    assert table.frozen_count() == 1 and table.frozen_view() is not None and table.frozen_view().isVisible()
    frozen = table.frozen_view()
    assert [c for c in range(fm.model().columnCount()) if not frozen.isColumnHidden(c)] == [0]
    fm.freeze_spin.setValue(3)
    assert [c for c in range(fm.model().columnCount()) if not frozen.isColumnHidden(c)] == [0, 1, 2]
    fm.set_column_hidden("library_id", True)                          # freezing counts shown columns
    assert [c for c in range(fm.model().columnCount()) if not frozen.isColumnHidden(c)] == [1, 2, 3]
    fm.freeze_spin.setValue(0)
    assert not frozen.isVisible()
    assert frozen.selectionModel() is table.selectionModel()          # one selection for both parts


def test_summary_strip_and_jump(tmp_path):
    page = make_page(tmp_path)
    page.show_full_metadata()
    settle(900)
    strip = page.full_metadata.strip
    assert strip.summary.n_rows == 3 and strip.summary.n_with_coordinates == 2
    assert "2 of 3 libraries with usable coordinates" in strip.label.text()
    assert strip.select_button.isEnabled() and strip.summary.missing_rows == (2,)
    strip.select_button.click()
    assert page.full_metadata.table.selection_rows() == [2]
    # an edit refreshes it
    full = page.full_metadata.model()
    full.setData(full.index(2, names(full).index("latitude")), "1")
    full.setData(full.index(2, names(full).index("longitude")), "2")
    settle(900)
    assert strip.summary.n_with_coordinates == 3 and not strip.select_button.isEnabled()
    got = []
    page.full_metadata.jump_requested.connect(lambda: got.append(1))
    strip.jump_button.click()
    assert got == [1]
    assert page._jump_to_plausibility() is False                      # no wizard window around this bare page


def test_popout_window_edits_the_same_sheet(tmp_path):
    page = make_page(tmp_path)
    page.full_metadata.popout_button.click()
    dlg = page.metadata_dialog
    assert isinstance(dlg, MetadataDialog) and dlg.isVisible() and dlg.isModal() is False
    assert page.open_metadata_window() is dlg                         # a second call reuses the window
    assert not dlg.view.popout_button.isVisible() or not dlg.view.popout_button.isVisibleTo(dlg)
    m = dlg.view.model()
    assert m.sheet() is page.model().sheet()
    c = names(m).index("notes")
    m.setData(m.index(0, c), "from the large window")
    assert page.full_metadata.model().data(page.full_metadata.model().index(0, c)) == "from the large window"
    assert page.model().sheet().edited and page.undo_button.isEnabled()
    assert dlg.view.undo()
    assert page.model().sheet().rows[0][c] == "first"
    assert dlg.view.table.horizontalHeader().count() == m.columnCount() and dlg.size().width() > 800
    dlg.close()


def test_toolbar_actions_use_the_shared_model(tmp_path):
    page = make_page(tmp_path)
    fm = page.full_metadata
    c = names(fm.model()).index("site_name")
    fm.table.select_block(0, c, 3, 1)
    fm.value_edit.setText("Site X")
    fm.apply_button.click()
    assert [r[c] for r in page.model().sheet().rows] == ["Site X"] * 3
    fm.undo_button.click()
    assert [r[c] for r in page.model().sheet().rows] == ["Cave", "Cave", "Pond"]
    fm.table.select_block(1, 0, 1, 1)
    assert fm.insert_row() and len(page.model().sheet().rows) == 4
    assert fm.delete_selected_rows() == 1 and len(page.model().sheet().rows) == 3
    fm.find_edit.setText("pond")
    assert fm.find_next() == (2, c)
    fm.table.select_block(0, c, 1, 1)
    QTest.keyClick(fm.table, Qt.Key.Key_C, Qt.KeyboardModifier.ControlModifier)
    assert QApplication.clipboard().text().strip() == "Cave"


def test_large_sheet_warns_and_stays_responsive(tmp_path):
    rows = ["library_id\tsample_id\tplatform\tr1_path\tlatitude\tlongitude\tage_BP"]
    n = LARGE_SHEET_ROWS + 300
    rows += ["l%d\ts%d\tMiSeq\t/r/%d.fq\t%d\t%d\t%d" % (i, i, i, i % 80, i % 170, i * 3) for i in range(n)]
    t = time.monotonic()
    page = make_page(tmp_path, "\n".join(rows) + "\n", "big.tsv")
    page.show_full_metadata()
    settle(1700)
    assert time.monotonic() - t < 30
    fm = page.full_metadata
    assert fm.size_label.isVisibleTo(fm) and "Large sheet" in fm.size_label.text() and str(n) in fm.size_label.text()
    assert "large sheet" in page.sheet_status.text()
    assert page.model().is_large() and page.model()._undo.limit == 10
    for _ in range(40):                                               # the summary is made after a pause, on a worker
        if fm.strip.summary.n_rows == n:
            break
        settle(250)
    assert fm.strip.summary.n_rows == n
    t = time.monotonic()
    full = fm.model()
    full.setData(full.index(5, names(full).index("sample_id")), "edited")
    assert time.monotonic() - t < 5
    assert page.model().sheet().rows[5][1] == "edited"


def test_slow_load_and_large_file_messages(tmp_path):
    page = make_page(tmp_path)
    page.sheet_status.setText("reading the sheet ...")
    page._on_slow_load()
    assert "still reading the sheet" in page.sheet_status.text()
    page.sheet_status.setText("something else")
    page._on_slow_load()
    assert page.sheet_status.text() == "something else"               # a finished load is never overwritten


def test_every_new_control_has_a_tooltip(tmp_path):
    page = make_page(tmp_path)
    page.open_metadata_window()
    page.apply_control_tips()
    missing = [m for m in control_tips.uncovered(page, frozenset(("Close",))) if "Samples" not in m or True]
    assert not missing, missing
    page.metadata_dialog.close()
