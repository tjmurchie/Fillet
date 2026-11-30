"""Qt-free tests of the spreadsheet-style sheet editing (clipboard, fill, insert/delete, sort, find, undo, checks, save)."""
from __future__ import annotations

import os

import pytest

from fillet.wizard import sheetedit as se
from fillet.wizard import sheetops
from fillet.wizard.emit import Sheet, SheetError, read_sheet


def mk(cols=("library_id", "sample_id", "age_BP"), rows=(("a", "s1", "10"), ("b", "s2", "2"), ("c", "s3", ""))):
    return Sheet(columns=list(cols), rows=[list(r) for r in rows], edited=False, source=None)


def test_clipboard_round_trip_with_quotes_and_tabs():
    grid = [["a", "x\ty"], ['he said "hi"', "line1\nline2"]]
    assert se.parse_clipboard(se.format_clipboard(grid)) == grid


def test_parse_clipboard_excel_text_and_crlf():
    assert se.parse_clipboard("a\tb\r\nc\td\r\n") == [["a", "b"], ["c", "d"]]
    assert se.parse_clipboard("x") == [["x"]]
    assert se.parse_clipboard("") == []
    assert se.parse_clipboard("a\t\n") == [["a", ""]]


def test_copy_block_pads_short_rows():
    s = Sheet(columns=["a", "b", "c"], rows=[["1"], ["2", "3", "4"]])
    assert se.copy_block(s, [0, 1], [0, 2]) == [["1", ""], ["2", "4"]]


def test_paste_inside_the_table():
    s = mk()
    res = se.paste_block(s, [["X", "Y"], ["Z", "W"]], 0, [0, 1])
    assert (res.cells, res.rows_added, res.columns_added) == (4, 0, 0)
    assert s.rows[0][:2] == ["X", "Y"] and s.rows[1][:2] == ["Z", "W"] and s.edited


def test_paste_past_the_end_appends_rows_and_columns():
    s = mk()
    res = se.paste_block(s, [["1", "2"], ["3", "4"], ["5", "6"]], 2, [2])
    assert res.rows_added == 2 and res.columns_added == 1
    assert len(s.rows) == 5 and len(s.columns) == 4 and s.columns[3].startswith("column_")
    assert s.rows[4][2:] == ["5", "6"] and all(len(r) == 4 for r in s.rows)


def test_paste_nothing_changes_nothing():
    s = mk()
    assert se.paste_block(s, [], 0, [0]).cells == 0 and not s.edited
    assert se.paste_block(s, [["a"]], 0, [0]).cells == 0 and not s.edited         # same text


def test_clear_and_set_cells():
    s = mk()
    assert se.clear_cells(s, [0, 1], [0, 1]) == 4 and s.rows[0][:2] == ["", ""]
    assert se.set_cells(s, [0, 1, 2], [1], "Q") == 3 and [r[1] for r in s.rows] == ["Q"] * 3
    assert se.set_cells(s, [0], [1], "Q") == 0


def test_fill_down_multi_and_single_row():
    s = mk(rows=(("a", "1", ""), ("b", "2", ""), ("c", "3", "")))
    assert se.fill_down(s, [0, 1, 2], [1]) == 2 and [r[1] for r in s.rows] == ["1", "1", "1"]
    s = mk(rows=(("a", "1", ""), ("b", "2", "")))
    assert se.fill_down(s, [1], [1]) == 1 and s.rows[1][1] == "1"               # copy from above
    assert se.fill_down(s, [0], [1]) == 0                                       # nothing above


def test_fill_right():
    s = Sheet(columns=["a", "b", "c"], rows=[["1", "", ""], ["2", "", "z"]])
    assert se.fill_right(s, [0, 1], [0, 1, 2]) == 4 and s.rows[1] == ["2", "2", "2"]
    s = Sheet(columns=["a", "b"], rows=[["1", ""]])
    assert se.fill_right(s, [0], [1], left_col=0) == 1 and s.rows[0][1] == "1"
    assert se.fill_right(s, [0], [0]) == 0


def test_fill_series_numbers_and_numbered_text():
    s = Sheet(columns=["n", "t"], rows=[["100", "lib01"], ["200", "lib02"], ["", ""], ["", ""]])
    assert se.fill_series(s, [0, 1, 2, 3], [0, 1]) == 4
    assert [r[0] for r in s.rows] == ["100", "200", "300", "400"]
    assert [r[1] for r in s.rows] == ["lib01", "lib02", "lib03", "lib04"]


def test_fill_series_repeats_the_seed_pattern_and_never_overwrites_the_seeds():
    s = Sheet(columns=["t"], rows=[["x"], ["y"], [""], [""], [""]])
    assert se.fill_series(s, [0, 1, 2, 3, 4], [0]) == 3 and [r[0] for r in s.rows] == ["x", "y", "x", "y", "x"]
    two = Sheet(columns=["t"], rows=[["x"], ["y"]])
    assert se.fill_series(two, [0, 1], [0]) == 0 and [r[0] for r in two.rows] == ["x", "y"]
    assert se.fill_series(s, [0], [0]) == 0
    assert se.series_values(["1.5", "2.0"], 2) == ["2.5", "3"]
    assert se.series_values(["a1"], 2) is None


def test_insert_rows_and_columns():
    s = mk()
    assert se.insert_rows(s, 1, 2) == [1, 2] and len(s.rows) == 5 and s.rows[1] == ["", "", ""] and s.rows[3][0] == "b"
    assert se.insert_rows(s, 99) == [5] and len(s.rows) == 6
    at = se.insert_column(s, 1, "latitude")
    assert at == 1 and s.columns == ["library_id", "latitude", "sample_id", "age_BP"] and all(len(r) == 4 for r in s.rows)
    with pytest.raises(ValueError):
        se.insert_column(s, 0, "Latitude")
    assert se.insert_column(s, 0).__class__ is int and s.columns[0].startswith("column_")


def test_delete_columns_and_rename():
    s = mk()
    assert se.delete_columns(s, [1, 7]) == 1 and s.columns == ["library_id", "age_BP"] and s.rows[0] == ["a", "10"]
    assert se.rename_column(s, 1, "age_years_bp") and s.columns[1] == "age_years_bp"
    assert not se.rename_column(s, 1, "age_years_bp")
    with pytest.raises(ValueError):
        se.rename_column(s, 1, "")
    with pytest.raises(ValueError):
        se.rename_column(s, 1, "Library ID")


def test_sort_numeric_aware_stable_blanks_last():
    s = mk(cols=("id", "n"), rows=(("a", "10"), ("b", "2"), ("c", ""), ("d", "2"), ("e", "x"), ("f", "1.5")))
    assert se.sort_rows(s, 1) and [r[0] for r in s.rows] == ["f", "b", "d", "a", "e", "c"]
    assert se.sort_rows(s, 1, descending=True) and [r[0] for r in s.rows] == ["e", "a", "b", "d", "f", "c"]    # stable ties, blank last


def test_sort_text_is_natural_and_noop_detected():
    s = mk(cols=("id",), rows=(("lib10",), ("Lib2",), ("lib1",)))
    assert se.sort_rows(s, 0) and [r[0] for r in s.rows] == ["lib1", "Lib2", "lib10"]
    s.edited = False
    assert not se.sort_rows(s, 0) and not s.edited


def test_find_and_replace_options():
    s = mk(rows=(("Apple", "apple pie", "1"), ("pear", "APPLE", "2")))
    assert se.find_cells(s, "apple") == [(0, 0), (0, 1), (1, 1)]
    assert se.find_cells(s, "apple", case=True) == [(0, 1)]
    assert se.find_cells(s, "apple", whole=True) == [(0, 0), (1, 1)]
    assert se.find_cells(s, r"^\d$", regex=True, cols=[2]) == [(0, 2), (1, 2)]
    assert se.find_cells(s, "apple", rows=[1]) == [(1, 1)]
    with pytest.raises(ValueError):
        se.find_cells(s, "")
    with pytest.raises(ValueError):
        se.find_cells(s, "(", regex=True)
    assert se.replace_cells(s, "apple", "plum") == 3
    assert s.rows[0][:2] == ["plum", "plum pie"] and s.rows[1][1] == "plum" and s.edited


def test_replace_literal_backslash_and_selected_cells_only():
    s = mk(rows=(("a", "a", ""), ("a", "a", "")))
    assert se.replace_cells(s, "a", r"\1", cells=[(0, 0)]) == 1 and s.rows[0][0] == r"\1" and s.rows[1][0] == "a"


def test_undo_redo_covers_every_kind_of_edit():
    s = mk()
    original = se.snapshot(s)
    stack = se.UndoStack()
    for op in (lambda: se.paste_block(s, [["z"] * 5], 0, [0]), lambda: se.sort_rows(s, 2), lambda: se.insert_rows(s, 0),
               lambda: se.delete_columns(s, [1]), lambda: se.fill_down(s, [0, 1], [0]), lambda: se.rename_column(s, 0, "q")):
        stack.push(s)
        op()
    assert s.columns != original[0]
    while stack.can_undo():
        assert stack.undo(s)
    assert se.snapshot(s) == original and not s.edited
    while stack.can_redo():
        assert stack.redo(s)
    assert s.columns[0] == "q" and s.edited
    assert not stack.redo(s)


def test_undo_restores_in_place_and_new_push_clears_redo():
    s = mk()
    holder = s
    stack = se.UndoStack(limit=2)
    for i in range(3):
        stack.push(s)
        se.set_cells(s, [0], [0], "v%d" % i)
    assert stack.undo(s) and holder is s and s.rows[0][0] == "v1"
    stack.push(s)
    assert not stack.can_redo()
    stack.discard_last()
    for _ in range(5):
        stack.undo(s)
    assert not stack.can_undo()                                  # limit 2


def test_cell_problems_ranges_and_numbers():
    s = Sheet(columns=["library_id", "r1_path", "platform", "latitude", "longitude", "age_BP", "age_uncertainty"],
              rows=[["a", "/x", "MiSeq", "91", "-181", "15 ka", "-5"],
                    ["b", "/x", "MiSeq", "abc", "10", "old", "x"],
                    ["c", "/x", "MiSeq", "-45.5", "170", "15000", "300"]])
    probs = {(p.row, s.columns[p.col]): p for p in se.cell_problems(s)}
    assert probs[(0, "latitude")].severity == "error" and "-90" in probs[(0, "latitude")].text
    assert probs[(0, "longitude")].severity == "error"
    assert probs[(0, "age_BP")].severity == "error" and "15000" in probs[(0, "age_BP")].text
    assert probs[(0, "age_uncertainty")].severity == "error"
    assert probs[(1, "latitude")].severity == "error" and probs[(1, "age_BP")].severity == "error"
    assert not [k for k in probs if k[0] == 2]


def test_cell_problems_required_duplicates_and_paths():
    s = Sheet(columns=["library_id", "r1_path", "platform", "include"],
              rows=[["a", "/x/missing.fq", "", ""], ["a", "", "MiSeq", ""], ["", "/y", "MiSeq", ""], ["d", "", "", "FALSE"], ["", "", "", ""]])
    probs = se.cell_problems(s, {"/x/missing.fq": "missing", "/y": "ok"})
    by = {}
    for p in probs:
        by.setdefault((p.row, s.columns[p.col]), []).append(p)
    assert [p.severity for p in by[(0, "library_id")]] == ["error"] and (1, "library_id") in by
    assert (0, "platform") in by and (1, "r1_path") in by
    assert (0, "r1_path") in by and "not found" in by[(0, "r1_path")][0].text
    assert (2, "library_id") in by                                    # blank id on a row with content
    assert not [k for k in by if k[0] in (3, 4)]                      # include=FALSE and blank rows are not checked


def test_column_problems():
    assert se.column_problems(Sheet(columns=[], rows=[])) == []
    assert len(se.column_problems(Sheet(columns=["sample_id"], rows=[]))) == 3
    assert se.column_problems(Sheet(columns=["Library ID", "bam_path", "Platform"], rows=[])) == []


def test_paste_ignores_a_trailing_empty_clipboard_column():
    s = mk()
    res = se.paste_block(s, [["X", "Y", ""], ["Z", "W", ""]], 0, [0, 1, 2])
    assert res.columns_added == 0 and len(s.columns) == 3
    s2 = mk()
    res = se.paste_block(s2, [["X", "Y", "", ""], ["Z", "W", "", ""]], 1, [1, 2])
    assert res.columns_added == 0 and len(s2.columns) == 3
    res = se.paste_block(s2, [["X", "Y", "real"]], 0, [1, 2])        # a filled extra column still adds one
    assert res.columns_added == 1 and len(s2.columns) == 4


def test_a_unit_on_an_age_is_an_error_with_a_plain_years_hint():
    s = Sheet(columns=["library_id", "platform", "r1_path", "age_BP"],
              rows=[["a", "x", "r.fq", "15 ka"], ["b", "x", "r.fq", "15000"], ["c", "x", "r.fq", "old"]])
    by_row = {p.row: p for p in se.cell_problems(s) if p.col == 3}
    assert by_row[0].severity == "error" and "plain years" in by_row[0].text and "15000" in by_row[0].text
    assert 1 not in by_row and by_row[2].severity == "error"
    assert se.parse_age("15 ka")[0] == 15000.0            # the map and age window still show the converted value


def test_parse_age():
    assert se.parse_age("15000") == (15000.0, "")
    assert se.parse_age("") == (None, "")
    v, note = se.parse_age("15 ka")
    assert v == 15000.0 and note
    v, note = se.parse_age("12000 cal BP")
    assert v == 12000.0 and note
    assert se.parse_age("old")[0] is None


def test_site_points():
    s = Sheet(columns=["library_id", "sample_id", "latitude", "longitude", "age_BP", "include"],
              rows=[["a", "s1", "54.5", "-128.6", "15000", ""], ["b", "", "95", "10", "2 ka", ""],
                    ["c", "s3", "", "", "100", ""], ["d", "s4", "10", "10", "5", "FALSE"], ["e", "s5", "1", "", "", ""]])
    pts = se.site_points(s)
    assert [p.sample for p in pts] == ["s1", "b", "s5"]
    assert pts[0] == ("s1", 54.5, -128.6, 15000.0, ()) and isinstance(pts[0], tuple)
    assert pts[1].lat is None and pts[1].lon == 10.0 and pts[1].age_years == 2000.0 and len(pts[1].problems) == 2
    assert pts[2].lat == 1.0 and pts[2].lon is None and pts[2].age_years is None and pts[2].problems == ("longitude is empty",)
    every = se.site_points(s, include_without_coordinates=True)
    assert [p.sample for p in every] == ["s1", "b", "s3", "s5"] and every[2].problems == ()


def test_site_points_accepts_aliases():
    s = Sheet(columns=["Library ID", "LATITUDE", "Longitude", "age_years_bp"], rows=[["a", "1", "2", "300"]])
    assert se.site_points(s) == [("a", 1.0, 2.0, 300.0, ())]


def test_template_columns_come_from_the_loader_template():
    from fillet import batchmeta
    full = se.template_columns("Full")
    assert full == list(batchmeta._TEMPLATE_HEADERS)
    essential, eco = se.template_columns("Essential"), se.template_columns("Ecology")
    assert set(essential) <= set(eco) <= set(full)
    for needed in batchmeta._TEMPLATE_MANDATORY:
        assert needed in essential
    assert "latitude" in eco and "latitude" not in essential
    sheet = se.template_sheet("Ecology")
    assert sheet.columns == eco and sheet.rows == [] and sheet.edited


def test_save_sheet_round_trips_tsv_csv_and_replaces(tmp_path):
    s = mk()
    src = tmp_path / "meta.tsv"
    src.write_text("old\n")
    path = se.save_sheet(s, str(src))
    assert path == str(src) and sheetops.sheets_equal(read_sheet(path), s)
    again = se.save_sheet(s, str(tmp_path / "m.csv"))
    assert sheetops.sheets_equal(read_sheet(again), s)
    assert sorted(os.listdir(tmp_path)) == ["m.csv", "meta.tsv"]                  # no temp file left
    s.source = path
    assert se.save_sheet(s, path) == path                                         # saving over the sheet's own file is allowed
    with pytest.raises(SheetError):
        se.save_sheet(s, str(tmp_path / "nodir" / "x.tsv"))


def test_save_sheet_xlsx_when_openpyxl_exists(tmp_path):
    pytest.importorskip("openpyxl")
    s = mk()
    out = se.save_sheet(s, str(tmp_path / "m.xlsx"))
    assert sheetops.sheets_equal(read_sheet(out), s)
