"""Qt-free tests of the large table support (size classes, row index, filter and sort, edit overlay, saving)."""
from __future__ import annotations

import gzip
import os
import threading
import time

import pytest

from fillet.wizard import bigtable as bt

HEADER = "name\tweight\tplausibility_source\tplausibility_category\tkingdom\tphylum\tregion\tperiod"


def write_regional(path, n, *, gz=False, preamble=""):
    lines = [preamble + HEADER] if preamble else [HEADER]
    for i in range(n):
        w = (1.25, 0.875, 0.55)[i % 3]
        lines.append("Taxon %06d\t%s\tgbif\textant_in_region\tAnimalia\tChordata\tglobal\tlate Pleistocene" % (i, w))
    data = ("\n".join(lines) + "\n").encode()
    if gz:
        with gzip.open(path, "wb") as fh:
            fh.write(data)
    else:
        path.write_bytes(data)
    return str(path)


@pytest.fixture(scope="module")
def big(tmp_path_factory):
    p = tmp_path_factory.mktemp("big") / "regional_taxa.tsv"
    return write_regional(p, 200_000)


@pytest.fixture()
def small(tmp_path):
    return write_regional(tmp_path / "small.tsv", 50)


# ----------------------------------------------------------------------------------------------- sizes

def test_thresholds_are_constants():
    assert bt.SMALL_MAX_BYTES == 5 * 1024 * 1024
    assert bt.LARGE_MAX_BYTES == 50 * 1024 * 1024
    assert bt.VERY_LARGE_ROWS == 200_000
    assert bt.PREVIEW_ROWS == 5000


@pytest.mark.parametrize("size,rows,expected", [
    (1000, 10, bt.SMALL), (5 * 1024 * 1024, 10, bt.SMALL), (5 * 1024 * 1024 + 1, 10, bt.LARGE),
    (50 * 1024 * 1024, 100, bt.LARGE), (50 * 1024 * 1024 + 1, 100, bt.VERY_LARGE),
    (1000, 200_001, bt.VERY_LARGE), (1000, 200_000, bt.SMALL)])
def test_classify_size(size, rows, expected):
    assert bt.classify_size(size, rows) == expected


def test_stat_small_file_is_exact(small):
    s = bt.stat_file(small)
    assert s.exact and s.est_rows == 50 and s.columns[:2] == ["name", "weight"] and s.delimiter == "\t"
    plan = bt.plan_load(s)
    assert plan.size_class == bt.SMALL and not plan.warn


def test_stat_large_file_estimates_rows_and_warns(big):
    s = bt.stat_file(big)
    assert not s.exact
    assert abs(s.est_rows - 200_000) < 4000
    plan = bt.plan_load(s)
    assert plan.size_class == bt.LARGE and plan.warn      # about 17 MB
    assert "rows" in plan.message and "second" in plan.message and "5,000" in plan.message


def test_stat_gz_estimates_uncompressed_size(tmp_path):
    p = write_regional(tmp_path / "t.tsv.gz", 100_000, gz=True)
    s = bt.stat_file(p)
    assert s.gzipped and s.est_bytes > s.size
    assert abs(s.est_rows - 100_000) < 20_000


def test_csv_delimiter(tmp_path):
    p = tmp_path / "x.csv"
    p.write_text("name,weight\nAbies,1.25\n\"Quoted, name\",0.5\n")
    t = bt.BigTable.open(str(p))
    assert t.delimiter == "," and t.row_cells(1) == ["Quoted, name", "0.5"]
    t.set_cell(0, 1, "0.9")
    out = tmp_path / "y.csv"
    t.save(str(out))
    assert out.read_text() == "name,weight\nAbies,0.9\n\"Quoted, name\",0.5\n"


# ----------------------------------------------------------------------------------------------- index

def test_index_matches_file_on_200k_rows(big):
    t = bt.BigTable.open(big)
    assert t.nbase == 200_000 and len(t.view) == 200_000
    for i in (0, 1, 777, 99_999, 199_999):
        assert t.row_cells(i)[0] == "Taxon %06d" % i
    assert t.row_cells(3)[1] == "1.25"
    t.close()


def test_index_perf_guard(big):
    t0 = time.perf_counter()
    t = bt.BigTable.open(big)
    elapsed = time.perf_counter() - t0
    t.close()
    assert elapsed < 5.0, elapsed


def test_preamble_and_blank_lines_and_no_trailing_newline(tmp_path):
    p = tmp_path / "plausible.tsv"
    p.write_bytes(b"# comment\n#\nname\tplausible_from_ka_BP\tnotes\nZea mays\t1.5\tmaize\n\nOvis\t\tsheep")
    t = bt.BigTable.open(str(p))
    assert t.columns == ["name", "plausible_from_ka_BP", "notes"] and t.nbase == 2
    assert t.row_cells(1) == ["Ovis", "", "sheep"]
    out = tmp_path / "o.tsv"
    t.save(str(out))
    assert out.read_text().startswith("# comment\n#\nname\tplausible_from_ka_BP\tnotes\n")


def test_header_only_and_empty_files(tmp_path):
    p = tmp_path / "h.tsv"
    p.write_text("name\tweight\n")
    t = bt.BigTable.open(str(p))
    assert t.nbase == 0 and t.columns == ["name", "weight"]
    e = tmp_path / "e.tsv"
    e.write_bytes(b"")
    assert bt.BigTable.open(str(e)).nbase == 0


def test_short_rows_are_padded(tmp_path):
    p = tmp_path / "s.tsv"
    p.write_text("a\tb\tc\n1\n")
    t = bt.BigTable.open(str(p))
    assert t.row_cells(0) == ["1", "", ""]


def test_gz_table_opens_and_saves_gz(tmp_path):
    p = write_regional(tmp_path / "g.tsv.gz", 300, gz=True)
    t = bt.BigTable.open(p)
    assert t.nbase == 300 and t.row_cells(299)[0] == "Taxon 000299"
    t.set_cell(5, 1, "0.1")
    out = bt.edited_sibling(p)
    assert out.endswith("g_edited.tsv.gz")
    t.save(out)
    with gzip.open(out, "rt") as fh:
        rows = fh.read().splitlines()
    assert len(rows) == 301 and rows[6].split("\t")[1] == "0.1"


def test_preview_keeps_the_rest_of_the_file_on_save(tmp_path):
    p = write_regional(tmp_path / "pv.tsv", 1000)
    t = bt.BigTable.open(p, row_limit=100)
    assert t.truncated and t.nbase == 100
    t.set_cell(0, 1, "0.7")
    out = tmp_path / "pv_edited.tsv"
    t.save(str(out))
    lines = out.read_text().splitlines()
    assert len(lines) == 1001 and lines[1].split("\t")[1] == "0.7" and lines[1000].startswith("Taxon 000999")


def test_open_can_be_cancelled(big):
    ev = threading.Event()
    ev.set()
    with pytest.raises(bt.Cancelled):
        bt.BigTable.open(big, cancel=ev)


# ----------------------------------------------------------------------------------------------- filter and sort

def test_parse_filter_text():
    cols = ["name", "weight", "region"]
    assert bt.parse_filter_text("abies", cols) == [bt.Filter(None, "contains", "abies")]
    assert bt.parse_filter_text("region:global", cols) == [bt.Filter(2, "contains", "global")]
    assert bt.parse_filter_text("weight>=0.5 && region:", cols) == [bt.Filter(1, "ge", "0.5"), bt.Filter(2, "empty")]
    assert bt.parse_filter_text("Weight<1", cols) == [bt.Filter(1, "lt", "1")]
    assert bt.parse_filter_text("nocolumn>3", cols) == [bt.Filter(None, "contains", "nocolumn>3")]


def test_substring_filter(big):
    t = bt.BigTable.open(big)
    rows = bt.compute_view(t, [bt.Filter(None, "contains", "taxon 0001")])
    assert rows == list(range(100, 200))
    assert bt.compute_view(t, [bt.Filter(0, "contains", "000042")]) == [42]
    assert bt.compute_view(t, [bt.Filter(None, "contains", "zzz")]) == []


def test_numeric_compare_filter(small):
    t = bt.BigTable.open(small)
    ge = bt.compute_view(t, [bt.Filter(1, "ge", "1")])
    assert ge == [i for i in range(50) if i % 3 == 0]
    lt = bt.compute_view(t, [bt.Filter(1, "lt", "0.6")])
    assert lt == [i for i in range(50) if i % 3 == 2]
    both = bt.compute_view(t, [bt.Filter(1, "gt", "0.5"), bt.Filter(0, "contains", "000010")])
    assert both == [10]
    assert bt.compute_view(t, [bt.Filter(1, "equals", "0.875")]) == [i for i in range(50) if i % 3 == 1]


def test_sort_numeric_and_text_and_blank_last(tmp_path):
    p = tmp_path / "s.tsv"
    p.write_text("name\tweight\nb\t10\na\t9\nc\t\nd\t100\n")
    t = bt.BigTable.open(str(p))
    asc = bt.compute_view(t, sort=bt.SortSpec(1))
    assert [t.cell(r, 0) for r in asc] == ["a", "b", "d", "c"]          # numeric, not text, order; blank last
    desc = bt.compute_view(t, sort=bt.SortSpec(1, True))
    assert [t.cell(r, 0) for r in desc] == ["d", "b", "a", "c"]
    by_name = bt.compute_view(t, sort=bt.SortSpec(0, True))
    assert [t.cell(r, 0) for r in by_name] == ["d", "c", "b", "a"]


def test_filter_sees_edits(small):
    t = bt.BigTable.open(small)
    assert t.set_cell(7, 0, "Special taxon") is None
    assert bt.compute_view(t, [bt.Filter(None, "contains", "special")]) == [7]
    assert bt.compute_view(t, [bt.Filter(0, "contains", "000007")]) == []


def test_view_job_runs_on_a_thread_and_cancels(big):
    t = bt.BigTable.open(big)
    got = {}
    done = threading.Event()

    def finished(rows, err):
        got["rows"], got["err"] = rows, err
        done.set()

    bt.ViewJob(t, [bt.Filter(None, "contains", "taxon")], bt.SortSpec(0, True), finished).start()
    assert done.wait(30) and got["err"] is None and len(got["rows"]) == 200_000 and got["rows"][0] == 199_999
    done.clear()
    job = bt.ViewJob(t, [bt.Filter(1, "ge", "0")], bt.SortSpec(0, True), finished)
    job.cancel()
    job.start()
    job.join(30)
    assert done.is_set() and got["rows"] is None and got["err"] is None


# ----------------------------------------------------------------------------------------------- edits

def test_edit_overlay_and_undo_redo(small):
    t = bt.BigTable.open(small)
    assert t.set_cell(3, 1, "0.4") is None
    assert t.cell(3, 1) == "0.4" and t.is_edited(3, 1) and t.edited_cells == 1
    t.set_cell(3, 1, "0.5")
    assert t.edited_cells == 1
    assert t.undo() is not None and t.cell(3, 1) == "0.4"
    assert t.undo() is not None and t.cell(3, 1) == "1.25" and t.edited_cells == 0 and not t.is_dirty
    assert not t.can_undo()
    assert t.redo() is not None and t.cell(3, 1) == "0.4"
    t.set_cell(2, 1, "1")
    assert not t.can_redo()                      # a new edit clears redo


def test_setting_back_to_the_original_clears_the_mark(small):
    t = bt.BigTable.open(small)
    t.set_cell(0, 1, "0.1")
    t.set_cell(0, 1, "1.25")
    assert t.edited_cells == 0 and not t.is_dirty


def test_validation_rejects_bad_values(small):
    t = bt.BigTable.open(small)
    assert "number" in t.set_cell(0, 1, "heavy")
    assert "0 or more" in t.set_cell(0, 1, "-1")
    assert "finite" in t.set_cell(0, 1, "nan")
    assert t.edited_cells == 0
    assert t.set_cell(0, 1, "1.25") is None and t.set_cell(0, 1, "2") is None   # not capped at 1: native tier is 1.25
    assert bt.validate_value("taxid", "9606") is None and "whole" in bt.validate_value("taxid", "96.6")
    assert bt.validate_value("age_min_bp", "") is None and "number" in bt.validate_value("age_max_bp", "old")
    assert bt.validate_value("class", "crop") is None and "one of" in bt.validate_value("class", "wild")
    assert bt.validate_value("notes", "anything") is None
    assert "line break" in bt.validate_value("notes", "a\nb")
    assert t.set_cell(0, 0, "tab\there") is None and t.cell(0, 0) == "tab here"


def test_insert_and_delete_rows_and_save(small, tmp_path):
    t = bt.BigTable.open(small)
    rid = t.insert_row(1)                         # below row 1
    t.set_cell(rid, 0, "Inserted taxon")
    t.set_cell(rid, 1, "0.3")
    assert t.view[:3] == [0, 1, rid]
    assert t.delete_rows([0]) == 1
    assert t.total_rows == 50
    out = tmp_path / "out.tsv"
    t.save(str(out))
    lines = out.read_text().splitlines()
    assert len(lines) == 51
    assert lines[1].startswith("Taxon 000001") and lines[2].startswith("Inserted taxon\t0.3")
    assert "Taxon 000000" not in out.read_text()
    for _ in range(4):                            # weight, name, insert, delete
        assert t.undo() is not None
    assert t.total_rows == 50 and t.view[0] == 0 and not t.is_dirty


def test_undo_redo_of_structural_changes(small):
    t = bt.BigTable.open(small)
    t.delete_rows([2, 4])
    assert len(t.view) == 48
    t.undo()
    assert len(t.view) == 50 and t.view[2] == 2 and t.view[4] == 4 and not t.deleted
    t.redo()
    assert len(t.view) == 48 and t.deleted == {2, 4}
    rid = t.insert_row(-1)
    assert t.view[0] == rid
    t.undo()
    assert rid not in t.view
    t.redo()
    assert t.view[0] == rid and t.total_rows == 49


def test_unedited_rows_are_written_byte_for_byte(big, tmp_path):
    t = bt.BigTable.open(big)
    t.set_cell(10, 1, "0.01")
    out = tmp_path / "copy.tsv"
    t.save(str(out))
    a = open(big, "rb").read().split(b"\n")
    b = out.read_bytes().split(b"\n")
    assert len(a) == len(b)
    diff = [i for i, (x, y) in enumerate(zip(a, b)) if x != y]
    assert diff == [11]                            # header is line 0


def test_save_never_overwrites_by_default(small, tmp_path):
    t = bt.BigTable.open(small)
    t.set_cell(0, 1, "0.1")
    with pytest.raises(FileExistsError):
        t.save(small)
    target = tmp_path / "exists.tsv"
    target.write_text("keep me")
    with pytest.raises(FileExistsError):
        t.save(str(target))
    assert target.read_text() == "keep me"
    assert "0.1" not in open(small).read().splitlines()[1]
    t.save(small, overwrite=True)
    assert open(small).read().splitlines()[1].split("\t")[1] == "0.1"
    assert not any(n.endswith(".writing") for n in os.listdir(tmp_path))


def test_edited_sibling_name(tmp_path):
    p = tmp_path / "regional_taxa.tsv"
    p.write_text("a\n")
    first = bt.edited_sibling(str(p))
    assert first == str(tmp_path / "regional_taxa_edited.tsv")
    (tmp_path / "regional_taxa_edited.tsv").write_text("x")
    assert bt.edited_sibling(str(p)) == str(tmp_path / "regional_taxa_edited2.tsv")


def test_export_view_writes_filtered_rows_with_edits(small, tmp_path):
    t = bt.BigTable.open(small)
    t.set_cell(0, 1, "1.5")
    t.view = bt.compute_view(t, [bt.Filter(1, "ge", "1")], bt.SortSpec(0, True))
    out = tmp_path / "view.tsv"
    n = t.export_view(str(out))
    lines = out.read_text().splitlines()
    assert n == 17 and lines[0] == HEADER and lines[1].startswith("Taxon 000048") and lines[-1].split("\t")[1] == "1.5"
    with pytest.raises(FileExistsError):
        t.export_view(str(out))


def test_validate_all_lists_problems(tmp_path):
    p = tmp_path / "v.tsv"
    p.write_text("name\tweight\ttaxid\nA\t1\t10\nB\toops\t11\nC\t2\tx\n")
    t = bt.BigTable.open(str(p))
    problems = t.validate_all()
    assert [(r, c) for r, c, _m in problems] == [(1, 1), (2, 2)]


def test_column_help_for_known_columns():
    for name in ("name", "weight", "plausibility_category", "taxid", "age_min_bp", "plausible_from_ka_BP", "kingdom"):
        assert bt.column_help(name)
    assert bt.column_help("WEIGHT") == bt.column_help("weight")
    assert bt.column_help("made_up_column") == ""


def test_real_packaged_tables_open():
    import fillet
    folder = os.path.join(os.path.dirname(fillet.__file__), "data", "plausibility")
    for name in ("never_implausible.tsv", "plausible_taxa.tsv", "captive_prone.tsv"):
        t = bt.BigTable.open(os.path.join(folder, name))
        assert t.columns
    never = bt.BigTable.open(os.path.join(folder, "never_implausible.tsv"))
    assert "class" in never.columns and never.validate_all() == []


def test_gz_preview_with_blank_lines_saves_every_row_once(tmp_path):
    header = "name\tweight"
    rows = ["r%d\t1" % i for i in range(1, 11)]
    body = rows[0:2] + [""] + rows[2:5] + [""] + rows[5:]
    p = tmp_path / "t.tsv.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("\n".join([header] + body) + "\n")
    t = bt.BigTable.open(str(p), row_limit=4)
    assert t.truncated and t.nbase == 4
    out = tmp_path / "o.tsv.gz"
    t.save(str(out))
    with gzip.open(out, "rt") as fh:
        got = [ln.rstrip("\n") for ln in fh if ln.strip()]
    assert got == [header] + rows
