"""Qt-free tests of the sheet summary helper used by the Plausibility and Key decisions pages."""
from __future__ import annotations

from fillet.wizard import sheetfacts
from fillet.wizard.emit import Sheet

TEXT = (
    "library_id\tlatitude\tlongitude\tage_BP\tis_control\tudg_treatment\n"
    "a\t50.1\t-120.2\t13000\tFALSE\tnone\n"
    "b\t\t\t\tTRUE\t\n"
    "c\t10\t20\t5\tFALSE\tfull\n"
)


def test_snapshot_copies_an_in_memory_sheet():
    sheet = Sheet(columns=["library_id"], rows=[["a"], ["b"]], edited=True)
    cols, rows = sheetfacts.snapshot(sheet)
    rows[0][0] = "changed"
    assert sheet.rows[0][0] == "a" and cols == ["library_id"]
    assert sheetfacts.snapshot(None) is None


def test_table_for_reads_a_file_or_prefers_the_edited_copy(tmp_path):
    path = tmp_path / "s.tsv"
    path.write_text(TEXT, encoding="utf-8")
    cols, rows = sheetfacts.table_for(str(path))
    assert cols[0] == "library_id" and len(rows) == 3
    edited = (["library_id"], [["z"]])
    assert sheetfacts.table_for(str(path), edited) == edited
    assert sheetfacts.table_for(str(tmp_path / "missing.tsv")) is None
    assert sheetfacts.table_for(None) is None
    bad = tmp_path / "empty.tsv"
    bad.write_text("", encoding="utf-8")
    assert sheetfacts.table_for(str(bad)) is None


def test_facts_combine_both_pages(tmp_path):
    path = tmp_path / "s.tsv"
    path.write_text(TEXT, encoding="utf-8")
    facts = sheetfacts.facts_for(sheetfacts.table_for(str(path)))
    assert facts == {"libraries": 3, "controls": 1, "no_udg": 1, "with_coordinates": 2, "with_age": 2}
    assert sheetfacts.facts_for(None) is None
