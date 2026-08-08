"""Tests for fillet.gui.read_ledger_dialog and ReadFatePanel's "Open
Ledger..." action -- read-fate ledger plan Phase 7."""
from __future__ import annotations

import csv
import gzip
import sqlite3

import pytest

qtpy = pytest.importorskip("qtpy")
from qtpy.QtWidgets import QApplication  # noqa: E402

from fillet.gui.read_ledger_dialog import (  # noqa: E402
    ReadLedgerDialog, _db_has_ledger_table, _find_ledger_file, _search_db, _search_file,
)
from fillet.gui.read_fate_panel import ReadFatePanel  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QApplication.instance() or QApplication([])
    yield app


def _make_fillet_db(path, sample_id="S1", with_ledger_table=False):
    con = sqlite3.connect(str(path))
    try:
        if with_ledger_table:
            con.execute("CREATE TABLE read_ledger(sample_id TEXT, read_id TEXT, ledger_key TEXT, final_fate TEXT)")
            con.execute(
                "INSERT INTO read_ledger VALUES (?,?,?,?)",
                (sample_id, "r1", f"{sample_id}::r1::0", "assigned"),
            )
            con.execute(
                "INSERT INTO read_ledger VALUES (?,?,?,?)",
                (sample_id, "r2", f"{sample_id}::r2::0", "unclassified_no_hits"),
            )
        con.commit()
    finally:
        con.close()


def _write_ledger_file(tmp_path, sample_id="S1", gz=True):
    analyses_dir = tmp_path / "Analyses" / sample_id
    analyses_dir.mkdir(parents=True, exist_ok=True)
    suffix = ".csv.gz" if gz else ".csv"
    path = analyses_dir / f"{sample_id}.read_ledger{suffix}"
    opener = gzip.open(path, "wt", newline="", encoding="utf-8") if gz else open(path, "w", newline="", encoding="utf-8")
    with opener as fh:
        w = csv.writer(fh)
        w.writerow(["ledger_key", "sample_id", "read_id", "final_fate"])
        w.writerow([f"{sample_id}::r1::0", sample_id, "r1", "assigned"])
        w.writerow([f"{sample_id}::r2::0", sample_id, "r2", "unclassified_no_hits"])
    return path


class TestFindLedgerFile:
    def test_finds_csv_gz_next_to_libraries_sibling_analyses_dir(self, tmp_path):
        lib_dir = tmp_path / "Libraries"
        lib_dir.mkdir()
        db_path = lib_dir / "S1.fillet"
        expected = _write_ledger_file(tmp_path, "S1", gz=True)
        found = _find_ledger_file(str(db_path), "S1")
        assert found == expected

    def test_returns_none_when_absent(self, tmp_path):
        lib_dir = tmp_path / "Libraries"
        lib_dir.mkdir()
        db_path = lib_dir / "S1.fillet"
        assert _find_ledger_file(str(db_path), "S1") is None

    def test_prefers_csv_gz_over_plain_csv(self, tmp_path):
        _write_ledger_file(tmp_path, "S1", gz=False)
        gz_path = _write_ledger_file(tmp_path, "S1", gz=True)
        lib_dir = tmp_path / "Libraries"
        lib_dir.mkdir()
        db_path = lib_dir / "S1.fillet"
        assert _find_ledger_file(str(db_path), "S1") == gz_path


class TestDbHasLedgerTable:
    def test_true_when_table_and_sample_rows_present(self, tmp_path):
        db_path = tmp_path / "S1.fillet"
        _make_fillet_db(db_path, "S1", with_ledger_table=True)
        assert _db_has_ledger_table(str(db_path), "S1") is True

    def test_false_when_table_absent(self, tmp_path):
        db_path = tmp_path / "S1.fillet"
        _make_fillet_db(db_path, "S1", with_ledger_table=False)
        assert _db_has_ledger_table(str(db_path), "S1") is False

    def test_false_when_table_present_but_other_sample(self, tmp_path):
        db_path = tmp_path / "S1.fillet"
        _make_fillet_db(db_path, "S1", with_ledger_table=True)
        assert _db_has_ledger_table(str(db_path), "S2") is False


class TestSearchDb:
    def test_no_query_returns_all_rows_for_sample(self, tmp_path):
        db_path = tmp_path / "S1.fillet"
        _make_fillet_db(db_path, "S1", with_ledger_table=True)
        cols, rows = _search_db(str(db_path), "S1", "")
        assert "read_id" in cols
        assert len(rows) == 2

    def test_query_filters_by_read_id(self, tmp_path):
        db_path = tmp_path / "S1.fillet"
        _make_fillet_db(db_path, "S1", with_ledger_table=True)
        cols, rows = _search_db(str(db_path), "S1", "r1")
        assert len(rows) == 1
        assert rows[0][cols.index("read_id")] == "r1"


class TestSearchFile:
    def test_no_query_returns_all_rows(self, tmp_path):
        path = _write_ledger_file(tmp_path, "S1", gz=True)
        cols, rows = _search_file(path, "")
        assert len(rows) == 2
        assert "ledger_key" in cols

    def test_query_filters_by_ledger_key(self, tmp_path):
        path = _write_ledger_file(tmp_path, "S1", gz=True)
        cols, rows = _search_file(path, "r2")
        assert len(rows) == 1
        assert rows[0][cols.index("read_id")] == "r2"

    def test_reads_plain_csv_without_gzip(self, tmp_path):
        path = _write_ledger_file(tmp_path, "S1", gz=False)
        cols, rows = _search_file(path, "")
        assert len(rows) == 2


class TestReadLedgerDialog:
    def test_uses_db_source_when_table_present(self, tmp_path):
        lib_dir = tmp_path / "Libraries"
        lib_dir.mkdir()
        db_path = lib_dir / "S1.fillet"
        _make_fillet_db(db_path, "S1", with_ledger_table=True)
        dlg = ReadLedgerDialog(str(db_path), "S1")
        assert dlg._use_db is True
        assert dlg._table.rowCount() == 2

    def test_falls_back_to_file_source_when_no_db_table(self, tmp_path):
        lib_dir = tmp_path / "Libraries"
        lib_dir.mkdir()
        db_path = lib_dir / "S1.fillet"
        _make_fillet_db(db_path, "S1", with_ledger_table=False)
        _write_ledger_file(tmp_path, "S1", gz=True)
        dlg = ReadLedgerDialog(str(db_path), "S1")
        assert dlg._use_db is False
        assert dlg._ledger_file is not None
        assert dlg._table.rowCount() == 2

    def test_reports_no_ledger_found_when_neither_source_exists(self, tmp_path):
        lib_dir = tmp_path / "Libraries"
        lib_dir.mkdir()
        db_path = lib_dir / "S1.fillet"
        _make_fillet_db(db_path, "S1", with_ledger_table=False)
        dlg = ReadLedgerDialog(str(db_path), "S1")
        assert "Build a ledger first" in dlg._status_lbl.text()

    def test_search_box_narrows_results(self, tmp_path):
        lib_dir = tmp_path / "Libraries"
        lib_dir.mkdir()
        db_path = lib_dir / "S1.fillet"
        _make_fillet_db(db_path, "S1", with_ledger_table=True)
        dlg = ReadLedgerDialog(str(db_path), "S1")
        dlg._search_box.setText("r1")
        dlg._search()
        assert dlg._table.rowCount() == 1


class TestOpenLedgerFromPanel:
    def test_open_ledger_does_nothing_without_db_path(self):
        panel = ReadFatePanel()
        panel._open_ledger()  # must not raise

    def test_open_ledger_prompts_when_all_samples_selected_with_multiple(self, tmp_path, monkeypatch):
        panel = ReadFatePanel()
        panel._db_path = str(tmp_path / "S1.fillet")
        panel._samples = ["S1", "S2"]
        panel._sample_combo.clear()
        panel._sample_combo.addItem("All samples")
        panel._sample_combo.addItem("S1")
        panel._sample_combo.addItem("S2")

        prompted = []
        monkeypatch.setattr(
            "qtpy.QtWidgets.QMessageBox.information",
            lambda *a, **k: prompted.append(1),
        )
        panel._open_ledger()
        assert prompted == [1]

    def test_open_ledger_opens_dialog_for_single_selected_sample(self, tmp_path, monkeypatch):
        db_path = tmp_path / "S1.fillet"
        _make_fillet_db(db_path, "S1", with_ledger_table=True)
        panel = ReadFatePanel()
        panel._db_path = str(db_path)
        panel._samples = ["S1"]
        panel._sample_combo.clear()
        panel._sample_combo.addItem("All samples")
        panel._sample_combo.addItem("S1")
        panel._sample_combo.setCurrentText("S1")

        opened = []
        import fillet.gui.read_ledger_dialog as _rld

        class _StubDialog:
            def __init__(self, db_path, sample_id, parent=None):
                opened.append((db_path, sample_id))

            def exec(self):
                return None

        monkeypatch.setattr(_rld, "ReadLedgerDialog", _StubDialog)
        panel._open_ledger()
        assert opened == [(str(db_path), "S1")]
