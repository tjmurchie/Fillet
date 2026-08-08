"""Fillet Read Ledger drill-down dialog -- per-read pipeline history lookup,
opened via ReadFatePanel's "Open Ledger..." action.

Reads directly from the .fillet database's read_ledger table when present
(--read-ledger-in-db), else streams the ledger file on disk -- never loads a
full multi-GB ledger into memory either way.
"""
from __future__ import annotations

import csv
import gzip
import sqlite3
from pathlib import Path
from typing import List, Optional, Tuple

from qtpy.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QLabel, QLineEdit, QPushButton,
    QTableWidget, QTableWidgetItem, QHeaderView, QMessageBox,
)

_MAX_RESULTS = 500


def _find_ledger_file(db_path: str, sample_id: str) -> Optional[Path]:
    """Locate {sample}.read_ledger.* next to the .fillet's sibling Analyses/
    directory -- the same Libraries/<sample>.fillet -> Analyses/<sample>/
    layout MainWindow._open_deconvolve_dialog() already relies on."""
    lib_dir = Path(db_path).parent
    analyses_dir = lib_dir.parent / "Analyses" / sample_id
    for suffix in (".csv.gz", ".tsv.gz", ".csv", ".tsv"):
        candidate = analyses_dir / f"{sample_id}.read_ledger{suffix}"
        if candidate.exists():
            return candidate
    return None


def _db_has_ledger_table(db_path: str, sample_id: str) -> bool:
    con = sqlite3.connect(db_path)
    try:
        cur = con.execute(
            "SELECT name FROM sqlite_master WHERE type='table' AND name='read_ledger'"
        )
        if cur.fetchone() is None:
            return False
        cur = con.execute("SELECT 1 FROM read_ledger WHERE sample_id=? LIMIT 1", (sample_id,))
        return cur.fetchone() is not None
    except sqlite3.Error:
        return False
    finally:
        con.close()


def _search_db(db_path: str, sample_id: str, query: str) -> Tuple[List[str], List[List[str]]]:
    con = sqlite3.connect(db_path)
    try:
        cols = [r[1] for r in con.execute("PRAGMA table_info(read_ledger)")]
        if query:
            like = f"%{query}%"
            sql = (
                "SELECT * FROM read_ledger WHERE sample_id=? "
                f"AND (read_id LIKE ? OR ledger_key LIKE ?) LIMIT {_MAX_RESULTS}"
            )
            rows = con.execute(sql, (sample_id, like, like)).fetchall()
        else:
            sql = f"SELECT * FROM read_ledger WHERE sample_id=? LIMIT {_MAX_RESULTS}"
            rows = con.execute(sql, (sample_id,)).fetchall()
        return cols, [[str(v) for v in row] for row in rows]
    finally:
        con.close()


def _search_file(path: Path, query: str) -> Tuple[List[str], List[List[str]]]:
    is_gz = path.suffix == ".gz"
    delimiter = "\t" if ".tsv" in path.suffixes else ","
    opener = gzip.open(path, "rt", encoding="utf-8", newline="") if is_gz \
        else open(path, "r", encoding="utf-8", newline="")
    matches: List[List[str]] = []
    with opener as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        cols = reader.fieldnames or []
        for row in reader:
            if query and query not in row.get("read_id", "") and query not in row.get("ledger_key", ""):
                continue
            matches.append([row.get(c, "") for c in cols])
            if len(matches) >= _MAX_RESULTS:
                break
    return cols, matches


class ReadLedgerDialog(QDialog):
    """Per-read drill-down into a sample's read-fate ledger, keyed on
    ledger_key/read_id."""

    def __init__(self, db_path: str, sample_id: str, parent=None):
        super().__init__(parent)
        self._db_path = db_path
        self._sample_id = sample_id
        self._ledger_file: Optional[Path] = None
        self._use_db = _db_has_ledger_table(db_path, sample_id)
        if not self._use_db:
            self._ledger_file = _find_ledger_file(db_path, sample_id)
        self.setWindowTitle(f"Read Ledger — {sample_id}")
        self.resize(1100, 600)
        self._build_ui()
        self._search()

    def _build_ui(self) -> None:
        lay = QVBoxLayout(self)

        if self._use_db:
            source_text = "Source: .fillet database (read_ledger table)"
        elif self._ledger_file:
            source_text = f"Source: {self._ledger_file}"
        else:
            source_text = "No ledger found for this sample."
        source_lbl = QLabel(source_text)
        source_lbl.setStyleSheet("color: #888;")
        lay.addWidget(source_lbl)

        row = QHBoxLayout()
        row.addWidget(QLabel("Search read_id / ledger_key:"))
        self._search_box = QLineEdit()
        self._search_box.setPlaceholderText("Leave blank to browse the first rows")
        self._search_box.returnPressed.connect(self._search)
        row.addWidget(self._search_box)
        search_btn = QPushButton("Search")
        search_btn.clicked.connect(self._search)
        row.addWidget(search_btn)
        lay.addLayout(row)

        self._table = QTableWidget()
        self._table.setEditTriggers(QTableWidget.NoEditTriggers)
        self._table.setAlternatingRowColors(True)
        self._table.setSelectionBehavior(QTableWidget.SelectRows)
        self._table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        lay.addWidget(self._table)

        self._status_lbl = QLabel("")
        self._status_lbl.setStyleSheet("color: #888;")
        lay.addWidget(self._status_lbl)

    def _search(self) -> None:
        if not self._use_db and not self._ledger_file:
            self._status_lbl.setText(
                "Build a ledger first: --read-ledger compact|full on fillet metagenome/"
                "batch, or `fillet read-fate --rebuild-ledger` for an already-completed run."
            )
            return
        query = self._search_box.text().strip()
        try:
            if self._use_db:
                cols, rows = _search_db(self._db_path, self._sample_id, query)
            else:
                cols, rows = _search_file(self._ledger_file, query)
        except (OSError, sqlite3.Error) as exc:
            QMessageBox.warning(self, "Ledger search failed", str(exc))
            return

        self._table.setColumnCount(len(cols))
        self._table.setHorizontalHeaderLabels(cols)
        self._table.setRowCount(len(rows))
        for r, row_vals in enumerate(rows):
            for c, val in enumerate(row_vals):
                self._table.setItem(r, c, QTableWidgetItem(str(val)))
        self._table.resizeColumnsToContents()

        suffix = f" (showing first {_MAX_RESULTS})" if len(rows) >= _MAX_RESULTS else ""
        self._status_lbl.setText(f"{len(rows)} row{'s' if len(rows) != 1 else ''}{suffix}")
