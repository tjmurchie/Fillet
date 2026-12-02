"""The database-registry panel of the Databases page.

It lists what the registry (``fillet.dbregistry``) knows, each database with its snapshot-date badge, offers a folder
scan, registers scan results only when the user asks, forgets a registry entry (never the files), and proposes consistent
Kraken + NT + taxonomy sets with their date-skew assessment. Choosing a set is only announced through
``combination_chosen``; the page decides what to write into the wizard state.

Nothing here touches the disk on the GUI thread: loading, scanning, registering and forgetting run on a
:class:`~..workers.TaskRunner` and come back through callbacks. A registry that is empty, missing or unreadable is
reported in one line and never blocks typing the paths by hand.
"""
from __future__ import annotations

import os
from typing import Any, List, Optional, Tuple

from qtpy.QtCore import Qt, Signal
from qtpy.QtWidgets import (QAbstractItemView, QComboBox, QFileDialog, QGroupBox, QHBoxLayout, QLabel, QMessageBox,
                            QPushButton, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget)

from fillet import dbregistry as R
from fillet.wizard import dbchoice

from ..style import GLYPH_WARNING, SPACE_S, TABLE_HEADER_HEIGHT, TABLE_ROW_HEIGHT, fit_columns, repolish, style_table
from ..workers import TaskRunner

COLUMNS = ("Kind", "Id", "Snapshot date", "Folder", "State")
COLUMN_HELP = {
    "Kind": "Which database this is: NCBI nt (BLAST), the taxonomy snapshot, or the KrakenUniq screening database.",
    "Id": "The build id that names the snapshot. Pick the one a run should use on the Databases step.",
    "Snapshot date": "The date of the NCBI snapshot the database was built from. Use the same date across databases of one run.",
    "Folder": "Where the database lives on disk. Fillet never changes these files when you forget an entry.",
    "State": "Whether Fillet has checked that the files are present and complete.",
}
CENTERED_COLUMNS = (0, 2, 4)       # Kind, Snapshot date, State: short values read better centred; Id and Folder stay left
FOUND_STATE = "found (not checked)"
_HOW_TEXT = {"built_by_fillet": "built by Fillet", "registered_manually": "registered", "discovered": "discovered"}


def _label(text: str = "", role: str = "dim") -> QLabel:
    lab = QLabel(text)
    lab.setWordWrap(True)
    lab.setTextFormat(Qt.TextFormat.PlainText)
    if role:
        lab.setProperty("role", role)
    return lab


class RegistryBox(QGroupBox):
    """See the module docstring."""

    combination_chosen = Signal(object)         # a fillet.dbregistry.Combination
    registry_changed = Signal()                 # after a successful register or forget

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__("Registered databases", parent)
        self.setObjectName("registryBox")
        self._tasks = TaskRunner(self)
        self._registry: Any = None
        self._rows: List[dbchoice.Row] = []             # registered databases
        self._found: List[R.Entry] = []                 # scan results that are not registered yet
        self._found_rows: List[dbchoice.Row] = []
        self._display: List[Tuple[str, int]] = []       # per table row: ("registered" | "found", index into the list above)
        self._combos: List[R.Combination] = []
        self._scan_start = os.path.expanduser("~")
        self.load_error = ""
        self.message = ""

        lay = QVBoxLayout(self)
        lay.setSpacing(SPACE_S)
        self.status = _label("")
        self.status.setAccessibleName("Registry status")
        lay.addWidget(self.status)

        self.table = QTableWidget(0, len(COLUMNS))
        self.table.setHorizontalHeaderLabels(list(COLUMNS))
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.table.setTextElideMode(Qt.TextElideMode.ElideMiddle)
        self.table.setWordWrap(False)
        self.table.verticalHeader().setVisible(False)
        style_table(self.table, help_header=True)
        from .help_header import ROLE_HELP
        for c, name in enumerate(COLUMNS):
            head = self.table.horizontalHeaderItem(c)
            if head is not None:
                head.setData(ROLE_HELP, "**%s**\n\n%s" % (name, COLUMN_HELP[name]))
        for c in CENTERED_COLUMNS:
            head = self.table.horizontalHeaderItem(c)
            if head is not None:
                head.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
        self.table.setMinimumHeight(TABLE_HEADER_HEIGHT + 3 * TABLE_ROW_HEIGHT + 4)
        self.table.setMaximumHeight(TABLE_HEADER_HEIGHT + 6 * TABLE_ROW_HEIGHT + 4)
        self.table.setAccessibleName("Registered databases")
        self.table.itemSelectionChanged.connect(self._update_buttons)
        lay.addWidget(self.table)

        buttons = QHBoxLayout()
        buttons.setSpacing(SPACE_S)
        self.scan_button = QPushButton("Scan folder...")
        self.scan_button.setToolTip("Look for databases below a folder (read only; nothing is registered until you click Register)")
        self.scan_button.clicked.connect(self.scan_dialog)
        self.register_button = QPushButton("Register")
        self.register_button.setToolTip("Add the selected found databases to the registry (all found ones when none is selected)")
        self.register_button.clicked.connect(self.register_found)
        self.forget_button = QPushButton("Forget")
        self.forget_button.setToolTip("Remove the selected entry from the registry; the database files are not touched")
        self.forget_button.clicked.connect(lambda _checked=False: self.forget_selected())     # clicked(bool) must not become `confirm`
        self.refresh_button = QPushButton("Refresh")
        self.refresh_button.setToolTip("Read the registry again")
        self.refresh_button.clicked.connect(self.refresh)
        for b in (self.scan_button, self.register_button, self.forget_button, self.refresh_button):
            b.setAutoDefault(False)
            buttons.addWidget(b)
        buttons.addStretch(1)
        lay.addLayout(buttons)

        row = QHBoxLayout()
        row.setSpacing(SPACE_S)
        row.addWidget(QLabel("<b>Suggested set</b>"))
        self.combo = QComboBox()
        self.combo.setAccessibleName("Suggested database set")
        self.combo.setToolTip("Taxonomy, NT and screening database that were built from each other")
        self.combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.combo.setMinimumContentsLength(12)
        self.combo.currentIndexChanged.connect(self._on_combo)
        row.addWidget(self.combo, 1)
        self.use_button = QPushButton("Use this set")
        self.use_button.setAutoDefault(False)
        self.use_button.setToolTip("Fill the paths above from this set and record its ids and snapshot dates in the profile")
        self.use_button.clicked.connect(self.use_selected_combination)
        row.addWidget(self.use_button)
        lay.addLayout(row)
        self.skew_label = _label("")
        self.skew_label.setAccessibleName("Date skew")
        lay.addWidget(self.skew_label)
        self.choice_label = _label("")
        self.choice_label.setAccessibleName("Recorded choice")
        lay.addWidget(self.choice_label)
        self._update_buttons()
        self._on_combo(-1)

    # ================================================================== loading

    def refresh(self) -> None:
        """Read the registry on the worker and rebuild the list and the suggestions."""
        self.status.setText("reading the database registry ...")

        def work() -> Tuple[Any, List[dbchoice.Row], List[R.Combination]]:
            reg = R.load()
            return reg, dbchoice.registry_view(reg), dbchoice.propose(reg)

        self._tasks.submit("load", work, self._on_loaded)

    def _on_loaded(self, result: Any, error: Optional[str]) -> None:
        if error is not None or result is None:
            self.load_error = error or "no result"
            self._registry, self._rows, self._combos = None, [], []
        else:
            self.load_error = ""
            self._registry, self._rows, self._combos = result
        self._fill_combo()
        self._rebuild()

    def registry(self) -> Any:
        return self._registry

    def entries(self) -> List[R.Entry]:
        return list(self._registry.entries) if self._registry is not None else []

    # ================================================================== table

    def _rebuild(self) -> None:
        self._display = [("registered", i) for i in range(len(self._rows))] + [("found", i) for i in range(len(self._found_rows))]
        self.table.setRowCount(len(self._display))
        for r, (source, idx) in enumerate(self._display):
            row = (self._rows if source == "registered" else self._found_rows)[idx]
            if source == "found":
                state = FOUND_STATE            # a recognised folder is not a health-checked database
            elif not row.exists:
                state = "%s, folder missing" % _HOW_TEXT.get(row.how, row.how or "registered")
            else:
                state = _HOW_TEXT.get(row.how, row.how or "registered")
            cells = (row.kind_label, row.id, row.badge, row.path, ("%s %s" % (GLYPH_WARNING, state)) if (source == "registered" and not row.exists) else state)
            for c, text in enumerate(cells):
                item = QTableWidgetItem(text)
                item.setFlags(Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEnabled)
                if c in CENTERED_COLUMNS:
                    item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                else:
                    item.setTextAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
                if c == 3:
                    item.setToolTip(row.path + (("\n" + row.notes) if row.notes else ""))
                else:
                    item.setToolTip(text)              # a long value is elided in the cell; the tip shows all of it
                self.table.setItem(r, c, item)
        fit_columns(self.table)
        self._set_status()
        self._update_buttons()

    def _set_status(self) -> None:
        reg = self._registry
        role = "dim"
        if self.load_error:
            text = "%s the database registry could not be read (%s). You can still type the paths above." % (GLYPH_WARNING, self.load_error)
            role = "warn"
        elif reg is not None and reg.corrupt:
            text = "%s the database registry %s could not be read; it is treated as empty. You can still type the paths above." % (GLYPH_WARNING, reg.path)
            role = "warn"
        elif not self._rows and not self._found_rows:
            text = "No databases are registered yet. Use Scan folder... to look for some, or type the paths above."
        else:
            where = ("in %s" % reg.path) if reg is not None else ""
            text = "%d registered %s" % (len(self._rows), where)
            if self._found_rows:
                text += "; %d found by the last scan and not registered yet" % len(self._found_rows)
        if reg is not None and reg.newer and not self.load_error:
            text += " (written by a newer Fillet: read only)"
        if self.message:
            text += "\n" + self.message
        self.status.setText(text.strip())
        self.status.setProperty("role", role)
        repolish(self.status)

    def row_count(self) -> int:
        return self.table.rowCount()

    def row_texts(self, row: int) -> List[str]:
        item_of = self.table.item
        return [item_of(row, c).text() if item_of(row, c) is not None else "" for c in range(self.table.columnCount())]

    def row_ids(self) -> List[str]:
        return [self.table.item(r, 1).text() for r in range(self.table.rowCount())]

    def select_row(self, row: int) -> None:
        self.table.selectRow(row)

    def _selected(self) -> List[Tuple[str, int]]:
        rows = sorted({i.row() for i in self.table.selectedIndexes()})
        return [self._display[r] for r in rows if 0 <= r < len(self._display)]

    def _update_buttons(self) -> None:
        selected = self._selected()
        self.forget_button.setEnabled(any(s == "registered" for s, _ in selected))
        self.register_button.setEnabled(bool(self._found))

    # ================================================================== scan and register

    def scan_dialog(self) -> None:
        folder = QFileDialog.getExistingDirectory(self, "Scan this folder for databases", self._scan_start)
        if folder:
            self.scan_folder(folder)

    def scan_folder(self, folder: str) -> None:
        """Look for databases below *folder* on the worker. Read only: nothing is registered or written."""
        self._scan_start = folder
        self.message = "scanning %s ..." % folder
        self._set_status()

        def work() -> Tuple[List[R.Entry], int, List[dbchoice.Row]]:
            found = R.scan([folder])
            new, known = dbchoice.split_found(found, R.load())
            return new, len(known), dbchoice.registry_view(new)

        self._tasks.submit("scan", work, lambda result, error: self._on_scanned(folder, result, error))

    def _on_scanned(self, folder: str, result: Any, error: Optional[str]) -> None:
        if error is not None or result is None:
            self.message = "%s the scan of %s failed: %s" % (GLYPH_WARNING, folder, error or "no result")
            self._set_status()
            return
        self._found, known, self._found_rows = result[0], result[1], result[2]
        self.message = "scan of %s: %d new, %d already registered" % (folder, len(self._found), known)
        self._rebuild()

    def register_found(self) -> None:
        """Register the selected found databases (all found ones when none is selected). The only action that writes."""
        picked = [idx for source, idx in self._selected() if source == "found"]
        entries = [self._found[i] for i in picked] if picked else list(self._found)
        if not entries:
            return
        self.message = "registering %d database(s) ..." % len(entries)
        self._set_status()
        self._tasks.submit("register", lambda: R.register_scan(entries), lambda result, error: self._on_registered(entries, result, error))

    def _on_registered(self, entries: List[R.Entry], result: Any, error: Optional[str]) -> None:
        if error is not None or result is None:
            self.message = "%s could not register: %s" % (GLYPH_WARNING, error or "no result")
            self._set_status()
            return
        added, known = result
        keep = [(e, r) for e, r in zip(self._found, self._found_rows) if not any(e is x for x in entries)]
        self._found = [e for e, _ in keep]
        self._found_rows = [r for _, r in keep]
        self.message = "registered %d database(s)%s" % (len(added), ("; %d were already registered" % len(known)) if known else "")
        self.registry_changed.emit()
        self.refresh()

    # ================================================================== forget

    def forget_selected(self, confirm: bool = True) -> None:
        """Remove the selected registry entry (the registry only, never the database files)."""
        picked = [self._rows[i] for source, i in self._selected() if source == "registered"]
        if not picked:
            return
        row = picked[0]
        if confirm:
            answer = QMessageBox.question(
                self, "Forget database", "Remove %s from the registry?\nThe files in %s are not touched." % (row.id, row.path),
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No, QMessageBox.StandardButton.No)
            if answer != QMessageBox.StandardButton.Yes:
                return
        self.message = "forgetting %s ..." % row.id
        self._set_status()
        self._tasks.submit("forget", lambda: R.forget(row.id), lambda result, error: self._on_forgotten(row.id, error))

    def _on_forgotten(self, entry_id: str, error: Optional[str]) -> None:
        if error is not None:
            self.message = "%s could not forget %s: %s" % (GLYPH_WARNING, entry_id, error)
            self._set_status()
            return
        self.message = "forgot %s (the files were not touched)" % entry_id
        self.registry_changed.emit()
        self.refresh()

    # ================================================================== suggested sets

    def _fill_combo(self) -> None:
        self.combo.blockSignals(True)
        self.combo.clear()
        for c in self._combos:
            self.combo.addItem(dbchoice.combination_label(c))
        self.combo.blockSignals(False)
        self.combo.setEnabled(bool(self._combos))
        self.use_button.setEnabled(bool(self._combos))
        self._on_combo(self.combo.currentIndex())

    def combinations(self) -> List[R.Combination]:
        return list(self._combos)

    def current_combination(self) -> Optional[R.Combination]:
        i = self.combo.currentIndex()
        return self._combos[i] if 0 <= i < len(self._combos) else None

    def _on_combo(self, index: int) -> None:
        combo = self._combos[index] if 0 <= index < len(self._combos) else None
        if combo is None:
            self.skew_label.setText("")
            self.skew_label.setProperty("role", "dim")
        else:
            level, text = dbchoice.skew_text(combo.skew)
            self.skew_label.setText(text)
            self.skew_label.setProperty("role", "warn" if level == "warning" else "dim")
        repolish(self.skew_label)

    def use_selected_combination(self) -> None:
        combo = self.current_combination()
        if combo is not None:
            self.combination_chosen.emit(combo)

    def show_choice(self, block: Optional[dict]) -> None:
        """Show which registry set the state records (empty when the paths were typed by hand)."""
        self.choice_label.setText(dbchoice.describe_choice(block))

    def show_skew(self, level_text: Tuple[str, str]) -> None:
        """Show the skew line of an applied selection (``(level, text)`` from :func:`dbchoice.skew_text`)."""
        level, text = level_text
        self.skew_label.setText(text)
        self.skew_label.setProperty("role", "warn" if level == "warning" else "dim")
        repolish(self.skew_label)
