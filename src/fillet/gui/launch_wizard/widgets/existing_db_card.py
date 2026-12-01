"""``ExistingDbCard``: "Already have the databases? Enter their folders" on the Pre-setup page.

The user types or browses to the folder of each database they already have (NCBI nt BLAST database, NCBI taxonomy,
KrakenUniq database). Each folder is checked on a worker as it is typed (400 ms after the last key); "Find them in a
folder..." scans a folder for all three; "Save and register" registers every good folder in the database registry and
keeps it as the default of every new run in the per-user paths file (the same file and registry the build flow
updates; see :func:`fillet.wizard.userconfig.save_existing_databases`). The confirmation names the files written.

The card is open while any database is missing or unreadable and collapses to its header when all three are valid.
"""
from __future__ import annotations

import os
from typing import Any, Dict, List, Optional

from qtpy.QtCore import Qt, QTimer, Signal
from qtpy.QtWidgets import (QFileDialog, QFrame, QGridLayout, QHBoxLayout, QLabel, QPushButton, QToolButton, QVBoxLayout,
                            QWidget)

from fillet.wizard import dbstatus, userconfig

from ..style import SPACE_M, SPACE_S, set_property
from ..workers import TaskRunner
from .path_field import PathField

CHECK_DELAY_MS = 400
ARROW_CLOSED = "▸"
ARROW_OPEN = "▾"
TITLE = "Already have the databases? Enter their folders"
INTRO = "Fillet checks each folder, registers it, and saves it as your default for every new run."
FIELD_TITLES = {"nt": "NCBI nt (BLAST database folder)", "taxonomy": "NCBI taxonomy (nodes.dmp, names.dmp)",
                "kraken": "KrakenUniq screening database folder"}
PLACEHOLDERS = {"nt": "Folder with the NT BLAST database", "taxonomy": "Folder with nodes.dmp and names.dmp (or the nodes.dmp file)",
                "kraken": "Folder of the KrakenUniq database"}


TIPS = {"nt": "The folder of the NCBI nt BLAST database you already have (the dated folder that holds nt.nal or nt.*.nin). "
              "Fillet checks it and reads the snapshot date from its manifest or folder name.",
        "taxonomy": "The folder with nodes.dmp and names.dmp from the NCBI taxonomy dump, or the nodes.dmp file itself.",
        "kraken": "The folder of the KrakenUniq screening database you already have (it holds database.kdb)."}


def _label(text: str = "", role: str = "") -> QLabel:
    label = QLabel(text)
    label.setWordWrap(True)
    label.setTextFormat(Qt.TextFormat.PlainText)
    label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
    if role:
        label.setProperty("role", role)
    return label


class ExistingDbCard(QFrame):
    """See the module docstring. ``saved`` is emitted with the :class:`userconfig.ExistingDbResult` after a save."""

    saved = Signal(object)

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self.setObjectName("keyCard")
        self._tasks = TaskRunner(self)
        self._open = True
        self._user_toggled = False
        self._prefilled = False
        self.last_result: Optional[userconfig.ExistingDbResult] = None
        self.ok: Dict[str, bool] = {p: False for p in dbstatus.PARTS}
        lay = QVBoxLayout(self)
        lay.setContentsMargins(SPACE_M, SPACE_S, SPACE_M, SPACE_S)
        lay.setSpacing(SPACE_S)

        self.header = QToolButton()
        self.header.setObjectName("sectionHeader")
        self.header.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        self.header.setMinimumWidth(60)
        self.header.setCursor(Qt.CursorShape.PointingHandCursor)
        self.header.clicked.connect(lambda _c=False: self.toggle(user=True))
        lay.addWidget(self.header, 0, Qt.AlignmentFlag.AlignLeft)

        self.body = QWidget()
        bl = QVBoxLayout(self.body)
        bl.setContentsMargins(0, 0, 0, 0)
        bl.setSpacing(SPACE_S)
        self.intro = _label(INTRO, "dim")
        bl.addWidget(self.intro)
        grid = QGridLayout()
        grid.setHorizontalSpacing(SPACE_M)
        grid.setColumnStretch(1, 1)
        self.fields: Dict[str, PathField] = {}
        self.field_status: Dict[str, QLabel] = {}
        self._timers: Dict[str, QTimer] = {}
        for r, part in enumerate(dbstatus.PARTS):
            name = QLabel(FIELD_TITLES[part])
            field = PathField(mode="dir", must_exist=False, placeholder=PLACEHOLDERS[part], caption="Choose the folder of the %s" % FIELD_TITLES[part])
            field.setAccessibleName(FIELD_TITLES[part])
            field.set_explanation(TIPS[part])
            status = _label("", "dim")
            status.setAccessibleName("%s check" % FIELD_TITLES[part])
            grid.addWidget(name, r * 2, 0, Qt.AlignmentFlag.AlignTop)
            grid.addWidget(field, r * 2, 1)
            grid.addWidget(status, r * 2 + 1, 1)
            self.fields[part] = field
            self.field_status[part] = status
            timer = QTimer(self)
            timer.setSingleShot(True)
            timer.setInterval(CHECK_DELAY_MS)
            timer.timeout.connect(lambda p=part: self._start_check(p))
            self._timers[part] = timer
            field.changed.connect(lambda _text, p=part: self._on_edited(p))
        bl.addLayout(grid)

        row = QHBoxLayout()
        self.find_button = QPushButton("Find them in a folder...")
        self.save_button = QPushButton("Save and register")
        for b in (self.find_button, self.save_button):
            b.setAutoDefault(False)
        self.find_button.setToolTip("Look for the three databases below a folder (read only), then fill in the newest of each")
        self.save_button.setToolTip("Register the folders that passed the check and keep them as the default of every new run")
        self.find_button.clicked.connect(lambda _c=False: self.find_in_folder())
        self.save_button.clicked.connect(lambda _c=False: self.save())
        row.addWidget(self.find_button)
        row.addWidget(self.save_button)
        row.addStretch(1)
        bl.addLayout(row)
        lay.addWidget(self.body)
        self.result_label = _label("")                  # outside the body: the confirmation stays visible when the card is closed
        self.result_label.setAccessibleName("Save result")
        self.result_label.setVisible(False)
        lay.addWidget(self.result_label)
        self._sync()
        self._update_save_button()

    # ------------------------------------------------------------------ open / closed

    def is_open(self) -> bool:
        return self._open

    def toggle(self, user: bool = False) -> None:
        self.set_open(not self._open, user=user)

    def set_open(self, opened: bool, *, user: bool = False) -> None:
        self._open = bool(opened)
        if user:
            self._user_toggled = True               # the user's choice is not overridden by a later status
        self._sync()

    def _sync(self) -> None:
        self.header.setText("%s %s" % (ARROW_OPEN if self._open else ARROW_CLOSED,
                                       TITLE if self._open else "Use other database folders..."))
        self.header.setAccessibleName("%s, %s" % (TITLE, "open" if self._open else "closed"))
        self.body.setVisible(self._open)

    def on_status(self, status: Any) -> None:
        """Open while a database is missing or unreadable, collapse when all three are valid (unless the user chose)."""
        if status is None or self._user_toggled:
            return
        self.set_open(not status.all_valid)

    # ------------------------------------------------------------------ prefill

    def prefill(self) -> None:
        """Fill the fields from the saved folders (the paths file, else the newest registered ones), once, on a worker."""
        if self._prefilled:
            return
        self._prefilled = True
        self._tasks.submit("prefill", dbstatus.configured_paths, self._on_prefill)

    def _on_prefill(self, result: Any, error: Optional[str]) -> None:
        if error is not None or not result:
            return
        for part, value in dict(result).items():
            field = self.fields.get(part)
            if field is not None and value and not field.text():
                field.set_path(str(value))
                self._start_check(part)

    # ------------------------------------------------------------------ per-field check

    def paths(self) -> Dict[str, str]:
        return {part: field.text().strip() for part, field in self.fields.items()}

    def _on_edited(self, part: str) -> None:
        self.ok[part] = False
        self._update_save_button()
        if not self.fields[part].text().strip():
            self.field_status[part].setText("")
            self._timers[part].stop()
            return
        self.field_status[part].setText("checking ...")
        set_property(self.field_status[part], "role", "dim")
        self._timers[part].start()

    def _start_check(self, part: str) -> None:
        text = self.fields[part].text().strip()
        if not text:
            return
        kind = dbstatus.PART_KINDS[part]
        self._tasks.submit("check_" + part, lambda: userconfig.check_database(kind, text),
                           lambda result, error, p=part, t=text: self._on_checked(p, t, result, error))

    def _on_checked(self, part: str, text: str, result: Any, error: Optional[str]) -> None:
        if text != self.fields[part].text().strip():
            return                                          # the field changed again; a newer check is coming
        if error is not None or result is None:
            ok, line = False, "could not be checked (%s)" % (error or "no result")
        else:
            ok, line, _folder = result
        self.ok[part] = bool(ok)
        self.field_status[part].setText(("✓ " if ok else "✕ ") + line)
        set_property(self.field_status[part], "role", "ok" if ok else "error")
        self._update_save_button()

    def check_now(self, part: str) -> None:
        """Check one field without waiting for the typing delay (used after a fill and by tests)."""
        self._timers[part].stop()
        self._start_check(part)

    def _update_save_button(self) -> None:
        self.save_button.setEnabled(any(p.strip() for p in self.paths().values()))

    # ------------------------------------------------------------------ scan

    def ask_folder(self) -> str:
        """Ask which folder to look in (tests replace this seam). '' means cancelled."""
        return QFileDialog.getExistingDirectory(self, "Find the databases below this folder") or ""

    def find_in_folder(self, folder: Optional[str] = None) -> None:
        folder = folder if folder is not None else self.ask_folder()
        if not folder:
            return
        self.result_label.setText("Looking for databases below %s ..." % folder)
        set_property(self.result_label, "role", "dim")
        self.result_label.setVisible(True)

        def work() -> Dict[str, str]:
            from fillet import dbregistry
            found = dbregistry.scan([folder], max_depth=4)
            best: Dict[str, Any] = {}
            for e in found:
                part = next((p for p, k in dbstatus.PART_KINDS.items() if k == e.kind), None)
                if part is None:
                    continue
                rank = (str(e.nt_date or e.tax_date or ""), str(e.path))
                if part not in best or rank > best[part][0]:
                    best[part] = (rank, e.path)
            return {part: path for part, (_rank, path) in best.items()}

        self._tasks.submit("scan", work, lambda result, error: self._on_scanned(folder, result, error))

    def _on_scanned(self, folder: str, result: Any, error: Optional[str]) -> None:
        if error is not None or result is None:
            self.result_label.setText("The scan of %s failed: %s" % (folder, error or "no result"))
            set_property(self.result_label, "role", "error")
            return
        for part, path in result.items():
            self.fields[part].set_path(path)
            self.check_now(part)
        names = [FIELD_TITLES[p].split(" (")[0] for p in dbstatus.PARTS if p in result]
        self.result_label.setText("Found %s below %s." % (", ".join(names), folder) if names
                                  else "No databases found below %s (looked 4 folders deep)." % folder)
        set_property(self.result_label, "role", "dim" if names else "warn")

    # ------------------------------------------------------------------ save

    def save(self) -> None:
        """Register and keep the folders on a worker; the confirmation shows the file that was written."""
        paths = self.paths()
        self.save_button.setEnabled(False)
        self.result_label.setText("Saving ...")
        set_property(self.result_label, "role", "dim")
        self.result_label.setVisible(True)
        self._tasks.submit("save", lambda: userconfig.save_existing_databases(paths["nt"], paths["taxonomy"], paths["kraken"]),
                           self._on_saved)

    def _on_saved(self, result: Any, error: Optional[str]) -> None:
        self._update_save_button()
        if error is not None or result is None:
            self.result_label.setText("Could not save: %s" % (error or "no result"))
            set_property(self.result_label, "role", "error")
            return
        self.last_result = result
        self._user_toggled = True                   # the confirmation stays on screen when the status turns all-valid
        text = ("✓ " if result.ok else "✕ ") + result.message
        self.result_label.setText(text)
        set_property(self.result_label, "role", "ok" if result.ok else "error")
        for key, why in result.problems.items():
            part = next(p for p, k in dbstatus.PART_KEYS.items() if k == key)
            self.field_status[part].setText("✕ " + why)
            set_property(self.field_status[part], "role", "error")
        self.saved.emit(result)
