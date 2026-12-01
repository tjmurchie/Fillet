"""Dialogs of the draft feature: the recovery list shown at start-up and the history of the current draft.

Both dialogs only report a choice (``action`` and the chosen item); the window carries it out.
"""
from __future__ import annotations

from typing import Any, Callable, List, Optional, Sequence, Tuple

from qtpy.QtCore import Qt
from qtpy.QtWidgets import (QAbstractItemView, QDialog, QHBoxLayout, QLabel, QMessageBox, QPlainTextEdit, QPushButton, QTableWidget,
                            QTableWidgetItem, QVBoxLayout)

from fillet.wizard import controltips, drafts


def _tip(caption: str) -> str:
    return controltips.tooltip_for("drafts", caption)


def _when(text: str) -> str:
    """'2026-11-13T09:05:01' as '2026-11-13 09:05'."""
    return text[:16].replace("T", " ") if text else ""


class _Base(QDialog):
    def _button(self, text: str, slot: Callable[[], Any], row: QHBoxLayout) -> QPushButton:
        b = QPushButton(text)
        b.setAutoDefault(False)
        b.setToolTip(_tip(text))
        b.clicked.connect(lambda _checked=False: slot())
        row.addWidget(b)
        return b


class RecoverDialog(_Base):
    """Lists recoverable drafts. Buttons: Recover draft, Open draft (read only), Keep for later, Delete draft, Decide later."""

    COLUMNS = ("Run", "Workflow", "Last step", "Last updated", "Samples", "What happened")

    def __init__(self, infos: Sequence[Any], page_title: Optional[Callable[[str], str]] = None, parent: Any = None,
                 protect_ids: Sequence[str] = ()) -> None:
        super().__init__(parent)
        self.protect_ids: Tuple[str, ...] = tuple(protect_ids)    # session ids of the open window(s): never deleted
        self.setWindowTitle("Recover your work")
        self.setModal(True)
        self.resize(1040, 360)
        self._title = page_title or (lambda key: key)
        self.infos: List[Any] = list(infos)
        self.action: Optional[str] = None
        self.chosen: Optional[Any] = None           # the draft to recover
        self.discarded: List[Any] = []
        self.kept: List[Any] = []
        self.preview: Optional[QDialog] = None
        lay = QVBoxLayout(self)
        self.intro = QLabel("The wizard found drafts of runs that were not saved. Choose what to do with each.")
        self.intro.setWordWrap(True)
        lay.addWidget(self.intro)
        self.table = QTableWidget(0, len(self.COLUMNS))
        self.table.setAccessibleName("Recoverable drafts")
        self.table.setToolTip("One row per draft. Select a row, then choose a button below.")
        self.table.setHorizontalHeaderLabels(list(self.COLUMNS))
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setVisible(False)
        self.table.itemSelectionChanged.connect(self._update_buttons)
        self.table.itemDoubleClicked.connect(lambda _item: self.recover())
        lay.addWidget(self.table, 1)
        self.note = QLabel("")
        self.note.setWordWrap(True)
        self.note.setProperty("role", "dim")
        lay.addWidget(self.note)
        row = QHBoxLayout()
        self.recover_button = self._button("Recover draft", self.recover, row)
        self.open_button = self._button("Open draft (read only)", self.open_preview, row)
        self.keep_button = self._button("Keep for later", self.keep, row)
        self.discard_button = self._button("Delete draft", self.discard, row)
        row.addStretch(1)
        self.later_button = self._button("Decide later", self.reject, row)
        lay.addLayout(row)
        self._fill()
        if self.infos:
            self.table.selectRow(0)
        self._update_buttons()

    # ------------------------------------------------------------------ list

    def _fill(self) -> None:
        self.table.setRowCount(len(self.infos))
        for r, info in enumerate(self.infos):
            cells = (info.name or "(unnamed)", info.workflow, self._title(info.page_key) if info.page_key else "",
                     _when(info.updated), "" if info.n_samples is None else str(info.n_samples), info.status_text)
            for c, text in enumerate(cells):
                item = QTableWidgetItem(text)
                item.setData(Qt.ItemDataRole.UserRole, info.session_id)
                self.table.setItem(r, c, item)
        self.table.resizeColumnsToContents()
        last = len(self.COLUMNS) - 1
        self.table.setColumnWidth(last, max(self.table.columnWidth(last), 230))
        self.table.horizontalHeader().setStretchLastSection(True)

    def selected_infos(self) -> List[Any]:
        rows = sorted({i.row() for i in self.table.selectedIndexes()})
        return [self.infos[r] for r in rows if 0 <= r < len(self.infos)]

    def _update_buttons(self) -> None:
        sel = self.selected_infos()
        self.recover_button.setEnabled(len(sel) == 1)
        self.open_button.setEnabled(len(sel) == 1)
        self.keep_button.setEnabled(bool(self.infos))
        self.discard_button.setEnabled(bool(sel))
        self.note.setText("" if len(sel) <= 1 else "Select a single draft to recover or open it.")

    # ------------------------------------------------------------------ actions

    def recover(self) -> None:
        sel = self.selected_infos()
        if len(sel) != 1:
            return
        self.action, self.chosen = "recover", sel[0]
        self.accept()

    def open_preview(self) -> Optional[QDialog]:
        sel = self.selected_infos()
        if len(sel) != 1:
            return None
        self.preview = DraftPreview(sel[0], self)
        self.preview.show()
        return self.preview

    def keep(self) -> None:
        """Set the selected drafts (all of them when none is selected) aside and close."""
        targets = self.selected_infos() or list(self.infos)
        for info in targets:
            drafts.set_deferred(info)
        self.kept = targets
        self.action = "keep"
        self.accept()

    def confirm_discard(self, infos: Sequence[Any]) -> bool:
        """Ask before drafts are deleted: the folders are removed for good and cannot be recovered."""
        B = QMessageBox.StandardButton
        where = "\n".join(str(i.path) for i in infos[:5]) + ("\n..." if len(infos) > 5 else "")
        answer = QMessageBox.question(
            self, "Delete draft",
            "Delete %s? Its folder is deleted and cannot be recovered. This cannot be undone.\n\n%s"
            % ("this draft" if len(infos) == 1 else "these %d drafts" % len(infos), where),
            B.Yes | B.No, B.No)
        return answer == B.Yes

    def warn(self, text: str) -> None:
        """Tell the user a delete failed (replaced in tests)."""
        QMessageBox.warning(self, "Delete draft", text)

    def discard(self) -> None:
        """Delete the selected drafts (the whole folder, for good) after a confirmation. A draft that cannot be
        deleted (in use by an open window, outside the drafts folder, permission error) stays in the list."""
        chosen = self.selected_infos()
        if not chosen or not self.confirm_discard(chosen):
            return
        failed = []
        for info in chosen:
            try:
                drafts.discard(info, root=drafts.drafts_root(), protect=self.protect_ids)
            except (OSError, ValueError) as exc:
                failed.append("%s: %s" % (info.path, exc))
                continue
            self.discarded.append(info)
            self.infos = [i for i in self.infos if i.session_id != info.session_id]
        if failed:
            self.warn("Could not delete:\n\n%s" % "\n".join(failed[:5]))
        if not self.discarded:
            return
        self.action = "discard"
        self._fill()
        self._update_buttons()
        if not self.infos:
            self.accept()


class DraftPreview(QDialog):
    """Read-only view of one draft: its folder and the profile text."""

    def __init__(self, info: Any, parent: Any = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Draft: %s" % (info.name or "unnamed"))
        self.resize(760, 520)
        lay = QVBoxLayout(self)
        self.path_label = QLabel("Folder: %s" % info.path)
        self.path_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.path_label.setWordWrap(True)
        lay.addWidget(self.path_label)
        self.text = QPlainTextEdit()
        self.text.setReadOnly(True)
        self.text.setAccessibleName("Draft profile text")
        self.text.setToolTip("The draft run profile. Read only.")
        data = drafts.read_session(info.path)
        self.text.setPlainText(data.profile_text if data is not None else "(the draft file could not be read)")
        lay.addWidget(self.text, 1)
        row = QHBoxLayout()
        row.addStretch(1)
        close = QPushButton("Close")
        close.setAutoDefault(False)
        close.setToolTip("Closes this view.")
        close.clicked.connect(lambda _checked=False: self.accept())
        row.addWidget(close)
        lay.addLayout(row)


class HistoryDialog(_Base):
    """Snapshots of the current draft, newest first; Restore this version reports the chosen one."""

    KIND_WORDS = {"auto": "automatic", "page": "step change", "save": "saved", "close": "closed", "restore": "before a restore",
                  "recover": "recovered"}

    def __init__(self, snapshots: Sequence[Any], page_title: Optional[Callable[[str], str]] = None, parent: Any = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Draft history")
        self.setModal(True)
        self.resize(640, 420)
        self._title = page_title or (lambda key: key)
        self.snapshots: List[Any] = sorted(snapshots, key=lambda s: s.seq, reverse=True)
        self.chosen: Optional[Any] = None
        lay = QVBoxLayout(self)
        intro = QLabel("Earlier versions of this run's draft. Restoring one loads it as unsaved changes; the current state is kept in the history first.")
        intro.setWordWrap(True)
        lay.addWidget(intro)
        self.table = QTableWidget(len(self.snapshots), 3)
        self.table.setAccessibleName("Draft versions")
        self.table.setToolTip("One row per saved version, newest first.")
        self.table.setHorizontalHeaderLabels(["Time", "Step", "Kind"])
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setVisible(False)
        for r, snap in enumerate(self.snapshots):
            for c, text in enumerate((_when(snap.time), self._title(snap.page_key) if snap.page_key else "",
                                      self.KIND_WORDS.get(snap.kind, snap.kind))):
                self.table.setItem(r, c, QTableWidgetItem(text))
        self.table.resizeColumnsToContents()
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemSelectionChanged.connect(self._update)
        lay.addWidget(self.table, 1)
        row = QHBoxLayout()
        self.restore_button = self._button("Restore this version", self.restore, row)
        row.addStretch(1)
        close = QPushButton("Close")
        close.setAutoDefault(False)
        close.setToolTip("Closes the list without changing anything.")
        close.clicked.connect(lambda _checked=False: self.reject())
        row.addWidget(close)
        lay.addLayout(row)
        if self.snapshots:
            self.table.selectRow(0)
        self._update()

    def _update(self) -> None:
        self.restore_button.setEnabled(bool(self.table.selectedIndexes()))

    def restore(self) -> None:
        rows = sorted({i.row() for i in self.table.selectedIndexes()})
        if not rows:
            return
        self.chosen = self.snapshots[rows[0]]
        self.accept()
