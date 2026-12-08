"""One shared way to tell the user what a Save wrote: the full path of every file, an Open folder button and a Copy path button.

``show_saved(parent, paths, title)`` is the modal confirmation used by the multi-file run Save and by the template and
manifest saves. Single-file saves use ``mark_saved(label, text, path)`` instead: the page's own status line says what was
written and its tooltip holds the full path.

Tests: ``show_saved`` records every call in ``CALLS`` and does not open a dialog when the platform is ``offscreen`` (nothing
can click it there), unless ``FORCE_MODAL`` is true; replace ``_run_box`` to drive the dialog itself.
"""
from __future__ import annotations

import logging
import os
from typing import Any, List, Optional, Sequence

from qtpy.QtCore import Qt, QUrl
from qtpy.QtGui import QDesktopServices
from qtpy.QtWidgets import QApplication, QDialog, QHBoxLayout, QLabel, QPushButton, QVBoxLayout

log = logging.getLogger("fillet.gui.launch_wizard")

#: every call as (title, [paths]); read by tests
CALLS: List[Any] = []
#: set true by tests that drive the real dialog
FORCE_MODAL = False

OPEN_TEXT = "Open folder"
COPY_TEXT = "Copy path"


def common_folder(paths: Sequence[str]) -> str:
    folders = {os.path.dirname(os.path.abspath(str(p))) for p in paths}
    if not folders:
        return ""
    return folders.pop() if len(folders) == 1 else os.path.commonpath(list(folders))


def open_folder(folder: str) -> bool:
    """Open *folder* in the file manager. Never raises."""
    try:
        if not folder or not os.path.isdir(folder):
            return False
        return bool(QDesktopServices.openUrl(QUrl.fromLocalFile(folder)))
    except Exception:       # noqa: BLE001 - a missing file manager must never break saving
        log.exception("could not open the folder %s", folder)
        return False


def copy_paths(paths: Sequence[str]) -> str:
    text = "\n".join(os.path.abspath(str(p)) for p in paths)
    try:
        QApplication.clipboard().setText(text)
    except Exception:       # noqa: BLE001
        log.exception("could not copy the paths")
    return text


def _run_box(box: Any) -> None:
    app = QApplication.instance()
    if app is not None and app.platformName() == "offscreen" and not FORCE_MODAL:
        return
    box.exec()


def show_saved(parent: Any, paths: Sequence[str], title: str = "Saved") -> Optional[QDialog]:
    """Tell the user which files were written (modal dialog). Returns it (None when there was nothing to report)."""
    paths = [os.path.abspath(str(p)) for p in paths if p]
    CALLS.append((title, list(paths)))
    if not paths:
        return None
    box = QDialog(parent)
    box.setObjectName("savedNotice")
    box.setWindowTitle(title)
    box.setMinimumWidth(560)
    lay = QVBoxLayout(box)
    head = QLabel("Saved %d file%s in:\n%s" % (len(paths), "" if len(paths) == 1 else "s", common_folder(paths)))
    head.setTextFormat(Qt.TextFormat.PlainText)
    head.setWordWrap(True)
    head.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
    lay.addWidget(head)
    body = QLabel("\n".join(paths))
    body.setTextFormat(Qt.TextFormat.PlainText)
    body.setWordWrap(True)
    body.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
    body.setAccessibleName("Files written")
    lay.addWidget(body)
    row = QHBoxLayout()
    open_b = QPushButton(OPEN_TEXT)
    copy_b = QPushButton(COPY_TEXT)
    ok_b = QPushButton("OK")
    for b in (open_b, copy_b, ok_b):
        b.setAutoDefault(False)
    ok_b.setDefault(True)
    open_b.clicked.connect(lambda _c=False: open_folder(common_folder(paths)))
    copy_b.clicked.connect(lambda _c=False: copy_paths(paths))
    ok_b.clicked.connect(box.accept)
    row.addWidget(open_b)
    row.addWidget(copy_b)
    row.addStretch(1)
    row.addWidget(ok_b)
    lay.addLayout(row)
    box.open_button, box.copy_button, box.ok_button = open_b, copy_b, ok_b      # type: ignore[attr-defined]
    _run_box(box)
    return box


def mark_saved(label: Any, text: str, path: str) -> None:
    """Show *text* on a status label and put the full *path* in its tooltip. Never raises."""
    try:
        label.setText(text)
        label.setToolTip(os.path.abspath(path))
    except Exception:       # noqa: BLE001
        log.exception("could not show the saved path")
