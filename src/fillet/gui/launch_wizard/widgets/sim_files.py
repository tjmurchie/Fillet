"""Qt helpers for the simulation files: the *Create template...* flow, the *Format help* dialog and a status line that checks a picked file.

The text and the checks live in :mod:`fillet.wizard.simtemplates` (no Qt there).
"""
from __future__ import annotations

import os
from typing import Any, Callable, Optional

from qtpy.QtCore import Qt
from qtpy.QtWidgets import (QDialog, QDialogButtonBox, QFileDialog, QHBoxLayout, QLabel, QMessageBox, QPushButton, QTextBrowser,
                            QVBoxLayout, QWidget)

from fillet.wizard import simtable as st
from fillet.wizard import simtemplates as tpl

#: replaced by tests (a real save dialog cannot be driven offscreen)
save_dialog: Callable[..., Any] = QFileDialog.getSaveFileName


def template_button(parent: QWidget, kind: str, on_created: Optional[Callable[[str], None]] = None,
                    start_dir: Callable[[], str] = lambda: "") -> QPushButton:
    """A *Create template...* button: asks where to save, writes the template, then calls ``on_created(path)``."""
    b = QPushButton("Create template...")
    b.setAutoDefault(False)
    b.setAccessibleName("Create %s template" % tpl.TITLES[kind].lower())
    b.setToolTip("Write a ready-to-edit %s file with example rows to delete, then fill it in. "
                 "The format is exactly what the run reads." % tpl.TITLES[kind].lower())
    b.clicked.connect(lambda _checked=False: create_template(parent, kind, on_created, start_dir()))
    return b


def create_template(parent: QWidget, kind: str, on_created: Optional[Callable[[str], None]] = None, start_dir: str = "") -> str:
    """Ask for a file name, write the template (the manifest also gets a README beside it) and report. Returns the path ('' when cancelled)."""
    folder = os.path.expanduser(start_dir) if start_dir and os.path.isdir(os.path.expanduser(start_dir)) else os.path.expanduser("~")
    path, _filter = save_dialog(parent, "Create %s template" % tpl.TITLES[kind].lower(), os.path.join(folder, tpl.DEFAULT_NAMES[kind]),
                                tpl.FILE_FILTERS[kind])
    if not path:
        return ""
    try:
        written = tpl.write_template(kind, str(path))
    except (st.SimTableError, OSError) as exc:
        QMessageBox.warning(parent, "Template not written", "The template could not be written: %s" % exc)
        return ""
    from . import saved_notice
    saved_notice.show_saved(parent, [written["file"]] + ([written["readme"]] if written.get("readme") else []), "Template saved")
    if on_created is not None:
        on_created(written["file"])
    return written["file"]


def format_help_button(parent: QWidget) -> QPushButton:
    b = QPushButton("Format help")
    b.setAutoDefault(False)
    b.setAccessibleName("Simulation file format help")
    b.setToolTip("Which columns the ground-truth manifest and the simulation metadata file need, and what each means")
    b.clicked.connect(lambda _checked=False: show_format_help(parent))
    return b


def show_format_help(parent: QWidget) -> QDialog:
    """A small window with the format of both files (and the wizard's help panel on the Simulation topic when there is one)."""
    dlg = QDialog(parent.window() if parent is not None else None)
    dlg.setWindowTitle("Simulation file formats")
    dlg.setObjectName("simFormatHelp")
    dlg.resize(760, 560)
    lay = QVBoxLayout(dlg)
    view = QTextBrowser()
    view.setOpenExternalLinks(False)
    view.setHtml(tpl.format_help_html())
    view.setAccessibleName("Simulation file formats")
    lay.addWidget(view, 1)
    buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
    buttons.rejected.connect(dlg.close)
    buttons.button(QDialogButtonBox.StandardButton.Close).clicked.connect(dlg.close)
    lay.addWidget(buttons)
    dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
    dlg.show()
    return dlg


class FileStatus(QLabel):
    """One line under a path picker: what the engine's reader says about the file (green, or amber with what is missing)."""

    def __init__(self, kind: str, parent: Optional[QWidget] = None) -> None:
        super().__init__("", parent)
        self.kind = kind
        self.setWordWrap(True)
        self.setTextFormat(Qt.TextFormat.PlainText)
        self.setAccessibleName("%s file check" % tpl.TITLES[kind])
        self.setVisible(False)
        self.last = tpl.FileCheck(True, "")

    def refresh(self, path: str) -> tpl.FileCheck:
        self.last = tpl.check_file(self.kind, path)
        self.setText(self.last.message)
        self.setProperty("role", "dim" if self.last.ok else "warn")
        self.style().unpolish(self)
        self.style().polish(self)
        self.setVisible(bool(self.last.message))
        return self.last
