"""The template bar: write an empty template file for a table, then load the filled file back.

One widget serves every page that takes a table file (the sample metadata, the fossil table and the plausibility override
files). It shows a button that writes the template, the path of the written file (selectable, with Copy path and Open
folder), a button that loads a filled file after checking it, and a hint that the table can also be filled in live on the
page. The writing and checking are in :mod:`fillet.wizard.templates` (no Qt).

Where the file goes: a Save as dialog asks for the file name and place. It starts in the folder of the run's profile when
there is one, else in the folder the user chose last time, else in Documents, with the template's default file name. The full
path of the file (and of the column guide) is listed afterwards.
"""
from __future__ import annotations

import os
from typing import Any, Callable, Optional

from qtpy.QtCore import QSettings, QUrl, Qt, Signal
from qtpy.QtGui import QDesktopServices
from qtpy.QtWidgets import (QApplication, QCheckBox, QComboBox, QFileDialog, QFrame, QHBoxLayout, QLabel, QLineEdit, QMessageBox,
                            QPushButton, QVBoxLayout, QWidget)

from fillet.wizard import templates as tpl

from ..style import GLYPH_ERROR, GLYPH_OK, GLYPH_WARNING, SPACE_S, repolish
from . import saved_notice
from .flow_layout import FlowLayout

#: the Save as dialog; replaced by tests (a real file dialog cannot be driven offscreen)
save_dialog: Callable[..., Any] = QFileDialog.getSaveFileName

WRITE_TEXT = "Write a template file..."
LOAD_TEXT = "Load a filled template..."
OPEN_TEXT = "Open folder"
COPY_TEXT = "Copy path"
EXAMPLE_TEXT = "Include an example row"
GUIDE_TEXT = "Also write a column guide"
FILE_FILTER = "Tables (*.tsv *.csv *.txt *.tab *.xlsx *.xls);;All files (*)"
SETTINGS_KEY = "launchWizard/templateFolder"


class TemplateBar(QFrame):
    """A small row of controls for one template (see the module text)."""

    written = Signal(str)        # the path of a template file that was written
    loaded = Signal(str)         # the path of a filled file that passed the check and was handed to the page

    def __init__(self, template_id: str, parent: Optional[QWidget] = None, *, profile_provider: Optional[Callable[[], str]] = None,
                 load_handler: Optional[Callable[[str], Any]] = None) -> None:
        super().__init__(parent)
        self.template = tpl.get(template_id)
        self.setObjectName("templateBar")
        self.setProperty("template_id", template_id)
        self._profile_provider = profile_provider
        self._load_handler = load_handler
        self.written_path = ""
        self.readme_path = ""
        self.last_check: Optional[tpl.CheckResult] = None
        self.message = ""

        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(SPACE_S)

        row = FlowLayout(v_spacing=SPACE_S)                    # wraps instead of being cut off on a narrow page
        row.setSpacing(SPACE_S)
        self.write_button = self._button(WRITE_TEXT, self.write_clicked, row)
        self.load_button = self._button(LOAD_TEXT, self.load_clicked, row)
        row.addStretch(1)
        outer.addLayout(row)

        row = FlowLayout(v_spacing=SPACE_S)                    # the options of the template on a line of their own: the bar stays narrow
        row.setSpacing(SPACE_S)
        self.variant_combo = QComboBox()
        self.variant_combo.setAccessibleName("Template columns")
        for variant in self.template.variants:
            self.variant_combo.addItem(variant or self.template.title, variant)
        self.variant_combo.setVisible(len(self.template.variants) > 1)
        row.addWidget(self.variant_combo)
        self.example_check = QCheckBox(EXAMPLE_TEXT)
        self.example_check.setChecked(True)
        row.addWidget(self.example_check)
        self.guide_check = QCheckBox(GUIDE_TEXT)
        self.guide_check.setChecked(False)
        row.addWidget(self.guide_check)
        row.addStretch(1)
        outer.addLayout(row)

        self.path_row = QWidget()
        prow = QHBoxLayout(self.path_row)
        prow.setContentsMargins(0, 0, 0, 0)
        prow.setSpacing(SPACE_S)
        prow.addWidget(QLabel("Template file"))
        self.path_edit = QLineEdit()
        self.path_edit.setReadOnly(True)
        self.path_edit.setAccessibleName("Template file path")
        prow.addWidget(self.path_edit, 1)
        self.copy_button = self._button(COPY_TEXT, self.copy_path, prow)
        self.open_button = self._button(OPEN_TEXT, self.open_folder, prow)
        self.path_row.setVisible(False)
        outer.addWidget(self.path_row)

        self.info = QLabel("")
        self.info.setWordWrap(True)
        self.info.setTextFormat(Qt.TextFormat.PlainText)
        self.info.setAccessibleName("Template information")
        outer.addWidget(self.info)
        self.status = QLabel("")
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.TextFormat.PlainText)
        self.status.setAccessibleName("Template check")
        self.status.setVisible(False)
        outer.addWidget(self.status)
        self.hint = QLabel(self.template.live_hint)
        self.hint.setWordWrap(True)
        self.hint.setTextFormat(Qt.TextFormat.PlainText)
        self.hint.setProperty("role", "dim")
        self.hint.setAccessibleName("Fill in live")
        outer.addWidget(self.hint)
        self.info.setVisible(False)

    def _button(self, text: str, slot: Callable[[], Any], layout: Any) -> QPushButton:
        b = QPushButton(text)
        b.setAutoDefault(False)
        b.clicked.connect(lambda _checked=False: slot())
        layout.addWidget(b)
        return b

    # ------------------------------------------------------------------ the options

    def variant(self) -> str:
        return str(self.variant_combo.currentData() or "")

    def set_variant(self, variant: str) -> None:
        index = self.variant_combo.findData(variant)
        if index >= 0:
            self.variant_combo.setCurrentIndex(index)

    # ------------------------------------------------------------------ folders

    def profile_path(self) -> str:
        try:
            return str(self._profile_provider() or "") if self._profile_provider is not None else ""
        except Exception:                                                  # noqa: BLE001 - a missing profile only changes the folder
            return ""

    def remembered_folder(self) -> str:
        value = QSettings("TackleBox", "Fillet").value(SETTINGS_KEY, "")
        return str(value) if value else ""

    def remember_folder(self, folder: str) -> None:
        QSettings("TackleBox", "Fillet").setValue(SETTINGS_KEY, folder)

    def choose_path(self, default: str) -> str:
        """The Save as dialog for the template file, starting at *default* ('' when cancelled; a method so tests can replace it)."""
        path, _filter = save_dialog(self, "Save the template as", default, "Tables (*.tsv *.csv *.txt);;All files (*)",
                                    options=QFileDialog.Option.DontConfirmOverwrite)      # a taken name is never replaced: it gets a _1 suffix
        return str(path or "")

    def default_folder(self) -> str:
        """Where the Save as dialog starts: the profile's folder, else the remembered one, else Documents or home."""
        profile = self.profile_path()
        if profile:
            return tpl.default_folder(profile)
        remembered = self.remembered_folder()
        if remembered and os.path.isdir(remembered):
            return remembered
        return tpl.default_folder(None)

    # ------------------------------------------------------------------ writing

    def write_clicked(self) -> str:
        """Ask for the file name and place (Save as, starting with the template's default name), write it and say where it went."""
        default = os.path.join(self.default_folder(), self.template.file_name)
        path = self.choose_path(default)
        if not path:
            return ""
        folder = os.path.dirname(os.path.abspath(os.path.expanduser(path)))
        final = self.write_to(path)
        if final:
            self.remember_folder(folder)
            saved_notice.show_saved(self, [final] + ([self.readme_path] if self.readme_path else []), "Template saved")
        return final

    def write_in(self, folder: str) -> str:
        """Write the template into *folder* under its default name and show where it went. '' when it could not be written."""
        try:
            path = tpl.write_in_folder(self.template.id, folder, self.variant(), self.example_check.isChecked(),
                                       self.guide_check.isChecked())
        except tpl.TemplateError as exc:
            self._error("The template could not be written: %s" % exc)
            QMessageBox.warning(self, "Cannot write the template", str(exc))
            return ""
        self.show_written(path)
        return path

    def write_to(self, path: str) -> str:
        """Write the template to a chosen *path* (a taken name gets a suffix) and show where it went."""
        try:
            final = tpl.write(self.template.id, path, self.variant(), self.example_check.isChecked(), self.guide_check.isChecked())
        except tpl.TemplateError as exc:
            self._error("The template could not be written: %s" % exc)
            QMessageBox.warning(self, "Cannot write the template", str(exc))
            return ""
        self.show_written(final)
        return final

    def show_written(self, path: str) -> None:
        self.written_path = path
        guide = tpl.readme_path_for(path)
        self.readme_path = guide if os.path.isfile(guide) else ""
        self.path_edit.setText(path)
        self.path_edit.setCursorPosition(0)
        self.path_row.setVisible(True)
        text = "Template written to %s. %s" % (path, tpl.FILL_IN_TEXT)
        if self.readme_path:
            text += " The columns are explained in %s." % self.readme_path
        self.message = text
        self.info.setText("%s %s" % (GLYPH_OK, text))
        self.info.setVisible(True)
        self.written.emit(path)

    def copy_path(self) -> bool:
        if not self.written_path:
            return False
        QApplication.clipboard().setText(self.written_path)
        return True

    def open_folder(self) -> bool:
        if not self.written_path:
            return False
        return bool(QDesktopServices.openUrl(QUrl.fromLocalFile(os.path.dirname(self.written_path))))

    # ------------------------------------------------------------------ loading

    def choose_file(self) -> str:
        """Ask for the filled file (a method so tests can replace it)."""
        start = os.path.dirname(self.written_path) if self.written_path else tpl.default_folder(self.profile_path() or None, self.remembered_folder())
        path, _f = QFileDialog.getOpenFileName(self, "Load a filled template", start, FILE_FILTER)
        return path or ""

    def load_clicked(self) -> Optional[tpl.CheckResult]:
        path = self.choose_file()
        return self.load_file(path) if path else None

    def load_file(self, path: str) -> tpl.CheckResult:
        """Check *path*; when it can be used, hand it to the page and say so, otherwise show what is wrong and load nothing."""
        res = tpl.check_filled(self.template.id, path, self.variant())
        self.last_check = res
        if not res.ok:
            self._error("%s %s" % (GLYPH_ERROR, "This file cannot be used yet: %s" % res.text()), is_error=True)
            return res
        if self._load_handler is not None:
            self._load_handler(res.path)
        warned = bool(res.warnings)
        self.status.setText("%s %s loaded. %s" % (GLYPH_WARNING if warned else GLYPH_OK, res.path, res.text()))
        self.status.setProperty("role", "warn" if warned else "")
        repolish(self.status)
        self.status.setVisible(True)
        self.loaded.emit(res.path)
        return res

    def _error(self, text: str, is_error: bool = True) -> None:
        self.status.setText(text if text.startswith(GLYPH_ERROR) else "%s %s" % (GLYPH_ERROR, text))
        self.status.setProperty("role", "error" if is_error else "")
        repolish(self.status)
        self.status.setVisible(True)
