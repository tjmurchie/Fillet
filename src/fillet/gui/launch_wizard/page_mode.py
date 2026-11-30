"""Mode page (design 6.2): what to do, the run name and a description.

The workflow is read from and written to the shared ``WizardState`` straight away, so the stepper shows the right pages
as soon as a card is chosen. Values that the new workflow does not use are listed, never deleted.
"""
from __future__ import annotations

from typing import Any, Dict, Optional

from qtpy.QtCore import Qt
from qtpy.QtWidgets import (QButtonGroup, QFrame, QHBoxLayout, QLabel, QLineEdit, QPlainTextEdit, QRadioButton,
                            QVBoxLayout, QWidget)

from fillet.wizard import pagecore

from .style import SPACE_L, SPACE_M, SPACE_S, SPACE_XS, set_property, warning_box
from .widgets.scroll_page import WizardPageBase

CARDS = (
    ("batch", "Batch of libraries from a sheet (recommended)",
     "Analyse many libraries in one run from a batch sheet, with a shared reference database and a merged report.",
     "Best for: a study with several libraries, controls and metadata."),
    ("single", "Single sample",
     "Analyse one sample from FASTQ, BAM or pre-trimmed reads without a sheet.",
     "Best for: a quick look at one library."),
    ("reclassify", "Reclassify existing alignments",
     "Skip cleaning, screening and alignment and run only the classification and authenticity steps again.",
     "Best for: trying other classification settings on finished alignments."),
    ("prepare", "Set up databases",
     "Download the NCBI taxonomy and the NT BLAST database and build the screening database. Needs a network connection.",
     "Best for: a first-time setup or a database refresh."),
    ("site", "Set up a site (plausibility table)",
     "Mark a place on a map, give the age of the samples and build a table of the organisms that could plausibly be there, "
     "from modern and fossil records. The modern records need a network connection.",
     "Best for: preparing the plausibility table for a site before a run."),
)
SUBCHOICES = (
    ("tabular", "Tabular LAST or BLAST alignment files", "Runs `fillet classify` on tab-separated alignment files."),
    ("metagenome", "An existing metagenome output folder", "Runs `fillet metagenome --from-stage classify` on its alignment (MAF) file."),
)


class ModePage(WizardPageBase):
    PAGE_KEY = "mode"
    TITLE = "Mode"
    SUBTITLE = "Choose what you want to do and give this run a name."
    STAGE = None
    WORKFLOWS = None

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._state: Any = None
        self._loading = False
        lay = self.content_layout()

        intro = QLabel("<b>What do you want to do?</b> Pick one. You can come back and change it; values that only apply "
                       "to another choice are kept but not used.")
        intro.setWordWrap(True)
        intro.setTextFormat(Qt.TextFormat.RichText)
        lay.addWidget(intro)

        self._group = QButtonGroup(self)
        self._radios: Dict[str, QRadioButton] = {}
        for key, title, text, best in CARDS:
            frame = QFrame()
            frame.setFrameShape(QFrame.Shape.StyledPanel)
            box = QVBoxLayout(frame)
            box.setContentsMargins(SPACE_M, SPACE_S, SPACE_M, SPACE_S)
            box.setSpacing(SPACE_XS)
            radio = QRadioButton(title)
            font = radio.font()
            font.setBold(True)
            radio.setFont(font)
            radio.setAccessibleName(title)
            self._radios[key] = radio
            self._group.addButton(radio)
            radio.toggled.connect(self._on_mode_toggled)
            box.addWidget(radio)
            desc = QLabel(text)
            desc.setWordWrap(True)
            desc.setContentsMargins(SPACE_L, 0, 0, 0)
            hint = QLabel(best)
            hint.setProperty("role", "dim")
            hint.setContentsMargins(SPACE_L, 0, 0, 0)
            box.addWidget(desc)
            box.addWidget(hint)
            if key == "reclassify":
                self._sub_group = QButtonGroup(self)
                self._sub_radios: Dict[str, QRadioButton] = {}
                self._sub_box = QWidget()
                sub = QVBoxLayout(self._sub_box)
                sub.setContentsMargins(SPACE_L, SPACE_XS, 0, 0)
                sub.setSpacing(SPACE_XS)
                for skey, stitle, stext in SUBCHOICES:
                    r = QRadioButton(stitle)
                    r.setToolTip(stext)
                    r.setAccessibleName(stitle)
                    self._sub_radios[skey] = r
                    self._sub_group.addButton(r)
                    r.toggled.connect(self._on_mode_toggled)
                    sub.addWidget(r)
                    note = QLabel(stext)
                    note.setProperty("role", "dim")
                    note.setContentsMargins(SPACE_L, 0, 0, 0)
                    note.setWordWrap(True)
                    sub.addWidget(note)
                self._sub_radios["tabular"].setChecked(True)
                box.addWidget(self._sub_box)
            lay.addWidget(frame)
            self.register_field("mode.%s" % key, radio)
        self._radios["batch"].setChecked(True)
        self._sub_box.setVisible(False)

        name_label = QLabel("<b>Run name</b>  (letters, digits, _ - and . only; used as the session name and the file prefix)")
        name_label.setTextFormat(Qt.TextFormat.RichText)
        self.name_edit = QLineEdit()
        self.name_edit.setPlaceholderText("for example lake_core_batch1")
        self.name_edit.setAccessibleName("Run name")
        self.name_edit.textEdited.connect(self._on_name_edited)
        self.name_error = QLabel("")
        self.name_error.setProperty("role", "error")
        self.name_error.setWordWrap(True)
        self.name_error.setVisible(False)
        lay.addWidget(name_label)
        lay.addWidget(self.name_edit)
        lay.addWidget(self.name_error)
        self.register_field("name", self.name_edit)

        desc_label = QLabel("<b>Description</b>  (optional; kept in the profile and the README)")
        desc_label.setTextFormat(Qt.TextFormat.RichText)
        self.description_edit = QPlainTextEdit()
        self.description_edit.setFixedHeight(64)
        self.description_edit.setAccessibleName("Description")
        self.description_edit.textChanged.connect(self._on_description_changed)
        lay.addWidget(desc_label)
        lay.addWidget(self.description_edit)
        self.register_field("description", self.description_edit)

        self.note_box = warning_box("")
        self.note_box.setVisible(False)
        lay.addWidget(self.note_box)
        self.add_stretch()

    # ------------------------------------------------------------------ helpers

    def selected_mode(self) -> str:
        for key, radio in self._radios.items():
            if radio.isChecked():
                return key
        return "batch"

    def selected_kind(self) -> str:
        for key, radio in self._sub_radios.items():
            if radio.isChecked():
                return key
        return "tabular"

    def _update_name_error(self) -> None:
        problem = pagecore.slug_problem(self.name_edit.text()) if self.name_edit.text().strip() else None
        self.name_error.setText(problem or "")
        self.name_error.setVisible(bool(problem))

    def _update_note(self) -> None:
        text = pagecore.irrelevant_summary(self._state) if self._state is not None else ""
        self.note_box.label.setText(text)
        self.note_box.setVisible(bool(text))

    # ------------------------------------------------------------------ user edits

    def _on_mode_toggled(self, checked: bool) -> None:
        if not checked or self._loading:
            return
        mode = self.selected_mode()
        self._sub_box.setVisible(mode == "reclassify")
        if self._state is not None:
            pagecore.apply_mode(self._state, mode, self.selected_kind())
            self._update_note()
        self.emit_changed("workflow")

    def _on_name_edited(self, text: str) -> None:
        self._update_name_error()
        if self._state is not None:
            self._state.name = text.strip()
        self.emit_changed("name")

    def _on_description_changed(self) -> None:
        if self._loading:
            return
        if self._state is not None:
            self._state.description = self.description_edit.toPlainText()
        self.emit_changed("description")

    # ------------------------------------------------------------------ the page contract

    def set_state(self, state: Any) -> None:
        self._state = state
        mode, kind = pagecore.mode_of(state)
        self._loading = True
        try:
            self._radios[mode].setChecked(True)
            if kind:
                self._sub_radios[kind].setChecked(True)
            self._sub_box.setVisible(mode == "reclassify")
            if self.name_edit.text() != (state.name or ""):
                self.name_edit.setText(state.name or "")
            if self.description_edit.toPlainText() != (state.description or ""):
                self.description_edit.setPlainText(state.description or "")
        finally:
            self._loading = False
        self._update_name_error()
        self._update_note()

    def get_state(self, state: Any) -> None:
        self._state = state
        state.name = self.name_edit.text().strip()
        state.description = self.description_edit.toPlainText()
        wanted = (self.selected_mode(), self.selected_kind() if self.selected_mode() == "reclassify" else "")
        if pagecore.mode_of(state) != wanted:
            pagecore.apply_mode(state, wanted[0], wanted[1] or "tabular")
        self._update_note()
