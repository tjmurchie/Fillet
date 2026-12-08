"""Simulation page: record what was simulated, so Fillet can grade its calls against the truth.

The page is shown only when the Samples page says the data are a simulation. It RECORDS a simulation that already exists (made
with gargammel, ART or similar); it does not make reads. The user lists the simulated organisms in a table (see
:mod:`fillet.wizard.simtable` for the columns, the checks and the files); the page writes

* the ground-truth manifest (``accession,spp,taxid``), which becomes the run's ``--simulation-ground-truth-manifest``, and
* a design table with the full record, next to it,

and keeps the table in the profile (the ``[simulation]`` table, see :class:`~fillet.wizard.state.WizardState`), so a saved
profile or a draft brings it back. The table is edited like the Fossil page's: the same spreadsheet model, the same offline
NCBI taxon lookup. Reading files, writing files and loading the taxonomy run off the GUI thread where they can be slow.
"""
from __future__ import annotations

import json
import os
import threading
from typing import Any, Dict, List, Optional, Sequence, Tuple

from qtpy.QtCore import QEvent, QModelIndex, QStringListModel, Qt, QTimer
from qtpy.QtWidgets import (QApplication, QButtonGroup, QComboBox, QCompleter, QFileDialog, QGridLayout, QGroupBox, QHBoxLayout,
                            QLabel, QLineEdit, QMenu, QMessageBox, QPlainTextEdit, QProgressBar, QPushButton, QRadioButton,
                            QSizePolicy, QToolButton, QVBoxLayout, QWidget)

from fillet.wizard import fossiltable as ft
from fillet.wizard import simgrade as sg
from fillet.wizard import simmeta as sm
from fillet.wizard import simtable as st
from fillet.wizard import simtemplates as tpl
from fillet.wizard.emit import Sheet, SheetError
from fillet.wizard.tooltips import tooltip_from_parts

from .style import GLYPH_ERROR, GLYPH_OK, GLYPH_WARNING, SPACE_M, SPACE_S, auto_fit_columns, repolish
from .widgets.help_header import ROLE_CUE, ROLE_HELP
from .widgets import saved_notice, sim_files
from .widgets.path_field import PathField
from .widgets.row_page import RowPageBase
from .widgets.sample_table import R_TOOLTIP, ROLE_CHOICES, ROLE_COLUMN_KIND, SheetModel, make_table_view
from .workers import TaskRunner

#: the Save as dialog for the manifest; replaced by tests (a real file dialog cannot be driven offscreen)
save_dialog: Any = QFileDialog.getSaveFileName
FILE_FILTER = "Simulation tables and manifests (*.tsv *.csv *.tab *.txt *.xlsx);;All files (*)"
AUTOSAVE_DELAY_MS = 700
SEARCH_DELAY_MS = 120
READS_FILTER = "Reads (*.fastq *.fq *.fastq.gz *.fq.gz *.fasta *.fa *.fna *.fasta.gz *.fa.gz *.gz);;All files (*)"
MANIFEST_OPTION = "simulation-ground-truth-manifest"
METADATA_OPTION = sm.METADATA_OPTION
RUN_WORKFLOWS = ("batch", "metagenome", "classify")

INTRO = ("Record what was simulated here: the organisms that went into the simulation, the reference sequence each one was "
         "simulated from, and how much of it. Fillet writes a ground-truth manifest from this table, so its calls can be graded "
         "against the truth, and a design table that keeps the full record next to it. This page records a simulation you "
         "already made (with gargammel, ART or a similar tool); it does not make reads.")
ACCESSION_NOTE = ("Why the table asks for accessions. The reads of a simulation carry the accession of the reference sequence they "
                  "were cut from in their header, for example NC_059785.1:-:10590:10641:51e-2/1. To grade a call, Fillet looks "
                  "that accession up to find the true taxon. The manifest written from this table is that lookup: one row per "
                  "accession, naming its taxon. So list every accession a taxon was simulated from (a mitochondrial genome, a "
                  "chromosome and so on; separate several with a semicolon). A taxon with no accession stays in the design table "
                  "but cannot be graded from the manifest.")

COLUMN_HELP = {
    "library_id": "The library this row belongs to. Leave empty or * for every library of the run.",
    "scientific_name": "The true taxon, by scientific name. It is written to the manifest as spp.",
    "taxid": "The NCBI taxid of the true taxon. It is written to the manifest as taxid and is what grading compares with.",
    "group": "What kind of source it is: tissue, plant, bacterium, environmental, control ... Choose one or type your own.",
    "accessions": "The reference accession(s) the reads of this taxon were simulated from. Several: separate them with a semicolon. "
                  "The read headers carry these accessions; each becomes one row of the manifest.",
    "read_pairs": "How many read pairs were simulated for this taxon (optional, kept in the design table).",
    "pct_of_library": "The share of the library this taxon makes up, in percent (optional). The total is shown below the table.",
    "damage": "on when the reads of this taxon were given ancient-DNA damage, off when not (optional).",
    "notes": "Free notes.",
}
CHOICE_COLUMNS: Dict[str, Tuple[str, ...]] = {"group": st.GROUPS, "damage": st.DAMAGE_CHOICES}


def _opt(state: Any, option_id: str) -> str:
    value = state.options.get(option_id)
    return "" if value in (None, False) else str(value)


class SimModel(SheetModel):
    """The truth table as a spreadsheet: the batch-sheet model with this table's choices, hints and checks."""

    taxon_index: Optional[ft.TaxonIndex] = None             # not named index: the model has an index() method
    libraries: Sequence[str] = ()

    def _column_key(self, sheet_col: int) -> str:
        return st.norm(self._sheet.columns[sheet_col])

    def column_kind(self, col: int) -> str:
        return "choice" if self._column_key(self._visible[col]) in CHOICE_COLUMNS else "text"

    def data(self, index: QModelIndex, role: Any = None) -> Any:  # noqa: N802
        if role is not None and index.isValid():
            r = int(getattr(role, "value", role))
            key = self._column_key(self._visible[index.column()])
            if r == ROLE_COLUMN_KIND:
                return "choice" if key in CHOICE_COLUMNS else "text"
            if r == ROLE_CHOICES:
                return list(CHOICE_COLUMNS.get(key, ()))
        return super().data(index, role) if role is not None else super().data(index)

    def headerData(self, section: int, orientation: Any, role: Any = None) -> Any:  # noqa: N802
        if role is not None and orientation == Qt.Orientation.Horizontal and 0 <= section < len(self._visible):
            r = int(getattr(role, "value", role))
            name = self._sheet.columns[self._visible[section]]
            key = st.norm(name)
            if r == R_TOOLTIP:
                return COLUMN_HELP.get(key, "%s (kept as it is)" % name)
            if r == ROLE_HELP:
                return COLUMN_HELP.get(key, "")
            if r == ROLE_CUE:
                return "essential" if key in ("scientific_name", "accessions") else ""
        return super().headerData(section, orientation, role) if role is not None else super().headerData(section, orientation)

    def header_problems(self) -> List[str]:
        return []

    def _recheck(self, emit: bool = True) -> None:
        self._local = {}
        for p in st.validate(self._sheet, index=self.taxon_index, libraries=self.libraries):
            if p.row is None or not p.column:
                continue
            col = st.column_of(self._sheet.columns, st.norm(p.column))
            if col is None:
                continue
            sev, texts = self._local.get((p.row, col), ("warning", []))
            self._local[(p.row, col)] = ("error" if "error" in (sev, p.severity) else "warning", texts + [p.text])
        if emit and self.rowCount() and self.columnCount():
            self.dataChanged.emit(self.index(0, 0), self.index(self.rowCount() - 1, self.columnCount() - 1))

    def revalidate(self) -> None:
        self._recheck()

    def add_rows(self, rows: Sequence[Sequence[str]]) -> List[int]:
        """Append *rows* (cells in the table's column order) as one undoable edit; returns the new row numbers."""
        added: List[int] = []

        def run(sheet: Sheet) -> bool:
            width = len(sheet.columns)
            for row in rows:
                sheet.rows.append(list(row)[:width] + [""] * (width - len(row)))
                added.append(len(sheet.rows) - 1)
            sheet.edited = True
            return bool(added)

        self._mutate(run)
        return added

    def drop_empty_rows(self) -> int:
        def run(sheet: Sheet) -> int:
            keep = [r for r in sheet.rows if not st.row_is_blank(r)]
            n = len(sheet.rows) - len(keep)
            sheet.rows[:] = keep
            if n:
                sheet.edited = True
            return n
        return int(self._mutate(run))

    def fill_from_taxonomy(self, index: ft.TaxonIndex) -> Tuple[int, int]:
        """Fill a missing taxid from a unique name match, and a missing name from the taxid; one undoable edit.
        Returns (cells filled, rows still unresolved)."""
        counts = [0, 0]

        def run(sheet: Sheet) -> int:
            c_name, c_id = st.column_of(sheet.columns, "scientific_name"), st.column_of(sheet.columns, "taxid")
            if c_name is None or c_id is None:
                return 0
            for values in sheet.rows:
                if st.row_is_blank(values):
                    continue
                values.extend([""] * (len(sheet.columns) - len(values)))
                name, taxid = values[c_name].strip(), values[c_id].strip()
                if name and not taxid:
                    hit = index.resolve(name)
                    if hit is None:
                        counts[1] += 1
                        continue
                    values[c_id] = hit.taxid
                    counts[0] += 1
                    if name.lower() == hit.matched.lower() and hit.matched.lower() != hit.name.lower():
                        values[c_name] = hit.name                       # a common name or synonym becomes the scientific name
                        counts[0] += 1
                elif taxid and not name and taxid.isdigit():
                    info = index.info(taxid)
                    if info is None:
                        counts[1] += 1
                    else:
                        values[c_name] = info[0]
                        counts[0] += 1
            if counts[0]:
                sheet.edited = True
            return counts[0]

        self._mutate(run)
        return counts[0], counts[1]


_ENGINE_TAXONOMY: Dict[Any, Any] = {}                   # files.key() -> the engine Taxonomy the checker loaded (at most one)
_ENGINE_TAXONOMY_LOCK = threading.Lock()
GRADING_ROWS = ("simulation-nt-index", "simulation-min-resolution-fraction", "simulation-strict")
GRADING_NOW_TEXT = "Grade at the end of the run"
GRADING_BLIND_TEXT = "Grade later (the run is not given the truth)"
GRADING_NOW_NOTE = ("The run grades its own calls at the end, from the manifest and the NT accession index, and writes the grading "
                    "tables next to its other outputs.")
GRADING_BLIND_NOTE = (sg.BLIND_PROTECTS + " " + sg.BLIND_DOES_NOT_PROTECT + " The wizard writes the exact command that grades the run "
                      "afterwards (a short file next to the manifest; it is also shown on the Review page). Nothing is graded until you "
                      "run that command; with --sample it writes the grades into the library's .fillet file. " + sg.GRADE_LATER_CAVEAT)
STRICT_NOTE = ("Strict. Before the run starts, the truth manifest is checked and one accession that cannot be resolved stops the run at "
               "once. When the run scores its reads, finished work is never thrown away: every output and .fillet file is written, "
               "the unresolved truth is listed in simulation_unresolved_truth.tsv, and the run exits with an error after the last "
               "sample. Strict also fails a run whose resolved fraction is below the minimum resolution fraction (for example a library "
               "that is not a simulation, in a simulation batch).")
STRICT_BLIND_NOTE = ("Strict. A blind run does not receive --simulation-strict (it has no grading option at all): Strict only adds --strict "
                     "to the grade-later command, which then fails when an accession cannot be resolved or the resolved fraction is "
                     "below the minimum.")
CHECK_NOTE = ("Check the simulation looks every accession of the table up (in the NT accession index when it exists, and in the "
              "table's own taxids and names) and can read the first %d read names of a reads file to confirm that their headers "
              "carry accessions that are in the table. It runs in the background; nothing is changed." % sg.PREVIEW_READS)


META_INTRO = ("Say how the reads were made: the simulator, the read length, the fragment lengths, the damage model and the like. Fillet "
              "writes them to a small file that the run records next to its results and shows in the report. It is a description "
              "only; it never changes a score. Leave a field empty when you do not know it. The file covers the whole run; damage "
              "that differs from library to library stays in the design table of block 1.")
META_PASTE_NOTE = ("Paste the command that made the reads (gargammel or art_illumina) and Fillet fills the fields it can read from it. "
                   "Only flags it is sure about are used; everything else is listed as not used, so nothing is guessed.")
META_EMPTY_NOTE = "Nothing is filled in: no metadata file is written, and the run records no simulation settings."


class _CheckProgress:
    """What the checker thread reports; the GUI thread reads it on a timer."""

    def __init__(self) -> None:
        self.message = ""
        self.done = 0
        self.total = 0

    def __call__(self, message: str, done: int, total: int) -> None:
        self.message, self.done, self.total = message, done, total


class SimulationPage(RowPageBase):
    PAGE_KEY = "simulation"
    TITLE = "Simulation"
    SUBTITLE = "Record what was simulated, so Fillet can grade its calls against the truth."
    STAGE = 0
    WORKFLOWS = RUN_WORKFLOWS

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._state: Any = None
        self._loading = False
        self._tasks = TaskRunner(self)
        self._owned = False                    # True: the files were written here, so later edits rewrite them
        self._last_sig = ""                    # what state.simulation held when the table was last synced with it
        self.index: Optional[ft.TaxonIndex] = None
        self._index_files: Optional[ft.TaxonomyFiles] = None
        self._index_state = "none"             # none | waiting | loading | ready | failed
        self._index_pending: Any = None
        self._index_demand = False
        self._lookup_after_load = False
        self.taxonomy_error = ""
        self._by_label: Dict[str, ft.TaxonHit] = {}
        self._hit: Optional[ft.TaxonHit] = None
        self.message = ""
        self.note = ""                         # the result of the last button (load, paste, look up, write ...)
        self.write_message = ""
        self.written: Dict[str, Any] = {}
        self._manifest_override = ""        # the manifest path typed in Save as (the design table goes next to it)
        self.command_file = ""                 # the grade-later file of a blind run (written with the other files)
        self._rows_built = False
        self.check_result: Optional[sg.TruthCheck] = None
        self.previews: List[sg.ReadPreview] = []
        self.check_text = ""
        self._check_progress: Optional[_CheckProgress] = None
        self._reads_fields: Dict[str, PathField] = {}
        self._reads_paths: Dict[str, str] = {}
        self.nt_status = sg.NtIndexStatus()
        self.meta_fields: Dict[str, QWidget] = {}
        self._meta_files: Dict[str, str] = {"metadata": "", "record": ""}     # what this page wrote for the form
        self._meta_owned = False               # True: the metadata file was written here, so later edits rewrite it
        self.meta_message = ""
        self.last_parse: Optional[sm.ParseResult] = None
        self.parse_text = ""

        self._model = SimModel(parent=self)
        self._model.set_sheet(st.new_table())
        self._model.sheet().edited = False
        self._model.edited.connect(self._on_model_edited)
        self._autosave_timer = QTimer(self)
        self._autosave_timer.setSingleShot(True)
        self._autosave_timer.setInterval(AUTOSAVE_DELAY_MS)
        self._autosave_timer.timeout.connect(self.flush)
        self._search_timer = QTimer(self)
        self._search_timer.setSingleShot(True)
        self._search_timer.setInterval(SEARCH_DELAY_MS)
        self._search_timer.timeout.connect(self._run_search)

        lay = self.content_layout()
        for text, role in ((INTRO, ""), (ACCESSION_NOTE, "dim")):
            label = QLabel(text)
            label.setWordWrap(True)
            label.setTextFormat(Qt.TextFormat.PlainText)
            if role:
                label.setProperty("role", role)
            lay.addWidget(label)
            if role == "":
                self.intro_label = label
            else:
                self.accession_note = label
        self._build_table_block(lay)
        self._build_files_block(lay)
        self._build_grading_block(lay)
        self._build_check_block(lay)
        self._build_meta_block(lay)
        self._add_jump_bar(lay)
        self._update_status()

    # ================================================================== construction

    BLOCK_NAMES = ((1, "1 Taxa"), (2, "2 Files"), (3, "3 Grading"), (4, "4 Check"), (5, "5 Describe"))

    def _add_jump_bar(self, lay: QVBoxLayout) -> None:
        """A row of buttons under the introduction that scroll to a block (the page is long)."""
        bar = QHBoxLayout()
        bar.setSpacing(SPACE_S)
        bar.addWidget(self._note_label("Jump to block:", "Jump to block label"))
        self.jump_buttons: Dict[int, QPushButton] = {}
        for n, text in self.BLOCK_NAMES:
            b = self._button(text, lambda n=n: self.jump_to_block(n), bar)
            b.setAccessibleName("Jump to block %d" % n)
            self.jump_buttons[n] = b
        bar.addStretch(1)
        lay.insertLayout(2, bar)

    def block_box(self, n: int) -> Optional[QGroupBox]:
        for box in self.findChildren(QGroupBox):
            if box.title().startswith("%d. " % n):
                return box
        return None

    def jump_to_block(self, n: int) -> bool:
        """Scroll block *n* (1 to 5) to the top of the page; block 5 is opened. False when there is no such block."""
        box = self.block_box(n)
        if box is None:
            return False
        if n == 5:
            self.set_meta_expanded(True)
        scroll = getattr(self, "_scroll", None)
        if scroll is not None:
            scroll.verticalScrollBar().setValue(box.mapTo(scroll.widget(), box.rect().topLeft()).y())
        return True

    def _button(self, text: str, slot: Any, layout: Any = None) -> QPushButton:
        b = QPushButton(text)
        b.setAutoDefault(False)
        b.clicked.connect(lambda _checked=False: slot())
        if layout is not None:
            layout.addWidget(b)
        return b

    def _build_table_block(self, lay: QVBoxLayout) -> None:
        box = QGroupBox("1. What was simulated")
        box_lay = QVBoxLayout(box)
        box_lay.setSpacing(SPACE_S)

        grid = QGridLayout()
        grid.setHorizontalSpacing(SPACE_M)
        grid.addWidget(QLabel("Add a taxon"), 0, 0)
        self.taxon_edit = QLineEdit()
        self.taxon_edit.setAccessibleName("Taxon to add")
        self.taxon_edit.setPlaceholderText("start typing a scientific name: Bison bison, Quercus, Escherichia coli ...")
        self.taxon_edit.setClearButtonEnabled(True)
        self.taxon_edit.textEdited.connect(self._on_taxon_edited)
        self.taxon_edit.installEventFilter(self)
        self.taxon_edit.returnPressed.connect(self._on_taxon_enter)
        self._completion_model = QStringListModel(self)
        self._completer = QCompleter(self._completion_model, self)
        self._completer.setCaseSensitivity(Qt.CaseSensitivity.CaseInsensitive)
        self._completer.setFilterMode(Qt.MatchFlag.MatchContains)
        self._completer.setCompletionMode(QCompleter.CompletionMode.PopupCompletion)
        self._completer.setMaxVisibleItems(12)
        self._completer.activated[str].connect(self._on_completion)
        self.taxon_edit.setCompleter(self._completer)
        grid.addWidget(self.taxon_edit, 0, 1)
        self.add_taxon_button = self._button("Add taxon", self.add_current, None)
        grid.addWidget(self.add_taxon_button, 0, 2)
        self.hit_label = QLabel("")
        self.hit_label.setWordWrap(True)
        self.hit_label.setTextFormat(Qt.TextFormat.PlainText)
        self.hit_label.setProperty("role", "dim")
        self.hit_label.setAccessibleName("Chosen taxon")
        grid.addWidget(self.hit_label, 1, 1, 1, 2)
        grid.setColumnStretch(1, 1)
        box_lay.addLayout(grid)
        self.taxonomy_label = QLabel("")
        self.taxonomy_label.setWordWrap(True)
        self.taxonomy_label.setTextFormat(Qt.TextFormat.PlainText)
        self.taxonomy_label.setProperty("role", "dim")
        self.taxonomy_label.setAccessibleName("Taxonomy status")
        box_lay.addWidget(self.taxonomy_label)

        bar = QHBoxLayout()                     # two rows: one row of nine buttons is wider than the page next to the help panel
        bar.setSpacing(SPACE_S)
        self.load_button = self._button("Load file...", self.load_dialog, bar)
        self.samples_manifest_button = self._button("Load Samples manifest", self.load_samples_manifest, bar)
        self.paste_rows_button = self._button("Paste rows", self.paste_rows, bar)
        self.add_row_button = self._button("Add row", self.add_row, bar)
        bar.addStretch(1)
        box_lay.addLayout(bar)
        bar2 = QHBoxLayout()
        bar2.setSpacing(SPACE_S)
        self.delete_rows_button = self._button("Remove rows", self.delete_rows, bar2)
        self.clear_button = self._button("Clear table", self.clear_table, bar2)
        self.lookup_button = self._button("Look up taxa", self.lookup_taxa, bar2)
        self.undo_button = self._button("Undo", self.undo, bar2)
        self.redo_button = self._button("Redo", self.redo, bar2)
        bar2.addStretch(1)
        self.edit_label = QLabel("")
        self.edit_label.setProperty("role", "dim")
        self.edit_label.setAccessibleName("Edit message")
        bar2.addWidget(self.edit_label)
        box_lay.addLayout(bar2)

        self.table = make_table_view(self._model)
        self.table.setMinimumHeight(260)
        self.table.message.connect(self._show_edit_message)
        self.table.context_builder = self._build_context_menu
        self.register_field("sheet", self.table)
        self._model.history_changed.connect(self._update_edit_buttons)
        box_lay.addWidget(self.table, 1)

        self.totals_label = QLabel("")
        self.totals_label.setWordWrap(True)
        self.totals_label.setTextFormat(Qt.TextFormat.PlainText)
        self.totals_label.setAccessibleName("Totals")
        box_lay.addWidget(self.totals_label)
        self.issues_label = QLabel("")
        self.issues_label.setWordWrap(True)
        self.issues_label.setTextFormat(Qt.TextFormat.PlainText)
        self.issues_label.setAccessibleName("Row issues")
        box_lay.addWidget(self.issues_label)
        lay.addWidget(box)
        self._update_edit_buttons()

    def _build_files_block(self, lay: QVBoxLayout) -> None:
        box = QGroupBox("2. Files written from the table")
        box_lay = QVBoxLayout(box)
        box_lay.setSpacing(SPACE_S)
        text = QLabel("The manifest (accession, species, taxid) is what the run reads for grading; the design table keeps every "
                      "column of the record. Both are written into this folder, and the run is pointed at the manifest.")
        text.setWordWrap(True)
        text.setTextFormat(Qt.TextFormat.PlainText)
        box_lay.addWidget(text)
        tbar = QHBoxLayout()                    # templates: the exact formats the run reads, with example rows to replace
        tbar.setSpacing(SPACE_S)
        tbar.addWidget(QLabel("<b>Templates</b>"))
        self.template_buttons: Dict[str, QPushButton] = {}
        for kind, label in ((tpl.MANIFEST, "Manifest template..."), (tpl.METADATA, "Metadata template..."),
                            (tpl.DESIGN, "Design table template...")):
            b = sim_files.template_button(self, kind, self._on_template_made, self._template_dir)
            b.setText(label)
            self.template_buttons[kind] = b
            tbar.addWidget(b)
        self.format_help_button = sim_files.format_help_button(self)
        tbar.addWidget(self.format_help_button)
        tbar.addStretch(1)
        box_lay.addLayout(tbar)
        box_lay.addWidget(self._note_label("You can also build both files from scratch with the table above and Write files; a template "
                                           "is for editing them in a spreadsheet or text editor.", "Template note"))
        row = QHBoxLayout()
        row.setSpacing(SPACE_S)
        row.addWidget(QLabel("<b>Folder</b>"))
        self.folder_field = PathField("dir", "", placeholder="a folder for the manifest and the design table", must_exist=True)
        self.folder_field.set_explanation(tooltip_from_parts(
            "Folder for the simulation files",
            "The folder where the ground-truth manifest and the design table are written. Both files are named after the run.",
            "The run reads the manifest from a file, so the table has to be written somewhere.",
            "Files with the same names in this folder are replaced.",
            "Choose a folder next to the reads or the run profile, so the record stays with the run."))
        self.folder_field.changed.connect(self._on_folder_changed)
        row.addWidget(self.folder_field, 1)
        self.register_field("folder", self.folder_field)
        self.write_button = self._button("Write files", self.write_files, row)
        box_lay.addLayout(row)
        self.paths_label = QLabel("")
        self.paths_label.setWordWrap(True)
        self.paths_label.setTextFormat(Qt.TextFormat.PlainText)
        self.paths_label.setProperty("role", "dim")
        self.paths_label.setAccessibleName("Files that will be written")
        box_lay.addWidget(self.paths_label)
        self.status = QLabel("")
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.TextFormat.PlainText)
        self.status.setAccessibleName("Simulation record status")
        box_lay.addWidget(self.status)
        box.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        lay.addWidget(box)

    def _template_dir(self) -> str:
        folder = self.folder_field.text() if hasattr(self, "folder_field") else ""
        return folder or ""

    def _on_template_made(self, path: str) -> None:
        self.note = "Template written to %s. Edit it, then load it (Load file...) or choose it on the Samples step." % path
        self._update_status()

    @staticmethod
    def _note_label(text: str, name: str, role: str = "dim") -> QLabel:
        label = QLabel(text)
        label.setWordWrap(True)
        label.setTextFormat(Qt.TextFormat.PlainText)
        if role:
            label.setProperty("role", role)
        label.setAccessibleName(name)
        return label

    def _build_grading_block(self, lay: QVBoxLayout) -> None:
        box = QGroupBox("3. Grading")
        v = QVBoxLayout(box)
        v.setSpacing(SPACE_S)
        self.grade_now_radio = QRadioButton(GRADING_NOW_TEXT)
        self.grade_blind_radio = QRadioButton(GRADING_BLIND_TEXT)
        self.grade_now_radio.setAccessibleName("Grade at the end of the run")
        self.grade_blind_radio.setAccessibleName("Grade later (the run is not given the truth)")
        group = QButtonGroup(self)
        group.addButton(self.grade_now_radio)
        group.addButton(self.grade_blind_radio)
        self.grade_now_radio.setChecked(True)
        self.grade_now_radio.toggled.connect(self._on_grading_toggled)
        v.addWidget(self.grade_now_radio)
        v.addWidget(self.grade_blind_radio)
        self.register_field("grading", self.grade_now_radio)
        self.grading_note = self._note_label(GRADING_NOW_NOTE, "Grading note")
        v.addWidget(self.grading_note)
        self.blind_box = QWidget()
        bl = QVBoxLayout(self.blind_box)
        bl.setContentsMargins(0, 0, 0, 0)
        bl.setSpacing(SPACE_S // 2)
        bl.addWidget(self._note_label("The command that grades the run afterwards:", "Grade later command label"))
        cmd_row = QHBoxLayout()
        self.blind_command_edit = QLineEdit()
        self.blind_command_edit.setReadOnly(True)
        self.blind_command_edit.setAccessibleName("Grade later command")
        cmd_row.addWidget(self.blind_command_edit, 1)
        self.copy_blind_button = self._button("Copy", self.copy_blind_command, cmd_row)
        bl.addLayout(cmd_row)
        self.blind_file_label = self._note_label("", "Grade later file")
        bl.addWidget(self.blind_file_label)
        bl.addWidget(self._note_label(sg.EXPLORER_NOTE, "Simulation Explorer note"))
        self.blind_box.setVisible(False)
        v.addWidget(self.blind_box)

        self._nt_holder = QVBoxLayout()
        v.addLayout(self._nt_holder)
        self.nt_status_label = self._note_label("", "NT index status", role="")
        v.addWidget(self.nt_status_label)
        nt_bar = QHBoxLayout()
        self.go_databases_button = self._button("Go to the Databases step", self.go_to_databases, nt_bar)
        self.go_databases_button.setToolTip("The Databases step names the NT folder. The index itself is built in the Set up "
                                            "databases mode (step 3, build the NT accession index).")
        self.use_index_button = self._button("Use the index found", self.use_found_index, nt_bar)
        self.use_index_button.setVisible(False)
        nt_bar.addStretch(1)
        v.addLayout(nt_bar)
        self._fraction_holder = QVBoxLayout()
        v.addLayout(self._fraction_holder)
        self._strict_holder = QVBoxLayout()
        v.addLayout(self._strict_holder)
        self.strict_note = self._note_label(STRICT_NOTE, "Strict note")
        v.addWidget(self.strict_note)
        lay.addWidget(box)

    def _build_check_block(self, lay: QVBoxLayout) -> None:
        box = QGroupBox("4. Check the simulation")
        v = QVBoxLayout(box)
        v.setSpacing(SPACE_S)
        v.addWidget(self._note_label(CHECK_NOTE, "Check note"))
        v.addWidget(self._note_label("Reads file to preview (optional; FASTQ or FASTA, gzip is fine), one per library:",
                                     "Reads files note"))
        self._reads_grid = QGridLayout()
        self._reads_grid.setHorizontalSpacing(SPACE_M)
        self._reads_grid.setColumnStretch(1, 1)
        v.addLayout(self._reads_grid)
        bar = QHBoxLayout()
        self.check_button = self._button("Check the simulation", self.check, bar)
        self.check_progress = QProgressBar()
        self.check_progress.setTextVisible(False)
        self.check_progress.setMaximumHeight(10)
        self.check_progress.setVisible(False)
        self.check_progress.setAccessibleName("Check progress")
        bar.addWidget(self.check_progress, 1)
        v.addLayout(bar)
        self.check_progress_label = self._note_label("", "Check progress message")
        self.check_progress_label.setVisible(False)
        v.addWidget(self.check_progress_label)
        # The result is one label per line so each line carries its own colour (ok green, warning amber, error red). check_label
        # keeps the whole text (and the worst role) for readers of the page; it is not shown.
        self.check_label = self._note_label("", "Check result", role="")
        self.check_label.setVisible(False)
        v.addWidget(self.check_label)
        self.check_lines_box = QWidget()
        self.check_lines = QVBoxLayout(self.check_lines_box)
        self.check_lines.setContentsMargins(0, 0, 0, 0)
        self.check_lines.setSpacing(2)
        self.check_line_labels: List[QLabel] = []
        v.addWidget(self.check_lines_box)
        self._progress_timer = QTimer(self)
        self._progress_timer.setInterval(150)
        self._progress_timer.timeout.connect(self._tick_progress)
        lay.addWidget(box)
        self._rebuild_reads_rows()

    def _build_meta_block(self, lay: QVBoxLayout) -> None:
        box = QGroupBox("5. Describe how it was simulated")
        v = QVBoxLayout(box)
        v.setSpacing(SPACE_S)
        head = QHBoxLayout()
        self.meta_toggle = QToolButton()
        self.meta_toggle.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        self.meta_toggle.setCursor(Qt.CursorShape.PointingHandCursor)
        self.meta_toggle.clicked.connect(lambda _checked=False: self.set_meta_expanded(not self.meta_expanded()))
        head.addWidget(self.meta_toggle)
        self.meta_summary = self._note_label("", "Metadata summary")
        head.addWidget(self.meta_summary, 1)
        v.addLayout(head)
        self.meta_body = QWidget()
        b = QVBoxLayout(self.meta_body)
        b.setContentsMargins(0, 0, 0, 0)
        b.setSpacing(SPACE_S)
        b.addWidget(self._note_label(META_INTRO, "Metadata note"))

        b.addWidget(self._note_label("Paste a command", "Paste a command label", role="cardTitle"))
        b.addWidget(self._note_label(META_PASTE_NOTE, "Paste a command note"))
        self.command_edit = QPlainTextEdit()
        self.command_edit.setAccessibleName("Simulator command")
        self.command_edit.setPlaceholderText("gargammel -n 1000000 -l 60 -rl 75 -damage 0.03,0.4,0.01,0.3 -o sim/lib1 data/   or   "
                                             "art_illumina -ss HS25 -i genomes.fa -p -l 100 -f 20 -m 80 -s 20 -o reads_")
        self.command_edit.setFixedHeight(64)
        self.command_edit.textChanged.connect(self._on_command_edited)
        b.addWidget(self.command_edit)
        bar = QHBoxLayout()
        self.read_command_button = self._button("Read the command", self.apply_command, bar)
        self.clear_meta_button = self._button("Clear the form", self.clear_meta, bar)
        bar.addStretch(1)
        b.addLayout(bar)
        self.parse_label = self._note_label("", "What the command filled", role="")
        self.parse_label.setVisible(False)
        b.addWidget(self.parse_label)

        grid = QGridLayout()
        grid.setHorizontalSpacing(SPACE_M)
        grid.setVerticalSpacing(SPACE_S)
        for col in (1, 3):
            grid.setColumnStretch(col, 1)
        row = 0
        for gkey, gtitle in sm.GROUPS:
            fields = [f for f in sm.FIELDS if f.group == gkey]
            title = self._note_label(gtitle, "%s heading" % gtitle, role="cardTitle")
            grid.addWidget(title, row, 0, 1, 4)
            row += 1
            wide = gkey == "other"
            for n, f in enumerate(fields):
                label = QLabel(f.label)
                label.setTextFormat(Qt.TextFormat.PlainText)
                label.setToolTip(f.help)
                if f.kind == "choice":
                    w: QWidget = QComboBox()
                    w.setEditable(True)
                    w.addItems([""] + list(f.choices))
                    w.setInsertPolicy(QComboBox.InsertPolicy.NoInsert)
                    w.lineEdit().setPlaceholderText(f.hint)
                    w.currentTextChanged.connect(self._on_meta_edited)
                else:
                    w = QLineEdit()
                    w.setPlaceholderText(f.hint)
                    w.textChanged.connect(self._on_meta_edited)
                w.setAccessibleName(f.label)
                w.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)      # the two columns of fields share the width equally
                w.setMinimumWidth(110)
                label.setMinimumWidth(150)
                label.setWordWrap(True)
                w.setToolTip(tooltip_from_parts(f.label, f.help, "It is written to the metadata file as %s." % f.key,
                                                "Leave it empty to leave the key out.", "Fill what you know; the rest can stay empty."))
                self.meta_fields[f.key] = w
                if wide:
                    grid.addWidget(label, row, 0)
                    grid.addWidget(w, row, 1, 1, 3)
                    row += 1
                else:
                    col = (n % 2) * 2
                    grid.addWidget(label, row, col)
                    grid.addWidget(w, row, col + 1)
                    if n % 2 == 1 or n == len(fields) - 1:
                        row += 1
        b.addLayout(grid)
        self.register_field("metadata", self.meta_fields["sim_tool"])
        self.meta_problems = self._note_label("", "Metadata checks", role="warn")
        b.addWidget(self.meta_problems)
        frow = QHBoxLayout()
        self.write_meta_button = self._button("Write the metadata file", self.write_metadata, frow)
        frow.addStretch(1)
        b.addLayout(frow)
        self.meta_status = self._note_label("", "Metadata file status", role="")
        b.addWidget(self.meta_status)
        v.addWidget(self.meta_body)
        lay.addWidget(box)
        self.set_meta_expanded(False)                           # block 5 is optional: closed until it has content or is jumped to
        self._update_meta_ui()

    def _build_context_menu(self, menu: QMenu) -> None:
        add = menu.addAction
        add("Cut\tCtrl+X", lambda _c=False: self.table.cut_selection())
        add("Copy\tCtrl+C", lambda _c=False: self.table.copy_selection())
        add("Paste\tCtrl+V", lambda _c=False: self.table.paste_clipboard())
        add("Clear contents\tDel", lambda _c=False: self.table.clear_selection())
        menu.addSeparator()
        add("Fill down\tCtrl+D", lambda _c=False: self.table.fill_down())
        menu.addSeparator()
        add("Insert row", lambda _c=False: self.insert_row())
        add("Delete row(s)", lambda _c=False: self.delete_rows())

    # ================================================================== state plumbing

    def model(self) -> SimModel:
        return self._model

    def sheet(self) -> Sheet:
        return self._model.sheet()

    def _window(self) -> Any:
        w = self.wizard()
        return w if w is not None and hasattr(w, "state") else None

    def is_applicable(self, state: Any) -> bool:
        return getattr(state, "workflow", "batch") in RUN_WORKFLOWS and bool(state.options.get("simulation"))

    def _signature(self, table: Any) -> str:
        return json.dumps(table, sort_keys=True, default=str)

    def set_state(self, state: Any) -> None:
        self._state = state
        self._loading = True
        try:
            table = dict(state.simulation or {})
            sig = self._signature(table)
            if sig != self._last_sig:
                self._last_sig = sig
                sheet = st.table_from_state(table)
                self._model.set_sheet(sheet)
                self._model.sheet().edited = False
                self._owned = bool(table.get("design_table") and os.path.isfile(os.path.expanduser(str(table["design_table"]))))
                self._load_form(table)
                self._fit_columns()
            folder = str(table.get("folder") or "") or self._suggest_folder(state)
            self.folder_field.set_path(folder)
            self._ensure_rows(state)
            self.refresh_rows()
            self.set_grading(sg.grading_of(table))
            for lib, path in sg.reads_of(table):                # the reads files chosen earlier (kept in the profile)
                self._reads_paths.setdefault(lib, path)
            self._refresh_libraries()
            self._start_index(state)
            self._model.revalidate()
        finally:
            self._loading = False
        self._update_grading_ui()
        self._update_meta_ui()
        self._update_status()

    def get_state(self, state: Any) -> None:
        self._state = state

    def _ensure_rows(self, state: Any) -> None:
        """Build the grading rows (the NT index, the minimum resolution fraction, strict) once, from the catalogue: the same rows,
        option ids and help as everywhere else."""
        if self._rows_built:
            return
        self._rows_built = True
        self._defaults = state.defaults()
        for oid, holder in zip(GRADING_ROWS, (self._nt_holder, self._fraction_holder, self._strict_holder)):
            rec = state.catalogue.find(oid)
            if rec is not None:
                holder.addWidget(self.make_row(rec))

    def row_changed(self, option_id: str) -> None:
        if option_id in GRADING_ROWS:
            self._grading_inputs_changed()

    def _grading_inputs_changed(self) -> None:
        """An option the grade-later command is built from changed: refresh what shows it and rewrite the files this page wrote."""
        self._update_grading_ui()
        if self._owned and self.folder_field.text() and sg.is_blind(self._state) and self._state is not None:
            self._autosave_timer.start()
        self._update_status()

    # ------------------------------------------------------------------ grading

    def grading(self) -> str:
        return sg.GRADING_BLIND if self.grade_blind_radio.isChecked() else sg.GRADING_NOW

    def set_grading(self, mode: str) -> None:
        blind = mode == sg.GRADING_BLIND
        was = self._loading
        self._loading = True
        try:
            (self.grade_blind_radio if blind else self.grade_now_radio).setChecked(True)
        finally:
            self._loading = was
        self._update_grading_ui()

    def _on_grading_toggled(self, _checked: bool) -> None:
        if self._loading:
            return
        self._sync_to_state()
        self._update_grading_ui()
        if self._owned and self.folder_field.text():
            self._autosave_timer.start()
        self._update_status()

    def _update_grading_ui(self) -> None:
        blind = self.grading() == sg.GRADING_BLIND
        self.grading_note.setText(GRADING_BLIND_NOTE if blind else GRADING_NOW_NOTE)
        self.strict_note.setText(STRICT_BLIND_NOTE if blind else STRICT_NOTE)
        self.blind_box.setVisible(blind)
        if blind and self._state is not None:
            self.blind_command_edit.setText(sg.score_command(self._state))
            self.blind_command_edit.setCursorPosition(0)
            planned = sg.command_file_path(self.folder_field.text(), getattr(self._state, "name", "")) if self.folder_field.text().strip() else ""
            if self.command_file and os.path.isfile(self.command_file):
                self.blind_file_label.setText("Written to %s" % self.command_file)
            elif planned:
                self.blind_file_label.setText("It is written to %s when the files are written." % planned)
            else:
                self.blind_file_label.setText("Choose a folder (block 2) and it is written there with the manifest.")
        if self._state is not None:
            status = sg.nt_index_status(self._state.options)
            self.nt_status_label.setText("NT accession index. " + status.text)
            self.nt_status = status
            self.use_index_button.setVisible(status.kind == "found-unset")
            self.nt_status_label.setProperty("role", "" if status.found else ("warn" if status.kind in ("set-missing", "not-built") else "dim"))
            repolish(self.nt_status_label)

    def copy_blind_command(self) -> str:
        text = sg.score_command(self._state) if self._state is not None else ""
        if text:
            QApplication.clipboard().setText(text)
            self.note = "Copied the grade-later command."
            self._update_status()
        return text

    def go_to_databases(self) -> bool:
        """Open the Databases step (where the NT folder is chosen). Returns True when the window moved."""
        win = self._window()
        if win is None or not hasattr(win, "jump_to"):
            return False
        from .window import KEY_TO_ID
        return bool(win.jump_to(KEY_TO_ID["databases"]))

    def use_found_index(self) -> bool:
        """Name the index found next to the NT folder as the simulation NT index."""
        status = sg.nt_index_status(self._state.options) if self._state is not None else None
        if status is None or status.kind != "found-unset":
            return False
        self._state.set_option(sg.NT_INDEX_OPTION, status.path)
        self.refresh_rows([sg.NT_INDEX_OPTION])
        self.emit_changed("inputs")
        self._grading_inputs_changed()
        return True

    # ------------------------------------------------------------------ the checker

    def _rebuild_reads_rows(self) -> None:
        """One reads-file picker per library of the sample sheet (one plain row when there is no sheet), keeping what was chosen."""
        for fld in self._reads_fields.values():
            self._reads_paths[fld.property("library_key")] = fld.text()
        while self._reads_grid.count():
            item = self._reads_grid.takeAt(0)
            widget = item.widget()
            if widget is not None:
                widget.setParent(None)
                widget.deleteLater()
        self._reads_fields = {}
        keys = list(dict.fromkeys(self._model.libraries)) or [""]
        for r, key in enumerate(keys):
            label = QLabel(key or "The reads")
            label.setTextFormat(Qt.TextFormat.PlainText)
            fld = PathField("file", READS_FILTER, placeholder="optional: a FASTQ or FASTA file of this library's reads")
            fld.setProperty("library_key", key)
            fld.set_explanation(tooltip_from_parts(
                "Reads file to preview",
                "A FASTQ or FASTA file (gzip is fine) of this library's reads. The check reads its first %d read names." % sg.PREVIEW_READS,
                "It confirms that the read headers carry accessions that are in the table.",
                "Only the first names are read; nothing is changed.", "Choose the file the simulation made, before any cleaning."))
            fld.setAccessibleName("Reads file for %s" % (key or "the run"))
            fld.set_path(self._reads_paths.get(key, ""))
            fld.changed.connect(lambda _text, f=fld: self._on_reads_changed(f))
            self._reads_grid.addWidget(label, r, 0)
            self._reads_grid.addWidget(fld, r, 1)
            self._reads_fields[key] = fld

    def set_reads_file(self, library: str, path: str) -> bool:
        """Choose the reads file to preview for *library* ('' is the single row when the run has no sample sheet)."""
        fld = self._reads_fields.get(library)
        if fld is None:
            return False
        fld.set_path(path)
        self._on_reads_changed(fld)
        return True

    def _on_reads_changed(self, fld: Any) -> None:
        """A reads file was chosen or cleared: keep it in ``state.simulation`` (the grade-later command then carries --query-fasta)."""
        self._reads_paths[fld.property("library_key")] = fld.text()
        if self._loading:
            return
        self._sync_to_state()
        self._grading_inputs_changed()

    def _reads_for_state(self) -> Dict[str, str]:
        if self._reads_fields:
            return {k: f.text() for k, f in self._reads_fields.items() if f.text()}
        return {k: v for k, v in self._reads_paths.items() if v}

    def reads_files(self) -> Dict[str, str]:
        return {k: f.text() for k, f in self._reads_fields.items() if f.text()}

    def _engine_taxonomy(self, files: Optional[ft.TaxonomyFiles], index: Optional[ft.TaxonIndex]) -> Any:
        """The engine's taxonomy for the resolution check (worker thread): the loaded one when it is the real class, else read the
        run's nodes/names files; None when there are none (the table's own taxids are then used as they are)."""
        from fillet.taxonomy import Taxonomy
        if index is not None and index.ready and isinstance(index.tax, Taxonomy):
            return index.tax
        if files is None:
            return None
        key = files.key()
        with _ENGINE_TAXONOMY_LOCK:
            held = _ENGINE_TAXONOMY.get(key)
            if held is not None:
                return held                                     # one full engine taxonomy per set of files, kept for later checks
            shared = getattr(ft, "_CACHE", {}).get(key)         # the wizard's own index, when it holds the real class
            if shared is not None and shared.ready and isinstance(shared.tax, Taxonomy):
                return shared.tax
            try:
                tax = Taxonomy.from_ncbi(files.nodes, files.names, load_synonyms=True)
            except Exception:                                   # noqa: BLE001 - the check then goes without a taxonomy
                return None
            _ENGINE_TAXONOMY.clear()                            # at most one is kept (a taxonomy is large)
            _ENGINE_TAXONOMY[key] = tax
            return tax

    def check_running(self) -> bool:
        return self._check_progress is not None

    def check(self) -> bool:
        """Start the check in a worker thread: resolve every accession of the table (and, with reads files chosen, preview their
        read names). The result appears under the button. Returns False when nothing was started."""
        if self._check_progress is not None:
            return False
        sheet = self._model.sheet()
        if not st.content_rows(sheet):
            self.check_text = "The table is empty: add the simulated taxa first."
            self._show_check_items([(sg.ROLE_WARN, self.check_text)])
            return False
        snapshot = Sheet(columns=list(sheet.columns), rows=[list(r) for r in sheet.rows], edited=False, source=None)
        options = dict(self._state.options) if self._state is not None else {}
        status = sg.nt_index_status(options)
        # only an index the run will really use is consulted: one that merely exists next to the NT folder is reported, not used
        nt_path = status.path if status.kind == "set-found" else ""
        run_index = str(options.get(sg.NT_INDEX_OPTION) or "")
        unused_index = status.path if status.kind == "found-unset" else ""
        try:
            fraction = float(options.get(sg.FRACTION_OPTION) or sg.DEFAULT_FRACTION)
        except (TypeError, ValueError):
            fraction = sg.DEFAULT_FRACTION
        reads = self.reads_files()
        files = self._index_files or ft.taxonomy_files(options)
        index = self.index
        progress = _CheckProgress()
        self._check_progress = progress
        self.check_button.setEnabled(False)
        self.check_progress.setVisible(True)
        self.check_progress_label.setVisible(True)
        self._show_check_items([])
        self._tick_progress()
        self._progress_timer.start()

        def work() -> Any:
            progress("Reading the taxonomy", 0, 0)
            tax = self._engine_taxonomy(files, index)
            result = sg.check_truth(snapshot, nt_path or None, tax, min_fraction=fraction, progress=progress,
                                    run_index=run_index, unused_index=unused_index)
            previews = []
            listed = sg.listed_accession_keys(snapshot) if reads else None          # indexed once, not once per reads file
            for n, (lib, path) in enumerate(reads.items()):
                progress("Reading the first read names of %s" % os.path.basename(path), n, len(reads))
                previews.append(sg.preview_read_names(path, snapshot, library=lib, listed=listed))
            return result, previews

        self._tasks.submit("check", work, self._on_checked)
        return True

    def _tick_progress(self) -> None:
        p = self._check_progress
        if p is None:
            return
        self.check_progress_label.setText(p.message or "Checking")
        if p.total:
            self.check_progress.setRange(0, p.total)
            self.check_progress.setValue(p.done)
        else:
            self.check_progress.setRange(0, 0)

    def _on_checked(self, payload: Any, error: Optional[str]) -> None:
        self._check_progress = None
        self._progress_timer.stop()
        self.check_progress.setVisible(False)
        self.check_progress_label.setVisible(False)
        self.check_button.setEnabled(True)
        if error is not None or payload is None:
            self.check_result, self.previews = None, []
            items = [(sg.ROLE_ERROR, "Could not check: %s" % (error or "no result"))]
        else:
            self.check_result, self.previews = payload
            strict = bool(self._state is not None and self._state.options.get(sg.STRICT_OPTION))
            items = self.check_result.summary_items(strict) + [(p.role, p.line()) for p in self.previews]
        self._show_check_items(self._picked_file_items() + items)

    def _picked_file_items(self) -> List[Tuple[str, str]]:
        """Check lines for the manifest and metadata files chosen on the Samples step: a file the engine cannot read is named here with
        the columns it lacks, and the Templates buttons above write the right format."""
        items: List[Tuple[str, str]] = []
        if self._state is None:
            return items
        for oid, kind, label in ((MANIFEST_OPTION, tpl.MANIFEST, "Ground-truth manifest"), ("simulation-metadata", tpl.METADATA, "Simulation metadata")):
            path = _opt(self._state, oid)
            if not path:
                continue
            res = tpl.check_file(kind, path)
            if not res.ok:
                items.append((sg.ROLE_ERROR, "%s file %s: %s" % (label, path, res.message)))
        return items

    def _show_check_items(self, items: List[Tuple[str, str]]) -> None:
        """Show the result, one label per line in its own style: OK is green, a warning amber, an error red, a note dim."""
        self.check_text = "\n".join(text for _role, text in items)
        self.check_label.setText(self.check_text)
        self.check_label.setProperty("role", sg.worst_role([role for role, _t in items]) if items else "")
        repolish(self.check_label)
        for label in self.check_line_labels:
            self.check_lines.removeWidget(label)
            label.setParent(None)
            label.deleteLater()
        self.check_line_labels = []
        for role, text in items:
            label = self._note_label(text, "Check result line", role=role)
            label.setProperty("checkRole", role)
            self.check_lines.addWidget(label)
            self.check_line_labels.append(label)
        self.check_lines_box.setVisible(bool(items))

    # ------------------------------------------------------------------ the metadata form (block 5)

    def meta_expanded(self) -> bool:
        return not self.meta_body.isHidden()

    def set_meta_expanded(self, expanded: bool) -> None:
        self.meta_body.setVisible(bool(expanded))
        self.meta_toggle.setText("%s %s" % ("▾" if expanded else "▸", "Hide the form" if expanded else "Show the form"))
        self.meta_toggle.setToolTip(tooltip_from_parts(
            "Hide or show the metadata form",
            "Opens or closes the form that describes how the reads were made.",
            "Closing it changes nothing: the values and the file stay as they are.",
            "Close it when you do not need to describe the simulation."))

    def meta_value(self, key: str) -> str:
        w = self.meta_fields[key]
        return (w.currentText() if isinstance(w, QComboBox) else w.text()).strip()

    def meta_form(self) -> Dict[str, str]:
        """The form as ``{key: value}`` (empty fields left out)."""
        return sm.clean_form({k: self.meta_value(k) for k in self.meta_fields})

    def command_text(self) -> str:
        return self.command_edit.toPlainText().strip()

    def _set_form(self, form: Dict[str, str]) -> None:
        """Put *form* in the fields (every field is set; no change signal reaches the state until the caller says so)."""
        was = self._loading
        self._loading = True
        try:
            for key, w in self.meta_fields.items():
                text = str(form.get(key, ""))
                if isinstance(w, QComboBox):
                    w.setCurrentText(text)
                else:
                    w.setText(text)
        finally:
            self._loading = was

    def set_meta(self, key: str, value: str) -> None:
        """Set one field of the form, as typing would."""
        w = self.meta_fields[key]
        if isinstance(w, QComboBox):
            w.setCurrentText(value)
        else:
            w.setText(value)

    def _load_form(self, table: Dict[str, Any]) -> None:
        self._set_form(sm.form_from_state(table))
        was = self._loading
        self._loading = True
        try:
            self.command_edit.setPlainText(sm.command_from_state(table))
        finally:
            self._loading = was
        self._meta_files = {"metadata": str(table.get(sm.METADATA_FILE_KEY) or ""), "record": str(table.get(sm.RECORD_FILE_KEY) or "")}
        self._meta_owned = bool(self._meta_files["metadata"] and os.path.isfile(os.path.expanduser(self._meta_files["metadata"])))
        self.meta_message = ""
        self.last_parse = None
        self.parse_label.setVisible(False)
        self.parse_text = ""
        if self.meta_form() or self.command_text():
            self.set_meta_expanded(True)                        # a form that has content is shown

    def _on_meta_edited(self, *_args: Any) -> None:
        if self._loading:
            return
        self.meta_message = ""
        self._sync_to_state()
        self._update_meta_ui()
        if self._meta_owned and self.folder_field.text():
            self._autosave_timer.start()

    def _on_command_edited(self) -> None:
        if self._loading:
            return
        self.last_parse = None
        self._on_meta_edited()

    def apply_command(self, text: Optional[str] = None) -> sm.ParseResult:
        """Read the pasted command (the box's text, or *text*, which is also put in the box) and fill the fields it states. The page
        lists what was filled and what was not used. Returns the parser's result."""
        if text is not None:
            was = self._loading
            self._loading = True
            try:
                self.command_edit.setPlainText(text)
            finally:
                self._loading = was
        raw = self.command_text()
        res = sm.parse_command(raw)
        self.set_meta_expanded(True)
        before = self.meta_form()
        if res.filled:
            self._set_form(sm.apply_to_form(before, res))
        self.last_parse = res
        self.parse_text = "\n".join(res.report_lines(before))
        self.parse_label.setText(self.parse_text)
        self.parse_label.setProperty("role", "" if res.filled else "warn")
        repolish(self.parse_label)
        self.parse_label.setVisible(True)
        self.meta_message = ""
        self._sync_to_state()
        self._update_meta_ui()
        if self._meta_owned and self.folder_field.text():
            self._autosave_timer.start()
        return res

    def clear_meta(self, confirm: bool = False) -> bool:
        """Empty the form and the pasted command (the metadata file is not deleted; it is no longer used)."""
        if sm.is_empty(self.meta_form()) and not self.command_text():
            return False
        self._set_form({})
        was = self._loading
        self._loading = True
        try:
            self.command_edit.clear()
        finally:
            self._loading = was
        self.last_parse = None
        self.parse_label.setVisible(False)
        self.parse_text = ""
        self._on_meta_edited()
        return True

    def _update_meta_ui(self) -> None:
        form = self.meta_form()
        probs = sm.problems(form)
        self.meta_problems.setText("\n".join("%s %s" % (GLYPH_WARNING, p.text) for p in probs))
        self.meta_problems.setVisible(bool(probs))
        count = len(form)
        self.meta_summary.setText("%d of %d fields filled in." % (count, len(sm.FIELDS)) if count else META_EMPTY_NOTE)
        self.write_meta_button.setEnabled(bool(count))
        written = self._meta_files.get("metadata", "")
        planned = sm.default_paths(self.folder_field.text(), getattr(self._state, "name", "") if self._state is not None else "")[0] \
            if self.folder_field.text().strip() else ""
        other = ""
        if self._state is not None:
            current = str(self._state.options.get(METADATA_OPTION) or "")
            target = written or planned
            if current and target and os.path.abspath(os.path.expanduser(current)) != os.path.abspath(os.path.expanduser(target)):
                other = current
        lines: List[str] = []
        if not count:
            lines.append(META_EMPTY_NOTE)
        elif written and os.path.isfile(os.path.expanduser(written)) and self._meta_owned:
            lines.append("%s Written to %s. The run is pointed at it (--simulation-metadata)%s." % (
                GLYPH_OK, written, "; it is rewritten as you edit the form" if self.folder_field.text() else ""))
        else:
            lines.append("%s Not written yet. %s" % (GLYPH_WARNING, ("It is written to %s with the other files (Write files, or Next)." % planned)
                                                    if planned else "Choose a folder in block 2: the file is written there with the other files."))
        if count and other:
            lines.append("The Samples page names another metadata file (%s). This page's file replaces it when written." % other)
        if self.meta_message:
            lines.append(self.meta_message)
        self.meta_status.setText("\n".join(lines))
        self.meta_status.setProperty("role", "dim" if not count else "")
        repolish(self.meta_status)

    def _meta_needs_write(self) -> bool:
        """True when the metadata file is missing or out of date (a filled form), or a file this page wrote must be dropped from the run
        (the form was emptied)."""
        form = self.meta_form()
        written = self._meta_files.get("metadata", "")
        if form:
            if not self._meta_owned or not written or not os.path.isfile(os.path.expanduser(written)):
                return True
            try:
                with open(os.path.expanduser(written), encoding="utf-8") as fh:
                    return fh.read() != sm.metadata_text(form)
            except OSError:
                return True
        return bool(written and self._state is not None and self._state.options.get(METADATA_OPTION) == written)

    def write_metadata(self, *, quiet: bool = False) -> bool:
        """Write the metadata file (and its JSON record) into the folder of block 2 and point the run's ``--simulation-metadata`` at it.
        An emptied form drops the file this page wrote from the run (the file itself stays). True when the state is up to date."""
        folder = os.path.expanduser(self.folder_field.text().strip())
        form = self.meta_form()
        if not form:
            written = self._meta_files.get("metadata", "")
            if written and self._state is not None and self._state.options.get(METADATA_OPTION) == written:
                self._set_metadata_option("")
            self._meta_files = {"metadata": "", "record": ""}
            self._meta_owned = False
            self._sync_to_state()
            self.meta_message = "No metadata is recorded: the form is empty."
            if folder:
                self._refresh_command_file(folder)
            self._update_meta_ui()
            self._update_grading_ui()
            return True
        if not folder:
            self.meta_message = "Choose a folder in block 2 first."
            self._update_meta_ui()
            return False
        name = getattr(self._state, "name", "") if self._state is not None else ""
        try:
            result = sm.write_files(form, folder, name, command=self.command_text(), report=self.last_parse)
        except st.SimTableError as exc:
            self.meta_message = str(exc)
            if not quiet:
                QMessageBox.warning(self, "Cannot write the metadata file", str(exc))
            self._update_meta_ui()
            return False
        self._meta_files = dict(result)
        self._meta_owned = True
        self.meta_message = ""
        if self._state is not None:
            self._set_metadata_option(result["metadata"])
        self._sync_to_state()
        self._refresh_command_file(folder)
        self._update_meta_ui()
        self._update_grading_ui()
        return True

    def _refresh_command_file(self, folder: str) -> None:
        """Rewrite the grade-later file (when this page wrote one) so it names the current metadata file."""
        if self._state is not None and self.command_file and sg.is_blind(self._state):
            try:
                self.command_file = sg.write_command_file(self._state, folder, getattr(self._state, "name", ""))
            except st.SimTableError as exc:
                self.meta_message = "The metadata was saved, but the grade-later file was not rewritten: %s" % exc

    def _set_metadata_option(self, path: str) -> None:
        if self._state is None:
            return
        try:
            self._state.set_option(METADATA_OPTION, path or None)
        except KeyError:
            return
        self.emit_changed("inputs")

    def _suggest_folder(self, state: Any) -> str:
        """Where the files go unless the user says otherwise: next to the manifest already named, the saved profile or the
        sample sheet (never a guess in the current directory)."""
        for candidate in (_opt(state, MANIFEST_OPTION), getattr(state, "profile_path", "") or "", _opt(state, "metadata")):
            if candidate:
                folder = os.path.dirname(os.path.abspath(os.path.expanduser(candidate)))
                if os.path.isdir(folder):
                    return folder
        return ""

    def _refresh_libraries(self) -> None:
        win = self._window()
        sheet = getattr(win, "sheet", None) if win is not None else None
        libs: List[str] = []
        if sheet is not None:
            col = st.column_of(sheet.columns, "library_id")
            if col is not None:
                libs = [str(r[col]).strip() for r in sheet.rows if col < len(r) and str(r[col]).strip()]
        changed = libs != list(self._model.libraries)
        self._model.libraries = libs
        if changed or not self._reads_fields:
            self._rebuild_reads_rows()

    def _state_table(self, *, manifest: str = "", design: str = "") -> Dict[str, Any]:
        """The ``[simulation]`` table for the current table, folder and grading choice."""
        table = st.table_to_state(self._model.sheet(), folder=self.folder_field.text(), manifest=manifest, design=design)
        table = sg.with_grading(table, self.grading())
        table = sg.with_reads(table, self._reads_for_state())
        form = self.meta_form()
        return sm.add_to_state(table, form, command=self.command_text() if form or self.command_text() else "",
                               metadata_file=self._meta_files.get("metadata", "") if form else "",
                               record_file=self._meta_files.get("record", "") if form else "")

    def _sync_to_state(self) -> None:
        """Write the table into ``state.simulation`` (what the profile and the drafts keep)."""
        if self._state is None:
            return
        old = dict(self._state.simulation or {})
        table = self._state_table(manifest=str(old.get("manifest") or ""), design=str(old.get("design_table") or ""))
        self._last_sig = self._signature(table)
        if table != old:
            self._state.simulation = table
            self.emit_changed("simulation")

    def _set_manifest_option(self, path: str) -> None:
        if self._state is None:
            return
        try:
            self._state.set_option(MANIFEST_OPTION, path or None)
        except KeyError:
            return
        self.emit_changed("inputs")

    # ------------------------------------------------------------------ the taxonomy index

    def _start_index(self, state: Any) -> None:
        files = ft.taxonomy_files(state.options)
        if files is None:
            if self._index_files is not None:
                self._index_files = None
                self.index = None
                self._index_state = "none"
                self._model.taxon_index = None
            elif self._index_state != "ready":
                self._index_state = "none"
            self._update_taxonomy_label()
            return
        if self._index_files is not None and files.key() == self._index_files.key() and self._index_state in ("loading", "ready"):
            return
        if not self._index_wanted():
            self._index_files = None
            self._index_state = "waiting"
            self._index_pending = state
            self._update_taxonomy_label()
            return
        self._index_pending = None
        self._index_files = files
        self._index_state = "loading"
        self._update_taxonomy_label()
        self._tasks.submit("taxonomy", lambda: ft.TaxonIndex.for_files(files).load(),
                           lambda result, error: self._on_index_loaded(files, result, error))

    def _index_wanted(self) -> bool:
        return bool(self._index_demand or self.taxon_edit.text().strip())

    def ensure_index(self) -> None:
        """Start reading the run's taxonomy now when it was held back (reading it takes a while, so it waits until needed)."""
        self._index_demand = True
        if self._index_pending is not None and self._state is not None:
            self._start_index(self._state)

    def eventFilter(self, obj: Any, event: Any) -> bool:  # noqa: N802
        taxon_edit = getattr(self, "taxon_edit", None)
        if taxon_edit is not None and obj is taxon_edit and event.type() == QEvent.Type.FocusIn:
            self.ensure_index()
        return super().eventFilter(obj, event)

    def showEvent(self, event: Any) -> None:  # noqa: N802
        super().showEvent(event)
        if not self.in_transit() and content_rows_of(self._model.sheet()):
            self.ensure_index()                                 # a table with taxa is checked against the taxonomy

    def _on_index_loaded(self, files: ft.TaxonomyFiles, index: Any, error: Optional[str]) -> None:
        if self._index_files is None or files.key() != self._index_files.key():
            return
        if error is not None or index is None or not index.ready:
            self._index_state = "failed"
            self.taxonomy_error = error or (index.error if index is not None else "")
            self.index = None
        else:
            self._index_state = "ready"
            self.taxonomy_error = ""
            self.index = index
        self._model.taxon_index = self.index
        self._model.revalidate()
        self._update_taxonomy_label()
        self._update_status()
        if self._lookup_after_load and self.index is not None:
            self._lookup_after_load = False
            self.lookup_taxa()
        if self.taxon_edit.text().strip():
            self._run_search()

    def set_index(self, index: Optional[ft.TaxonIndex]) -> None:
        """Use an already loaded taxon index (the page otherwise loads the run's taxonomy files itself)."""
        self.index = index
        self._index_state = "ready" if index is not None and index.ready else "none"
        self._model.taxon_index = index
        self._model.revalidate()
        self._update_taxonomy_label()
        self._update_status()

    def _update_taxonomy_label(self) -> None:
        if self._state is not None:                             # the Validation panel says "not checked yet" until this is True
            self._state.sim_taxa_checked = bool(self._index_state == "ready" and self.index is not None and self.index.ready)
        self.taxonomy_label.setText({
            "none": "No NCBI taxonomy is set on the Databases page, so names cannot be looked up or checked. What you type is "
                    "written as typed.",
            "waiting": "The NCBI taxonomy loads when you type a name, add taxa or look them up (about 30 s the first time).",
            "loading": "Reading the NCBI taxonomy for the lookup and the checks. The table can be edited meanwhile.",
            "ready": "Taxon lookup and checks are ready: they work offline from the NCBI taxonomy of this run.",
            "failed": "The taxonomy could not be read (%s), so names cannot be looked up or checked." % (self.taxonomy_error or "unknown error"),
        }[self._index_state])

    # ------------------------------------------------------------------ type-ahead

    def _on_taxon_edited(self, text: str) -> None:
        self._hit = None
        self.hit_label.setText("")
        if text.strip():
            self.ensure_index()
        self._search_timer.start()

    def _run_search(self) -> None:
        text = self.taxon_edit.text()
        if self.index is None or not self.index.ready:
            return
        hits = self.index.search(text, limit=25)
        self._by_label = {h.label(): h for h in hits}
        self._completion_model.setStringList(list(self._by_label))
        if hits and self.taxon_edit.hasFocus():
            self._completer.setCompletionPrefix(text)
            self._completer.complete()

    def lookup(self, text: str) -> List[ft.TaxonHit]:
        """Search the taxonomy now (what typing does after a short pause); fills the completion list."""
        self.taxon_edit.setText(text)
        self._hit = None
        self._run_search()
        return list(self._by_label.values())

    def _on_completion(self, label: str) -> None:
        hit = self._by_label.get(label)
        if hit is not None:
            self.choose_hit(hit)

    def choose_hit(self, hit: ft.TaxonHit) -> None:
        self._hit = hit
        self.taxon_edit.setText(hit.label())
        lineage = ("  Lineage: %s" % hit.lineage) if hit.lineage else ""
        self.hit_label.setText("%s, rank %s, NCBI taxid %s.%s" % (hit.name, hit.rank, hit.taxid, lineage))

    def _on_taxon_enter(self) -> None:
        if self.index is None or not self.index.ready:
            return
        if self._hit is not None:
            self.add_current()
            return
        hit = self.index.resolve(self.taxon_edit.text())
        if hit is None:
            first = self.index.search(self.taxon_edit.text(), limit=1)
            hit = first[0] if first else None
        if hit is not None:
            self.choose_hit(hit)

    def add_current(self) -> List[int]:
        """Add the taxon typed in the box as a new row (name and taxid filled from the lookup). Returns the new row numbers."""
        text = self.taxon_edit.text().strip()
        if not text:
            self.note = "Type a taxon first."
            self._update_status()
            return []
        hit = self._hit if self._hit is not None and text in (self._hit.label(), self._hit.name, self._hit.matched) else self._by_label.get(text)
        if hit is None and self.index is not None and self.index.ready:
            hit = self.index.resolve(text)
        row = st.blank_row()
        if hit is not None:
            row[1], row[2] = hit.name, hit.taxid
        elif text.isdigit():
            row[2] = text
        else:
            row[1] = text
        added = self._model.add_rows([row])
        self.note = "Added %s." % (hit.name if hit is not None else text)
        if hit is None and self.index is not None and self.index.ready:
            self.note += " It was not found in the taxonomy: check the spelling."
        self.taxon_edit.clear()
        self._hit = None
        self.hit_label.setText("")
        self._fit_columns()
        self.table.scrollToBottom()
        self._update_status()
        return added

    # ================================================================== loading and pasting

    def load_dialog(self) -> None:
        start = self.folder_field.text() or os.getcwd()
        path, _ = QFileDialog.getOpenFileName(self, "Load a design table or manifest", start, FILE_FILTER)
        if path:
            self.load_file(path)

    def load_samples_manifest(self) -> bool:
        """Load the manifest the Samples page names (when there is one)."""
        path = _opt(self._state, MANIFEST_OPTION) if self._state is not None else ""
        return bool(path) and self.load_file(path)

    def _confirm_replace(self) -> bool:
        if not st.content_rows(self._model.sheet()):
            return True
        answer = QMessageBox.question(self, "Replace the table?", "The table already holds taxa. Replace them with the chosen file?",
                                      QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No, QMessageBox.StandardButton.No)
        return answer == QMessageBox.StandardButton.Yes

    def load_file(self, path: str, *, replace: Optional[bool] = None) -> bool:
        """Read a design table or a ground-truth manifest (any layout the engine reads) into the table.

        The table is replaced (after a question when it holds taxa; *replace* answers it in advance). Returns True when the
        file was read.
        """
        try:
            sheet, notes = st.read_table(path)
        except SheetError as exc:
            self.note = "%s. The Design table template button below writes the format this table reads." % str(exc).rstrip(".")
            self._update_status()
            return False
        if replace is None:
            replace = self._confirm_replace()
        if not replace:
            return False
        self.ensure_index()
        self._set_sheet(sheet)
        self.note = "Loaded %d taxa from %s. %s" % (len(st.content_rows(sheet)), path, " ".join(notes))
        if self.folder_field.text() == "":
            self.folder_field.set_path(os.path.dirname(os.path.abspath(os.path.expanduser(path))))
        self._update_status()
        return True

    def _set_sheet(self, sheet: Sheet) -> None:
        sheet.edited = True
        self._model.set_sheet(sheet)
        self._model.sheet().edited = True
        self._after_set()
        self._on_model_edited()

    def paste_rows(self, text: Optional[str] = None) -> int:
        """Append the rows of tab- or comma-separated text (the clipboard by default) to the table. With a header line the
        columns are matched by name; without one the cells are taken in the order name, taxid, group, accessions, read pairs,
        percent, damage, notes. Returns the number of rows added."""
        raw = QApplication.clipboard().text() if text is None else text
        try:
            sheet, notes = st.parse_text(raw)
        except SheetError as exc:
            self.note = str(exc)
            self._update_status()
            return 0
        rows = [r for r in sheet.rows if not st.row_is_blank(r)]
        if not rows:
            self.note = "Nothing to paste."
            self._update_status()
            return 0
        self.ensure_index()
        self._model.drop_empty_rows()
        self._model.add_rows(rows)
        self.note = "Pasted %d row%s. %s" % (len(rows), "" if len(rows) == 1 else "s", " ".join(notes))
        self._fit_columns()
        self._update_status()
        return len(rows)

    # ================================================================== editing

    def _on_model_edited(self) -> None:
        self.write_message = ""                     # the last write no longer describes the table
        self._sync_to_state()
        if self._owned and self.folder_field.text():
            self._autosave_timer.start()
        self._update_status()

    def _show_edit_message(self, text: str) -> None:
        self.edit_label.setText(text)

    def _update_edit_buttons(self) -> None:
        self.undo_button.setEnabled(self._model.can_undo())
        self.redo_button.setEnabled(self._model.can_redo())

    def undo(self) -> bool:
        done = self._model.undo()
        if done:
            self._show_edit_message("Undone")
        return done

    def redo(self) -> bool:
        done = self._model.redo()
        if done:
            self._show_edit_message("Redone")
        return done

    def add_row(self) -> List[int]:
        added = self._model.add_rows([st.blank_row()])
        if added:
            self.table.scrollToBottom()
            self.table.select_block(added[0], 1, 1, 1)
        return added

    def insert_row(self) -> List[int]:
        rows = self.table.selection_rows()
        added = self._model.insert_rows(rows[0] if rows else self._model.rowCount())
        if added and self._model.columnCount():
            self.table.select_block(added[0], 0, 1, self._model.columnCount())
        return added

    def delete_rows(self) -> int:
        return self._model.remove_rows(self.table.selection_rows())

    def clear_table(self, confirm: bool = True) -> bool:
        """Remove every row (one undo step brings them back). Asks first unless *confirm* is False."""
        if not self._model.sheet().rows:
            return False
        if confirm:
            answer = QMessageBox.question(self, "Clear the table?", "Remove every taxon from the table? Undo brings them back.",
                                          QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No, QMessageBox.StandardButton.No)
            if answer != QMessageBox.StandardButton.Yes:
                return False
        n = len(self._model.sheet().rows)
        self._model.remove_rows(list(range(n)))
        self.note = "Table cleared."
        self._update_status()
        return True

    def lookup_taxa(self) -> Tuple[int, int]:
        """Fill missing taxids (from a unique name match) and missing names (from the taxid). Returns (filled, unresolved)."""
        if self.index is None or not self.index.ready:
            self._lookup_after_load = True
            self.ensure_index()
            self.note = ("The taxonomy is not loaded yet; the lookup runs when it is." if self._index_state in ("loading", "waiting")
                         else "No NCBI taxonomy is available, so nothing can be looked up.")
            self._update_status()
            return 0, 0
        filled, unresolved = self._model.fill_from_taxonomy(self.index)
        self.note = "Filled %d value%s; %d row%s could not be resolved." % (
            filled, "" if filled == 1 else "s", unresolved, "" if unresolved == 1 else "s")
        self._fit_columns()
        self._update_status()
        return filled, unresolved

    def _fit_columns(self) -> None:
        auto_fit_columns(self.table, cap=300)

    def _after_set(self) -> None:
        self._fit_columns()
        self._model.revalidate()
        self._update_status()
        self._update_edit_buttons()

    # ================================================================== files

    def _on_folder_changed(self, _path: str) -> None:
        if self._loading:
            return
        self._owned = False                                     # the files are written again, into the new folder, on request
        self._sync_to_state()
        self._update_status()

    def problems(self) -> List[ft.Problem]:
        return st.validate(self._model.sheet(), index=self.index, libraries=self._model.libraries)

    def planned_paths(self) -> Tuple[str, str]:
        folder = self.folder_field.text().strip()
        if not folder:
            return "", ""
        chosen = self._chosen_paths()
        if chosen:
            return chosen
        name = getattr(self._state, "name", "") if self._state is not None else ""
        return st.default_paths(folder, name)

    def _chosen_paths(self) -> Optional[Tuple[str, str]]:
        """The manifest and design paths the user typed in Save as (while the folder is still that file's folder)."""
        typed = self._manifest_override
        folder = os.path.abspath(os.path.expanduser(self.folder_field.text().strip() or "."))
        if typed and os.path.dirname(typed) == folder:
            return st.paths_for_manifest(typed)
        return None

    def default_manifest_path(self) -> str:
        name = getattr(self._state, "name", "") if self._state is not None else ""
        folder = self.folder_field.text().strip() or os.getcwd()
        return st.default_paths(folder, name)[0]

    def ask_manifest_path(self, default: str) -> str:
        """The Save as dialog for the manifest ('' when cancelled); the design table is written next to it."""
        path, _filter = save_dialog(self, "Save the manifest as", default, "Manifest (*.csv);;All files (*)")
        return str(path or "")

    def write_files(self, *, quiet: bool = False, announce: bool = False) -> bool:
        """Write the manifest and the design table into the chosen folder and point the run at the manifest."""
        folder = os.path.expanduser(self.folder_field.text().strip())
        if not folder:
            self.write_message = "Choose a folder for the files first."
            self._update_status()
            return False
        sheet = self._model.sheet()
        if not st.content_rows(sheet):
            self.write_message = "The table is empty: add the simulated taxa first."
            self._update_status()
            return False
        if st.error_count(self.problems()):
            self.write_message = "Fix the errors in the table before writing the files."
            self._update_status()
            return False
        name = getattr(self._state, "name", "") if self._state is not None else ""
        try:
            result = st.write_files(sheet, folder, name, self._chosen_paths())
        except st.SimTableError as exc:
            self.write_message = str(exc)
            if not quiet:
                QMessageBox.warning(self, "Cannot write the files", str(exc))
            self._update_status()
            return False
        self.written = result
        self._owned = True
        self._model.mark_saved()
        meta_note = ""
        if self._state is not None:
            table = self._state_table(manifest=result["manifest"], design=result["design"])
            self._last_sig = self._signature(table)
            self._state.simulation = table
            self.emit_changed("simulation")
            if result["manifest"]:
                self._set_manifest_option(result["manifest"])
            if self._meta_needs_write():                        # before the grade-later file, which names the metadata file
                if not self.write_metadata(quiet=True):
                    meta_note = "; the metadata file was not written: %s" % self.meta_message
                elif self._meta_files.get("metadata"):
                    meta_note = "; the metadata is in %s" % self._meta_files["metadata"]
            self.command_file = ""
            if sg.is_blind(self._state):
                try:
                    self.command_file = sg.write_command_file(self._state, folder, getattr(self._state, "name", ""))
                except st.SimTableError as exc:
                    self.write_message = "The manifest was written, but the grade-later file was not: %s" % exc
                    self._update_grading_ui()
                    self._update_status()
                    return False
            self._update_grading_ui()
        self.write_message = "%s Wrote %s%s%s%s." % (
            GLYPH_OK, result["design"],
            (" and %s (%d accessions)" % (result["manifest"], result["manifest_rows"])) if result["manifest"]
            else "; no manifest, because no row has an accession",
            ("; the command that grades the blind run later is in %s" % self.command_file) if self.command_file else "", meta_note)
        self._update_status()
        if announce or not quiet:
            saved_notice.show_saved(self, [result["manifest"], result["design"], self.command_file], "Simulation files saved")
        return True

    def flush(self) -> bool:
        """Rewrite the files after an edit when this page wrote them. True when something was written."""
        if not self.folder_field.text():
            return False
        if self._owned and not st.error_count(self.problems()) and st.content_rows(self._model.sheet()):
            return self.write_files(quiet=True)                 # also writes the metadata file when it needs it
        if self._meta_owned and self._meta_needs_write():
            return self.write_metadata(quiet=True)
        return False

    def _needs_write(self) -> bool:
        sheet = self._model.sheet()
        if not st.content_rows(sheet):
            return False
        old = dict(self._state.simulation or {}) if self._state is not None else {}
        return not (self._owned and not sheet.edited and old.get("design_table"))

    def validatePage(self) -> bool:  # noqa: N802
        """Next. Errors in the table stop here. With a folder set, a table that is not yet in files is written silently (no
        question); with no folder, the user is asked to choose one, to go on without the files, or to stay."""
        if self._autosave_timer.isActive():
            self._autosave_timer.stop()
            self.flush()
        if st.error_count(self.problems()):
            self.write_message = "Fix the errors listed under the table, then continue."
            self._update_status()
            return False
        if not self._needs_write():
            if self.folder_field.text().strip() and self._meta_needs_write():
                return self.write_metadata(quiet=True)          # only the metadata form changed (or the table is empty)
            return True
        if self.folder_field.text().strip():
            return self.write_files(quiet=True)
        return self.confirm_unsaved()

    def flush_for_save(self) -> bool:
        """Called by the window just before it saves the run files (Save, Ctrl+S, Save and run): with a folder set and no errors,
        the manifest and the design table are written first, silently, so the saved run points at current files. True when files
        were written."""
        if self._state is None or not self.is_applicable(self._state):
            return False
        if self._autosave_timer.isActive():
            self._autosave_timer.stop()
        if not self.folder_field.text().strip():
            return False
        table_ok = bool(st.content_rows(self._model.sheet())) and not st.error_count(self.problems())
        if table_ok and (self._needs_write() or (sg.is_blind(self._state) and not os.path.isfile(self.command_file or ""))):
            return self.write_files(quiet=True)
        if self._meta_needs_write():
            return self.write_metadata(quiet=True)
        return False

    def confirm_unsaved(self) -> bool:
        """Ask what to do with a table that is not written to files. True: go on."""
        if not self.folder_field.text().strip():
            box = QMessageBox.question(
                self, "Simulation record not saved",
                "The simulated taxa are in the table but no files were written, so the run would not use them. Choose a folder "
                "and write them now?",
                QMessageBox.StandardButton.Save | QMessageBox.StandardButton.Discard | QMessageBox.StandardButton.Cancel,
                QMessageBox.StandardButton.Save)
            if box == QMessageBox.StandardButton.Cancel:
                return False
            if box == QMessageBox.StandardButton.Discard:
                return True
            chosen = self.ask_manifest_path(self.default_manifest_path())
            if not chosen:
                return False
            chosen = os.path.abspath(os.path.expanduser(chosen))
            self._manifest_override = chosen
            self.folder_field.set_path(os.path.dirname(chosen))
            ok = self.write_files(announce=True)
            if not ok:
                self._manifest_override = ""
            return ok
        box = QMessageBox.question(
            self, "Simulation record not saved",
            "The table has changes that are not written to files, so the run would not use them. Write them to %s now?"
            % self.folder_field.text(),
            QMessageBox.StandardButton.Save | QMessageBox.StandardButton.Discard | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Save)
        if box == QMessageBox.StandardButton.Cancel:
            return False
        if box == QMessageBox.StandardButton.Save:
            return self.write_files()
        return True

    # ================================================================== status

    def _update_status(self) -> None:
        sheet = self._model.sheet()
        lines: List[str] = []
        role = ""
        rows = st.content_rows(sheet)
        probs = self.problems() if rows else []
        errors = sum(1 for p in probs if p.severity == "error")
        warnings = len(probs) - errors
        if not rows:
            lines.append("No taxa yet. Add one above, paste rows from a spreadsheet, or load a design table or manifest.")
            role = "dim"
        else:
            lines.append("%s %s" % (GLYPH_ERROR if errors else GLYPH_OK, st.summarise(sheet)))
            if errors or warnings:
                lines.append("%s %s" % (GLYPH_WARNING, "; ".join(x for x in (
                    "%d error%s" % (errors, "" if errors == 1 else "s") if errors else "",
                    "%d to check" % warnings if warnings else "") if x)))
            if errors:
                role = "error"
        mpath, dpath = self.planned_paths()
        if mpath:
            self.paths_label.setText("Manifest: %s\nDesign table: %s" % (mpath, dpath))
        else:
            self.paths_label.setText("Choose a folder to see where the files go.")
        if rows and self._owned and self.folder_field.text():
            lines.append("The files are not rewritten while the table has errors." if errors
                         else "The files are rewritten as you edit the table.")
        elif rows:
            lines.append("%s The table is not written to files yet: use Write files so the run uses it." % GLYPH_WARNING)
        for extra in (self.note, self.write_message):
            if extra:
                lines.append(extra)
        self.totals_label.setText(st.summarise(sheet) if rows else "")
        self.status.setText("\n".join(lines))
        self.status.setProperty("role", role)
        repolish(self.status)
        global_notes = [p for p in probs if p.row is None]
        shown = [("%s row %d: %s" % (GLYPH_ERROR if p.severity == "error" else GLYPH_WARNING, p.row + 1, p.text))
                 for p in probs if p.row is not None]
        shown_all = [("%s %s" % (GLYPH_ERROR if p.severity == "error" else GLYPH_WARNING, p.text)) for p in global_notes] + shown
        self.issues_label.setText("\n".join(shown_all[:10] + (["... and %d more" % (len(shown_all) - 10)] if len(shown_all) > 10 else [])))
        self.message = "\n".join(lines)
        self.write_button.setEnabled(bool(rows))
        self.clear_button.setEnabled(bool(sheet.rows))
        self.samples_manifest_button.setVisible(bool(self._state is not None and _opt(self._state, MANIFEST_OPTION) and not rows))


def content_rows_of(sheet: Sheet) -> List[int]:
    return st.content_rows(sheet)
