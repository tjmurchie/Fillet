"""Samples page (design 6.3): the batch sheet table, the single-sample card and the classify inputs.

Sheet rules (the sheet itself is :class:`fillet.wizard.emit.Sheet`, all operations are in :mod:`fillet.wizard.sheetops`):

* a sheet that was only loaded is referenced by its path in the profile (``metadata``); the table is a view of it;
* as soon as a cell, a row or a column changes the sheet is *edited*: the window keeps it in ``window.sheet`` and the
  saved run files get a ``<name>.batch_metadata.tsv`` copy (the original file is never touched);
* every original column, its order, aliases such as ``age_years_bp`` and unknown columns survive; only the visible
  column set changes what is shown.

Reading, writing and checking files runs on the worker (:class:`~.workers.TaskRunner`), never on the GUI thread.
"""
from __future__ import annotations

import os
from typing import Any, Dict, List, Optional, Sequence, Tuple

from qtpy.QtCore import QModelIndex, Qt, QTimer, Signal
from qtpy.QtWidgets import (QCheckBox, QComboBox, QFileDialog, QFrame, QGridLayout, QGroupBox,
                            QHBoxLayout, QInputDialog, QLabel, QLineEdit, QMenu, QMessageBox, QPushButton, QToolButton,
                            QStackedWidget, QTabWidget, QVBoxLayout, QWidget)

from fillet.wizard import pagecore, sheetedit, sheetops
from fillet.wizard.emit import Sheet, SheetError, read_sheet

from .style import GLYPH_ERROR, GLYPH_OK, GLYPH_WARNING, SPACE_M, SPACE_S, SPACE_XS
from .widgets import saved_notice
from .widgets.flow_layout import FlowLayout
from .widgets.issue_list import IssueList, scrolled
from .widgets.metadata_view import FullMetadataView, MetadataDialog
from .widgets.path_field import PathField, PathListField
from .widgets.sample_table import SheetModel, make_table_view
from .widgets.scroll_page import WizardPageBase
from .widgets.template_bar import TemplateBar
from .workers import TaskRunner

SHEET_FILTER = "Batch sheets (*.tsv *.csv *.xlsx *.xlsm *.txt);;All files (*)"
FASTQ_FILTER = "Reads (*.fastq *.fq *.fastq.gz *.fq.gz *.fasta *.fa *.fna *.gz *.bam);;All files (*)"
#: grading settings that live on the Simulation page (Stage 1b); this page only clears and restores them with the simulation mark
MOVED_SIM_OPTIONS = ("simulation-nt-index", "simulation-min-resolution-fraction", "simulation-strict")
LOAD_DELAY_MS = 400
CHECK_DELAY_MS = 300
SLOW_LOAD_MS = 2000
LARGE_FILE_BYTES = 20_000_000
INPUT_TYPES = (
    ("paired", "Paired FASTQ (R1 and R2)"),
    ("single", "Single FASTQ"),
    ("bam", "BAM file"),
    ("fasta", "Pre-trimmed FASTA"),
)


class _ValueEdit(QLineEdit):
    """A line edit that signals ``applied`` on Enter or Ctrl+Enter."""

    applied = Signal()

    def keyPressEvent(self, event: Any) -> None:  # noqa: N802
        if event.key() in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
            self.applied.emit()
            event.accept()
            return
        super().keyPressEvent(event)


def _opt(state: Any, option_id: str) -> str:
    value = state.options.get(option_id)
    return "" if value in (None, False) else str(value)


class SamplesPage(WizardPageBase):
    PAGE_KEY = "samples"
    TITLE = "Samples"
    SUBTITLE = "Tell Fillet which libraries to analyse and load their sample metadata."
    STAGE = 0
    WORKFLOWS = ("batch", "metagenome", "classify")

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._state: Any = None
        self._loading = False
        self._workflow = "batch"
        self._tasks = TaskRunner(self)
        self._loaded_path: Optional[str] = None
        self._local_sheet_edited = False
        self.sheet_error = ""
        self.export_message = ""
        self._issues: List[Any] = []
        self._model = SheetModel(parent=self)
        self._model.edited.connect(self._on_model_edited)
        self._load_timer = QTimer(self)
        self._load_timer.setSingleShot(True)
        self._load_timer.setInterval(LOAD_DELAY_MS)
        self._load_timer.timeout.connect(self._load_now)
        self._check_timer = QTimer(self)
        self._check_timer.setSingleShot(True)
        self._check_timer.setInterval(CHECK_DELAY_MS)
        self._check_timer.timeout.connect(self._check_cell_paths)
        self._slow_timer = QTimer(self)
        self._slow_timer.setSingleShot(True)
        self._slow_timer.setInterval(SLOW_LOAD_MS)
        self._slow_timer.timeout.connect(self._on_slow_load)

        lay = self.content_layout()
        self._build_simulation(lay)          # first: always on screen, above the sheet
        self._build_batch(lay)
        self._build_metagenome(lay)
        self._build_classify(lay)
        self.add_stretch()
        self._model.set_column_set(self.column_set.currentText())
        self._apply_workflow("batch")

    # ================================================================== construction

    def _build_batch(self, lay: QVBoxLayout) -> None:
        self.batch_card = QWidget()
        box = QVBoxLayout(self.batch_card)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(SPACE_S)

        row = QHBoxLayout()
        row.setSpacing(SPACE_S)
        row.addWidget(QLabel("<b>Batch sheet</b>"))
        self.metadata_field = PathField("file", SHEET_FILTER, placeholder="path to batch_metadata.tsv, .csv or .xlsx")
        self.metadata_field.set_option_id("metadata")
        self.metadata_field.changed.connect(self._on_metadata_changed)
        row.addWidget(self.metadata_field, 1)
        box.addLayout(row)
        self.register_field("metadata", self.metadata_field)

        buttons = FlowLayout(v_spacing=SPACE_S)          # wraps to a second line instead of being cut off
        buttons.setSpacing(SPACE_S)
        self.load_button = QPushButton("Load metadata file...")
        self.load_button.setToolTip("Open an existing metadata file (TSV, CSV or XLSX) in the table and use it for this run; "
                                    "the file is only changed when you save")
        self.load_button.clicked.connect(self.load_metadata_dialog)
        self.newsheet_button = QToolButton()
        self.newsheet_button.setText("New sheet")
        self.newsheet_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.newsheet_button.setToolTip("Start an empty table with the standard Fillet metadata columns: Essential "
                                        "(what nearly every run needs), Ecology (adds age, site and coordinates) or Full (every column)")
        self.newsheet_menu = QMenu(self.newsheet_button)
        for kind, text in (("Essential", "Essential columns"), ("Ecology", "Essential and ecology columns"), ("Full", "Every Fillet column")):
            self.newsheet_menu.addAction(text, lambda _checked=False, k=kind: self.new_blank_sheet(k))
        self.newsheet_button.setMenu(self.newsheet_menu)
        self.import_button = QPushButton("Import...")
        self.import_button.setToolTip("Add the rows of another sheet (TSV, CSV or XLSX); the file itself is not changed")
        self.import_button.clicked.connect(self.import_dialog)
        self.export_button = QPushButton("Export...")
        self.export_button.setToolTip("Write the table to a TSV or XLSX file (never over the original)")
        self.export_button.clicked.connect(self.export_dialog)
        self.save_button = QPushButton("Save as metadata file...")
        self.save_button.setToolTip("Write the table to a TSV, CSV or XLSX file and make that file the metadata file of this run "
                                    "(it replaces the file when it already exists)")
        self.save_button.clicked.connect(self.save_metadata_dialog)
        for b in (self.load_button, self.import_button, self.export_button, self.save_button):
            b.setAutoDefault(False)
        for w in (self.load_button, self.newsheet_button, self.import_button, self.export_button, self.save_button):
            buttons.addWidget(w)
        buttons.addStretch(1)
        box.addLayout(buttons)

        self.template_bar = TemplateBar("metadata", profile_provider=lambda: getattr(self._state, "profile_path", "") or "",
                                        load_handler=self.set_metadata_path)
        box.addWidget(self.template_bar)

        self.sheet_status = QLabel("")
        self.sheet_status.setWordWrap(True)
        self.sheet_status.setTextFormat(Qt.TextFormat.PlainText)
        self.sheet_status.setAccessibleName("Sheet status")
        box.addWidget(self.sheet_status)

        # The sheet is shown in two tabs that share one Sheet: the compact library table and the full metadata workspace.
        self.sheet_tabs = QTabWidget()
        self.sheet_tabs.setAccessibleName("Sheet view")
        self.sheet_tabs.setDocumentMode(True)
        self.libraries_tab = QWidget()
        outer = box
        box = QVBoxLayout(self.libraries_tab)
        box.setContentsMargins(0, SPACE_S, 0, 0)
        box.setSpacing(SPACE_S)
        self._build_edit_toolbar(box)
        self._build_table_tools(box)          # row/column tools sit directly above the table, with the edit toolbar
        self._build_find_bar(box)

        self.table = make_table_view(self._model)
        self.table.setMinimumHeight(190)
        self.table.setTabKeyNavigation(False)         # Tab leaves the table (arrow keys move between cells)
        self.table.files_dropped.connect(self._on_files_dropped)
        self.table.path_cell_dropped.connect(self._on_path_dropped)
        self.register_field("sheet", self.table)
        self.table.message.connect(self._show_edit_message)
        self.table.find_requested.connect(self.show_find_bar)
        self.table.context_builder = self._build_context_menu
        header = self.table.horizontalHeader()
        header.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        header.customContextMenuRequested.connect(lambda pos: self._header_menu(pos, True))
        side = self.table.verticalHeader()
        side.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        side.customContextMenuRequested.connect(lambda pos: self._header_menu(pos, False))
        self._model.history_changed.connect(self._update_edit_buttons)
        self.table_stack = QStackedWidget()
        self.empty_state = self._build_empty_state()
        self.table_stack.addWidget(self.empty_state)
        self.table_stack.addWidget(self.table)
        box.addWidget(self.table_stack, 1)
        self._update_edit_buttons()
        self._build_sheet_tabs(outer)
        self._build_batch_tail(lay)

    def _build_table_tools(self, box: QVBoxLayout) -> None:
        tools = FlowLayout(v_spacing=SPACE_S)
        tools.setSpacing(SPACE_S)
        self.add_button = QPushButton("+ Add FASTQs...")
        self.add_button.setToolTip("Pick read files; R1/R2 are paired by name and the library id is guessed from the file name")
        self.add_button.clicked.connect(self.add_fastqs_dialog)
        self.remove_button = QPushButton("Remove")
        self.remove_button.setToolTip("Remove the selected rows from the table (the file on disk is not changed)")
        self.remove_button.clicked.connect(self.remove_selected_rows)
        self.fill_button = QToolButton()
        self.fill_button.setText("Fill column")
        self.fill_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.fill_button.setToolTip("Put one value into a column for the selected rows (all rows when none is selected)")
        self.fill_menu = QMenu(self.fill_button)
        self.fill_menu.aboutToShow.connect(self._fill_fill_menu)
        self.fill_button.setMenu(self.fill_menu)
        self.addcol_button = QToolButton()
        self.addcol_button.setText("Add column")
        self.addcol_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.addcol_button.setToolTip("Add a Fillet column the sheet does not have yet")
        self.addcol_menu = QMenu(self.addcol_button)
        self.addcol_menu.aboutToShow.connect(self._fill_addcol_menu)
        self.addcol_button.setMenu(self.addcol_menu)
        self.cell_button = QPushButton("Choose file for cell...")
        self.cell_button.setToolTip("Pick a file for the selected path cell")
        self.cell_button.clicked.connect(self.browse_cell)
        for b in (self.add_button, self.remove_button, self.cell_button):
            b.setAutoDefault(False)
        tools.addWidget(self.add_button)
        tools.addWidget(self.remove_button)
        tools.addWidget(self.fill_button)
        tools.addWidget(self.addcol_button)
        tools.addWidget(self.cell_button)
        cols_label = QLabel("Columns:")
        tools.addWidget(cols_label)
        self.column_set = QComboBox()
        self.column_set.addItems(list(sheetops.COLUMN_SETS))
        self.column_set.setAccessibleName("Column set")
        self.column_set.setToolTip("Essential, Ecology, Controls or every column of the sheet")
        self.column_set.currentTextChanged.connect(self._on_column_set)
        tools.addWidget(self.column_set)
        self.show_more_button = QPushButton("Show more columns")
        self.show_more_button.setAutoDefault(False)
        self.show_more_button.setToolTip("The table starts with the Essential columns only. Click to add the next group (Ecology, "
                                         "Controls, then every column). The Full metadata tab lists them all with help.")
        self.show_more_button.clicked.connect(self.show_more_columns)
        tools.addWidget(self.show_more_button)
        self.fullscreen_button = QPushButton("Fill this monitor (F11)")
        self.fullscreen_button.setCheckable(True)
        self.fullscreen_button.setAutoDefault(False)
        self.fullscreen_button.setToolTip("Make the wizard fill the monitor it is on. F11 or this button switches back.")
        self.fullscreen_button.clicked.connect(self.toggle_full_screen)
        tools.addWidget(self.fullscreen_button)
        tools.addStretch(1)
        box.addLayout(tools)
        from .widgets.metadata_view import legend_html
        self.cue_legend = QLabel(legend_html())
        self.cue_legend.setTextFormat(Qt.TextFormat.RichText)
        self.cue_legend.setWordWrap(True)
        self.cue_legend.setAccessibleName("Column colour legend (libraries)")
        box.addWidget(self.cue_legend)

    def _build_sheet_tabs(self, outer: QVBoxLayout) -> None:
        self.full_metadata = FullMetadataView(self._model, parent=self)
        self.full_metadata.jump_requested.connect(self._jump_to_plausibility)
        self.full_metadata.edited.connect(self._on_model_edited)
        self.full_metadata.popout_requested.connect(self.open_metadata_window)
        self.full_metadata.model().history_changed.connect(self._update_edit_buttons)
        self.sheet_tabs.addTab(self.libraries_tab, "Libraries")
        self.sheet_tabs.addTab(self.full_metadata, "Full metadata")
        self.sheet_tabs.setTabToolTip(0, "The library table: the compact columns needed to start a run (Essential, Ecology, Controls or all).")
        self.sheet_tabs.setTabToolTip(1, "Every metadata column of the sheet in a large table, with column help and a summary of what the "
                                         "plausibility step can use. It shows the same sheet: edits appear in both tabs.")
        self.sheet_tabs.tabBar().setToolTip("Switch between the library table and the full metadata of the same sheet.")
        self.sheet_tabs.currentChanged.connect(self._on_sheet_tab)
        outer.addWidget(self.sheet_tabs, 1)

        self.problems_title = QLabel("")
        self.problems_title.setProperty("role", "cardTitle")
        self.problems_title.setVisible(False)
        outer.addWidget(self.problems_title)
        self.issue_list = IssueList()               # every problem, scrollable; each row jumps to its cell
        self.issue_list.button_text = "Go to cell"
        self.issue_list.go_to.connect(self._on_problem_go_to)
        self.problems_area = scrolled(self.issue_list, 220)
        self.problems_area.setAccessibleName("Problems in this sheet")
        self.problems_area.setMinimumHeight(110)
        outer.addWidget(self.problems_area)

    def _build_batch_tail(self, lay: QVBoxLayout) -> None:
        lay.addWidget(self.batch_card, 1)

    def _build_edit_toolbar(self, box: QVBoxLayout) -> None:
        bar = FlowLayout(v_spacing=SPACE_S)
        bar.setSpacing(SPACE_S)

        def button(text: str, tip: str, slot: Any, layout: Any = None) -> QPushButton:
            b = QPushButton(text)
            b.setToolTip(tip)
            b.setAutoDefault(False)
            b.clicked.connect(lambda _checked=False: slot())
            (layout if layout is not None else bar).addWidget(b)
            return b

        self.undo_button = button("Undo", "Undo the last change to the table (Ctrl+Z)", self.undo)
        self.redo_button = button("Redo", "Redo the change you undid (Ctrl+Y or Ctrl+Shift+Z)", self.redo)
        self.copy_button = button("Copy", "Copy the selected cells as tab-separated text that Excel and other spreadsheets can paste (Ctrl+C)",
                                  self.copy_cells)
        self.paste_button = button("Paste", "Paste copied cells with their top-left cell at the selected cell; rows are added "
                                            "when the block runs past the last row (Ctrl+V)", self.paste_cells)
        self.insert_row_button = button("Insert row", "Insert an empty row above the selected row, or at the end when nothing is selected",
                                        self.insert_row)
        self.insert_col_button = button("Insert column...", "Insert an empty column before the selected column and name it",
                                        self.insert_column_dialog)
        self.delete_col_button = button("Delete column", "Delete the selected columns from the table (Undo brings them back)",
                                        self.delete_selected_columns)
        self.rename_col_button = button("Rename column...", "Rename the column of the selected cell (the new name must not repeat another column)",
                                        self.rename_column_dialog)
        self.sort_button = QToolButton()
        self.sort_button.setText("Sort")
        self.sort_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.sort_button.setToolTip("Sort the rows by the column of the selected cell; numbers sort by value, text by name, "
                                    "equal values keep their order and blank cells go last")
        self.sort_menu = QMenu(self.sort_button)
        self.sort_menu.addAction("Ascending", lambda _c=False: self.sort_column(descending=False))
        self.sort_menu.addAction("Descending", lambda _c=False: self.sort_column(descending=True))
        self.sort_button.setMenu(self.sort_menu)
        bar.addWidget(self.sort_button)
        self.fillmode_button = QToolButton()
        self.fillmode_button.setText("Fill")
        self.fillmode_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.fillmode_button.setToolTip("Fill selected cells from the first row or column of the selection: down (Ctrl+D), right (Ctrl+R) "
                                        "or as a series (Ctrl+Shift+D: the first two cells set the step, e.g. 15000, 14000, then the cells below follow)")
        self.fillmode_menu = QMenu(self.fillmode_button)
        self.fillmode_menu.addAction("Fill down\tCtrl+D", lambda _c=False: self.table.fill_down())
        self.fillmode_menu.addAction("Fill right\tCtrl+R", lambda _c=False: self.table.fill_right())
        self.fillmode_menu.addAction("Fill series\tCtrl+Shift+D", lambda _c=False: self.table.fill_series())
        self.fillmode_button.setMenu(self.fillmode_menu)
        bar.addWidget(self.fillmode_button)
        self.find_button = button("Find...", "Find and replace text in the table (Ctrl+F)", self.show_find_bar)
        bar.addStretch(1)
        box.addLayout(bar)

        line = QHBoxLayout()
        line.setSpacing(SPACE_S)
        line.addWidget(QLabel("Set selected cells to:"))
        self.value_edit = _ValueEdit()
        self.value_edit.setPlaceholderText("type a value, then Apply or Ctrl+Enter")
        self.value_edit.setAccessibleName("Value for the selected cells")
        self.value_edit.setToolTip("The text to put into every selected cell; press Ctrl+Enter or Apply")
        self.value_edit.applied.connect(self.apply_value_to_selection)
        line.addWidget(self.value_edit, 1)
        self.apply_button = button("Apply", "Put the typed value into every selected cell (Ctrl+Enter in the box)",
                                   self.apply_value_to_selection, line)
        self.edit_label = QLabel("")
        self.edit_label.setProperty("role", "dim")
        self.edit_label.setAccessibleName("Edit message")
        line.addWidget(self.edit_label)
        box.addLayout(line)

    def _build_find_bar(self, box: QVBoxLayout) -> None:
        self.find_bar = QWidget()
        row = QHBoxLayout(self.find_bar)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(SPACE_S)
        self.find_edit = QLineEdit()
        self.find_edit.setPlaceholderText("find")
        self.find_edit.setAccessibleName("Find text")
        self.find_edit.setToolTip("Text to look for in the visible columns (Enter finds the next match)")
        self.find_edit.returnPressed.connect(self.find_next)
        self.replace_edit = QLineEdit()
        self.replace_edit.setPlaceholderText("replace with")
        self.replace_edit.setAccessibleName("Replacement text")
        self.replace_edit.setToolTip("Text that replaces each match")
        self.find_case = QCheckBox("Match case")
        self.find_case.setToolTip("Only match the same upper and lower case")
        self.find_whole = QCheckBox("Whole cell")
        self.find_whole.setToolTip("Only match cells that contain exactly the text")
        self.find_regex = QCheckBox("Pattern")
        self.find_regex.setToolTip("Treat the find text as a regular expression")
        row.addWidget(self.find_edit, 1)
        row.addWidget(self.replace_edit, 1)
        for w in (self.find_case, self.find_whole, self.find_regex):
            row.addWidget(w)
        for text, tip, slot in (("Find next", "Select the next matching cell (Enter)", self.find_next),
                                ("Replace", "Replace the match in the selected cell and move to the next one", self.replace_current),
                                ("Replace all", "Replace every match in the table (Undo restores them)", self.replace_all),
                                ("Close", "Hide the find bar", lambda: self.find_bar.setVisible(False))):
            b = QPushButton(text)
            b.setToolTip(tip)
            b.setAutoDefault(False)
            b.clicked.connect(lambda _checked=False, s=slot: s())
            row.addWidget(b)
        self.find_label = QLabel("")
        self.find_label.setProperty("role", "dim")
        self.find_label.setAccessibleName("Find result")
        row.addWidget(self.find_label)
        self.find_bar.setVisible(False)
        box.addWidget(self.find_bar)

    def _build_metagenome(self, lay: QVBoxLayout) -> None:
        self.meta_card = QGroupBox("Sample")
        grid = QGridLayout(self.meta_card)
        grid.setHorizontalSpacing(SPACE_M)
        grid.setVerticalSpacing(SPACE_S)
        r = 0
        grid.addWidget(QLabel("Sample id"), r, 0)
        self.sample_id = QLineEdit()
        self.sample_id.setPlaceholderText("a short name for the output files")
        self.sample_id.setProperty("option_id", "sample-id")
        self.sample_id.textEdited.connect(lambda t: self._set_option("sample-id", t.strip()))
        grid.addWidget(self.sample_id, r, 1)
        self.register_field("sample-id", self.sample_id)
        r += 1
        self.input_type_label = QLabel("Input type")
        grid.addWidget(self.input_type_label, r, 0)
        self.input_type = QComboBox()
        for key, text in INPUT_TYPES:
            self.input_type.addItem(text, key)
        self.input_type.setAccessibleName("Input type")
        self.input_type.currentIndexChanged.connect(self._on_input_type)
        grid.addWidget(self.input_type, r, 1)
        self._meta_inputs: Dict[str, Tuple[QLabel, PathField]] = {}
        for oid, label, filt in (("fastq-r1", "R1 FASTQ", FASTQ_FILTER), ("fastq-r2", "R2 FASTQ", FASTQ_FILTER),
                                 ("bam", "BAM file", "BAM (*.bam);;All files (*)"),
                                 ("query", "Pre-trimmed FASTA", FASTQ_FILTER), ("maf", "Alignment (MAF) file", "MAF (*.maf *.maf.gz *.gz);;All files (*)")):
            r += 1
            lab = QLabel(label)
            fld = PathField("file", filt, placeholder="path to the %s" % label.lower())
            fld.set_option_id(oid)
            fld.changed.connect(lambda text, o=oid: self._set_option(o, text))
            grid.addWidget(lab, r, 0)
            grid.addWidget(fld, r, 1)
            self._meta_inputs[oid] = (lab, fld)
            self.register_field(oid, fld)
        r += 1
        self.platform_label = QLabel("Platform")
        grid.addWidget(self.platform_label, r, 0)
        self.platform = QComboBox()
        self.platform.setEditable(True)
        self.platform.addItem("")
        from fillet import batchmeta
        self.platform.addItems(list(batchmeta.PLATFORMS))
        self.platform.setProperty("option_id", "platform")
        self.platform.setAccessibleName("Platform")
        self.platform.currentTextChanged.connect(lambda t: self._set_option("platform", t.strip()))
        grid.addWidget(self.platform, r, 1)
        self.register_field("platform", self.platform)
        r += 1
        self.polyg = QCheckBox("Trim poly-G tails (NextSeq, NovaSeq, iSeq)")
        self.polyg.setToolTip("For two-colour chemistries, where no signal is read as a run of G")
        self.polyg.setProperty("option_id", "poly-g-trim")
        self.polyg.toggled.connect(lambda on: self._set_option("poly-g-trim", bool(on)))
        grid.addWidget(self.polyg, r, 1)
        self.register_field("poly-g-trim", self.polyg)
        r += 1
        self.udg_note = QLabel("UDG treatment is recorded per library in a batch sheet. `fillet metagenome` has no flag for it, "
                               "so a single sample is scored as untreated; use a batch with one row to record it.")
        self.udg_note.setWordWrap(True)
        self.udg_note.setProperty("role", "dim")
        grid.addWidget(self.udg_note, r, 0, 1, 2)
        grid.setColumnStretch(1, 1)
        lay.addWidget(self.meta_card)

    def _build_classify(self, lay: QVBoxLayout) -> None:
        self.classify_card = QGroupBox("Alignment files")
        grid = QGridLayout(self.classify_card)
        grid.setHorizontalSpacing(SPACE_M)
        grid.setVerticalSpacing(SPACE_S)
        grid.addWidget(QLabel("Alignment files"), 0, 0, Qt.AlignmentFlag.AlignTop)
        self.input_list = PathListField("Tabular alignments (*.tsv *.txt *.tab *.blast *.m8 *.gz);;All files (*)", caption="Add alignment files")
        self.input_list.set_option_id("input")
        self.input_list.changed.connect(lambda paths: self._set_option("input", list(paths)))
        grid.addWidget(self.input_list, 0, 1)
        self.register_field("input", self.input_list)
        grid.addWidget(QLabel("Read files (FASTA)"), 1, 0, Qt.AlignmentFlag.AlignTop)
        self.query_list = PathListField(FASTQ_FILTER, caption="Add query FASTA files")
        self.query_list.set_option_id("query-fasta")
        self.query_list.changed.connect(lambda paths: self._set_option("query-fasta", list(paths)))
        grid.addWidget(self.query_list, 1, 1)
        self.register_field("query-fasta", self.query_list)
        grid.addWidget(QLabel("Columns"), 2, 0)
        self.columns_edit = QLineEdit()
        self.columns_edit.setPlaceholderText("only if the files are not in the standard column order")
        self.columns_edit.setProperty("option_id", "columns")
        self.columns_edit.textEdited.connect(lambda t: self._set_option("columns", t.strip()))
        grid.addWidget(self.columns_edit, 2, 1)
        self.register_field("columns", self.columns_edit)
        grid.addWidget(QLabel("Sample id"), 3, 0)
        self.classify_sample_id = QLineEdit()
        self.classify_sample_id.setPlaceholderText("defaults to the first file's name")
        self.classify_sample_id.setProperty("option_id", "sample-id")
        self.classify_sample_id.textEdited.connect(lambda t: self._set_option("sample-id", t.strip()))
        grid.addWidget(self.classify_sample_id, 3, 1)
        grid.setColumnStretch(1, 1)
        lay.addWidget(self.classify_card)

    def _build_simulation(self, lay: QVBoxLayout) -> None:
        """The simulated-data mark, at the TOP of the page in every workflow (never under the table, where it could not be found).
        Ticking it adds the Simulation step after this one and shows the two file pickers right here."""
        self.sim_card = QFrame()
        self.sim_card.setObjectName("simCard")
        self.sim_card.setFrameShape(QFrame.Shape.StyledPanel)
        card = QVBoxLayout(self.sim_card)
        card.setContentsMargins(SPACE_M, SPACE_S, SPACE_M, SPACE_S)
        card.setSpacing(SPACE_S)
        self.sim_check = QCheckBox("This is a simulated dataset with known ground truth")
        self.sim_check.setProperty("option_id", "simulation")
        self.sim_check.setToolTip("Tick this when the reads were simulated and you know which organisms they came from. A Simulation step "
                                  "is added after this one so Fillet can grade its calls against the truth.")
        self.sim_check.toggled.connect(self._on_simulation_toggled)
        self.register_field("simulation", self.sim_check)
        card.addWidget(self.sim_check)
        self.sim_info = QLabel("Ticking this adds a Simulation step after Samples, where you list what was simulated and choose how to grade. "
                               "The two files below are optional here: you can also build them on that step.")
        self.sim_info.setWordWrap(True)
        self.sim_info.setTextFormat(Qt.TextFormat.PlainText)
        self.sim_info.setProperty("role", "dim")
        self.sim_info.setAccessibleName("Simulation mark note")
        card.addWidget(self.sim_info)
        self.sim_box = QFrame()
        grid = QGridLayout(self.sim_box)
        grid.setContentsMargins(SPACE_M * 2, 0, 0, 0)
        grid.setHorizontalSpacing(SPACE_M)
        grid.setVerticalSpacing(2)
        self._sim_fields: Dict[str, PathField] = {}
        self._sim_status: Dict[str, Any] = {}
        self.sim_template_buttons: Dict[str, QPushButton] = {}
        from .widgets import sim_files
        r = 0
        for oid, label, kind in (("simulation-ground-truth-manifest", "Ground-truth manifest", sim_files.tpl.MANIFEST),
                                 ("simulation-metadata", "Simulation metadata", sim_files.tpl.METADATA)):
            fld = PathField("file", "All files (*)")
            fld.set_option_id(oid)
            fld.changed.connect(lambda text, o=oid: self._set_option(o, text))
            fld.changed.connect(lambda text, o=oid: self._refresh_sim_status(o))
            grid.addWidget(QLabel(label), r, 0)
            grid.addWidget(fld, r, 1)
            button = sim_files.template_button(self, kind, lambda path, o=oid: self._on_sim_template_made(o, path),
                                               lambda: self._sim_start_dir())
            button.setText("Create %s template..." % kind)
            self.sim_template_buttons[oid] = button
            status = sim_files.FileStatus(kind)
            self._sim_status[oid] = status
            grid.addWidget(status, r + 1, 1)
            self._sim_fields[oid] = fld
            self.register_field(oid, fld)
            r += 2
        buttons = FlowLayout(v_spacing=SPACE_S)          # wraps instead of widening the page
        buttons.setSpacing(SPACE_S)
        for b in self.sim_template_buttons.values():
            buttons.addWidget(b)
        self.sim_format_help_button = sim_files.format_help_button(self)
        buttons.addWidget(self.sim_format_help_button)
        grid.addLayout(buttons, r, 0, 1, 2)
        r += 1
        self.sim_template_note = QLabel("")
        self.sim_template_note.setWordWrap(True)
        self.sim_template_note.setTextFormat(Qt.TextFormat.PlainText)
        self.sim_template_note.setProperty("role", "dim")
        self.sim_template_note.setAccessibleName("Simulation template note")
        grid.addWidget(self.sim_template_note, r, 0, 1, 2)
        r += 1
        self.sim_more_note = QLabel("The NT accession index, the minimum resolution fraction and strict mode, and the grading "
                                    "choice (at the end of the run or later), are on the Simulation step that follows this one.")
        self.sim_more_note.setWordWrap(True)
        self.sim_more_note.setProperty("role", "dim")
        grid.addWidget(self.sim_more_note, r, 0, 1, 2)
        grid.setColumnStretch(1, 1)
        self._sim_memory: Dict[str, Any] = {}          # grading settings kept while the mark is off, brought back when it is on again
        self.sim_box.setVisible(False)
        card.addWidget(self.sim_box)
        lay.addWidget(self.sim_card)

    def _sim_start_dir(self) -> str:
        for oid in self._sim_fields:
            text = self._sim_fields[oid].text()
            if text and os.path.isdir(os.path.dirname(os.path.expanduser(text))):
                return os.path.dirname(os.path.expanduser(text))
        w = self._window()
        folder = getattr(w, "save_folder", None) if w is not None else None
        return folder or ""

    def _refresh_sim_status(self, oid: str) -> None:
        status = self._sim_status.get(oid)
        if status is not None:
            status.refresh(self._sim_fields[oid].text())

    def _on_sim_template_made(self, oid: str, path: str) -> None:
        """A template was written. It is NOT chosen for the run (its rows are examples): say where it is and what to do next."""
        extra = " A README beside it explains the columns." if oid == "simulation-ground-truth-manifest" else ""
        self.sim_template_note.setText("Template written to %s.%s Edit it, then choose it above with Browse." % (path, extra))

    # ================================================================== state plumbing

    def _set_option(self, option_id: str, value: Any) -> None:
        if self._loading or self._state is None:
            return
        try:
            if isinstance(value, str) and not value:
                value = None
            if isinstance(value, list) and not value:
                value = None
            self._state.set_option(option_id, value)
        except KeyError:
            return
        self.emit_changed("inputs")

    def _window(self) -> Any:
        w = self.wizard()
        return w if w is not None and hasattr(w, "sheet") else None

    def _set_window_sheet(self, sheet: Optional[Sheet]) -> None:
        w = self._window()
        if w is not None:
            w.sheet = sheet

    def edited_sheet(self) -> Optional[Sheet]:
        """The in-memory sheet when it was edited (what the window must hand to the emitter), else None."""
        sheet = self._model.sheet()
        return sheet if sheet.edited and (sheet.columns or sheet.rows) else None

    def model(self) -> SheetModel:
        return self._model

    def _apply_workflow(self, workflow: str) -> None:
        self._workflow = workflow
        meta = workflow == "metagenome"
        reclass = meta and self._state is not None and self._state.options.get("from-stage") == "classify"
        self.batch_card.setVisible(workflow == "batch")
        self.meta_card.setVisible(meta)
        self.classify_card.setVisible(workflow == "classify")
        self.meta_card.setTitle("Reclassify an existing metagenome output" if reclass else "Sample")
        self.input_type.setVisible(meta and not reclass)
        self.input_type_label.setVisible(meta and not reclass)
        self.platform.setVisible(meta and not reclass)
        self.platform_label.setVisible(meta and not reclass)
        self.polyg.setVisible(meta and not reclass)
        self.udg_note.setVisible(meta and not reclass)
        kind = self.input_type.currentData() if meta and not reclass else None
        shown = {"fastq-r1": kind in ("paired", "single"), "fastq-r2": kind == "paired", "bam": kind == "bam",
                 "query": kind == "fasta", "maf": reclass}
        for oid, (lab, fld) in self._meta_inputs.items():
            lab.setVisible(bool(meta and shown[oid]))
            fld.setVisible(bool(meta and shown[oid]))

    def _infer_input_type(self, state: Any) -> str:
        if state.options.get("bam"):
            return "bam"
        if state.options.get("query"):
            return "fasta"
        if state.options.get("fastq-r2"):
            return "paired"
        if state.options.get("fastq-r1"):
            return "single"
        return "paired"

    def set_state(self, state: Any) -> None:
        self._state = state
        self._loading = True
        try:
            wf = state.workflow
            if wf == "metagenome":
                self.input_type.setCurrentIndex(max(0, self.input_type.findData(self._infer_input_type(state))))
            self._apply_workflow(wf)
            self.sample_id.setText(_opt(state, "sample-id"))
            self.classify_sample_id.setText(_opt(state, "sample-id"))
            for oid, (_lab, fld) in self._meta_inputs.items():
                fld.set_path(_opt(state, oid))
            self.platform.setCurrentText(_opt(state, "platform"))
            self.polyg.setChecked(bool(state.options.get("poly-g-trim")))
            self.input_list.set_paths(state.options.get("input") or [])
            self.query_list.set_paths(state.options.get("query-fasta") or [])
            self.columns_edit.setText(_opt(state, "columns"))
            sim = bool(state.options.get("simulation"))
            self.sim_check.setChecked(sim)
            self.sim_box.setVisible(sim)
            if sim:
                for oid, fld in self._sim_fields.items():
                    fld.set_path(_opt(state, oid))
                    self._refresh_sim_status(oid)
            if wf == "batch":
                self._sync_sheet(state)
        finally:
            self._loading = False

    def get_state(self, state: Any) -> None:
        """Everything is written as it is edited; this only hands the edited sheet to the window."""
        self._state = state
        if state.workflow == "batch":
            sheet = self.edited_sheet()
            if sheet is not None:
                self._set_window_sheet(sheet)

    # ================================================================== the batch sheet

    def _sync_sheet(self, state: Any) -> None:
        path = _opt(state, "metadata")
        self.metadata_field.set_path(path)
        win = self._window()
        win_sheet = getattr(win, "sheet", None) if win is not None else None
        if win_sheet is not None and getattr(win_sheet, "edited", False):
            if self._model.sheet() is not win_sheet:
                self._model.set_sheet(win_sheet)
                self._loaded_path = path
                self._after_sheet_set()
            return
        if self.edited_sheet() is not None and self._model.sheet() is not win_sheet:
            return                      # a sheet edited here stays; the window learns of it through get_state
        if path != self._loaded_path:
            self._load_path(path)

    def _load_path(self, path: str) -> None:
        self._loaded_path = path
        self._load_timer.stop()
        if not path:
            self._model.set_sheet(None)
            self.sheet_error = ""
            self._set_window_sheet(None)
            self._update_status()
            return
        self.sheet_status.setText("reading the sheet ...")
        self.sheet_status.setProperty("role", "dim")
        real = os.path.expanduser(path)
        try:
            size = os.path.getsize(real)
        except OSError:
            size = 0
        if size >= LARGE_FILE_BYTES:
            self.sheet_status.setText("%s reading a large sheet file (%.0f MB); this can take a while ..." % (GLYPH_WARNING, size / 1e6))
        self._slow_timer.start()
        self._tasks.submit("sheet", lambda: read_sheet(real), lambda result, error: self._on_sheet_read(path, result, error))

    def _on_slow_load(self) -> None:
        if self.sheet_status.text().startswith("reading the sheet"):
            self.sheet_status.setText("%s still reading the sheet: a large file or a slow disk. The rest of the wizard stays usable." % GLYPH_WARNING)

    def _load_now(self) -> None:
        path = self.metadata_field.text()
        if path == self._loaded_path:
            return
        if path and not self._confirm_discard_edits():
            previous = self._loaded_path or ""
            self.metadata_field.set_path(previous)
            if self._state is not None:
                self._state.set_option("metadata", previous or None)
            return
        self._load_path(path)

    def _on_sheet_read(self, path: str, sheet: Any, error: Optional[str]) -> None:
        if path != self._loaded_path:
            return
        self._slow_timer.stop()
        if error is not None or sheet is None:
            self.sheet_error = error or "the sheet could not be read"
            self._model.set_sheet(None)
        else:
            self.sheet_error = ""
            self._model.set_sheet(sheet)
        self._set_window_sheet(None)
        self._after_sheet_set()

    def _after_sheet_set(self, notify: bool = False) -> None:
        """Refresh the view after the sheet was replaced; only a user-made replacement (template) tells the window."""
        self._fit_columns()
        self._update_status()
        self._check_timer.start()
        if notify:
            self.emit_changed("sheet")

    def _fit_columns(self) -> None:
        """Wide enough for the header (with its help button), the content and the longest dropdown choice."""
        from .style import auto_fit_columns
        auto_fit_columns(self.table)

    def toggle_full_screen(self, _checked: bool = False) -> None:
        wiz = self.wizard()
        if wiz is not None and hasattr(wiz, "toggle_full_screen"):
            self.sync_full_screen(bool(wiz.toggle_full_screen()))
        else:
            self.sync_full_screen(False)
            self._show_edit_message("Fill this monitor needs the wizard window; this page is not inside one.")

    def sync_full_screen(self, on: bool) -> None:
        """Keep the Fill this monitor button in step with the real window state (called by the window on every state change)."""
        b = self.fullscreen_button
        if b.isChecked() != bool(on):
            b.blockSignals(True)
            b.setChecked(bool(on))
            b.blockSignals(False)

    def show_full_screen_note(self, text: str) -> None:
        self._show_edit_message(text)

    def show_more_columns(self) -> None:
        """Step the column set one group wider (Essential, Ecology, Controls, All)."""
        sets = list(sheetops.COLUMN_SETS)
        i = sets.index(self.column_set.currentText()) if self.column_set.currentText() in sets else 0
        self.column_set.setCurrentText(sets[min(i + 1, len(sets) - 1)])

    def _update_show_more(self) -> None:
        last = self.column_set.currentText() == sheetops.COLUMN_SETS[-1]
        self.show_more_button.setEnabled(not last)
        self.show_more_button.setText("All columns shown" if last else "Show more columns")

    def _update_status(self) -> None:
        sheet = self._model.sheet()
        if self.sheet_error:
            self.sheet_status.setText("%s %s" % (GLYPH_ERROR, self.sheet_error))
            self.sheet_status.setProperty("role", "error")
        elif not sheet.columns:
            self.sheet_status.setText("No sheet yet: choose a file, start from the template, or add FASTQ files.")
            self.sheet_status.setProperty("role", "dim")
        else:
            run_name = (getattr(self._state, "name", "") or "").strip() or "the run name"
            edited = ("edited here; saved with the run files as %s.batch_metadata.tsv" % run_name
                      if sheet.edited else "the file is used as it is")
            errors, warnings = self._model.local_problem_count()
            notes = self._model.header_problems()
            n_lib = len(sheetops.loaded_row_map(sheet))
            report_errors = sum(1 for i in self._issues if i.severity == "error")
            report_warnings = sum(1 for i in self._issues if i.severity == "warning")
            if errors:
                notes.append("%d cell%s with errors" % (errors, "" if errors == 1 else "s"))
            if warnings:
                notes.append("%d cell%s to check" % (warnings, "" if warnings == 1 else "s"))
            if self._model.is_large():
                notes.append("large sheet (%d rows): editing keeps a short undo history and checks may take a moment" % len(sheet.rows))
            # The tick means "at least one library and nothing wrong"; any error shows a cross, any warning a !.
            if errors or report_errors or any("error" in n for n in notes):
                glyph, role = GLYPH_ERROR, "error"
            elif warnings or report_warnings or notes:
                glyph, role = GLYPH_WARNING, "warn"
            elif n_lib == 0:
                glyph, role = "·", "dim"                  # nothing to judge yet
            else:
                glyph, role = GLYPH_OK, ""
            problems = ("     %s %s" % (GLYPH_WARNING, "; ".join(notes))) if notes else ""
            self.sheet_status.setText("%s %s     (%s)%s" % (glyph, sheetops.summarise(sheet), edited, problems))
            self.sheet_status.setProperty("role", role)
        from .style import repolish
        repolish(self.sheet_status)
        # With no sheet the empty-state panel says it; the status line would repeat it above the fold.
        self.sheet_status.setVisible(bool(sheet.columns) or bool(self.sheet_error))
        self.export_button.setEnabled(bool(sheet.columns))
        self.save_button.setEnabled(bool(sheet.columns))
        self.remove_button.setEnabled(bool(sheet.rows))
        self._update_edit_buttons()

    def _on_metadata_changed(self, path: str) -> None:
        if self._loading or self._state is None:
            return
        self._state.set_option("metadata", path or None)
        self._load_timer.start()
        self.emit_changed("inputs")

    def _confirm_discard_edits(self) -> bool:
        if self.edited_sheet() is None or not self._model.sheet().rows:
            return True
        answer = QMessageBox.question(self, "Replace the table?",
                                      "The table has edits that are not saved anywhere else. Replace it with the chosen sheet?",
                                      QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                                      QMessageBox.StandardButton.No)
        return answer == QMessageBox.StandardButton.Yes

    def set_metadata_path(self, path: str) -> None:
        """Programmatic equivalent of typing a path into the batch-sheet field (loads it after a confirmation when needed)."""
        if self._state is None:
            return
        if path and not self._confirm_discard_edits():
            self.metadata_field.set_path(_opt(self._state, "metadata"))
            return
        self._model.sheet().edited = False
        self._set_window_sheet(None)
        self.metadata_field.set_path(path)
        self._state.set_option("metadata", path or None)
        self._load_path(path)
        self.emit_changed("inputs")

    # ------------------------------------------------------------------ edits

    def _on_model_edited(self) -> None:
        sheet = self._model.sheet()
        self._set_window_sheet(sheet if sheet.edited else None)
        self._update_status()
        self._check_timer.start()
        self.emit_changed("sheet")

    def _on_sheet_tab(self, _index: int) -> None:
        self.full_metadata.strip.schedule(self._model.is_large())

    def show_full_metadata(self) -> None:
        """Switch to the full metadata tab."""
        self.sheet_tabs.setCurrentWidget(self.full_metadata)

    def _jump_to_plausibility(self) -> bool:
        win = self.wizard()
        if win is None or not hasattr(win, "jump_to"):
            return False
        from .window import KEY_TO_ID
        return bool(win.jump_to(KEY_TO_ID["plausibility"]))

    def open_metadata_window(self) -> MetadataDialog:
        """Show the full sheet in a resizable window of its own; a second call brings the same window forward."""
        dlg = getattr(self, "metadata_dialog", None)
        if dlg is None:
            dlg = MetadataDialog(self._model, parent=self.window() if self.window() is not self else self)
            dlg.edited.connect(self._on_model_edited)
            dlg.view.model().history_changed.connect(self._update_edit_buttons)
            dlg.jump_requested.connect(lambda: (dlg.close(), self._jump_to_plausibility()))
            self.metadata_dialog = dlg
        dlg.show()
        dlg.raise_()
        dlg.activateWindow()
        return dlg

    def _on_column_set(self, name: str) -> None:
        self._model.set_column_set(name)
        self._fit_columns()
        self._update_show_more()

    def selected_rows(self) -> List[int]:
        sel = self.table.selectionModel()
        return sorted({i.row() for i in sel.selectedIndexes()}) if sel is not None else []

    def _ensure_sheet(self) -> Sheet:
        sheet = self._model.sheet()
        if not sheet.columns:
            sheet = sheetops.new_sheet()
            self._model.set_sheet(sheet)
            self._loaded_path = self._loaded_path or ""
        return sheet

    def add_fastqs(self, paths: Sequence[str]) -> List[int]:
        """Add one row per library for *paths* (R1/R2 paired by name). Returns the new row numbers."""
        pairs = sheetops.pair_fastqs([p for p in paths if p])
        if not pairs:
            return []
        self._ensure_sheet()
        added = self._model.add_fastq_rows(pairs)
        self.sheet_error = ""
        if self.column_set.currentText() == "Ecology":
            self.column_set.setCurrentText("Essential")
        return added

    def add_fastqs_dialog(self) -> None:
        start = os.getcwd()
        paths, _ = QFileDialog.getOpenFileNames(self, "Add read files", start, FASTQ_FILTER)
        if paths:
            self.add_fastqs(paths)

    def remove_selected_rows(self) -> int:
        return self._model.remove_rows(self.selected_rows())

    def fill_column(self, name: str, value: str) -> int:
        """Put *value* into column *name* of the selected rows (all rows when none is selected)."""
        col = sheetops.column_index(self._model.sheet(), name)
        if col is None:
            return 0
        rows = self.selected_rows() or None
        return self._model.fill_column(col, value, rows)

    def _fill_fill_menu(self) -> None:
        self.fill_menu.clear()
        for vis in range(self._model.columnCount()):
            name = self._model.column_name(vis)
            self.fill_menu.addAction(name.replace("&", "&&"), lambda _checked=False, n=name: self._fill_dialog(n))
        if not self._model.columnCount():
            self.fill_menu.addAction("No columns yet").setEnabled(False)

    def _fill_dialog(self, name: str) -> None:
        choices = sheetops.column_choices(sheetops.canonical(name))
        kind = sheetops.column_kind(name)
        if kind == "bool":
            items = ["TRUE", "FALSE"]
        else:
            items = [""] + list(choices) if choices else []
        if items:
            value, ok = QInputDialog.getItem(self, "Fill column", "Value for %s:" % name, items, 0, kind != "bool")
        else:
            value, ok = QInputDialog.getText(self, "Fill column", "Value for %s:" % name)
        if ok:
            self.fill_column(name, value)

    def _fill_addcol_menu(self) -> None:
        self.addcol_menu.clear()
        has = bool(self._model.sheet().columns)
        missing = sheetops.missing_template_columns(self._model.sheet()) if has else sheetops.template_headers()
        for name in missing:
            self.addcol_menu.addAction(name.replace("&", "&&"),
                                       lambda _checked=False, n=name: (self._ensure_sheet(), self._model.add_column(n)))
        if not missing:
            self.addcol_menu.addAction("Every Fillet column is present").setEnabled(False)

    def browse_cell(self) -> None:
        idx = self.table.currentIndex()
        if not idx.isValid() or self._model.column_kind(idx.column()) != "path":
            QMessageBox.information(self, "Choose file", "Select a cell in a file-path column first (r1_path, r2_path, bam_path ...).")
            return
        current = str(self._model.data(idx, Qt.ItemDataRole.EditRole) or "")
        start = os.path.dirname(os.path.expanduser(current)) if current else os.getcwd()
        chosen, _ = QFileDialog.getOpenFileName(self, "Choose a file", start, FASTQ_FILTER)
        if chosen:
            self._model.setData(idx, chosen, Qt.ItemDataRole.EditRole)

    # ------------------------------------------------------------------ spreadsheet editing

    def _show_edit_message(self, text: str) -> None:
        last = getattr(self._model, "last_paste", None)
        if last is not None and last.by_header and last.added and self.column_set.currentText() != "All":
            self.column_set.setCurrentText("All")               # columns that are not Fillet columns must not be hidden
            self._model.last_paste = None
        self.edit_message = text
        self.edit_label.setText(text)

    edit_message = ""

    NO_SHEET_HINT = " (no sheet yet: start one below, or paste cells)"

    def _build_empty_state(self) -> QFrame:
        """What the table area shows while there is no sheet: the ways to start one."""
        panel = QFrame()
        panel.setObjectName("sheetEmptyState")
        panel.setFrameShape(QFrame.Shape.StyledPanel)
        panel.setAccessibleName("No sample sheet yet")
        panel.setMinimumHeight(190)
        v = QVBoxLayout(panel)
        v.setContentsMargins(SPACE_M, SPACE_M, SPACE_M, SPACE_M)
        v.setSpacing(SPACE_S)
        title = QLabel("No sample sheet yet")
        title.setProperty("role", "cardTitle")
        title.setAlignment(Qt.AlignmentFlag.AlignHCenter)
        v.addWidget(title)
        text = QLabel("One row per library. Start from the standard Fillet template, open a sheet you already have, add "
                      "FASTQ files, or paste cells from Excel (Ctrl+V in the table; the header row is optional).")
        text.setWordWrap(True)
        text.setProperty("role", "dim")
        text.setAlignment(Qt.AlignmentFlag.AlignHCenter)
        v.addWidget(text)
        row = FlowLayout(v_spacing=SPACE_S)
        row.setSpacing(SPACE_S)
        panel.start_button = QPushButton("Start a new sample sheet")                     # type: ignore[attr-defined]
        panel.start_button.setToolTip("Start a table with the standard Fillet metadata columns (Essential) and one empty row; "  # type: ignore[attr-defined]
                                      "the other column sets can be added later")
        panel.start_button.clicked.connect(lambda _c=False: self.new_blank_sheet("Essential"))  # type: ignore[attr-defined]
        set_property_primary = panel.start_button                                          # type: ignore[attr-defined]
        set_property_primary.setProperty("primary", True)
        panel.load_button = QPushButton("Load a sheet file...")                           # type: ignore[attr-defined]
        panel.load_button.setToolTip("Open an existing metadata file (TSV, CSV or XLSX)")  # type: ignore[attr-defined]
        panel.load_button.clicked.connect(self.load_metadata_dialog)                       # type: ignore[attr-defined]
        panel.add_button = QPushButton("Add FASTQ files...")                              # type: ignore[attr-defined]
        panel.add_button.setToolTip("Pick read files; R1/R2 are paired by name and the library id is guessed from the file name")  # type: ignore[attr-defined]
        panel.add_button.clicked.connect(self.add_fastqs_dialog)                           # type: ignore[attr-defined]
        panel.paste_button = QPushButton("Paste from Excel")                              # type: ignore[attr-defined]
        panel.paste_button.setToolTip("Paste cells copied from a spreadsheet; if the first row holds column names the "  # type: ignore[attr-defined]
                                      "columns are matched by name")
        panel.paste_button.clicked.connect(lambda _c=False: self.paste_cells())            # type: ignore[attr-defined]
        for b in (panel.start_button, panel.load_button, panel.add_button, panel.paste_button):  # type: ignore[attr-defined]
            b.setAutoDefault(False)
            row.addWidget(b)
        holder = QWidget()
        holder.setLayout(row)
        v.addWidget(holder)
        v.addStretch(1)
        return panel

    def _on_files_dropped(self, paths: List[str]) -> None:
        """Files dropped on the table: read files become rows (R1/R2 paired), a sheet file is loaded."""
        sheets = [p for p in paths if p.lower().endswith((".tsv", ".csv", ".xlsx", ".xlsm", ".txt"))]
        reads = [p for p in paths if p not in sheets]
        if sheets and not reads and not self._model.sheet().columns:
            self.set_metadata_path(sheets[0])
        elif reads:
            self.add_fastqs(reads)
        self.dropped_paths = list(paths)

    def _on_path_dropped(self, row: int, vcol: int, path: str) -> None:
        self._model.setData(self._model.index(row, vcol), path, Qt.ItemDataRole.EditRole)

    dropped_paths: List[str] = []

    def _on_problem_go_to(self, _page: str, field_id: str, row: int) -> None:
        self.focus_issue(field_id, row if row >= 0 else None)

    def _update_edit_buttons(self) -> None:
        has = bool(self._model.sheet().columns)
        self.undo_button.setEnabled(self._model.can_undo())
        self.redo_button.setEnabled(self._model.can_redo())
        # Paste, Insert row and Insert column create the sheet when there is none, so they stay usable.
        always = (self.paste_button, self.insert_row_button, self.insert_col_button)
        gated = (self.copy_button, self.delete_col_button, self.rename_col_button, self.sort_button, self.fillmode_button,
                 self.find_button, self.apply_button, self.fill_button, self.cell_button)
        for b in always:
            b.setEnabled(True)
        for b in gated:
            b.setEnabled(has)
            base = b.property("baseTip")
            if base is None:
                base = b.toolTip()
                b.setProperty("baseTip", base)
            b.setToolTip(base if has else base + self.NO_SHEET_HINT)
        for b in (self.undo_button, self.redo_button):
            base = b.property("baseTip")
            if base is None:
                base = b.toolTip()
                b.setProperty("baseTip", base)
            b.setToolTip(base if b.isEnabled() else base + " (nothing to %s yet)" % b.text().lower())
        if hasattr(self, "table_stack"):
            self.table_stack.setCurrentWidget(self.table if has else self.empty_state)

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

    def copy_cells(self) -> bool:
        return self.table.copy_selection()

    def paste_cells(self) -> bool:
        """Paste the clipboard (cells copied from Excel). With no sheet yet this creates one: from the clipboard's own
        header row when it has one, else from the standard Essential columns."""
        if not self._model.sheet().columns:
            from qtpy.QtWidgets import QApplication
            grid = sheetedit.parse_clipboard(QApplication.clipboard().text())
            if not grid:
                return False
            if sheetedit.detect_header(grid) and (len(grid) > 1 or len(grid[0]) > 1):
                self._model.set_sheet(sheetops.new_sheet(columns=[]))
                self._loaded_path = self._loaded_path or ""
            else:
                self._ensure_sheet()
        done = self.table.paste_clipboard()
        if done:
            self.sheet_error = ""
            last = getattr(self._model, "last_paste", None)
            if last is not None and last.by_header and last.added:
                self.column_set.setCurrentText("All")           # columns that are not Fillet columns must not be hidden
            self._update_status()
        return done

    def apply_value_to_selection(self, value: Optional[str] = None) -> int:
        """Put a value (the one typed in the value box by default) into every selected cell."""
        text = self.value_edit.text() if not isinstance(value, str) else value
        n = self.table.apply_value(text)
        self._show_edit_message("Set %d cell%s" % (n, "" if n == 1 else "s"))
        return n

    def _show_all_columns_if_hidden(self, sheet_col: int) -> None:
        if self._model.visible_index_of(sheet_col) is None:
            self.column_set.setCurrentText("All")

    def insert_row(self, below: bool = False) -> List[int]:
        """Insert an empty row above the selected row (below it when *below*), or at the end when nothing is selected."""
        self._ensure_sheet()
        rows = self.table.selection_rows()
        at = (rows[-1] + 1 if below else rows[0]) if rows else self._model.rowCount()
        added = self._model.insert_rows(at)
        if added and self._model.columnCount():
            self.table.select_block(added[0], 0, 1, self._model.columnCount())
        return added

    def insert_column(self, name: Optional[str] = None, before: Optional[int] = None, after: bool = False) -> Optional[int]:
        """Insert an empty column (named *name*, else ``column_N``) before the selected column. Returns its sheet index."""
        self._ensure_sheet()
        cols = self.table.selection_columns()
        if before is not None:
            vat = before
        elif cols:
            vat = cols[-1] + 1 if after else cols[0]
        else:
            vat = self._model.columnCount()
        try:
            idx = self._model.insert_column(vat, name)
        except ValueError as exc:
            QMessageBox.warning(self, "Cannot insert the column", str(exc))
            return None
        self._show_all_columns_if_hidden(idx)
        return idx

    def insert_column_dialog(self) -> Optional[int]:
        name, ok = QInputDialog.getText(self, "Insert column", "Name of the new column:")
        return self.insert_column(name.strip() or None) if ok else None

    def delete_selected_columns(self) -> int:
        cols = self.table.selection_columns()
        if not cols:
            cur = self.table.currentIndex()
            cols = [cur.column()] if cur.isValid() else []
        n = self._model.delete_columns(cols)
        if n:
            self._show_edit_message("Deleted %d column%s" % (n, "" if n == 1 else "s"))
        return n

    def rename_column(self, vcol: int, name: str) -> bool:
        try:
            return self._model.rename_column(vcol, name)
        except ValueError as exc:
            QMessageBox.warning(self, "Cannot rename the column", str(exc))
            return False

    def rename_column_dialog(self) -> bool:
        cur = self.table.currentIndex()
        if not cur.isValid():
            QMessageBox.information(self, "Rename column", "Select a cell in the column first.")
            return False
        old = self._model.column_name(cur.column())
        name, ok = QInputDialog.getText(self, "Rename column", "New name for %s:" % old, text=old)
        return self.rename_column(cur.column(), name) if ok else False

    def sort_column(self, vcol: Optional[int] = None, descending: bool = False) -> bool:
        if vcol is None:
            cur = self.table.currentIndex()
            if not cur.isValid():
                return False
            vcol = cur.column()
        done = self._model.sort_by(vcol, descending)
        self._show_edit_message("Sorted by %s%s" % (self._model.column_name(vcol), " (descending)" if descending else "") if done else "Already in order")
        return done

    # ---- find and replace

    def show_find_bar(self) -> None:
        self.find_bar.setVisible(True)
        self.find_edit.setFocus()
        self.find_edit.selectAll()

    def _find_options(self) -> Dict[str, bool]:
        return {"case": self.find_case.isChecked(), "whole": self.find_whole.isChecked(), "regex": self.find_regex.isChecked()}

    def _find_hits(self) -> Optional[List[Tuple[int, int]]]:
        query = self.find_edit.text()
        if not query:
            self.find_label.setText("")
            return None
        try:
            hits = self._model.find(query, **self._find_options())
        except ValueError as exc:
            self.find_label.setText(str(exc))
            return None
        self.find_label.setText("%d match%s" % (len(hits), "" if len(hits) == 1 else "es") if hits else "no matches")
        return hits

    def find_next(self) -> Optional[Tuple[int, int]]:
        """Select the next matching cell after the current one (wrapping round). Returns (row, visible column) or None."""
        hits = self._find_hits()
        if not hits:
            return None
        cur = self.table.currentIndex()
        here = (cur.row(), cur.column()) if cur.isValid() else (-1, -1)
        nxt = next((h for h in hits if h > here), hits[0])
        index = self._model.index(nxt[0], nxt[1])
        self.table.select_block(nxt[0], nxt[1], 1, 1)
        self.table.scrollTo(index)
        return nxt

    def replace_current(self) -> int:
        """Replace the match in the selected cell, then select the next match."""
        hits = self._find_hits()
        cur = self.table.currentIndex()
        n = 0
        if hits and cur.isValid() and (cur.row(), cur.column()) in hits:
            n = self._model.replace(self.find_edit.text(), self.replace_edit.text(), [(cur.row(), cur.column())], **self._find_options())
        self.find_next()
        return n

    def replace_all(self) -> int:
        query = self.find_edit.text()
        if not query:
            return 0
        try:
            n = self._model.replace(query, self.replace_edit.text(), None, **self._find_options())
        except ValueError as exc:
            self.find_label.setText(str(exc))
            return 0
        self.find_label.setText("replaced %d cell%s" % (n, "" if n == 1 else "s"))
        return n

    # ---- menus

    def _build_context_menu(self, menu: QMenu) -> None:
        add = menu.addAction
        add("Cut\tCtrl+X", lambda _c=False: self.table.cut_selection())
        add("Copy\tCtrl+C", lambda _c=False: self.table.copy_selection())
        add("Paste\tCtrl+V", lambda _c=False: self.table.paste_clipboard())
        add("Clear contents\tDel", lambda _c=False: self.table.clear_selection())
        menu.addSeparator()
        add("Fill down\tCtrl+D", lambda _c=False: self.table.fill_down())
        add("Fill right\tCtrl+R", lambda _c=False: self.table.fill_right())
        add("Fill series\tCtrl+Shift+D", lambda _c=False: self.table.fill_series())
        menu.addSeparator()
        add("Insert row above", lambda _c=False: self.insert_row(False))
        add("Insert row below", lambda _c=False: self.insert_row(True))
        add("Delete row(s)", lambda _c=False: self.remove_selected_rows())
        menu.addSeparator()
        add("Insert column left...", lambda _c=False: self.insert_column_dialog())
        add("Delete column(s)", lambda _c=False: self.delete_selected_columns())
        add("Rename column...", lambda _c=False: self.rename_column_dialog())
        menu.addSeparator()
        add("Sort by this column (ascending)", lambda _c=False: self.sort_column(descending=False))
        add("Sort by this column (descending)", lambda _c=False: self.sort_column(descending=True))
        menu.addSeparator()
        add("Find and replace...\tCtrl+F", lambda _c=False: self.show_find_bar())

    def _header_menu(self, pos: Any, horizontal: bool) -> None:
        header = self.table.horizontalHeader() if horizontal else self.table.verticalHeader()
        section = header.logicalIndexAt(pos)
        if section < 0:
            return
        if horizontal:
            self.table.selectColumn(section)
        else:
            self.table.selectRow(section)
        menu = QMenu(self)
        self._build_context_menu(menu)
        menu.exec_(header.mapToGlobal(pos))

    # ------------------------------------------------------------------ load, new and save the metadata file

    def load_metadata_dialog(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Load a metadata file", os.path.dirname(_opt(self._state, "metadata")) if self._state is not None and _opt(self._state, "metadata") else os.getcwd(), SHEET_FILTER)
        if path:
            self.set_metadata_path(path)

    def new_blank_sheet(self, kind: str = "Essential") -> None:
        """Replace the table with an empty one that has the standard columns (*kind*: Essential, Ecology or Full)."""
        if not self._confirm_discard_edits():
            return
        sheet = sheetedit.template_sheet(kind)
        sheet.rows.append(sheetops.blank_row(sheet))          # one empty row to type into
        self.sheet_error = ""
        self._loaded_path = ""
        self._model.set_sheet(sheet)
        if self._state is not None:
            self._state.set_option("metadata", None)
        self._loading = True
        try:
            self.metadata_field.set_path("")
        finally:
            self._loading = False
        self._set_window_sheet(sheet)
        self.column_set.setCurrentText("All" if kind != "Essential" else self.column_set.currentText())
        self._after_sheet_set(notify=True)
        self.emit_changed("inputs")
        if self._model.rowCount() and self._model.columnCount():
            self.table_stack.setCurrentWidget(self.table)
            self.table.setCurrentIndex(self._model.index(0, 0))       # the cursor starts in library_id
            self.table.setFocus(Qt.FocusReason.OtherFocusReason)

    def save_metadata_dialog(self) -> None:
        current = _opt(self._state, "metadata") if self._state is not None else ""
        start = os.path.expanduser(current) if current else os.path.join(os.getcwd(), "batch_metadata.tsv")
        path, _ = QFileDialog.getSaveFileName(self, "Save as the metadata file", start,
                                              "Tab-separated (*.tsv);;Comma-separated (*.csv);;Excel (*.xlsx)")
        if path:
            self.save_metadata(path)

    def save_metadata(self, path: str) -> None:
        """Write the table to *path* on the worker and make that file the run's metadata file."""
        sheet = self._model.sheet()
        snap = Sheet(columns=list(sheet.columns), rows=[list(r) for r in sheet.rows], edited=False, source=None)
        target = os.path.abspath(os.path.expanduser(path))
        self.save_message = ""
        self._tasks.submit("save", lambda: sheetedit.save_sheet(snap, target),
                           lambda result, error: self._on_saved(target, sheet, snap, result, error))

    save_message = ""

    def _on_saved(self, target: str, sheet: Sheet, snap: Sheet, result: Any, error: Optional[str]) -> None:
        if error is not None:
            self.save_message = error
            QMessageBox.warning(self, "Cannot save", error)
            return
        self.save_message = "saved to %s" % result
        if sheet is not self._model.sheet():
            return                                  # the table was replaced while the file was written
        same = sheetops.sheets_equal(sheet, snap)
        sheet.source = result
        if same:
            self._model.mark_saved()                # the file now holds exactly the table: the run reads the file
        self.sheet_error = ""
        self._loaded_path = result
        if self._state is not None:
            self._state.set_option("metadata", result)
        self._loading = True
        try:
            self.metadata_field.set_path(result)
        finally:
            self._loading = False
        self._set_window_sheet(sheet if sheet.edited else None)
        self._update_status()
        saved_notice.mark_saved(self.sheet_status, "%s saved to %s" % (GLYPH_OK, result), result)
        self.emit_changed("inputs")

    # ------------------------------------------------------------------ template, import, export

    def new_from_template(self, path: str) -> None:
        """Write the template to *path* (worker) and make it the editable table."""
        path = os.path.abspath(os.path.expanduser(path))
        self.sheet_status.setText("writing the template ...")
        self._tasks.submit("template", lambda: sheetops.new_from_template(path),
                           lambda sheet, error: self._on_template_done(path, sheet, error))

    def _on_template_done(self, path: str, sheet: Any, error: Optional[str]) -> None:
        if error is not None or sheet is None:
            self.sheet_error = error or "the template could not be written"
            self._update_status()
            return
        self.sheet_error = ""
        self._loaded_path = path
        self._model.set_sheet(sheet)
        if self._state is not None:
            self._state.set_option("metadata", path)
        self._loading = True
        try:
            self.metadata_field.set_path(path)
        finally:
            self._loading = False
        self._set_window_sheet(sheet)
        self._after_sheet_set(notify=True)

    def import_dialog(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Import rows from a sheet", os.getcwd(), SHEET_FILTER)
        if path:
            self.import_rows(path)

    def import_rows(self, path: str) -> None:
        """Append the rows of another sheet (read on the worker); the file is not changed and not referenced."""
        real = os.path.expanduser(path)
        self._tasks.submit("import", lambda: sheetops.import_sheet(real), lambda sheet, error: self._on_imported(path, sheet, error))

    def _on_imported(self, path: str, sheet: Any, error: Optional[str]) -> None:
        if error is not None or sheet is None:
            QMessageBox.warning(self, "Cannot import", "%s\n%s" % (path, error or "the sheet could not be read"))
            return
        current = self._model.sheet()
        if not current.columns:
            sheet.edited = True
            self._model.set_sheet(sheet)
            self._on_model_edited()
        else:
            self._model.append_sheet(sheet)
        self.sheet_error = ""
        self._fit_columns()
        self._update_status()

    def export_dialog(self) -> None:
        path, _ = QFileDialog.getSaveFileName(self, "Export the table", os.path.join(os.getcwd(), "batch_metadata_export.tsv"),
                                              "Tab-separated (*.tsv);;Excel (*.xlsx);;Comma-separated (*.csv)")
        if path:
            self.export_to(path)

    def export_to(self, path: str) -> None:
        """Write the table to *path* on the worker. Never overwrites the sheet the table was read from."""
        sheet = self._model.sheet()
        protect = [os.path.expanduser(_opt(self._state, "metadata"))] if self._state is not None and _opt(self._state, "metadata") else []
        self.export_message = ""

        def done(result: Any, error: Optional[str]) -> None:
            self.export_message = ("exported to %s" % result) if error is None else error
            if error is not None:
                QMessageBox.warning(self, "Cannot export", error)
            else:
                saved_notice.mark_saved(self.sheet_status, "%s exported to %s" % (GLYPH_OK, result), str(result))

        self._tasks.submit("export", lambda: sheetops.export_sheet(sheet, path, protect=protect), done)

    # ------------------------------------------------------------------ path glyphs in the cells

    def _check_cell_paths(self) -> None:
        values = self._model.path_values()
        if not values:
            self._model.set_path_status({})
            return
        self._tasks.submit("cells", lambda: {p: pagecore.path_status(p, "file") for p in values},
                           lambda result, error: self._model.set_path_status(result or {}) if error is None else None)

    # ================================================================== simulation, inputs

    def _on_simulation_toggled(self, on: bool) -> None:
        self.sim_box.setVisible(bool(on))
        if self._loading or self._state is None:
            return
        if on:
            self._state.set_option("simulation", True)
            for oid, fld in self._sim_fields.items():
                if fld.text():
                    self._state.set_option(oid, fld.text())
            for oid in MOVED_SIM_OPTIONS:                      # the settings of the Simulation step come back as they were
                if oid in self._sim_memory:
                    self._state.set_option(oid, self._sim_memory[oid])
            if "simulation-min-resolution-fraction" not in self._sim_memory:
                self._state.set_option("simulation-min-resolution-fraction", 0.5)       # the engine's default
        else:
            for oid in MOVED_SIM_OPTIONS:
                if oid in self._state.options:
                    self._sim_memory[oid] = self._state.options[oid]
            self._state.set_option("simulation", None)
            for oid in list(self._sim_fields) + list(MOVED_SIM_OPTIONS):
                self._state.options.pop(oid, None)
        self.emit_changed("simulation")

    def _on_input_type(self, _index: int) -> None:
        kind = self.input_type.currentData()
        self._apply_workflow(self._workflow)
        if self._loading or self._state is None:
            return
        keep = {"paired": ("fastq-r1", "fastq-r2"), "single": ("fastq-r1",), "bam": ("bam",), "fasta": ("query",)}[kind]
        for oid in ("fastq-r1", "fastq-r2", "bam", "query"):
            if oid not in keep:
                self._state.options.pop(oid, None)
            else:
                fld = self._meta_inputs[oid][1]
                if fld.text():
                    self._state.set_option(oid, fld.text())
        self.emit_changed("inputs")

    # ================================================================== validation

    def on_report(self, report: Any) -> None:
        issues = [i for i in self.page_issues(report)] if report is not None else []
        self._issues = issues
        sheet = self._model.sheet()
        rows = sheetops.loaded_row_map(sheet) if (sheet.columns and self._workflow == "batch") else []
        mapped: List[Tuple[int, Optional[str], str, str]] = []
        lines: List[str] = []
        for it in issues:
            glyph = GLYPH_ERROR if it.severity == "error" else GLYPH_WARNING if it.severity == "warning" else ""
            row_text = ""
            if it.row is not None and 0 <= it.row < len(rows):
                sheet_row = rows[it.row]
                row_text = "row %d: " % (sheet_row + 1)
                column = it.field[len("sheet."):] if it.field and it.field.startswith("sheet.") else None
                if it.severity in ("error", "warning"):
                    mapped.append((sheet_row, column, it.severity, it.message))
            if it.severity in ("error", "warning"):
                lines.append("%s %s%s" % (glyph, row_text, it.message))
        self._model.set_issues(mapped)
        import dataclasses
        shown = []
        for it in issues:
            if it.severity not in ("error", "warning"):
                continue
            if it.row is not None and 0 <= it.row < len(rows):
                it = dataclasses.replace(it, message="row %d: %s" % (rows[it.row] + 1, it.message))
            shown.append(it)
        self.issue_list.set_issues(shown)
        self.problems_title.setText("Problems in this sheet (%d)" % len(shown))
        self.problems_title.setVisible(bool(shown) and bool(self._model.sheet().columns))
        self.problems_area.setVisible(bool(shown) and bool(self._model.sheet().columns))
        self._update_status()

    def row_issue_texts(self, sheet_row: int) -> List[str]:
        return self._model.issue_texts(sheet_row)

    def focus_issue(self, field_id: str, row: Optional[int] = None) -> bool:
        if self._workflow != "batch" or (row is None and not (field_id or "").startswith("sheet.")):
            return self.focus_field(field_id) if field_id else False
        sheet = self._model.sheet()
        sheet_row = None
        if row is not None:
            rows = sheetops.loaded_row_map(sheet)
            sheet_row = rows[row] if 0 <= row < len(rows) else None
        col_name = field_id[len("sheet."):] if field_id and field_id.startswith("sheet.") else None
        sheet_col = sheetops.column_index(sheet, col_name) if col_name else None
        if sheet_col is not None and self._model.visible_index_of(sheet_col) is None:
            self.column_set.setCurrentText("All")
        if sheet_row is None:
            return self.focus_field(field_id)
        vis = self._model.visible_index_of(sheet_col) if sheet_col is not None else 0
        index = self._model.index(sheet_row, vis or 0)
        self.table.setCurrentIndex(index)
        self.table.scrollTo(index)
        self.table.setFocus(Qt.FocusReason.OtherFocusReason)
        return True
