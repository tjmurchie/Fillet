"""Fossil page: what is already known from the excavation, as a table of taxa the run treats as having fossil support.

The table is the file the run reads (``--fossil-table``): see :mod:`fillet.wizard.fossiltable` for its columns and how a
Site or Sample record is written. This page loads such a file, lets the user type taxa in with a type-ahead lookup against
the NCBI taxonomy (offline), edits the table like a spreadsheet, and saves it as the run's fossil table. A table made on this
page is saved to a file the user chooses; later edits are written to that file by themselves. A loaded file is never changed
unless the user saves a table over it.

Reading and writing files and loading the taxonomy run on the worker (:class:`~.workers.TaskRunner`).
"""
from __future__ import annotations

import os
from typing import Any, Dict, List, Optional, Sequence, Tuple

from qtpy.QtCore import QEvent, QModelIndex, QStringListModel, Qt, QTimer
from qtpy.QtWidgets import (QComboBox, QCompleter, QFileDialog, QGridLayout, QGroupBox, QHBoxLayout, QLabel, QLineEdit, QListWidget,
                            QListWidgetItem, QMenu, QMessageBox, QPushButton, QSizePolicy, QToolButton, QVBoxLayout, QWidget)

from fillet.wizard import columninfo
from fillet.wizard import fossiltable as ft
from fillet.wizard.emit import Sheet, SheetError, read_sheet

from .style import GLYPH_ERROR, GLYPH_OK, GLYPH_WARNING, SPACE_M, SPACE_S, auto_fit_columns, repolish
from .widgets import saved_notice
from .widgets.help_header import ROLE_CUE, ROLE_HELP
from .widgets.path_field import PathField
from .widgets.sample_table import R_TOOLTIP, ROLE_CHOICES, ROLE_COLUMN_KIND, SheetModel, make_table_view
from .widgets.scroll_page import WizardPageBase
from .widgets.template_bar import TemplateBar
from .workers import TaskRunner

FILE_FILTER = "Fossil tables (*.tsv *.csv *.tab *.xlsx *.txt);;All files (*)"
SAVE_FILTER = "Tab-separated (*.tsv);;Comma-separated (*.csv);;Excel (*.xlsx)"
AUTOSAVE_DELAY_MS = 700
SEARCH_DELAY_MS = 120
EVERY_SITE = "(every site)"

INTRO = ("Fossil support is what you already know from the excavation: bones, macrofossils, pollen or published records of "
         "organisms that really were at the site. List them here, from a family such as Bovidae down to a single species. "
         "Every taxon that matches a record, or lies below it, gets a fossil-support flag in the results and counts as one more "
         "independent line of evidence when Fillet gives it an authenticity tier. The check uses your own knowledge of the site, "
         "next to the plausibility table, and it never adds a taxon the reads do not contain. This step is optional.")
SCOPE_HELP = ("A record can apply to a whole site or to chosen samples. The run matches records by site name, and by age when a "
              "sample has one, so a record for chosen samples is written as that sample's site and age: samples at the same site "
              "with the same age share it.")

COLUMN_HELP = {
    "taxon": "The taxon the run reads: an NCBI taxid or a scientific name. A higher rank supports every taxon below it.",
    "taxid": "The NCBI taxid of the taxon (the run reads this when there is no taxon column).",
    "taxname": "The scientific name, for reading only; the run does not use it.",
    "rank": "The rank of the taxon (species, genus, family, order ...), for reading only.",
    "scope": "Site or Sample: who the record was written for. For reading only; the run uses site_name and the ages.",
    "applies_to": "The sample (library) a Sample record was written for. For reading only.",
    "site_name": "The site the record applies to. Leave empty or * for every site. It must match site_name in the sample sheet.",
    "age_min_bp": "The older bound of the record in years before present. Empty: no limit.",
    "age_max_bp": "The younger bound of the record in years before present. Empty: no limit.",
    "evidence_type": "What the record is: bone, macrofossil, pollen ...",
    "source": "Where the record comes from: a report, a paper or an excavation season.",
    "notes": "Free notes.",
}
CHOICE_COLUMNS: Dict[str, Tuple[str, ...]] = {
    "scope": ft.SCOPES,
    "evidence_type": ft.EVIDENCE_TYPES,
    "rank": ft.LOOKUP_RANKS,
}


def _opt(state: Any, option_id: str) -> str:
    value = state.options.get(option_id)
    return "" if value in (None, False) else str(value)


class FossilModel(SheetModel):
    """The fossil table as a spreadsheet: the batch-sheet model with this table's choices, hints and checks."""

    sites: Sequence[ft.SiteInfo] = ()
    taxon_index: Optional[ft.TaxonIndex] = None             # not named index: the model has an index() method

    def _column_key(self, sheet_col: int) -> str:
        return ft.norm(self._sheet.columns[sheet_col])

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
            if r == R_TOOLTIP:
                return COLUMN_HELP.get(ft.norm(name), "%s (not read by the run; kept as it is)" % name)
            if r == ROLE_HELP:
                return columninfo.fossil_help_markdown(ft.norm(name))
            if r == ROLE_CUE:
                i = columninfo.fossil_info(name)
                if i is None:
                    return ""
                return "essential" if i.tier == columninfo.TIER_ESSENTIAL else ""
        return super().headerData(section, orientation, role) if role is not None else super().headerData(section, orientation)

    def header_problems(self) -> List[str]:
        return []

    def _recheck(self, emit: bool = True) -> None:
        self._local = {}
        for p in ft.validate(self._sheet, sites=self.sites, index=self.taxon_index):
            if p.row is None:
                continue
            col = ft.column_of(self._sheet.columns, ft.norm(p.column)) if p.column else None
            if col is None:
                continue
            sev, texts = self._local.get((p.row, col), ("warning", []))
            self._local[(p.row, col)] = ("error" if "error" in (sev, p.severity) else "warning", texts + [p.text])
        if emit and self.rowCount() and self.columnCount():
            self.dataChanged.emit(self.index(0, 0), self.index(self.rowCount() - 1, self.columnCount() - 1))

    def add_entry(self, entry: ft.Entry, **kwargs: Any) -> List[int]:
        """Add the rows for *entry* (see :func:`fillet.wizard.fossiltable.add_rows`) as one undoable edit."""
        added: List[int] = []

        def run(sheet: Sheet) -> bool:
            added.extend(ft.add_rows(sheet, entry, **kwargs))
            return bool(added)

        self._mutate(run)
        return added

    def revalidate(self) -> None:
        self._recheck()


class FossilPage(WizardPageBase):
    PAGE_KEY = "fossil"
    TITLE = "Fossil"
    SUBTITLE = "Optional: list the organisms you already know were at the site from the excavation."
    STAGE = 5
    WORKFLOWS = ("batch", "metagenome", "classify")

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._state: Any = None
        self._loading = False
        self._tasks = TaskRunner(self)
        self._loaded_path = ""                 # the file the table was read from or last saved to
        self._read_gen = 0                     # bumped whenever the table is replaced, so a late read cannot overwrite it
        self._owned = False                    # True: the table was saved here, so later edits are written to that file
        self._sheet_cache: Tuple[str, float, Optional[Sheet]] = ("", 0.0, None)
        self._sites: List[ft.SiteInfo] = []
        self._sites_key: Any = None
        self.index: Optional[ft.TaxonIndex] = None
        self._index_files: Optional[ft.TaxonomyFiles] = None
        self._index_state = "none"             # none | waiting | loading | ready | failed
        self._index_pending: Any = None        # the state whose taxonomy is not read yet (hidden page)
        self._index_demand = False
        self._by_label: Dict[str, ft.TaxonHit] = {}
        self._hit: Optional[ft.TaxonHit] = None
        self.message = ""
        self.save_message = ""
        self.template_message = ""
        self.read_error = ""
        self.format_error = ""
        self.size_note = ""
        self.add_note = ""

        self._model = FossilModel(parent=self)
        self._model.set_sheet(ft.new_table())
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
        intro = QLabel(INTRO)
        intro.setWordWrap(True)
        intro.setTextFormat(Qt.TextFormat.PlainText)
        lay.addWidget(intro)
        self._build_file_row(lay)
        self._build_add_box(lay)
        self._build_table(lay)
        self._apply_scope()
        self._update_status()

    # ================================================================== construction

    def _button(self, text: str, slot: Any, layout: Any = None) -> QPushButton:
        b = QPushButton(text)
        b.setAutoDefault(False)
        b.clicked.connect(lambda _checked=False: slot())
        if layout is not None:
            layout.addWidget(b)
        return b

    def _build_file_row(self, lay: QVBoxLayout) -> None:
        row = QHBoxLayout()
        row.setSpacing(SPACE_S)
        row.addWidget(QLabel("<b>Fossil table file</b>"))
        self.path_field = PathField("file", FILE_FILTER, placeholder="path to the fossil table (TSV, CSV or XLSX)", must_exist=False)
        self.path_field.set_option_id("fossil-table")
        self.path_field.changed.connect(self._on_path_changed)
        row.addWidget(self.path_field, 1)
        self.register_field("fossil-table", self.path_field)
        lay.addLayout(row)

        buttons = QHBoxLayout()
        buttons.setSpacing(SPACE_S)
        self.load_button = self._button("Load fossil file...", self.load_dialog, buttons)
        self.save_button = self._button("Save fossil table as...", self.save_dialog, buttons)
        buttons.addStretch(1)
        lay.addLayout(buttons)

        self.template_bar = TemplateBar("fossil", profile_provider=lambda: getattr(self._state, "profile_path", "") or "",
                                        load_handler=self._load_filled_template)
        self.template_button = self.template_bar.write_button
        lay.addWidget(self.template_bar)

        self.status = QLabel("")
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.TextFormat.PlainText)
        self.status.setAccessibleName("Fossil table status")
        lay.addWidget(self.status)
        self.taxonomy_label = QLabel("")
        self.taxonomy_label.setWordWrap(True)
        self.taxonomy_label.setTextFormat(Qt.TextFormat.PlainText)
        self.taxonomy_label.setProperty("role", "dim")
        self.taxonomy_label.setAccessibleName("Taxonomy status")
        lay.addWidget(self.taxonomy_label)

    def _build_add_box(self, lay: QVBoxLayout) -> None:
        self.add_box = QGroupBox("Add a taxon")
        grid = QGridLayout(self.add_box)
        grid.setHorizontalSpacing(SPACE_M)
        grid.setVerticalSpacing(SPACE_S)
        r = 0
        grid.addWidget(QLabel("Taxon"), r, 0)
        self.taxon_edit = QLineEdit()
        self.taxon_edit.setAccessibleName("Taxon to add")
        self.taxon_edit.setPlaceholderText("start typing: bison, Bovidae, Jefferson's ground sloth, Poaceae ...")
        self.taxon_edit.setClearButtonEnabled(True)
        self.taxon_edit.textEdited.connect(self._on_taxon_edited)
        self.taxon_edit.installEventFilter(self)                 # focusing the box asks for the lookup (never merely showing the page)
        self.taxon_edit.returnPressed.connect(self._on_taxon_enter)
        self._completion_model = QStringListModel(self)
        self._completer = QCompleter(self._completion_model, self)
        self._completer.setCaseSensitivity(Qt.CaseSensitivity.CaseInsensitive)
        self._completer.setFilterMode(Qt.MatchFlag.MatchContains)
        self._completer.setCompletionMode(QCompleter.CompletionMode.PopupCompletion)
        self._completer.setMaxVisibleItems(12)
        self._completer.activated[str].connect(self._on_completion)
        self.taxon_edit.setCompleter(self._completer)
        grid.addWidget(self.taxon_edit, r, 1, 1, 3)
        r += 1
        self.hit_label = QLabel("")
        self.hit_label.setWordWrap(True)
        self.hit_label.setTextFormat(Qt.TextFormat.PlainText)
        self.hit_label.setProperty("role", "dim")
        self.hit_label.setAccessibleName("Chosen taxon")
        grid.addWidget(self.hit_label, r, 1, 1, 3)
        r += 1
        grid.addWidget(QLabel("Applies to"), r, 0)
        self.scope_combo = QComboBox()
        self.scope_combo.addItem("A site, or the whole run", ft.SCOPE_SITE)
        self.scope_combo.addItem("Chosen samples", ft.SCOPE_SAMPLE)
        self.scope_combo.setAccessibleName("Applies to")
        self.scope_combo.currentIndexChanged.connect(self._apply_scope)
        grid.addWidget(self.scope_combo, r, 1, 1, 3)
        r += 1                                      # the site gets its own line: two combos side by side did not fit
        self.site_label = QLabel("Site")
        grid.addWidget(self.site_label, r, 0)
        self.site_combo = QComboBox()
        self.site_combo.setEditable(True)
        self.site_combo.setAccessibleName("Site")
        self.site_combo.currentTextChanged.connect(self._refresh_samples)
        grid.addWidget(self.site_combo, r, 1, 1, 3)
        for combo in (self.scope_combo, self.site_combo):
            combo.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        r += 1
        self.samples_label = QLabel("Samples")
        grid.addWidget(self.samples_label, r, 0, Qt.AlignmentFlag.AlignTop)
        self.samples_list = QListWidget()
        self.samples_list.setMinimumHeight(84)
        self.samples_list.setMaximumHeight(120)
        self.samples_list.setAccessibleName("Samples")
        grid.addWidget(self.samples_list, r, 1, 1, 2)
        side = QVBoxLayout()
        self.select_all_button = self._button("Select all", lambda: self._check_samples(True), side)
        self.select_none_button = self._button("Clear selection", lambda: self._check_samples(False), side)
        side.addStretch(1)
        self.samples_side = QWidget()
        self.samples_side.setLayout(side)
        grid.addWidget(self.samples_side, r, 3)
        r += 1
        self.older_label = QLabel("Older bound")
        grid.addWidget(self.older_label, r, 0)
        self.age_min_edit = QLineEdit()
        self.age_min_edit.setAccessibleName("Older bound (years before present)")
        self.age_min_edit.setPlaceholderText("years before present, optional")
        grid.addWidget(self.age_min_edit, r, 1)
        self.younger_label = QLabel("Younger bound")
        grid.addWidget(self.younger_label, r, 2)
        self.age_max_edit = QLineEdit()
        self.age_max_edit.setAccessibleName("Younger bound (years before present)")
        self.age_max_edit.setPlaceholderText("years before present, optional")
        grid.addWidget(self.age_max_edit, r, 3)
        r += 1
        grid.addWidget(QLabel("Evidence"), r, 0)
        self.evidence_combo = QComboBox()
        self.evidence_combo.setEditable(True)
        self.evidence_combo.addItem("")
        self.evidence_combo.addItems(list(ft.EVIDENCE_TYPES))
        self.evidence_combo.setAccessibleName("Evidence type")
        self.evidence_combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.evidence_combo.setMinimumContentsLength(9)
        self.evidence_combo.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        grid.addWidget(self.evidence_combo, r, 1)
        grid.addWidget(QLabel("Source"), r, 2)
        self.source_edit = QLineEdit()
        self.source_edit.setAccessibleName("Source of the record")
        self.source_edit.setPlaceholderText("report, paper or season, optional")
        grid.addWidget(self.source_edit, r, 3)
        r += 1
        grid.addWidget(QLabel("Notes"), r, 0)
        self.notes_edit = QLineEdit()
        self.notes_edit.setAccessibleName("Notes for the record")
        grid.addWidget(self.notes_edit, r, 1, 1, 2)
        self.add_button = self._button("Add to table", self.add_current, None)
        grid.addWidget(self.add_button, r, 3)
        r += 1
        self.scope_note = QLabel(SCOPE_HELP)
        self.scope_note.setWordWrap(True)
        self.scope_note.setTextFormat(Qt.TextFormat.PlainText)
        self.scope_note.setProperty("role", "dim")
        grid.addWidget(self.scope_note, r, 0, 1, 4)
        grid.setColumnStretch(1, 1)
        grid.setColumnStretch(3, 1)
        self.add_box.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)     # the page scrolls; the box keeps its height
        lay.addWidget(self.add_box)

    def _build_table(self, lay: QVBoxLayout) -> None:
        bar = QHBoxLayout()
        bar.setSpacing(SPACE_S)
        self.undo_button = self._button("Undo", self.undo, bar)
        self.redo_button = self._button("Redo", self.redo, bar)
        self.copy_button = self._button("Copy", lambda: self.table.copy_selection(), bar)
        self.paste_button = self._button("Paste", lambda: self.table.paste_clipboard(), bar)
        self.insert_row_button = self._button("Insert row", self.insert_row, bar)
        self.delete_rows_button = self._button("Delete rows", self.delete_rows, bar)
        self.fill_button = QToolButton()
        self.fill_button.setText("Fill")
        self.fill_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        menu = QMenu(self.fill_button)
        menu.addAction("Fill down\tCtrl+D", lambda _c=False: self.table.fill_down())
        menu.addAction("Fill right\tCtrl+R", lambda _c=False: self.table.fill_right())
        menu.addAction("Fill series\tCtrl+Shift+D", lambda _c=False: self.table.fill_series())
        self.fill_button.setMenu(menu)
        bar.addWidget(self.fill_button)
        bar.addStretch(1)
        self.edit_label = QLabel("")
        self.edit_label.setProperty("role", "dim")
        self.edit_label.setAccessibleName("Edit message")
        bar.addWidget(self.edit_label)
        lay.addLayout(bar)

        self.table = make_table_view(self._model)
        self.table.setMinimumHeight(280)
        self.table.message.connect(self._show_edit_message)
        self.table.context_builder = self._build_context_menu
        self.register_field("sheet", self.table)
        self._model.history_changed.connect(self._update_edit_buttons)
        lay.addWidget(self.table, 1)

        self.issues_label = QLabel("")
        self.issues_label.setWordWrap(True)
        self.issues_label.setTextFormat(Qt.TextFormat.PlainText)
        self.issues_label.setAccessibleName("Row issues")
        lay.addWidget(self.issues_label)
        self._update_edit_buttons()

    def _build_context_menu(self, menu: QMenu) -> None:
        add = menu.addAction
        add("Cut\tCtrl+X", lambda _c=False: self.table.cut_selection())
        add("Copy\tCtrl+C", lambda _c=False: self.table.copy_selection())
        add("Paste\tCtrl+V", lambda _c=False: self.table.paste_clipboard())
        add("Clear contents\tDel", lambda _c=False: self.table.clear_selection())
        menu.addSeparator()
        add("Fill down\tCtrl+D", lambda _c=False: self.table.fill_down())
        add("Fill series\tCtrl+Shift+D", lambda _c=False: self.table.fill_series())
        menu.addSeparator()
        add("Insert row", lambda _c=False: self.insert_row())
        add("Delete row(s)", lambda _c=False: self.delete_rows())

    # ================================================================== state plumbing

    def model(self) -> FossilModel:
        return self._model

    def sheet(self) -> Sheet:
        return self._model.sheet()

    def _window(self) -> Any:
        w = self.wizard()
        return w if w is not None and hasattr(w, "state") else None

    def _set_option(self, value: Optional[str]) -> None:
        if self._state is None:
            return
        try:
            self._state.set_option("fossil-table", value or None)
        except KeyError:
            return
        self.emit_changed("inputs")

    def set_state(self, state: Any) -> None:
        self._state = state
        self._loading = True
        try:
            path = _opt(state, "fossil-table")
            self.path_field.set_path(path)
            if path != self._loaded_path and not self._has_unsaved():
                self._load_path(path)
            self._refresh_site_sources(state)
            self._start_index(state)
        finally:
            self._loading = False
        self._update_status()

    def get_state(self, state: Any) -> None:
        self._state = state

    def is_applicable(self, state: Any) -> bool:
        return getattr(state, "workflow", "batch") in self.WORKFLOWS

    def validatePage(self) -> bool:  # noqa: N802
        """Next: a table with unsaved edits is saved first, or the user says to go on without it."""
        if self._autosave_timer.isActive():
            self._autosave_timer.stop()
            self.flush()
        if not self._has_unsaved():
            return True
        return self.confirm_unsaved()

    def confirm_unsaved(self) -> bool:
        """Ask what to do with a table that is not saved to any file. True: go on."""
        box = QMessageBox.question(
            self, "Fossil table not saved",
            "The fossil table has records that are not saved to a file, so the run would not use them. Save it now?",
            QMessageBox.StandardButton.Save | QMessageBox.StandardButton.Discard | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Save)
        if box == QMessageBox.StandardButton.Cancel:
            return False
        if box == QMessageBox.StandardButton.Save:
            return self.save_dialog()
        return True

    def _has_unsaved(self) -> bool:
        sheet = self._model.sheet()
        return bool(sheet.edited and sheet.rows and not self._owned)

    def unsaved_sheet(self) -> Optional[Sheet]:
        """The table when it holds records that are not in any file (what a draft must keep), else None."""
        return self._model.sheet() if self._has_unsaved() else None

    def restore_sheet(self, sheet: Sheet) -> None:
        """Show *sheet* as the table (a recovered draft); it counts as unsaved until it is saved to a file."""
        sheet.edited = True
        self._owned = False
        self._read_gen += 1
        self._model.set_sheet(sheet)
        self._after_set()

    # ------------------------------------------------------------------ sites of the sample sheet

    def _refresh_site_sources(self, state: Any) -> None:
        win = self._window()
        sheet = getattr(win, "sheet", None) if win is not None else None
        path = _opt(state, "metadata")
        if sheet is not None:
            self._set_sites(ft.sites_from_sheet(sheet), ("edited", id(sheet), len(sheet.rows)))
            return
        if state.workflow != "batch" or not path:
            self._set_sites([], ("none", path))
            return
        real = os.path.expanduser(path)
        try:
            stamp = os.path.getmtime(real)
        except OSError:
            self._set_sites([], ("missing", path))
            return
        key = ("file", real, stamp)
        if key == self._sites_key:
            return
        self._tasks.submit("sites", lambda: ft.sites_from_sheet(read_sheet(real)),
                           lambda result, error: self._set_sites(result or [], key) if error is None else self._set_sites([], key))

    def _set_sites(self, sites: List[ft.SiteInfo], key: Any) -> None:
        self._sites_key = key
        self._sites = list(sites)
        self._model.sites = self._sites
        current = self.site_combo.currentText()
        self.site_combo.blockSignals(True)
        self.site_combo.clear()
        self.site_combo.addItem(EVERY_SITE)
        self.site_combo.addItems([s.name for s in self._sites])
        self.site_combo.setCurrentText(current if current else EVERY_SITE)
        self.site_combo.blockSignals(False)
        self._refresh_samples()
        self._model.revalidate()
        self._update_status()

    def site_names(self) -> List[str]:
        return [s.name for s in self._sites]

    def _chosen_site(self) -> str:
        text = self.site_combo.currentText().strip()
        return "" if text == EVERY_SITE else text

    def _refresh_samples(self, _text: str = "") -> None:
        site = self._chosen_site()
        keep = set(self.checked_samples())
        self.samples_list.clear()
        for info in self._sites:
            if site and info.name != site:
                continue
            for sid in info.samples:
                item = QListWidgetItem("%s  (%s%s)" % (sid, info.name, (", %s years BP" % ft._number_text(info.ages[sid])) if info.ages.get(sid) is not None else ""))
                item.setData(Qt.ItemDataRole.UserRole, sid)
                item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
                item.setCheckState(Qt.CheckState.Checked if sid in keep else Qt.CheckState.Unchecked)
                self.samples_list.addItem(item)

    def checked_samples(self) -> List[str]:
        out = []
        for i in range(self.samples_list.count()):
            item = self.samples_list.item(i)
            if item.checkState() == Qt.CheckState.Checked:
                out.append(str(item.data(Qt.ItemDataRole.UserRole)))
        return out

    def _check_samples(self, on: bool) -> None:
        for i in range(self.samples_list.count()):
            self.samples_list.item(i).setCheckState(Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)

    def set_checked_samples(self, ids: Sequence[str]) -> None:
        wanted = set(ids)
        for i in range(self.samples_list.count()):
            item = self.samples_list.item(i)
            item.setCheckState(Qt.CheckState.Checked if str(item.data(Qt.ItemDataRole.UserRole)) in wanted else Qt.CheckState.Unchecked)

    def _apply_scope(self, _index: int = 0) -> None:
        sample = self.scope_combo.currentData() == ft.SCOPE_SAMPLE
        for w in (self.samples_label, self.samples_list, self.samples_side):
            w.setVisible(sample)
        for w in (self.older_label, self.age_min_edit, self.younger_label, self.age_max_edit):
            w.setVisible(not sample)
        self.add_box.updateGeometry()

    # ------------------------------------------------------------------ the taxonomy index

    def _start_index(self, state: Any) -> None:
        files = ft.taxonomy_files(state.options)
        if files is None:
            if self._index_files is not None:                # the run's taxonomy was removed: forget what it gave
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
            # Reading the full taxonomy is slow (about 30 s): wait until the user asks (types or focuses the taxon box, loads a table).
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
        """Start reading the run's taxonomy now when it was held back (a hidden page does not read it until needed)."""
        self._index_demand = True
        if self._index_pending is not None and self._state is not None:
            self._start_index(self._state)

    def eventFilter(self, obj: Any, event: Any) -> bool:  # noqa: N802
        taxon_edit = getattr(self, "taxon_edit", None)           # the page's own content filter fires while it is being built
        if taxon_edit is not None and obj is taxon_edit and event.type() == QEvent.Type.FocusIn:
            self.ensure_index()
        return super().eventFilter(obj, event)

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
        if self.taxon_edit.text().strip():
            self._run_search()

    taxonomy_error = ""

    def set_index(self, index: Optional[ft.TaxonIndex]) -> None:
        """Use an already loaded taxon index (the page otherwise loads the run's taxonomy files itself)."""
        self.index = index
        self._index_state = "ready" if index is not None and index.ready else "none"
        self._model.taxon_index = index
        self._model.revalidate()
        self._update_taxonomy_label()

    def _update_taxonomy_label(self) -> None:
        text = {
            "none": "No NCBI taxonomy is set on the Databases page, so taxa cannot be looked up. A taxon you type is saved "
                    "exactly as typed; use the scientific name or the NCBI taxid.",
            "waiting": "Name lookup loads when you type (takes about 30 s the first time).",
            "loading": "Reading the NCBI taxonomy for the taxon lookup. This can take a minute; the table can be edited meanwhile.",
            "ready": "Taxon lookup is ready: it works offline from the NCBI taxonomy of this run.",
            "failed": "The taxonomy could not be read (%s), so taxa cannot be looked up. A taxon you type is saved as typed." % (self.taxonomy_error or "unknown error"),
        }[self._index_state]
        self.taxonomy_label.setText(text)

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
        if self.index is None or not self.index.ready or self._hit is not None:
            return
        hit = self.index.resolve(self.taxon_edit.text())
        if hit is None:
            first = self.index.search(self.taxon_edit.text(), limit=1)
            hit = first[0] if first else None
        if hit is not None:
            self.choose_hit(hit)

    # ================================================================== adding a taxon

    def _current_entry(self) -> Tuple[Optional[ft.Entry], str]:
        text = self.taxon_edit.text().strip()
        if not text:
            return None, "Type a taxon first."
        evidence = self.evidence_combo.currentText().strip()
        source, notes = self.source_edit.text().strip(), self.notes_edit.text().strip()
        hit = self._hit if self._hit is not None and text in (self._hit.label(), self._hit.name, self._hit.matched) else self._by_label.get(text)
        if hit is not None:
            return ft.entry_from_hit(hit, evidence_type=evidence, source=source, notes=notes), ""
        return ft.entry_from_text(text, evidence_type=evidence, source=source, notes=notes, index=self.index)

    def add_current(self) -> List[int]:
        """Add the taxon typed in the box, with the chosen scope, to the table. Returns the new row numbers."""
        entry, warning = self._current_entry()
        if entry is None:
            self.add_note = warning
            self._update_status()
            return []
        scope = str(self.scope_combo.currentData())
        kwargs: Dict[str, Any] = {"scope": scope}
        if scope == ft.SCOPE_SAMPLE:
            ids = self.checked_samples()
            if not ids:
                self.add_note = "Tick at least one sample to add a record for chosen samples."
                self._update_status()
                return []
            kwargs.update(samples=self._sites, sample_ids=ids,
                          ages={s: a for info in self._sites for s, a in info.ages.items()})
        else:
            kwargs.update(site=self._chosen_site(), age_min=self.age_min_edit.text().strip(), age_max=self.age_max_edit.text().strip())
        added = self._model.add_entry(entry, **kwargs)
        self.add_note = warning
        if added:
            self.add_note = (warning + " " if warning else "") + "Added %d record%s." % (len(added), "" if len(added) == 1 else "s")
            self.taxon_edit.clear()
            self._hit = None
            self.hit_label.setText("")
            self._fit_columns()
            self.table.scrollToBottom()
        self._update_status()
        return added

    # ================================================================== files

    def load_dialog(self) -> None:
        start = os.path.dirname(os.path.expanduser(self._loaded_path)) if self._loaded_path else os.getcwd()
        path, _ = QFileDialog.getOpenFileName(self, "Load a fossil table", start, FILE_FILTER)
        if path:
            self.load_file(path)

    def load_file(self, path: str) -> bool:
        """Make *path* the run's fossil table and show it (after a confirmation when the table has unsaved records)."""
        if path and not self._confirm_replace():
            self.path_field.set_path(self._loaded_path)
            return False
        self._owned = False
        self._loading = True
        try:
            self.path_field.set_path(path)
        finally:
            self._loading = False
        self._set_option(path)
        if path:
            self.ensure_index()                                 # the user chose a table: its names get resolved
        self._load_path(path)
        return True

    def _confirm_replace(self) -> bool:
        if not self._has_unsaved():
            return True
        answer = QMessageBox.question(self, "Replace the table?",
                                      "The table has records that are not saved anywhere. Replace it with the chosen file?",
                                      QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No, QMessageBox.StandardButton.No)
        return answer == QMessageBox.StandardButton.Yes

    def _on_path_changed(self, path: str) -> None:
        if self._loading or self._state is None:
            return
        if path and path != self._loaded_path and not self._confirm_replace():
            self.path_field.set_path(self._loaded_path)
            return
        self._owned = False
        self._set_option(path)
        if path:
            self.ensure_index()
        self._load_path(path)

    def _load_path(self, path: str) -> None:
        if path != self._loaded_path:
            self._owned = False
        self._read_gen += 1
        self._loaded_path = path
        self.read_error = ""
        self.format_error = ""
        self.size_note = ""
        if not path:
            self._model.set_sheet(ft.new_table())
            self._model.sheet().edited = False
            self._after_set()
            return
        real = os.path.expanduser(path)
        if not os.path.isfile(real):
            self.read_error = "the file %s does not exist yet" % path
            self._model.set_sheet(ft.new_table())
            self._model.sheet().edited = False
            self._after_set()
            return
        self.status.setText("reading the table ...")
        gen = self._read_gen
        def job() -> Any:
            sheet = ft.read_table(real)
            return sheet, ft.run_reader_mismatch(real, sheet)

        def done(result: Any, error: Optional[str]) -> None:
            sheet, note = result if (error is None and result is not None) else (None, "")
            self._on_read(path, real, sheet, error, gen, note)

        self._tasks.submit("read", job, done)

    def _on_read(self, path: str, real: str, sheet: Any, error: Optional[str], gen: Optional[int] = None,
                 format_note: str = "") -> None:
        if path != self._loaded_path or (gen is not None and gen != self._read_gen):
            return
        self.format_error = format_note
        if error is not None or sheet is None:
            self.read_error = error or "the file could not be read"
            self._model.set_sheet(ft.new_table())
            self._model.sheet().edited = False
        else:
            self._model.set_sheet(sheet)
            self.size_note = ft.size_warning(real, len(sheet.rows))
        self._after_set()

    def _after_set(self) -> None:
        self._fit_columns()
        self._model.revalidate()
        self._update_status()
        self._update_edit_buttons()

    def _fit_columns(self) -> None:
        auto_fit_columns(self.table, cap=300)

    def save_dialog(self) -> bool:
        start = os.path.expanduser(self._loaded_path) if self._loaded_path else os.path.join(
            os.getcwd(), "%s.fossil_table.tsv" % ((getattr(self._state, "name", "") or "run") if self._state is not None else "run"))
        path, _ = QFileDialog.getSaveFileName(self, "Save the fossil table as", start, SAVE_FILTER)
        if not path:
            return False
        return self.save_as(path)

    def save_as(self, path: str) -> bool:
        """Write the table to *path* (now, so the run has its file) and make that file the run's fossil table."""
        try:
            target = ft.save_table(self._model.sheet(), path)
        except SheetError as exc:
            self.save_message = str(exc)
            QMessageBox.warning(self, "Cannot save", str(exc))
            return False
        self.save_message = "saved to %s" % target
        self._model.sheet().source = target
        self._model.mark_saved()
        self._owned = True
        self._loaded_path = target
        self._loading = True
        try:
            self.path_field.set_path(target)
        finally:
            self._loading = False
        self._set_option(target)
        self._update_status()
        saved_notice.mark_saved(self.status, "%s saved to %s" % (GLYPH_OK, target), target)
        return True

    def flush(self) -> bool:
        """Write the table to its file when this page owns the file (see the module text). True when something was written."""
        if not self._owned or not self._loaded_path or not self._model.sheet().edited:
            return False
        try:
            ft.save_table(self._model.sheet(), self._loaded_path)
        except SheetError as exc:
            self.save_message = str(exc)
            self._update_status()
            return False
        self._model.mark_saved()
        self.save_message = "saved to %s" % self._loaded_path
        self._update_status()
        return True

    def write_template(self, path: str) -> str:
        """Write the fossil template to *path* (a taken name gets a suffix) and show where it went. Returns the path ('' on failure)."""
        target = self.template_bar.write_to(path)
        if not target:
            self.template_message = self.template_bar.status.text()
            return ""
        self.template_message = "Template written to %s" % target
        self.status.setText("%s %s. Fill it in with a spreadsheet program and load it here." % (GLYPH_OK, self.template_message))
        return target

    def _load_filled_template(self, path: str) -> None:
        """A filled template that passed the check: use it as the table of this run."""
        if not self.load_file(path):
            self.template_bar.status.setText("The table was not replaced.")

    # ================================================================== editing

    def _on_model_edited(self) -> None:
        if self._owned and self._loaded_path:
            self._autosave_timer.start()
        self._update_status()
        self.emit_changed("inputs")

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

    def insert_row(self) -> List[int]:
        rows = self.table.selection_rows()
        added = self._model.insert_rows(rows[0] if rows else self._model.rowCount())
        if added and self._model.columnCount():
            self.table.select_block(added[0], 0, 1, self._model.columnCount())
        return added

    def delete_rows(self) -> int:
        return self._model.remove_rows(self.table.selection_rows())

    def problems(self) -> List[ft.Problem]:
        found = ft.validate(self._model.sheet(), sites=self._sites, index=self.index)
        if self.format_error and not self._model.sheet().edited:
            found = [ft.Problem(None, None, "error", self.format_error)] + list(found)
        return found

    # ================================================================== status

    def _update_status(self) -> None:
        sheet = self._model.sheet()
        lines: List[str] = []
        role = ""
        if self.read_error:
            lines.append("%s %s" % (GLYPH_ERROR, self.read_error))
            role = "error"
        elif not sheet.columns or not sheet.rows:
            lines.append("No fossil records yet. Add a taxon below, load a file, or write a template to fill in a spreadsheet program.")
            role = "dim"
        else:
            lines.append("%s %s" % (GLYPH_OK, ft.summarise(sheet)))
            if self._owned and self._loaded_path:
                lines.append("Changes are saved to %s as you make them." % self._loaded_path)
            elif sheet.edited:
                lines.append("%s The table is edited but not saved: use Save fossil table as... so the run uses it. "
                             "The loaded file is not changed." % GLYPH_WARNING)
        probs = self.problems() if sheet.rows else []
        errors = sum(1 for p in probs if p.severity == "error")
        warnings = len(probs) - errors
        if errors or warnings:
            lines.append("%s %s" % (GLYPH_WARNING, "; ".join(
                x for x in ("%d error%s" % (errors, "" if errors == 1 else "s") if errors else "",
                            "%d to check" % warnings if warnings else "") if x)))
        for extra in (self.size_note, self.add_note):
            if extra:
                lines.append(extra)
        self.status.setText("\n".join(lines))
        self.status.setProperty("role", role)
        repolish(self.status)
        shown = [("%s row %d: %s" % (GLYPH_ERROR if p.severity == "error" else GLYPH_WARNING, p.row + 1, p.text))
                 for p in probs if p.row is not None]
        self.issues_label.setText("\n".join(shown[:8] + (["... and %d more" % (len(shown) - 8)] if len(shown) > 8 else [])))
        self.message = "\n".join(lines)
