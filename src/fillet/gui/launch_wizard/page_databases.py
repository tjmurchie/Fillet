"""Databases page (design 6.4): taxonomy, NT BLAST folder, screening database and how the RefKing database is built.

Everything that reads the disk (dates from manifests and folder names, the Kraken layout, the NT index, the heavy
``blastdbcmd -info`` date) runs on the worker and comes back as badge text; nothing is parsed on the GUI thread.
The paths are kept in the shared state under the catalogue ids (``nodes``, ``names``, ``blast-db-dir`` ...). Defaults
are taken from the Paths settings of the main window the first time a fresh run is shown.
"""
from __future__ import annotations

import os
from typing import Any, Dict, List, Optional, Tuple

from qtpy.QtCore import QSettings, Qt, QTimer
from qtpy.QtWidgets import (QButtonGroup, QCheckBox, QComboBox, QFrame, QGridLayout, QGroupBox, QHBoxLayout, QLabel, QPushButton,
                            QRadioButton, QVBoxLayout, QWidget)

from fillet.wizard import dbchoice, pagecore
from fillet.wizard.optionrows import KRAKEN2_WARNING
from fillet.wizard.provenance import DB_CHOICE_KEY
from fillet.wizard.tooltips import tooltip_from_parts

from .style import GLYPH_ERROR, GLYPH_OK, GLYPH_WARNING, SPACE_L, SPACE_M, SPACE_S, repolish
from .widgets.db_status_panel import DbStatusPanel
from .widgets.path_field import PathField, PathListField
from .widgets.registry_box import RegistryBox
from .widgets.scroll_page import WizardPageBase
from .workers import TaskRunner

FACTS_DELAY_MS = 300
# editing one of these by hand ends the link to the registry set that filled them in
CHOICE_OPTIONS = ("nodes", "names", "blast-db-dir", "kraken-db")
SAFE_SCREENERS = ("auto", "krakenuniq")
SCREENERS = SAFE_SCREENERS + ("kraken2",)
_HEAVY_CACHE: Dict[Tuple[str, int], str] = {}


def _opt(state: Any, option_id: str) -> str:
    value = state.options.get(option_id)
    return "" if value in (None, False) else str(value)


def _mtime(path: str) -> int:
    try:
        return int(os.stat(path).st_mtime_ns)
    except OSError:
        return 0


class DatabasesPage(WizardPageBase):
    PAGE_KEY = "databases"
    TITLE = "Databases"
    SUBTITLE = "Choose the three databases Fillet uses: NCBI nt, NCBI taxonomy and the KrakenUniq screening database."
    STAGE = 1
    WORKFLOWS = ("batch", "metagenome", "classify")

    def __init__(self, parent: Optional[QWidget] = None) -> None:
        super().__init__(parent)
        self._state: Any = None
        self._loading = False
        self._workflow = "batch"
        self._prefilled_for: Any = None
        self._tasks = TaskRunner(self)
        self.facts: Any = None
        self.heavy_date = ""
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(FACTS_DELAY_MS)
        self._timer.timeout.connect(self.refresh_facts)
        self.last_selection: Any = None
        self.last_skipped: List[str] = []
        lay = self.content_layout()
        self.registry_box = RegistryBox()
        self.registry_box.combination_chosen.connect(self._on_combination)
        self.db_status = DbStatusPanel(run_paths_fn=self._run_paths, with_notices=True)
        self.db_status.copy_saved_requested.connect(self._copy_saved)
        self.db_status.notice_accepted.connect(self._on_notice_accepted)
        lay.addWidget(self.db_status)
        self._build_databases(lay)              # the plain path fields come first; the registry is a shortcut below them
        lay.addWidget(self.registry_box)
        self._build_reference(lay)
        self.add_stretch()
        self._apply_workflow("batch")

    # ================================================================== construction

    def _field(self, option_id: str, mode: str, filters: str = "", placeholder: str = "", must_exist: bool = True) -> PathField:
        fld = PathField(mode, filters, placeholder=placeholder, must_exist=must_exist)
        fld.set_option_id(option_id)
        fld.changed.connect(lambda text, o=option_id: self._on_path(o, text))
        self.register_field(option_id, fld)
        return fld

    def _note(self) -> QLabel:
        lab = QLabel("")
        lab.setProperty("role", "dim")
        lab.setWordWrap(True)
        lab.setTextFormat(Qt.TextFormat.PlainText)
        return lab

    def _build_databases(self, lay: QVBoxLayout) -> None:
        self.db_block = QGroupBox("Databases")
        self.db_block.setObjectName("dbBlock")
        grid = QGridLayout(self.db_block)
        grid.setHorizontalSpacing(SPACE_M)
        grid.setVerticalSpacing(SPACE_S)
        grid.setColumnStretch(1, 1)
        self._rows: Dict[str, List[QWidget]] = {}
        r = 0

        def add(key: str, label: str, widget: QWidget, note: Optional[QLabel] = None, extra: Optional[QWidget] = None) -> None:
            nonlocal r
            lab = QLabel(label)
            grid.addWidget(lab, r, 0)
            grid.addWidget(widget, r, 1)
            widgets: List[QWidget] = [lab, widget]
            r += 1
            if extra is not None:
                # the extra button sits under the field, beside the note, so the field row keeps its width
                holder = QWidget()
                h = QHBoxLayout(holder)
                h.setContentsMargins(0, 0, 0, 0)
                h.setSpacing(SPACE_S)
                if note is not None:
                    h.addWidget(note, 1)
                    widgets.append(note)
                else:
                    h.addStretch(1)
                h.addWidget(extra, 0, Qt.AlignmentFlag.AlignTop)
                grid.addWidget(holder, r, 1)
                widgets.append(holder)
                r += 1
            elif note is not None:
                grid.addWidget(note, r, 1)
                widgets.append(note)
                r += 1
            self._rows[key] = widgets

        self.nodes = self._field("nodes", "file", "nodes.dmp (nodes.dmp);;All files (*)", "path to nodes.dmp")
        self.nodes_note = self._note()
        add("nodes", "NCBI taxonomy: nodes.dmp", self.nodes, self.nodes_note)
        self.names = self._field("names", "file", "names.dmp (names.dmp);;All files (*)", "path to names.dmp (same folder as nodes.dmp)")
        add("names", "NCBI taxonomy: names.dmp", self.names)

        self.blast = self._field("blast-db-dir", "dir", placeholder="folder that holds the nt BLAST database")
        self.heavy_button = QPushButton("Read date from DB")
        self.heavy_button.setAutoDefault(False)
        self.heavy_button.setToolTip("Ask the BLAST database itself for its snapshot date (runs blastdbcmd; may take a few seconds)")
        self.heavy_button.clicked.connect(self.read_date_from_db)
        self.nt_note = self._note()
        add("blast-db-dir", "NT BLAST database: folder", self.blast, self.nt_note, self.heavy_button)

        self.nt_index = self._field("nt-index", "file", "NT index (*.tsv.gz *.tsv);;All files (*)", "auto: nt_accession_index.tsv.gz in the NT folder")
        self.nt_index_note = self._note()
        add("nt-index", "NT accession index", self.nt_index, self.nt_index_note)

        self.kraken = self._field("kraken-db", "dir", placeholder="folder of the KrakenUniq screening database")
        self.kraken_note = self._note()
        add("kraken-db", "Screening database", self.kraken, self.kraken_note)

        self.screener = QComboBox()
        self.screener.addItems(list(SAFE_SCREENERS))               # Kraken2 is added only after the advanced opt-in below
        self.screener.setProperty("option_id", "screener")
        self.screener.setAccessibleName("Screener")
        self.screener.setToolTip(tooltip_from_parts(
            "Screening tool",
            "Chooses the program that screens the reads against the screening database before alignment.",
            "auto uses KrakenUniq when it is installed. KrakenUniq reports the unique k-mer count of every taxon, which "
            "Fillet uses to drop conserved-sequence false positives.",
            "Choosing krakenuniq instead of auto only makes the choice explicit and fails early when KrakenUniq is missing.",
            "Rarely. Kraken2 is available only through the advanced option below.", flag="--screener", optimised=False))
        self.screener.currentTextChanged.connect(self._on_screener)
        self.register_field("screener", self.screener)
        self.screener_box = QWidget()
        sbox = QVBoxLayout(self.screener_box)
        sbox.setContentsMargins(0, 0, 0, 0)
        sbox.setSpacing(SPACE_S)
        sbox.addWidget(self.screener)
        self.adv_kraken2 = QCheckBox("Advanced: use Kraken2 instead of KrakenUniq")
        self.adv_kraken2.setAccessibleName("Advanced: use Kraken2 instead of KrakenUniq")
        self.adv_kraken2.setToolTip(tooltip_from_parts(
            "Use Kraken2 instead of KrakenUniq",
            "Reveals the Kraken2 option for the screening step, together with a warning about what it costs.",
            effect="Kraken2 gives no unique k-mer counts, so Fillet's unique k-mer and duplication-rate filters cannot be applied.",
            when="Only when KrakenUniq cannot be installed and you hold a Kraken2 database."))
        self.adv_kraken2.toggled.connect(self._on_adv_kraken2)
        sbox.addWidget(self.adv_kraken2)
        self.kraken2_box = QFrame()
        self.kraken2_box.setObjectName("kraken2Warning")
        kbox = QVBoxLayout(self.kraken2_box)
        kbox.setContentsMargins(SPACE_L, 0, 0, 0)
        self.kraken2_warning = QLabel("%s %s" % (GLYPH_WARNING, KRAKEN2_WARNING))
        self.kraken2_warning.setWordWrap(True)
        self.kraken2_warning.setTextFormat(Qt.TextFormat.PlainText)
        self.kraken2_warning.setProperty("role", "warn")
        self.kraken2_warning.setAccessibleName("Kraken2 warning")
        kbox.addWidget(self.kraken2_warning)
        self.kraken2_ack = QCheckBox("I understand and want to use Kraken2")
        self.kraken2_ack.setAccessibleName("Confirm use of Kraken2")
        self.kraken2_ack.setToolTip(tooltip_from_parts(
            "Confirm Kraken2",
            "Selects Kraken2 as the screening tool for this run once ticked, and returns to automatic choice when cleared.",
            effect="Only the minimum read count is applied to the screening report; the unique k-mer minimum and the "
                   "duplication-rate limit are ignored.",
            when="Tick it only after reading the warning above."))
        self.kraken2_ack.toggled.connect(self._on_kraken2_ack)
        kbox.addWidget(self.kraken2_ack)
        self.kraken2_box.setVisible(False)
        sbox.addWidget(self.kraken2_box)
        add("screener", "Screener", self.screener_box)

        self.taxonomy_tsv = self._field("taxonomy-tsv", "file", "TSV (*.tsv *.txt *.gz);;All files (*)", "optional taxonomy mapping file")
        add("taxonomy-tsv", "Taxonomy TSV (optional)", self.taxonomy_tsv)
        self.acc2taxid = self._field("acc2taxid", "file", "Mapping (*.gz *.tsv *.txt *.map);;All files (*)",
                                     "accession to taxid table for the alignment files")
        add("acc2taxid", "Accession to taxid", self.acc2taxid)

        self.consistency = QLabel("")
        self.consistency.setWordWrap(True)
        self.consistency.setTextFormat(Qt.TextFormat.PlainText)
        self.consistency.setAccessibleName("Provenance check")
        grid.addWidget(QLabel("<b>Provenance check</b>"), r, 0, Qt.AlignmentFlag.AlignTop)
        grid.addWidget(self.consistency, r, 1)
        self._rows["consistency"] = []
        lay.addWidget(self.db_block)

    def _build_reference(self, lay: QVBoxLayout) -> None:
        self.ref_block = QGroupBox("RefKing reference database (Stage 2)")
        box = QVBoxLayout(self.ref_block)
        box.setSpacing(SPACE_S)
        self.ref_group = QButtonGroup(self)
        self.radio_shared = QRadioButton("One shared RefKing database (recommended)")
        self.radio_shared.setToolTip("Build one RefKing database for the whole batch and share it between all libraries.")
        self.radio_per = QRadioButton("One RefKing database per library")
        self.radio_per.setToolTip("Build a separate RefKing database for each library (--no-shared-db).")
        self.radio_build = QRadioButton("Build a RefKing database for this sample")
        self.radio_reuse = QRadioButton("Reuse an existing LAST database")
        for rb in (self.radio_shared, self.radio_per, self.radio_build, self.radio_reuse):
            self.ref_group.addButton(rb)
            rb.toggled.connect(self._on_ref_mode)
            box.addWidget(rb)
        self.radio_shared.setProperty("option_id", "shared-db")
        self.radio_per.setProperty("option_id", "shared-db")
        self.radio_reuse.setProperty("option_id", "skip-build-db")
        self.register_field("shared-db", self.radio_shared)
        self.register_field("skip-build-db", self.radio_reuse)
        self.reuse_box = QWidget()
        reuse = QGridLayout(self.reuse_box)
        reuse.setContentsMargins(SPACE_L, 0, 0, 0)
        self.reuse_prefix = self._field("last-db-prefix", "prefix", placeholder="LAST database prefix (the file name without .suf)")
        self.reuse_base = self._field("last-db-prefix-base", "dir", placeholder="folder that holds batch_shared.* (an earlier batch's shared_last_db folder)")
        self.reuse_prefix_label = QLabel("LAST database prefix")
        self.reuse_base_label = QLabel("Base folder")
        reuse.addWidget(self.reuse_prefix_label, 0, 0)
        reuse.addWidget(self.reuse_prefix, 0, 1)
        reuse.addWidget(self.reuse_base_label, 1, 0)
        reuse.addWidget(self.reuse_base, 1, 1)
        reuse.setColumnStretch(1, 1)
        box.addWidget(self.reuse_box)

        grid = QGridLayout()
        grid.setHorizontalSpacing(SPACE_M)
        grid.setVerticalSpacing(SPACE_S)
        grid.addWidget(QLabel("Custom reference FASTA (optional)"), 0, 0, Qt.AlignmentFlag.AlignTop)
        self.custom_fasta = PathListField("FASTA (*.fa *.fasta *.fna *.gz);;All files (*)", caption="Add reference FASTA files")
        self.custom_fasta.set_option_id("custom-ref-fasta")
        self.custom_fasta.changed.connect(lambda paths: self._on_list("custom-ref-fasta", paths))
        self.register_field("custom-ref-fasta", self.custom_fasta)
        grid.addWidget(self.custom_fasta, 0, 1)
        grid.addWidget(QLabel("Taxid map for the custom FASTA"), 1, 0)
        self.custom_map = self._field("custom-ref-taxid-map", "file", "Map (*.tsv *.txt *.csv);;All files (*)", "sequence id to taxid table")
        grid.addWidget(self.custom_map, 1, 1)
        grid.addWidget(QLabel("UniqWeight index (optional)"), 2, 0)
        self.uniq = self._field("uniqueness-index", "file", "SQLite (*.sqlite *.db *.uniqueness);;All files (*)", "auto: built next to the LAST database")
        grid.addWidget(self.uniq, 2, 1)
        note = QLabel("UniqWeight down-weights alignments to conserved positions. Its index is built next to the LAST database; "
                      "set this only to reuse one you built earlier.")
        note.setWordWrap(True)
        note.setProperty("role", "dim")
        grid.addWidget(note, 3, 1)
        grid.setColumnStretch(1, 1)
        box.addLayout(grid)
        self.ref_extras = [self.custom_fasta, self.custom_map]
        lay.addWidget(self.ref_block)

    # ================================================================== state plumbing

    def _write(self, option_id: str, value: Any) -> None:
        if self._loading or self._state is None:
            return
        try:
            if isinstance(value, (str, list)) and not value:
                value = None
            self._state.set_option(option_id, value)
        except KeyError:
            return

    def _on_path(self, option_id: str, text: str) -> None:
        if self._loading:
            return
        self._write(option_id, text.strip())
        if option_id in CHOICE_OPTIONS and self._state is not None and DB_CHOICE_KEY in self._state.provenance:
            dbchoice.clear_choice(self._state)
            self.registry_box.show_choice(None)
        if option_id == "nodes" and not self.names.text():
            guess = pagecore.guess_names_path(text.strip())
            if guess:
                self.names.set_path(guess)
                self._write("names", guess)
        self._timer.start()
        self.emit_changed("databases")

    def _on_list(self, option_id: str, paths: List[str]) -> None:
        self._write(option_id, list(paths))
        self.emit_changed("databases")

    def _on_screener(self, text: str) -> None:
        if self._loading:
            return
        self._write("screener", text)
        if text != "kraken2" and self.kraken2_ack.isChecked():
            self.kraken2_ack.setChecked(False)                      # the choice moved away from Kraken2
        self._timer.start()
        self.emit_changed("databases")

    def _on_adv_kraken2(self, on: bool) -> None:
        """The advanced tick shows the warning; clearing it also withdraws the Kraken2 choice."""
        self.kraken2_box.setVisible(on)
        if not on and self.kraken2_ack.isChecked():
            self.kraken2_ack.setChecked(False)

    def _on_kraken2_ack(self, on: bool) -> None:
        """Ticking 'I understand' is the only way to select Kraken2; clearing it returns to automatic choice."""
        if self._loading:
            return
        if on:
            if self.screener.findText("kraken2") < 0:
                self.screener.addItem("kraken2")
            self.screener.setCurrentText("kraken2")
        else:
            if self.screener.currentText() == "kraken2":
                self.screener.setCurrentText("auto")
            idx = self.screener.findText("kraken2")
            if idx >= 0:
                self.screener.removeItem(idx)

    def _show_screener(self, value: str) -> None:
        """Show *value* in the screener controls; a stored Kraken2 choice opens the advanced section already acknowledged."""
        kraken2 = value == "kraken2"
        idx = self.screener.findText("kraken2")
        if kraken2 and idx < 0:
            self.screener.addItem("kraken2")
        elif not kraken2 and idx >= 0:
            self.screener.removeItem(idx)
        self.screener.setCurrentText(value if value in SCREENERS else "auto")
        self.adv_kraken2.setChecked(kraken2)
        self.kraken2_ack.setChecked(kraken2)
        self.kraken2_box.setVisible(kraken2)

    def _on_ref_mode(self, checked: bool) -> None:
        if not checked or self._loading or self._state is None:
            return
        if self.radio_reuse.isChecked():
            self._write("skip-build-db", True)
            self._write("shared-db", True if self._workflow == "batch" else None)
        else:
            self._state.options.pop("skip-build-db", None)
            if self._workflow == "batch":
                self._write("shared-db", self.radio_shared.isChecked())
        self._sync_reuse_visibility()
        self.emit_changed("databases")

    def _sync_reuse_visibility(self) -> None:
        reuse = self.radio_reuse.isChecked()
        batch = self._workflow == "batch"
        self.reuse_box.setVisible(reuse)
        self.reuse_prefix.setVisible(reuse and not batch)
        self.reuse_prefix_label.setVisible(reuse and not batch)
        self.reuse_base.setVisible(reuse and batch)
        self.reuse_base_label.setVisible(reuse and batch)

    def _apply_workflow(self, workflow: str) -> None:
        self._workflow = workflow
        batch, meta, classify = workflow == "batch", workflow == "metagenome", workflow == "classify"
        shown = {"nodes": True, "names": True, "blast-db-dir": True, "nt-index": not classify, "kraken-db": not classify,
                 "screener": not classify, "taxonomy-tsv": True, "acc2taxid": classify, "consistency": True}
        for key, widgets in self._rows.items():
            for w in widgets:
                w.setVisible(shown.get(key, True))
        self.ref_block.setVisible(not classify)
        self.radio_shared.setVisible(batch)
        self.radio_per.setVisible(batch)
        self.radio_build.setVisible(meta)
        for w in self.ref_extras:
            w.setVisible(True)
        self.ref_block.setTitle("Reference database build (Stage 2)")
        self._sync_reuse_visibility()

    def _prefill_from_settings(self, state: Any) -> bool:
        """Fill empty taxonomy/NT paths of a fresh run from the main window's Paths settings. True when something was set."""
        if self._prefilled_for is state or state.profile_path:
            return False
        self._prefilled_for = state                # once per run, so a second fresh run in the same window is filled too
        s = QSettings("TackleBox", "Fillet")
        defaults = pagecore.settings_path_defaults(str(s.value("paths/ncbiTaxonomy", "") or ""), str(s.value("paths/blastDb", "") or ""))
        changed = False
        try:                                       # the per-user paths file comes first, the Paths settings fill the rest
            from fillet.wizard import userconfig
            user = userconfig.prefill_options(state.workflow)
        except Exception:
            user = {}
        for oid, value in {**defaults, **user}.items():
            if not state.options.get(oid):
                try:
                    state.set_option(oid, value)
                except KeyError:
                    continue
                changed = True
        return changed

    def set_state(self, state: Any) -> None:
        self._state = state
        prefilled = self._prefill_from_settings(state) if state.workflow in self.WORKFLOWS else False
        self._loading = True
        try:
            self._apply_workflow(state.workflow)
            self._load_fields(state)
            self.custom_fasta.set_paths(state.options.get("custom-ref-fasta") or [])
            self._show_screener(str(state.get_option("screener") or "auto") if state.workflow != "classify" else "auto")
            reuse = bool(state.options.get("skip-build-db"))
            if reuse:
                self.radio_reuse.setChecked(True)
            elif state.workflow == "batch":
                (self.radio_per if state.options.get("shared-db") is False else self.radio_shared).setChecked(True)
            else:
                self.radio_build.setChecked(True)
            self._sync_reuse_visibility()
        finally:
            self._loading = False
        self.registry_box.show_choice(state.provenance.get(DB_CHOICE_KEY))
        self.registry_box.refresh()
        self.db_status.invalidate()
        self.refresh_facts()
        if prefilled:
            self.emit_changed("databases")

    def _load_fields(self, state: Any) -> None:
        """Show the path options of *state* in the path fields (silently: nothing is written back)."""
        for fld, oid in ((self.nodes, "nodes"), (self.names, "names"), (self.blast, "blast-db-dir"), (self.nt_index, "nt-index"),
                         (self.kraken, "kraken-db"), (self.taxonomy_tsv, "taxonomy-tsv"), (self.acc2taxid, "acc2taxid"),
                         (self.reuse_prefix, "last-db-prefix"), (self.reuse_base, "last-db-prefix-base"),
                         (self.custom_map, "custom-ref-taxid-map"), (self.uniq, "uniqueness-index")):
            fld.set_path(_opt(state, oid))

    # ================================================================== registry choice

    def _on_combination(self, combo: Any) -> None:
        """The user picked a suggested set: resolve it on the worker, then fill the fields and record the choice."""
        if self._state is None or combo is None:
            return
        ids = {"nt": combo.nt.id if combo.nt else None, "taxonomy": combo.taxonomy.id if combo.taxonomy else None,
               "kraken": combo.kraken.id if combo.kraken else None}
        entries = self.registry_box.entries()
        self._tasks.submit("choose", lambda: dbchoice.select(entries, **ids), self._on_selection)

    def _on_selection(self, selection: Any, error: Optional[str]) -> None:
        state = self._state
        if error is not None or selection is None or state is None:
            self.registry_box.show_skew(("warning", "could not use this set: %s" % (error or "no result")))
            return
        self.last_selection = selection
        self.last_skipped = dbchoice.apply_selection(state, selection)
        self._loading = True
        try:
            self._load_fields(state)
        finally:
            self._loading = False
        self.heavy_date = ""
        level, text = dbchoice.skew_text(selection.skew)
        if selection.problems:
            level, text = "warning", text + "\n" + "; ".join(selection.problems)
        self.registry_box.show_skew((level, text))
        self.registry_box.show_choice(state.provenance.get(DB_CHOICE_KEY))
        self.refresh_facts()
        self.emit_changed("databases")

    def get_state(self, state: Any) -> None:
        """Values are written as they are edited; nothing is left to collect."""
        self._state = state

    # ================================================================== facts (worker)

    def current_values(self) -> Dict[str, str]:
        return {"nodes": self.nodes.text(), "names": self.names.text(), "blast": self.blast.text(), "kraken": self.kraken.text(),
                "screener": self.screener.currentText(), "uniq": self.uniq.text(), "nt_index": self.nt_index.text()}

    def _run_paths(self) -> Dict[str, str]:
        """The folders this run uses, for the status panel (the taxonomy folder is the one holding nodes.dmp)."""
        nodes, names = self.nodes.text().strip(), self.names.text().strip()
        tax = os.path.dirname(nodes) if nodes else (os.path.dirname(names) if names else "")
        return {"nt": self.blast.text().strip(), "taxonomy": tax, "kraken": self.kraken.text().strip()}

    def _set_part(self, part: str, folder: str) -> None:
        """Put one database folder into this run's fields (the change is written to the state like a typed edit)."""
        if not folder:
            return
        if part == "taxonomy":
            self.nodes.set_path(os.path.join(folder, "nodes.dmp"), emit=True)
            self.names.set_path(os.path.join(folder, "names.dmp"), emit=True)
        elif part == "nt":
            self.blast.set_path(folder, emit=True)
        elif part == "kraken" and self._workflow != "classify":
            self.kraken.set_path(folder, emit=True)

    def _copy_saved(self, saved: Any) -> None:
        for part in ("nt", "taxonomy", "kraken"):
            self._set_part(part, str((saved or {}).get(part) or ""))
        self.db_status.set_mode("run")

    def _on_notice_accepted(self, notice: Any) -> None:
        self._set_part(notice.part, notice.new_path)

    def refresh_facts(self) -> None:
        if self.db_status.mode == "run" and self.db_status.isVisible():
            self.db_status.refresh()
        v = self.current_values()
        self._tasks.submit("facts", lambda: pagecore.database_facts(
            v["nodes"] or None, v["names"] or None, v["blast"] or None, v["kraken"] or None, v["screener"] or "auto",
            v["uniq"] or None, v["nt_index"] or None), self._on_facts)

    def _on_facts(self, facts: Any, error: Optional[str]) -> None:
        if error is not None or facts is None:
            self.consistency.setText("%s the databases could not be inspected: %s" % (GLYPH_WARNING, error))
            return
        self.facts = facts
        self.nodes_note.setText(facts.taxonomy)
        nt = facts.nt
        if self.heavy_date:
            nt = (nt + "; " if nt else "") + "snapshot %s (read from the BLAST database)" % self.heavy_date
        self.nt_note.setText(nt)
        self.nt_index_note.setText(("%s %s" % (GLYPH_OK if facts.nt_index_found else GLYPH_WARNING, facts.nt_index)) if facts.nt_index else "")
        self.kraken_note.setText("; ".join(t for t in (facts.kraken, facts.kraken_layout) if t))
        lines: List[str] = []
        glyphs = {"ok": GLYPH_OK, "warning": GLYPH_WARNING, "error": GLYPH_ERROR, "info": ""}
        for level, message in facts.consistency:
            lines.append(("%s %s" % (glyphs.get(level, ""), message)).strip())
        if self.heavy_date and facts.dates:
            known = facts.dates["nt"].get("manifest") or facts.dates["nt"].get("folder")
            if known and known != self.heavy_date:
                lines.append("%s the BLAST database says %s but its %s says %s" % (
                    GLYPH_WARNING, self.heavy_date, "manifest" if facts.dates["nt"].get("manifest") else "folder name", known))
        if not lines:
            lines.append("nothing to compare yet" if not (self.blast.text() or self.kraken.text() or self.nodes.text()) else
                         "dates could not be compared")
        self.consistency.setText("\n".join(lines))
        self.consistency.setProperty("role", "error" if any(level == "error" for level, _ in facts.consistency) else "")
        repolish(self.consistency)

    def read_date_from_db(self) -> None:
        """Run the heavy date check (``blastdbcmd -info``) on the worker; cached per folder and modification time."""
        folder = os.path.expanduser(self.blast.text())
        if not folder:
            return
        key = (folder, _mtime(folder))
        if key in _HEAVY_CACHE:
            self._on_heavy(folder, _HEAVY_CACHE[key], None)
            return
        self.heavy_button.setEnabled(False)
        self.nt_note.setText("reading the snapshot date from the BLAST database ...")

        def work() -> str:
            from fillet import manifest
            return str(manifest.get_nt_snapshot_date(folder))

        def done(result: Any, error: Optional[str]) -> None:
            if error is None and result:
                _HEAVY_CACHE[key] = result
            self._on_heavy(folder, result, error)

        self._tasks.submit("heavy", work, done)

    def _on_heavy(self, folder: str, date: Any, error: Optional[str]) -> None:
        self.heavy_button.setEnabled(True)
        if error is not None or not date:
            self.heavy_date = ""
            self.nt_note.setText("%s the snapshot date could not be read: %s" % (GLYPH_WARNING, error or "no date returned"))
            return
        self.heavy_date = str(date)
        if self.facts is not None:
            self._on_facts(self.facts, None)
        else:
            self.nt_note.setText("snapshot %s (read from the BLAST database)" % self.heavy_date)
