"""Classify dialog — configure and launch Fillet analysis from the GUI."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path
from typing import List, Optional

from qtpy.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QFormLayout, QGroupBox,
    QLabel, QLineEdit, QPushButton, QSpinBox, QDoubleSpinBox,
    QCheckBox, QComboBox, QFileDialog, QTextEdit, QDialogButtonBox,
    QProgressBar, QWidget, QScrollArea, QTabWidget,
    QRadioButton, QButtonGroup, QFrame, QMessageBox,
)
from qtpy.QtCore import Qt, QThread, Signal, QSettings
from qtpy.QtGui import QFont, QTextCursor

from .explainer_widgets import ExplainerButton, explainer_label   # W41a


def _cfg_default(section: str, key: str, fallback):
    """Shipped default of a RELIC-LCA setting, read from the package's default_config.toml so the dialog can
    never drift from the command-line/config defaults (falls back to the literal only if the config is unreadable)."""
    try:
        from ..config import default_config
        v = (default_config().get(section) or {}).get(key)
        return fallback if v is None else type(fallback)(v)
    except Exception:
        return fallback


class RunWorker(QThread):
    line_out = Signal(str)
    finished_ok = Signal()
    finished_err = Signal(str)

    def __init__(self, cmd: List[str]):
        super().__init__()
        self._cmd = cmd

    def run(self) -> None:
        try:
            proc = subprocess.Popen(
                self._cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                text=True, encoding="utf-8", errors="replace",
            )
            assert proc.stdout is not None
            for line in proc.stdout:
                self.line_out.emit(line.rstrip())
            proc.wait()
            if proc.returncode == 0:
                self.finished_ok.emit()
            else:
                self.finished_err.emit(f"Process exited with code {proc.returncode}")
        except Exception as e:
            self.finished_err.emit(str(e))


def _pick_file(parent, title: str, filt: str = "All files (*)") -> str:
    path, _ = QFileDialog.getOpenFileName(parent, title, "", filt)
    return path or ""


def _pick_dir(parent, title: str) -> str:
    return QFileDialog.getExistingDirectory(parent, title) or ""


def _sep() -> QFrame:
    line = QFrame()
    line.setFrameShape(QFrame.HLine)
    line.setFrameShadow(QFrame.Sunken)
    return line


def _infer_sample_id(path: str) -> str:
    """Derive a sample ID from an input FASTQ/FASTA/BAM filename (strips
    known double extensions), mirroring cli.py's infer_sample_id() for
    tabular inputs but covering the raw-read formats this dialog accepts."""
    name = Path(path).name
    for suffix in (
        ".fastq.gz", ".fastq", ".fq.gz", ".fq",
        ".fasta.gz", ".fasta", ".fa.gz", ".fa", ".fna.gz", ".fna",
        ".bam", ".gz",
    ):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return Path(name).stem


class RunAnalysisDialog(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Classify samples")
        self.resize(950, 780)
        self._worker: Optional[RunWorker] = None
        self._settings = QSettings("TackleBox", "Fillet")
        self._build_ui()
        self._restore_paths()

    def _hbox(self, *widgets) -> QWidget:
        w = QWidget()
        h = QHBoxLayout(w)
        h.setContentsMargins(0, 0, 0, 0)
        for wgt in widgets:
            h.addWidget(wgt)
        return w

    def _browse_file(self, field: QLineEdit, filt: str = "All files (*)") -> None:
        p = _pick_file(self, "Select file", filt)
        if p:
            field.setText(p)

    def _browse_dir(self, field: QLineEdit) -> None:
        p = _pick_dir(self, "Select directory")
        if p:
            field.setText(p)

    def _build_ui(self) -> None:
        layout = QVBoxLayout(self)
        banner = QLabel("For batches, databases and saved run profiles use File > New analysis (launch wizard).")
        banner.setObjectName("wizardBanner")
        banner.setWordWrap(True)
        layout.addWidget(banner)

        # ── Mode selector ──────────────────────────────────────────────────
        mode_grp = QGroupBox("Mode")
        mode_h = QHBoxLayout(mode_grp)
        self._mode_new = QRadioButton("Classify new samples")
        self._mode_reclassify = QRadioButton("Reclassify currently open samples  (not yet implemented)")
        self._mode_new.setChecked(True)
        # Not wired to anything: this dialog only ever builds a `fillet
        # metagenome` command from the Input/Output tab's file list (see
        # _build_cmd()) -- there is no code path here that reads a
        # currently-open GUI sample, so selecting this radio would silently
        # run the identical "classify new samples" flow instead of doing
        # anything different. Disabled (matching self._db_prebuilt_radio's
        # "coming soon" treatment below, and main_window.py's
        # reclassify_subtree_dialog(), which shows a "Not yet implemented"
        # message rather than leave a dormant control reachable) so it can't
        # mislead a user into thinking it does something it doesn't.
        self._mode_reclassify.setEnabled(False)
        self._mode_reclassify.setToolTip(
            "Not yet implemented -- selecting this would have no effect: 'Start' "
            "always runs the 'Classify new samples' flow regardless."
        )
        self._mode_grp = QButtonGroup(self)
        self._mode_grp.addButton(self._mode_new)
        self._mode_grp.addButton(self._mode_reclassify)
        mode_h.addWidget(self._mode_new)
        mode_h.addWidget(self._mode_reclassify)
        mode_h.addStretch()
        layout.addWidget(mode_grp)

        tabs = QTabWidget()
        layout.addWidget(tabs, stretch=1)

        # ── Tab 1: Input / Output ──────────────────────────────────────────
        io_tab = QWidget()
        io_layout = QVBoxLayout(io_tab)

        # Input files
        inp_grp = QGroupBox("Input files")
        inp_v = QVBoxLayout(inp_grp)
        inp_btn_row = QHBoxLayout()
        self._btn_add_files = QPushButton("+ Add files…")
        self._btn_add_files.clicked.connect(self._add_input_files)
        self._btn_add_dir = QPushButton("+ Add directory…")
        self._btn_add_dir.clicked.connect(self._add_input_dir)
        self._btn_clear_files = QPushButton("Clear")
        self._btn_clear_files.clicked.connect(self._clear_input_files)
        inp_btn_row.addWidget(self._btn_add_files)
        inp_btn_row.addWidget(self._btn_add_dir)
        inp_btn_row.addWidget(self._btn_clear_files)
        inp_btn_row.addStretch()
        inp_v.addLayout(inp_btn_row)
        self._input_list = QTextEdit()
        self._input_list.setReadOnly(False)
        self._input_list.setPlaceholderText(
            "Add FASTQ/FASTA files above, or type paths (one per line).\n"
            "Supports .fastq, .fastq.gz, .fasta, .fa, .fna, .gz, .bam"
        )
        self._input_list.setFont(QFont("Consolas", 9))
        self._input_list.setFixedHeight(110)
        inp_v.addWidget(self._input_list)
        io_layout.addWidget(inp_grp)

        # Output
        out_grp = QGroupBox("Output")
        out_form = QFormLayout(out_grp)
        self._outdir = QLineEdit()
        btn_out = QPushButton("Browse…")
        btn_out.clicked.connect(lambda: self._browse_dir(self._outdir))
        out_form.addRow("Output directory:", self._hbox(self._outdir, btn_out))
        self._sample_id = QLineEdit()
        self._sample_id.setPlaceholderText("auto-inferred from input filename")
        out_form.addRow("Sample ID:", self._sample_id)
        io_layout.addWidget(out_grp)

        # Preprocessing
        prep_grp = QGroupBox("Preprocessing")
        prep_form = QFormLayout(prep_grp)
        self._dedup_check = QCheckBox(
            "Exact-sequence deduplication  (default ON — uncheck only for special cases)"
        )
        self._dedup_check.setChecked(True)
        self._dedup_check.setToolTip(
            "Removes PCR/optical duplicates by exact sequence identity before alignment.\n"
            "Leaving this enabled is strongly recommended — it reduces alignment noise\n"
            "and prevents inflated read counts from duplicate library molecules.\n"
            "Pass --no-dedup on the CLI to disable."
        )
        prep_form.addRow("", self._dedup_check)
        io_layout.addWidget(prep_grp)

        # Taxonomy
        tax_grp = QGroupBox("Taxonomy (NCBI)")
        tax_form = QFormLayout(tax_grp)
        self._nodes = QLineEdit()
        btn_nodes = QPushButton("Browse…")
        btn_nodes.clicked.connect(lambda: self._browse_file(self._nodes, "nodes.dmp;;All files (*)"))
        tax_form.addRow("nodes.dmp:", self._hbox(self._nodes, btn_nodes))
        self._names = QLineEdit()
        btn_names = QPushButton("Browse…")
        btn_names.clicked.connect(lambda: self._browse_file(self._names, "names.dmp;;All files (*)"))
        tax_form.addRow("names.dmp:", self._hbox(self._names, btn_names))
        io_layout.addWidget(tax_grp)

        # Runtime estimate
        self._estimate_label = QLabel("Configure paths above to estimate runtime.")
        self._estimate_label.setWordWrap(True)
        self._estimate_label.setStyleSheet("color: #8b949e; font-style: italic;")
        self._btn_estimate = QPushButton("Estimate runtime")
        self._btn_estimate.clicked.connect(self._do_estimate)
        est_box = QHBoxLayout()
        est_box.addWidget(self._estimate_label, 1)
        est_box.addWidget(self._btn_estimate)
        io_layout.addLayout(est_box)
        io_layout.addStretch()
        tabs.addTab(io_tab, "Input / Output")

        # ── Tab 2: Aligner & Screening ────────────────────────────────────
        aln_tab = QWidget()
        aln_v = QVBoxLayout(aln_tab)
        _aln_hdr = QHBoxLayout()      # W41a
        _aln_hdr.addWidget(QLabel("About the aligner and pre-screening"))
        _aln_hdr.addWidget(ExplainerButton("run.aligner_screening"))
        _aln_hdr.addStretch()
        aln_v.addLayout(_aln_hdr)

        # Aligner
        aln_grp = QGroupBox("Aligner")
        aln_form = QFormLayout(aln_grp)
        self._aligner_combo = QComboBox()
        self._aligner_combo.addItem("LAST  (recommended — faster, damage-aware)", "last")
        self._aligner_combo.addItem("BLAST  (legacy — slower, high-sensitivity)", "blast")
        self._aligner_combo.setToolTip(
            "The metagenome pipeline always aligns reads with LAST. This choice only switches which database box "
            "is active (LAST DB prefix or BLAST DB); BLAST (legacy) is not used to align here.")
        self._aligner_combo.currentIndexChanged.connect(self._on_aligner_changed)
        aln_form.addRow("Aligner:", self._aligner_combo)

        self._last_db = QLineEdit()
        btn_last_db = QPushButton("Browse…")
        btn_last_db.clicked.connect(lambda: self._browse_file(self._last_db, "All files (*)"))
        aln_form.addRow("LAST DB prefix:", self._hbox(self._last_db, btn_last_db))

        self._blast_db = QLineEdit()
        btn_blast_db = QPushButton("Browse…")
        btn_blast_db.clicked.connect(lambda: self._browse_file(self._blast_db, "BLAST DB (*.nal *.nin);;All (*)"))
        aln_form.addRow("BLAST DB:", self._hbox(self._blast_db, btn_blast_db))

        self._max_target_seqs = QSpinBox()
        self._max_target_seqs.setRange(50, 10000)
        self._max_target_seqs.setValue(2000)
        aln_form.addRow("Max target seqs:", self._max_target_seqs)

        self._evalue = QLineEdit("1e-5")
        aln_form.addRow("E-value cutoff:", self._evalue)

        self._chunk_size = QSpinBox()
        self._chunk_size.setRange(1000, 500000)
        self._chunk_size.setValue(50000)
        aln_form.addRow("FASTA chunk size:", self._chunk_size)

        self._inspection = QCheckBox("Include aligned sequences (needed for damage & alignment viewer)")
        self._inspection.setChecked(True)
        aln_form.addRow("", self._inspection)

        self._resume = QCheckBox("Resume from completed chunks")
        self._resume.setChecked(True)
        aln_form.addRow("", self._resume)

        aln_v.addWidget(aln_grp)

        # Screening
        screen_grp = QGroupBox("Pre-screening (optional)")
        screen_form = QFormLayout(screen_grp)
        self._kraken_check = QCheckBox("KrakenUniq pre-screening (reduces alignment workload)")
        self._kraken_check.setChecked(True)
        screen_form.addRow("", self._kraken_check)
        self._kraken_db = QLineEdit()
        btn_ku_db = QPushButton("Browse…")
        btn_ku_db.clicked.connect(lambda: self._browse_dir(self._kraken_db))
        screen_form.addRow("KrakenUniq DB:", self._hbox(self._kraken_db, btn_ku_db))
        self._kraken_check.toggled.connect(lambda on: self._kraken_db.setEnabled(on))
        aln_v.addWidget(screen_grp)
        aln_v.addStretch()
        tabs.addTab(aln_tab, "Aligner && Screening")   # '&&': a single '&' would be eaten as a keyboard mnemonic

        # ── Tab 3: Reference database ──────────────────────────────────────
        db_tab = QWidget()
        db_v = QVBoxLayout(db_tab)

        db_grp = QGroupBox("Reference database")
        db_vv = QVBoxLayout(db_grp)

        self._db_load_radio = QRadioButton("Load existing database")
        self._db_build_radio = QRadioButton("Build new database from NT  (⚠ can take many hours)")
        self._db_prebuilt_radio = QRadioButton("Use pre-built database  (coming soon)")
        self._db_prebuilt_radio.setEnabled(False)
        self._db_load_radio.setChecked(True)
        db_grp_btn = QButtonGroup(self)
        db_grp_btn.addButton(self._db_load_radio)
        db_grp_btn.addButton(self._db_build_radio)
        db_grp_btn.addButton(self._db_prebuilt_radio)

        db_vv.addWidget(self._db_load_radio)
        db_vv.addWidget(self._db_build_radio)
        db_vv.addWidget(self._db_prebuilt_radio)

        # Build warning
        self._build_warn = QLabel(
            "<b>⚠ Warning:</b> Building a new reference database can take many hours (12–48h+) "
            "depending on the target clade and available CPU cores. "
            "<b>It is strongly recommended to run database builds in a <tt>screen</tt> or "
            "<tt>nohup</tt> terminal</b> rather than through the GUI, so the job continues "
            "if the session disconnects.<br><br>"
            "Reclassifying with an <i>already built</i> database is much faster (minutes–hours)."
        )
        self._build_warn.setWordWrap(True)
        self._build_warn.setStyleSheet(
            "background: #3a2a00; color: #f0c060; border: 1px solid #7a5a00; "
            "border-radius: 4px; padding: 8px;"
        )
        self._build_warn.setVisible(False)
        db_vv.addWidget(self._build_warn)

        db_form = QFormLayout()
        self._db_path = QLineEdit()
        btn_db_path = QPushButton("Browse…")
        btn_db_path.clicked.connect(lambda: self._browse_dir(self._db_path))
        db_form.addRow("DB path / prefix:", self._hbox(self._db_path, btn_db_path))

        self._blast_db2 = QLineEdit()
        btn_blast2 = QPushButton("Browse…")
        btn_blast2.clicked.connect(lambda: self._browse_file(self._blast_db2, "All files (*)"))
        db_form.addRow("Source BLAST DB (for build):", self._hbox(self._blast_db2, btn_blast2))
        db_vv.addLayout(db_form)
        db_v.addWidget(db_grp)

        self._db_load_radio.toggled.connect(self._on_db_mode_changed)
        self._db_build_radio.toggled.connect(self._on_db_mode_changed)

        self._threads = QSpinBox()
        self._threads.setRange(1, 256)
        self._threads.setValue(min(16, os.cpu_count() or 4))
        db_threads_form = QFormLayout()
        db_threads_form.addRow("Threads:", self._threads)
        db_v.addLayout(db_threads_form)
        db_v.addStretch()
        tabs.addTab(db_tab, "Reference Database")

        # ── Tab 4: RELIC-LCA settings ──────────────────────────────────────
        lca_tab = QWidget()
        lca_scroll = QScrollArea()
        lca_scroll.setWidgetResizable(True)
        lca_inner = QWidget()
        lca_form = QFormLayout(lca_inner)
        lca_scroll.setWidget(lca_inner)
        lca_layout = QVBoxLayout(lca_tab)
        _lca_hdr = QHBoxLayout()      # W41a: one "?" for the whole settings group
        _lca_hdr.addWidget(QLabel("About these settings"))
        _lca_hdr.addWidget(ExplainerButton("run.relic_lca"))
        _lca_hdr.addStretch()
        lca_layout.addLayout(_lca_hdr)
        lca_layout.addWidget(lca_scroll)

        self._min_bitscore = QDoubleSpinBox()
        self._min_bitscore.setRange(0, 500)
        self._min_bitscore.setValue(_cfg_default("hit_filters", "min_bitscore", 40.0))
        self._min_bitscore.setToolTip(
            "Alignments scoring below this bitscore are discarded as junk before any taxon is considered. "
            "Raising it removes weak, short or distant hits (fewer false positives, but short ancient reads "
            "may be lost); lowering it keeps more. Default: %g." % self._min_bitscore.value())
        lca_form.addRow(explainer_label("Min bitscore:", "run.min_bitscore"), self._min_bitscore)

        self._top_bs_frac = QDoubleSpinBox()
        self._top_bs_frac.setRange(0.5, 1.0)
        self._top_bs_frac.setSingleStep(0.05)
        self._top_bs_frac.setValue(_cfg_default("hit_filters", "top_bitscore_fraction", 0.80))
        self._top_bs_frac.setToolTip(
            "Hits scoring below this fraction of the read's best bitscore are dropped. The default (%g) keeps hits "
            "within %d%% of the best, a wider candidate set than MEGAN's 0.90; the later scoring, not this cut, "
            "decides between close relatives. Raise it to be stricter about which relatives compete." %
            (self._top_bs_frac.value(), round(self._top_bs_frac.value() * 100))
        )
        lca_form.addRow(explainer_label("Top bitscore fraction:", "run.top_bitscore_fraction"), self._top_bs_frac)

        self._min_aln_len = QSpinBox()
        self._min_aln_len.setRange(0, 500)
        self._min_aln_len.setValue(_cfg_default("hit_filters", "min_aln_len", 24))
        self._min_aln_len.setToolTip(
            "Alignments shorter than this many bases are discarded. Very short alignments match many unrelated "
            "organisms by chance; raising this cuts false positives but loses the shortest ancient fragments. "
            "Default: %d." % self._min_aln_len.value())
        lca_form.addRow(explainer_label("Min alignment length (bp):", "run.min_aln_len"), self._min_aln_len)

        self._min_pident = QDoubleSpinBox()
        self._min_pident.setRange(50, 100)
        self._min_pident.setValue(_cfg_default("hit_filters", "min_pident", 80.0))
        self._min_pident.setToolTip(
            "Alignments below this percent identity are discarded. A floor for junk hits only: damage-corrected "
            "identity is used later when scoring. Raising it favours close matches (fewer misassignments, more "
            "reads left unassigned for diverged taxa). Default: %g." % self._min_pident.value())
        lca_form.addRow(explainer_label("Min % identity:", "run.min_pident"), self._min_pident)

        self._em_iterations = QSpinBox()
        self._em_iterations.setRange(0, 10)
        self._em_iterations.setValue(1)
        self._em_iterations.setToolTip(
            "EM refinement passes. 1 = one pass (default, good for most).\n"
            "0 = disabled (use for very large files >1 GB to avoid memory issues).\n"
            "Damage-aware scoring is unaffected either way -- it runs via a bounded\n"
            "pre-pass antiquity probe independent of this setting.\n"
        )
        lca_form.addRow(explainer_label("EM iterations:", "run.em_iterations"), self._em_iterations)

        self._damage_mode = QComboBox()
        self._damage_mode.addItem("Auto (detect from data)", "auto")
        self._damage_mode.addItem("Ancient (force damage model)", "ancient")
        self._damage_mode.addItem("Modern (no damage adjustment)", "modern")
        _dm = self._damage_mode.findData(str(_cfg_default("damage", "damage_mode", "auto")))
        if _dm >= 0:
            self._damage_mode.setCurrentIndex(_dm)
        self._damage_mode.setToolTip(
            "How damage is treated when scoring. Auto: probe the first reads and apply the ancient-DNA damage "
            "correction only if the sample looks damaged (default). Ancient: always apply it. Modern: never "
            "correct for deamination (use for modern DNA or UDG-treated libraries).")
        lca_form.addRow(explainer_label("Damage mode:", "run.damage_mode"), self._damage_mode)

        self._min_posterior = QDoubleSpinBox()
        self._min_posterior.setRange(0, 1)
        self._min_posterior.setSingleStep(0.05)
        self._min_posterior.setValue(_cfg_default("assignment", "min_node_posterior", 0.65))
        self._min_posterior.setToolTip(
            "Base confidence a read's assignment needs before RELIC-LCA keeps it at a taxon rather than backing "
            "up to a broader ancestor. It applies to ranks without their own threshold: species, genus and family "
            "use stricter values from the configuration (species %g, genus %g, family %g). Raising it gives "
            "fewer, broader calls (fewer false positives, more missed species). Default: %g." %
            (_cfg_default("assignment", "min_posterior_species", 0.78), _cfg_default("assignment", "min_posterior_genus", 0.72),
             _cfg_default("assignment", "min_posterior_family", 0.66), self._min_posterior.value()))
        lca_form.addRow(explainer_label("Min node posterior:", "run.min_node_posterior"), self._min_posterior)

        tabs.addTab(lca_tab, "RELIC-LCA Settings")

        # ── Log panel ─────────────────────────────────────────────────────
        log_grp = QGroupBox("Run log")
        log_layout = QVBoxLayout(log_grp)
        self._log = QTextEdit()
        self._log.setReadOnly(True)
        self._log.setFont(QFont("Consolas", 9))
        self._log.setFixedHeight(160)
        log_layout.addWidget(self._log)

        prog_row = QHBoxLayout()
        self._phase_label = QLabel("")
        self._phase_label.setStyleSheet("color: #8b949e; font-size: 8pt;")
        prog_row.addWidget(self._phase_label)
        self._progress = QProgressBar()
        self._progress.setRange(0, 0)
        self._progress.setVisible(False)
        self._progress.setFixedHeight(16)
        prog_row.addWidget(self._progress, stretch=1)
        log_layout.addLayout(prog_row)
        layout.addWidget(log_grp)

        # ── Buttons ───────────────────────────────────────────────────────
        btn_row = QHBoxLayout()
        self._btn_show_cmd = QPushButton("Show command")
        self._btn_show_cmd.setToolTip("Show the fillet command to run in a terminal / screen session")
        self._btn_show_cmd.clicked.connect(self._show_command)
        btn_row.addWidget(self._btn_show_cmd)
        btn_row.addStretch()

        self._btn_run = QPushButton("Start")
        self._btn_run.setDefault(True)
        self._btn_run.clicked.connect(self._do_run)
        self._btn_close = QPushButton("Close")
        self._btn_close.clicked.connect(self.reject)
        btn_row.addWidget(self._btn_run)
        btn_row.addWidget(self._btn_close)
        layout.addLayout(btn_row)

    def _on_aligner_changed(self) -> None:
        is_last = self._aligner_combo.currentData() == "last"
        self._last_db.setEnabled(is_last)
        self._blast_db.setEnabled(not is_last)

    def _on_db_mode_changed(self) -> None:
        building = self._db_build_radio.isChecked()
        self._build_warn.setVisible(building)
        self._blast_db2.setEnabled(building)

    def _add_input_files(self) -> None:
        paths, _ = QFileDialog.getOpenFileNames(
            self, "Add input files", "",
            "Reads (*.fastq *.fastq.gz *.fasta *.fa *.fna *.gz *.bam);;All files (*)"
        )
        for p in paths:
            self._append_input(p)

    def _add_input_dir(self) -> None:
        d = _pick_dir(self, "Add directory (all FASTQ/FASTA/BAM files)")
        if d:
            for ext in ("*.fastq.gz", "*.fastq", "*.fasta.gz", "*.fasta", "*.fa", "*.bam"):
                for f in Path(d).glob(ext):
                    self._append_input(str(f))

    def _append_input(self, path: str) -> None:
        existing = self._input_list.toPlainText().strip()
        if path not in existing.split("\n"):
            self._input_list.setPlainText((existing + "\n" + path).strip())

    def _clear_input_files(self) -> None:
        self._input_list.clear()

    def _restore_paths(self) -> None:
        s = self._settings
        for key, field in [
            ("runDialog/nodes", self._nodes),
            ("runDialog/names", self._names),
            ("runDialog/blastDb", self._blast_db),
            ("runDialog/lastDb", self._last_db),
            ("runDialog/krakenDb", self._kraken_db),
            ("runDialog/outdir", self._outdir),
        ]:
            val = s.value(key, "")
            if val and field.text() == "":
                field.setText(str(val))

    def _save_paths(self) -> None:
        s = self._settings
        s.setValue("runDialog/nodes", self._nodes.text())
        s.setValue("runDialog/names", self._names.text())
        s.setValue("runDialog/blastDb", self._blast_db.text())
        s.setValue("runDialog/lastDb", self._last_db.text())
        s.setValue("runDialog/krakenDb", self._kraken_db.text())
        s.setValue("runDialog/outdir", self._outdir.text())

    def _input_paths(self) -> List[str]:
        return [p.strip() for p in self._input_list.toPlainText().split("\n") if p.strip()]

    def _input_error(self, inputs: List[str]) -> Optional[str]:
        """Validate the current input-file list against `fillet metagenome`'s
        actual CLI contract (--query takes exactly one FASTA/FASTQ/BAM path
        per invocation -- there is no multi-sample batch mode here)."""
        if not inputs:
            return "Add at least one input file."
        if len(inputs) > 1:
            return (
                "This dialog runs one sample at a time -- 'fillet metagenome' takes a single "
                "input file per invocation. Remove all but one file, or use 'fillet batch' "
                "from the command line to classify multiple samples together."
            )
        return None

    def _build_cmd(self) -> List[str]:
        """Build the fillet metagenome command from current dialog settings."""
        import shutil
        fillet_bin = shutil.which("fillet") or sys.executable

        inputs = self._input_paths()
        if self._input_error(inputs):
            return []

        sample_id = self._sample_id.text().strip() or _infer_sample_id(inputs[0])

        cmd = [fillet_bin, "metagenome"]
        cmd += ["--query", inputs[0]]
        cmd += ["--sample-id", sample_id]
        cmd += ["--outdir", self._outdir.text() or "output"]
        if self._nodes.text():
            cmd += ["--nodes", self._nodes.text()]
        if self._names.text():
            cmd += ["--names", self._names.text()]
        # metagenome always aligns with LAST; --last-db-prefix points at an
        # existing/target subset LAST DB, --blast-db-dir is the source NT
        # BLAST+ database used to build one if it doesn't exist yet -- these
        # are independent inputs, not mutually-exclusive "aligner" choices
        # (there is no --aligner flag on this subcommand).
        # --last-db-prefix: the Reference Database tab's own "DB path /
        # prefix" field (self._db_path) takes priority; the Aligner tab's
        # self._last_db is kept as a fallback for users who only fill that
        # field in.
        last_db_prefix = self._db_path.text().strip() or self._last_db.text().strip()
        if last_db_prefix:
            cmd += ["--last-db-prefix", last_db_prefix]
        # --blast-db-dir: when "Build new database from NT" is selected, the
        # source BLAST DB must come from the Reference Database tab's own
        # "Source BLAST DB (for build)" field (self._blast_db2), NOT the
        # Aligner tab's self._blast_db -- self._blast_db keeps feeding
        # --blast-db-dir only in the non-build-new-db case.
        if self._db_build_radio.isChecked():
            if self._blast_db2.text():
                cmd += ["--blast-db-dir", self._blast_db2.text()]
        elif self._blast_db.text():
            cmd += ["--blast-db-dir", self._blast_db.text()]
        if self._kraken_check.isChecked() and self._kraken_db.text():
            cmd += ["--kraken-db", self._kraken_db.text()]
        if not self._dedup_check.isChecked():
            cmd += ["--no-dedup"]
        cmd += ["--threads", str(self._threads.value())]
        cmd += ["--evalue", self._evalue.text().strip() or "1e-5"]
        cmd += ["--max-target-seqs", str(self._max_target_seqs.value())]
        cmd += ["--chunk-size", str(self._chunk_size.value())]
        if not self._resume.isChecked():
            cmd += ["--no-resume"]
        cmd += ["--min-bitscore", str(self._min_bitscore.value())]
        cmd += ["--top-bitscore-fraction", str(self._top_bs_frac.value())]
        cmd += ["--min-aln-len", str(self._min_aln_len.value())]
        cmd += ["--min-pident", str(self._min_pident.value())]
        cmd += ["--em-iterations", str(self._em_iterations.value())]
        cmd += ["--damage-mode", self._damage_mode.currentData()]
        cmd += ["--min-node-posterior", str(self._min_posterior.value())]
        # NOTE: self._inspection ("Include aligned sequences (needed for
        # damage & alignment viewer)") is intentionally left unwired here.
        # `fillet metagenome` has no --with-inspection-fields/
        # --no-inspection-fields equivalent -- that pair only exists on the
        # run-align/run-blast/workflow subcommands. metagenome's LAST path
        # (metagenome.py's run_chunked_alignment call) always emits MAF
        # output with with_inspection_fields left at its hardcoded default
        # of True, and MAF format inherently carries the full pairwise
        # alignment -- there is no CLI flag on this subcommand for this
        # checkbox to control today.
        return cmd

    def _show_command(self) -> None:
        err = self._input_error(self._input_paths())
        if err:
            QMessageBox.warning(self, "Missing input", err)
            return
        cmd = self._build_cmd()
        if not cmd:
            QMessageBox.warning(self, "Missing input", "Add at least one input file.")
            return
        cmd_str = " \\\n  ".join(cmd)
        msg = QMessageBox(self)
        msg.setWindowTitle("Command to run")
        msg.setText(
            "Copy this command and run it in a <b>screen</b> or <b>nohup</b> terminal "
            "for long jobs (e.g. database builds):"
        )
        msg.setDetailedText(cmd_str)
        msg.setTextInteractionFlags(Qt.TextSelectableByMouse)
        msg.exec()

    def _do_estimate(self) -> None:
        self._estimate_label.setText("Runtime estimation: configure input + DB paths first.")

    def _do_run(self) -> None:
        if self._worker and self._worker.isRunning():
            self._worker.terminate()
            self._worker.wait(2000)
            self._worker = None
            self._btn_run.setText("Start")
            self._progress.setVisible(False)
            return

        if self._db_build_radio.isChecked():
            ret = QMessageBox.warning(
                self, "Long-running operation",
                "Building a new reference database can take <b>12–48+ hours</b>.<br><br>"
                "It is strongly recommended to run database builds in a <b>screen</b> or "
                "<b>nohup</b> terminal instead. Use 'Show command' to copy the command.<br><br>"
                "Do you want to continue running inside the GUI anyway?",
                QMessageBox.Yes | QMessageBox.No,
                QMessageBox.No,
            )
            if ret != QMessageBox.Yes:
                return

        err = self._input_error(self._input_paths())
        if err:
            QMessageBox.warning(self, "Missing input", err)
            return
        cmd = self._build_cmd()
        if not cmd:
            QMessageBox.warning(self, "Missing input", "Add at least one input file and configure the output directory.")
            return

        self._save_paths()
        self._log.clear()
        self._log.append(f"<b>Running:</b> {' '.join(cmd[:4])} …")
        self._progress.setVisible(True)
        self._btn_run.setText("Stop")
        self._phase_label.setText("Running…")

        self._worker = RunWorker(cmd)
        self._worker.line_out.connect(self._on_line)
        self._worker.finished_ok.connect(self._on_ok)
        self._worker.finished_err.connect(self._on_err)
        self._worker.start()

    def _on_line(self, line: str) -> None:
        self._log.append(line)
        self._log.moveCursor(QTextCursor.End)

    def _on_ok(self) -> None:
        self._progress.setVisible(False)
        self._btn_run.setText("Start")
        self._phase_label.setText("Completed successfully.")
        self._log.append("<br><b style='color:#50b840'>Done.</b>")

    def _on_err(self, msg: str) -> None:
        self._progress.setVisible(False)
        self._btn_run.setText("Start")
        self._phase_label.setText("Failed.")
        self._log.append(f"<br><b style='color:#e03838'>Error: {msg}</b>")


class ReclassifySubtreeDialog(QDialog):
    """Re-classify reads under a specific subtree with refined settings."""

    def __init__(self, db, taxids: List[str], taxon_name: str, parent=None):
        super().__init__(parent)
        self.setWindowTitle(f"Reclassify — {taxon_name}")
        self.resize(700, 500)
        self.result_sqlite: Optional[str] = None
        self._db = db
        self._taxids = taxids
        self._worker: Optional[RunWorker] = None
        self._build_ui(taxon_name)

    def _build_ui(self, taxon_name: str) -> None:
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel(
            f"Re-classify reads assigned under <b>{taxon_name}</b> "
            f"({len(self._taxids)} taxon(s)) with a refined reference database."
        ))

        form = QFormLayout()
        self._last_db = QLineEdit()
        btn_db = QPushButton("Browse…")
        btn_db.clicked.connect(lambda: self._browse(self._last_db))
        row = QWidget()
        h = QHBoxLayout(row)
        h.setContentsMargins(0, 0, 0, 0)
        h.addWidget(self._last_db)
        h.addWidget(btn_db)
        form.addRow("LAST DB prefix:", row)

        self._outdir = QLineEdit()
        btn_out = QPushButton("Browse…")
        btn_out.clicked.connect(lambda: self._browse_dir(self._outdir))
        row2 = QWidget()
        h2 = QHBoxLayout(row2)
        h2.setContentsMargins(0, 0, 0, 0)
        h2.addWidget(self._outdir)
        h2.addWidget(btn_out)
        form.addRow("Output directory:", row2)

        self._threads = QSpinBox()
        self._threads.setRange(1, 256)
        self._threads.setValue(min(8, os.cpu_count() or 4))
        form.addRow("Threads:", self._threads)
        layout.addLayout(form)

        self._log = QTextEdit()
        self._log.setReadOnly(True)
        self._log.setFont(QFont("Consolas", 9))
        layout.addWidget(self._log)

        self._progress = QProgressBar()
        self._progress.setRange(0, 0)
        self._progress.setVisible(False)
        layout.addWidget(self._progress)

        btns = QDialogButtonBox()
        self._btn_run = btns.addButton("Run", QDialogButtonBox.AcceptRole)
        self._btn_run.clicked.connect(self._do_run)
        btns.addButton(QDialogButtonBox.Close).clicked.connect(self.reject)
        layout.addWidget(btns)

    def _browse(self, field: QLineEdit) -> None:
        p, _ = QFileDialog.getOpenFileName(self, "Select file", "", "All files (*)")
        if p:
            field.setText(p)

    def _browse_dir(self, field: QLineEdit) -> None:
        p = QFileDialog.getExistingDirectory(self, "Select directory")
        if p:
            field.setText(p)

    def _do_run(self) -> None:
        last_db = self._last_db.text().strip()
        outdir = self._outdir.text().strip()
        if not last_db or not outdir:
            QMessageBox.warning(self, "Missing fields", "Specify the LAST DB prefix and output directory.")
            return
        import shutil
        fillet_bin = shutil.which("fillet") or sys.executable
        cmd = [
            fillet_bin, "classify",
            "--last-db", last_db,
            "--outdir", outdir,
            "--threads", str(self._threads.value()),
        ]
        self._log.clear()
        self._log.append(f"<b>Running:</b> {' '.join(cmd)}")
        self._progress.setVisible(True)
        self._worker = RunWorker(cmd)
        self._worker.line_out.connect(lambda line: self._log.append(line))
        self._worker.finished_ok.connect(lambda: self._on_done(outdir))
        self._worker.finished_err.connect(lambda msg: self._log.append(f"<b style='color:red'>Error: {msg}</b>"))
        self._worker.start()

    def _on_done(self, outdir: str) -> None:
        self._progress.setVisible(False)
        import glob
        hits = (glob.glob(str(Path(outdir) / "*.fillet"))
                or glob.glob(str(Path(outdir) / "*.viewer.sqlite")))
        if hits:
            self.result_sqlite = hits[0]
            self.accept()
        else:
            self._log.append("<b style='color:orange'>Done but no .fillet file found in output directory.</b>")
