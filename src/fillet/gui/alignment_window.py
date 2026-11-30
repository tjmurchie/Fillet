"""Large, resizable per-species alignment window (Geneious-like), separate from the small bottom
"Read Alignment Inspector" (which stays unchanged).

Entry point::

    from fillet.gui.alignment_window import open_alignment_window
    win = open_alignment_window(parent, db_path_or_provider, taxon_id, sample=None, accession=None,
                                taxon_name=None)

Integration hook for the main window (lead adds later; 3 lines)::

    from .alignment_window import open_alignment_window
    win = open_alignment_window(self, self._db, taxid, sample=sample, taxon_name=name)
    win.coverageViewChanged.connect(self._coverage_panel_highlight_window)   # optional (acc, start1, end1)

Signals: ``coverageViewChanged(acc, start1, end1)`` (debounced, fires as the view moves),
``openInCoveragePlot(acc, start1, end1)`` (toolbar button) and ``ledgerRequested(read_id, sample)``
(read popup button).  ``AlignmentWindow.goto(acc, start1, end1)`` lets the coverage plot drive the view.
"""
from __future__ import annotations

import os
import re
from pathlib import Path
from typing import List, Optional, Tuple

from qtpy.QtCore import QEvent, QRectF, Qt, QTimer, Signal
from qtpy.QtCore import QSettings
from qtpy.QtGui import QFont, QGuiApplication, QTextOption
from qtpy.QtWidgets import (QAction, QActionGroup, QCheckBox, QComboBox, QDialog, QFileDialog, QGridLayout, QHBoxLayout, QLabel,
                            QLineEdit, QMainWindow, QMessageBox, QPlainTextEdit, QProgressBar, QPushButton,
                            QScrollBar, QTextBrowser, QToolBar, QVBoxLayout, QWidget)

from ..alnview import annot as _annot
from ..alnview.provider import AlignmentProvider, ReadRow
from ..alnview.refdb import SETTINGS_KEY as DB_SETTINGS_KEY
from ..alnview.refdb import normalise_db_path
from .alignment_canvas import AlignmentCanvas, LEFT as CANVAS_LEFT
from .alignment_options import (COLOR_MODES, CONSENSUS_STYLES, DISPLAY_MODES, FONT_SIZES, MISMATCH_STYLES,
                                READ_ORDERS, ROW_HEIGHTS, RULER_UNITS, ViewOptions)
from .alignment_palette import BASE_SCHEME_NAMES, current_palette
from .alignment_workers import AnnotationFetchWorker, IndexWorker, OverviewWorker, TaxonIndexWorker
from .explainer_widgets import ExplainerButton

#: label of the button that opens this window (the bottom-panel header imports it; W61)
LARGE_VIEW_LABEL = "Large view alignment"
POPUP_WIDTH = 820
POPUP_MAX_WIDTH = 1100
LAZY_CONFIRM_READS = 100_000                # W56: node bigger than this asks before indexing just that node
INDEX_AUTOSTART_MAX_BYTES = 1_000_000_000  # W41a: bigger files ask (Build / Cancel) before building the sidecar index
_OPEN: list = []          # strong refs so a parentless window is not garbage collected
_GOTO_RE = re.compile(r"^\s*(?:(\S+?):)?\s*([\d,]+)\s*(?:(?:-|\.\.|–)\s*([\d,]+))?\s*$")


def parse_goto(text: str) -> Optional[Tuple[Optional[str], int, Optional[int]]]:
    """'15000', '15000-15700', 'ACC:15000-15700' -> (acc|None, start1, end1|None); None if not a coordinate."""
    m = _GOTO_RE.match(text or "")
    if not m:
        return None
    a = int(m.group(2).replace(",", ""))
    b = int(m.group(3).replace(",", "")) if m.group(3) else None
    return m.group(1), a, b


def format_alignment_block(ref: str, read: str, start1: int, width: int = 80) -> str:
    """Pairwise text block (ref / match bars / read) in forward-reference orientation."""
    lines: List[str] = []
    pos = start1
    for i in range(0, len(ref), width):
        r, q = ref[i:i + width], read[i:i + width]
        mid = "".join("|" if a == b and a != "-" else " " for a, b in zip(r, q))
        n_ref = sum(1 for c in r if c != "-")
        lines.append(f"{pos:>10,}  {r}")
        lines.append(f"{'':>10}  {mid}")
        lines.append(f"{'':>10}  {q}")
        lines.append("")
        pos += n_ref
    return "\n".join(lines)


def format_read_info(info: dict, include_alignment: bool = True) -> str:
    """Plain-text popup content (also what the Copy button puts on the clipboard).  With
    ``include_alignment=False`` the fixed-width pairwise block is left out (the popup shows it in its own pane)."""
    def f(v, nd=None):
        if v is None or v == "":
            return "-"
        if nd is not None and isinstance(v, (int, float)):
            return f"{v:.{nd}f}"
        return str(v)
    out = [
        f"Read: {f(info.get('read_id'))}",
        f"Length: {f(info.get('read_len'))}   Strand: {f(info.get('strand'))}"
        + ("" if info.get("strand_resolved") else "   (strand unresolved: not stored in this file and not yet "
                                                   "looked up in the reference database)"),
        f"Reference: {f(info.get('accession'))}  {f(info.get('ref_start'))}-{f(info.get('ref_end'))}",
        f"Hit taxon: {f(info.get('hit_taxon'))} (taxid {f(info.get('hit_taxid'))})",
        f"Identity: {f(info.get('pident'), 2)}%   Mismatches: {f(info.get('n_mismatch'))}   Gaps: {f(info.get('n_gap'))}"
        f"   Aligned length: {f(info.get('aln_len'))}",
        f"Bitscore: {f(info.get('bitscore'), 1)}   E-value: {f(info.get('evalue'))}   Hit posterior: "
        f"{f(info.get('hit_posterior'), 3)}",
        f"MAPQ-like posterior (read): {f(info.get('posterior'), 3)}   Entropy: {f(info.get('entropy'), 3)}",
        f"Assigned: {f(info.get('assigned_name'))} (taxid {f(info.get('assigned_taxid'))}, "
        f"{f(info.get('assigned_rank'))})   Status: {f(info.get('status'))}",
        f"Final taxon (ledger): {f(info.get('final_name'))} (taxid {f(info.get('final_taxid'))})   "
        f"Filter reason: {f(info.get('filter_reason'))}",
        f"Reason: {f(info.get('reason'))}",
        f"Damage: C>T at 5' ends: {len(info.get('damage_ct_5p_positions') or [])} "
        f"(positions {info.get('damage_ct_5p_positions') or []}); G>A at 3' ends: "
        f"{len(info.get('damage_ga_3p_positions') or [])} (positions {info.get('damage_ga_3p_positions') or []})   "
        f"[hit damage_ct_5p={f(info.get('damage_ct_5p'))} damage_ga_3p={f(info.get('damage_ga_3p'))}]",
    ]
    if info.get("events"):
        out.append("Events: " + ", ".join(f"{e['type']}@{e['pos']}({e['ref']}>{e['read']})" for e in info["events"]))
    aln = info.get("alignment")
    if aln and include_alignment:
        out.append("")
        out.append(format_alignment_block(aln["ref"], aln["read"], aln["start"]))
    oh = info.get("other_hits") or []
    if oh:
        out.append(f"Other hits ({len(oh)}):")
        for h in oh[:12]:
            out.append(f"  {h.get('accession')}  {h.get('taxon')}  bits={f(h.get('bitscore'), 1)} "
                       f"pident={f(h.get('pident'), 1)} post={f(h.get('hit_posterior'), 3)}")
    return "\n".join(out)


class ReadPopup(QDialog):
    ledgerRequested = Signal(str, str)

    def __init__(self, info: dict, parent=None):
        super().__init__(parent)
        self.info = info
        self.setWindowTitle(f"Read {info.get('read_id')}")
        self.resize(POPUP_WIDTH, 600)
        self.setMaximumWidth(POPUP_MAX_WIDTH)             # a long 'Reason' line wraps instead of widening the dialog
        self.setModal(False)
        lay = QVBoxLayout(self)
        self.text = format_read_info(info)                # full text (what Copy details puts on the clipboard)
        self.view = QPlainTextEdit(self)                  # details: word-wrapped, selectable
        self.view.setReadOnly(True)
        self.view.setLineWrapMode(QPlainTextEdit.WidgetWidth)
        self.view.setWordWrapMode(QTextOption.WrapAtWordBoundaryOrAnywhere)
        self.view.setTextInteractionFlags(Qt.TextSelectableByMouse | Qt.TextSelectableByKeyboard)
        self.view.setFont(QFont("DejaVu Sans Mono", 9))
        self.view.setPlainText(format_read_info(info, include_alignment=False))
        lay.addWidget(self.view, 3)
        aln = info.get("alignment")
        self.aln_view: Optional[QPlainTextEdit] = None
        if aln:                                           # fixed-width pairwise block keeps its columns (own pane)
            lay.addWidget(QLabel("Alignment (reference forward; | = match):", self))
            self.aln_view = QPlainTextEdit(self)
            self.aln_view.setReadOnly(True)
            self.aln_view.setLineWrapMode(QPlainTextEdit.NoWrap)
            self.aln_view.setTextInteractionFlags(Qt.TextSelectableByMouse | Qt.TextSelectableByKeyboard)
            self.aln_view.setFont(QFont("DejaVu Sans Mono", 9))
            self.aln_view.setPlainText(format_alignment_block(aln["ref"], aln["read"], aln["start"]))
            lay.addWidget(self.aln_view, 2)
        row = QHBoxLayout()
        for label, fn in (("Copy details", self.copy_details), ("Copy reason", self.copy_reason),
                          ("Copy alignment", self.copy_alignment), ("Copy read id", self.copy_id),
                          ("Copy aligned read (FASTA)", self.copy_fasta), ("Jump to ledger row", self._ledger)):
            b = QPushButton(label, self)
            b.clicked.connect(lambda _=False, f=fn: f())
            row.addWidget(b)
        row.addStretch(1)
        c = QPushButton("Close", self)
        c.clicked.connect(self.close)
        row.addWidget(c)
        lay.addLayout(row)

    def copy_details(self) -> None:
        QGuiApplication.clipboard().setText(self.text)

    def copy_reason(self) -> None:
        QGuiApplication.clipboard().setText(str(self.info.get("reason") or ""))

    def copy_alignment(self) -> None:
        aln = self.info.get("alignment")
        QGuiApplication.clipboard().setText(format_alignment_block(aln["ref"], aln["read"], aln["start"])
                                            if aln else "")

    def copy_id(self) -> None:
        QGuiApplication.clipboard().setText(str(self.info.get("read_id") or ""))

    def fasta(self) -> str:
        aln = self.info.get("alignment")
        seq = aln["read"].replace("-", "") if aln else ""
        return f">{self.info.get('read_id')} ref={self.info.get('accession')}:{self.info.get('ref_start')}-" \
               f"{self.info.get('ref_end')} strand={self.info.get('strand')}\n{seq}\n"

    def copy_fasta(self) -> None:
        QGuiApplication.clipboard().setText(self.fasta())

    def _ledger(self) -> None:
        lk = self.info.get("ledger_link") or {}
        self.ledgerRequested.emit(str(lk.get("read_id") or ""), str(lk.get("sample_id") or ""))


class AlignmentWindow(QMainWindow):
    coverageViewChanged = Signal(str, int, int)
    openInCoveragePlot = Signal(str, int, int)
    ledgerRequested = Signal(str, str)

    def __init__(self, provider: Optional[AlignmentProvider], taxid, sample: Optional[str] = None,
                 accession: Optional[str] = None, *, taxon_name: Optional[str] = None, parent=None,
                 own_provider: bool = False, autostart: bool = True, settings: Optional[QSettings] = None,
                 provider_factory=None):
        """``provider_factory`` (W68): build the provider in a worker when the window starts instead of here, so the
        window appears at once (opening the .fillet, finding the BLAST DB and the taxon name each cost a second or more
        on a network drive); ``provider`` is then None until the factory has run."""
        super().__init__(parent)
        self.settings = settings if settings is not None else QSettings("TackleBox", "Fillet")
        self.provider = provider
        self._provider_factory = provider_factory
        self._fetch_workers: list = []
        self.last_fetch_error: Optional[str] = None
        self.taxid = taxid
        self.sample = sample
        self.want_accession = accession
        self.own_provider = own_provider
        self.taxon_name = taxon_name or (provider.taxon_name(taxid) if provider is not None else None) or str(taxid)
        self.refs: list = []
        self.popups: list = []
        self._index_worker: Optional[IndexWorker] = None
        self._taxon_worker: Optional[TaxonIndexWorker] = None
        self._partial_ready = False
        self._overview_worker: Optional[OverviewWorker] = None
        self._closed = False                     # W66: set first thing in closeEvent; worker slots ignore late signals
        self._superseded_workers: list = []      # W66: replaced overview workers that may still be reading the provider
        self._themed = False
        self._open_jid = 0
        self._open_meta: dict = {}
        self._open_workers: list = []
        self._open_gen = 0                       # W68: bumped by Cancel / close: results of older open steps are dropped
        self._open_step = ""
        self._canvas_text = ""
        self.preview: Optional[list] = None      # W68: references from the precomputed GUI cache while the index builds
        self.setAttribute(Qt.WA_DeleteOnClose, True)
        self.setWindowTitle(f"Alignment: {self.taxon_name} (taxid {taxid})" + (f"  -  {sample}" if sample else ""))
        self.resize(1320, 860)
        self._apply_saved_db()
        self._build_ui()
        self.canvas.opts = ViewOptions.load(self.settings)     # W61: remembered view choices
        self._sync_controls()
        self.refresh_theme()
        self._link_timer = QTimer(self)
        self._link_timer.setSingleShot(True)
        self._link_timer.setInterval(150)
        self._link_timer.timeout.connect(self._emit_link)
        self._pending_link: Optional[Tuple[str, int, int]] = None
        if autostart:
            QTimer.singleShot(0, self.start)

    # ---------------------------------------------------------------------- ui
    def _build_ui(self) -> None:
        self.canvas = AlignmentCanvas(self)
        self.vbar = QScrollBar(Qt.Vertical, self)
        self.hbar = QScrollBar(Qt.Horizontal, self)          # W61: bound to the view range (bp)
        self.hbar.setToolTip("Scroll along the reference (the bar is the visible range).")
        central = QWidget(self)
        g = QGridLayout(central)
        g.setContentsMargins(0, 0, 0, 0)
        g.setSpacing(0)
        g.addWidget(self.canvas, 0, 0)
        g.addWidget(self.vbar, 0, 1)
        hb = QWidget(self)
        hl = QHBoxLayout(hb)
        hl.setContentsMargins(CANVAS_LEFT, 0, 0, 0)         # the bar sits under the plot area, not the track labels
        hl.addWidget(self.hbar)
        g.addWidget(hb, 1, 0)
        g.setRowStretch(0, 1)
        g.setColumnStretch(0, 1)
        self.setCentralWidget(central)

        tb = QToolBar("Alignment", self)
        tb.setMovable(False)
        self.addToolBar(tb)
        tb.addWidget(QLabel(" Reference: ", self))
        self.ref_combo = QComboBox(self)
        self.ref_combo.setMinimumWidth(470)
        self.ref_combo.setToolTip("References (accessions/contigs) hit by this taxon, most reads first.")
        tb.addWidget(self.ref_combo)
        self.scope_combo = QComboBox(self)
        self.scope_combo.addItem("Reads assigned to this taxon", "assigned")
        self.scope_combo.addItem("All hits on this reference", "any")
        tb.addWidget(self.scope_combo)
        tb.addSeparator()
        for text, tip, fn in (("+", "Zoom in (+ key or mouse wheel)", lambda: self.canvas.zoom(1.5)),
                              ("-", "Zoom out (- key or mouse wheel)", lambda: self.canvas.zoom(1 / 1.5)),
                              ("Fit", "Whole reference (0 / Home)", self.canvas.fit)):
            b = QPushButton(text, self)
            b.setFixedWidth(40 if text != "Fit" else 46)
            b.setToolTip(tip)
            b.clicked.connect(lambda _=False, f=fn: f())
            tb.addWidget(b)
        tb.addSeparator()
        tb.addWidget(QLabel(" Colour: ", self))
        self.color_combo = QComboBox(self)
        self.color_combo.addItems(list(COLOR_MODES))
        tb.addWidget(self.color_combo)
        self.damage_check = QCheckBox("Damage colours", self)
        self.damage_check.setChecked(True)
        self.damage_check.setToolTip("Terminal C>T (within 10 bp of the read 5' end) and G>A (3' end) mismatches are\n"
                                     "coloured separately.  Rules are applied in read orientation, so they never\n"
                                     "depend on the strand.  Off = every mismatch has one colour.")
        tb.addWidget(self.damage_check)
        self.genes_check = QCheckBox("Genes", self)
        self.genes_check.setChecked(True)
        tb.addWidget(self.genes_check)
        self.addToolBarBreak()
        tb = QToolBar("View", self)                          # W61: Geneious-style display choices
        tb.setMovable(False)
        self.addToolBar(tb)

        def _combo(label: str, items, tip: str, key: str) -> QComboBox:
            tb.addWidget(QLabel(f" {label}: ", self))
            cb = QComboBox(self)
            cb.addItems([str(i) if i else "Auto" for i in items])
            cb.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)   # long names must not push
            cb.setMinimumContentsLength(14 if key == "base_scheme" else 10)            # the other controls off the bar
            cb.setToolTip(tip)
            cb.currentIndexChanged.connect(lambda _i, k=key, c=cb, it=list(items): self._combo_option(k, it[c.currentIndex()]))
            tb.addWidget(cb)
            return cb
        self.display_combo = _combo("Display", DISPLAY_MODES, "Dots for matches, every letter, or letters only where the "
                                    "read differs from the reference.", "display_mode")
        self.scheme_combo = _combo("Bases", BASE_SCHEME_NAMES, "Colours of the A/C/G/T letters.", "base_scheme")
        self.mismatch_combo = _combo("Mismatch", MISMATCH_STYLES, "How a mismatching letter is highlighted.",
                                     "mismatch_style")
        self.order_combo = _combo("Order", READ_ORDERS, "How reads are stacked: by start (packed), or grouped by "
                                  "identity, posterior, strand or damage.", "read_order")
        tb.addWidget(QLabel("   (row height, font size, ruler units, tracks: View and Tracks menus)", self))
        self.addToolBarBreak()
        tb = QToolBar("Navigate", self)
        tb.setMovable(False)
        self.addToolBar(tb)
        tb.addWidget(QLabel(" Go to: ", self))
        self.goto_edit = QLineEdit(self)
        self.goto_edit.setPlaceholderText("goto 15000 | 15000-15700 | ACC:1-500 | read id")
        self.goto_edit.setMinimumWidth(260)
        self.goto_edit.returnPressed.connect(self._goto_clicked)
        tb.addWidget(self.goto_edit)
        gb = QPushButton("Go", self)
        gb.clicked.connect(self._goto_clicked)
        tb.addWidget(gb)
        tb.addSeparator()
        self.link_btn = QPushButton("Show in coverage plot", self)
        self.link_btn.setToolTip("Ask the coverage plot to show this window (emits openInCoveragePlot).")
        self.link_btn.clicked.connect(self._open_in_coverage)
        tb.addWidget(self.link_btn)
        self.export_btn = QPushButton("Export PNG/SVG", self)
        self.export_btn.setToolTip("Export the current view on the export theme (light by default).")
        self.export_btn.clicked.connect(self.export_dialog)
        tb.addWidget(self.export_btn)
        self.db_btn = QPushButton("Reference database...", self)
        self.db_btn.setToolTip("Choose the NT BLAST database used to look up read strands and reference letters.")
        self.db_btn.clicked.connect(lambda _=False: self.choose_reference_db())
        tb.addWidget(self.db_btn)
        self.annot_btn = QPushButton("Fetch annotations", self)
        self.annot_btn.setToolTip("Download the GenBank features (genes, CDS, rRNA, tRNA) of this reference from NCBI. "
                                  "Asks first; nothing is downloaded automatically.")
        self.annot_btn.clicked.connect(lambda _=False: self.fetch_annotations_dialog("efetch"))
        tb.addWidget(self.annot_btn)
        self.explain_btn = ExplainerButton("alignment.window", self)     # W41a
        tb.addWidget(self.explain_btn)
        self._build_menus()

        sb = self.statusBar()
        self.status_label = QLabel("", self)
        self.hover_label = QLabel("", self)
        self.strand_btn = QPushButton("", self)              # W61: strand-lookup state; click = choose the reference DB
        self.strand_btn.setFlat(True)
        self.strand_btn.setVisible(False)
        self.strand_btn.clicked.connect(lambda _=False: self.choose_reference_db())
        sb.addWidget(self.status_label, 1)
        sb.addPermanentWidget(self.strand_btn)
        sb.addPermanentWidget(self.hover_label)
        self.progress = QProgressBar(self)
        self.progress.setMaximumWidth(260)
        self.progress.setVisible(False)
        self.cancel_btn = QPushButton("Cancel", self)
        self.cancel_btn.setVisible(False)
        self.cancel_btn.clicked.connect(self.cancel_index)
        self.index_btn = QPushButton("Index whole file in background (streamlined, may take minutes)", self)
        self.index_btn.setToolTip("Only the selected taxon is indexed so far (lazy mode).")
        self.index_btn.setVisible(False)
        self.index_btn.clicked.connect(lambda _=False: self.start_full_index())
        self.busy_label = QLabel("", self)                   # W68: the loading step in progress ('Indexing taxon ...')
        self.busy_label.setVisible(False)
        self.step_label_text = ""
        sb.addPermanentWidget(self.busy_label)
        sb.addPermanentWidget(self.index_btn)
        sb.addPermanentWidget(self.progress)
        sb.addPermanentWidget(self.cancel_btn)
        self.canvas.busyChanged.connect(self._canvas_busy)

        self.ref_combo.currentIndexChanged.connect(self._ref_changed)
        self.scope_combo.currentIndexChanged.connect(self._scope_changed)
        self.color_combo.currentTextChanged.connect(self._color_changed)
        self.damage_check.toggled.connect(self._damage_toggled)
        self.genes_check.toggled.connect(self._genes_toggled)
        self.vbar.valueChanged.connect(self.canvas.set_vscroll)
        self.canvas.vscrollChanged.connect(self._vscroll_changed)
        self.hbar.valueChanged.connect(self.canvas.set_hscroll)
        self.canvas.hscrollChanged.connect(self._hscroll_changed)
        self.canvas.strandStateChanged.connect(self._strand_state_changed)
        self.canvas.optionsChanged.connect(self._options_changed)
        self.canvas.dbRequested.connect(lambda: self.choose_reference_db())
        self.canvas.statusText.connect(self.status_label.setText)
        self.canvas.hoverText.connect(self.hover_label.setText)
        self.canvas.readClicked.connect(self.show_read)
        self.canvas.viewChanged.connect(self._view_changed)

    def refresh_theme(self) -> None:
        pal = current_palette()
        css = (f"QMainWindow, QWidget {{ background:{pal.panel.name()}; color:{pal.text.name()}; }} "
               f"QToolBar {{ background:{pal.panel.name()}; border-bottom:1px solid {pal.border.name()}; spacing:4px; }} "
               f"QComboBox, QLineEdit, QPushButton {{ background:{pal.bg.name()}; color:{pal.text.name()}; "
               f"border:1px solid {pal.border.name()}; padding:2px 6px; }} "
               f"QPushButton:hover {{ border-color:{pal.highlight.name()}; }} "
               f"QComboBox QAbstractItemView {{ background:{pal.bg.name()}; color:{pal.text.name()}; }} "
               f"QStatusBar {{ background:{pal.panel.name()}; color:{pal.dim.name()}; }}")
        self.setStyleSheet(css)
        self.canvas.update()

    def changeEvent(self, e):                                        # noqa: N802
        super().changeEvent(e)
        if e.type() in (QEvent.PaletteChange, QEvent.ApplicationPaletteChange) and not self._themed:
            self._themed = True
            try:
                self.refresh_theme()
            finally:
                self._themed = False

    # ------------------------------------------------------------------ startup
    def estimate_payload_bytes(self) -> int:
        """Size of the .fillet file (the read-payload table is nearly all of it): the work the index build must read."""
        try:
            return int(Path(str(self.provider.path)).stat().st_size)
        except Exception:
            return 0

    def _ask_build_index(self, size_bytes: int) -> bool:
        """Large file: ask before the one-pass index build (a QMessageBox with Build / Cancel). Returns True to build."""
        gb = size_bytes / 1e9
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Question)
        box.setWindowTitle("Build alignment index?")
        box.setText(f"This file is {gb:.1f} GB. The large alignment window needs a one-time index "
                    "(a side file next to the .fillet) built by reading every read payload once.")
        box.setInformativeText("On a network drive that can take many minutes and read about "
                               f"{gb:.1f} GB. The build can be cancelled and resumes later. Build it now?")
        build = box.addButton("Build index", QMessageBox.AcceptRole)
        box.addButton("Cancel", QMessageBox.RejectRole)
        box.setDefaultButton(build)
        box.exec()
        return box.clickedButton() is build

    # ---------------------------------------------------- W56 lazy per-taxon path
    def _ask_big_node(self, n_reads: int) -> str:
        """Very large node: 'node' (index it anyway), 'whole' (whole file), or 'cancel'."""
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Question)
        box.setWindowTitle("Large node")
        box.setText(f"{self.taxon_name} has about {n_reads:,} reads (including descendants).")
        box.setInformativeText("Indexing just this node reads only its reads (not the whole file) but may still take "
                               "a few minutes. The window renders as soon as it finishes; the index is kept.")
        node = box.addButton("Index this node", QMessageBox.AcceptRole)
        whole = box.addButton("Index whole file", QMessageBox.ActionRole)
        box.addButton("Cancel", QMessageBox.RejectRole)
        box.setDefaultButton(node)
        box.exec()
        b = box.clickedButton()
        return "node" if b is node else ("whole" if b is whole else "cancel")

    def _start_lazy(self, ready: Optional[bool] = None, n: Optional[int] = None) -> None:
        """Large file: index only the selected taxon's reads (partial sidecar) and render immediately.  *ready* / *n*
        come from the opening probe (run off the GUI thread); without them they are computed here (old callers)."""
        prov = self.provider
        if ready is None:
            ready = prov.taxon_ready(self.taxid)
        if ready:
            self._on_index_ready()
            return
        if n is None:
            try:
                n = prov.count_node_reads(self.taxid)
            except Exception:
                n = 0
        self._start_preview()
        if n >= LAZY_CONFIRM_READS:
            choice = self._ask_big_node(n)
            if choice == "cancel":
                self.canvas.set_message("Alignment index not built. Close and reopen the window to be asked again.")
                return
            if choice == "whole":
                self.start_full_index(force=True, ask=False)
                return
        self.canvas.set_message(f"Indexing only the reads of {self.taxon_name} ({n:,} reads) ...")
        self._set_open_step("Indexing taxon ...")
        self.progress.setRange(0, 100)
        self.progress.setValue(0)
        self.progress.setVisible(True)
        self.cancel_btn.setVisible(True)
        w = TaxonIndexWorker(self.provider, self.taxid, self)
        w.progress.connect(self._taxon_index_progress)
        w.finishedTaxon.connect(self._taxon_index_done)
        w.failed.connect(self._index_failed)
        self._taxon_worker = w
        w.start()

    def _taxon_index_progress(self, a: int, b: int) -> None:
        if self._closed:                 # W66: a queued signal delivered after closeEvent must not touch the closed provider (PyQt aborts on a slot exception)
            return
        self.progress.setValue(int(100 * a / max(1, b)))
        self.status_label.setText(f"Indexing this taxon: {a:,} / {b:,}")

    def _taxon_index_done(self, complete: bool) -> None:
        if self._closed:                 # W66: a queued signal delivered after closeEvent must not touch the closed provider (PyQt aborts on a slot exception)
            return
        self.progress.setVisible(False)
        self.cancel_btn.setVisible(False)
        self._open_step = ""
        self._refresh_busy()
        if complete:
            self._on_index_ready()
        else:
            self.canvas.set_message("Indexing cancelled (progress is kept and resumes next time).")

    def _update_index_btn(self) -> None:
        full = self.provider.index_complete()
        self.index_btn.setVisible(not full)
        if not full:
            cs = self.provider.coverage_summary()
            self.index_btn.setToolTip(f"Only the selected taxon is indexed ({cs['reads_indexed']:,} reads). "
                                      "'All hits on this reference' and other taxa need the whole-file index.")

    def start_full_index(self, force: bool = False, ask: bool = True) -> None:
        """Index the whole file (merges with the partial index; background; cancellable; resumable)."""
        if self.provider.index_complete():
            self._on_index_ready()
            return
        size = self.estimate_payload_bytes()
        if ask and not force and size >= INDEX_AUTOSTART_MAX_BYTES and not self._ask_build_index(size):
            return
        self._index_whole_file()

    def start(self, force: bool = False) -> None:
        """Open: the probe (index state, file size, taxon coverage, node read count: each can be seconds on a network
        drive) runs in a worker; the window shows 'Opening ...' meanwhile and never blocks."""
        self.canvas.set_message("Opening the alignment ...")
        if self.provider is None and self._provider_factory is not None:
            def build(cancelled):
                return self._provider_factory()

            def built(prov, err):
                if err or prov is None:
                    self.canvas.set_message("Could not open the file: " + (err or "no provider"))
                    return
                self.provider = prov
                self._apply_saved_db()
                if not taxon_given:
                    try:
                        self.taxon_name = prov.taxon_name(self.taxid) or self.taxon_name
                    except Exception:
                        pass
                    self.setWindowTitle(f"Alignment: {self.taxon_name} (taxid {self.taxid})"
                                        + (f"  -  {self.sample}" if self.sample else ""))
                self.start(force)
            taxon_given = self.taxon_name != str(self.taxid)
            self._run_open_job("provider", build, built, "Opening the file ...")
            return

        def probe(cancelled):
            prov = self.provider
            info = {"complete": prov.index_complete(), "size": self.estimate_payload_bytes(), "ready": False, "n": None}
            if info["complete"]:
                info["ready"] = True
            elif info["size"] >= INDEX_AUTOSTART_MAX_BYTES and not force:
                info["ready"] = bool(prov.taxon_ready(self.taxid))
                if not info["ready"] and not cancelled():
                    try:
                        info["n"] = prov.count_node_reads(self.taxid)
                    except Exception:
                        info["n"] = 0
            return info

        def done(info, err):
            if err or info is None:
                self.canvas.set_message("Could not open the alignment: " + (err or "no answer"))
                return
            if info["complete"]:
                self._on_index_ready()
            elif info["size"] >= INDEX_AUTOSTART_MAX_BYTES and not force:
                self._start_lazy(ready=info["ready"], n=info["n"] or 0)   # W56: no blocking whole-file prompt
            else:
                self._index_whole_file()
        self._run_open_job("open", probe, done, "Opening: checking the alignment index ...")

    def _start_preview(self) -> None:
        """While the per-taxon index builds: take the reference list and the whole-reference depth from the precomputed
        GUI cache (``gui_cov_ref``) when the file has one, so the window can show the best reference at once."""
        def job(cancelled):
            return self.provider.cached_reference_preview(self.taxid, self.sample)

        def done(refs, err):
            if not refs or self._partial_ready or self.canvas.accession:
                return
            self.preview = refs
            best = refs[0]
            if not self.want_accession:
                self.want_accession = best["accession"]
            self.canvas.set_preview(best)
            self.canvas.set_message(f"Indexing the reads of {self.taxon_name} ... best reference {best['accession']} "
                                    f"({best['length']:,} bp, {best['n_reads']:,} reads; depth from the precomputed cache)")
        self._run_open_job("preview", job, done)

    def _index_whole_file(self) -> None:
        if self._taxon_worker is not None and self._taxon_worker.isRunning():
            self._taxon_worker.cancel()
            self._taxon_worker.wait(5000)
        if self._partial_ready:
            self.status_label.setText("Indexing the whole file in the background; this view stays usable ...")
        else:
            self.canvas.set_message("Building the alignment index (one pass over the read payloads; resumable)...")
        self.progress.setRange(0, 100)
        self.progress.setValue(0)
        self.progress.setVisible(True)
        self.cancel_btn.setVisible(True)
        self.index_btn.setEnabled(False)
        self._index_worker = IndexWorker(self.provider, self)
        self._index_worker.progress.connect(self._index_progress)
        self._index_worker.finishedIndex.connect(self._index_done)
        self._index_worker.failed.connect(self._index_failed)
        self._index_worker.start()

    def cancel_index(self) -> None:
        """Cancel button: stop the index builds and supersede the background jobs (their results are dropped)."""
        for w in (self._index_worker, self._taxon_worker):
            if w is not None and w.isRunning():
                w.cancel()
        self._open_gen += 1
        self.canvas.cancel_jobs()
        self._open_step = ""
        self._canvas_text = ""
        self._refresh_busy()
        if self.canvas.accession is None and not self._partial_ready:
            self.canvas.set_message("Cancelled. Close and reopen the window to start again.")

    # ---------------------------------------------------------------- W68 busy / steps
    def _run_open_job(self, kind: str, fn, on_done, step: str = "") -> None:
        """Run *fn(cancelled)* off the GUI thread (a window-level job: probes, reference lists, cache preview).
        ``on_done(result, error)`` runs on the GUI thread unless Cancel/close superseded it.  FILLET_ALN_SYNC_LOAD=1
        runs it inline (older tests)."""
        gen = self._open_gen
        if os.environ.get("FILLET_ALN_SYNC_LOAD", "") == "1":
            try:
                res, err = fn(lambda: gen != self._open_gen), ""
            except Exception as exc:
                res, err = None, f"{type(exc).__name__}: {exc}"
            if gen == self._open_gen and not self._closed:
                on_done(res, err)
            return
        from .alignment_workers import JobWorker
        self._open_jid += 1
        jid = self._open_jid
        self._open_meta[jid] = (kind, gen, on_done, step)
        w = JobWorker(kind, jid, fn, is_current=lambda: gen == self._open_gen and not self._closed)
        self._open_workers = [x for x in self._open_workers if x.isRunning()] + [w]
        if step:
            self._set_open_step(step)
        w.done.connect(self._on_open_job_done)
        w.start()

    def _on_open_job_done(self, kind: str, jid: int, res, err: str) -> None:
        meta = self._open_meta.pop(jid, None)
        if meta is None or self._closed:
            return
        _k, gen, on_done, step = meta
        if gen != self._open_gen:
            return
        if step and self._open_step == step:
            self._set_open_step("")
        on_done(res, err)

    def _index_running(self) -> bool:
        return any(w is not None and w.isRunning() for w in (self._index_worker, self._taxon_worker))

    def _set_open_step(self, text: str) -> None:
        self._open_step = text
        self._refresh_busy()

    def _canvas_busy(self, text: str) -> None:
        if self._closed:
            return
        self._canvas_text = text
        self._refresh_busy()

    def _refresh_busy(self) -> None:
        """Bottom bar: the current loading step (text + an indeterminate bar + Cancel) while anything is in flight."""
        txt = "; ".join(x for x in (self._open_step, self._canvas_text) if x)
        self.step_label_text = txt
        self.busy_label.setText(txt)
        self.busy_label.setVisible(bool(txt))
        if self._index_running():
            return                                   # the determinate index progress owns the bar
        if txt:
            self.progress.setRange(0, 0)
            self.progress.setVisible(True)
            self.cancel_btn.setVisible(True)
        else:
            self.progress.setVisible(False)
            self.cancel_btn.setVisible(False)

    def _index_progress(self, a: int, b: int) -> None:
        if self._closed:                 # W66: a queued signal delivered after closeEvent must not touch the closed provider (PyQt aborts on a slot exception)
            return
        self.progress.setValue(int(100 * a / max(1, b)))
        self.status_label.setText(f"Building alignment index: {a:,} / {b:,}")

    def _index_done(self, complete: bool) -> None:
        if self._closed:                 # W66: a queued signal delivered after closeEvent must not touch the closed provider (PyQt aborts on a slot exception)
            return
        self.progress.setVisible(False)
        self.cancel_btn.setVisible(False)
        self.index_btn.setEnabled(True)
        if complete:
            if self._partial_ready:          # background merge finished: keep the current view, enable 'all hits'
                self.status_label.setText("Whole-file index complete: 'All hits on this reference' is available.")
                self._update_index_btn()
            else:
                self._on_index_ready()
        elif self._partial_ready:
            self.status_label.setText("Whole-file indexing cancelled (progress is kept and resumes next time).")
        else:
            self.canvas.set_message("Index build cancelled (partial progress is kept and resumes next time).")

    def _index_failed(self, msg: str) -> None:
        if self._closed:                 # W66: a queued signal delivered after closeEvent must not touch the closed provider (PyQt aborts on a slot exception)
            return
        self.progress.setVisible(False)
        self.cancel_btn.setVisible(False)
        self.index_btn.setEnabled(True)
        if self._partial_ready:
            self.status_label.setText("Alignment index failed: " + msg)
        else:
            self.canvas.set_message("Alignment index failed: " + msg)

    def _on_index_ready(self) -> None:
        self.canvas.set_message(None)
        self._partial_ready = True
        self._load_refs()
        self._update_index_btn()

    def _load_refs(self) -> None:
        """Reference list of the taxon (grouped SQL on the sidecar + 3 breadth scans), computed off the GUI thread."""
        scope = self.scope_combo.currentData() or "assigned"
        if not self.canvas.accession and not self.canvas.message:
            self.canvas.set_message("Loading references ...")

        def job(cancelled):
            prov = self.provider
            refs = prov.references_for_taxon(self.taxid, self.sample, scope=scope)
            if not refs and scope == "assigned" and prov.index_complete():
                refs = prov.references_for_taxon(self.taxid, self.sample, scope="any")
            return refs

        def done(refs, err):
            if err or refs is None:
                self.canvas.set_message((err or "no references").replace("IndexNotReady: ", ""))
                return
            self._fill_refs(refs, scope)
        self._run_open_job("refs", job, done, "Loading references ...")

    def _fill_refs(self, refs, scope: str) -> None:
        self.canvas.clear_preview()
        self.canvas.message = None
        self.refs = refs
        self.ref_combo.blockSignals(True)
        self.ref_combo.clear()
        for r in refs:
            ln = f"{r.length:,} bp" if r.length else "length ?"
            tag = "  RefSeq" if r.is_refseq else ""
            star = "  (primary)" if r.is_primary else ""
            self.ref_combo.addItem(f"{r.accession}   {r.n_assigned if scope == 'assigned' else r.n_hits:,} reads"
                                   f"   {ln}{tag}{star}", r.accession)
        self.ref_combo.blockSignals(False)
        if not refs:
            self.canvas.set_context(self.provider, self.taxid, self.sample, None, scope)
            self.canvas.set_message("No indexed alignments for this taxon (reads without gapped alignment strings?).")
            return
        idx = 0
        if self.want_accession:
            for i, r in enumerate(refs):
                if r.accession == self.want_accession:
                    idx = i
        self.ref_combo.setCurrentIndex(idx)
        self._ref_changed()

    # ---------------------------------------------------------------- handlers
    def _ref_changed(self, *_a) -> None:
        acc = self.ref_combo.currentData()
        if not acc:
            return
        scope = self.scope_combo.currentData() or "assigned"
        self.canvas.color_mode = self.color_combo.currentText()
        self.canvas.damage_colour = self.damage_check.isChecked()
        self.canvas.show_genes = self.genes_check.isChecked()
        self.canvas.set_context(self.provider, self.taxid, self.sample, acc, scope)
        if self.canvas.ref_len:
            if self._overview_worker is not None:
                try:
                    self._overview_worker.ready.disconnect()
                except Exception:
                    pass
                # W66: remember it so closeEvent can wait for it before the provider's connection is closed
                self._superseded_workers = [x for x in self._superseded_workers if x.isRunning()]
                if self._overview_worker.isRunning():
                    self._superseded_workers.append(self._overview_worker)
            w = OverviewWorker(self.provider, self.taxid, acc, self.canvas.ref_len, self.sample, scope, parent=self)
            w.ready.connect(self._overview_ready)
            self._overview_worker = w
            w.start()

    def _overview_ready(self, acc: str, edges, depth) -> None:
        if self._closed:                 # W66: a queued signal delivered after closeEvent must not touch the closed provider (PyQt aborts on a slot exception)
            return
        if acc == self.canvas.accession:
            self.canvas.set_overview(edges, depth)

    def _scope_changed(self, *_a) -> None:
        if (self.scope_combo.currentData() or "assigned") == "any" and not self.provider.index_complete():
            # 'All hits on this reference' spans reads assigned to OTHER taxa: only the whole-file index has them.
            self.scope_combo.blockSignals(True)
            self.scope_combo.setCurrentIndex(max(0, self.scope_combo.findData("assigned")))
            self.scope_combo.blockSignals(False)
            self.status_label.setText("'All hits on this reference' needs the whole-file index "
                                      "(use the 'Index whole file' button).")
            return
        keep = self.ref_combo.currentData()
        self.want_accession = keep
        self._load_refs()

    def _color_changed(self, t: str) -> None:
        self.canvas.set_option("color_mode", t)

    def _damage_toggled(self, on: bool) -> None:
        self.canvas.set_option("damage_colour", bool(on))

    def _genes_toggled(self, on: bool) -> None:
        self.canvas.set_option("show_genes", bool(on))

    def _vscroll_changed(self, mx: int, page: int, val: int) -> None:
        self.vbar.blockSignals(True)
        self.vbar.setRange(0, mx)
        self.vbar.setPageStep(max(1, page))
        self.vbar.setValue(val)
        self.vbar.blockSignals(False)

    def _hscroll_changed(self, mx: int, page: int, val: int) -> None:
        """View range -> horizontal bar (range = reference length minus the visible span; page = visible span)."""
        self.hbar.blockSignals(True)
        self.hbar.setRange(0, mx)
        self.hbar.setPageStep(max(1, page))
        self.hbar.setSingleStep(max(1, page // 10))
        self.hbar.setValue(val)
        self.hbar.blockSignals(False)

    # ------------------------------------------------------------ view options (W61)
    def _combo_option(self, key: str, value) -> None:
        self.canvas.set_option(key, value)

    def _check_option(self, key: str, on: bool) -> None:
        self.canvas.set_option(key, bool(on))

    def _build_menus(self) -> None:
        mb = self.menuBar()
        self._opt_actions: dict = {}                    # (option, value) -> QAction, kept in step with canvas.opts
        view = mb.addMenu("&View")

        def choice_menu(title: str, key: str, values) -> None:
            m = view.addMenu(title)
            grp = QActionGroup(self)
            grp.setExclusive(True)
            for v in values:
                a = QAction(str(v) if v != 0 else "Automatic", self, checkable=True)
                a.triggered.connect(lambda _c=False, k=key, val=v: self.canvas.set_option(k, val))
                grp.addAction(a)
                m.addAction(a)
                self._opt_actions[(key, v)] = a

        def check_action(menu, title: str, key: str) -> None:
            a = QAction(title, self, checkable=True)
            a.triggered.connect(lambda on, k=key: self.canvas.set_option(k, bool(on)))
            menu.addAction(a)
            self._opt_actions[(key, None)] = a

        choice_menu("Display mode", "display_mode", DISPLAY_MODES)
        choice_menu("Base colours", "base_scheme", BASE_SCHEME_NAMES)
        choice_menu("Mismatch highlight", "mismatch_style", MISMATCH_STYLES)
        choice_menu("Read colour", "color_mode", COLOR_MODES)
        choice_menu("Read order", "read_order", READ_ORDERS)
        choice_menu("Row height", "row_height", ROW_HEIGHTS)
        choice_menu("Font size", "font_size", FONT_SIZES)
        choice_menu("Ruler units", "ruler_units", RULER_UNITS)
        view.addSeparator()
        check_action(view, "Background shading by identity", "identity_shade")
        check_action(view, "Damage colours", "damage_colour")
        check_action(view, "Highlight read under the cursor", "hover_highlight")
        check_action(view, "Crosshair column and position readout", "crosshair")
        tracks = mb.addMenu("&Tracks")
        for title, key in (("Overview strip", "show_overview"), ("Coverage track", "show_coverage"),
                           ("Reference row", "show_reference"), ("Consensus / logo row", "show_consensus"),
                           ("Gene / annotation track", "show_genes")):
            check_action(tracks, title, key)
        tracks.addSeparator()
        m = tracks.addMenu("Consensus style")
        grp = QActionGroup(self)
        for v in CONSENSUS_STYLES:
            a = QAction(v, self, checkable=True)
            a.triggered.connect(lambda _c=False, val=v: self.canvas.set_option("consensus_style", val))
            grp.addAction(a)
            m.addAction(a)
            self._opt_actions[("consensus_style", v)] = a
        ann = mb.addMenu("&Annotations")
        a = QAction("Fetch annotations from NCBI (efetch)...", self)
        a.triggered.connect(lambda _c=False: self.fetch_annotations_dialog("efetch"))
        ann.addAction(a)
        self.flyguide_action = QAction("Fetch annotations with FlyGuide extract_barcode_loci.py...", self)
        self.flyguide_action.setEnabled(_annot.flyguide_available())
        self.flyguide_action.triggered.connect(lambda _c=False: self.fetch_annotations_dialog("flyguide"))
        ann.addAction(self.flyguide_action)
        ann.addSeparator()
        a = QAction("Reference database...", self)
        a.triggered.connect(lambda _c=False: self.choose_reference_db())
        ann.addAction(a)
        exp = mb.addMenu("&Export")
        for title, ext in (("Export view as PNG...", ".png"), ("Export view as SVG...", ".svg")):
            a = QAction(title, self)
            a.triggered.connect(lambda _c=False, e=ext: self.export_dialog(e))
            exp.addAction(a)

    def _sync_controls(self) -> None:
        """Show canvas.opts in every combo / check / menu action without firing their handlers."""
        o = self.canvas.opts
        for cb, key, items in ((self.display_combo, "display_mode", DISPLAY_MODES),
                               (self.scheme_combo, "base_scheme", BASE_SCHEME_NAMES),
                               (self.mismatch_combo, "mismatch_style", MISMATCH_STYLES),
                               (self.order_combo, "read_order", READ_ORDERS)):
            cb.blockSignals(True)
            cb.setCurrentIndex(list(items).index(getattr(o, key)))
            cb.blockSignals(False)
        self.color_combo.blockSignals(True)
        self.color_combo.setCurrentText(o.color_mode)
        self.color_combo.blockSignals(False)
        for chk, v in ((self.damage_check, o.damage_colour), (self.genes_check, o.show_genes)):
            chk.blockSignals(True)
            chk.setChecked(v)
            chk.blockSignals(False)
        for (key, val), act in self._opt_actions.items():
            cur = getattr(o, key)
            act.blockSignals(True)
            act.setChecked(bool(cur) if val is None else cur == val)
            act.blockSignals(False)

    def _options_changed(self) -> None:
        """A view option changed: keep the controls in step and remember the choice."""
        self._sync_controls()
        self.canvas.opts.save(self.settings)
        try:
            self.settings.sync()
        except Exception:
            pass

    # ------------------------------------------------------- reference database (W61)
    def _apply_saved_db(self) -> None:
        """The remembered ``alignment/blastdb`` choice outranks $FILLET_NT_BLASTDB, the file's recorded DB and the
        standard location (the provider already applied those)."""
        if self.provider is None:
            return
        try:
            saved = self.settings.value(DB_SETTINGS_KEY, "")
        except Exception:
            saved = ""
        prefix = normalise_db_path(str(saved)) if saved else None
        if prefix and getattr(self.provider.refseq, "blast_db", None) != prefix and hasattr(self.provider,
                                                                                            "set_blast_db"):
            self.provider.set_blast_db(prefix, "settings")

    def reference_db_text(self) -> str:
        st = self.provider.blast_db_status() if hasattr(self.provider, "blast_db_status") else {}
        if not st.get("db"):
            return "No reference DB configured"
        src = {"settings": "your setting", "env": "$FILLET_NT_BLASTDB", "file": "the database recorded in this file",
               "default": "the standard location", "explicit": "set in code"}.get(st.get("source"), st.get("source"))
        return f"{st['db']} (from {src})"

    def set_reference_db(self, path: str) -> bool:
        """Use *path* (a BLAST database prefix or its folder) from now on; remembered in QSettings.  Returns False when
        it is not a BLAST database."""
        prefix = normalise_db_path(str(path))
        if not prefix:
            return False
        self.settings.setValue(DB_SETTINGS_KEY, prefix)
        try:
            self.settings.sync()
        except Exception:
            pass
        self.provider.set_blast_db(prefix, "settings")
        self.db_btn.setToolTip(f"Reference database: {self.reference_db_text()}")
        self.canvas.retry_strands()
        return True

    def choose_reference_db(self) -> None:
        cur = getattr(self.provider.refseq, "blast_db", None) or ""
        start = str(Path(cur).parent) if cur else str(Path.home())
        folder = QFileDialog.getExistingDirectory(
            self, "Choose the folder of the NT BLAST database (it holds nt.*.nin / nt.nal files)", start)
        if not folder:
            return
        if not self.set_reference_db(folder):
            QMessageBox.warning(self, "Reference database", f"No BLAST nucleotide database (nt.*.nin or nt.nal) was found "
                                f"in\n{folder}")

    def _strand_state_changed(self, state: str, text: str) -> None:
        self.strand_btn.setVisible(state not in ("ok", ""))
        self.strand_btn.setText(text)
        self.strand_btn.setToolTip(f"Reference database: {self.reference_db_text()}\nClick to choose another one.")

    # --------------------------------------------------------- annotation fetch (W61)
    def annotation_fetch_info(self, method: str = "efetch") -> dict:
        """What the confirmation dialog shows: accession, the exact URL, and a size estimate."""
        acc = self.canvas.accession or ""
        est = _annot.estimate_genbank_bytes(self.canvas.ref_len)
        return {"accession": acc, "url": _annot.efetch_url(acc) if method == "efetch" else "(FlyGuide runs efetch itself)",
                "estimated_bytes": est, "cache_dir": str(_annot.default_annotation_cache_dir()
                                                         if not hasattr(self.provider.annotations, "cache_dir")
                                                         else self.provider.annotations.cache_dir)}

    def fetch_annotations_dialog(self, method: str = "efetch") -> None:
        """Explicit, confirmed download only: shows the URL and the size, then starts the worker."""
        if not self.canvas.accession:
            return
        info = self.annotation_fetch_info(method)
        est = info["estimated_bytes"]
        size = "size unknown" if not est else (f"about {est / 1e6:.1f} MB" if est >= 1e6 else f"about {est / 1e3:.0f} kB")
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Question)
        box.setWindowTitle("Fetch annotations")
        box.setText(f"Download the GenBank record of {info['accession']} from NCBI ({size})?")
        box.setInformativeText(f"{info['url']}\n\nIt is saved to {info['cache_dir']} and reused afterwards. "
                               "Nothing is downloaded unless you click Download.")
        go = box.addButton("Download", QMessageBox.AcceptRole)
        box.addButton("Cancel", QMessageBox.RejectRole)
        box.exec()
        if box.clickedButton() is go:
            self.start_annotation_fetch(info["accession"], method)

    def start_annotation_fetch(self, accession: str, method: str = "efetch", opener=None):
        cache = getattr(self.provider.annotations, "cache_dir", None)
        self.statusBar().showMessage(f"Downloading annotations for {accession} ...")
        w = AnnotationFetchWorker(accession, method, cache, self, opener=opener)
        w.done.connect(self._annotation_fetched)
        self._fetch_workers.append(w)
        w.start()
        return w

    def _annotation_fetched(self, accession: str, path: str, err: str) -> None:
        for w in list(self._fetch_workers):
            if not w.isRunning():
                self._fetch_workers.remove(w)
        if err:
            self.last_fetch_error = err
            self.statusBar().showMessage(f"Annotation download failed: {err}", 20000)
            return
        self.last_fetch_error = None
        forget = getattr(self.provider.annotations, "forget", None)
        if forget:
            forget(accession)
        self.statusBar().showMessage(f"Annotations for {accession} saved to {path}", 8000)
        self.canvas.clear_gene_cache()

    def _view_changed(self, acc: str, a: int, b: int) -> None:
        self._pending_link = (acc, a, b)
        self._link_timer.start()

    def _emit_link(self) -> None:
        if self._pending_link:
            self.coverageViewChanged.emit(*self._pending_link)

    def _open_in_coverage(self) -> None:
        if self.canvas.accession:
            self.openInCoveragePlot.emit(self.canvas.accession, int(self.canvas.lo) + 1, int(self.canvas.hi))

    # ----------------------------------------------------------------- goto/find
    def goto(self, acc: Optional[str], start1: int, end1: Optional[int] = None) -> None:
        if acc and acc != self.canvas.accession:
            i = self.ref_combo.findData(acc)
            if i < 0:
                self.statusBar().showMessage(f"{acc} is not among this taxon's references", 4000)
                return
            self.ref_combo.setCurrentIndex(i)
        self.canvas.goto(start1, end1)

    def find_read(self, read_id: str) -> Optional[Tuple[str, int, int]]:
        """(accession, start1, end1) of an indexed hit of *read_id* (prefers the current reference)."""
        prov = self.provider
        with prov.db._lock:
            rows = prov.db.con.execute("SELECT rowid FROM read_assignment WHERE read_id=?", (read_id,)).fetchall()
        rids = [r[0] for r in rows]
        if not rids:
            return None
        con = prov._con()
        ph = ",".join("?" for _ in rids)
        hits = con.execute(f"SELECT a.name, n.sstart, n.send FROM aln n JOIN acc a ON a.id=n.acc "
                           f"WHERE n.rid IN ({ph}) ORDER BY n.best DESC", rids).fetchall()
        if not hits:
            return None
        for h in hits:
            if h[0] == self.canvas.accession:
                return h
        return hits[0]

    def _goto_clicked(self) -> None:
        text = self.goto_edit.text().strip()
        g = parse_goto(text)
        if g:
            self.goto(g[0], g[1], g[2])
            return
        if text:
            hit = self.find_read(text)
            if hit is None:
                self.statusBar().showMessage(f"'{text}' is neither a coordinate nor an indexed read id", 5000)
            else:
                self.goto(hit[0], max(1, hit[1] - 20), hit[2] + 20)

    # -------------------------------------------------------------------- popup
    def show_read(self, row: ReadRow) -> ReadPopup:
        info = self.provider.read_detail(row)
        dlg = ReadPopup(info, self)
        dlg.ledgerRequested.connect(self.ledgerRequested)
        self.popups.append(dlg)
        dlg.finished.connect(lambda _r=0, d=dlg: self.popups.remove(d) if d in self.popups else None)
        dlg.show()
        return dlg

    # ------------------------------------------------------------------- export
    def export_dialog(self, ext: str = ".svg") -> None:
        ext = ext if isinstance(ext, str) and ext in (".svg", ".png") else ".svg"
        filt = "SVG (*.svg);;PNG (*.png)" if ext == ".svg" else "PNG (*.png);;SVG (*.svg)"
        path, _ = QFileDialog.getSaveFileName(self, "Export alignment view (current style)",
                                              f"{self.canvas.accession}_view{ext}", filt)
        if not path:
            return
        try:
            self.export_view(path)
            self.statusBar().showMessage(f"Wrote {path}", 5000)
        except Exception as exc:
            QMessageBox.warning(self, "Export failed", str(exc))

    def export_view(self, path: str, theme: Optional[str] = None) -> None:
        self.canvas.export(path, theme)

    # -------------------------------------------------------------------- close
    def closeEvent(self, e):                                         # noqa: N802
        self._closed = True
        self._open_gen += 1                         # W68: window-level jobs (probe, references, preview) are dropped
        for w in (self._index_worker, self._taxon_worker, self._overview_worker, *self._superseded_workers,
                  *self._open_workers):
            if w is not None and w.isRunning():
                if hasattr(w, "cancel"):
                    w.cancel()
                w.wait(5000)
        try:
            self.canvas._strand_token += 1          # W44: drop any in-flight strand result
            self.canvas.wait_for_workers(6000)
            self.canvas.wait_for_jobs(6000)         # W68: window load / decode / reference-letter / gene / depth jobs
        except Exception:
            pass
        for w in list(self._fetch_workers):
            if w.isRunning():
                w.wait(35000)
        for d in list(self.popups):
            d.close()
        if self.own_provider and self.provider is not None:
            try:
                self.provider.close()
            except Exception:
                pass
        if self in _OPEN:
            _OPEN.remove(self)
        super().closeEvent(e)


def open_alignment_window(parent, db, taxon_id, sample: Optional[str] = None, accession: Optional[str] = None, *,
                          taxon_name: Optional[str] = None, show: bool = True) -> AlignmentWindow:
    """Open the large alignment window for *taxon_id*.

    *db* is a ``.fillet`` path, an :class:`AlignmentProvider`, or a ``ViewerDB`` (its ``.path`` is used; a
    private read-only connection is opened so the main window's connection is never shared across threads).
    """
    own = False
    factory = None
    if isinstance(db, AlignmentProvider):
        prov = db
    else:
        path = getattr(db, "path", db)
        prov = None                      # W68: built in a worker when the window starts (the window shows at once)
        factory = lambda p=Path(str(path)): AlignmentProvider(p)       # noqa: E731
        own = True
    win = AlignmentWindow(prov, taxon_id, sample, accession, taxon_name=taxon_name, parent=parent,
                          own_provider=own, provider_factory=factory)
    _OPEN.append(win)
    if show:
        win.show()
        win.raise_()
    return win
