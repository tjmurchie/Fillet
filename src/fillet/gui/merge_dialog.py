"""MergeWizardDialog — merge samples at FASTQ, alignment, or classification stage.

Discovers pipeline metadata from pipeline_runtime.json written alongside each
viewer SQLite, checks database compatibility, and runs the appropriate merge
worker based on the user's chosen stage.

Stages
------
FASTQ      Pool raw reads → re-run full metagenome pipeline (generates command)
Alignment  Pool MAF files → re-run RELIC-LCA (requires same reference database)
Classify   Pool stored hit evidence from viewer SQLite → re-run RELIC-LCA (always available)
"""
from __future__ import annotations

import json
import sqlite3
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

try:
    from qtpy.QtWidgets import (
        QDialog, QVBoxLayout, QHBoxLayout, QLabel, QLineEdit, QPushButton,
        QCheckBox, QFileDialog, QProgressBar, QTextEdit, QScrollArea, QWidget,
        QFrame, QSizePolicy, QMessageBox, QGroupBox, QRadioButton, QButtonGroup,
        QSplitter, QTabWidget, QAbstractScrollArea,
    )
    from qtpy.QtCore import Qt, QThread, Signal
    from qtpy.QtGui import QFont, QColor, QTextCursor
except ImportError:
    raise

from ..viewer_sqlite import ViewerDB

# ── palette ───────────────────────────────────────────────────────────────────

_C_BG    = "#0d1117"
_C_BG2   = "#131a28"
_C_HDR   = "#192030"
_C_TEXT  = "#e6edf3"
_C_DIM   = "#7890a0"
_C_BDR   = "#2c3a4a"
_C_GREEN = "#2ecc71"
_C_AMBER = "#e08028"
_C_RED   = "#e03838"
_C_BLUE  = "#3498e0"

_STAGE_CLASSIFY   = "classify"
_STAGE_ALIGN      = "align"
_STAGE_SCREENING  = "screening"
_STAGE_FASTQ      = "fastq"


# ── sample metadata ───────────────────────────────────────────────────────────

# _SampleInfo/_detect_sample_info/_read_nodes_path_from_pipeline_params/
# _discover_nodes_path moved to metagenome.py (2026-10) so the CLI's own
# multi-sample merge command and this dialog share the SAME discovery logic
# instead of each maintaining an independent copy -- re-exported here
# unchanged so every existing call site/import in this file and in tests
# keeps working without modification.
from ..metagenome import (  # noqa: E402
    _SampleInfo,
    _detect_sample_info,
    _read_nodes_path_from_pipeline_params,
    _discover_nodes_path,
    stage_merge_setting_conflicts,
)

# _cli_default_classifier_config moved to cli.py (2026-10) -- it already
# imported QUICK_LCA_FLAGS/apply_mode_profile/etc. FROM cli.py, so this is
# just moving it next to the constants/functions it's actually built from;
# re-exported here unchanged for the same reason as above.
from ..cli import _cli_default_classifier_config  # noqa: E402


# ── compatibility analysis ────────────────────────────────────────────────────

def _analyse_compatibility(infos: List[_SampleInfo]) -> Tuple[str, str, str]:
    """
    Returns (status, colour, message).
    status: "ok" | "warn" | "unknown"
    """
    if not infos:
        return "unknown", _C_DIM, "No samples selected."

    # merge_samples_at_alignment_stage() refuses differing LAST DB prefixes
    # whatever else is known (every standalone run builds its own per-sample
    # subset LAST DB), so judge alignment compatibility the same way, before
    # and independently of the BLAST DB directory.
    prefixes = {str(i.last_db_prefix) for i in infos if i.last_db_prefix}
    if len(prefixes) > 1:
        prefix_list = "\n".join(f"  • {p}" for p in sorted(prefixes))
        return "warn", _C_AMBER, (
            f"Samples were aligned against different LAST databases:\n{prefix_list}\n\n"
            "Alignment merge is not possible — use Classification, Screening or FASTQ stage."
        )

    dbs = [i.blast_db_dir for i in infos if i.blast_db_dir]
    if not dbs:
        return "unknown", _C_DIM, (
            "Reference database path unknown — no recorded run settings found.\n"
            "Classification merge always works. Alignment merge may fail if databases differ."
        )

    unique_dbs = set(dbs)
    if len(unique_dbs) == 1:
        db = next(iter(unique_dbs))
        msg = f"All samples used the same reference database:\n  {db}"
        conflicts = stage_merge_setting_conflicts(infos, "alignment")
        if conflicts:
            msg += (
                "\n\nThe samples were run with different settings (a merge will ask "
                "before proceeding):\n" + "\n".join(f"  • {c}" for c in conflicts)
            )
        return "ok", _C_GREEN, msg

    db_list = "\n".join(f"  • {d}" for d in sorted(unique_dbs))
    return "warn", _C_AMBER, (
        f"Samples used different reference databases:\n{db_list}\n\n"
        "Alignment merge will give incorrect results — use Classification or FASTQ stage."
    )


def _duplicate_sample_ids(infos: List[_SampleInfo]) -> List[str]:
    """Sample IDs occurring more than once, in first-seen order. Merged read
    IDs are namespaced by sample ID, so two inputs sharing one would have
    their reads fused or counted twice."""
    seen: set = set()
    dupes: List[str] = []
    for info in infos:
        if info.sample_id in seen and info.sample_id not in dupes:
            dupes.append(info.sample_id)
        seen.add(info.sample_id)
    return dupes


# ── workers ───────────────────────────────────────────────────────────────────

class _ClassifyMergeWorker(QThread):
    """Pool hits from viewer SQLite payload_json, re-run RELIC-LCA."""

    progress = Signal(str)
    done     = Signal(str)
    error    = Signal(str)

    def __init__(self, sample_infos: List[_SampleInfo], merged_name: str,
                 out_path: str, classifier_kwargs: dict):
        super().__init__()
        self._infos        = sample_infos
        self._merged_name  = merged_name
        self._out_path     = out_path
        self._ckwargs      = classifier_kwargs

    def run(self) -> None:
        try:
            self._run()
        except Exception as exc:
            import traceback
            self.error.emit(f"{exc}\n{traceback.format_exc()}")

    def _run(self) -> None:
        from ..taxonomy import Taxonomy, Taxon
        from ..relic_lca import RelicLCAClassifier, summarize_assignments
        from ..viewer_sqlite import write_viewer_sqlite
        from ..io import Hit

        dupes = _duplicate_sample_ids(self._infos)
        if dupes:
            self.error.emit(
                f"Each merge input must be a different sample; repeated sample IDs: {', '.join(dupes)}"
            )
            return

        self.progress.emit("Loading alignment evidence from selected samples…")

        groups: Dict[str, list]  = {}
        sequences: Dict[str, str] = {}
        taxon_rows: Dict[str, dict] = {}

        for info in self._infos:
            self.progress.emit(f"  Reading {info.sample_id} from {Path(info.db_path).name}…")
            con = sqlite3.connect(info.db_path)
            con.row_factory = sqlite3.Row
            for row in con.execute("SELECT taxid, parent_taxid, rank, name FROM taxon"):
                tid = str(row["taxid"])
                if tid not in taxon_rows:
                    taxon_rows[tid] = {
                        "parent": str(row["parent_taxid"] or tid),
                        "rank":   str(row["rank"] or "no rank"),
                        "name":   str(row["name"] or tid),
                    }
            rows = con.execute(
                "SELECT read_id, read_sequence, payload_json FROM read_assignment "
                "WHERE sample_id = ?",
                (info.sample_id,),
            ).fetchall()
            con.close()

            for r in rows:
                # Namespace by source sample, matching the already-established
                # convention align.merge_mafs() uses for exactly this reason
                # ("<sample_id>:<original_name>... so read IDs from different
                # libraries cannot collide"). The DB's stored read_id is only
                # unique WITHIN a sample (the schema's real primary key is the
                # composite read_key = sample_id::read_id::i); pooling multiple
                # samples' bare read_id values into one dict silently fuses
                # unrelated reads that happen to share an auto-generated or
                # simulator-derived ID (routine for this project's own
                # gargammel/ART-simulated validation data) into one chimeric
                # record, unioning their unrelated hit lists.
                rid = f"{info.sample_id}:{r['read_id']}"
                seq = str(r["read_sequence"] or "")
                try:
                    payload = json.loads(r["payload_json"] or "{}")
                except Exception:
                    payload = {}
                hits_raw = payload.get("hits") or []
                hits = []
                for h in hits_raw:
                    try:
                        hits.append(Hit(
                            read_id    = rid,
                            subject_id = str(h.get("subject_id") or h.get("best_subject_id") or ""),
                            taxid      = str(h.get("taxid") or "0"),
                            bitscore   = float(h.get("bitscore") or 0),
                            # `or 1` would treat a genuinely strong hit's real
                            # evalue of 0.0 (the strongest possible value) as the
                            # weakest placeholder 1.0, since 0.0 is falsy in
                            # Python -- demoting exactly the merge's STRONGEST
                            # hits to fail the real max_evalue=1e-5 filter and be
                            # reported as unclassified:no_candidate_hits. Missing
                            # data is represented by the key being absent/None,
                            # not by a real 0.0, so check for that explicitly.
                            evalue     = float(h["evalue"]) if h.get("evalue") is not None else 1.0,
                            pident     = float(h.get("pident") or 0),
                            aln_len    = int(h.get("aln_len") or h.get("length") or 0),
                            sstart     = h.get("sstart"),
                            send       = h.get("send"),
                            slen       = h.get("slen"),
                            qlen       = h.get("qlen"),
                            qcov       = h.get("qcov") or h.get("qcovhsp"),
                            qseq       = h.get("qseq"),
                            sseq       = h.get("sseq"),
                        ))
                    except Exception:
                        pass
                if hits:
                    groups.setdefault(rid, []).extend(hits)
                    if seq and rid not in sequences:
                        sequences[rid] = seq

        n_reads = len(groups)
        self.progress.emit(f"Pooled {n_reads:,} unique reads across all selected samples.")
        if n_reads == 0:
            self.error.emit("No alignment evidence found in selected samples.")
            return

        self.progress.emit("Building taxonomy…")
        taxa_dict = {
            tid: Taxon(taxid=tid, parent=info["parent"], rank=info["rank"], name=info["name"])
            for tid, info in taxon_rows.items()
        }
        root_taxid = "1" if "1" in taxa_dict else next(iter(taxa_dict), "1")
        taxonomy = Taxonomy(taxa=taxa_dict, root_taxid=root_taxid)

        self.progress.emit("Running RELIC-LCA on pooled reads…")
        clf = RelicLCAClassifier(taxonomy=taxonomy, config=dict(self._ckwargs))
        assignments = clf.classify_groups_with_em(
            iter(groups.items()),
            sample_id     = self._merged_name,
            sequences     = sequences,
            em_iterations = 3,
        )
        self.progress.emit(f"Classified {len(assignments):,} reads → computing summaries…")
        # config=... is required here too -- min_composite_authenticity (and every
        # other summary-level filter) is applied inside summarize_assignments()
        # itself, not by RelicLCAClassifier, so omitting it would silently
        # disable the same filtering even with a correctly-built classifier config.
        summaries = summarize_assignments(
            taxonomy=taxonomy, assignments=assignments, config=dict(self._ckwargs),
        )

        self.progress.emit(f"Writing → {self._out_path}")
        write_viewer_sqlite(
            db_path     = self._out_path,
            taxonomy    = taxonomy,
            assignments = assignments,
            summaries   = summaries,
        )
        self.progress.emit(f"Done — {len(summaries):,} taxa saved.")
        self.done.emit(self._out_path)


class _AlignMergeWorker(QThread):
    """Pool each sample's already-aligned evidence (MAF + query FASTA) and
    re-run RELIC-LCA classification once on the combined pool.

    Thin GUI wrapper around metagenome.merge_samples_at_alignment_stage() --
    the real work (read-ID-safe MAF/FASTA pooling, reference-DB compatibility
    check, routing through the real pipeline's own --from-stage classify
    entry point so UniWeight/barcode-downweight/blank-control/CLI-default LCA
    filtering all apply exactly as they would for any other `fillet
    metagenome` run) lives there, shared with `fillet merge --stage
    alignment`, instead of being reimplemented here.
    """

    progress = Signal(str)
    done     = Signal(str)
    error    = Signal(str)

    def __init__(self, sample_infos: List[_SampleInfo], merged_name: str,
                 out_path: str, nodes_path: str,
                 names_path: Optional[str] = None, threads: int = 16,
                 allow_mixed_settings: bool = False):
        super().__init__()
        self._infos       = sample_infos
        self._merged_name = merged_name
        self._out_path    = out_path
        self._nodes_path  = nodes_path
        self._names_path  = names_path
        self._threads     = threads
        self._allow_mixed = allow_mixed_settings

    def run(self) -> None:
        try:
            self._run()
        except Exception as exc:
            import traceback
            self.error.emit(f"{exc}\n{traceback.format_exc()}")

    def _run(self) -> None:
        from ..metagenome import merge_samples_at_alignment_stage

        out_path = Path(self._out_path)
        out_dir = out_path.parent if str(out_path.parent) else Path(".")

        try:
            sources = [info.to_merge_source() for info in self._infos]
        except ValueError as exc:
            self.error.emit(str(exc))
            return

        self.progress.emit(f"Merging {len(sources)} sample(s) at the alignment stage…")
        try:
            # overwrite=True: the dialog has already confirmed replacing an
            # existing output file with the user.
            result = merge_samples_at_alignment_stage(
                sources, self._merged_name, out_dir,
                nodes_path=self._nodes_path, names_path=self._names_path,
                threads=self._threads, verbose=False,
                stage_callback=self.progress.emit,
                output_path=out_path, overwrite=True,
                allow_mixed_settings=self._allow_mixed,
            )
        except (ValueError, RuntimeError, OSError) as exc:
            self.error.emit(str(exc))
            return
        _emit_stage_merge_done(self, result)


def _emit_stage_merge_done(worker, result: dict) -> None:
    """Signal the path the merged .fillet really has, or an error if it is
    missing -- never a path that nothing was written to."""
    written = result.get("fillet_path")
    if not written or not Path(written).exists():
        worker.error.emit("The merge finished but no merged database was written.")
        return
    worker.progress.emit(f"Done — merged sample written to {written}")
    worker.done.emit(str(written))


class _ScreeningMergeWorker(QThread):
    """Pool each sample's already-preprocessed (but not yet screened) query
    FASTA and screen+align+classify the pool once from scratch.

    Thin GUI wrapper around metagenome.merge_samples_at_screening_stage() --
    unlike _AlignMergeWorker, sources need not share a prior reference
    database, since screening/alignment are re-run fresh against whichever
    database is given here."""

    progress = Signal(str)
    done     = Signal(str)
    error    = Signal(str)

    def __init__(self, sample_infos: List[_SampleInfo], merged_name: str,
                 out_path: str, nodes_path: str,
                 kraken_db: Optional[str], blast_db_dir: Optional[str],
                 names_path: Optional[str] = None, threads: int = 16,
                 allow_mixed_settings: bool = False):
        super().__init__()
        self._allow_mixed  = allow_mixed_settings
        self._infos        = sample_infos
        self._merged_name  = merged_name
        self._out_path     = out_path
        self._nodes_path   = nodes_path
        self._kraken_db    = kraken_db
        self._blast_db_dir = blast_db_dir
        self._names_path   = names_path
        self._threads      = threads

    def run(self) -> None:
        try:
            self._run()
        except Exception as exc:
            import traceback
            self.error.emit(f"{exc}\n{traceback.format_exc()}")

    def _run(self) -> None:
        from ..metagenome import merge_samples_at_screening_stage

        out_path = Path(self._out_path)
        out_dir = out_path.parent if str(out_path.parent) else Path(".")

        try:
            sources = [info.to_screening_merge_source() for info in self._infos]
        except ValueError as exc:
            self.error.emit(str(exc))
            return

        self.progress.emit(f"Merging {len(sources)} sample(s) at the screening stage…")
        try:
            # overwrite=True: see _AlignMergeWorker.
            result = merge_samples_at_screening_stage(
                sources, self._merged_name, out_dir,
                nodes_path=self._nodes_path, names_path=self._names_path,
                kraken_db=self._kraken_db, blast_db_dir=self._blast_db_dir,
                threads=self._threads, verbose=False,
                stage_callback=self.progress.emit,
                output_path=out_path, overwrite=True,
                allow_mixed_settings=self._allow_mixed,
            )
        except (ValueError, RuntimeError, OSError) as exc:
            self.error.emit(str(exc))
            return
        _emit_stage_merge_done(self, result)


# ── main wizard dialog ────────────────────────────────────────────────────────

class MergeWizardDialog(QDialog):
    """Full merge wizard: sample selection, compatibility check, stage selection, run."""

    merge_done = Signal(str)

    def __init__(self, db: Optional[ViewerDB], parent=None):
        super().__init__(parent)
        self._db = db
        self._extra_dbs: List[str] = []
        self._sample_checks: List[Tuple[QCheckBox, str, str]] = []  # (cb, db_path, sample_id)
        self._sample_infos: Dict[Tuple[str, str], _SampleInfo] = {}  # (db, sid) → info
        self._worker: Optional[QThread] = None

        self.setWindowTitle("Merge Samples — Fillet")
        self.setMinimumWidth(700)
        self.setMinimumHeight(680)
        self._build_ui()
        self._populate_samples()
        self._refresh_compatibility()

    # ── UI construction ──────────────────────────────────────────────────────

    def _build_ui(self) -> None:
        root = QVBoxLayout(self)
        root.setSpacing(8)
        root.setContentsMargins(12, 12, 12, 12)

        # Header
        hdr = QLabel(
            "Pool reads from multiple samples and re-run RELIC-LCA as a single combined sample. "
            "Choose the merge stage based on what files are available and how the samples were processed."
        )
        hdr.setWordWrap(True)
        hdr.setStyleSheet(f"color: {_C_DIM}; font-size: 8pt;")
        root.addWidget(hdr)

        # ── Main body: left (samples) + right (compatibility + stage) ────────
        body = QHBoxLayout()
        body.setSpacing(10)
        root.addLayout(body, 1)

        # Left: sample selection
        body.addWidget(self._build_sample_panel(), 2)

        # Right: compatibility + stage
        right = QVBoxLayout()
        right.setSpacing(8)
        right.addWidget(self._build_compat_panel())
        right.addWidget(self._build_stage_panel(), 1)
        body.addLayout(right, 3)

        # ── Output options ────────────────────────────────────────────────
        root.addWidget(self._build_output_panel())

        # ── Log / progress ────────────────────────────────────────────────
        self._log = QTextEdit()
        self._log.setReadOnly(True)
        self._log.setMaximumHeight(120)
        self._log.setStyleSheet(
            f"background: {_C_BG}; color: #8b949e; font-size: 8pt; "
            "font-family: Consolas, monospace; border: 1px solid #2c3a4a; border-radius: 3px;"
        )
        self._log.setPlaceholderText("Progress will appear here…")
        root.addWidget(self._log)

        self._progress = QProgressBar()
        self._progress.setRange(0, 0)
        self._progress.setVisible(False)
        root.addWidget(self._progress)

        # ── Buttons ───────────────────────────────────────────────────────
        btn_row = QHBoxLayout()
        self._run_btn = QPushButton("Merge && Reclassify")
        self._run_btn.setDefault(True)
        self._run_btn.setStyleSheet(
            f"background: {_C_BLUE}; color: white; font-weight: bold; "
            "padding: 6px 16px; border-radius: 3px;"
        )
        self._run_btn.clicked.connect(self._run)
        close_btn = QPushButton("Close")
        close_btn.clicked.connect(self.reject)
        btn_row.addStretch()
        btn_row.addWidget(self._run_btn)
        btn_row.addWidget(close_btn)
        root.addLayout(btn_row)

    def _build_sample_panel(self) -> QGroupBox:
        grp = QGroupBox("1 · Samples to merge")
        lay = QVBoxLayout(grp)
        lay.setSpacing(4)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        scroll.setStyleSheet(f"background: {_C_BG2};")
        self._sample_widget = QWidget()
        self._sample_widget.setStyleSheet(f"background: {_C_BG2};")
        self._sample_lay = QVBoxLayout(self._sample_widget)
        self._sample_lay.setSpacing(2)
        self._sample_lay.setContentsMargins(4, 4, 4, 4)
        self._sample_lay.addStretch()
        scroll.setWidget(self._sample_widget)
        lay.addWidget(scroll, 1)

        add_btn = QPushButton("+ Add samples from another SQLite…")
        add_btn.setStyleSheet(f"color: {_C_BLUE}; border: none; text-align: left; font-size: 8pt;")
        add_btn.clicked.connect(self._add_extra_db)
        lay.addWidget(add_btn)
        return grp

    def _build_compat_panel(self) -> QGroupBox:
        grp = QGroupBox("Database compatibility")
        lay = QVBoxLayout(grp)
        lay.setContentsMargins(8, 6, 8, 6)

        self._compat_icon  = QLabel("?")
        self._compat_icon.setFixedWidth(22)
        self._compat_icon.setAlignment(Qt.AlignCenter)
        self._compat_icon.setStyleSheet(f"color: {_C_DIM}; font-size: 14pt; font-weight: bold;")
        self._compat_text  = QLabel("Select samples to check compatibility.")
        self._compat_text.setWordWrap(True)
        self._compat_text.setStyleSheet(f"color: {_C_DIM}; font-size: 8pt;")

        row = QHBoxLayout()
        row.setSpacing(6)
        row.addWidget(self._compat_icon)
        row.addWidget(self._compat_text, 1)
        lay.addLayout(row)
        return grp

    def _build_stage_panel(self) -> QGroupBox:
        grp = QGroupBox("2 · Choose merge stage")
        lay = QVBoxLayout(grp)
        lay.setSpacing(6)

        self._stage_group = QButtonGroup(self)
        stages = [
            (
                _STAGE_CLASSIFY, "Classification  (pool stored hit evidence)",
                "Re-run RELIC-LCA using alignment evidence stored in the viewer SQLite.\n"
                "Works with any combination of samples — no external files needed.\n"
                "Best choice when databases differ or MAF files are unavailable.",
                "Always available",
                _C_GREEN,
            ),
            (
                _STAGE_ALIGN, "Alignment  (pool MAF files → reclassify)",
                "Concatenate LAST alignment output (*.last.maf) from each sample run,\n"
                "then re-run RELIC-LCA on the combined alignments.\n"
                "Requires the same reference database and available MAF files.\n"
                "More accurate than classification-only when reads overlap.",
                "Requires same DB + MAF files",
                _C_AMBER,
            ),
            (
                _STAGE_SCREENING, "Screening  (pool preprocessed reads → re-screen)",
                "Pool each sample's already-preprocessed reads (adapter-trimmed/merged/\n"
                "deduplicated), then screen + align + classify the pool once from scratch.\n"
                "Samples do NOT need to share a prior reference database -- screening and\n"
                "alignment are re-run fresh against whichever database you choose.\n"
                "Skips only the preprocessing step, not screening/alignment.",
                "Needs preprocessed FASTA",
                _C_AMBER,
            ),
            (
                _STAGE_FASTQ, "FASTQ / reads  (generate re-run command)",
                "Pool raw reads and re-run the full metagenome pipeline from scratch.\n"
                "Recommended when samples used different reference databases.\n"
                "This option generates the fillet metagenome command to run manually.",
                "Needs original FASTQ/FASTA files",
                _C_DIM,
            ),
        ]

        self._stage_radios: Dict[str, QRadioButton] = {}
        self._stage_labels: Dict[str, QLabel] = {}

        for key, title, desc, badge, badge_color in stages:
            frame = QFrame()
            frame.setStyleSheet(
                f"background: {_C_BG2}; border: 1px solid {_C_BDR}; border-radius: 4px;"
            )
            fl = QVBoxLayout(frame)
            fl.setContentsMargins(8, 6, 8, 6)
            fl.setSpacing(2)

            top = QHBoxLayout()
            top.setSpacing(6)
            rb = QRadioButton(title)
            rb.setStyleSheet(f"color: {_C_TEXT}; font-size: 8pt; font-weight: bold; background: transparent; border: none;")
            rb.toggled.connect(lambda checked, k=key: self._on_stage_toggled(k, checked))
            self._stage_group.addButton(rb)
            self._stage_radios[key] = rb
            top.addWidget(rb, 1)

            badge_lbl = QLabel(badge)
            badge_lbl.setStyleSheet(
                f"color: {badge_color}; font-size: 7pt; background: transparent; border: none;"
            )
            top.addWidget(badge_lbl)
            fl.addLayout(top)

            desc_lbl = QLabel(desc)
            desc_lbl.setWordWrap(True)
            desc_lbl.setStyleSheet(f"color: {_C_DIM}; font-size: 7.5pt; background: transparent; border: none;")
            self._stage_labels[key] = desc_lbl
            fl.addWidget(desc_lbl)

            lay.addWidget(frame)

        # Default: classification
        self._stage_radios[_STAGE_CLASSIFY].setChecked(True)
        return grp

    def _build_output_panel(self) -> QGroupBox:
        grp = QGroupBox("3 · Output")
        fl = QVBoxLayout(grp)

        name_row = QHBoxLayout()
        name_row.addWidget(QLabel("Merged sample name:"))
        self._name_edit = QLineEdit("merged")
        self._name_edit.setToolTip("Name for the combined pseudo-sample in the output SQLite.")
        name_row.addWidget(self._name_edit)
        fl.addLayout(name_row)

        path_row = QHBoxLayout()
        path_row.addWidget(QLabel("Output file:"))
        self._path_edit = QLineEdit()
        self._path_edit.setPlaceholderText("merged_sample.fillet")
        browse = QPushButton("Browse…")
        browse.clicked.connect(self._browse_out)
        path_row.addWidget(self._path_edit, 1)
        path_row.addWidget(browse)
        fl.addLayout(path_row)
        return grp

    # ── population / discovery ───────────────────────────────────────────────

    def _populate_samples(self) -> None:
        if not self._db:
            return
        try:
            meta    = self._db.meta()
            samples = json.loads(meta.get("samples", "[]"))
        except Exception:
            samples = []
        for sid in samples:
            self._add_sample_checkbox(self._db.path, sid, check=True)

    def _add_sample_checkbox(self, db_path: str, sample_id: str, check: bool = True) -> None:
        info = _detect_sample_info(db_path, sample_id)
        self._sample_infos[(db_path, sample_id)] = info

        status = ""
        if info.config_found:
            db_name = Path(info.blast_db_dir).name if info.blast_db_dir else "?"
            status = f"  DB: {db_name}"
            if info.maf_exists:
                status += "  MAF: ✓"
        else:
            status = "  (no pipeline_runtime.json)"

        cb = QCheckBox(f"{sample_id}  ({Path(db_path).name}){status}")
        cb.setChecked(check)
        cb.setToolTip(db_path)
        cb.setStyleSheet(f"color: {_C_TEXT}; font-size: 8pt;")
        cb.toggled.connect(self._refresh_compatibility)
        idx = self._sample_lay.count() - 1
        self._sample_lay.insertWidget(idx, cb)
        self._sample_checks.append((cb, db_path, sample_id))

    def _add_extra_db(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "Open viewer SQLite", "",
            "Fillet viewer (*.fillet *.fltcomp *.fltmerge *.viewer.sqlite *.sqlite);;All files (*)"
        )
        if not path:
            return
        # Compare resolved paths against every database already listed --
        # including the one open in the main window -- so the same file
        # reached by a different spelling (./, .., symlink) cannot add its
        # samples twice and double-count their evidence in the merge.
        listed = {Path(p).resolve() for _, p, _ in self._sample_checks}
        listed.update(Path(p).resolve() for p in self._extra_dbs)
        if self._db is not None and getattr(self._db, "path", None):
            listed.add(Path(self._db.path).resolve())
        if Path(path).resolve() in listed:
            QMessageBox.information(
                self, "Already added", f"{Path(path).name} has already been added."
            )
            return
        try:
            edb    = ViewerDB(path)
            meta   = edb.meta()
            samples = json.loads(meta.get("samples", "[]"))
            edb.con.close()
        except Exception as exc:
            QMessageBox.warning(self, "Error", f"Could not open {path}:\n{exc}")
            return
        self._extra_dbs.append(path)
        for sid in samples:
            self._add_sample_checkbox(path, sid, check=True)
        self._refresh_compatibility()

    def _browse_out(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Save merged database as…", "merged_sample.fillet",
            "Fillet viewer (*.fillet);;All files (*)"
        )
        if path:
            self._path_edit.setText(path)

    # ── compatibility refresh ────────────────────────────────────────────────

    def _refresh_compatibility(self) -> None:
        selected_infos = [
            self._sample_infos[(db, sid)]
            for cb, db, sid in self._sample_checks
            if cb.isChecked()
        ]
        status, color, msg = _analyse_compatibility(selected_infos)

        icon = {"ok": "✓", "warn": "⚠", "unknown": "?"}[status]
        self._compat_icon.setText(icon)
        self._compat_icon.setStyleSheet(f"color: {color}; font-size: 14pt; font-weight: bold;")
        self._compat_text.setText(msg)
        self._compat_text.setStyleSheet(f"color: {color}; font-size: 8pt;")

        # Update stage availability
        all_maf = all(i.maf_exists for i in selected_infos) if selected_infos else False
        same_db = (status == "ok")

        align_ok = same_db and all_maf
        self._stage_radios[_STAGE_ALIGN].setEnabled(align_ok)
        self._stage_labels[_STAGE_ALIGN].setStyleSheet(
            f"color: {_C_DIM if not align_ok else '#a0b8c8'}; font-size: 7.5pt; background: transparent; border: none;"
        )

        screening_ok = bool(selected_infos) and all(i.query for i in selected_infos)
        self._stage_radios[_STAGE_SCREENING].setEnabled(screening_ok)
        self._stage_labels[_STAGE_SCREENING].setStyleSheet(
            f"color: {_C_DIM if not screening_ok else '#a0b8c8'}; font-size: 7.5pt; background: transparent; border: none;"
        )

        fastq_ok = any(i.fastq_r1 or i.bam for i in selected_infos)
        self._stage_radios[_STAGE_FASTQ].setEnabled(fastq_ok)
        self._stage_labels[_STAGE_FASTQ].setStyleSheet(
            f"color: {_C_DIM if not fastq_ok else '#a0b8c8'}; font-size: 7.5pt; background: transparent; border: none;"
        )

        # Auto-select recommended stage
        if align_ok:
            self._stage_radios[_STAGE_ALIGN].setChecked(True)
        elif self._stage_radios[_STAGE_ALIGN].isChecked() and not align_ok:
            self._stage_radios[_STAGE_CLASSIFY].setChecked(True)
        if self._stage_radios[_STAGE_SCREENING].isChecked() and not screening_ok:
            self._stage_radios[_STAGE_CLASSIFY].setChecked(True)

    def _on_stage_toggled(self, key: str, checked: bool) -> None:
        if checked and hasattr(self, "_run_btn"):
            self._run_btn.setText(
                "Generate Command" if key == _STAGE_FASTQ else "Merge && Reclassify"
            )

    # ── run ───────────────────────────────────────────────────────────────────

    def _selected_infos(self) -> List[_SampleInfo]:
        return [
            self._sample_infos[(db, sid)]
            for cb, db, sid in self._sample_checks
            if cb.isChecked()
        ]

    def _run(self) -> None:
        selected = self._selected_infos()
        if not selected:
            QMessageBox.warning(self, "No samples", "Select at least one sample to merge.")
            return
        dupes = _duplicate_sample_ids(selected)
        if dupes:
            QMessageBox.warning(
                self, "Duplicate samples",
                "These sample IDs are selected more than once (from different files):\n\n"
                f"{', '.join(dupes)}\n\nA merge needs each sample once; uncheck the extra copies.",
            )
            return

        merged_name = self._name_edit.text().strip() or "merged"
        out_path    = self._path_edit.text().strip()

        stage = _STAGE_CLASSIFY
        if self._stage_radios[_STAGE_ALIGN].isChecked():
            stage = _STAGE_ALIGN
        elif self._stage_radios[_STAGE_SCREENING].isChecked():
            stage = _STAGE_SCREENING
        elif self._stage_radios[_STAGE_FASTQ].isChecked():
            stage = _STAGE_FASTQ

        if stage == _STAGE_FASTQ:
            self._show_fastq_command(selected, merged_name)
            return

        if not out_path:
            QMessageBox.warning(self, "No output path", "Please specify an output file path.")
            return

        # write_viewer_sqlite() unconditionally unlinks whatever already exists at
        # out_path before writing (viewer_sqlite.py's save path), and this field is
        # free text rather than a QFileDialog.getSaveFileName() call, so it bypasses
        # Qt's normal save-overwrite confirmation entirely. Guard both cases
        # explicitly: refuse outright (no override) if out_path is one of the
        # SOURCE databases being merged -- there is no legitimate reason to ever
        # allow that -- and require explicit confirmation for any other pre-existing
        # output file, matching the confirmation a real save dialog would have given.
        _out_resolved = Path(out_path).resolve()
        _source_paths = {Path(i.db_path).resolve() for i in selected}
        if _out_resolved in _source_paths:
            QMessageBox.critical(
                self, "Invalid output path",
                f"The output path is the same as one of the selected source databases:\n\n"
                f"{out_path}\n\n"
                f"Writing here would destroy that source database. Choose a different "
                f"output path.",
            )
            return
        if _out_resolved.exists():
            reply = QMessageBox.question(
                self, "Output file exists",
                f"{out_path}\nalready exists and will be overwritten. Continue?",
                QMessageBox.Yes | QMessageBox.No,
            )
            if reply != QMessageBox.Yes:
                return

        allow_mixed = False
        if stage in (_STAGE_ALIGN, _STAGE_SCREENING):
            conflicts = stage_merge_setting_conflicts(
                selected, "alignment" if stage == _STAGE_ALIGN else "screening"
            )
            if conflicts:
                reply = QMessageBox.question(
                    self, "Samples were run with different settings",
                    "These samples were run with different settings for parameters that "
                    "change the results:\n\n" + "\n".join(f"  • {c}" for c in conflicts)
                    + "\n\nA merge normally inherits the sources' common settings. Proceed "
                    "anyway? Each disagreeing setting will use the default value, except "
                    "the screening and reference database folders, which you will be "
                    "asked to choose.",
                    QMessageBox.Yes | QMessageBox.No, QMessageBox.No,
                )
                if reply != QMessageBox.Yes:
                    return
                allow_mixed = True

        self._run_btn.setEnabled(False)
        self._log.clear()
        self._progress.setRange(0, 0)
        self._progress.setVisible(True)

        if stage == _STAGE_ALIGN:
            self._run_align(selected, merged_name, out_path, allow_mixed)
        elif stage == _STAGE_SCREENING:
            self._run_screening(selected, merged_name, out_path, allow_mixed)
        else:
            self._run_classify(selected, merged_name, out_path)

    def _run_classify(self, infos: List[_SampleInfo], merged_name: str, out_path: str) -> None:
        self._worker = _ClassifyMergeWorker(
            sample_infos      = infos,
            merged_name       = merged_name,
            out_path          = out_path,
            classifier_kwargs = _cli_default_classifier_config(),
        )
        self._worker.progress.connect(self._on_progress)
        self._worker.done.connect(self._on_done)
        self._worker.error.connect(self._on_error)
        self._worker.start()

    def _run_align(self, infos: List[_SampleInfo], merged_name: str, out_path: str,
                   allow_mixed: bool = False) -> None:
        # Need nodes_path for taxonomy -- try auto-discovery from each
        # sample's own pipeline_params (recorded by the original pipeline
        # run) before falling back to a manual file picker.
        nodes_path = _discover_nodes_path(infos)

        # Ask for nodes.dmp if we don't have it
        blast_db_dir = infos[0].blast_db_dir or ""
        if not nodes_path:
            nodes_path, _ = QFileDialog.getOpenFileName(
                self, "Locate nodes.dmp for taxonomy loading",
                blast_db_dir,
                "nodes.dmp (nodes.dmp);;All files (*)"
            )
            if not nodes_path:
                self._on_progress("Alignment merge cancelled — nodes.dmp required.")
                self._run_btn.setEnabled(True)
                self._progress.setVisible(False)
                return

        self._worker = _AlignMergeWorker(
            sample_infos = infos,
            merged_name  = merged_name,
            out_path     = out_path,
            nodes_path   = nodes_path,
            allow_mixed_settings = allow_mixed,
        )
        self._worker.progress.connect(self._on_progress)
        self._worker.done.connect(self._on_done)
        self._worker.error.connect(self._on_error)
        self._worker.start()

    def _run_screening(self, infos: List[_SampleInfo], merged_name: str, out_path: str,
                       allow_mixed: bool = False) -> None:
        # Same nodes.dmp auto-discovery as _run_align().
        nodes_path = _discover_nodes_path(infos)
        if not nodes_path:
            nodes_path, _ = QFileDialog.getOpenFileName(
                self, "Locate nodes.dmp for taxonomy loading",
                infos[0].blast_db_dir or "",
                "nodes.dmp (nodes.dmp);;All files (*)"
            )
            if not nodes_path:
                self._on_progress("Screening merge cancelled — nodes.dmp required.")
                self._run_btn.setEnabled(True)
                self._progress.setVisible(False)
                return

        # Unlike alignment-stage merge, sources need not share a prior
        # reference database -- screening/alignment run fresh against
        # whichever DB is chosen here. Taken from the sources when they all
        # recorded the same one; left None when they disagree (the merge then
        # refuses, or applies the user's mixed-settings confirmation); only
        # asked for when none recorded one.
        recorded_kraken = {i.kraken_db for i in infos if i.kraken_db}
        kraken_db = next(iter(recorded_kraken)) if len(recorded_kraken) == 1 else None
        if not recorded_kraken or (len(recorded_kraken) > 1 and allow_mixed):
            kraken_db = QFileDialog.getExistingDirectory(
                self, "Locate the KrakenUniq/Kraken2 screening database",
            )
            if not kraken_db:
                self._on_progress("Screening merge cancelled — a screening database is required.")
                self._run_btn.setEnabled(True)
                self._progress.setVisible(False)
                return

        recorded_blast = {i.blast_db_dir for i in infos if i.blast_db_dir}
        blast_db_dir = next(iter(recorded_blast)) if len(recorded_blast) == 1 else None
        if not recorded_blast or (len(recorded_blast) > 1 and allow_mixed):
            blast_db_dir = QFileDialog.getExistingDirectory(
                self, "Locate the BLAST NT database directory",
            )
            if not blast_db_dir:
                self._on_progress("Screening merge cancelled — a reference database directory is required.")
                self._run_btn.setEnabled(True)
                self._progress.setVisible(False)
                return

        self._worker = _ScreeningMergeWorker(
            sample_infos  = infos,
            merged_name   = merged_name,
            out_path      = out_path,
            nodes_path    = nodes_path,
            kraken_db     = kraken_db,
            blast_db_dir  = blast_db_dir,
            allow_mixed_settings = allow_mixed,
        )
        self._worker.progress.connect(self._on_progress)
        self._worker.done.connect(self._on_done)
        self._worker.error.connect(self._on_error)
        self._worker.start()

    def _show_fastq_command(self, infos: List[_SampleInfo], merged_name: str) -> None:
        """Generate the fillet metagenome command for a FASTQ-level merge."""
        r1_files  = [i.fastq_r1 for i in infos if i.fastq_r1]
        r2_files  = [i.fastq_r2 for i in infos if i.fastq_r2]
        bam_files = [i.bam for i in infos if i.bam]
        blast_dbs = list({i.blast_db_dir for i in infos if i.blast_db_dir})
        kraken_dbs = list({i.kraken_db for i in infos if i.kraken_db})

        lines = ["# fillet metagenome command for merged sample", ""]

        if len({i.blast_db_dir for i in infos if i.blast_db_dir}) > 1:
            lines += [
                "# WARNING: samples used different reference databases.",
                "# You must choose ONE database for the merged run.",
                "# Available databases:",
            ]
            for db in blast_dbs:
                lines.append(f"#   {db}")
            lines.append("")

        out_default = self._path_edit.text().strip() or f"merged_{merged_name}_run"

        cmd_parts = ["fillet metagenome", f"  --sample-id {merged_name}"]

        if r1_files:
            merged_r1 = f"merged_{merged_name}_R1.fastq.gz"
            lines += [
                "# Concatenate R1 files first:",
                f"cat {' '.join(r1_files)} > {merged_r1}",
            ]
            if r2_files:
                merged_r2 = f"merged_{merged_name}_R2.fastq.gz"
                lines += [
                    f"cat {' '.join(r2_files)} > {merged_r2}",
                    "",
                ]
                cmd_parts += [f"  --fastq-r1 {merged_r1}", f"  --fastq-r2 {merged_r2}"]
            else:
                lines.append("")
                cmd_parts.append(f"  --fastq-r1 {merged_r1}")
        elif bam_files:
            merged_bam = f"merged_{merged_name}.bam"
            lines += [
                "# Merge BAM files:",
                f"samtools merge {merged_bam} {' '.join(bam_files)}",
                "",
            ]
            cmd_parts.append(f"  --bam {merged_bam}")

        cmd_parts.append(f"  --outdir {out_default}")
        if blast_dbs:
            cmd_parts.append(f"  --blast-db-dir {blast_dbs[0]}")
        if kraken_dbs:
            cmd_parts.append(f"  --kraken-db {kraken_dbs[0]}")
        cmd_parts += [
            "  --last-m 1000",
            "  --top-bitscore-fraction 0.90",
        ]

        lines.append("")
        lines.append(" \\\n".join(cmd_parts))

        cmd_text = "\n".join(lines)

        dlg = QDialog(self)
        dlg.setWindowTitle("FASTQ-level Merge Command")
        dlg.setMinimumWidth(640)
        dlg.setMinimumHeight(400)
        vl = QVBoxLayout(dlg)
        lbl = QLabel(
            "Copy and run the commands below to re-process all samples together "
            "from raw reads. Edit paths and parameters as needed."
        )
        lbl.setWordWrap(True)
        lbl.setStyleSheet(f"color: {_C_DIM}; font-size: 8pt;")
        vl.addWidget(lbl)
        te = QTextEdit()
        te.setReadOnly(True)
        te.setPlainText(cmd_text)
        te.setStyleSheet(
            f"background: {_C_BG}; color: {_C_TEXT}; font-family: Consolas, monospace; "
            "font-size: 8pt;"
        )
        vl.addWidget(te)
        ok = QPushButton("Close")
        ok.clicked.connect(dlg.accept)
        vl.addWidget(ok)
        dlg.exec()

    # ── callbacks ─────────────────────────────────────────────────────────────

    def _on_progress(self, msg: str) -> None:
        self._log.append(msg)
        cursor = self._log.textCursor()
        cursor.movePosition(QTextCursor.End)
        self._log.setTextCursor(cursor)

    def _on_done(self, path: str) -> None:
        self._progress.setRange(0, 1)
        self._progress.setValue(1)
        self._run_btn.setEnabled(True)
        self._log.append(f"\n✓ Saved: {path}")

        reply = QMessageBox.question(
            self, "Merge complete",
            f"Merge complete.\nOpen {Path(path).name} in the viewer?",
            QMessageBox.Yes | QMessageBox.No,
        )
        if reply == QMessageBox.Yes:
            # merge_done is what main_window._on_merge_done() listens to in
            # order to open the merged output -- it must only fire on an actual
            # Yes answer. Previously it fired unconditionally before this
            # question was even shown, so main_window had already opened the
            # merged database by the time the user saw the prompt, making "No"
            # a no-op for its own stated purpose.
            self.merge_done.emit(path)
            self.accept()

    def _on_error(self, msg: str) -> None:
        self._progress.setRange(0, 1)
        self._progress.setValue(0)
        self._run_btn.setEnabled(True)
        self._log.append(f"\n✗ Error: {msg}")
        QMessageBox.critical(self, "Merge failed", msg[:800])


# Backward-compat alias used by main_window.py
MergeSamplesDialog = MergeWizardDialog
