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
_STAGE_FASTQ      = "fastq"


# ── sample metadata ───────────────────────────────────────────────────────────

@dataclass
class _SampleInfo:
    db_path: str
    sample_id: str
    blast_db_dir: Optional[str] = None
    last_db_prefix: Optional[str] = None
    fastq_r1: Optional[str] = None
    fastq_r2: Optional[str] = None
    bam: Optional[str] = None
    query: Optional[str] = None
    kraken_db: Optional[str] = None
    outdir: Optional[str] = None
    maf_path: Optional[str] = None
    config_found: bool = False      # pipeline_runtime.json exists
    maf_exists: bool = False        # MAF file exists on disk


def _detect_sample_info(db_path: str, sample_id: str) -> _SampleInfo:
    """Scan for pipeline_runtime.json near the SQLite to extract run config."""
    info = _SampleInfo(db_path=db_path, sample_id=sample_id)
    sqlite_dir = Path(db_path).parent

    # pipeline_runtime.json lives in the run outdir; .fillet is in Libraries/{sample_id}.fillet
    candidates = [
        sqlite_dir / "pipeline_runtime.json",
        sqlite_dir.parent / "pipeline_runtime.json",
    ]
    for candidate in candidates:
        if candidate.exists():
            try:
                runtime = json.loads(candidate.read_text(encoding="utf-8"))
                cfg = runtime.get("config") or {}
                if cfg.get("sample_id") == sample_id or not cfg.get("sample_id"):
                    info.blast_db_dir   = cfg.get("blast_db_dir")
                    info.last_db_prefix = cfg.get("last_db_prefix")
                    info.fastq_r1       = cfg.get("fastq_r1")
                    info.fastq_r2       = cfg.get("fastq_r2")
                    info.bam            = cfg.get("bam")
                    info.query          = cfg.get("query")
                    info.kraken_db      = cfg.get("kraken_db")
                    info.outdir         = cfg.get("outdir") or str(sqlite_dir)
                    info.maf_path       = cfg.get("maf_path") or str(
                        Path(info.outdir) / f"{sample_id}.last.maf"
                    )
                    info.config_found   = True
                    break
            except Exception:
                pass

    if not info.config_found:
        # Guess outdir + MAF from SQLite location and sample_id
        info.outdir   = str(sqlite_dir)
        info.maf_path = str(sqlite_dir / f"{sample_id}.last.maf")

    if info.maf_path:
        info.maf_exists = Path(info.maf_path).exists()

    return info


# ── nodes.dmp auto-discovery ──────────────────────────────────────────────────

def _read_nodes_path_from_pipeline_params(db_path: str) -> Optional[str]:
    """Read the nodes.dmp path a sample's pipeline run used, if recorded.

    ``write_pipeline_params()`` (metagenome.py) stores this under
    stage="classify", param_key="nodes_path" in the .fillet SQLite's own
    ``pipeline_params`` table -- a different (and more complete) source than
    the pipeline_runtime.json "config" snapshot read by ``_detect_sample_info``
    above, which does not include nodes_path at all.
    """
    try:
        con = sqlite3.connect(db_path)
        try:
            row = con.execute(
                "SELECT param_value FROM pipeline_params WHERE stage = ? AND param_key = ?",
                ("classify", "nodes_path"),
            ).fetchone()
        finally:
            con.close()
    except Exception:
        return None
    if not row:
        return None
    value = str(row[0] or "").strip()
    return value or None


def _discover_nodes_path(infos: List[_SampleInfo]) -> str:
    """Best-effort auto-discovery of the NCBI nodes.dmp path used by the
    original pipeline run(s), so Alignment-merge doesn't force a manual file
    picker when the provenance is already on disk.

    Checks each selected sample's own ``pipeline_params`` table in turn and
    returns the first recorded nodes_path that still exists on disk. Returns
    "" (never raises) if none is found -- callers should fall back to a
    manual file picker in that case.
    """
    for info in infos:
        candidate = _read_nodes_path_from_pipeline_params(info.db_path)
        if candidate and Path(candidate).exists():
            return candidate
    return ""


# ── classifier config ─────────────────────────────────────────────────────────

def _cli_default_classifier_config() -> Dict:
    """Build a RelicLCAClassifier config matching a plain (no-flags) CLI run.

    Every real ``fillet classify``/``metagenome``/``batch`` invocation builds
    its config via ``load_config()`` (default_config.toml) then layers
    ``apply_mode_profile()`` and ``apply_config_overrides()`` on top -- the
    latter is what applies the CLI-only ``min_composite_authenticity=0.20``
    default (relic_lca.py's own library default remains 0.0/no-filtering, and
    default_config.toml itself has no min_composite_authenticity key at all).
    Merge/reclassify workers previously built their RelicLCAClassifier from an
    empty ``{}`` config, so merged output silently used the unfiltered library
    defaults instead of matching what both source runs actually used. Reusing
    the real CLI functions here (rather than hand-duplicating the defaults)
    keeps this in sync if those defaults ever change.
    """
    import argparse

    from ..cli import (
        QUICK_LCA_FLAGS,
        _QUICK_LCA_CLI_DEFAULTS,
        apply_config_overrides,
        apply_mode_profile,
    )
    from ..config import load_config

    args = argparse.Namespace()
    for _flag, _section, key, _caster in QUICK_LCA_FLAGS:
        setattr(args, key, _QUICK_LCA_CLI_DEFAULTS.get(key, None))
    args.cross_clade_graduated_off = False
    args.suppress_unclassified_nodes = False

    cfg = load_config(None)
    cfg = apply_mode_profile(cfg, "auto")
    cfg = apply_config_overrides(cfg, args)
    return cfg


# ── compatibility analysis ────────────────────────────────────────────────────

def _analyse_compatibility(infos: List[_SampleInfo]) -> Tuple[str, str, str]:
    """
    Returns (status, colour, message).
    status: "ok" | "warn" | "unknown"
    """
    if not infos:
        return "unknown", _C_DIM, "No samples selected."

    dbs = [i.blast_db_dir for i in infos if i.blast_db_dir]
    if not dbs:
        return "unknown", _C_DIM, (
            "Reference database path unknown — no pipeline_runtime.json found.\n"
            "Classification merge always works. Alignment merge may fail if databases differ."
        )

    unique_dbs = set(dbs)
    if len(unique_dbs) == 1:
        db = next(iter(unique_dbs))
        return "ok", _C_GREEN, f"All samples used the same reference database:\n  {db}"

    db_list = "\n".join(f"  • {d}" for d in sorted(unique_dbs))
    return "warn", _C_AMBER, (
        f"Samples used different reference databases:\n{db_list}\n\n"
        "Alignment merge will give incorrect results — use Classification or FASTQ stage."
    )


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
                rid = str(r["read_id"])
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
                            evalue     = float(h.get("evalue") or 1),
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
    """Concatenate MAF files → re-run RELIC-LCA classify stage."""

    progress = Signal(str)
    done     = Signal(str)
    error    = Signal(str)

    def __init__(self, sample_infos: List[_SampleInfo], merged_name: str,
                 out_path: str, classifier_kwargs: dict,
                 nodes_path: str, blast_db_dir: str):
        super().__init__()
        self._infos        = sample_infos
        self._merged_name  = merged_name
        self._out_path     = out_path
        self._ckwargs      = classifier_kwargs
        self._nodes_path   = nodes_path
        self._blast_db_dir = blast_db_dir

    def run(self) -> None:
        try:
            self._run()
        except Exception as exc:
            import traceback
            self.error.emit(f"{exc}\n{traceback.format_exc()}")

    def _run(self) -> None:
        from ..taxonomy import Taxonomy
        from ..io import iter_last_maf_hits
        from ..relic_lca import RelicLCAClassifier, summarize_assignments
        from ..viewer_sqlite import write_viewer_sqlite

        out_dir = Path(self._out_path).parent
        merged_maf = out_dir / f"{self._merged_name}.last.maf"

        self.progress.emit(f"Concatenating {len(self._infos)} MAF file(s)…")
        total_bytes = 0
        with open(merged_maf, "wb") as fout:
            for info in self._infos:
                maf = Path(info.maf_path)
                if not maf.exists():
                    self.error.emit(f"MAF file not found: {maf}")
                    return
                self.progress.emit(f"  + {maf.name} ({maf.stat().st_size // 1_000_000} MB)")
                with open(maf, "rb") as fin:
                    for chunk in iter(lambda: fin.read(8 * 1024 * 1024), b""):
                        fout.write(chunk)
                        total_bytes += len(chunk)
        self.progress.emit(f"Merged MAF: {total_bytes // 1_000_000} MB → {merged_maf.name}")

        self.progress.emit("Loading taxonomy…")
        # names.dmp is required alongside nodes.dmp (Taxonomy.from_ncbi has no
        # default/auto-lookup) -- NCBI taxdump always co-locates the two files.
        names_path = Path(self._nodes_path).parent / "names.dmp"
        if not names_path.exists():
            self.error.emit(
                f"names.dmp not found next to nodes.dmp (expected {names_path}). "
                "Alignment merge requires both files from the same NCBI taxdump."
            )
            return
        taxonomy = Taxonomy.from_ncbi(self._nodes_path, str(names_path))

        self.progress.emit("Parsing MAF hits…")
        groups: Dict[str, list] = {}
        sequences: Dict[str, str] = {}
        n_hits = 0
        for hit in iter_last_maf_hits(str(merged_maf)):
            groups.setdefault(hit.read_id, []).append(hit)
            n_hits += 1
        self.progress.emit(f"Parsed {n_hits:,} hits across {len(groups):,} reads.")

        if not groups:
            self.error.emit("No hits found in merged MAF file.")
            return

        self.progress.emit("Running RELIC-LCA…")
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
        try:
            edb    = ViewerDB(path)
            meta   = edb.meta()
            samples = json.loads(meta.get("samples", "[]"))
            edb.con.close()
        except Exception as exc:
            QMessageBox.warning(self, "Error", f"Could not open {path}:\n{exc}")
            return
        if path not in self._extra_dbs:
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

        merged_name = self._name_edit.text().strip() or "merged"
        out_path    = self._path_edit.text().strip()

        stage = _STAGE_CLASSIFY
        if self._stage_radios[_STAGE_ALIGN].isChecked():
            stage = _STAGE_ALIGN
        elif self._stage_radios[_STAGE_FASTQ].isChecked():
            stage = _STAGE_FASTQ

        if stage == _STAGE_FASTQ:
            self._show_fastq_command(selected, merged_name)
            return

        if not out_path:
            QMessageBox.warning(self, "No output path", "Please specify an output file path.")
            return

        self._run_btn.setEnabled(False)
        self._log.clear()
        self._progress.setRange(0, 0)
        self._progress.setVisible(True)

        if stage == _STAGE_ALIGN:
            self._run_align(selected, merged_name, out_path)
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

    def _run_align(self, infos: List[_SampleInfo], merged_name: str, out_path: str) -> None:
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
            sample_infos      = infos,
            merged_name       = merged_name,
            out_path          = out_path,
            classifier_kwargs = _cli_default_classifier_config(),
            nodes_path        = nodes_path,
            blast_db_dir      = blast_db_dir,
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
        self.merge_done.emit(path)

        reply = QMessageBox.question(
            self, "Merge complete",
            f"Merge complete.\nOpen {Path(path).name} in the viewer?",
            QMessageBox.Yes | QMessageBox.No,
        )
        if reply == QMessageBox.Yes:
            self.accept()

    def _on_error(self, msg: str) -> None:
        self._progress.setRange(0, 1)
        self._progress.setValue(0)
        self._run_btn.setEnabled(True)
        self._log.append(f"\n✗ Error: {msg}")
        QMessageBox.critical(self, "Merge failed", msg[:800])


# Backward-compat alias used by main_window.py
MergeSamplesDialog = MergeWizardDialog
