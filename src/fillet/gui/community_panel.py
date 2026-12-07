"""Fillet Community Analysis Panel — multi-plot workspace for aDNA community ecology.

Provides the "Community Analysis" tab inside the main AnalysisPanel.  Features:
  - Scope wizard (kingdom × rank × authenticity × min-reads filter)
  - sedaDNA mode (defaults to Horn-Morisita distance; Bray-Curtis otherwise)
  - 1×1 / 1×2 / 2×1 / 2×2 multi-plot canvas
  - 9 chart types with per-slot options
  - Sample grouping from batch metadata or user-supplied CSV
  - Group confidence ellipses, convex hulls, biplot arrows, envfit vectors
  - PERMANOVA / ANOSIM / betadisper stats bar (background thread)
  - SIMPER contribution chart
  - Extended alpha diversity (Shannon, Simpson, Pielou J′, Chao1, ACE, Fisher α,
    Good's coverage, Observed richness) with Kruskal-Wallis significance brackets
  - Rarefaction curves with plateau detection
  - Sample metadata import dialog + template generator
  - Scope preset library
  - Rich per-control tooltips (help buttons)
  - Export: PNG / SVG / PDF per slot or all slots; count matrix; stats TSV
"""
from __future__ import annotations

import json
import os
import io
import math
import csv
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

from qtpy.QtWidgets import (
    QWidget, QHBoxLayout, QVBoxLayout, QGridLayout, QLabel, QPushButton, QComboBox, QCheckBox, QSpinBox, QFileDialog, QSizePolicy, QFrame, QDialog, QDialogButtonBox,
    QTableWidget, QTableWidgetItem, QToolButton,
    QMessageBox, QLineEdit, QAbstractItemView,
    QListWidget, QListWidgetItem, QColorDialog,
)
from qtpy.QtCore import Qt, QThread, Signal, QTimer
from qtpy.QtGui import QColor

from .community_engine import (
    CommunityScope, SampleGroupRegistry,
    build_kingdom_map, build_scoped_matrix, build_scoped_matrix_ex,
    combine_with_evidence_filter, find_blank_samples, empty_sample_mask,
    compute_distance, compute_distance_cached, alpha_diversity, rarefaction_curve, rarefaction_curves,
    rarefaction_plateau,
    run_pcoa, run_nmds, run_nmds_cached, nmds_stress_band, run_permanova, run_anosim, run_betadisper,
    run_simper, species_scores, run_envfit, alpha_significance,
    KINGDOM_FILTER_LABELS, RANK_FILTER_LABELS, AUTH_FILTER_LABELS,
    DISTANCE_METRICS, ALPHA_METRICS, SCOPE_PRESETS, SEDADNA_DEFAULT_METRIC,
)

# ── Matplotlib imports ────────────────────────────────────────────────────────
try:
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
    import matplotlib.pyplot as plt
    import matplotlib.colors as mcolors
    import matplotlib.patches as mpatches
    from matplotlib.figure import Figure
    _MPL_OK = True
except ImportError:
    _MPL_OK = False

# ── Chart catalogue for community slots ───────────────────────────────────────
_COMMUNITY_CHARTS: List[Tuple[str, str]] = [
    ("PCoA",              "Principal Coordinates Analysis (Bray-Curtis or selectable distance)"),
    ("NMDS",              "Non-metric MDS — preserves rank-order of distances (preferred for non-linear structure)"),
    ("PCA",               "Principal Component Analysis on Hellinger-transformed counts"),
    ("Alpha Diversity",   "Per-sample diversity (Shannon, Simpson, Pielou J′, Chao1, ACE, …)"),
    ("Rarefaction",       "Species accumulation by read depth; plateau detection"),
    ("SIMPER",            "Taxa contributing most to between-group Bray-Curtis dissimilarity"),
    ("Stacked Bar",       "Proportional community composition stacked by taxon"),
    ("Heatmap",           "Taxa × samples read-count heatmap"),
    ("Bubble Plot",       "Grid: taxon vs sample; bubble area ∝ reads"),
    ("Stratigraphic",     "Stacked composition by age/depth with optional LR04, MIS, GISP2 climate overlays"),
]
_CHART_NAMES = [c[0] for c in _COMMUNITY_CHARTS]

# ── Tooltip texts ─────────────────────────────────────────────────────────────
_TT: Dict[str, str] = {
    "scope_kingdom": (
        "<b>Kingdom / Clade Filter</b><br>"
        "Restrict the analysis to taxa within a specific group.<br>"
        "<i>All organisms</i>: no filter — includes bacteria, archaea, eukaryotes, viruses.<br>"
        "<i>Bacteria / Eukaryotes / etc.</i>: only taxa whose lineage passes through that clade.<br>"
        "<b>aDNA note:</b> Consider comparing bacteria-only vs eukaryotes-only PCoA — "
        "the community structure drivers are often kingdom-specific."
    ),
    "scope_rank": (
        "<b>Rank Filter</b><br>"
        "Only include taxa at or below the selected rank level.<br>"
        "<i>Genus and below</i> (default): includes genus, species, and subspecies. "
        "Removes phylum/class hits that are too broad for community analysis.<br>"
        "<i>Species only</i>: maximum specificity; may lose many aDNA assignments with insufficient resolution.<br>"
        "Every read is counted once, at the taxon it was assigned to (direct reads); reads of taxa "
        "outside the scope are tallied as out of scope, never added to a parent row."
    ),
    "scope_auth": (
        "<b>Authenticity Filter</b><br>"
        "Only include taxa that meet the selected authentication threshold.<br>"
        "<i>Supported (Tier 1–3)</i> (default): authenticated taxa — sufficient evidence "
        "to be a genuine ancient DNA signal.<br>"
        "<i>All assigned</i>: every tier except T6; Composite / Damage / Plausible add a condition on top of the "
        "tier rule. Flagged (T6) and user-marked T6 taxa are never included.<br>"
        "<b>aDNA note:</b> For community composition, Tier 1–3 is usually the best balance "
        "between sensitivity and specificity."
    ),
    "scope_sedadna": (
        "<b>sedaDNA Mode</b><br>"
        "When enabled, changes the default distance metric to <b>Horn-Morisita</b>, "
        "which outperforms Bray-Curtis for sedimentary ancient DNA in a 2025 ISME "
        "Communications benchmark of 464 metric/ordination combinations.<br>"
        "Bray-Curtis was never among the top performers for degraded DNA — Horn-Morisita "
        "is more robust to unequal sequencing depth and preservation heterogeneity."
    ),
    "grouping": (
        "<b>Sample Grouping</b><br>"
        "Groups samples by a metadata field for coloring/shaping ordination points "
        "and for statistical tests (PERMANOVA, ANOSIM, SIMPER).<br>"
        "<i>site_name</i>: color by collection site — for spatial comparisons.<br>"
        "<i>batch_id</i>: color by sequencing batch — check for batch effects.<br>"
        "<i>age_BP_bin</i>: color by age quartile — temporal succession analysis.<br>"
        "<i>Manual groups</i>: define groups manually via the Edit button.<br>"
        "<b>Tip:</b> Import sample metadata from your batch TSV or a custom CSV."
    ),
    "pcoa": (
        "<b>PCoA — Principal Coordinates Analysis</b><br>"
        "Embeds samples in low-dimensional space preserving pairwise distances. "
        "Axis % = variance explained. Best with a biologically meaningful distance "
        "(Bray-Curtis, Horn-Morisita).<br>"
        "<b>aDNA note:</b> Horn-Morisita (sedaDNA mode) is recommended — outperforms "
        "Bray-Curtis for degraded DNA per the 2025 ISME benchmark."
    ),
    "nmds": (
        "<b>NMDS — Non-metric Multidimensional Scaling</b><br>"
        "Preserves rank-order (not magnitude) of distances. More robust than PCoA for "
        "non-Euclidean, non-linear community data. No eigenvalues → axes have no "
        "absolute meaning; compare sample clusters, not individual axis values.<br>"
        "<b>Stress</b> (Kruskal stress-1): <0.05 excellent · <0.10 good · <0.20 acceptable · >0.20 poor<br>"
        "<b>Method:</b> non-metric SMACOF, a PCoA start plus 20 random starts with a fixed seed; the lowest "
        "stress wins. Needs scikit-learn; without it the slot shows PCoA axes and says so."
    ),
    "pca": (
        "<b>PCA — Principal Component Analysis</b><br>"
        "Linear method applied to Hellinger-transformed counts (√proportion), "
        "which attenuates dominant taxa and makes raw counts suitable for Euclidean space. "
        "Axis % = variance explained."
    ),
    "alpha": (
        "<b>Alpha Diversity</b><br>"
        "Measures diversity within each sample. Displayed as boxplots per group with "
        "Kruskal-Wallis significance (H statistic, p-value) and a pairwise Mann-Whitney U "
        "post-hoc compact letter display (different letters = p < 0.05 after BH "
        "correction; not Dunn's test, which uses pooled rank sums instead).<br>"
        "<b>aDNA note:</b> Shannon H′ is most commonly reported; Simpson 1-D is more "
        "robust to rare singletons (which may be false positives in aDNA). "
        "Chao1 ⚠ is flagged — singletons in aDNA often reflect noise, not rare taxa."
    ),
    "rarefaction": (
        "<b>Rarefaction Curves</b><br>"
        "Sub-samples each sample at increasing read depths to show species discovery rate. "
        "A flattened curve confirms sufficient coverage; a rising curve signals "
        "incomplete community sampling.<br>"
        "Samples not reaching plateau (slope > 0.5 sp/100 reads at 90–100% depth) "
        "are flagged with ⚠."
    ),
    "simper": (
        "<b>SIMPER — Similarity Percentages</b><br>"
        "Decomposes between-group Bray-Curtis dissimilarity into per-taxon contributions. "
        "Shows which taxa drive differences between two groups. Bars show average "
        "contribution %; the ratio = avg/SD measures consistency of contribution.<br>"
        "<b>Note:</b> SIMPER identifies contributors, not statistically significant drivers. "
        "For significance, use PERMANOVA + IndVal (planned future feature)."
    ),
    "permanova": (
        "<b>PERMANOVA — Permutational MANOVA</b><br>"
        "Tests whether group centroids differ significantly in community space. "
        "R² = proportion of total variance explained (effect size). "
        "p-value from 999 permutations.<br>"
        "<b>Assumption:</b> groups must have homogeneous within-group dispersion "
        "(checked by betadisper below). A significant betadisper means PERMANOVA "
        "results are ambiguous."
    ),
    "anosim": (
        "<b>ANOSIM — Analysis of Similarities</b><br>"
        "R statistic: 0 = no difference, 1 = complete separation. "
        ">0.25 is considered meaningful ecological separation. "
        "Less powerful than PERMANOVA but more robust to unequal dispersion."
    ),
    "betadisper": (
        "<b>betadisper — Homogeneity of Dispersion</b><br>"
        "Tests whether groups have equal within-group spread (one-way ANOVA on the distances to the group "
        "centroids, as vegan::betadisper does). "
        "p < 0.05 = unequal spread → PERMANOVA result may reflect variability "
        "differences rather than centroid differences. "
        "Always check betadisper before interpreting PERMANOVA."
    ),
    "chao1_warning": (
        "<b>Chao1 ⚠</b><br>"
        "Chao1 uses singletons and doubletons to estimate true richness. "
        "In aDNA, singletons are often false positives (random alignments, "
        "contaminants) rather than genuinely rare taxa. "
        "Chao1 systematically over-estimates richness in aDNA samples. "
        "Prefer ACE, Observed richness, or Shannon on authenticated taxa only."
    ),
    "bray_curtis": (
        "<b>Bray-Curtis Dissimilarity</b><br>"
        "1 − 2·min(a,b)/(a+b). Range 0 (identical) to 1 (no overlap). "
        "Handles unequal depth well and is intuitive, but it performs poorly for "
        "sedaDNA under DNA degradation (2025 ISME benchmark). "
        "Use Horn-Morisita in sedaDNA mode for better results."
    ),
    "horn": (
        "<b>Horn-Morisita Distance</b><br>"
        "1 − Morisita-Horn overlap index. Robust to unequal sequencing depth and "
        "preservation heterogeneity. Recommended for sedimentary ancient DNA "
        "per the 2025 ISME Communications 464-combination benchmark. "
        "Often outperforms Bray-Curtis for degraded DNA samples."
    ),
    "aitchison": (
        "<b>Aitchison Distance (CLR)</b><br>"
        "Euclidean distance after centred log-ratio transformation. "
        "Treats compositional data correctly (relative vs absolute abundances). "
        "Requires a pseudocount for zero entries (0.5 added here). "
        "Good for high-throughput shotgun metagenomics where absolute counts are not meaningful."
    ),
    "ellipses": (
        "95% data ellipse per group: it covers about 95% of the group's samples (from their spread), "
        "not a confidence interval of the group mean. Overlap proves nothing; see PERMANOVA."
    ),
    "biplot": (
        "<b>Biplot Arrows</b><br>"
        "Arrows show which taxa correlate most strongly with the ordination axes. "
        "Arrow direction = which axis the taxon drives. Arrow length ∝ correlation strength (r). "
        "Colored by kingdom (blue=Bacteria, green=Plants, red=Animals, orange=Fungi)."
    ),
    "envfit": (
        "<b>envfit — Environmental Variable Fitting</b><br>"
        "Fits a continuous metadata variable (age, depth, latitude) onto the ordination "
        "as a vector. Arrow direction = increasing variable. Length ∝ correlation strength (r²). "
        "p-value from 999 permutations. "
        "A significant envfit result means the variable correlates with community turnover."
    ),
}

# Kingdom colors for biplot arrows
_KINGDOM_COLORS = {
    "Bacteria": "#4e79a7",
    "Archaea":  "#f28e2b",
    "Eukaryota": "#59a14f",
    "Viridiplantae": "#76b7b2",
    "Metazoa":  "#e15759",
    "Fungi":    "#edc948",
    "Viruses":  "#b07aa1",
    "": "#9e9e9e",
}


# ─────────────────────────────────────────────────────────────────────────────
# Small UI helpers
# ─────────────────────────────────────────────────────────────────────────────

def _lbl(text: str, bold: bool = False) -> QLabel:
    l = QLabel(text)
    if bold:
        f = l.font()
        f.setBold(True)
        l.setFont(f)
    # no hard-coded colour: the label inherits QPalette.WindowText so it stays legible in light AND dark themes
    return l


def _vsep() -> QFrame:
    f = QFrame()
    f.setFrameShape(QFrame.VLine)
    f.setFrameShadow(QFrame.Sunken)
    f.setFixedWidth(2)
    f.setStyleSheet("background: #2c3a4a;")
    return f


def _hsep() -> QFrame:
    f = QFrame()
    f.setFrameShape(QFrame.HLine)
    f.setFrameShadow(QFrame.Sunken)
    f.setFixedHeight(2)
    f.setStyleSheet("background: #2c3a4a;")
    return f


class _HelpButton(QToolButton):
    """Small (?) button that shows a rich tooltip popup."""
    def __init__(self, tooltip_html: str, parent=None) -> None:
        super().__init__(parent)
        self.setText("?")
        self.setFixedSize(18, 18)
        self.setStyleSheet(
            "QToolButton { background: #2c3a4a; color: #7890a0; "
            "border: 1px solid #3d5060; border-radius: 9px; font-size: 9px; font-weight: bold; }"
            "QToolButton:hover { color: #64b5f6; border-color: #64b5f6; }"
        )
        self.setToolTip(tooltip_html)
        self.setToolTipDuration(10000)


# ─────────────────────────────────────────────────────────────────────────────
# Background stats worker
# ─────────────────────────────────────────────────────────────────────────────

class _StatsWorker(QThread):
    """Compute PERMANOVA / ANOSIM / betadisper in background."""
    result_ready = Signal(dict)

    def __init__(self, D, groups, n_perm=999):
        super().__init__()
        self._D = D
        self._groups = groups
        self._n_perm = n_perm

    def run(self) -> None:
        out = {}
        try:
            out["permanova"] = run_permanova(self._D, self._groups, self._n_perm)
        except Exception as e:
            out["permanova"] = {"error": str(e)}
        try:
            out["anosim"] = run_anosim(self._D, self._groups, min(self._n_perm, 499))
        except Exception as e:
            out["anosim"] = {"error": str(e)}
        try:
            out["betadisper"] = run_betadisper(self._D, self._groups)
        except Exception:
            out["betadisper"] = None
        self.result_ready.emit(out)


# ─────────────────────────────────────────────────────────────────────────────
# Metadata import dialog
# ─────────────────────────────────────────────────────────────────────────────

class _MetadataImportDialog(QDialog):
    """Import sample metadata from a CSV/TSV, or generate a template."""

    _COLUMNS = [
        ("library_id",      "Library/Sample ID (required — must match sample names in Fillet)"),
        ("sample_id",       "Biological sample ID (may differ from library_id)"),
        ("site_name",       "Site or locality name"),
        ("batch_id",        "Sequencing batch identifier"),
        ("library_type",    "shotgun | enriched | amplicon"),
        ("control_type",    "sample | extraction_blank | library_blank | field_blank"),
        ("sample_age_type", "ancient | modern"),
        ("age_BP",          "Estimated age in years Before Present (numeric)"),
        ("age_uncertainty", "Age uncertainty ± years (numeric)"),
        ("latitude",        "Latitude decimal degrees (numeric)"),
        ("longitude",       "Longitude decimal degrees (numeric)"),
        ("depth_cm",        "Depth in core/section in cm (numeric)"),
        ("notes",           "Free-text notes"),
    ]

    metadata_imported = Signal(dict)  # sample_id → metadata dict

    def __init__(self, current_samples: List[str], parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Import Sample Metadata")
        self.setMinimumSize(600, 400)
        self._samples = list(current_samples)
        self._imported: Dict[str, Dict[str, Any]] = {}
        self._build_ui()

    def _build_ui(self) -> None:
        lay = QVBoxLayout(self)

        # Instructions
        lay.addWidget(_lbl(
            "Import metadata from a CSV/TSV file, or generate a blank template to fill in."
        ))

        # Button row
        btn_row = QHBoxLayout()
        btn_import = QPushButton("Browse for CSV/TSV…")
        btn_import.clicked.connect(self._import_file)
        btn_row.addWidget(btn_import)

        btn_tmpl = QPushButton("Generate Template…")
        btn_tmpl.setToolTip("Creates a template TSV pre-filled with your current sample names.")
        btn_tmpl.clicked.connect(self._generate_template)
        btn_row.addWidget(btn_tmpl)
        btn_row.addStretch()
        lay.addLayout(btn_row)

        lay.addWidget(_hsep())

        # Preview table
        lay.addWidget(_lbl("Preview:"))
        self._table = QTableWidget(0, len(self._COLUMNS))
        self._table.setHorizontalHeaderLabels([c[0] for c in self._COLUMNS])
        self._table.horizontalHeader().setStretchLastSection(True)
        self._table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self._table.setSelectionMode(QAbstractItemView.SingleSelection)
        lay.addWidget(self._table, 1)

        self._status = QLabel("")
        self._status.setStyleSheet("color: #7890a0; font-size: 9px;")
        lay.addWidget(self._status)

        btns = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        btns.accepted.connect(self._on_ok)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

    def _import_file(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "Open Metadata File", "", "Metadata files (*.csv *.tsv *.txt);;All files (*)"
        )
        if not path:
            return
        try:
            self._load_file(path)
        except Exception as e:
            QMessageBox.warning(self, "Import error", str(e))

    def _load_file(self, path: str) -> None:
        with open(path, newline="", encoding="utf-8-sig") as f:
            sample = f.read(4096)
            f.seek(0)
            dialect = csv.Sniffer().sniff(sample, delimiters=",\t")
            reader = csv.DictReader(f, dialect=dialect)
            rows = list(reader)

        if not rows:
            raise ValueError("File is empty or has no data rows.")

        # Normalize column names (case-insensitive)
        norm_rows = []
        for row in rows:
            norm_rows.append({k.strip().lower().replace(" ", "_"): v.strip()
                               for k, v in row.items()})

        # Build metadata dict
        imported: Dict[str, Dict[str, Any]] = {}
        for row in norm_rows:
            lid = row.get("library_id") or row.get("sample_id") or row.get("id")
            if not lid:
                continue
            imported[lid] = dict(row)

        self._imported = imported
        self._populate_table(norm_rows)
        self._status.setText(
            f"Loaded {len(imported)} samples from {os.path.basename(path)}"
        )

    def _populate_table(self, rows: List[Dict[str, str]]) -> None:
        col_keys = [c[0] for c in self._COLUMNS]
        self._table.setRowCount(len(rows))
        for ri, row in enumerate(rows):
            for ci, key in enumerate(col_keys):
                self._table.setItem(ri, ci, QTableWidgetItem(row.get(key, "")))

    def _generate_template(self) -> None:
        folder = QFileDialog.getExistingDirectory(self, "Save template to folder")
        if not folder:
            return
        path = os.path.join(folder, "fillet_sample_metadata_template.tsv")
        col_keys = [c[0] for c in self._COLUMNS]
        with open(path, "w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f, delimiter="\t")
            # Header row with column names
            writer.writerow(col_keys)
            # Comment row (second row, starts with #)
            writer.writerow(["# " + c[1] for c in self._COLUMNS])
            # One row per current sample
            for sid in self._samples:
                row = [sid] + [""] * (len(col_keys) - 1)
                writer.writerow(row)
        QMessageBox.information(
            self, "Template saved",
            f"Template saved to:\n{path}\n\n"
            f"Fill in the metadata columns and re-import the file."
        )
        # Open the folder
        try:
            import subprocess
            subprocess.Popen(["xdg-open", folder])
        except Exception:
            pass

    def _on_ok(self) -> None:
        if self._imported:
            self.metadata_imported.emit(self._imported)
        self.accept()


# ─────────────────────────────────────────────────────────────────────────────
# Group editor dialog
# ─────────────────────────────────────────────────────────────────────────────

class _GroupEditorDialog(QDialog):
    """Define manual sample groups with custom names, colors, and shapes."""

    groups_changed = Signal(dict)  # group_name → [sample_ids]

    _SHAPES = ["● Circle", "■ Square", "▲ Triangle up", "▼ Triangle down",
               "◆ Diamond", "✦ Star", "+ Plus", "× Cross", "⬟ Pentagon",
               "⬡ Hexagon"]
    _SHAPE_CODES = ["o", "s", "^", "v", "D", "*", "P", "X", "p", "h"]

    def __init__(self, samples: List[str],
                 current_groups: Dict[str, List[str]],
                 parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Edit Sample Groups")
        self.setMinimumSize(700, 480)
        self._samples = list(samples)
        self._groups: Dict[str, List[str]] = {k: list(v) for k, v in current_groups.items()}
        self._build_ui()

    def _build_ui(self) -> None:
        lay = QHBoxLayout(self)

        # Left: sample list
        left = QVBoxLayout()
        left.addWidget(_lbl("Samples (drag to group):"))
        self._sample_list = QListWidget()
        self._sample_list.setDragEnabled(True)
        for sid in self._samples:
            it = QListWidgetItem(sid)
            it.setData(Qt.UserRole, sid)
            self._sample_list.addItem(it)
        left.addWidget(self._sample_list)
        lay.addLayout(left, 1)

        # Center: group list
        center = QVBoxLayout()
        center.addWidget(_lbl("Groups:"))
        self._group_list = QListWidget()
        self._group_list.currentRowChanged.connect(self._on_group_selected)
        center.addWidget(self._group_list, 1)

        btn_row = QHBoxLayout()
        btn_add = QPushButton("+ New Group")
        btn_add.clicked.connect(self._add_group)
        btn_del = QPushButton("− Remove")
        btn_del.clicked.connect(self._del_group)
        btn_row.addWidget(btn_add)
        btn_row.addWidget(btn_del)
        center.addLayout(btn_row)
        lay.addLayout(center, 1)

        # Right: group properties
        right = QVBoxLayout()
        right.addWidget(_lbl("Group properties:"))
        self._prop_name = QLineEdit()
        self._prop_name.setPlaceholderText("Group name")
        self._prop_name.textChanged.connect(self._on_name_changed)
        right.addWidget(self._prop_name)

        col_row = QHBoxLayout()
        col_row.addWidget(_lbl("Color:"))
        self._color_btn = QPushButton("  ")
        self._color_btn.setFixedSize(32, 22)
        self._color_btn.clicked.connect(self._pick_color)
        col_row.addWidget(self._color_btn)
        col_row.addStretch()
        right.addLayout(col_row)

        right.addWidget(_lbl("Members (current group):"))
        self._member_list = QListWidget()
        self._member_list.setSelectionMode(QAbstractItemView.ExtendedSelection)
        right.addWidget(self._member_list, 1)

        btn_row2 = QHBoxLayout()
        btn_add_m = QPushButton("← Add selected samples")
        btn_add_m.clicked.connect(self._add_members)
        btn_rem_m = QPushButton("× Remove selected")
        btn_rem_m.clicked.connect(self._rem_members)
        btn_row2.addWidget(btn_add_m)
        btn_row2.addWidget(btn_rem_m)
        right.addLayout(btn_row2)

        btns = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        btns.accepted.connect(self._on_ok)
        btns.rejected.connect(self.reject)
        right.addWidget(btns)
        lay.addLayout(right, 1)

        self._refresh_group_list()
        self._current_group: Optional[str] = None
        self._group_colors: Dict[str, str] = {}

    def _refresh_group_list(self) -> None:
        self._group_list.clear()
        for g in self._groups:
            it = QListWidgetItem(f"{g}  ({len(self._groups[g])} samples)")
            it.setData(Qt.UserRole, g)
            self._group_list.addItem(it)

    def _on_group_selected(self, row: int) -> None:
        if row < 0:
            return
        item = self._group_list.item(row)
        if item is None:
            return
        g = item.data(Qt.UserRole)
        self._current_group = g
        self._prop_name.blockSignals(True)
        self._prop_name.setText(g)
        self._prop_name.blockSignals(False)
        c = self._group_colors.get(g, "#4e79a7")
        self._color_btn.setStyleSheet(f"background: {c};")
        self._member_list.clear()
        for sid in self._groups.get(g, []):
            self._member_list.addItem(QListWidgetItem(sid))

    def _on_name_changed(self, new_name: str) -> None:
        g = self._current_group
        if g is None or g == new_name or not new_name.strip():
            return
        # Rename in-place
        members = self._groups.pop(g, [])
        color = self._group_colors.pop(g, "#4e79a7")
        new_name = new_name.strip()
        self._groups[new_name] = members
        self._group_colors[new_name] = color
        self._current_group = new_name
        self._refresh_group_list()

    def _pick_color(self) -> None:
        c = QColorDialog.getColor(
            QColor(self._group_colors.get(self._current_group or "", "#4e79a7")),
            self, "Group color"
        )
        if c.isValid() and self._current_group:
            self._group_colors[self._current_group] = c.name()
            self._color_btn.setStyleSheet(f"background: {c.name()};")

    def _add_group(self) -> None:
        name = f"Group {len(self._groups) + 1}"
        self._groups[name] = []
        self._refresh_group_list()

    def _del_group(self) -> None:
        if self._current_group:
            self._groups.pop(self._current_group, None)
            self._current_group = None
            self._refresh_group_list()

    def _add_members(self) -> None:
        if not self._current_group:
            return
        for item in self._sample_list.selectedItems():
            sid = item.data(Qt.UserRole)
            if sid not in self._groups[self._current_group]:
                self._groups[self._current_group].append(sid)
        self._on_group_selected(self._group_list.currentRow())

    def _rem_members(self) -> None:
        if not self._current_group:
            return
        to_remove = {item.text() for item in self._member_list.selectedItems()}
        self._groups[self._current_group] = [
            s for s in self._groups[self._current_group] if s not in to_remove
        ]
        self._on_group_selected(self._group_list.currentRow())

    def _on_ok(self) -> None:
        self.groups_changed.emit({k: v for k, v in self._groups.items() if v})
        self.accept()

    def get_colors(self) -> Dict[str, str]:
        return dict(self._group_colors)


# ─────────────────────────────────────────────────────────────────────────────
# Individual plot slot
# ─────────────────────────────────────────────────────────────────────────────

class _PlotSlot(QWidget):
    """One configurable plot within the community multi-plot canvas."""

    dist_metric_changed = Signal(str)

    def __init__(self, slot_id: int, parent=None) -> None:
        super().__init__(parent)
        self._slot_id = slot_id
        self._chart = _CHART_NAMES[0]
        self._fig: Optional[Any] = None
        self._canvas: Optional[Any] = None
        # Cached data (set by parent panel)
        self._taxa_labels: List[str] = []
        self._mat: np.ndarray = np.zeros((0, 0), dtype=np.int64)
        self._samples: List[str] = []
        self._grouping: Dict[str, str] = {}
        self._group_colors: Dict[str, str] = {}
        self._group_shapes: Dict[str, str] = {}
        self._kingdom_map: Dict[str, Dict[str, str]] = {}
        self._nodes: List[dict] = []
        self._sedadna_mode: bool = True
        self._sedadna_applied: Optional[bool] = None   # the mode the default metric was last set for
        self._simper_pair: Optional[Tuple[str, str]] = None   # None = the first pair
        # Per-slot options
        self._distance_metric: str = SEDADNA_DEFAULT_METRIC
        self._n_arrows: int = 0   # 0 = off
        self._show_ellipses: bool = True
        self._hull_mode: str = "Ellipse"  # "Ellipse" | "Hull"
        self._show_labels: bool = True
        self._alpha_metric: str = "Shannon H′"
        self._envfit_field: str = "None"
        self._envfit_values: Optional[List[float]] = None
        self._pub_mode: bool = False
        self._build_ui()

    def _build_ui(self) -> None:
        lay = QVBoxLayout(self)
        lay.setContentsMargins(2, 2, 2, 2)
        lay.setSpacing(2)

        # Title bar
        title_bar = QHBoxLayout()
        self._chart_combo = QComboBox()
        for name, desc in _COMMUNITY_CHARTS:
            self._chart_combo.addItem(name)
            self._chart_combo.setItemData(self._chart_combo.count() - 1, desc, Qt.ToolTipRole)
        self._chart_combo.setFixedHeight(24)
        self._chart_combo.currentTextChanged.connect(self._on_chart_changed)
        title_bar.addWidget(self._chart_combo, 1)

        btn_export = QToolButton()
        btn_export.setText("⊞")
        btn_export.setFixedSize(22, 22)
        btn_export.setToolTip("Export this plot (PNG / SVG / PDF)")
        btn_export.clicked.connect(self._export_single)
        title_bar.addWidget(btn_export)
        lay.addLayout(title_bar)

        # Options bar (dynamic)
        self._opts_w = QWidget()
        self._opts_lay = QHBoxLayout(self._opts_w)
        self._opts_lay.setContentsMargins(0, 0, 0, 0)
        self._opts_lay.setSpacing(4)
        self._opts_w.setFixedHeight(28)
        lay.addWidget(self._opts_w)
        self._build_opts()

        # Canvas
        if _MPL_OK:
            self._fig = Figure(figsize=(4, 3))
            self._canvas = FigureCanvasQTAgg(self._fig)
            self._canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
            lay.addWidget(self._canvas, 1)
        else:
            lay.addWidget(_lbl("matplotlib not available"), 1)

    #: option widgets owned by the options bar: they are deleted (deleteLater) whenever the chart changes, so the attributes
    #: pointing at them are dropped at the same time (a stale reference raised "QComboBox has been deleted" later)
    _OPT_WIDGET_ATTRS = ("_dist_combo", "_ellipse_cb", "_arrows_spin", "_labels_cb", "_alpha_combo", "_labels_cb2",
                         "_simper_combo", "_strat_top_n_spin", "_strat_lr04_cb", "_strat_mis_cb", "_strat_gisp2b_cb",
                         "_strat_gisp2d_cb", "_strat_gisp2_d18o_cb")

    def _clear_opts(self) -> None:
        while self._opts_lay.count():
            item = self._opts_lay.takeAt(0)
            if item.widget():
                item.widget().deleteLater()
        for name in self._OPT_WIDGET_ATTRS:
            if name in self.__dict__:
                del self.__dict__[name]

    def _build_opts(self) -> None:
        self._clear_opts()
        chart = self._chart
        if chart in ("PCoA", "NMDS", "PCA"):
            if chart != "PCA":                # the PCA slot always uses Euclidean distance on Hellinger counts
                self._opts_lay.addWidget(_lbl("Dist:"))
                self._dist_combo = QComboBox()
                for m in DISTANCE_METRICS:
                    self._dist_combo.addItem(m)
                self._dist_combo.setCurrentText(
                    self._distance_metric if self._distance_metric in DISTANCE_METRICS
                    else DISTANCE_METRICS[0]
                )
                self._dist_combo.setFixedHeight(22)
                self._dist_combo.currentTextChanged.connect(self._on_dist_changed)
                self._opts_lay.addWidget(self._dist_combo)

                self._opts_lay.addWidget(_vsep())
            self._ellipse_cb = QCheckBox("Ellipses")
            self._ellipse_cb.setChecked(self._show_ellipses)
            self._ellipse_cb.setFixedHeight(20)
            self._ellipse_cb.setToolTip(_TT["ellipses"])
            self._ellipse_cb.stateChanged.connect(lambda v: setattr(self, "_show_ellipses", bool(v)) or self.render())
            self._opts_lay.addWidget(self._ellipse_cb)

            self._opts_lay.addWidget(_lbl("Arrows:"))
            self._arrows_spin = QSpinBox()
            self._arrows_spin.setRange(0, 20)
            self._arrows_spin.setValue(self._n_arrows)
            self._arrows_spin.setFixedSize(46, 22)
            self._arrows_spin.setToolTip(_TT["biplot"] + "\n0 = off")
            self._arrows_spin.valueChanged.connect(lambda v: setattr(self, "_n_arrows", v) or self.render())
            self._opts_lay.addWidget(self._arrows_spin)

            self._labels_cb = QCheckBox("Labels")
            self._labels_cb.setChecked(self._show_labels)
            self._labels_cb.setFixedHeight(20)
            self._labels_cb.stateChanged.connect(lambda v: setattr(self, "_show_labels", bool(v)) or self.render())
            self._opts_lay.addWidget(self._labels_cb)

            self._opts_lay.addWidget(_HelpButton(_TT.get(chart.lower(), "")))

        elif chart == "Alpha Diversity":
            self._opts_lay.addWidget(_lbl("Metric:"))
            self._alpha_combo = QComboBox()
            for m in ALPHA_METRICS:
                self._alpha_combo.addItem(m)
            self._alpha_combo.setCurrentText(self._alpha_metric)
            self._alpha_combo.setFixedHeight(22)
            self._alpha_combo.currentTextChanged.connect(self._on_alpha_changed)
            self._opts_lay.addWidget(self._alpha_combo)
            self._opts_lay.addWidget(_HelpButton(_TT["alpha"]))

        elif chart == "Rarefaction":
            self._labels_cb2 = QCheckBox("Labels")
            self._labels_cb2.setChecked(True)
            self._labels_cb2.setFixedHeight(20)
            self._opts_lay.addWidget(self._labels_cb2)
            self._opts_lay.addWidget(_HelpButton(_TT["rarefaction"]))

        elif chart == "SIMPER":
            self._opts_lay.addWidget(_lbl("Pair:"))
            self._simper_combo = QComboBox()
            self._simper_combo.setFixedHeight(22)
            self._simper_combo.setToolTip("Which pair of groups to decompose, or all pairs side by side.")
            self._refresh_simper_pairs()
            self._simper_combo.currentIndexChanged.connect(self._on_simper_pair_changed)
            self._opts_lay.addWidget(self._simper_combo)
            self._opts_lay.addWidget(_HelpButton(_TT["simper"]))

        elif chart == "Stratigraphic":
            self._opts_lay.addWidget(_lbl("Top N:"))
            self._strat_top_n_spin = QSpinBox()
            self._strat_top_n_spin.setRange(3, 30)
            self._strat_top_n_spin.setValue(getattr(self, "_strat_top_n", 12))
            self._strat_top_n_spin.setFixedSize(46, 22)
            self._strat_top_n_spin.valueChanged.connect(
                lambda v: setattr(self, "_strat_top_n", v) or self.render()
            )
            self._opts_lay.addWidget(self._strat_top_n_spin)

            self._opts_lay.addWidget(_vsep())

            self._strat_lr04_cb = QCheckBox("LR04")
            self._strat_lr04_cb.setChecked(getattr(self, "_strat_show_lr04", False))
            self._strat_lr04_cb.setToolTip("Overlay LR04 global benthic δ¹⁸O stack (0–5.3 Ma)")
            self._strat_lr04_cb.setFixedHeight(20)
            self._strat_lr04_cb.stateChanged.connect(
                lambda v: setattr(self, "_strat_show_lr04", bool(v)) or self.render()
            )
            self._opts_lay.addWidget(self._strat_lr04_cb)

            self._strat_mis_cb = QCheckBox("MIS")
            self._strat_mis_cb.setChecked(getattr(self, "_strat_show_mis", True))
            self._strat_mis_cb.setToolTip("Shade Marine Isotope Stage boundaries")
            self._strat_mis_cb.setFixedHeight(20)
            self._strat_mis_cb.stateChanged.connect(
                lambda v: setattr(self, "_strat_show_mis", bool(v)) or self.render()
            )
            self._opts_lay.addWidget(self._strat_mis_cb)

            self._strat_gisp2b_cb = QCheckBox("GISP2-B")
            self._strat_gisp2b_cb.setChecked(getattr(self, "_strat_show_gisp2_b", False))
            self._strat_gisp2b_cb.setToolTip("Overlay GISP2-B accumulation proxy (~700 cal BP range)")
            self._strat_gisp2b_cb.setFixedHeight(20)
            self._strat_gisp2b_cb.stateChanged.connect(
                lambda v: setattr(self, "_strat_show_gisp2_b", bool(v)) or self.render()
            )
            self._opts_lay.addWidget(self._strat_gisp2b_cb)

            self._strat_gisp2d_cb = QCheckBox("GISP2-D")
            self._strat_gisp2d_cb.setChecked(getattr(self, "_strat_show_gisp2_d", False))
            self._strat_gisp2d_cb.setToolTip("Overlay GISP2-D depth-age model (0–163 ka)")
            self._strat_gisp2d_cb.setFixedHeight(20)
            self._strat_gisp2d_cb.stateChanged.connect(
                lambda v: setattr(self, "_strat_show_gisp2_d", bool(v)) or self.render()
            )
            self._opts_lay.addWidget(self._strat_gisp2d_cb)

            self._strat_gisp2_d18o_cb = QCheckBox("GISP2-δ¹⁸O")
            self._strat_gisp2_d18o_cb.setChecked(getattr(self, "_strat_show_gisp2_d18o", False))
            self._strat_gisp2_d18o_cb.setToolTip(
                "Overlay GISP2 δ¹⁸O (Grootes & Stuiver 1997) — Greenland temp. proxy, last ~1133 yr"
            )
            self._strat_gisp2_d18o_cb.setFixedHeight(20)
            self._strat_gisp2_d18o_cb.stateChanged.connect(
                lambda v: setattr(self, "_strat_show_gisp2_d18o", bool(v)) or self.render()
            )
            self._opts_lay.addWidget(self._strat_gisp2_d18o_cb)

        self._opts_lay.addStretch()

    def _on_chart_changed(self, name: str) -> None:
        self._chart = name
        self._build_opts()
        self.render()

    def _on_dist_changed(self, metric: str) -> None:
        self._distance_metric = metric
        self.render()
        self.dist_metric_changed.emit(metric)

    def _on_alpha_changed(self, metric: str) -> None:
        self._alpha_metric = metric
        self.render()

    def _group_pairs(self) -> List[Tuple[str, str]]:
        groups = sorted({self._grouping.get(s, "Ungrouped") for s in self._samples})
        return [(a, b) for i, a in enumerate(groups) for b in groups[i + 1:]]

    def _refresh_simper_pairs(self) -> None:
        """Fill the SIMPER pair selector from the current groups (keeps the selection when it still exists)."""
        combo = self.__dict__.get("_simper_combo")
        if combo is None:
            return
        pairs = self._group_pairs()
        combo.blockSignals(True)
        combo.clear()
        for a, b in pairs:
            combo.addItem(f"{a} vs {b}", (a, b))
        if len(pairs) > 1:
            combo.addItem("All pairs", "ALL")
        want = self._simper_pair
        idx = 0
        for i in range(combo.count()):
            d = combo.itemData(i)
            if want is not None and (d == want or (isinstance(d, (list, tuple)) and isinstance(want, (list, tuple))
                                                    and tuple(d) == tuple(want))):
                idx = i
        combo.setCurrentIndex(idx)
        combo.blockSignals(False)

    def _on_simper_pair_changed(self, _i: int) -> None:
        combo = self.__dict__.get("_simper_combo")
        if combo is not None:
            self._simper_pair = combo.currentData()
        self.render()

    def set_data(
        self,
        taxa_labels: List[str],
        mat: np.ndarray,
        samples: List[str],
        grouping: Dict[str, str],
        group_colors: Dict[str, str],
        group_shapes: Dict[str, str],
        nodes: List[dict],
        kingdom_map: Dict[str, Dict[str, str]],
        sedadna_mode: bool = True,
        envfit_field: str = "None",
        envfit_values: Optional[List[float]] = None,
    ) -> None:
        self._taxa_labels = taxa_labels
        self._mat = mat
        self._samples = samples
        self._grouping = grouping
        self._group_colors = group_colors
        self._group_shapes = group_shapes
        self._nodes = nodes
        self._kingdom_map = kingdom_map
        self._sedadna_mode = sedadna_mode
        self._envfit_field = envfit_field
        self._envfit_values = envfit_values
        # sedaDNA mode picks the DEFAULT distance metric: apply it when the mode changes (not on every data push, which
        # would undo a metric the user chose on purpose)
        if self._sedadna_applied is None or self._sedadna_applied != bool(sedadna_mode):
            self._sedadna_applied = bool(sedadna_mode)
            self._distance_metric = SEDADNA_DEFAULT_METRIC if sedadna_mode else "Bray-Curtis"
            combo = self.__dict__.get("_dist_combo")
            if combo is not None:
                combo.blockSignals(True)
                combo.setCurrentText(self._distance_metric)
                combo.blockSignals(False)
        self._refresh_simper_pairs()
        self.render()

    def render(self) -> None:
        if not _MPL_OK or self._fig is None:
            return
        bg = "#0d1117" if not self._pub_mode else self._export_bg()
        self._fig.clear()
        self._fig.set_facecolor(bg)
        if self._mat.size == 0 or len(self._samples) == 0:
            ax = self._fig.add_subplot(111)
            ax.set_facecolor(bg)
            ax.text(0.5, 0.5, "No data\n(no samples ticked, or nothing in scope)",
                    ha="center", va="center", transform=ax.transAxes,
                    color="#7890a0", fontsize=9)
            ax.set_axis_off()
            self._canvas.draw()
            return
        try:
            fn = {
                "PCoA":           self._render_pcoa,
                "NMDS":           self._render_nmds,
                "PCA":            self._render_pca,
                "Alpha Diversity": self._render_alpha,
                "Rarefaction":    self._render_rarefaction,
                "SIMPER":         self._render_simper,
                "Stacked Bar":    self._render_stacked_bar,
                "Heatmap":        self._render_heatmap,
                "Bubble Plot":    self._render_bubble,
                "Stratigraphic":  self._render_stratigraphic,
            }.get(self._chart)
            if fn:
                fn()
        except Exception as exc:
            ax = self._fig.add_subplot(111)
            ax.text(0.5, 0.5, f"Render error:\n{exc}",
                    ha="center", va="center", transform=ax.transAxes,
                    color="#e03838", fontsize=8)
            ax.set_axis_off()
        try:
            self._fig.tight_layout(pad=0.8)
        except Exception:
            pass
        self._canvas.draw()

    # ── Axis styling ──────────────────────────────────────────────────────────

    def _export_bg(self) -> str:
        from ..export_theme import THEMES, normalise_theme
        return THEMES[normalise_theme(getattr(self, "_export_theme_active", None))]["fig_bg"]

    def render_export_figure(self, theme=None):
        """Render this slot's chart into a throw-away Figure on the export theme (white page by default; the
        explicit 'dark' option keeps navy) and return it.  The on-screen figure/canvas are untouched.
        (Makes the formerly dead ``_pub_mode`` switch real.)"""
        import matplotlib
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from ..export_theme import rc_for, apply_export_theme, normalise_theme, get_export_theme
        from ..figure_export import apply_vector_defaults, VECTOR_RC
        apply_vector_defaults()
        theme = normalise_theme(theme) if theme else get_export_theme()
        rc = dict(rc_for(theme))
        rc.update(VECTOR_RC)
        saved = (self._fig, self._canvas, self._pub_mode, getattr(self, "_export_theme_active", None))
        try:
            with matplotlib.rc_context(rc):
                size = tuple(self._fig.get_size_inches())
                fig = Figure(figsize=size, facecolor=rc["figure.facecolor"])
                self._fig, self._canvas = fig, FigureCanvasAgg(fig)
                self._pub_mode = True
                self._export_theme_active = theme
                self.render()
                apply_export_theme(fig, theme)
        finally:
            self._fig, self._canvas, self._pub_mode, self._export_theme_active = saved
        return fig

    def _ax_style(self, ax) -> None:
        if self._pub_mode:
            from ..export_theme import THEMES, normalise_theme
            t = THEMES[normalise_theme(getattr(self, "_export_theme_active", None))]
            ax.set_facecolor(t["axes_bg"])
            for sp in ax.spines.values():
                sp.set_color(t["spine"])
            ax.tick_params(colors=t["fg"])
            ax.xaxis.label.set_color(t["fg"])
            ax.yaxis.label.set_color(t["fg"])
            ax.title.set_color(t["fg"])
        else:
            ax.set_facecolor("#131a28")
            for sp in ax.spines.values():
                sp.set_color("#2c3a4a")
            ax.tick_params(colors="#c0cfe0")
            ax.xaxis.label.set_color("#c0cfe0")
            ax.yaxis.label.set_color("#c0cfe0")
            ax.title.set_color("#e6edf3")

    # ── Ordination helpers ────────────────────────────────────────────────────

    def _get_dist_metric(self) -> str:
        """The slot's distance metric. Always the remembered value: the options-bar combo (deleted whenever the chart
        changes) only writes into it, so this is safe after the slot has switched to a chart without a combo."""
        return self._distance_metric

    def _scatter_ordination(self, ax, coords: np.ndarray, title: str,
                            xlabel: str, ylabel: str) -> None:
        """Draw ordination scatter with group colors, shapes, ellipses, labels."""
        groups_list = [self._grouping.get(s, "Ungrouped") for s in self._samples]
        unique_g = sorted(set(groups_list))

        for g in unique_g:
            idx = [i for i, gg in enumerate(groups_list) if gg == g]
            if not idx:
                continue
            pts = coords[idx]
            c = self._group_colors.get(g, "#9e9e9e")
            m = self._group_shapes.get(g, "o")
            ax.scatter(pts[:, 0], pts[:, 1], c=c, marker=m, s=55,
                       edgecolors="white" if not self._pub_mode else "black",
                       linewidths=0.5, label=g, zorder=3)

            if self._show_labels:
                for i, pt in zip(idx, pts):
                    ax.annotate(self._samples[i], (pt[0], pt[1]),
                                fontsize=6, color=c,
                                xytext=(3, 3), textcoords="offset points", zorder=4)

            if self._show_ellipses and len(pts) >= 3:
                self._draw_ellipse(ax, pts, c)

        # Biplot arrows
        if self._n_arrows > 0 and self._mat.size > 0:
            self._draw_biplot(ax, coords)

        # envfit
        if self._envfit_values and self._envfit_field != "None":
            self._draw_envfit(ax, coords)

        ax.set_xlabel(xlabel, fontsize=8)
        ax.set_ylabel(ylabel, fontsize=8)
        ax.set_title(title, fontsize=9, fontweight="bold")
        if unique_g and len(unique_g) > 1:
            ax.legend(fontsize=7, framealpha=0.6,
                      facecolor="#1a2233" if not self._pub_mode else "white",
                      edgecolor="#3d5060")
        ax.axhline(0, color="#3d5060", lw=0.5, zorder=1)
        ax.axvline(0, color="#3d5060", lw=0.5, zorder=1)

    def _draw_ellipse(self, ax, pts: np.ndarray, color: str) -> None:
        from matplotlib.patches import Ellipse
        mean = pts.mean(axis=0)
        if self._hull_mode == "Hull":
            from matplotlib.patches import Polygon
            from scipy.spatial import ConvexHull
            try:
                hull = ConvexHull(pts)
                poly = Polygon(pts[hull.vertices], closed=True,
                               fill=True, alpha=0.08, facecolor=color,
                               edgecolor=color, linewidth=1, linestyle="--")
                ax.add_patch(poly)
            except Exception:
                pass
            return

        # Covariance ellipse (95% CI)
        cov = np.cov(pts.T)
        vals, vecs = np.linalg.eigh(cov)
        order = np.argsort(vals)[::-1]
        vals, vecs = vals[order], vecs[:, order]
        # chi2 2-DOF 95% quantile ≈ 5.991
        width = 2 * math.sqrt(5.991 * max(vals[0], 0))
        height = 2 * math.sqrt(5.991 * max(vals[1], 0))
        angle = math.degrees(math.atan2(*vecs[:, 0][::-1]))
        ell = Ellipse(xy=mean, width=width, height=height, angle=angle,
                      fill=True, alpha=0.10, facecolor=color,
                      edgecolor=color, linewidth=1.2, linestyle="--", zorder=2)
        ax.add_patch(ell)

    def _draw_biplot(self, ax, coords: np.ndarray) -> None:
        scores = species_scores(self._mat, coords, self._taxa_labels, self._n_arrows)
        if not scores:
            return
        # Scale arrows to fit plot
        xr = ax.get_xlim()
        yr = ax.get_ylim()
        if xr[1] == xr[0]:
            scale = 1.0
        else:
            scale = min(abs(xr[1] - xr[0]), abs(yr[1] - yr[0])) * 0.4

        for sc in scores:
            if sc["r2_total"] < 0.1:
                continue
            dx = sc["r1"] * scale
            dy = sc["r2"] * scale
            # Use species_scores()'s own row index rather than
            # taxa_labels.index(label) -- taxon display names aren't
            # guaranteed unique (real NCBI homonyms exist), so a name-based
            # lookup can silently resolve to a DIFFERENT taxon's row and
            # colour this arrow by the wrong kingdom.
            node_idx = sc.get("row_idx", -1)
            if node_idx >= 0 and node_idx < len(self._nodes):
                nd = self._nodes[node_idx]
                tid = str(nd.get("taxid", ""))
                kinfo = (self._kingdom_map.get(tid) or {})
                kcolor = _KINGDOM_COLORS.get(kinfo.get("superkingdom", ""), "#9e9e9e")
            else:
                kcolor = "#9e9e9e"
            ax.annotate("", xy=(dx, dy), xytext=(0, 0),
                        arrowprops=dict(arrowstyle="->", color=kcolor, lw=1.2))
            ax.text(dx * 1.1, dy * 1.1, sc["label"], fontsize=6, color=kcolor,
                    ha="center", va="center")

    def _draw_envfit(self, ax, coords: np.ndarray) -> None:
        vals = self._envfit_values
        if not vals or len(vals) != len(self._samples):
            return
        result = run_envfit(coords[:, :2], vals, label=self._envfit_field, n_perm=199)
        if result["r2_total"] < 0.01:
            return
        xr = ax.get_xlim()
        yr = ax.get_ylim()
        scale = min(abs(xr[1] - xr[0]), abs(yr[1] - yr[0])) * 0.45
        vec = result["vec"]
        dx = vec[0] * scale
        dy = vec[1] * scale
        p = result["p"]
        lstyle = "-" if p < 0.05 else "--"
        ax.annotate("", xy=(dx, dy), xytext=(0, 0),
                    arrowprops=dict(arrowstyle="->", color="#f5c518", lw=1.8, linestyle=lstyle))
        sig = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"
        ax.text(dx * 1.12, dy * 1.12,
                f"{result['label']}\n(r²={result['r2_total']:.2f}, {sig})",
                fontsize=6, color="#f5c518", ha="center", va="center")

    # ── Renderers ─────────────────────────────────────────────────────────────

    def _render_pcoa(self) -> None:
        metric = self._get_dist_metric()
        D = compute_distance_cached(self._mat, metric)
        coords, var_exp = run_pcoa(D)
        if coords.shape[1] < 2:
            return
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        pct1 = var_exp[0] * 100 if len(var_exp) > 0 else 0
        pct2 = var_exp[1] * 100 if len(var_exp) > 1 else 0
        self._scatter_ordination(
            ax, coords, f"PCoA — {metric}",
            f"PC1 ({pct1:.1f}%)", f"PC2 ({pct2:.1f}%)"
        )

    def _render_nmds(self) -> None:
        metric = self._get_dist_metric()
        D = compute_distance_cached(self._mat, metric)
        n = D.shape[0]
        if n < 3:
            return
        res = run_nmds_cached(D)
        coords, stress = res["coords"], res["stress"]
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        # Stress badge. ``stress`` is Kruskal stress-1 (0.05 / 0.10 / 0.20 bands). It is None when no real NMDS was
        # computed (scikit-learn missing -> PCoA axes; or too few distinct samples): that must read as a warning, not as a
        # fabricated "perfect fit" (see run_nmds()'s docstring).
        if stress is None:
            stress_color = "#e74c3c"
            stress_label = (res.get("message") or "no NMDS stress") + " ⚠"
            title = f"NMDS unavailable — {metric}" if res.get("method") == "degenerate" else f"NMDS fallback — {metric}"
        else:
            band = nmds_stress_band(stress)
            stress_color = {"excellent": "#27ae60", "good": "#27ae60", "acceptable": "#f39c12"}.get(band, "#e74c3c")
            stress_label = (f"Stress-1 = {stress:.3f} ({band}) ✓" if stress < 0.2
                            else f"Stress-1 = {stress:.3f} ({band}) ⚠")
            title = f"NMDS — {metric}"
        ax.text(0.98, 0.02, stress_label, transform=ax.transAxes,
                ha="right", va="bottom", fontsize=7, color=stress_color,
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#1a2233", edgecolor=stress_color))
        self._scatter_ordination(ax, coords, title, "NMDS1", "NMDS2")

    def _render_pca(self) -> None:
        # Hellinger transform → PCA
        totals = self._mat.sum(axis=0, keepdims=True).astype(float)
        totals[totals == 0] = 1
        hell = np.sqrt(self._mat.astype(float) / totals)
        # Euclidean distance in Hellinger space → run PCoA
        from scipy.spatial.distance import pdist, squareform
        D = squareform(pdist(hell.T, "euclidean"))
        coords, var_exp = run_pcoa(D)
        if coords.shape[1] < 2:
            return
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        pct1 = var_exp[0] * 100 if len(var_exp) > 0 else 0
        pct2 = var_exp[1] * 100 if len(var_exp) > 1 else 0
        self._scatter_ordination(
            ax, coords, "PCA (Hellinger)",
            f"PC1 ({pct1:.1f}%)", f"PC2 ({pct2:.1f}%)"
        )

    def _render_alpha(self) -> None:
        metric = self._alpha_metric
        vals = alpha_diversity(self._mat, metric)
        groups_list = [self._grouping.get(s, "Ungrouped") for s in self._samples]
        unique_g = sorted(set(groups_list))

        ax = self._fig.add_subplot(111)
        self._ax_style(ax)

        # Group data
        g_data = {g: [float(vals[i]) for i, gg in enumerate(groups_list) if gg == g and np.isfinite(vals[i])]
                  for g in unique_g}

        x_pos = range(len(unique_g))
        for xi, g in enumerate(unique_g):
            c = self._group_colors.get(g, "#4e79a7")
            d = g_data[g]
            if not d:
                continue
            vp = ax.violinplot([d], positions=[xi], showmedians=True)
            for part in vp["bodies"]:
                part.set_facecolor(c)
                part.set_alpha(0.5)
            for part in ("cmedians", "cbars", "cmins", "cmaxes"):
                if part in vp:
                    vp[part].set_color(c)
            # Jitter points
            jitter = np.random.default_rng(42).uniform(-0.08, 0.08, len(d))
            ax.scatter([xi + j for j in jitter], d, color=c, s=18, alpha=0.8, zorder=3)

        # Significance test
        if len(unique_g) >= 2:
            sig = alpha_significance(g_data)
            H, p_kw = sig["H"], sig["p_kw"]
            letters = sig["letters"]
            sig_text = f"H={H:.2f}, p={p_kw:.4f}"
            ax.set_title(f"{metric}\n{sig_text}", fontsize=9)
            # Compact letter display above each group
            ymax = max(v for d in g_data.values() for v in d) if g_data else 1
            for xi, g in enumerate(unique_g):
                ltr = letters.get(g, "")
                ax.text(xi, ymax * 1.05, ltr, ha="center", va="bottom",
                        fontsize=8, color=self._group_colors.get(g, "#9e9e9e"))
        else:
            ax.set_title(metric, fontsize=9)

        ax.set_xticks(list(x_pos))
        ax.set_xticklabels(unique_g, rotation=30, ha="right", fontsize=7)
        ax.set_ylabel(metric, fontsize=8)

        # Chao1 warning
        if "Chao1" in metric:
            ax.text(0.01, 0.99, "⚠ Chao1 unreliable for aDNA",
                    transform=ax.transAxes, fontsize=7, color="#f39c12",
                    va="top", ha="left")

    def _render_rarefaction(self) -> None:
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        show_labels = getattr(self, "_labels_cb2", None)
        show_labels = show_labels.isChecked() if show_labels else True
        curves = rarefaction_curves(self._mat, steps=25)       # vectorised + cached: a redraw of the same matrix is free

        for j, sid in enumerate(self._samples):
            depths, richness = curves[j]
            g = self._grouping.get(sid, "Ungrouped")
            c = self._group_colors.get(g, "#4e79a7")
            at_plateau = rarefaction_plateau(depths, richness)
            lw = 1.5 if at_plateau else 1.0
            ls = "-" if at_plateau else "--"
            ax.plot(depths, richness, color=c, lw=lw, ls=ls, alpha=0.8)
            if show_labels:
                label = sid
                if not at_plateau:
                    label += " ⚠"
                if depths:
                    ax.text(depths[-1], richness[-1], label,
                            fontsize=6, color=c, ha="left", va="center")

        ax.set_xlabel("Read depth", fontsize=8)
        ax.set_ylabel("Observed richness", fontsize=8)
        ax.set_title("Rarefaction curves (⚠ = not at plateau)", fontsize=9)
        ax.text(0.01, 0.99, "Solid = plateau reached  --  Dashed = not at plateau",
                transform=ax.transAxes, fontsize=6, color="#7890a0", va="top")

    def _render_simper(self) -> None:
        groups_list = [self._grouping.get(s, "Ungrouped") for s in self._samples]
        unique_g = sorted(set(groups_list))
        if len(unique_g) < 2:
            ax = self._fig.add_subplot(111)
            self._ax_style(ax)
            ax.text(0.5, 0.5, "Need ≥ 2 groups for SIMPER.\nSet a grouping variable.",
                    ha="center", va="center", transform=ax.transAxes,
                    color="#7890a0", fontsize=9)
            ax.set_axis_off()
            return

        results = run_simper(self._mat, self._taxa_labels, groups_list, top_n=15)
        if not results:
            return

        sel = self._simper_pair
        if sel == "ALL":
            pairs = list(results.keys())[:6]
        else:
            pair = tuple(sel) if sel is not None else None
            pairs = [pair if pair in results else list(results.keys())[0]]

        n = len(pairs)
        for k, pair in enumerate(pairs):
            ax = self._fig.add_subplot(n, 1, k + 1)
            self._ax_style(ax)
            self._draw_simper_pair(ax, results[pair], pair, compact=n > 1)
        if sel == "ALL" and len(results) > 6:
            self._fig.text(0.99, 0.01, f"first 6 of {len(results)} pairs", ha="right", va="bottom", fontsize=6)

    def _draw_simper_pair(self, ax, entries, pair, compact: bool = False) -> None:
        g1, g2 = pair
        names = [e["taxon"] for e in entries][: (8 if compact else 15)]
        entries = entries[: len(names)]
        pcts = [e["pct"] for e in entries]
        ratios = [min(e["ratio"], 5.0) for e in entries]

        y = range(len(names))
        c1 = self._group_colors.get(g1, "#4e79a7")
        bars = ax.barh(list(y), pcts, color=c1, alpha=0.75)
        for bar, ratio in zip(bars, ratios):
            alpha = 0.3 + ratio / 5.0 * 0.7
            bar.set_alpha(alpha)

        ax.set_yticks(list(y))
        ax.set_yticklabels(names, fontsize=6 if compact else 7)
        ax.set_xlabel("Contribution to dissimilarity (%)", fontsize=8)
        # SIMPER always decomposes Bray-Curtis dissimilarity specifically (the standard
        # method has no equivalent per-taxon decomposition for other metrics) -- name it
        # explicitly in the chart itself, not just the tab label/tooltip, since a metric
        # other than Bray-Curtis (e.g. sedaDNA mode's Horn-Morisita default) may be
        # selected for PERMANOVA/ordination elsewhere in this same panel.
        ax.set_title(f"SIMPER (Bray-Curtis): {g1} vs {g2}", fontsize=8 if compact else 9)
        ax.invert_yaxis()

        if not compact:
            # Cumulative line
            cum = np.cumsum(pcts)
            ax2 = ax.twiny()
            ax2.plot(cum, list(y), color="#f5c518", lw=1.2, ls="--", alpha=0.8)
            ax2.set_xlabel("Cumulative %", fontsize=7, color="#f5c518")
            ax2.tick_params(colors="#f5c518", labelsize=6)
            ax2.axvline(50, color="#f5c518", lw=0.8, alpha=0.5)


    def _render_stacked_bar(self) -> None:
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        mat = self._mat.astype(float)
        totals = mat.sum(axis=0, keepdims=True)
        totals[totals == 0] = 1
        props = mat / totals
        n_taxa = min(props.shape[0], 20)
        top_idx = np.argsort(props.sum(axis=1))[::-1][:n_taxa]

        palette = ["#4e79a7", "#f28e2b", "#e15759", "#76b7b2", "#59a14f",
                   "#edc948", "#b07aa1", "#ff9da7", "#9c755f", "#bab0ac",
                   "#17becf", "#bcbd22", "#d62728", "#9467bd", "#8c564b",
                   "#e377c2", "#7f7f7f", "#dbdb8d", "#c5b0d5", "#c49c94"]

        bottom = np.zeros(props.shape[1])
        for k, ti in enumerate(top_idx):
            c = palette[k % len(palette)]
            ax.bar(range(props.shape[1]), props[ti], bottom=bottom,
                   color=c, label=self._taxa_labels[ti] if ti < len(self._taxa_labels) else str(ti))
            bottom += props[ti]

        # everything below the top taxa goes into an "Other" band, so every bar reaches 1
        other = np.clip(np.where(mat.sum(axis=0) > 0, 1.0 - bottom, 0.0), 0.0, 1.0)
        has_other = bool((other > 1e-9).any())
        if has_other:
            ax.bar(range(props.shape[1]), other, bottom=bottom, color="#9e9e9e", label="Other taxa")

        ax.set_xticks(range(props.shape[1]))
        ax.set_xticklabels(self._samples, rotation=40, ha="right", fontsize=7)
        ax.set_ylabel("Proportion", fontsize=8)
        ax.set_title("Stacked Bar (proportions, top 20 taxa + Other)" if has_other
                     else "Stacked Bar (proportions, top 20 taxa)", fontsize=9)
        ax.set_ylim(0, 1)
        ax.legend(fontsize=6 if n_taxa <= 12 else 5, bbox_to_anchor=(1.01, 1), loc="upper left",
                  framealpha=0.5, facecolor="#1a2233" if not self._pub_mode else "white")

    def _render_heatmap(self) -> None:
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        mat = np.log1p(self._mat.astype(float))
        n_show = min(mat.shape[0], 40)
        top_rows = np.argsort(mat.sum(axis=1))[::-1][:n_show]
        data = mat[top_rows]
        labels = [self._taxa_labels[i] for i in top_rows if i < len(self._taxa_labels)]
        cmap = "Blues" if self._pub_mode else "viridis"
        from ..figure_export import vector_matrix
        im = vector_matrix(ax, data, cmap=cmap)  # vector cells (no bitmap)
        ax.set_xticks(range(len(self._samples)))
        from ..figure_export import heatmap_label
        ax.set_xticklabels([heatmap_label(s_, 24) for s_ in self._samples], rotation=40, ha="right", fontsize=7)
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels([heatmap_label(l_) for l_ in labels], fontsize=7)
        ax.set_title("Heatmap (log1p reads, top 40 taxa)", fontsize=9)
        try:
            self._fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02, label="log1p reads")
        except Exception:
            pass

    def _render_bubble(self) -> None:
        ax = self._fig.add_subplot(111)
        self._ax_style(ax)
        n_show = min(self._mat.shape[0], 30)
        top_rows = np.argsort(self._mat.sum(axis=1))[::-1][:n_show]
        labels = [self._taxa_labels[i] for i in top_rows if i < len(self._taxa_labels)]
        data = self._mat[top_rows].astype(float)
        dmax = data.max()
        if dmax > 0:
            data = data / dmax * 800
        for yi in range(data.shape[0]):
            for xi in range(data.shape[1]):
                if data[yi, xi] > 0:
                    g = self._grouping.get(self._samples[xi], "Ungrouped")
                    c = self._group_colors.get(g, "#4e79a7")
                    ax.scatter(xi, yi, s=data[yi, xi], color=c, alpha=0.7, zorder=3)
        ax.set_xticks(range(len(self._samples)))
        ax.set_xticklabels(self._samples, rotation=40, ha="right", fontsize=7)
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels(labels, fontsize=7)
        ax.set_title("Bubble Plot (bubble area ∝ reads)", fontsize=9)
        ax.set_xlim(-0.5, len(self._samples) - 0.5)
        ax.set_ylim(-0.5, len(labels) - 0.5)

    def _render_stratigraphic(self) -> None:
        age_field = self._envfit_field if self._envfit_field in ("age_BP", "depth_cm") else None
        if age_field is None or self._envfit_values is None:
            ax = self._fig.add_subplot(111)
            self._ax_style(ax)
            ax.text(
                0.5, 0.5,
                "Stratigraphic plot requires age/depth metadata.\n\n"
                "1. Import sample metadata via the Metadata button.\n"
                "2. Set the 'Envfit' dropdown above to age_BP or depth_cm.",
                ha="center", va="center", transform=ax.transAxes,
                color="#7890a0", fontsize=8, multialignment="center",
            )
            ax.set_axis_off()
            return

        # Build sorted order (younger at top → ascending Y from top)
        n = len(self._samples)
        ages = list(self._envfit_values)
        try:
            order = sorted(range(n), key=lambda i: float(ages[i]) if ages[i] is not None else 0.0)
        except (TypeError, ValueError):
            order = list(range(n))
        sorted_ages = [float(ages[i]) for i in order]
        sorted_samples = [self._samples[i] for i in order]

        mat = self._mat[:, order].astype(float)
        totals = mat.sum(axis=0, keepdims=True)
        totals[totals == 0] = 1
        props = mat / totals

        top_n = getattr(self, "_strat_top_n", 12)
        top_idx = np.argsort(props.sum(axis=1))[::-1][:top_n]

        show_lr04 = getattr(self, "_strat_show_lr04", False)
        show_mis = getattr(self, "_strat_show_mis", True)
        show_gisp2_b = getattr(self, "_strat_show_gisp2_b", False)
        show_gisp2_d = getattr(self, "_strat_show_gisp2_d", False)
        show_gisp2_d18o = getattr(self, "_strat_show_gisp2_d18o", False)

        # Determine column layout
        climate_flags = [show_lr04, show_gisp2_b, show_gisp2_d, show_gisp2_d18o]
        climate_labels_all = ["LR04 δ¹⁸O", "GISP2-B accum.", "GISP2-D depth", "GISP2 δ¹⁸O"]
        active_climates = [(lbl, flag) for lbl, flag in zip(climate_labels_all, climate_flags) if flag]
        n_climate = len(active_climates)
        n_cols = 1 + n_climate

        bg = "#0d1117" if not self._pub_mode else "white"
        tc = "#c0cfe0" if not self._pub_mode else "#222"

        if n_cols > 1:
            import matplotlib.gridspec as gridspec
            gs = gridspec.GridSpec(1, n_cols, figure=self._fig,
                                   width_ratios=[3] + [1] * n_climate,
                                   wspace=0.05)
            ax_main = self._fig.add_subplot(gs[0])
            climate_axes = [self._fig.add_subplot(gs[i + 1], sharey=ax_main)
                            for i in range(n_climate)]
        else:
            ax_main = self._fig.add_subplot(111)
            climate_axes = []

        all_axes = [ax_main] + climate_axes
        for ax in all_axes:
            self._ax_style(ax)

        palette = [
            "#4e79a7", "#f28e2b", "#e15759", "#76b7b2", "#59a14f",
            "#edc948", "#b07aa1", "#ff9da7", "#9c755f", "#bab0ac",
            "#17becf", "#bcbd22", "#d62728", "#9467bd", "#8c564b",
        ]

        # Bar height: fill ~60% of the space between adjacent samples
        if len(sorted_ages) > 1:
            age_range = max(sorted_ages) - min(sorted_ages)
            bar_h = age_range / max(len(sorted_ages) * 1.5, 1.0)
        else:
            bar_h = max(sorted_ages[0] * 0.05, 50) if sorted_ages else 50

        legend_patches = []
        for si in range(len(sorted_samples)):
            left = 0.0
            for ti, top_i in enumerate(top_idx):
                w = props[top_i, si]
                if w <= 0:
                    continue
                c = palette[ti % len(palette)]
                ax_main.barh(sorted_ages[si], w, height=bar_h, left=left,
                             color=c, edgecolor="none", alpha=0.88)
                left += w
            # Sample label on right
            ax_main.text(1.02, sorted_ages[si], sorted_samples[si],
                         va="center", ha="left", fontsize=6, color=tc,
                         transform=ax_main.get_yaxis_transform())

        for ti, top_i in enumerate(top_idx):
            if top_i < len(self._taxa_labels):
                import matplotlib.patches as mpatches
                legend_patches.append(
                    mpatches.Patch(color=palette[ti % len(palette)],
                                   label=self._taxa_labels[top_i])
                )

        y_min = min(sorted_ages) - bar_h
        y_max = max(sorted_ages) + bar_h
        ax_main.set_ylim(y_max, y_min)  # invert: older (larger) at bottom
        ax_main.set_xlim(0, 1)
        ax_main.set_xlabel("Proportion", fontsize=8, color=tc)
        y_label = "Age (BP)" if age_field == "age_BP" else "Depth (cm)"
        ax_main.set_ylabel(y_label, fontsize=8, color=tc)
        ax_main.set_title(f"Stratigraphic composition (top {len(top_idx)} taxa)", fontsize=9, color=tc)

        if legend_patches and len(top_idx) <= 15:
            ax_main.legend(handles=legend_patches, fontsize=6,
                           bbox_to_anchor=(0.0, -0.12), loc="upper left", ncol=3,
                           framealpha=0.4 if not self._pub_mode else 0.8,
                           facecolor=bg)

        # MIS shading across all panels
        if show_mis:
            try:
                from ..paleoclimate import load_mis_boundaries
                mis = load_mis_boundaries()
                MIS_COLORS = ["#E3F2FD", "#FFF8E1"]
                for i in range(len(mis) - 1):
                    b0 = mis[i]
                    b1 = mis[i + 1]
                    a0, a1 = b0.age_BP, b1.age_BP
                    if a1 < y_min or a0 > y_max:
                        continue
                    lo = max(a0, y_min)
                    hi = min(a1, y_max)
                    color = MIS_COLORS[i % 2]
                    for ax in all_axes:
                        ax.axhspan(lo, hi, alpha=0.15, color=color, zorder=0)
                    mid = (lo + hi) / 2
                    lbl = f"MIS {b0.label.split('/')[0]}"
                    ax_main.text(-0.02, mid, lbl, va="center", ha="right",
                                 fontsize=5, color="#8090a0", alpha=0.7,
                                 transform=ax_main.get_yaxis_transform())
            except Exception:
                pass

        # Climate side panels
        for ci, (clim_label, _) in enumerate(active_climates):
            cax = climate_axes[ci]
            cax.set_xlabel(clim_label, fontsize=7, color=tc)
            cax.tick_params(labelleft=False, left=False, labelsize=6, colors=tc)
            try:
                from ..paleoclimate import load_lr04, load_gisp2_b, load_gisp2_d, load_gisp2_d18o
                if "LR04" in clim_label:
                    series = load_lr04()
                    clim_color = "#4e9af1"
                elif "GISP2-B" in clim_label:
                    series = load_gisp2_b()
                    clim_color = "#59c479"
                elif "GISP2-D" in clim_label and "δ" not in clim_label:
                    series = load_gisp2_d()
                    clim_color = "#e8a040"
                else:
                    series = load_gisp2_d18o()
                    clim_color = "#1565C0"
                mask = (series.ages_BP >= y_min) & (series.ages_BP <= y_max)
                ages_c = series.ages_BP[mask]
                vals_c = series.values[mask]
                if len(ages_c) > 0:
                    order_c = np.argsort(ages_c)
                    cax.plot(vals_c[order_c], ages_c[order_c], color=clim_color, lw=1.0)
                    cax.set_ylim(y_max, y_min)
                else:
                    cax.text(0.5, 0.5, "No data\nin range",
                             ha="center", va="center", transform=cax.transAxes,
                             fontsize=6, color="#7890a0")
            except Exception:
                pass

    # ── Export ────────────────────────────────────────────────────────────────

    def _export_single(self) -> None:
        if self._fig is None:
            return
        path, filt = QFileDialog.getSaveFileName(
            self, "Export Plot", f"community_{self._chart.lower().replace(' ', '_')}.png",
            "PNG (*.png);;SVG (*.svg);;PDF (*.pdf)"
        )
        if not path:
            return
        ext = os.path.splitext(path)[1].lower() or ".png"
        dpi = 300 if ext == ".png" else None
        self.save_themed(path, dpi=dpi)

    def save_themed(self, target, fmt=None, dpi=None, theme=None) -> None:
        """Save this slot's chart on the export theme (white by default); ``target`` = path or file object."""
        from ..export_theme import THEMES, normalise_theme, get_export_theme
        th = normalise_theme(theme) if theme else get_export_theme()
        fig = self.render_export_figure(th)
        fig.savefig(target, format=fmt, dpi=dpi, bbox_inches="tight",
                    facecolor=THEMES[th]["fig_bg"], edgecolor="none")

    def get_figure_bytes(self, fmt: str = "png") -> bytes:
        if self._fig is None:
            return b""
        buf = io.BytesIO()
        self.save_themed(buf, fmt=fmt, dpi=150)
        return buf.getvalue()


# ─────────────────────────────────────────────────────────────────────────────
# Main Community Analysis Panel
# ─────────────────────────────────────────────────────────────────────────────

class CommunityAnalysisPanel(QWidget):
    """Community Analysis tab — the top-level widget added to AnalysisPanel."""

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._tree_data: Optional[dict] = None
        self._all_samples: List[str] = []
        self._all_nodes: List[dict] = []
        self._kingdom_map: Dict[str, Dict[str, str]] = {}
        self._scope = CommunityScope()
        self._registry = SampleGroupRegistry()
        # blanks / negative controls (never analysed unless "Include blanks" is ticked), the toolbar's evidence filter
        # (max tier, min reads, basis; None = no filter) and the samples that actually entered the matrix
        self._blank_samples: set = set()
        self._evidence_state: Optional[tuple] = None
        self._matrix_samples: List[str] = []
        self._empty_dropped: List[str] = []
        self._scoped = None
        self._grouping_field: str = "None"
        self._grouping: Dict[str, str] = {}
        self._group_colors: Dict[str, str] = {}
        self._group_shapes: Dict[str, str] = {}
        self._envfit_field: str = "None"
        self._stats_metric: str = ""
        self._stats_worker: Optional[_StatsWorker] = None
        # Keeps a strong ref to a superseded-but-still-running _StatsWorker
        # until it actually finishes. _start_stats() is re-entered by its own
        # debounce timer whenever grouping/samples/n_perm change again while a
        # PERMANOVA/ANOSIM run (n_perm defaults to 999) is still in flight --
        # the previous `if isRunning(): quit(); wait(500)` was not sufficient
        # (run() never starts a Qt event loop, so quit() is a no-op, and a
        # real permutation test routinely takes longer than 500ms), so
        # self._stats_worker got reassigned to the new worker while the old
        # one was still actually running. With no other reference kept, Python
        # would drop the old worker right there, and Qt aborts with "QThread:
        # Destroyed while thread is still running" the moment it's garbage
        # collected (same bug class as assembly_panel's _LoadWorker/_workers).
        self._retiring_stats_workers: List[_StatsWorker] = []
        self._debounce = QTimer()
        self._debounce.setSingleShot(True)
        self._debounce.timeout.connect(self._update_all_slots)
        self._stats_debounce = QTimer()
        self._stats_debounce.setSingleShot(True)
        self._stats_debounce.timeout.connect(self._start_stats)
        # Cached filtered matrix
        self._taxa_labels: List[str] = []
        self._mat: np.ndarray = np.zeros((0, 0), dtype=np.int64)
        self._filtered_nodes: List[dict] = []
        self._layout_mode: str = "2x2"   # "1x1" | "1x2" | "2x1" | "2x2"
        self._slots: List[_PlotSlot] = []
        self._build_ui()

    # ── Public API ────────────────────────────────────────────────────────────

    def set_db_path(self, db_path: str) -> None:
        """Load sample_meta from the .fillet SQLite and register it for grouping/envfit."""
        import sqlite3
        try:
            con = sqlite3.connect(db_path)
            cur = con.execute(
                "SELECT sample_id, age_BP, depth_cm, site_name, latitude, longitude, extra_json "
                "FROM sample_meta"
            )
            meta: Dict[str, Dict[str, Any]] = {}
            for row in cur.fetchall():
                sid, age, depth, site, lat, lon, extra = row
                d: Dict[str, Any] = {}
                if age is not None:
                    d["age_BP"] = float(age)
                if depth is not None:
                    d["depth_cm"] = float(depth)
                if site:
                    d["site_name"] = str(site)
                if lat is not None:
                    d["latitude"] = float(lat)
                if lon is not None:
                    d["longitude"] = float(lon)
                if extra:
                    try:
                        d.update(json.loads(extra))
                    except Exception:
                        pass
                if d:
                    meta[sid] = d
            con.close()
            if meta:
                self._registry.load_metadata(meta)
                self._refresh_grouping_fields()
        except Exception:
            pass  # older .fillet files or no sample_meta table — silently skip

    def set_data(
        self,
        tree_data: Optional[dict],
        samples: List[str],
        sample_colors: Dict[str, QColor],
        active_samples: Optional[List[str]] = None,
    ) -> None:
        self._tree_data = tree_data
        self._all_samples = list(active_samples or samples)
        self._all_nodes = []
        if tree_data:
            from .community_engine import _walk_tree_all
            _walk_tree_all(tree_data, self._all_nodes)
        self._kingdom_map = build_kingdom_map(tree_data)
        self._registry.set_samples(self._all_samples)
        # Negative controls: the same detection Analysis mode uses; they start unticked, badged, and are not analysed
        self._blank_samples = find_blank_samples(self._all_nodes, self._all_samples)
        self._fill_sample_list()
        # Refresh grouping field dropdown
        self._refresh_grouping_fields()
        self._on_scope_changed()

    def _fill_sample_list(self, keep_ticks: bool = False) -> None:
        """(Re)build the sample list. ``keep_ticks`` keeps the user's ticks of the samples that are still listed."""
        ticks = {}
        if keep_ticks:
            for i in range(self._sample_list.count()):
                it = self._sample_list.item(i)
                ticks[it.data(Qt.UserRole)] = it.checkState()
        self._sample_list.blockSignals(True)
        self._sample_list.clear()
        include_blanks = self._include_blanks_cb.isChecked()
        for sid in self._all_samples:
            is_blank = sid in self._blank_samples
            it = QListWidgetItem(f"{sid} [blank]" if is_blank else sid)
            it.setData(Qt.UserRole, sid)
            if is_blank:
                it.setCheckState(Qt.Unchecked)
                if not include_blanks:
                    it.setFlags(it.flags() & ~Qt.ItemIsUserCheckable)       # shown, but not analysable
                it.setToolTip("Negative control (blank)."
                              + ("" if include_blanks else " Shown, not analysed: tick 'Include blanks' to analyse it."))
            else:
                it.setCheckState(ticks.get(sid, Qt.Checked))
            if is_blank and include_blanks and ticks.get(sid) == Qt.Checked:
                it.setCheckState(Qt.Checked)
            self._sample_list.addItem(it)
        self._sample_list.blockSignals(False)

    # ── Filters that live outside the panel ───────────────────────────────────

    def set_evidence_filter(self, max_tier: int = 6, min_reads: int = 0, basis: str = "direct") -> None:
        """The main window's evidence-tier / read-count filter changed: re-render (when 'Follow toolbar filter' is on)."""
        from .evidence_filter import clean_basis, clean_max_tier, clean_min_reads, is_active
        mt, mr, bs = clean_max_tier(max_tier), clean_min_reads(min_reads), clean_basis(basis)
        self._evidence_state = (mt, mr, bs) if is_active(mt, mr) else None
        if self._follow_cb.isChecked():
            self._on_scope_changed()

    def refresh_user_marks(self) -> None:
        """User T6 marks changed (they are applied to the shared in-memory tree): rebuild the matrix and the plots."""
        self._on_scope_changed()

    # ── UI construction ───────────────────────────────────────────────────────

    def _build_ui(self) -> None:
        root = QVBoxLayout(self)
        root.setContentsMargins(4, 4, 4, 4)
        root.setSpacing(4)

        # Scope bar
        root.addWidget(self._build_scope_bar())
        # one-line account of what entered the matrix: reads in / out of scope, blanks and empty samples left out
        self._status_note = QLabel("")
        self._status_note.setWordWrap(True)
        self._status_note.setAccessibleName("Community scope status")
        root.addWidget(self._status_note)
        root.addWidget(_hsep())

        # Grouping bar + metadata
        root.addWidget(self._build_grouping_bar())
        root.addWidget(_hsep())

        # Stats bar
        self._stats_bar = self._build_stats_bar()
        root.addWidget(self._stats_bar)
        root.addWidget(_hsep())

        # Layout controls
        root.addWidget(self._build_layout_bar())

        # Multi-plot canvas
        self._canvas_widget = QWidget()
        self._canvas_grid = QGridLayout(self._canvas_widget)
        self._canvas_grid.setSpacing(4)
        self._canvas_grid.setContentsMargins(0, 0, 0, 0)
        root.addWidget(self._canvas_widget, 1)

        # Export bar
        root.addWidget(_hsep())
        root.addWidget(self._build_export_bar())

        # Build default 2x2 layout
        self._rebuild_canvas("2x2")

    def _build_scope_bar(self) -> QWidget:
        w = QWidget()
        w.setFixedHeight(38)
        lay = QHBoxLayout(w)
        lay.setContentsMargins(4, 2, 4, 2)
        lay.setSpacing(6)

        lay.addWidget(_lbl("Scope:", bold=True))

        # Kingdom
        lay.addWidget(_lbl("Kingdom:"))
        self._kingdom_combo = QComboBox()
        for l in KINGDOM_FILTER_LABELS:
            self._kingdom_combo.addItem(l)
        self._kingdom_combo.setCurrentText(self._scope.kingdom_filter)
        self._kingdom_combo.setFixedHeight(24)
        self._kingdom_combo.currentTextChanged.connect(self._on_scope_changed)
        lay.addWidget(self._kingdom_combo)
        lay.addWidget(_HelpButton(_TT["scope_kingdom"]))

        lay.addWidget(_vsep())

        # Rank
        lay.addWidget(_lbl("Rank:"))
        self._rank_combo = QComboBox()
        for key, label in RANK_FILTER_LABELS.items():
            self._rank_combo.addItem(label, key)
        idx = self._rank_combo.findData(self._scope.rank_filter)
        if idx >= 0:
            self._rank_combo.setCurrentIndex(idx)
        self._rank_combo.setFixedHeight(24)
        self._rank_combo.currentIndexChanged.connect(self._on_scope_changed)
        lay.addWidget(self._rank_combo)
        lay.addWidget(_HelpButton(_TT["scope_rank"]))

        lay.addWidget(_vsep())

        # Auth
        lay.addWidget(_lbl("Auth:"))
        self._auth_combo = QComboBox()
        for l in AUTH_FILTER_LABELS:
            self._auth_combo.addItem(l)
        self._auth_combo.setCurrentText(self._scope.auth_filter)
        self._auth_combo.setFixedHeight(24)
        self._auth_combo.currentTextChanged.connect(self._on_scope_changed)
        lay.addWidget(self._auth_combo)
        lay.addWidget(_HelpButton(_TT["scope_auth"]))

        lay.addWidget(_vsep())

        # Min reads
        lay.addWidget(_lbl("Min reads:"))
        self._min_reads_spin = QSpinBox()
        self._min_reads_spin.setRange(1, 100)
        self._min_reads_spin.setValue(self._scope.min_reads)
        self._min_reads_spin.setFixedSize(52, 24)
        self._min_reads_spin.setToolTip(
            "Minimum DIRECT reads a taxon needs, summed over the ticked, non-blank samples (not per sample). "
            "The toolbar filter's read limit replaces it when set."
        )
        self._min_reads_spin.valueChanged.connect(self._on_scope_changed)
        lay.addWidget(self._min_reads_spin)

        self._follow_cb = QCheckBox("Follow toolbar filter")
        self._follow_cb.setChecked(True)
        self._follow_cb.setToolTip(
            "Also apply the main window's evidence-tier and read-count filter (the stricter tier limit wins).")
        self._follow_cb.stateChanged.connect(self._on_scope_changed)
        lay.addWidget(self._follow_cb)

        lay.addWidget(_vsep())

        # sedaDNA mode
        self._sedadna_cb = QCheckBox("sedaDNA mode")
        self._sedadna_cb.setChecked(self._scope.sedadna_mode)
        self._sedadna_cb.setToolTip(_TT["scope_sedadna"])
        self._sedadna_cb.stateChanged.connect(self._on_scope_changed)
        lay.addWidget(self._sedadna_cb)

        lay.addWidget(_vsep())

        # Preset
        lay.addWidget(_lbl("Preset:"))
        self._preset_combo = QComboBox()
        self._preset_combo.addItem("— custom —", None)
        for p in SCOPE_PRESETS:
            self._preset_combo.addItem(p["name"], p)
        self._preset_combo.setFixedHeight(24)
        self._preset_combo.currentIndexChanged.connect(self._on_preset_selected)
        lay.addWidget(self._preset_combo)

        lay.addStretch()

        # Taxon count badge
        self._scope_badge = QLabel("0 taxa")
        self._scope_badge.setStyleSheet("color: #64b5f6; font-size: 9px;")
        lay.addWidget(self._scope_badge)

        return w

    def _build_grouping_bar(self) -> QWidget:
        w = QWidget()
        w.setFixedHeight(38)
        lay = QHBoxLayout(w)
        lay.setContentsMargins(4, 2, 4, 2)
        lay.setSpacing(6)

        lay.addWidget(_lbl("Group by:", bold=True))

        self._group_combo = QComboBox()
        self._group_combo.addItem("None", "None")
        self._group_combo.setFixedHeight(24)
        self._group_combo.currentIndexChanged.connect(self._on_grouping_changed)
        lay.addWidget(self._group_combo)
        lay.addWidget(_HelpButton(_TT["grouping"]))

        lay.addWidget(_vsep())

        btn_edit = QPushButton("Edit groups…")
        btn_edit.setFixedHeight(26)
        btn_edit.clicked.connect(self._show_group_editor)
        lay.addWidget(btn_edit)

        btn_import = QPushButton("Import metadata…")
        btn_import.setFixedHeight(26)
        btn_import.clicked.connect(self._show_metadata_import)
        lay.addWidget(btn_import)

        lay.addWidget(_vsep())

        lay.addWidget(_lbl("envfit:"))
        self._envfit_combo = QComboBox()
        self._envfit_combo.addItem("None", "None")
        self._envfit_combo.setFixedHeight(24)
        self._envfit_combo.setToolTip(_TT["envfit"])
        self._envfit_combo.currentIndexChanged.connect(self._on_envfit_changed)
        lay.addWidget(self._envfit_combo)
        lay.addWidget(_HelpButton(_TT["envfit"]))

        # Sample selector (collapsible)
        lay.addWidget(_vsep())
        lay.addWidget(_lbl("Samples:"))
        self._sample_list = QListWidget()
        self._sample_list.setFixedHeight(26)
        self._sample_list.setFixedWidth(140)
        self._sample_list.itemChanged.connect(self._on_samples_changed)
        lay.addWidget(self._sample_list)

        self._include_blanks_cb = QCheckBox("Include blanks")
        self._include_blanks_cb.setChecked(False)
        self._include_blanks_cb.setToolTip(
            "Negative controls are shown but not analysed. Tick to allow ticking them (not recommended: they "
            "would enter the matrix, diversity, ordinations and groups).")
        self._include_blanks_cb.stateChanged.connect(self._on_include_blanks_changed)
        lay.addWidget(self._include_blanks_cb)

        lay.addStretch()
        return w

    def _build_stats_bar(self) -> QWidget:
        w = QWidget()
        w.setFixedHeight(34)
        lay = QHBoxLayout(w)
        lay.setContentsMargins(4, 2, 4, 2)
        lay.setSpacing(8)

        self._stats_permanova = QLabel("PERMANOVA: —")
        self._stats_permanova.setStyleSheet("font-size: 9px;")
        self._stats_permanova.setToolTip(_TT["permanova"])
        lay.addWidget(self._stats_permanova)

        lay.addWidget(_vsep())

        self._stats_anosim = QLabel("ANOSIM: —")
        self._stats_anosim.setStyleSheet("font-size: 9px;")
        self._stats_anosim.setToolTip(_TT["anosim"])
        lay.addWidget(self._stats_anosim)

        lay.addWidget(_vsep())

        self._stats_betadisper = QLabel("betadisper: —")
        self._stats_betadisper.setStyleSheet("font-size: 9px;")
        self._stats_betadisper.setToolTip(_TT["betadisper"])
        lay.addWidget(self._stats_betadisper)

        lay.addWidget(_vsep())

        btn_recalc = QPushButton("↻ Recalc stats")
        btn_recalc.setFixedHeight(26)
        btn_recalc.clicked.connect(self._start_stats)
        lay.addWidget(btn_recalc)

        lay.addWidget(_lbl("Perms:"))
        self._n_perm_spin = QSpinBox()
        self._n_perm_spin.setRange(99, 9999)
        self._n_perm_spin.setValue(999)
        self._n_perm_spin.setFixedSize(66, 24)
        self._n_perm_spin.setToolTip("Number of permutations for PERMANOVA/ANOSIM.")
        lay.addWidget(self._n_perm_spin)

        lay.addWidget(_HelpButton(
            _TT["permanova"] + "<br>" + _TT["anosim"] + "<br>" + _TT["betadisper"]
        ))

        lay.addStretch()
        return w

    def _build_layout_bar(self) -> QWidget:
        w = QWidget()
        w.setFixedHeight(30)
        lay = QHBoxLayout(w)
        lay.setContentsMargins(4, 0, 4, 0)
        lay.setSpacing(4)
        lay.addWidget(_lbl("Layout:"))
        for mode_label, mode_key in [("1×1", "1x1"), ("1×2", "1x2"), ("2×1", "2x1"), ("2×2", "2x2")]:
            btn = QPushButton(mode_label)
            btn.setFixedSize(36, 24)
            btn.setCheckable(True)
            btn.setChecked(mode_key == "2x2")
            btn.clicked.connect(lambda chk, m=mode_key: self._rebuild_canvas(m))
            lay.addWidget(btn)
            if mode_key == "2x2":
                self._layout_btn_default = btn
        lay.addWidget(_vsep())
        btn_redraw = QPushButton("↻ Redraw all")
        btn_redraw.setFixedHeight(26)
        btn_redraw.clicked.connect(self._update_all_slots)
        lay.addWidget(btn_redraw)
        lay.addStretch()
        return w

    def _build_export_bar(self) -> QWidget:
        w = QWidget()
        w.setFixedHeight(30)
        lay = QHBoxLayout(w)
        lay.setContentsMargins(4, 0, 4, 0)
        lay.setSpacing(6)

        btn_all = QPushButton("Export All Plots…")
        btn_all.setFixedHeight(26)
        btn_all.clicked.connect(self._export_all)
        lay.addWidget(btn_all)

        btn_mat = QPushButton("Export Count Matrix")
        btn_mat.setFixedHeight(26)
        btn_mat.setToolTip("Save the filtered taxa × samples count matrix as a TSV file.")
        btn_mat.clicked.connect(self._export_matrix)
        lay.addWidget(btn_mat)

        btn_stats = QPushButton("Export Stats TSV")
        btn_stats.setFixedHeight(26)
        btn_stats.clicked.connect(self._export_stats)
        lay.addWidget(btn_stats)

        lay.addStretch()
        from ..export_theme import make_export_theme_combo
        lay.addWidget(make_export_theme_combo())
        return w

    # ── Canvas management ─────────────────────────────────────────────────────

    def _rebuild_canvas(self, mode: str) -> None:
        self._layout_mode = mode
        # Clear existing slots
        for slot in self._slots:
            slot.hide()
            self._canvas_grid.removeWidget(slot)
            slot.deleteLater()
        self._slots.clear()

        configs = {
            "1x1": [(0, 0)],
            "1x2": [(0, 0), (0, 1)],
            "2x1": [(0, 0), (1, 0)],
            "2x2": [(0, 0), (0, 1), (1, 0), (1, 1)],
        }
        default_charts = ["PCoA", "Alpha Diversity", "NMDS", "SIMPER"]
        positions = configs.get(mode, configs["2x2"])

        for idx, (row, col) in enumerate(positions):
            slot = _PlotSlot(idx)
            chart = default_charts[idx] if idx < len(default_charts) else _CHART_NAMES[0]
            slot._chart_combo.setCurrentText(chart)
            slot._chart = chart
            self._canvas_grid.addWidget(slot, row, col)
            self._slots.append(slot)
            if idx == 0:
                # _start_stats() reads its distance metric from slot 0 specifically
                # (see its own "Use default distance metric from first slot" comment)
                # -- without this, changing slot 0's metric dropdown updates its own
                # chart but silently leaves PERMANOVA/ANOSIM/betadisper computed
                # against the PREVIOUS metric, with no on-screen indication they're
                # now stale.
                slot.dist_metric_changed.connect(lambda _metric: self._stats_debounce.start(600))

        self._update_all_slots()

    # ── Scope and grouping management ─────────────────────────────────────────

    def _current_scope(self) -> CommunityScope:
        """The scope shown in the bar, combined with the toolbar's evidence filter when 'Follow toolbar filter' is on."""
        scope = CommunityScope(
            kingdom_filter=self._kingdom_combo.currentText(),
            rank_filter=self._rank_combo.currentData() or "genus_below",
            auth_filter=self._auth_combo.currentText(),
            min_reads=self._min_reads_spin.value(),
            sedadna_mode=self._sedadna_cb.isChecked(),
            leaf_priority=True,
        )
        if self._follow_cb.isChecked():
            scope = combine_with_evidence_filter(scope, self._evidence_state)
        return scope

    def _active_samples(self) -> List[str]:
        """The ticked samples, in list order. Blanks never count unless 'Include blanks' is on. NO fallback: unticking
        every sample means no samples (the panel then says so), it must not silently analyse all of them."""
        include_blanks = self._include_blanks_cb.isChecked()
        result = []
        for i in range(self._sample_list.count()):
            it = self._sample_list.item(i)
            if it and it.checkState() == Qt.Checked:
                sid = it.data(Qt.UserRole) or it.text()
                if sid in self._blank_samples and not include_blanks:
                    continue
                result.append(sid)
        return result

    def _on_scope_changed(self) -> None:
        self._debounce.start(300)

    def _on_samples_changed(self) -> None:
        self._debounce.start(300)

    def _on_include_blanks_changed(self) -> None:
        self._fill_sample_list(keep_ticks=True)
        self._debounce.start(300)

    def _on_preset_selected(self) -> None:
        preset = self._preset_combo.currentData()
        if preset is None:
            return
        self._kingdom_combo.blockSignals(True)
        self._rank_combo.blockSignals(True)
        self._auth_combo.blockSignals(True)
        self._min_reads_spin.blockSignals(True)
        self._sedadna_cb.blockSignals(True)

        self._kingdom_combo.setCurrentText(preset.get("kingdom_filter", "All organisms"))
        idx = self._rank_combo.findData(preset.get("rank_filter", "genus_below"))
        if idx >= 0:
            self._rank_combo.setCurrentIndex(idx)
        self._auth_combo.setCurrentText(preset.get("auth_filter", "Supported (Tier 1–3)"))
        self._min_reads_spin.setValue(preset.get("min_reads", 1))
        self._sedadna_cb.setChecked(preset.get("sedadna_mode", True))

        self._kingdom_combo.blockSignals(False)
        self._rank_combo.blockSignals(False)
        self._auth_combo.blockSignals(False)
        self._min_reads_spin.blockSignals(False)
        self._sedadna_cb.blockSignals(False)
        self._on_scope_changed()

    def _rebuild_matrix(self) -> None:
        scope = self._current_scope()
        samples = self._active_samples()
        sm = build_scoped_matrix_ex(self._tree_data, samples, scope, self._kingdom_map)
        mat = sm.matrix
        # a sample with no reads in scope has no community: leave it out of every analysis, and say so
        empty = empty_sample_mask(mat)        # no taxa at all (zero rows): nothing is dropped, "no data" shows instead
        self._empty_dropped = [s for s, e in zip(samples, empty) if e]
        self._matrix_samples = [s for s, e in zip(samples, empty) if not e]
        if empty.any():
            mat = mat[:, ~empty]
        self._scoped = sm
        self._taxa_labels = sm.labels
        self._mat = mat
        self._filtered_nodes = sm.nodes
        self._scope_badge.setText(f"{len(sm.labels)} taxa")
        self._status_note.setText(self._status_text(sm, scope))

    def _status_text(self, sm, scope: CommunityScope) -> str:
        """What entered the matrix and what did not (reads out of scope, blanks, empty samples)."""
        if not self._all_samples:
            return ""
        parts = []
        if not sm.samples:
            return "No samples selected: tick at least one sample."
        parts.append(f"{len(self._matrix_samples)} sample(s), {len(sm.labels)} taxa, "
                     f"{sm.in_scope_reads():,} direct reads in scope")
        out = sm.out_of_scope_reads()
        parts.append(f"{out:,} of {sm.total_reads():,} classified reads out of scope"
                     + (f" ({int(sm.flagged.sum()):,} in T6 taxa)" if int(sm.flagged.sum()) else ""))
        if self._blank_samples and not self._include_blanks_cb.isChecked():
            parts.append(f"{len(self._blank_samples)} blank(s) excluded: " + ", ".join(sorted(self._blank_samples)))
        elif self._blank_samples:
            parts.append("blanks INCLUDED in the analysis: " + ", ".join(sorted(self._blank_samples)))
        if self._empty_dropped:
            parts.append(f"{len(self._empty_dropped)} sample(s) with no reads in scope left out: "
                         + ", ".join(self._empty_dropped))
        return "; ".join(parts) + "."


    def _refresh_grouping_fields(self) -> None:
        current = self._group_combo.currentData() or "None"
        self._group_combo.blockSignals(True)
        self._group_combo.clear()
        self._group_combo.addItem("None", "None")
        self._group_combo.addItem("Manual groups", "manual")
        available = self._registry.available_group_fields()
        for field in available:
            self._group_combo.addItem(field, field)
        idx = self._group_combo.findData(current)
        if idx >= 0:
            self._group_combo.setCurrentIndex(idx)
        self._group_combo.blockSignals(False)

        # envfit fields
        current_ef = self._envfit_combo.currentData() or "None"
        self._envfit_combo.blockSignals(True)
        self._envfit_combo.clear()
        self._envfit_combo.addItem("None", "None")
        for field in ["age_BP", "depth_cm", "latitude", "longitude"]:
            vals = self._registry.get_continuous_metadata(field)
            if vals is not None:
                self._envfit_combo.addItem(field, field)
        idx = self._envfit_combo.findData(current_ef)
        if idx >= 0:
            self._envfit_combo.setCurrentIndex(idx)
        self._envfit_combo.blockSignals(False)

    def _on_grouping_changed(self) -> None:
        field = self._group_combo.currentData() or "None"
        self._grouping_field = field
        if field == "None":
            self._grouping = {}
            self._group_colors = {}
            self._group_shapes = {}
        else:
            self._grouping = self._registry.get_grouping(field)
            self._group_colors = self._registry.group_colors(self._grouping)
            self._group_shapes = self._registry.group_shapes(self._grouping)
        self._update_all_slots()
        self._stats_debounce.start(500)

    def _on_envfit_changed(self) -> None:
        field = self._envfit_combo.currentData() or "None"
        self._envfit_field = field
        self._update_all_slots()          # the values are read for the samples that entered the matrix, there

    # ── Slot data push ────────────────────────────────────────────────────────

    def _update_all_slots(self) -> None:
        self._rebuild_matrix()
        samples = list(self._matrix_samples)        # the samples that actually entered the matrix (columns, in order)
        # Rebuild grouping for active samples
        if self._grouping_field and self._grouping_field != "None":
            self._registry.set_samples(samples)
            self._grouping = self._registry.get_grouping(self._grouping_field)
            self._group_colors = self._registry.group_colors(self._grouping)
            self._group_shapes = self._registry.group_shapes(self._grouping)

        envfit_vals = None
        if self._envfit_field != "None":
            self._registry.set_samples(samples)
            envfit_vals = self._registry.get_continuous_metadata(self._envfit_field)

        for slot in self._slots:
            slot.set_data(
                taxa_labels=self._taxa_labels,
                mat=self._mat,
                samples=samples,
                grouping=self._grouping,
                group_colors=self._group_colors,
                group_shapes=self._group_shapes,
                nodes=self._filtered_nodes,
                kingdom_map=self._kingdom_map,
                sedadna_mode=self._sedadna_cb.isChecked(),
                envfit_field=self._envfit_field,
                envfit_values=envfit_vals,
            )

        # Schedule stats if grouping is set
        if self._grouping:
            self._stats_debounce.start(600)

    # ── Statistics worker ─────────────────────────────────────────────────────

    def _start_stats(self) -> None:
        if self._mat.size == 0:
            return
        if not self._grouping:
            self._stats_permanova.setText("PERMANOVA: no grouping set")
            self._stats_anosim.setText("ANOSIM: —")
            self._stats_betadisper.setText("betadisper: —")
            return

        samples = list(self._matrix_samples)         # blanks and empty samples are not in the matrix, so not in the groups
        groups = [self._grouping.get(s, "Ungrouped") for s in samples]
        if len(set(groups)) < 2:
            self._stats_permanova.setText("PERMANOVA: need ≥ 2 groups")
            return

        # Use default distance metric from first slot
        metric = self._slots[0]._get_dist_metric() if self._slots else "Bray-Curtis"
        self._stats_metric = metric
        try:
            D = compute_distance_cached(self._mat, metric)
        except Exception:
            return

        n_perm = self._n_perm_spin.value()
        self._stats_permanova.setText("PERMANOVA: computing…")
        self._stats_anosim.setText("ANOSIM: computing…")
        self._stats_betadisper.setText("betadisper: computing…")

        if self._stats_worker is not None and self._stats_worker.isRunning():
            old = self._stats_worker
            self._stats_worker = None
            # Disconnect so the superseded run's (possibly much later) result
            # can't clobber the new run's output once it lands.
            try:
                old.result_ready.disconnect(self._on_stats_result)
            except (TypeError, RuntimeError):
                pass
            # Still a no-op (see the __init__ comment: run() never starts a Qt
            # event loop for quit() to act on) -- left in harmlessly from the
            # pre-fix code. The actual fix is the retiring-list + finished-
            # signal wiring below, not this call.
            old.quit()
            self._retiring_stats_workers.append(old)
            old.finished.connect(
                lambda o=old: self._retiring_stats_workers.remove(o)
                if o in self._retiring_stats_workers else None
            )

        self._stats_worker = _StatsWorker(D, groups, n_perm)
        self._stats_worker.result_ready.connect(self._on_stats_result)
        self._stats_worker.start()

    def _on_stats_result(self, out: dict) -> None:
        # Name the metric these numbers were actually computed against -- shown
        # on-screen and carried into the exported TSV (_export_stats() just dumps
        # each label's current text verbatim), so switching the distance-metric
        # dropdown can never leave a stale, unlabeled result on screen with no
        # way to tell which metric it came from.
        metric_tag = f" [{self._stats_metric}]" if self._stats_metric else ""

        perm = out.get("permanova") or {}
        if "error" in perm:
            self._stats_permanova.setText(f"PERMANOVA{metric_tag}: error — {perm['error']}")
        else:
            R2 = perm.get("R2", 0)
            F = perm.get("F", 0)
            p = perm.get("p", 1)
            sig = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"
            f_txt = "∞ (perfect separation)" if perm.get("perfect_separation") or math.isinf(F) else f"{F:.2f}"
            self._stats_permanova.setText(
                f"PERMANOVA{metric_tag}: R²={R2:.3f}  F={f_txt}  p={p:.4f} {sig}"
            )
            # Color code by significance
            color = "#27ae60" if p < 0.05 else "#7890a0"
            self._stats_permanova.setStyleSheet(f"color: {color}; font-size: 9px;")

        anosim = out.get("anosim") or {}
        if "error" in anosim:
            self._stats_anosim.setText(f"ANOSIM{metric_tag}: error")
        else:
            R = anosim.get("R", 0)
            p2 = anosim.get("p", 1)
            sig2 = "***" if p2 < 0.001 else "**" if p2 < 0.01 else "*" if p2 < 0.05 else "ns"
            self._stats_anosim.setText(f"ANOSIM{metric_tag}: R={R:.3f}  p={p2:.4f} {sig2}")
            color2 = "#27ae60" if p2 < 0.05 else "#7890a0"
            self._stats_anosim.setStyleSheet(f"color: {color2}; font-size: 9px;")

        bd = out.get("betadisper")
        if bd is None:
            self._stats_betadisper.setText(f"betadisper{metric_tag}: —")
        else:
            F_bd = bd.get("F", 0)
            p_bd = bd.get("p", 1)
            if p_bd < 0.05:
                msg = f"betadisper{metric_tag}: ⚠ p={p_bd:.4f} (unequal spread — interpret PERMANOVA carefully)"
                self._stats_betadisper.setStyleSheet("color: #f39c12; font-size: 9px;")
            else:
                msg = f"betadisper{metric_tag}: p={p_bd:.4f} (homogeneous spread ✓)"
                self._stats_betadisper.setStyleSheet("color: #27ae60; font-size: 9px;")
            self._stats_betadisper.setText(msg)

    # ── Dialogs ───────────────────────────────────────────────────────────────

    def _show_group_editor(self) -> None:
        current = {}
        if self._grouping_field == "manual":
            current = getattr(self._registry, "_manual_groups", {})
        dlg = _GroupEditorDialog(self._active_samples(), current, self)
        dlg.groups_changed.connect(self._on_manual_groups_changed)
        dlg.exec_()

    def _on_manual_groups_changed(self, groups: Dict[str, List[str]]) -> None:
        self._registry.set_manual_groups(groups)
        # Switch grouping combo to "Manual groups"
        idx = self._group_combo.findData("manual")
        if idx >= 0:
            self._group_combo.setCurrentIndex(idx)
        else:
            self._on_grouping_changed()

    def _show_metadata_import(self) -> None:
        dlg = _MetadataImportDialog(self._active_samples(), self)
        dlg.metadata_imported.connect(self._on_metadata_imported)
        dlg.exec_()

    def _on_metadata_imported(self, metadata: Dict[str, Dict[str, Any]]) -> None:
        self._registry.load_metadata(metadata)
        self._refresh_grouping_fields()
        QMessageBox.information(
            self, "Metadata imported",
            f"Imported metadata for {len(metadata)} samples.\n"
            "Select a grouping field in the 'Group by' dropdown to use it."
        )

    # ── Export ────────────────────────────────────────────────────────────────

    def _choose_export_format(self) -> Optional[str]:
        """Ask for the batch export format (png / svg / pdf); None when cancelled."""
        from qtpy.QtWidgets import QInputDialog
        label, ok = QInputDialog.getItem(self, "Export all plots", "File format:",
                                         ["PNG (300 dpi)", "SVG (editable vector)", "PDF (editable vector)"], 0, False)
        if not ok or not label:
            return None
        return label.split()[0].lower()

    def _export_all(self) -> None:
        folder = QFileDialog.getExistingDirectory(self, "Export plots to folder")
        if not folder:
            return
        fmt = self._choose_export_format()
        if fmt not in ("png", "svg", "pdf"):
            return
        from ..figure_export import apply_vector_defaults
        apply_vector_defaults()
        failed = []
        for slot_idx, slot in enumerate(self._slots):
            chart_name = slot._chart.lower().replace(" ", "_")
            path = os.path.join(folder, f"community_{slot_idx+1}_{chart_name}.{fmt}")
            try:
                slot.save_themed(path, fmt=fmt, dpi=300 if fmt == "png" else None)
            except Exception as exc:
                failed.append(f"{os.path.basename(path)}: {exc}")
        msg = f"Saved {len(self._slots) - len(failed)} of {len(self._slots)} plots ({fmt.upper()}) to:\n{folder}"
        if failed:
            msg += "\n\nNot saved:\n" + "\n".join(failed)
        QMessageBox.information(self, "Exported", msg)

    def _export_matrix(self) -> None:
        if self._mat.size == 0:
            QMessageBox.warning(self, "No data", "Load a database first.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Save count matrix", "community_count_matrix.tsv",
            "TSV files (*.tsv);;All files (*)"
        )
        if not path:
            return
        scope = self._current_scope()
        samples = list(self._matrix_samples)
        with open(path, "w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f, delimiter="\t")
            # Header comment
            f.write("# Fillet community count matrix (DIRECT reads: every read is counted once)\n")
            f.write(f"# Scope: kingdom={scope.kingdom_filter}, rank={scope.rank_filter}, "
                    f"auth={scope.auth_filter}, max_tier=T{scope.effective_max_tier}, min_reads={scope.min_reads} "
                    f"({scope.min_reads_basis})\n")
            f.write("# Taxa flagged T6 (computed or user-marked) are never included\n")
            f.write("# Blanks excluded: " + (", ".join(sorted(self._blank_samples)) if self._blank_samples
                                             and not self._include_blanks_cb.isChecked() else "none") + "\n")
            if self._empty_dropped:
                f.write("# Samples with no reads in scope, left out: " + ", ".join(self._empty_dropped) + "\n")
            if self._scoped is not None:
                f.write(f"# Reads in matrix: {self._scoped.in_scope_reads()}; out of scope: "
                        f"{self._scoped.out_of_scope_reads()} of {self._scoped.total_reads()} classified\n")
            writer.writerow(["taxon"] + list(samples))
            for i, label in enumerate(self._taxa_labels):
                writer.writerow([label] + self._mat[i].tolist())
        QMessageBox.information(self, "Saved", f"Count matrix saved to:\n{path}")

    def _export_stats(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Save statistics", "community_stats.tsv",
            "TSV files (*.tsv);;All files (*)"
        )
        if not path:
            return
        lines = [
            ["Metric", "Statistic", "Value"],
            ["PERMANOVA", "text", self._stats_permanova.text()],
            ["ANOSIM", "text", self._stats_anosim.text()],
            ["betadisper", "text", self._stats_betadisper.text()],
        ]
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerows(lines)
        QMessageBox.information(self, "Saved", f"Stats saved to:\n{path}")
